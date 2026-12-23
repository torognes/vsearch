/*

  VSEARCH: a versatile open source tool for metagenomics

  Copyright (C) 2014-2026, Torbjorn Rognes, Frederic Mahe and Tomas Flouri
  All rights reserved.

  Contact: Torbjorn Rognes <torognes@ifi.uio.no>,
  Department of Informatics, University of Oslo,
  PO Box 1080 Blindern, NO-0316 Oslo, Norway

  This software is dual-licensed and available under a choice
  of one of two licenses, either under the terms of the GNU
  General Public License version 3 or the BSD 2-Clause License.


  GNU General Public License version 3

  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.


  The BSD 2-Clause License

  Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the following conditions
  are met:

  1. Redistributions of source code must retain the above copyright
  notice, this list of conditions and the following disclaimer.

  2. Redistributions in binary form must reproduce the above copyright
  notice, this list of conditions and the following disclaimer in the
  documentation and/or other materials provided with the distribution.

  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
  "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
  LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
  FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
  COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
  INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
  BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
  LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
  CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
  ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
  POSSIBILITY OF SUCH DAMAGE.

*/

#include "utils/span.hpp"
#include "utils/view.hpp"  // View, make_view
#include "vsearch.hpp"
#include "utils/progress.hpp"
#include "core/mask.hpp"
#include "core/db.hpp"
#include "utils/ascii_case.hpp"  // to_upper
#include "utils/maps/to_uchar.hpp"
#include "utils/maps/two_bit.hpp"
#include "utils/threads.hpp"
#include "utils/worker_loop.hpp"
#include <algorithm>  // std::copy_n, std::fill, std::max, std::min, std::transform
#include <numeric>  // std::partial_sum
#include <cassert>
#include <iterator>  // std::next
#include <array>
#include <cstddef>
#include <cstdint>  // int64_t, uint64_t
#include <limits>  // std::numeric_limits
#include <mutex>  // std::mutex, std::unique_lock
// #include <string>
#include <vector>

namespace two_bit = vsearch::maps::two_bit;


constexpr int dust_window = 64;
/* the score a region must beat to be masked. At file scope because worst_region()'s
   pruning bound is derived from it and would silently go wrong if the two
   drifted apart; dust_core() is the only other reader. */
constexpr int dust_level = 20;


namespace {
/* The lowest-complexity region worst_region() found in the window it was given, as an
   offset pair relative to that window. A zero score means no region: either
   the window is too short to hold one, or nothing in it repeated. The two
   int out-parameters this replaces were only ever read when the score cleared
   the DUST level, so the caller no longer keeps them alive between windows.

   A plain aggregate, deliberately: in C++11 a member initializer would make it
   a non-aggregate, and the returns below would no longer brace-initialize.
   Every DustRegion here is built with braces, so every member is set. */
struct DustRegion {
  int score;
  int begin;
  int end;
};


/* An exact bound on what a start position can still score, used by worst_region() to
   skip the starts that provably cannot produce a region.

   worst_region() scores the sub-window [a, b] as 10 * pairs(a, b) / (b - a + 2), so it
   beats dust_level only when

       10 * pairs(a, b)  >=  (dust_level + 1) * (b - a + 2)

   Writing d(u) for the number of earlier occurrences of words[u] anywhere in
   the window, a sub-window's pairs are a subset of the window's and its first
   triplet pairs with nothing to its left, so

       pairs(a, b)  <=  sum of d(u) over [a + 1, b]

   Substituting and collecting the per-position term leaves a plain maximum
   subarray problem over 10 * d(u) - (dust_level + 1):

       max over b of  sum_{u = a+1}^{b} excess(u)  >=  2 * (dust_level + 1)

   A start that misses that can neither hold the maximum dust_core() acts on
   nor displace it, and the starts that survive keep their order, so the region
   returned whenever the caller masks is the one the exhaustive scan found. */
auto worst_region(View<char> const window) -> DustRegion
{
  static constexpr auto dust_word = 3;
  static constexpr auto score_scale = 10;  // the 10 of 10 * sum / offset below
  static constexpr auto per_position_cost = dust_level + 1;
  static constexpr auto reach_threshold = 2 * per_position_cost;
  static constexpr auto word_count = 1U << (2U * dust_word);  // 64
  static constexpr auto bitmask = word_count - 1;
  /* Ceiling for the overflow contract asserted in the inner loop below. The
     static_assert states the headroom that assert exists to protect, and is
     also what keeps a release build, where the assert compiles away, from
     seeing the constant as unused. */
  static constexpr auto max_sum = dust_window * dust_window / 2;  // 2048
  static_assert(max_sum <= std::numeric_limits<int>::max() / score_scale,
                "score_scale * sum must fit in an int");
  /* words[] is indexed by position < window_length below, so a longer window
     would run off the array; dust_core() passes at most dust_window by
     construction */
  assert(window.size() <= static_cast<std::size_t>(dust_window));
  auto const window_length = static_cast<int>(window.size());
  /* smallest possible region is 8 */
  auto const start_count = window_length - dust_word + 1 - 5;
  if (start_count < 0)
    {
      return DustRegion{};
    }

  auto best_score = 0;
  auto best_begin = 0;
  auto best_end_offset = 0;
  /* both hold 6-bit quantities -- words[] is masked to bitmask, and counts[]
     rises by at most one per inner iteration, so it peaks at
     window_length - start_offset - 2 <= 62.

     unsigned char rather than int is worth 1.09x on --fastx_mask, and the
     reason is the reset below, not cache footprint: 256 bytes would fit L1
     several times over. At 64 bytes GCC clears counts[] with four movaps,
     while at 128 or 256 it emits a rep stos whose microcoded startup costs
     about 23 cycles here -- paid on every one of the 45 M outer iterations a
     40 MB input runs. Widening counts[] back to unsigned short (128 bytes,
     still half of int) hands the entire gain back, measured: it is a
     threshold, not a gradient, so do not assume a smaller type is
     proportionally better. The remaining quarter of the gain is words[],
     which the inner loop streams through 1.4 G times. */
  std::array<unsigned char, word_count> counts {{}};
  std::array<unsigned char, dust_window> words {{}};
  /* First the per-position excess of the bound documented above worst_region(), then --
     after the backward pass -- how far a run of them starting here can reach.
     Both loops write every index the scan reads, so it is deliberately not
     zero-initialised: at 256 bytes GCC clears it with the same microcoded
     rep stos the note above measures, and that would be paid once per window
     for no purpose. */
  std::array<int, dust_window> reach;  // NOLINT(cppcoreguidelines-pro-type-member-init)
  auto word = 0U;

  for (auto position = 0; position < window_length; position++)
    {
      word <<= 2U;
      word |= two_bit::map(window[static_cast<std::size_t>(position)]);
      auto const packed = static_cast<unsigned char>(word & bitmask);
      words[static_cast<std::size_t>(position)] = packed;
      auto const holds_a_whole_triplet = (position >= dust_word - 1);
      if (holds_a_whole_triplet)
        {
          /* counts[packed] is d(position): how many earlier positions in this window
             carry the same triplet. The scan below recomputes it as its own
             first step, so recording it here is free bar one store. */
          reach[static_cast<std::size_t>(position)] =
            (score_scale * static_cast<int>(counts[packed])) - per_position_cost;
          ++counts[packed];
        }
    }

  /* Kadane, right to left: every element becomes the largest total any run of
     excesses starting there can reach. Extending only a run that is still
     positive is what makes it a maximum rather than a plain suffix sum. */
  auto const first_triplet = static_cast<std::size_t>(dust_word - 1);
  auto const triplet_count = static_cast<std::size_t>(window_length) - first_triplet;
  auto const scanned = make_span(reach).subspan(first_triplet, triplet_count);
  std::partial_sum(scanned.rbegin(), scanned.rend(), scanned.rbegin(),
                   [](int const best_so_far, int const excess) -> int {
                     auto const extended =
                       (best_so_far > 0) ? (excess + best_so_far) : excess;
                     /* one excess is under score_scale * dust_window and at most
                        dust_window of them accumulate, so the sum stays five
                        orders of magnitude below INT_MAX */
                     assert(extended <= score_scale * dust_window * dust_window);
                     return extended;
                   });

  for (auto start_offset = 0; start_offset < start_count; start_offset++)
    {
      /* the a + 1 of the bound: sub-windows starting at start_offset + 2
         begin pairing one position later. Nothing this start can reach clears
         dust_level, so skip the cost of finding that out the long way. */
      if (reach[static_cast<std::size_t>(start_offset + dust_word)] < reach_threshold)
        {
          continue;
        }
      counts.fill(0);  // reset counts to zero

      auto sum = 0;

      for (auto offset = dust_word - 1; offset < window_length - start_offset; offset++)
        {
          auto const window_position = static_cast<std::size_t>(start_offset + offset);
          word = static_cast<unsigned int>(words[window_position]);
          auto const repeats = counts[word];
          if (repeats != 0)
            {
              sum += repeats;
              /* 10 * sum is the one product in this loop; sum counts pairs
                 among at most dust_window window positions, so it stays four
                 orders of magnitude below INT_MAX. The assert states that
                 bound rather than leaving it to be re-derived. */
              assert(sum >= 0 and sum <= max_sum);
              auto const score = score_scale * sum / offset;

              if (score > best_score)
                {
                  best_score = score;
                  best_begin = start_offset;
                  best_end_offset = offset;
                }
            }
          /* repeats is counts[word] read above, and nothing has touched the array
             since, so the increment below cannot wrap the byte */
          assert(repeats < std::numeric_limits<unsigned char>::max());
          ++counts[word];
        }
    }

  return DustRegion{best_score, best_begin, best_begin + best_end_offset};
}
}  // anonymous namespace


/* Core DUST implementation with an explicit masking style.
   Thread-safe: does not read any globals. */
static auto dust_core(Span<char> const sequence, MaskStyle const style) -> void
{
  static constexpr auto half_dust_window = dust_window / 2;

  auto const len = static_cast<int>(sequence.size());

  /* make a local copy of the original sequence -- exactly the span, and no
     further. This used to copy len + 1 bytes and write a '\0' back at [len],
     both one past the end: an undocumented requirement that every caller hand
     dust() a buffer with a spare byte. The extra byte was never used
     (worst_region() and the re-masking transform below are both bounded by
     len), and no caller
     reads a terminator here, so the read, the write and the requirement go
     together. An empty span is now handled too: it used to reach
     std::copy_n(nullptr, 1, ...). */
  std::vector<char> const local_seq(sequence.cbegin(), sequence.cend());

  if (style == MaskStyle::soft)
    {
      /* convert sequence to upper case unless hardmask in effect */
      std::transform(sequence.begin(), sequence.end(), sequence.begin(), to_upper);
    }

  /* indexed, and the index is mutated in the body: a masked region short
     enough to end inside this window rewinds the next window's start
     (i += half_dust_window - b), so this is not a traversal */
  for (auto i = 0; i < len; i += half_dust_window)
    {
      auto const l = (len > i + dust_window) ? dust_window : len - i;
      auto const window = make_view(local_seq).subspan(static_cast<std::size_t>(i),
                                                       static_cast<std::size_t>(l));
      auto const worst = worst_region(window);

      if (worst.score > dust_level)
        {
          /* the low-complexity region worst_region() found, in sequence
             coordinates. Each bound is widened before the arithmetic rather
             than after it, and the subtraction is safe unsigned because
             worst_region() returns an end at or past its begin (it is
             begin + best_end_offset, with best_end_offset >= 0). */
          assert(worst.end >= worst.begin);
          auto const region = sequence.subspan(static_cast<std::size_t>(worst.begin)
                                               + static_cast<std::size_t>(i),
                                               static_cast<std::size_t>(worst.end)
                                               - static_cast<std::size_t>(worst.begin) + 1);
          if (style == MaskStyle::hard)
            {
              std::fill(region.begin(), region.end(), 'N');
            }
          else
            {
              auto const * const original = std::next(local_seq.data(), worst.begin + i);
              std::transform(original, std::next(original, worst.end - worst.begin + 1),
                             region.begin(),
                             [](char const nucleotide) -> char {
                               return static_cast<char>(vsearch::maps::to_uchar(nucleotide) | 32U);  // check_5th_bit (0x20)
                             });
            }

          if (worst.end < half_dust_window)
            {
              i += half_dust_window - worst.end;
            }
        }
    }
}


auto dust(Span<char> const seq, struct Parameters const & parameters) -> void
{
  dust_core(seq, parameters.opt_hardmask ? MaskStyle::hard : MaskStyle::soft);
}


/* Per-invocation work-distribution state for dust_all(). This was three
   file-static globals (mutex / nextseq / seqcount); folding them into a local
   struct passed to the workers makes dust_all() reentrant and removes the
   shared mutable state, so a library caller can mask across sessions (or a
   future caller concurrently) without the counters bleeding between runs (E4). */
struct dust_state_s
{
  std::mutex mutex;
  uint64_t nextseq = 0;
  uint64_t seqcount = 0;
  uint64_t chunk = 1;  /* sequences per claim, set by dust_all() */
  Progress * progress = nullptr;  /* owner progress bar; worker updates it under state.mutex */
  Parameters const * parameters = nullptr;  /* set by dust_all(); read by dust() via the worker */
};


/* Sequences claimed at once by a dust_all() worker, at most. Masking one
   sequence takes well under a microsecond, so claiming them one by one made
   the claim lock the bottleneck: masking stopped scaling at 4 threads and got
   slower past 8 (10.6M 18S V9 sequences, 2026-09-25). */
constexpr uint64_t largest_dust_chunk = 1024;
/* chunks per thread, at least, so that small databases still spread evenly */
constexpr uint64_t dust_chunks_per_thread = 64;


static auto dust_all_worker(struct dust_state_s & state, struct Database & db) -> void
{
  uint64_t first = 0;
  uint64_t end = 0;

  auto const has_work_to_claim = [&]() -> bool {
    if (state.nextseq >= state.seqcount) { return false; }
    first = state.nextseq;
    end = std::min(state.seqcount, first + state.chunk);
    state.nextseq = end;
    /* one update per sequence, as before, so that the progress lines (one
       per percent step when stderr is not a terminal) stay the same */
    for (auto seqno = first; seqno < end; ++seqno)
      {
        state.progress->update(seqno);
      }
    return true;
  };

  auto const process_chunk = [&]() -> void {
    for (auto seqno = first; seqno < end; ++seqno)
      {
        dust(db.mutable_sequence(seqno), *state.parameters);
      }
  };

  run_worker_loop(state.mutex, has_work_to_claim, process_chunk);
}


auto dust_all(struct Database & db, struct Parameters const & parameters) -> void
{
  struct dust_state_s state;
  state.seqcount = db.getsequencecount();
  auto const threads = static_cast<uint64_t>(std::max(int64_t{1}, parameters.opt_threads));
  state.chunk = std::max(uint64_t{1},
                         std::min(largest_dust_chunk,
                                  state.seqcount / (threads * dust_chunks_per_thread)));
  state.parameters = &parameters;
  Progress progress("Masking", state.seqcount, parameters);
  state.progress = &progress;

  ThreadRunner threadrunner(static_cast<std::size_t>(parameters.opt_threads),
                            [&state, &db](uint64_t /*nth_thread*/) -> void
                            { dust_all_worker(state, db); });
  threadrunner.run();
}


auto hardmask(Span<char> const seq) -> void
{
  /* convert all lower case letters in seq to N */
  static constexpr auto check_5th_bit = 32U; // 0x20
  static constexpr auto hardmask_char = 'N';
  std::transform(seq.begin(), seq.end(), seq.begin(),
                 [](char const nucleotide) -> char {
                   if ((static_cast<unsigned int>(static_cast<unsigned char>(nucleotide)) & check_5th_bit) != 0U)
                     {
                       return hardmask_char;
                     }
                   return nucleotide;
                 });
}


auto apply_masking(struct Database & db, Masking const masking,
                   struct Parameters const & parameters) -> void
{
  if (masking == Masking::dust)
    {
      dust_all(db, parameters);
      return;
    }
  if ((masking == Masking::soft) and parameters.opt_hardmask)
    {
      hardmask_all(db);
    }
}


auto apply_masking(Span<char> const sequence, Masking const masking,
                   struct Parameters const & parameters) -> void
{
  if (masking == Masking::dust)
    {
      dust(sequence, parameters);
      return;
    }
  if ((masking == Masking::soft) and parameters.opt_hardmask)
    {
      hardmask(sequence);
    }
}


auto hardmask_all(struct Database & db) -> void
{
  for (uint64_t i = 0; i < db.getsequencecount(); i++)
    {
      hardmask(db.mutable_sequence(i));
    }
}


auto dust_single(Span<char> const sequence, MaskStyle const style) -> void
{
  dust_core(sequence, style);
}
