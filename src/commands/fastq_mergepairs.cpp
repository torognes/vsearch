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

#include "core/mergepairs.hpp"
#include "core/quality_range.hpp"  // vsearch::quality_out_of_range_message
#include "vsearch.hpp"
#include <memory>  // std::unique_ptr
#include "utils/progress.hpp"
#include "commands/fastq_mergepairs.hpp"
#include "core/mergepairs_internal.hpp"
#include "core/attributes.hpp"  // struct OutputAnnotations
#include "core/print_pair.hpp"  // vsearch::OutputPair, vsearch::write_record
#include "core/fastq.hpp"
#include "core/fastx.hpp"
#include "utils/base_mapping.hpp"
#include "utils/fatal.hpp"
#include "utils/grow_to_fit.hpp"  // vsearch::grow_to_fit
#include "utils/kmer_hash_struct.hpp"
#include "utils/open_file.hpp"
#include "utils/print_view.hpp"  // fprint
#include "utils/view.hpp"
#include "utils/threads.hpp"
#include <algorithm>  // std::copy, std::min, std::max
#include <atomic>  // std::atomic
#include <cassert>
#include <cmath>  // std::pow, std::sqrt, std::round, std::log10, std::log2
#include <condition_variable>  // std::condition_variable
#include <cstdint>  // int64_t, uint64_t
#include <cstdio>  // std::FILE, std::fprintf
#include <cstdlib>  // std::exit, EXIT_FAILURE
#include <mutex>  // std::mutex, std::unique_lock
#include <thread>  // std::thread
#include <vector>


/* chunk constants */

constexpr auto chunk_size = 500; /* read pairs per chunk */
constexpr auto chunk_factor = 2; /* chunks per thread */
/* From this many threads on, the reverse records are read by a thread of
   their own (see read_reverse_ahead), counted in --threads: the worker pool
   then has one thread less. With fewer threads, the workers, not the
   reader, bound the command, and giving one of them up to a reader costs
   more than it gains. Compressed input is decompressed by its reader, so
   reading bounds the command sooner. Measured with --threads 3 to 8 pinned
   to as many cores (3M plain pairs, 1M gzip pairs, 200k bzip2 pairs):
   plain input 14 % slower with 4 threads, 7 % faster with 5, 46 % faster
   with 8; gzip 66 % slower with 2, 26 % faster with 3, 46 % faster with 4;
   bzip2 44 % faster with 3. */
constexpr int64_t concurrent_reading_threads = 5;
constexpr int64_t concurrent_reading_threads_compressed = 3;


struct chunk_s
{
  int size = 0; /* size of merge_data = number of pairs of reads */
  State state = State::empty; /* state of chunk: empty, read, processed */
  std::vector<struct merge_data_s> merge_data = std::vector<struct merge_data_s>(chunk_size);
  /* concurrent reading: the reverse records are in (set by the reverse
     reader, under the chunk lock), and how many */
  bool reverse_ready = false;
  int reverse_count = 0;
};


/* Cooperative abort for the worker pool. A worker must never call std::exit()
   (e.g. via fatal()) while sibling workers are still running: std::exit() flushes
   and closes the shared output streams and runs static destructors concurrently
   with threads still writing to them — a data race that intermittently corrupts
   libc state and crashes (observed as SIGILL on FreeBSD). Instead, a worker that
   hits an out-of-range FASTQ quality value (recorded by the merge core on the
   read pair), a fwd/rev count mismatch, or a parse error in the forward or the
   reverse input (deferred by the input handle, see report()) records the error
   here and requests an abort; every worker then unwinds its loop and
   pair_all() reports it and std::exit()s from the main thread, after all
   workers have joined. The error is written once (first worker to claim
   wins, then a release store on abort_) and read after the join, which establishes the needed happens-before. Owned per run
   by mergepairs_cli_state_s, so there is no cross-session state to reset. */
class MergeAbort {
public:
  /* Record the first error seen and signal every worker to stop. Callable from
     any worker thread. */
  auto request(MergeAbortReason const reason, int const value,
               vsearch::QualityLocation const location) -> void
  {
    if (not error_claimed_.exchange(true))
      {
        reason_ = reason;
        value_ = value;
        location_ = location;
      }
    abort_.store(true, std::memory_order_release);
  }

  /* Poll the abort flag. Relaxed by default (matches the worker-loop hint
     checks); the post-join reader in pair_all() passes a stronger order. */
  auto aborted(std::memory_order const order = std::memory_order_relaxed) const -> bool
  {
    return abort_.load(order);
  }

  /* Report the recorded error and terminate. Main thread only, after join.
     A parse error was recorded by the input handle itself (deferred-error
     mode), which holds its message. */
  [[noreturn]]
  auto report(struct Parameters const & parameters, fastx_s const & fastq_fwd,
              fastx_s const & fastq_rev) const -> void
  {
    switch (reason_)
      {
      /* The worker recorded the verdict; this turns it into the shared text.
         Route through fatal() (which writes stderr and the --log file);
         called on the main thread after the worker pool has joined, so
         throwing in a library session is safe. */
      case MergeAbortReason::quality_below_qmin:
        fatal(vsearch::quality_out_of_range_message(
                vsearch::QualityBound::below_qmin, value_, parameters, location_));
        break;

      case MergeAbortReason::quality_above_qmax:
        fatal(vsearch::quality_out_of_range_message(
                vsearch::QualityBound::above_qmax, value_, parameters, location_));
        break;

      case MergeAbortReason::more_fwd_than_rev:
        fatal("More forward reads than reverse reads");
        break;

      case MergeAbortReason::forward_parse_error:
        fatal(fastq_fwd.get_errmsg());
        break;

      case MergeAbortReason::reverse_parse_error:
        fatal(fastq_rev.get_errmsg());
        break;
      }
    std::exit(EXIT_FAILURE);  // unreachable: every case above fatal()s (noreturn)
  }

private:
  std::atomic<bool> abort_{false};
  std::atomic<bool> error_claimed_{false};
  MergeAbortReason  reason_{MergeAbortReason::quality_below_qmin};
  int               value_{0};
  /* written under the same error_claimed_ exchange as reason_ and value_,
     read only after the join */
  vsearch::QualityLocation location_{};
};


/* Per-invocation state for a fastq_mergepairs run — previously the file-static
   output/input handles, the statistics counters, and the worker-pool chunk
   coordination block. Folding them into a struct that fastq_mergepairs() owns
   and threads through the output helpers (keep/discard), the reader
   (read_pair), the chunk drivers and the worker pool makes the command
   reentrant and removes the shared mutable state (E4). The library API
   (mergepairs_single) runs a single pair through the shared merge core
   (process) and writes into a caller-owned merge_result_s, so it uses none of
   this struct. The merge-acceptance thresholds are derived inside optimize()
   from the threaded Parameters. No shared file-static state remains: the quality
   lookup tables and the cooperative-abort object are both members of this struct,
   owned per run; the merge core stays pool-agnostic (it records an out-of-range
   quality on the read pair rather than touching the abort object). */
struct mergepairs_cli_state_s
{
  /* the run configuration, threaded through the CLI-path helpers instead of the
     opt_* globals (E1/F3); set once at construction, read-only thereafter. The
     shared merge core (get_qual/q_to_p/precompute_qual/merge/optimize/process)
     now takes a Parameters const & directly (E1 shared-infra phase), so both the
     CLI path and the library entry mergepairs_single() feed it the same config.
     The <5 minimum-overlap clamp is applied to a local Parameters copy that is
     threaded to the merge core, so opt_fastq_minovlen no longer needs the global. */
  struct Parameters const & parameters;

  /* per-quality-symbol score tables, built once by precompute_qual() and read
     by every process() call; owned here instead of the former file-static
     globals in mergepairs.cpp (see core/mergepairs.hpp). */
  QualityTables tables;

  /* cooperative worker-pool abort; owned per run (replaces the former file-static
     atomics in mergepairs.cpp). Workers signal via abort.request(); pair_all()
     polls and reports after join. */
  MergeAbort abort;

  /* one destination pair per category of read; the state is a single
     per-invocation object threaded by reference, so the handles live here
     rather than being aliased as raw std::FILE * from the caller's locals */
  vsearch::OutputPair merged_out;
  vsearch::OutputPair notmerged_fwd_out;
  vsearch::OutputPair notmerged_rev_out;

  std::FILE * fp_eetabbedout = nullptr;
  std::FILE * fp_tabbedout = nullptr;

  std::unique_ptr<fastx_s> fastq_fwd;
  std::unique_ptr<fastx_s> fastq_rev;

  int64_t merged = 0;
  int64_t notmerged = 0;
  int64_t total = 0;

  double sum_read_length = 0.0;
  double sum_squared_fragment_length = 0.0;
  double sum_fragment_length = 0.0;

  double sum_ee_fwd = 0.0;
  double sum_ee_rev = 0.0;
  double sum_ee_merged = 0.0;
  uint64_t sum_errors_fwd = 0;
  uint64_t sum_errors_rev = 0;

  uint64_t failed_minlen = 0;
  uint64_t failed_maxlen = 0;
  uint64_t failed_maxns = 0;
  uint64_t failed_minovlen = 0;
  uint64_t failed_maxdiffs = 0;
  uint64_t failed_maxdiffpct = 0;
  uint64_t failed_staggered = 0;
  uint64_t failed_repeat = 0;
  uint64_t failed_minmergelen = 0;
  uint64_t failed_maxmergelen = 0;
  uint64_t failed_maxee = 0;
  uint64_t failed_minscore = 0;
  uint64_t failed_nokmers = 0;

  std::vector<struct chunk_s> chunks;
  int chunk_count = 0;
  int chunk_read_next = 0;
  int chunk_process_next = 0;
  int chunk_write_next = 0;
  bool finished_reading = false;
  bool finished_all = false;
  int pairs_read = 0;
  int pairs_written = 0;

  /* With concurrent_reading_threads threads or more, the reverse records are
     read by a thread of their own, ahead of the chunk reader (see
     read_reverse_ahead). */
  bool concurrent_reading = false;
  /* the threads of the worker pool: --threads, less the reverse reader
     when there is one, so that the command runs --threads threads in all */
  int64_t worker_threads = 1;
  int chunk_reverse_next = 0;  /* next chunk for the reverse reader */
  /* the reverse input still had a record when the forward one ended */
  bool rev_surplus = false;

  Progress * progress = nullptr;  /* owner progress bar; the chunk reader updates it */

  explicit mergepairs_cli_state_s(struct Parameters const & params) : parameters(params) {}
};


namespace {
auto fprintf_ee_value(std::FILE * output_handle, double const expected_error) -> void
{
  /* mirror the variable-precision format used in fasta/fastq output
     (see fasta_print_general) so eetabbedout preserves small EE values */
  if (expected_error < 0.000000001) {
    std::fprintf(output_handle, "%.13lf", expected_error);
  } else if (expected_error < 0.00000001) {
    std::fprintf(output_handle, "%.12lf", expected_error);
  } else if (expected_error < 0.0000001) {
    std::fprintf(output_handle, "%.11lf", expected_error);
  } else if (expected_error < 0.000001) {
    std::fprintf(output_handle, "%.10lf", expected_error);
  } else if (expected_error < 0.00001) {
    std::fprintf(output_handle, "%.9lf", expected_error);
  } else if (expected_error < 0.0001) {
    std::fprintf(output_handle, "%.8lf", expected_error);
  } else if (expected_error < 0.001) {
    std::fprintf(output_handle, "%.7lf", expected_error);
  } else if (expected_error < 0.01) {
    std::fprintf(output_handle, "%.6lf", expected_error);
  } else if (expected_error < 0.1) {
    std::fprintf(output_handle, "%.5lf", expected_error);
  } else {
    std::fprintf(output_handle, "%.4lf", expected_error);
  }
}


/* The one token naming why a pair was not merged, or nullptr when there is
   none to name. A switch, not a chain of tests, so that -Wswitch reports a
   Reason added without a token for it.

   'ok' has nothing to report, and neither of the other two can reach output:
   Reason::indel has never been assigned (the 2017 ungapped local alignment
   cannot see an indel, and that case folds into minscore), and 'undefined'
   only survives a cooperative abort, which fatal()s before anything is
   written. */
auto tabbedout_reason_token(Reason const reason) -> char const *
{
  switch (reason)
    {
    case Reason::undefined:
    case Reason::ok:
    case Reason::indel:
      return nullptr;

    case Reason::minlen:       return "tooshort";
    case Reason::maxlen:       return "toolong";
    case Reason::maxns:        return "toomanyns";
    case Reason::nokmers:      return "nokmers";
    case Reason::repeat:       return "multiplealns";
    case Reason::staggered:    return "nostagger";
    case Reason::maxdiffs:     return "toomanydiffs";
    case Reason::maxdiffpct:   return "toomanydiffpct";
    case Reason::minscore:     return "lowscore";
    case Reason::minovlen:     return "alntooshort";
    case Reason::minmergelen:  return "mergetooshort";
    case Reason::maxmergelen:  return "mergetoolong";
    case Reason::maxee:        return "toohighee";
    }
  return nullptr;  /* unreachable: the switch is exhaustive over Reason */
}


/* --tabbedout: one line per input pair, merged or not, in the order the pairs
   were read. The line is a sequence of self-describing tab-separated tokens:
   the input label, then the values each stage of the pipeline produced, then
   the reason the pair was rejected if it was, then 'result='. A value token
   is present only when the stage that computes it was reached, so the arity
   varies with how far the pair got, and the reason (when there is one) always
   sits immediately before the verdict.

   The vocabulary and the deliberate divergences from usearch's file of the
   same name are documented in vsearch-fastq_mergepairs(1) and
   vsearch-usearch(7). */
auto write_tabbedout_line(struct mergepairs_cli_state_s const & state,
                          merge_data_t const & a_read_pair) -> void
{
  auto * const output_handle = state.fp_tabbedout;

  fprint(output_handle,
         make_view(a_read_pair.fwd_header).first(static_cast<std::size_t>(a_read_pair.fwd_header_length)));

  fprint(output_handle, "\tlen=");
  fprint_integer(output_handle, a_read_pair.fwd_length);
  fprint(output_handle, '-');
  fprint_integer(output_handle, a_read_pair.rev_length);

  /* only when --fastq_truncqual actually shortened a read; the lengths kept,
     to read as a pair with the input lengths above */
  if ((a_read_pair.fwd_trunc != a_read_pair.fwd_length) or
      (a_read_pair.rev_trunc != a_read_pair.rev_length))
    {
      fprint(output_handle, "\ttrunc=");
      fprint_integer(output_handle, a_read_pair.fwd_trunc);
      fprint(output_handle, '-');
      fprint_integer(output_handle, a_read_pair.rev_trunc);
    }

  /* zero when no diagonal ever qualified, and then nothing below it is
     meaningful -- the percentage would divide by it */
  if (a_read_pair.alignment_overlap > 0)
    {
      /* the offset spans both 3' overhangs and the overlap, so taking them
         off a read's length leaves what it contributes outside the overlap.
         Same arithmetic as optimize() and merge(). */
      auto const fwd_3prime = std::max(static_cast<int64_t>(0),
                                       a_read_pair.alignment_offset - a_read_pair.rev_trunc);
      auto const rev_3prime = std::max(static_cast<int64_t>(0),
                                       a_read_pair.alignment_offset - a_read_pair.fwd_trunc);
      auto const left = a_read_pair.fwd_trunc - fwd_3prime - a_read_pair.alignment_overlap;
      auto const right = a_read_pair.rev_trunc - rev_3prime - a_read_pair.alignment_overlap;
      auto const merge_length = a_read_pair.fwd_trunc + a_read_pair.rev_trunc - a_read_pair.alignment_offset;

      /* the three parts of the alignment tile the merged fragment exactly */
      assert(left >= 0);
      assert(right >= 0);
      assert(left + a_read_pair.alignment_overlap + right == merge_length);
      /* and when the pair went on to merge, that is the fragment written */
      assert((not a_read_pair.merged) or (merge_length == a_read_pair.merged_length));

      fprint(output_handle, "\taln=");
      fprint_integer(output_handle, left);
      fprint(output_handle, '-');
      fprint_integer(output_handle, a_read_pair.alignment_overlap);
      fprint(output_handle, '-');
      fprint_integer(output_handle, right);

      /* the bases a stagger costs: trimmed when the pair merges, and what
         made it staggered when it does not. vsearch trims them, so the
         components of aln= above stay non-negative. */
      if ((fwd_3prime > 0) or (rev_3prime > 0))
        {
          fprint(output_handle, "\tstagger=");
          fprint_integer(output_handle, fwd_3prime);
          fprint(output_handle, '-');
          fprint_integer(output_handle, rev_3prime);
        }

      fprint(output_handle, "\tdiffs=");
      fprint_integer(output_handle, a_read_pair.alignment_diffs);

      fprint(output_handle, "\tdiffpct=");
      std::fprintf(output_handle, "%.1f",
                   100.0 * static_cast<double>(a_read_pair.alignment_diffs)
                   / static_cast<double>(a_read_pair.alignment_overlap));

      fprint(output_handle, "\tmergelen=");
      fprint_integer(output_handle, merge_length);
    }

  /* merge() resets and refills the expected errors, so they describe this
     pair only once it has run -- which is exactly when optimize() returned a
     usable offset */
  if (a_read_pair.offset > 0)
    {
      fprint(output_handle, "\tee=");
      fprintf_ee_value(output_handle, a_read_pair.ee_merged);
    }

  auto const * const reason_token = tabbedout_reason_token(a_read_pair.reason);
  if (reason_token != nullptr)
    {
      fprint(output_handle, '\t');
      std::fputs(reason_token, output_handle);
    }

  /* The verdict, and -- for a merged pair -- the label its record was written
     with, --relabel and the annotations included. That label comes from the
     shared writer, so the field is what --fastqout received rather than a
     second spelling of it, and state.merged is this pair's ordinal because
     keep() has already counted it. Nothing was written for a pair that did
     not merge, so it has no label to report.

     One branch for both, rather than a test for the label and another for
     the verdict: they ask the same question. The verdict is spelled as two
     literals rather than a ternary because the two differ in length, which
     would decay them to char const *, and fprint does not take that. */
  if (a_read_pair.merged)
    {
      fprint(output_handle, "\trelabel=");
      OutputAnnotations annotations {
        static_cast<uint64_t>(a_read_pair.fwd_abundance), state.merged};
      annotations.expected_error = a_read_pair.ee_merged;
      fprint_header_annotations(output_handle,
                                make_view(a_read_pair.merged_sequence).first(static_cast<std::size_t>(a_read_pair.merged_length)),
                                make_view(a_read_pair.fwd_header).first(static_cast<std::size_t>(a_read_pair.fwd_header_length)),
                                annotations,
                                state.parameters);
      fprint(output_handle, "\tresult=merged\n");
    }
  else
    {
      fprint(output_handle, "\tresult=notmerged\n");
    }
}


auto keep(struct mergepairs_cli_state_s & state, merge_data_t const & a_read_pair) -> void
{
  ++state.merged;

  state.sum_fragment_length += static_cast<double>(a_read_pair.merged_length);
  state.sum_squared_fragment_length += static_cast<double>(a_read_pair.merged_length * a_read_pair.merged_length);

  state.sum_ee_merged += a_read_pair.ee_merged;
  state.sum_ee_fwd += a_read_pair.ee_fwd;
  state.sum_ee_rev += a_read_pair.ee_rev;
  state.sum_errors_fwd += static_cast<uint64_t>(a_read_pair.fwd_errors);
  state.sum_errors_rev += static_cast<uint64_t>(a_read_pair.rev_errors);

  /* the FASTA and FASTQ writers below annotate the merged read identically */
  OutputAnnotations merged_annotations {
    static_cast<uint64_t>(a_read_pair.fwd_abundance), state.merged};
  merged_annotations.expected_error = a_read_pair.ee_merged;

  vsearch::write_record(state.merged_out,
                        make_view(a_read_pair.merged_sequence).first(static_cast<std::size_t>(a_read_pair.merged_length)),
                        make_view(a_read_pair.fwd_header).first(static_cast<std::size_t>(a_read_pair.fwd_header_length)),
                        make_view(a_read_pair.merged_quality_v).first(static_cast<std::size_t>(a_read_pair.merged_length)),
                        merged_annotations,
                        state.parameters);

  if (state.parameters.opt_eetabbedout != nullptr)
    {
      fprintf_ee_value(state.fp_eetabbedout, a_read_pair.ee_fwd);
      fprint(state.fp_eetabbedout, '\t');
      fprintf_ee_value(state.fp_eetabbedout, a_read_pair.ee_rev);
      fprint(state.fp_eetabbedout, '\t');
      fprint_integer(state.fp_eetabbedout, a_read_pair.fwd_errors);
      fprint(state.fp_eetabbedout, '\t');
      fprint_integer(state.fp_eetabbedout, a_read_pair.rev_errors);
      fprint(state.fp_eetabbedout, '\n');
    }
}


auto discard(struct mergepairs_cli_state_s & state, merge_data_t const & a_read_pair) -> void
{
  switch (a_read_pair.reason)
    {
    /* neither reason has a counter. A pair only keeps 'undefined' when a
       cooperative abort made process() return before it could set a reason,
       and pair_all() then fatal()s before print_stats() is ever reached, so
       the count had no reader; 'ok' never was a failure. Both cases stay for
       -Wswitch, grouped so they are not two identical branches. */
    case Reason::undefined:
    case Reason::ok:
      break;

    case Reason::minlen:
      ++state.failed_minlen;
      break;

    case Reason::maxlen:
      ++state.failed_maxlen;
      break;

    case Reason::maxns:
      ++state.failed_maxns;
      break;

    case Reason::minovlen:
      ++state.failed_minovlen;
      break;

    case Reason::maxdiffs:
      ++state.failed_maxdiffs;
      break;

    case Reason::maxdiffpct:
      ++state.failed_maxdiffpct;
      break;

    case Reason::staggered:
      ++state.failed_staggered;
      break;

    /* no counter: nothing ever assigns Reason::indel. It arrived unassigned
       with the ungapped local alignment (2017), which cannot detect an indel;
       that case is folded into Reason::minscore. The case stays for -Wswitch. */
    case Reason::indel:
      break;

    case Reason::repeat:
      ++state.failed_repeat;
      break;

    case Reason::minmergelen:
      ++state.failed_minmergelen;
      break;

    case Reason::maxmergelen:
      ++state.failed_maxmergelen;
      break;

    case Reason::maxee:
      ++state.failed_maxee;
      break;

    case Reason::minscore:
      ++state.failed_minscore;
      break;

    case Reason::nokmers:
      ++state.failed_nokmers;
      break;
    }

  ++state.notmerged;

  /* both formats of the forward read, then both of the reverse. The four used
     to go out grouped by format instead (both FASTQ, then both FASTA); nothing
     depends on that, and only outputs pointed at one shared file could see the
     difference.

     wanted() because none of these outputs is on by default: without the test
     each not-merged pair would build six views for nobody. */
  if (state.notmerged_fwd_out.wanted())
    {
      vsearch::write_record(state.notmerged_fwd_out,
                            make_view(a_read_pair.fwd_sequence).first(static_cast<std::size_t>(a_read_pair.fwd_length)),
                            make_view(a_read_pair.fwd_header).first(static_cast<std::size_t>(a_read_pair.fwd_header_length)),
                            make_view(a_read_pair.fwd_quality).first(static_cast<std::size_t>(a_read_pair.fwd_length)),
                            OutputAnnotations{static_cast<uint64_t>(a_read_pair.fwd_abundance), state.notmerged},
                            state.parameters);
    }

  if (state.notmerged_rev_out.wanted())
    {
      vsearch::write_record(state.notmerged_rev_out,
                            make_view(a_read_pair.rev_sequence).first(static_cast<std::size_t>(a_read_pair.rev_length)),
                            make_view(a_read_pair.rev_header).first(static_cast<std::size_t>(a_read_pair.rev_header_length)),
                            make_view(a_read_pair.rev_quality).first(static_cast<std::size_t>(a_read_pair.rev_length)),
                            OutputAnnotations{static_cast<uint64_t>(a_read_pair.rev_abundance), state.notmerged},
                            state.parameters);
    }
}


/* make local copies of the seq, header and qual of the record the handle
   holds, into the buffers of one side of a pair */
auto copy_record(fastx_s const & fastq_h, std::vector<char> & header,
                 std::vector<char> & sequence, std::vector<char> & quality) -> void
{
  auto const header_view = fastq_h.header_view();
  auto const sequence_view = fastq_h.sequence_view();
  auto const quality_view = fastq_h.quality_view();

  /* allocate more memory if necessary (finish_pair() then brings both sides
     to the same sizes) */
  vsearch::grow_to_fit(header, header_view.size() + 1);
  vsearch::grow_to_fit(sequence, sequence_view.size() + 1);
  vsearch::grow_to_fit(quality, sequence_view.size() + 1);

  /* the length travels with the bytes; every reader takes
     make_view(header).first(header_length), so a shorter header after a
     longer one cannot expose the tail and needs no terminator to hide it */
  std::copy(header_view.cbegin(), header_view.cend(), header.begin());
  std::copy(sequence_view.cbegin(), sequence_view.cend(), sequence.begin());
  std::copy(quality_view.cbegin(), quality_view.cend(), quality.begin());
}


/* read the next forward record into the pair; false at the end of the
   forward input (or on a deferred parse error) */
auto read_forward(fastx_s & fastq_fwd, merge_data_t & a_read_pair) -> bool
{
  if (not fastq_fwd.next(HeaderTruncation::keep_whole, Mapping::upcase))
    {
      return false;
    }
  copy_record(fastq_fwd, a_read_pair.fwd_header, a_read_pair.fwd_sequence, a_read_pair.fwd_quality);
  a_read_pair.fwd_header_length = static_cast<int64_t>(fastq_fwd.header_view().size());
  a_read_pair.fwd_length = static_cast<int64_t>(fastq_fwd.sequence_view().size());
  a_read_pair.fwd_abundance = fastq_fwd.get_abundance();
  /* read here, on the thread that reads this input, while the handle still
     describes this record; the workers see only the copies */
  a_read_pair.fwd_location = fastq_fwd.quality_location();
  return true;
}


/* read the next reverse record into the pair; false at the end of the
   reverse input (or on a deferred parse error) */
auto read_reverse(fastx_s & fastq_rev, merge_data_t & a_read_pair) -> bool
{
  if (not fastq_rev.next(HeaderTruncation::keep_whole, Mapping::upcase))
    {
      return false;
    }
  copy_record(fastq_rev, a_read_pair.rev_header, a_read_pair.rev_sequence, a_read_pair.rev_quality);
  a_read_pair.rev_header_length = static_cast<int64_t>(fastq_rev.header_view().size());
  a_read_pair.rev_length = static_cast<int64_t>(fastq_rev.sequence_view().size());
  a_read_pair.rev_abundance = fastq_rev.get_abundance();
  a_read_pair.rev_location = fastq_rev.quality_location();
  return true;
}


/* the part of reading a pair that needs both records, in input order: the
   buffers sized for the longer read, the merged buffers, the pair number
   and the read-length statistics */
auto finish_pair(struct mergepairs_cli_state_s & state, merge_data_t & a_read_pair) -> void
{
  /* allocate more memory if necessary */

  int64_t const header_needed = std::max(a_read_pair.fwd_header_length, a_read_pair.rev_header_length) + 1;

  vsearch::grow_to_fit(a_read_pair.fwd_header, static_cast<std::size_t>(header_needed));
  vsearch::grow_to_fit(a_read_pair.rev_header, static_cast<std::size_t>(header_needed));

  int64_t const seq_needed = std::max(a_read_pair.fwd_length, a_read_pair.rev_length) + 1;

  state.sum_read_length += static_cast<double>(a_read_pair.fwd_length + a_read_pair.rev_length);

  vsearch::grow_to_fit(a_read_pair.fwd_sequence, static_cast<std::size_t>(seq_needed));
  vsearch::grow_to_fit(a_read_pair.rev_sequence, static_cast<std::size_t>(seq_needed));
  vsearch::grow_to_fit(a_read_pair.fwd_quality, static_cast<std::size_t>(seq_needed));
  vsearch::grow_to_fit(a_read_pair.rev_quality, static_cast<std::size_t>(seq_needed));


  int64_t const merged_seq_needed = a_read_pair.fwd_length + a_read_pair.rev_length + 1;

  vsearch::grow_to_fit(a_read_pair.merged_sequence, static_cast<std::size_t>(merged_seq_needed));
  vsearch::grow_to_fit(a_read_pair.merged_quality_v, static_cast<std::size_t>(merged_seq_needed));

  a_read_pair.merged_sequence[0] = 0;
  a_read_pair.merged_quality_v[0] = 0;
  a_read_pair.merged = false;
  a_read_pair.pair_no = state.total++;
}


auto read_pair(struct mergepairs_cli_state_s & state, merge_data_t & a_read_pair) -> bool
{
  if (not read_forward(*state.fastq_fwd, a_read_pair))
    {
      return false;
    }
  if (not read_reverse(*state.fastq_rev, a_read_pair))
    {
      /* runs in a worker thread with the chunk lock released; request
         a cooperative abort instead of exiting here, and stop reading
         (pair_all() reports it from the main thread after join) */
      /* no quality location: this is a pairing error, not a bad symbol */
      state.abort.request(MergeAbortReason::more_fwd_than_rev, 0,
                          vsearch::QualityLocation{});
      return false;
    }
  finish_pair(state, a_read_pair);
  return true;
}


/* The reverse reader thread (see concurrent_reading_threads). It reads the reverse records
   of the chunks ahead of the chunk reader, each chunk once it is empty,
   and sleeps only when no empty chunk is left ahead of it: a hand-off per
   chunk (a wake-up, or a spin that took the cores of the workers at low
   thread counts) cost more than it saved. It stops at the first chunk its
   input does not fill (at the end of the input, or on a parse error), as
   the chunk reader then needs no later one, or when the pool stops. */
auto read_reverse_ahead(struct mergepairs_cli_state_s & state,
                        std::mutex & mutex_chunks,
                        std::condition_variable & cond_chunks) -> void
{
  std::unique_lock<std::mutex> lock(mutex_chunks);
  while (true)
    {
      auto & chunk = state.chunks[static_cast<std::size_t>(state.chunk_reverse_next)];
      while (not (state.finished_all or
                  ((chunk.state == State::empty) and (not chunk.reverse_ready))))
        {
          cond_chunks.wait(lock);
        }
      if (state.finished_all)
        {
          return;
        }
      lock.unlock();
      auto count = 0;
      while ((count < chunk_size) and
             read_reverse(*state.fastq_rev, chunk.merge_data[static_cast<std::size_t>(count)]))
        {
          ++count;
        }
      lock.lock();
      chunk.reverse_count = count;
      chunk.reverse_ready = true;
      state.chunk_reverse_next = (state.chunk_reverse_next + 1) % state.chunk_count;
      cond_chunks.notify_all();
      if (count < chunk_size)
        {
          return;
        }
    }
}


/* Read a chunk of pairs: the forward records here, while the reverse
   reader thread reads the reverse ones. Parsing both inputs on one thread
   was the bound of the whole command from 8 threads on (1.48 of 1.50 s).
   Each side reads until the chunk is full or its input stops (at its end
   or on a parse error, deferred for that purpose); the pairs are then
   those both sides read, and where the inputs stop is judged as the
   sequential read_pair() would have met it: the input that stopped first
   decides, the forward one on a tie, as it is read first. Called with the
   chunk lock released; returns the number of pairs read, or -1 if the pool
   stopped while waiting for the reverse records. */
auto read_chunk_concurrently(struct mergepairs_cli_state_s & state, struct chunk_s & chunk,
                             std::unique_lock<std::mutex> & lock,
                             std::condition_variable & cond_chunks) -> int
{
  auto fwd_count = 0;
  while ((fwd_count < chunk_size) and
         read_forward(*state.fastq_fwd, chunk.merge_data[static_cast<std::size_t>(fwd_count)]))
    {
      ++fwd_count;
    }

  lock.lock();
  while (not (chunk.reverse_ready or state.finished_all))
    {
      cond_chunks.wait(lock);
    }
  if (not chunk.reverse_ready)
    {
      lock.unlock();
      return -1;
    }
  /* reset here, while the chunk is still empty: the reverse reader skips it
     until it has been written and emptied again */
  chunk.reverse_ready = false;
  auto const rev_count = chunk.reverse_count;
  lock.unlock();

  auto const pairs = std::min(fwd_count, rev_count);
  for (auto & a_read_pair : make_span(chunk.merge_data).first(static_cast<std::size_t>(pairs)))
    {
      finish_pair(state, a_read_pair);
    }

  if (fwd_count > rev_count)
    {
      /* the reverse input stopped first: a forward read has no mate (the
         reverse reader has stopped, so its handle can be read here) */
      auto const reason = state.fastq_rev->get_error() ?
        MergeAbortReason::reverse_parse_error : MergeAbortReason::more_fwd_than_rev;
      state.abort.request(reason, 0, vsearch::QualityLocation{});
    }
  else if (fwd_count < chunk_size)
    {
      /* the forward input stopped, at its end or on an error */
      if (state.fastq_fwd->get_error())
        {
          state.abort.request(MergeAbortReason::forward_parse_error, 0,
                              vsearch::QualityLocation{});
        }
      /* the reverse input read past it: it has more reads. Otherwise it
         stopped at the same record, and what follows it is checked after
         the pool, as in the sequential case. */
      state.rev_surplus = (rev_count > fwd_count);
    }
  return pairs;
}


auto keep_or_discard(struct mergepairs_cli_state_s & state, merge_data_t const & a_read_pair) -> void
{
  if (a_read_pair.merged)
    {
      keep(state, a_read_pair);
    }
  else
    {
      discard(state, a_read_pair);
    }

  /* after the branch, not before it: the relabel= field needs this pair's
     ordinal, and keep() is what advances it. This runs from
     chunk_perform_write(), which takes the chunks in order and the pairs
     within a chunk in order, so the file is in input order at any --threads
     value. */
  if (state.fp_tabbedout != nullptr)
    {
      write_tabbedout_line(state, a_read_pair);
    }
}


inline auto chunk_perform_read(struct mergepairs_cli_state_s & state,
                               std::unique_lock<std::mutex> & lock,
                               std::condition_variable & cond_chunks) -> void
{
  while ((not state.finished_reading) and (state.chunks[static_cast<std::size_t>(state.chunk_read_next)].state == State::empty))
    {
      lock.unlock();
      state.progress->update(state.fastq_fwd->get_position());
      auto r = 0;
      if (state.concurrent_reading)
        {
          r = read_chunk_concurrently(state, state.chunks[static_cast<std::size_t>(state.chunk_read_next)],
                                      lock, cond_chunks);
          if (r < 0)
            {
              /* the pool stopped (finished_all) while this chunk waited for
                 its reverse records */
              lock.lock();
              return;
            }
        }
      else
        {
          while ((r < chunk_size) and
                 read_pair(state, state.chunks[static_cast<std::size_t>(state.chunk_read_next)].merge_data[static_cast<std::size_t>(r)]))
            {
              ++r;
            }
        }
      state.chunks[static_cast<std::size_t>(state.chunk_read_next)].size = r;
      lock.lock();
      state.pairs_read += r;
      if (r > 0)
        {
          state.chunks[static_cast<std::size_t>(state.chunk_read_next)].state = State::filled;
          state.chunk_read_next = (state.chunk_read_next + 1) % state.chunk_count;
        }
      if (r < chunk_size)
        {
          state.finished_reading = true;
          if (state.pairs_written >= state.pairs_read)
            {
              state.finished_all = true;
            }
        }
      cond_chunks.notify_all();
    }
}


inline auto chunk_perform_write(struct mergepairs_cli_state_s & state,
                                std::unique_lock<std::mutex> & lock,
                                std::condition_variable & cond_chunks) -> void
{
  while (state.chunks[static_cast<std::size_t>(state.chunk_write_next)].state == State::processed)
    {
      /* chunk_write_next only moves at the end of this body, so one reference
         stands for the five subscripts this loop used to repeat */
      auto & chunk = state.chunks[static_cast<std::size_t>(state.chunk_write_next)];
      lock.unlock();
      for (auto const & a_read_pair :
             make_view(chunk.merge_data).first(static_cast<std::size_t>(chunk.size)))
        {
          keep_or_discard(state, a_read_pair);
        }
      lock.lock();
      state.pairs_written += chunk.size;
      chunk.state = State::empty;
      if (state.finished_reading and (state.pairs_written >= state.pairs_read))
        {
          state.finished_all = true;
        }
      state.chunk_write_next = (state.chunk_write_next + 1) % state.chunk_count;
      cond_chunks.notify_all();
    }
}


inline auto chunk_perform_process(struct mergepairs_cli_state_s & state,
                                  struct kh_handle_s & kmerhash,
                                  std::unique_lock<std::mutex> & lock,
                                  std::condition_variable & cond_chunks) -> void
{
  auto const chunk_current = state.chunk_process_next;
  if (state.chunks[static_cast<std::size_t>(chunk_current)].state == State::filled)
    {
      state.chunks[static_cast<std::size_t>(chunk_current)].state = State::inprogress;
      state.chunk_process_next = (chunk_current + 1) % state.chunk_count;
      cond_chunks.notify_all();
      lock.unlock();
      auto & chunk = state.chunks[static_cast<std::size_t>(chunk_current)];
      for (auto & a_read_pair :
             make_span(chunk.merge_data).first(static_cast<std::size_t>(chunk.size)))
        {
          if (state.abort.aborted())
            {
              break;
            }
          process(a_read_pair, kmerhash, state.tables, state.parameters);
          /* the merge core flags an out-of-range FASTQ quality on the pair rather
             than touching pool state; turn it into a cooperative abort here */
          if (a_read_pair.quality_out_of_range)
            {
              state.abort.request(a_read_pair.abort_reason, a_read_pair.abort_value,
                                  a_read_pair.abort_location);
            }
        }
      lock.lock();
      state.chunks[static_cast<std::size_t>(chunk_current)].state = State::processed;
      cond_chunks.notify_all();
    }
}


auto pair_worker(struct mergepairs_cli_state_s & state,
                 uint64_t const t,
                 std::mutex & mutex_chunks,
                 std::condition_variable & cond_chunks) -> void
{
  /* new */

  struct kh_handle_s kmerhash;

  std::unique_lock<std::mutex> lock(mutex_chunks);

  while (not state.finished_all)
    {
      /* a worker hit an out-of-range quality value: stop the whole pool.
         finished_all is set under the lock so the wait predicates below
         (which test it) release, and notify_all wakes any sleepers. The
         error is reported from the main thread in pair_all() after join. */
      if (state.abort.aborted())
        {
          state.finished_all = true;
          cond_chunks.notify_all();
          break;
        }

      if (state.worker_threads == 1)
        {
          /* One thread does it all */
          chunk_perform_read(state, lock, cond_chunks);
          chunk_perform_process(state, kmerhash, lock, cond_chunks);
          chunk_perform_write(state, lock, cond_chunks);
        }
      else if (state.worker_threads == 2)
        {
          if (t == 0)
            {
              /* first thread reads and processes */
              while (not
                     (
                      state.finished_all
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_process_next)].state == State::filled)
                      or
                      ((not state.finished_reading) and
                       state.chunks[static_cast<std::size_t>(state.chunk_read_next)].state == State::empty)))
                {
                  cond_chunks.wait(lock);
                }

              chunk_perform_read(state, lock, cond_chunks);
              chunk_perform_process(state, kmerhash, lock, cond_chunks);
            }
          else /* t == 1 */
            {
              /* second thread writes and processes */
              while (not
                     (
                      state.finished_all
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_process_next)].state == State::filled)
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_write_next)].state == State::processed)
                      )
                     )
                {
                  cond_chunks.wait(lock);
                }

              chunk_perform_write(state, lock, cond_chunks);
              chunk_perform_process(state, kmerhash, lock, cond_chunks);
            }
        }
      else
        {
          if (t == 0)
            {
              /* first thread reads and processes */
              while (not
                     (
                      state.finished_all
                      or
                      ((not state.finished_reading) and
                       (state.chunks[static_cast<std::size_t>(state.chunk_read_next)].state == State::empty))
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_process_next)].state == State::filled)
                      )
                     )
                {
                  cond_chunks.wait(lock);
                }

              chunk_perform_read(state, lock, cond_chunks);
              chunk_perform_process(state, kmerhash, lock, cond_chunks);
            }
          else if (t == static_cast<uint64_t>(state.worker_threads) - 1)
            {
              /* last thread writes and processes */
              while (not
                     (
                      state.finished_all
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_write_next)].state == State::processed)
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_process_next)].state == State::filled)
                      )
                     )
                {
                  cond_chunks.wait(lock);
                }

              chunk_perform_write(state, lock, cond_chunks);
              chunk_perform_process(state, kmerhash, lock, cond_chunks);
            }
          else
            {
              /* the other threads are only processing */
              while (not
                     (
                      state.finished_all
                      or
                      (state.chunks[static_cast<std::size_t>(state.chunk_process_next)].state == State::filled)
                      )
                     )
                {
                  cond_chunks.wait(lock);
                }

              chunk_perform_process(state, kmerhash, lock, cond_chunks);
            }
        }
    }

  /* mutex_chunks released by RAII on return */
}


auto pair_all(struct mergepairs_cli_state_s & state) -> void
{
  /* prepare chunks */

  state.chunk_count = static_cast<int>(chunk_factor * state.parameters.opt_threads);
  state.chunk_read_next = 0;
  state.chunk_process_next = 0;
  state.chunk_write_next = 0;

  /* state.abort starts cleared (fresh per-run member), so there is no
     cross-session abort state to reset here. */

  state.chunks.resize(static_cast<std::size_t>(state.chunk_count));

  /* The chunk mutex and condition variable are locals (not file scope) so
     their lifetime is scoped to the worker pool. Combined with the
     cooperative abort (see MergeAbort), no worker ever calls std::exit():
     the only exit happens in state.abort.report() on the main thread after
     ThreadRunner has joined every worker, so the condition variable is
     never destroyed (or left) with waiters present. */
  std::mutex mutex_chunks;
  std::condition_variable cond_chunks;

  /* with enough threads, a reverse reader of its own (see
     read_reverse_ahead); its parse errors, and the forward reader's, are
     deferred so that they are judged in input order and reported from
     here, after the pool has joined */
  auto const compressed = state.fastq_fwd->is_compressed() or state.fastq_rev->is_compressed();
  state.concurrent_reading = (state.parameters.opt_threads >=
                              (compressed ? concurrent_reading_threads_compressed :
                               concurrent_reading_threads));
  state.worker_threads = state.parameters.opt_threads - (state.concurrent_reading ? 1 : 0);
  std::thread rev_reader;
  if (state.concurrent_reading)
    {
      state.fastq_fwd->enable_deferred_errors();
      state.fastq_rev->enable_deferred_errors();
      rev_reader = std::thread([&state, &mutex_chunks, &cond_chunks]() -> void {
        read_reverse_ahead(state, mutex_chunks, cond_chunks);
      });
    }

  /* run the worker pool; the workers coordinate through mutex_chunks and
     cond_chunks until all chunks have been read, processed and written */
  {
    ThreadRunner threadrunner(static_cast<std::size_t>(state.worker_threads),
                              [&state, &mutex_chunks, &cond_chunks](uint64_t const nth_thread) -> void {
                                pair_worker(state, nth_thread, mutex_chunks, cond_chunks);
                              });
    threadrunner.run();
  }
  if (rev_reader.joinable())
    {
      /* it returns by itself once its input stopped, or once finished_all
         is set, which the pool does before it ends */
      rev_reader.join();
    }

  /* all workers have joined; if one hit an out-of-range quality value,
     report it and exit now, single-threaded, so the message reliably
     reaches stderr and the --log file and no stdio teardown races a live
     worker thread */
  if (state.abort.aborted(std::memory_order_seq_cst))
    {
      state.abort.report(state.parameters, *state.fastq_fwd, *state.fastq_rev);
    }
}


auto print_stats(struct mergepairs_cli_state_s const & state, std::FILE * output_handle) -> void
{
  /* read-only aliases for the counters used repeatedly below; the
     single-use counters are referenced as state.<member> directly */
  auto const & total = state.total;
  auto const & merged = state.merged;
  auto const & notmerged = state.notmerged;
  auto const & sum_fragment_length = state.sum_fragment_length;
  auto const & sum_errors_fwd = state.sum_errors_fwd;
  auto const & sum_errors_rev = state.sum_errors_rev;

  fprint_integer(output_handle, total, 10);
  fprint(output_handle, "  Pairs\n");

  fprint_integer(output_handle, merged, 10);
  fprint(output_handle, "  Merged");
  if (total > 0)
    {
      fprint(output_handle, " (");
      std::fprintf(output_handle, "%.1lf", 100.0 * static_cast<double>(merged) / static_cast<double>(total));
      fprint(output_handle, "%)");
    }
  fprint(output_handle, '\n');

  fprint_integer(output_handle, notmerged, 10);
  fprint(output_handle, "  Not merged");
  if (total > 0)
    {
      fprint(output_handle, " (");
      std::fprintf(output_handle, "%.1lf", 100.0 * static_cast<double>(notmerged) / static_cast<double>(total));
      fprint(output_handle, "%)");
    }
  fprint(output_handle, '\n');

  if (notmerged > 0)
    {
      fprint(output_handle, "\nPairs that failed merging due to various reasons:\n");
    }

  if (state.failed_minlen != 0U)
    {
      fprint_integer(output_handle, state.failed_minlen, 10);
      fprint(output_handle, "  reads too short (after truncation)\n");
    }

  if (state.failed_maxlen != 0U)
    {
      fprint_integer(output_handle, state.failed_maxlen, 10);
      fprint(output_handle, "  reads too long (after truncation)\n");
    }

  if (state.failed_maxns != 0U)
    {
      fprint_integer(output_handle, state.failed_maxns, 10);
      fprint(output_handle, "  too many N's\n");
    }

  if (state.failed_nokmers != 0U)
    {
      fprint_integer(output_handle, state.failed_nokmers, 10);
      fprint(output_handle, "  too few kmers found on same diagonal\n");
    }

  if (state.failed_repeat != 0U)
    {
      fprint_integer(output_handle, state.failed_repeat, 10);
      fprint(output_handle, "  multiple potential alignments\n");
    }

  if (state.failed_maxdiffs != 0U)
    {
      fprint_integer(output_handle, state.failed_maxdiffs, 10);
      fprint(output_handle, "  too many differences\n");
    }

  if (state.failed_maxdiffpct != 0U)
    {
      fprint_integer(output_handle, state.failed_maxdiffpct, 10);
      fprint(output_handle, "  too high percentage of differences\n");
    }

  if (state.failed_minscore != 0U)
    {
      fprint_integer(output_handle, state.failed_minscore, 10);
      fprint(output_handle, "  alignment score too low, or score drop too high\n");
    }

  if (state.failed_minovlen != 0U)
    {
      fprint_integer(output_handle, state.failed_minovlen, 10);
      fprint(output_handle, "  overlap too short\n");
    }

  if (state.failed_maxee != 0U)
    {
      fprint_integer(output_handle, state.failed_maxee, 10);
      fprint(output_handle, "  expected error too high\n");
    }

  if (state.failed_minmergelen != 0U)
    {
      fprint_integer(output_handle, state.failed_minmergelen, 10);
      fprint(output_handle, "  merged fragment too short\n");
    }

  if (state.failed_maxmergelen != 0U)
    {
      fprint_integer(output_handle, state.failed_maxmergelen, 10);
      fprint(output_handle, "  merged fragment too long\n");
    }

  if (state.failed_staggered != 0U)
    {
      fprint_integer(output_handle, state.failed_staggered, 10);
      fprint(output_handle, "  staggered read pairs\n");
    }

  fprint(output_handle, '\n');

  if (total > 0)
    {
      fprint(output_handle, "Statistics of all reads:\n");

      auto const mean_read_length = state.sum_read_length / (2.0 * state.pairs_read);

      std::fprintf(output_handle, "%10.2f", mean_read_length);
      fprint(output_handle, "  Mean read length\n");
    }

  if (merged > 0)
    {
      fprint(output_handle, '\n');

      fprint(output_handle, "Statistics of merged reads:\n");

      auto const mean = sum_fragment_length / static_cast<double>(merged);

      std::fprintf(output_handle, "%10.2f", mean);
      fprint(output_handle, "  Mean fragment length\n");

      auto const stdev = std::sqrt((state.sum_squared_fragment_length
                               - (2.0 * mean * sum_fragment_length)
                               + (mean * mean * static_cast<double>(merged)))
                              / (static_cast<double>(merged) + 0.0));

      std::fprintf(output_handle, "%10.2f", stdev);
      fprint(output_handle, "  Standard deviation of fragment length\n");

      std::fprintf(output_handle, "%10.2f", state.sum_ee_fwd / static_cast<double>(merged));
      fprint(output_handle, "  Mean expected error in forward sequences\n");

      std::fprintf(output_handle, "%10.2f", state.sum_ee_rev / static_cast<double>(merged));
      fprint(output_handle, "  Mean expected error in reverse sequences\n");

      std::fprintf(output_handle, "%10.2f", state.sum_ee_merged / static_cast<double>(merged));
      fprint(output_handle, "  Mean expected error in merged sequences\n");

      std::fprintf(output_handle, "%10.2f", 1.0 * static_cast<double>(sum_errors_fwd) / static_cast<double>(merged));
      fprint(output_handle, "  Mean observed errors in merged region of forward sequences\n");

      std::fprintf(output_handle, "%10.2f", 1.0 * static_cast<double>(sum_errors_rev) / static_cast<double>(merged));
      fprint(output_handle, "  Mean observed errors in merged region of reverse sequences\n");

      std::fprintf(output_handle, "%10.2f", 1.0 * static_cast<double>(sum_errors_fwd + sum_errors_rev) / static_cast<double>(merged));
      fprint(output_handle, "  Mean observed errors in merged region\n");
    }
}
}  // anonymous namespace


auto fastq_mergepairs(struct Parameters const & parameters) -> void
{
  /* Per-invocation state, owned here and threaded through the worker pool and
     the output helpers (E4). Aliased by reference so the body below reads
     unchanged; the workers receive `state`, not file-static globals. */
  struct mergepairs_cli_state_s state(parameters);
  auto & fastq_fwd = state.fastq_fwd;
  auto & fastq_rev = state.fastq_rev;
  auto & fp_eetabbedout = state.fp_eetabbedout;

  /* fatal error if specified overlap is too small */

  if (parameters.opt_fastq_minovlen < 5)
    {
      fatal("Overlap specified with --fastq_minovlen must be at least 5");
    }

  /* The short-overlap relaxation of the merge-acceptance thresholds is derived
     inside optimize() from parameters.opt_fastq_minovlen (threaded through the
     worker pool), so nothing to set here. */

  /* open input files */

  fastq_fwd = fastq_open(parameters.input_filename, parameters);
  fastq_rev = fastq_open(parameters.opt_reverse, parameters);

  /* open output files */

  state.merged_out.fastq = open_optional_output_file(parameters.opt_fastqout, OutputOption{"--fastqout"});
  state.merged_out.fasta = open_optional_output_file(parameters.opt_fastaout, OutputOption{"--fastaout"});
  state.notmerged_fwd_out.fastq = open_optional_output_file(parameters.opt_fastqout_notmerged_fwd, OutputOption{"--fastqout_notmerged_fwd"});
  state.notmerged_rev_out.fastq = open_optional_output_file(parameters.opt_fastqout_notmerged_rev, OutputOption{"--fastqout_notmerged_rev"});
  state.notmerged_fwd_out.fasta = open_optional_output_file(parameters.opt_fastaout_notmerged_fwd, OutputOption{"--fastaout_notmerged_fwd"});
  state.notmerged_rev_out.fasta = open_optional_output_file(parameters.opt_fastaout_notmerged_rev, OutputOption{"--fastaout_notmerged_rev"});
  OutputFileHandle eetabbedout_handle = open_optional_output_file(parameters.opt_eetabbedout, OutputOption{"--eetabbedout"});
  fp_eetabbedout = eetabbedout_handle.get();
  OutputFileHandle tabbedout_handle = open_optional_output_file(parameters.opt_tabbedout, OutputOption{"--tabbedout"});
  state.fp_tabbedout = tabbedout_handle.get();

  /* precompute merged quality values */

  state.tables = precompute_qual(parameters);

  /* main */

  uint64_t const filesize = fastq_fwd->get_size();
  {
    Progress progress("Merging reads", filesize, parameters);
    state.progress = &progress;

    if (not fastq_fwd->is_empty_input())
      {
        pair_all(state);
      }
    state.progress = nullptr;  // clear before the Progress it points to is destroyed
  }

  /* the concurrent reader may have read past the forward end (rev_surplus),
     or stopped on a deferred parse error where the forward input ended */
  if (state.rev_surplus)
    {
      fatal("More reverse reads than forward reads");
    }
  if (fastq_rev->get_error())
    {
      fatal(fastq_rev->get_errmsg());
    }
  if (fastq_rev->next(HeaderTruncation::at_first_blank, Mapping::upcase))
    {
      fatal("More reverse reads than forward reads");
    }

  /* --quiet suppresses the stderr report, as documented and as
     fastq_filter and fastq_join already do */
  if (not parameters.opt_quiet) {
    print_stats(state, stderr);
  }
  /* ...and the log gets its own copy, like every other command. This used to
     be an "else if" on the stderr branch, so --log *replaced* stderr rather
     than duplicating it and the report left stderr entirely -- which neither
     of the two commands cited above does, and which --log is not documented
     to do. See DONE_20260824_report_destinations.md, shape 7. */
  if (parameters.fp_log != nullptr) {
    print_stats(state, parameters.fp_log);
  }

  /* clean up */

  /* reset() is a no-op on an empty handle, so unopened outputs need
     no guard. */
  tabbedout_handle.reset();
  eetabbedout_handle.reset();
  state.notmerged_rev_out.fasta.reset();
  state.notmerged_fwd_out.fasta.reset();
  state.notmerged_rev_out.fastq.reset();
  state.notmerged_fwd_out.fastq.reset();
  state.merged_out.fasta.reset();
  state.merged_out.fastq.reset();

  fastq_rev->report_stripped_warning(parameters);
  fastq_rev = nullptr;
  fastq_fwd->report_stripped_warning(parameters);
  fastq_fwd = nullptr;
}
