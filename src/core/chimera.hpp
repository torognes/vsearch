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

#pragma once

#include "core/query_record.hpp"  // struct query_record_s
#include "utils/span.hpp"  // Span
#include "utils/view.hpp"  // View
#include <array>
#include <cstdint>  // std::uint8_t

constexpr auto maxparents = 20; /* max, could be fewer */

/* capacity of the label fields below, terminator included */
constexpr auto chimera_label_capacity = 1024;

/* === Library API for embedding chimera detection === */

/* Which of the five chimera algorithms a detection run uses. They differ in
   where the candidate parents come from (a separate --db reference for
   uchime_ref, the sequences already processed for the four de-novo modes), in
   the scoring rule, in the output options they honour, and in what the log
   records.

   The CLI engine used to tell them apart by asking which opt_<command> pointer
   was non-null. A library caller sets no command option, so the caller states
   its mode instead -- the same reasoning as QualityOrigin (parameters.hpp) and
   Derep_mode (derep_internal.hpp). This is what a library caller used to say
   by setting opt_chimeras_denovo to a non-null value. */
enum struct ChimeraMode : std::uint8_t {
  uchime_ref, uchime_denovo, uchime2_denovo, uchime3_denovo, chimeras_denovo
};

/* De-novo detection: the four modes that draw their candidate parents from the
   sequences already processed, rather than from the separate --db reference
   that --uchime_ref searches. */
inline auto chimera_is_denovo(ChimeraMode const mode) -> bool {
  return mode != ChimeraMode::uchime_ref;
}

/* --abskew defaults, read by the command line (cli.cc) and by the library
   path (chimera.cpp), which has no options_selected vector and takes a value
   below the allowed minimum as "not set". */
constexpr auto abskew_minimum = 1.0;
constexpr auto abskew_default = 2.0;
constexpr auto abskew_default_uchime3 = 16.0;
constexpr auto abskew_default_chimeras_denovo = 1.0;
static_assert(abskew_default >= abskew_minimum, "abskew default below its minimum");
static_assert(abskew_default_uchime3 >= abskew_minimum, "abskew default below its minimum");
static_assert(abskew_default_chimeras_denovo >= abskew_minimum, "abskew default below its minimum");

inline auto default_abskew(ChimeraMode const mode) noexcept -> double {
  switch (mode)
    {
    case ChimeraMode::uchime3_denovo:
      return abskew_default_uchime3;
    case ChimeraMode::chimeras_denovo:
      return abskew_default_chimeras_denovo;
    case ChimeraMode::uchime_ref:
    case ChimeraMode::uchime_denovo:
    case ChimeraMode::uchime2_denovo:
    default:
      return abskew_default;
    }
}

/* Range checks of the uchime scoring options: --xn and --dn, and also
   --mindiffs, --mindiv and --minh in the modes that read them (all but
   uchime2_denovo and uchime3_denovo). Shared by the command line (cli.cc) and
   the library (chimera_detect_thread_init), which has no other check of these
   values. Not noexcept: an out-of-range value is fatal(), which throws in a
   library session. */
auto chimera_validate_parameters(struct Parameters const & parameters,
                                 ChimeraMode mode) -> void;

/* Result of chimera detection for a single query.
   Fields match vsearch's --uchimeout 18-column format.
   For non-chimeric results (flag='N'), only query_label and flag are
   populated; all other fields are zero.
   Labels may be silently truncated to 1023 characters. */
struct chimera_result_s {
  double score;               /* h-score */
  std::array<char, chimera_label_capacity> query_label;     /* query header (may truncate) */
  std::array<char, chimera_label_capacity> parent_a_label;  /* parent A header (or empty if none) */
  std::array<char, chimera_label_capacity> parent_b_label;  /* parent B header (or empty if none) */
  std::array<char, chimera_label_capacity> closest_parent_label; /* closest parent header */
  double id_query_model;      /* query-to-model identity % */
  double id_query_a;          /* query-to-parentA identity % */
  double id_query_b;          /* query-to-parentB identity % */
  double id_a_b;              /* parentA-to-parentB identity % */
  double id_query_top;        /* query-to-closest-parent identity % */
  int left_yes, left_no, left_abstain;
  int right_yes, right_no, right_abstain;
  double divergence;
  char flag;                  /* 'Y', 'N', or '?' */
};

struct chimera_info_s;

/* Allocate an opaque chimera_info_s on the heap.
   Callers that cannot see the full struct definition use this
   instead of stack/member allocation. Free with chimera_info_free(). */
auto chimera_info_alloc() -> struct chimera_info_s *;

/* Free a chimera_info_s allocated by chimera_info_alloc().
   Does NOT call chimera_detect_cleanup — call that first if init was called. */
auto chimera_info_free(struct chimera_info_s * ci) -> void;

/* === Session-level initialization (call once per session) === */

/* Initialize chimera detection session. Call once after DB is loaded and
   indexed, before creating per-thread handles; the db + dbindex must be loaded
   and indexed.
   No longer mutates any global: the chimera-detection knobs (opt_maxaccepts,
   opt_maxrejects, opt_id, opt_weak_id, and denovo-only opt_self, opt_selfid,
   opt_maxsizeratio) are applied to a per-thread copy in
   chimera_detect_thread_init and read by the detection core through that copy.
   Kept as a stable API symbol. */
auto chimera_session_init(struct Parameters const & parameters) -> void;

/* Destroy static mutexes. Call once after all per-thread handles are
   cleaned up. */
auto chimera_session_cleanup() -> void;

/* === Per-thread initialization (call once per thread) === */

/* Initialize per-thread chimera working state: SIMD aligners, k-mer
   finders, working buffers. Safe to call for multiple ci instances
   after chimera_session_init(). ci must not be shared across threads.
   parameters: the configured Parameters (stored in ci for the detection
   core to read; must outlive ci).
   dbindex: the k-mer index to search (installed on ci's si's; must outlive ci).
   db: the sequence database to query (installed on ci; must outlive ci).
   mode: which of the five chimera algorithms to run. Defaults to uchime_ref,
   the reference-based detection this API has always documented as its
   behaviour; pass ChimeraMode::chimeras_denovo for the de-novo algorithm that
   used to be selected by setting opt_chimeras_denovo. */
auto chimera_detect_thread_init(struct chimera_info_s * ci, struct Parameters const & parameters,
                                struct Dbindex const & dbindex, struct Database const & db,
                                ChimeraMode mode = ChimeraMode::uchime_ref) -> void;

/* Free per-thread resources allocated by chimera_detect_thread_init. */
auto chimera_detect_thread_cleanup(struct chimera_info_s * ci) -> void;

/* === Convenience wrappers (single-threaded use) === */

/* Convenience: chimera_session_init() + chimera_detect_thread_init(ci).
   Use when only one chimera_info_s exists per session. */
auto chimera_detect_init(struct chimera_info_s * ci, struct Parameters const & parameters,
                         struct Dbindex const & dbindex, struct Database const & db,
                         ChimeraMode mode = ChimeraMode::uchime_ref) -> void;

/* Detect chimera for a single query sequence.
   Supports both uchime_ref and uchime_denovo modes (selected by ci->mode, which
   chimera_detect_thread_init sets to ChimeraMode::uchime_ref).
   ci: per-thread working state (from chimera_detect_init). NOT thread-safe if shared.
   query: the query's header, sequence (DNA, uppercase) and abundance (1 for
   uchime_ref, the actual count for uchime_denovo). Neither view need be
   null-terminated, but both must outlive the call.
   result: output struct populated on return.
   Returns 0 on success. */
auto chimera_detect_single(struct chimera_info_s * ci,
                           struct query_record_s const & query,
                           struct chimera_result_s * result) -> int;

/* Convenience: chimera_detect_thread_cleanup(ci) + chimera_session_cleanup().
   Tears down BOTH per-thread and session-level state.
   Use when only one chimera_info_s exists per session. */
auto chimera_detect_cleanup(struct chimera_info_s * ci) -> void;


/* === Batch chimera detection API === */

/* Detect chimeras for a batch of queries.
   Internally parallelizes across opt_threads.
   Manages session init/cleanup internally — caller must NOT call
   chimera_session_init/cleanup around this function.
   NOT safe to call concurrently with any other chimera API call.
   In a VsearchSession, the worker threads and the per-thread chimera state
   are created at the first call and reused by the next ones, as long as
   parameters, dbindex, db, mode and opt_threads stay the same (the threads
   are shared with search_batch and cluster_assign_batch); they are
   released when the session ends. Called from a thread with no session, it
   creates and destroys them at each call.
   Requires: parameters configured (same one passed to the VsearchSession
   constructor), database loaded and indexed.
   results: caller-allocated span of queries.size() elements (checked by
   assertion). */
auto chimera_detect_batch(struct Parameters const & parameters,
                          struct Dbindex const & dbindex,
                          struct Database const & db,
                          View<struct query_record_s> queries,
                          Span<struct chimera_result_s> results,
                          ChimeraMode mode = ChimeraMode::uchime_ref) -> void;
