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

#include "cli.h"
#include "vsearch.hpp"
#include "parameters.hpp"  // parameters_resolve_derived, parameters_validate, validate_thread_count, QualityOrigin, fastq_output_offset, resolve_fastq_qmaxout
#include "os/system.hpp"  // system_get_available_cores
#include "core/buffer_headroom.hpp"  // buffer_headroom
#include "core/chimera.hpp"  // abskew_minimum, abskew_default*, ChimeraMode, chimera_validate_parameters
#include "core/identity_definition.hpp"  // IdentityDefinition
#include "core/mask.hpp"  // Masking
#include "utils/decimal_digits.hpp"  // decimal::Buffer, decimal::to_decimal
#include "utils/print_view.hpp"  // fprint
#include "utils/userfields.hpp"  // parse_userfields_arg
#include "utils/ascii_case.hpp"  // is_digit
#include "utils/compare_strings_nocase.hpp"  // are_same_string
#include "utils/fatal.hpp"  // fatal
#include "utils/quality_encoding.hpp"  // sanger_ascii_offset
#include "utils/sample_identifier.hpp"  // vsearch::sample_identifier
#include "utils/warn.hpp"  // vsearch::warn
#include <algorithm>  // std::count, std::any_of
#include <array>
#include <getopt.h>  // getopt_long_only, optarg, optind, opterr, struct option
#include <cassert>  // assert
#include <cerrno>  // errno, ERANGE
#include <cmath>  // std::isfinite
#include <cstdint>  // int64_t
#include <cstdio>  // fprintf, stderr, stdout
#include <cstdlib>  // exit, EXIT_FAILURE
#include <cstring>  // std::strlen
#include <string>  // std::string, std::to_string
                    // option (no_argument, required_argument)
#ifdef __NetBSD__
/* Alters behavior, but NetBSD 7 does not have getopt_long_only() */
#define getopt_long_only getopt_long
#endif
#include <limits>  // std::numeric_limits
#include <unistd.h>  // isatty, fileno


// anonymous namespace: limit visibility and usage to this translation unit
namespace {

  // performance: lambda compiles to a single x86-64 instruction (shr al, 7),
  // equivalent to (c & ~0x7F) == 0
  auto is_not_ASCII(std::string const & user_string) -> bool {
    static constexpr auto ascii_max = static_cast<unsigned char>(std::numeric_limits<signed char>::max());
    auto is_not_in_range = [](char const user_char) -> bool {
      auto const unsigned_user_char = static_cast<unsigned char>(user_char);
      return (unsigned_user_char > ascii_max);
    };
    return std::any_of(user_string.begin(), user_string.end(), is_not_in_range);
  }

  auto args_get_ee_cutoffs(char const * arg, struct Parameters & parameters) -> void
  {
    /* get comma-separated list of floating point numbers */
    /* save in parameters.opt_ee_cutoffs */

    parameters.opt_ee_cutoffs.clear();

    char const * cursor = arg;
    while (true)
      {
        errno = 0;
        char * end_of_number = nullptr;
        auto const val = std::strtod(cursor, &end_of_number);

        if ((end_of_number == cursor) or (errno == ERANGE) or
            (not std::isfinite(val)) or (val <= 0.0))
          {
            fatal("Invalid arguments to ee_cutoffs");
          }

        parameters.opt_ee_cutoffs.push_back(val);

        cursor = end_of_number;

        if (*cursor == ',')
          {
            ++cursor;
          }
        else if (*cursor == '\0')
          {
            break;
          }
        else
          {
            fatal("Invalid arguments to ee_cutoffs");
          }
      }
  }


  /* one integer of the --length_cutoffs grammar. Rejects leading whitespace,
     which std::strtoll would otherwise skip, and any value outside the int
     range, which the former "%d" conversion could not report: an integer that
     does not fit is undefined behaviour for the scanf family. */
  auto read_length_cutoff(char const * & cursor, int & value) -> bool
  {
    static constexpr auto decimal_base = 10;
    if ((*cursor != '+') and (*cursor != '-') and (not is_digit(*cursor)))
      {
        return false;
      }
    errno = 0;
    char * end_of_number = nullptr;
    auto const scanned = std::strtoll(cursor, &end_of_number, decimal_base);
    if ((end_of_number == cursor) or (errno == ERANGE) or
        (scanned < std::numeric_limits<int>::min()) or
        (scanned > std::numeric_limits<int>::max()))
      {
        return false;
      }
    value = static_cast<int>(scanned);
    cursor = end_of_number;
    return true;
  }


  /* "shortest,longest,increment", where longest may be '*' for no limit.
     No whitespace is accepted anywhere. The former std::sscanf tolerated it
     wherever a %d conversion began, so "1,*, 10" parsed while "1, *, 10" did
     not -- an artefact of the format string rather than a documented grammar. */
  auto parse_length_cutoffs(char const * arg, int & shortest, int & longest,
                            int & increment) -> bool
  {
    auto const * cursor = arg;
    if (not read_length_cutoff(cursor, shortest)) { return false; }
    if (*cursor != ',') { return false; }
    cursor = std::next(cursor);

    if (*cursor == '*')
      {
        longest = std::numeric_limits<int>::max();
        cursor = std::next(cursor);
      }
    else if (not read_length_cutoff(cursor, longest))
      {
        return false;
      }

    if (*cursor != ',') { return false; }
    cursor = std::next(cursor);

    if (not read_length_cutoff(cursor, increment)) { return false; }
    return *cursor == '\0';
  }


  auto args_get_length_cutoffs(char const * arg, struct Parameters & parameters) -> void
  {
    /* get comma-separated list of 3 integers: */
    /* smallest, largest and increment. */
    /* second value may be * indicating no limit */
    /* save in length_cutoffs_{smallest,largest,increment} */

    int shortest = 0;
    int longest = 0;
    int increment = 0;
    if (not parse_length_cutoffs(arg, shortest, longest, increment))
      {
        fatal("Invalid arguments to length_cutoffs");
      }
    /* assigned only once the whole argument has parsed, so a rejected
       argument cannot leave the parameters half-written */
    parameters.opt_length_cutoffs_shortest = shortest;
    parameters.opt_length_cutoffs_longest = longest;
    parameters.opt_length_cutoffs_increment = increment;

    if ((parameters.opt_length_cutoffs_shortest < 1) or
        (parameters.opt_length_cutoffs_shortest > parameters.opt_length_cutoffs_longest) or
        (parameters.opt_length_cutoffs_increment < 1))
      {
        fatal("Invalid arguments to length_cutoffs");
      }
  }


  /* The SIMD aligner (search16, align_simd.cc) represents alignment scores in
     signed 16-bit cells (CELL == signed short). --match and --mismatch are
     stored verbatim in the score matrix, so they must fit a CELL. Gap penalties
     feed the block-seed value -(open + CDEPTH * ext) (CDEPTH == 4 in
     align_simd.cc) through a non-saturating narrowing cast, so bounding each
     penalty by SHRT_MAX / (1 + CDEPTH) keeps open + CDEPTH * ext within CELL
     range for any open/ext combination. Values outside these ranges would wrap
     silently and corrupt alignments, so they are rejected at parse time. The
     '*' (infinite) gap penalty is a documented sentinel and is left untouched
     here; its handling in the SIMD path is addressed separately. */
  constexpr auto max_alignment_score = int64_t{32767};  // SHRT_MAX
  constexpr auto max_gap_penalty = int64_t{32767 / (1 + 4)};  // SHRT_MAX / (1 + CDEPTH)


  auto args_get_gap_penalty_string(char const * arg, bool const is_open, struct Parameters & parameters) -> void
  {
    /* See http://www.drive5.com/usearch/manual/aln_params.html

       --gapopen *E/10I/1E/2L/3RQ/4RT/1IQ
       --gapext *E/10I/1E/2L/3RQ/4RT/1IQ

       integer or *
       followed by I, E, L, R, Q or T characters
       separated by /
       * means infinitely high (disallow)
       E=end
       I=interior
       L=left
       R=right
       Q=query
       T=target

       E cannot be combined with L or R

       We do not support floating point values. Therefore,
       all default score and penalties are multiplied by 2.

    */
    static constexpr auto max_penality = std::numeric_limits<int>::max();

    char const * cursor = arg;

    while (*cursor != '\0')
      {
        int pen = 0;
        bool is_infinite = false;

        static constexpr auto decimal_base = 10;
        errno = 0;
        char * end_of_number = nullptr;
        auto const scanned = std::strtoll(cursor, &end_of_number, decimal_base);

        if (end_of_number != cursor)
          {
            cursor = end_of_number;
            /* out of the int range is out of the penalty range either way, and
               the message below names the accepted range */
            pen = ((errno == ERANGE) or (scanned < 0) or (scanned > max_gap_penalty))
              ? -1
              : static_cast<int>(scanned);
            if ((pen < 0) or (pen > max_gap_penalty))
              {
                std::string const message =
                  "A finite gap penalty must be in the range 0 to "
                  + std::to_string(max_gap_penalty)
                  + "; use '*' to declare an infinite penalty";
                fatal(message);
              }
          }
        else if (*cursor == '*')
          {
            pen = max_penality;
            is_infinite = true;
            ++cursor;
          }
        else
          {
            fatal(std::string("Invalid gap penalty argument (")
                  + std::string(cursor)
                  + ")");
          }

        char const * q = cursor;

        int set_E = 0;
        int set_I = 0;
        int set_L = 0;
        int set_R = 0;
        int set_Q = 0;
        int set_T = 0;

        while ((*cursor != '\0') and (*cursor != '/'))
          {
            switch (*cursor)
              {
              case 'E':
                set_E = 1;
                break;
              case 'I':
                set_I = 1;
                break;
              case 'L':
                set_L = 1;
                break;
              case 'R':
                set_R = 1;
                break;
              case 'Q':
                set_Q = 1;
                break;
              case 'T':
                set_T = 1;
                break;
              default:
                fatal(std::string("Invalid char '")
                      + std::string(cursor, static_cast<std::size_t>(1))
                      + "' in gap penalty string");
                break;
              }
            ++cursor;
          }

        if (*cursor == '/')
          {
            ++cursor;
          }

        if ((set_E != 0) and ((set_L != 0) or (set_R != 0)))
          {
            fatal(std::string("Invalid gap penalty string (E and L or R) '")
                  + std::string(q)
                  + "'");
          }

        if (set_E != 0)
          {
            set_L = 1;
            set_R = 1;
          }

        /* if neither L, I, R nor E is specified, it applies to all */

        if ((set_L == 0) and (set_I == 0) and (set_R == 0))
          {
            set_L = 1;
            set_I = 1;
            set_R = 1;
          }

        /* if neither Q nor T is specified, it applies to both */

        if ((set_Q == 0) and (set_T == 0))
          {
            set_Q = 1;
            set_T = 1;
          }

        /* Each assignment also records whether the penalty is the '*'
           sentinel, so a later finite token in the same string (e.g. '*I/20I')
           clears it -- last token wins, matching the numeric penalty. */
        if (is_open)
          {
            if (set_Q != 0)
              {
                if (set_L != 0)
                  {
                    parameters.opt_gap_open_query_left = pen;
                    parameters.opt_gap_open_query_left_infinite = is_infinite;
                  }
                if (set_I != 0)
                  {
                    parameters.opt_gap_open_query_interior = pen;
                    parameters.opt_gap_open_query_interior_infinite = is_infinite;
                  }
                if (set_R != 0)
                  {
                    parameters.opt_gap_open_query_right = pen;
                    parameters.opt_gap_open_query_right_infinite = is_infinite;
                  }
              }
            if (set_T != 0)
              {
                if (set_L != 0)
                  {
                    parameters.opt_gap_open_target_left = pen;
                    parameters.opt_gap_open_target_left_infinite = is_infinite;
                  }
                if (set_I != 0)
                  {
                    parameters.opt_gap_open_target_interior = pen;
                    parameters.opt_gap_open_target_interior_infinite = is_infinite;
                  }
                if (set_R != 0)
                  {
                    parameters.opt_gap_open_target_right = pen;
                    parameters.opt_gap_open_target_right_infinite = is_infinite;
                  }
              }
          }
        else
          {
            if (set_Q != 0)
              {
                if (set_L != 0)
                  {
                    parameters.opt_gap_extension_query_left = pen;
                    parameters.opt_gap_extension_query_left_infinite = is_infinite;
                  }
                if (set_I != 0)
                  {
                    parameters.opt_gap_extension_query_interior = pen;
                    parameters.opt_gap_extension_query_interior_infinite = is_infinite;
                  }
                if (set_R != 0)
                  {
                    parameters.opt_gap_extension_query_right = pen;
                    parameters.opt_gap_extension_query_right_infinite = is_infinite;
                  }
              }
            if (set_T != 0)
              {
                if (set_L != 0)
                  {
                    parameters.opt_gap_extension_target_left = pen;
                    parameters.opt_gap_extension_target_left_infinite = is_infinite;
                  }
                if (set_I != 0)
                  {
                    parameters.opt_gap_extension_target_interior = pen;
                    parameters.opt_gap_extension_target_interior_infinite = is_infinite;
                  }
                if (set_R != 0)
                  {
                    parameters.opt_gap_extension_target_right = pen;
                    parameters.opt_gap_extension_target_right_infinite = is_infinite;
                  }
              }
          }
      }
  }


  /* std::strtoll rather than std::sscanf("%" SCNd64): an integer that does not
     fit is undefined behaviour for the scanf family, and the ERANGE relied on
     below to catch it is a glibc extension rather than something the standard
     promises -- which matters for the mingw runtime. strtoll is defined: it
     clamps and sets ERANGE. Leading whitespace and a leading '+' are still
     accepted, both skipping straight through strtoll as they did through
     sscanf; anything after the number is still rejected. */
  auto args_getlong(char const * arg) -> int64_t
  {
    static constexpr auto decimal_base = 10;
    errno = 0;
    char * end_of_number = nullptr;
    auto const value = std::strtoll(arg, &end_of_number, decimal_base);
    if ((end_of_number == arg)        // no digits at all, including an empty argument
        or (*end_of_number != '\0')   // trailing garbage
        or (errno == ERANGE))
      {
        fatal("Illegal option argument");
      }
    return static_cast<int64_t>(value);
  }


  /* --fastq_ascii and --fastq_asciiout: an offset must be 33 or 64, which is
     checked once all options are read (with its own message). The member is
     an int, so an argument beyond the int range is stored as an offset that
     check rejects, rather than wrapped into one it might accept
     (4294967329 would otherwise wrap to 33). */
  auto args_get_ascii_offset(char const * arg) -> int
  {
    static constexpr auto rejected_offset = 0;
    auto const value = args_getlong(arg);
    if ((value < std::numeric_limits<int>::min()) or (value > std::numeric_limits<int>::max()))
      {
        return rejected_offset;
      }
    return static_cast<int>(value);
  }


  /* std::strtod, for the reasons given above args_getlong(). std::strtod
     parses "nan" and "inf" just as "%lf" did, so the isfinite() guard is still
     what rejects them; it also catches overflow, which strtod reports as
     +/-HUGE_VAL (infinity). There is deliberately no ERANGE test here:
     underflow ("1e-320" -> a subnormal, "1e-999" -> 0.0) is accepted as
     round-to-nearest, like the rounding every decimal argument undergoes --
     and whether strtod even sets ERANGE on underflow is implementation-
     defined, so testing it would make the accepted range depend on the
     platform's libc. */
  auto args_getdouble(char const * arg) -> double
  {
    char * end_of_number = nullptr;
    auto const value = std::strtod(arg, &end_of_number);
    if ((end_of_number == arg)        // no number at all, including an empty argument
        or (*end_of_number != '\0')   // trailing garbage
        or (not std::isfinite(value)))
      {
        fatal("Illegal option argument");
      }
    return value;
  }


  /* --search_oligodb's own defaults (see apply_command_defaults) */
  constexpr auto default_oligo_maxdiffs = int64_t{2};
  constexpr auto default_oligo_target_cov = 0.75;

  constexpr auto number_of_commands = std::size_t{54};
  constexpr auto number_of_options = std::size_t{264};
  constexpr auto max_number_of_options_per_command = std::size_t{103};

  enum
    {
      option_abskew,
      option_acceptall,
      option_alignwidth,
      option_allow_fewer,
      option_allpairs_global,
      option_alnout,
      option_band,
      option_biomout,
      option_blast6out,
      option_borderline,
      option_bzip2_decompress,
      option_centroid_sizeout,
      option_centroids,
      option_chimeras,
      option_chimeras_denovo,
      option_chimeras_diff_pct,
      option_chimeras_length_min,
      option_chimeras_parents_max,
      option_chimeras_parts,
      option_cluster_fast,
      option_cluster_size,
      option_cluster_smallmem,
      option_cluster_unoise,
      option_clusterout_id,
      option_clusterout_sort,
      option_clusters,
      option_cons_notruncate,
      option_cons_truncate,
      option_consout,
      option_cut,
      option_cut_pattern,
      option_db,
      option_dbmask,
      option_dbmatched,
      option_dbnotmatched,
      option_derep_fulllength,
      option_derep_id,
      option_derep_prefix,
      option_derep_smallmem,
      option_dn,
      option_ee_cutoffs,
      option_eeout,
      option_eetabbedout,
      option_fasta2fastq,
      option_fasta_score,
      option_fasta_width,
      option_fastaout,
      option_fastaout_discarded,
      option_fastaout_discarded_rev,
      option_fastaout_notmerged_fwd,
      option_fastaout_notmerged_rev,
      option_fastaout_orphans,
      option_fastaout_orphans_rev,
      option_fastaout_rev,
      option_fastapairs,
      option_fastq_allowmergestagger,
      option_fastq_ascii,
      option_fastq_asciiout,
      option_fastq_chars,
      option_fastq_convert,
      option_fastq_eeout,
      option_fastq_eestats,
      option_fastq_eestats2,
      option_fastq_filter,
      option_fastq_join,
      option_fastq_maxdiffpct,
      option_fastq_maxdiffs,
      option_fastq_maxee,
      option_fastq_maxee_rate,
      option_fastq_maxlen,
      option_fastq_maxmergelen,
      option_fastq_maxns,
      option_fastq_mergepairs,
      option_fastq_minlen,
      option_fastq_minmergelen,
      option_fastq_minovlen,
      option_fastq_minqual,
      option_fastq_nostagger,
      option_fastq_qmax,
      option_fastq_qmaxout,
      option_fastq_qmin,
      option_fastq_qminout,
      option_fastq_qout_max,
      option_fastq_solexa,
      option_fastq_stats,
      option_fastq_stripleft,
      option_fastq_stripright,
      option_fastq_tail,
      option_fastq_truncee,
      option_fastq_truncee_rate,
      option_fastq_trunclen,
      option_fastq_trunclen_keep,
      option_fastq_truncqual,
      option_fastqout,
      option_fastqout_discarded,
      option_fastqout_discarded_rev,
      option_fastqout_notmerged_fwd,
      option_fastqout_notmerged_rev,
      option_fastqout_orphans,
      option_fastqout_orphans_rev,
      option_fastqout_rev,
      option_fastx_filter,
      option_fastx_getseq,
      option_fastx_getseqs,
      option_fastx_getsubseq,
      option_fastx_mask,
      option_fastx_revcomp,
      option_fastx_subsample,
      option_fastx_syncpairs,
      option_fastx_uniques,
      option_fulldp,
      option_gapext,
      option_gapopen,
      option_gzip_decompress,
      option_h,
      option_hardmask,
      option_help,
      option_hspw,
      option_id,
      option_iddef,
      option_idprefix,
      option_idsuffix,
      option_join_padgap,
      option_join_padgapq,
      option_label,
      option_label_field,
      option_label_substr_match,
      option_label_suffix,
      option_label_word,
      option_label_words,
      option_labels,
      option_lca_cutoff,
      option_lcaout,
      option_leftjust,
      option_length_cutoffs,
      option_lengthout,
      option_log,
      option_makeudb_usearch,
      option_maskfasta,
      option_match,
      option_matched,
      option_max_unmasked_pct,
      option_maxaccepts,
      option_maxclustersize,
      option_maxdiffs,
      option_maxgaps,
      option_maxhits,
      option_maxid,
      option_maxqsize,
      option_maxqt,
      option_maxrejects,
      option_maxseqlength,
      option_maxsize,
      option_maxsizeratio,
      option_maxsl,
      option_maxsubs,
      option_maxuniquesize,
      option_mid,
      option_min_unmasked_pct,
      option_minclustersize,
      option_mincols,
      option_mindiffs,
      option_mindiv,
      option_minh,
      option_minhsp,
      option_minqt,
      option_minseqlength,
      option_minsize,
      option_minsizeratio,
      option_minsl,
      option_mintsize,
      option_minuniquesize,
      option_minwordmatches,
      option_mismatch,
      option_mothur_shared_out,
      option_msaout,
      option_n_mismatch,
      option_no_progress,
      option_nonchimeras,
      option_notmatched,
      option_notmatchedfq,
      option_notrunclabels,
      option_orient,
      option_otutabout,
      option_output,
      option_output_no_hits,
      option_pattern,
      option_profile,
      option_qmask,
      option_qsegout,
      option_query,
      option_query_cov,
      option_quiet,
      option_randseed,
      option_read_separators,
      option_relabel,
      option_relabel_keep,
      option_relabel_md5,
      option_relabel_self,
      option_relabel_sha1,
      option_rereplicate,
      option_reverse,
      option_rightjust,
      option_rowlen,
      option_samheader,
      option_samout,
      option_sample,
      option_sample_pct,
      option_sample_size,
      option_scramble,
      option_scramble_kmer,
      option_search_exact,
      option_search_global,
      option_search_oligodb,
      option_self,
      option_selfid,
      option_sff_clip,
      option_sff_convert,
      option_shuffle,
      option_sintax,
      option_sintax_cutoff,
      option_sintax_random,
      option_sizein,
      option_sizeorder,
      option_sizeout,
      option_slots,
      option_sortbylength,
      option_sortbysize,
      option_strand,
      option_subseq_end,
      option_subseq_start,
      option_tabbedout,
      option_target_cov,
      option_threads,
      option_top_hits_only,
      option_topn,
      option_tsegout,
      option_uc,
      option_uc_allhits,
      option_uchime2_denovo,
      option_uchime3_denovo,
      option_uchime_denovo,
      option_uchime_ref,
      option_uchimealns,
      option_uchimeout,
      option_uchimeout5,
      option_udb2fasta,
      option_udbinfo,
      option_udbstats,
      option_unoise_alpha,
      option_usearch_global,
      option_userfields,
      option_userout,
      option_usersort,
      option_v,
      option_version,
      option_weak_id,
      option_wordlength,
      option_xdrop_nw,
      option_xee,
      option_xlength,
      option_xn,
      option_xsize,
      option_count,  // number of options; keep last (sizes option_specs below)
    };

  /*
    Single source of truth for the command-line option metadata. The getopt
    long_options array is derived from this table (see below), so a new
    option's name and argument requirement are declared in exactly one place.
    The entries mirror the option_* enum one-for-one and MUST stay in the same
    (alphabetical) order: getopt reports a match by its index into
    long_options, which is used directly as the enum value in the switch.
    needs_arg selects required_argument (true) versus no_argument (false).
    vsearch has no short options, so getopt_long_only is given an empty short
    string and every entry's flag/val are nullptr/0.
  */
  struct OptionSpec
  {
    char const * name;
    bool needs_arg;
  };

  constexpr std::array<OptionSpec, option_count> option_specs =
    {{
      {"abskew",                     true },
      {"acceptall",                  false },
      {"alignwidth",                 true },
      {"allow_fewer",                false },
      {"allpairs_global",            true },
      {"alnout",                     true },
      {"band",                       true },
      {"biomout",                    true },
      {"blast6out",                  true },
      {"borderline",                 true },
      {"bzip2_decompress",           false },
      {"centroid_sizeout",           false },
      {"centroids",                  true },
      {"chimeras",                   true },
      {"chimeras_denovo",            true },
      {"chimeras_diff_pct",          true },
      {"chimeras_length_min",        true },
      {"chimeras_parents_max",       true },
      {"chimeras_parts",             true },
      {"cluster_fast",               true },
      {"cluster_size",               true },
      {"cluster_smallmem",           true },
      {"cluster_unoise",             true },
      {"clusterout_id",              false },
      {"clusterout_sort",            false },
      {"clusters",                   true },
      {"cons_notruncate",            false },
      {"cons_truncate",              false },
      {"consout",                    true },
      {"cut",                        true },
      {"cut_pattern",                true },
      {"db",                         true },
      {"dbmask",                     true },
      {"dbmatched",                  true },
      {"dbnotmatched",               true },
      {"derep_fulllength",           true },
      {"derep_id",                   true },
      {"derep_prefix",               true },
      {"derep_smallmem",             true },
      {"dn",                         true },
      {"ee_cutoffs",                 true },
      {"eeout",                      false },
      {"eetabbedout",                true },
      {"fasta2fastq",                true },
      {"fasta_score",                false },
      {"fasta_width",                true },
      {"fastaout",                   true },
      {"fastaout_discarded",         true },
      {"fastaout_discarded_rev",     true },
      {"fastaout_notmerged_fwd",     true },
      {"fastaout_notmerged_rev",     true },
      {"fastaout_orphans",           true },
      {"fastaout_orphans_rev",       true },
      {"fastaout_rev",               true },
      {"fastapairs",                 true },
      {"fastq_allowmergestagger",    false },
      {"fastq_ascii",                true },
      {"fastq_asciiout",             true },
      {"fastq_chars",                true },
      {"fastq_convert",              true },
      {"fastq_eeout",                false },
      {"fastq_eestats",              true },
      {"fastq_eestats2",             true },
      {"fastq_filter",               true },
      {"fastq_join",                 true },
      {"fastq_maxdiffpct",           true },
      {"fastq_maxdiffs",             true },
      {"fastq_maxee",                true },
      {"fastq_maxee_rate",           true },
      {"fastq_maxlen",               true },
      {"fastq_maxmergelen",          true },
      {"fastq_maxns",                true },
      {"fastq_mergepairs",           true },
      {"fastq_minlen",               true },
      {"fastq_minmergelen",          true },
      {"fastq_minovlen",             true },
      {"fastq_minqual",              true },
      {"fastq_nostagger",            false },
      {"fastq_qmax",                 true },
      {"fastq_qmaxout",              true },
      {"fastq_qmin",                 true },
      {"fastq_qminout",              true },
      {"fastq_qout_max",             false },
      {"fastq_solexa",               false },
      {"fastq_stats",                true },
      {"fastq_stripleft",            true },
      {"fastq_stripright",           true },
      {"fastq_tail",                 true },
      {"fastq_truncee",              true },
      {"fastq_truncee_rate",         true },
      {"fastq_trunclen",             true },
      {"fastq_trunclen_keep",        true },
      {"fastq_truncqual",            true },
      {"fastqout",                   true },
      {"fastqout_discarded",         true },
      {"fastqout_discarded_rev",     true },
      {"fastqout_notmerged_fwd",     true },
      {"fastqout_notmerged_rev",     true },
      {"fastqout_orphans",           true },
      {"fastqout_orphans_rev",       true },
      {"fastqout_rev",               true },
      {"fastx_filter",               true },
      {"fastx_getseq",               true },
      {"fastx_getseqs",              true },
      {"fastx_getsubseq",            true },
      {"fastx_mask",                 true },
      {"fastx_revcomp",              true },
      {"fastx_subsample",            true },
      {"fastx_syncpairs",            true },
      {"fastx_uniques",              true },
      {"fulldp",                     false },
      {"gapext",                     true },
      {"gapopen",                    true },
      {"gzip_decompress",            false },
      {"h",                          false },
      {"hardmask",                   false },
      {"help",                       false },
      {"hspw",                       true },
      {"id",                         true },
      {"iddef",                      true },
      {"idprefix",                   true },
      {"idsuffix",                   true },
      {"join_padgap",                true },
      {"join_padgapq",               true },
      {"label",                      true },
      {"label_field",                true },
      {"label_substr_match",         false },
      {"label_suffix",               true },
      {"label_word",                 true },
      {"label_words",                true },
      {"labels",                     true },
      {"lca_cutoff",                 true },
      {"lcaout",                     true },
      {"leftjust",                   false },
      {"length_cutoffs",             true },
      {"lengthout",                  false },
      {"log",                        true },
      {"makeudb_usearch",            true },
      {"maskfasta",                  true },
      {"match",                      true },
      {"matched",                    true },
      {"max_unmasked_pct",           true },
      {"maxaccepts",                 true },
      {"maxclustersize",             true },
      {"maxdiffs",                   true },
      {"maxgaps",                    true },
      {"maxhits",                    true },
      {"maxid",                      true },
      {"maxqsize",                   true },
      {"maxqt",                      true },
      {"maxrejects",                 true },
      {"maxseqlength",               true },
      {"maxsize",                    true },
      {"maxsizeratio",               true },
      {"maxsl",                      true },
      {"maxsubs",                    true },
      {"maxuniquesize",              true },
      {"mid",                        true },
      {"min_unmasked_pct",           true },
      {"minclustersize",             true },
      {"mincols",                    true },
      {"mindiffs",                   true },
      {"mindiv",                     true },
      {"minh",                       true },
      {"minhsp",                     true },
      {"minqt",                      true },
      {"minseqlength",               true },
      {"minsize",                    true },
      {"minsizeratio",               true },
      {"minsl",                      true },
      {"mintsize",                   true },
      {"minuniquesize",              true },
      {"minwordmatches",             true },
      {"mismatch",                   true },
      {"mothur_shared_out",          true },
      {"msaout",                     true },
      {"n_mismatch",                 false },
      {"no_progress",                false },
      {"nonchimeras",                true },
      {"notmatched",                 true },
      {"notmatchedfq",               true },
      {"notrunclabels",              false },
      {"orient",                     true },
      {"otutabout",                  true },
      {"output",                     true },
      {"output_no_hits",             false },
      {"pattern",                    true },
      {"profile",                    true },
      {"qmask",                      true },
      {"qsegout",                    true },
      {"query",                      true },
      {"query_cov",                  true },
      {"quiet",                      false },
      {"randseed",                   true },
      {"read_separators",            true },
      {"relabel",                    true },
      {"relabel_keep",               false },
      {"relabel_md5",                false },
      {"relabel_self",               false },
      {"relabel_sha1",               false },
      {"rereplicate",                true },
      {"reverse",                    true },
      {"rightjust",                  false },
      {"rowlen",                     true },
      {"samheader",                  false },
      {"samout",                     true },
      {"sample",                     true },
      {"sample_pct",                 true },
      {"sample_size",                true },
      {"scramble",                   true },
      {"scramble_kmer",              true },
      {"search_exact",               true },
      {"search_global",              true },
      {"search_oligodb",             true },
      {"self",                       false },
      {"selfid",                     false },
      {"sff_clip",                   false },
      {"sff_convert",                true },
      {"shuffle",                    true },
      {"sintax",                     true },
      {"sintax_cutoff",              true },
      {"sintax_random",              false },
      {"sizein",                     false },
      {"sizeorder",                  false },
      {"sizeout",                    false },
      {"slots",                      true },
      {"sortbylength",               true },
      {"sortbysize",                 true },
      {"strand",                     true },
      {"subseq_end",                 true },
      {"subseq_start",               true },
      {"tabbedout",                  true },
      {"target_cov",                 true },
      {"threads",                    true },
      {"top_hits_only",              false },
      {"topn",                       true },
      {"tsegout",                    true },
      {"uc",                         true },
      {"uc_allhits",                 false },
      {"uchime2_denovo",             true },
      {"uchime3_denovo",             true },
      {"uchime_denovo",              true },
      {"uchime_ref",                 true },
      {"uchimealns",                 true },
      {"uchimeout",                  true },
      {"uchimeout5",                 false },
      {"udb2fasta",                  true },
      {"udbinfo",                    true },
      {"udbstats",                   true },
      {"unoise_alpha",               true },
      {"usearch_global",             true },
      {"userfields",                 true },
      {"userout",                    true },
      {"usersort",                   false },
      {"v",                          false },
      {"version",                    false },
      {"weak_id",                    true },
      {"wordlength",                 true },
      {"xdrop_nw",                   true },
      {"xee",                        false },
      {"xlength",                    false },
      {"xn",                         true },
      {"xsize",                      false },
      },};

  static_assert(option_specs.size() + 1 == number_of_options,
                "number_of_options must be the option count plus the getopt sentinel");

  auto build_long_options() -> std::array<struct option, number_of_options>
  {
    /* Derive the getopt long_options array from the single-source table above.
       The array is value-initialised, so the trailing element is left as the
       {nullptr, 0, nullptr, 0} sentinel getopt_long_only expects. */
    std::array<struct option, number_of_options> long_options {};
    for (std::size_t idx = 0; idx < option_specs.size(); ++idx)
      {
        long_options[idx].name    = option_specs[idx].name;
        long_options[idx].has_arg = option_specs[idx].needs_arg ? required_argument : no_argument;
        long_options[idx].flag    = nullptr;
        long_options[idx].val     = 0;
      }
    return long_options;
  }

  /*
    Below is a list of all the options that are valid for each command.
    The first line is the command and the lines below are the valid options.
    There is one row per command, with the commands in alphabetical order by
    name; each row is terminated by -1. A command is recognised, and its name
    reported, through the first entry of its row (valid_options[k][0]) -- this
    is the single source for the command list.
  */

  constexpr std::array<std::array<int, max_number_of_options_per_command>, number_of_commands> valid_options =
    {{
      {
        option_allpairs_global,
        option_acceptall,
        option_alnout,
        option_band,
        option_blast6out,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_output_no_hits,
        option_pattern,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeout,
        option_slots,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_chimeras_denovo,
        option_abskew,
        option_alignwidth,
        option_alnout,
        option_chimeras,
        option_chimeras_diff_pct,
        option_chimeras_length_min,
        option_chimeras_parents_max,
        option_chimeras_parts,
        option_fasta_width,
        option_gapext,
        option_gapopen,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_maxseqlength,
        option_minseqlength,
        option_mismatch,
        option_no_progress,
        option_nonchimeras,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_tabbedout,
        option_threads,
        option_xee,
        option_xlength,
        option_xn,
        option_xsize,
        -1, },

      { option_cluster_fast,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_centroid_sizeout,
        option_centroids,
        option_clusterout_id,
        option_clusterout_sort,
        option_clusters,
        option_cons_notruncate,
        option_cons_truncate,
        option_consout,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxclustersize,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_minclustersize,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_msaout,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_pattern,
        option_profile,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeorder,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_cluster_size,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_centroid_sizeout,
        option_centroids,
        option_clusterout_id,
        option_clusterout_sort,
        option_clusters,
        option_cons_notruncate,
        option_cons_truncate,
        option_consout,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxclustersize,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_minclustersize,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_msaout,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_pattern,
        option_profile,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeorder,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_cluster_smallmem,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_centroid_sizeout,
        option_centroids,
        option_clusterout_id,
        option_clusterout_sort,
        option_clusters,
        option_cons_notruncate,
        option_cons_truncate,
        option_consout,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxclustersize,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_minclustersize,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_msaout,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_pattern,
        option_profile,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeorder,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_userfields,
        option_userout,
        option_usersort,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_cluster_unoise,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_centroid_sizeout,
        option_centroids,
        option_clusterout_id,
        option_clusterout_sort,
        option_clusters,
        option_cons_notruncate,
        option_cons_truncate,
        option_consout,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxclustersize,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_minclustersize,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsize,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_msaout,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_qsegout,
        option_pattern,
        option_profile,
        option_qmask,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeorder,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_unoise_alpha,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_cut,
        option_bzip2_decompress,
        option_cut_pattern,
        option_fasta_width,
        option_fastaout,
        option_fastaout_discarded,
        option_fastaout_discarded_rev,
        option_fastaout_rev,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_derep_fulllength,
        option_bzip2_decompress,
        option_fasta_width,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxuniquesize,
        option_minseqlength,
        option_minuniquesize,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_topn,
        option_uc,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_derep_id,
        option_bzip2_decompress,
        option_fasta_width,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxuniquesize,
        option_minseqlength,
        option_minuniquesize,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_topn,
        option_uc,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_derep_prefix,
        option_bzip2_decompress,
        option_fasta_width,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxuniquesize,
        option_minseqlength,
        option_minuniquesize,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_topn,
        option_uc,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_derep_smallmem,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxuniquesize,
        option_minseqlength,
        option_minuniquesize,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fasta2fastq,
        option_bzip2_decompress,
        option_fastq_asciiout,
        option_fastq_qmaxout,
        option_fastqout,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastq_chars,
        option_bzip2_decompress,
        option_fastq_tail,
        option_gzip_decompress,
        option_log,
        option_no_progress,
        option_quiet,
        option_threads,
        -1, },

      { option_fastq_convert,
        option_bzip2_decompress,
        option_fastq_ascii,
        option_fastq_asciiout,
        option_fastq_qmax,
        option_fastq_qmaxout,
        option_fastq_qmin,
        option_fastq_qminout,
        option_fastq_solexa,
        option_fastqout,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastq_eestats,
        option_bzip2_decompress,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_log,
        option_no_progress,
        option_output,
        option_quiet,
        option_threads,
        -1, },

      { option_fastq_eestats2,
        option_bzip2_decompress,
        option_ee_cutoffs,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_length_cutoffs,
        option_log,
        option_no_progress,
        option_output,
        option_quiet,
        option_threads,
        -1, },

      { option_fastq_filter,
        option_bzip2_decompress,
        option_eeout,
        option_fasta_width,
        option_fastaout,
        option_fastaout_discarded,
        option_fastaout_discarded_rev,
        option_fastaout_rev,
        option_fastq_ascii,
        option_fastq_eeout,
        option_fastq_maxee,
        option_fastq_maxee_rate,
        option_fastq_maxlen,
        option_fastq_maxns,
        option_fastq_minlen,
        option_fastq_minqual,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastq_stripleft,
        option_fastq_stripright,
        option_fastq_truncee,
        option_fastq_truncee_rate,
        option_fastq_trunclen,
        option_fastq_trunclen_keep,
        option_fastq_truncqual,
        option_fastqout,
        option_fastqout_discarded,
        option_fastqout_discarded_rev,
        option_fastqout_rev,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxsize,
        option_minsize,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_reverse,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastq_join,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_join_padgap,
        option_join_padgapq,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_reverse,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastq_mergepairs,
        option_bzip2_decompress,
        option_eeout,
        option_eetabbedout,
        option_fasta_width,
        option_fastaout,
        option_fastaout_notmerged_fwd,
        option_fastaout_notmerged_rev,
        option_fastq_allowmergestagger,
        option_fastq_ascii,
        option_fastq_eeout,
        option_fastq_maxdiffpct,
        option_fastq_maxdiffs,
        option_fastq_maxee,
        option_fastq_maxlen,
        option_fastq_maxmergelen,
        option_fastq_maxns,
        option_fastq_minlen,
        option_fastq_minmergelen,
        option_fastq_minovlen,
        option_fastq_nostagger,
        option_fastq_qmax,
        option_fastq_qmaxout,
        option_fastq_qmin,
        option_fastq_qminout,
        option_fastq_truncqual,
        option_fastqout,
        option_fastqout_notmerged_fwd,
        option_fastqout_notmerged_rev,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_reverse,
        option_sample,
        option_sizein,
        option_sizeout,
        option_tabbedout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastq_stats,
        option_bzip2_decompress,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_log,
        option_no_progress,
        option_quiet,
        option_threads,
        -1, },

      { option_fastx_filter,
        option_bzip2_decompress,
        option_eeout,
        option_fasta_width,
        option_fastaout,
        option_fastaout_discarded,
        option_fastaout_discarded_rev,
        option_fastaout_rev,
        option_fastq_ascii,
        option_fastq_eeout,
        option_fastq_maxee,
        option_fastq_maxee_rate,
        option_fastq_maxlen,
        option_fastq_maxns,
        option_fastq_minlen,
        option_fastq_minqual,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastq_stripleft,
        option_fastq_stripright,
        option_fastq_truncee,
        option_fastq_truncee_rate,
        option_fastq_trunclen,
        option_fastq_trunclen_keep,
        option_fastq_truncqual,
        option_fastqout,
        option_fastqout_discarded,
        option_fastqout_discarded_rev,
        option_fastqout_rev,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxsize,
        option_minsize,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_reverse,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_getseq,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_label,
        option_label_substr_match,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notmatched,
        option_notmatchedfq,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_getseqs,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_label,
        option_label_field,
        option_label_substr_match,
        option_label_suffix,
        option_label_word,
        option_label_words,
        option_labels,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notmatched,
        option_notmatchedfq,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_getsubseq,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_label,
        option_label_substr_match,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notmatched,
        option_notmatchedfq,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_subseq_end,
        option_subseq_start,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_mask,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_max_unmasked_pct,
        option_maxseqlength,
        option_min_unmasked_pct,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_revcomp,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_subsample,
        option_allow_fewer,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastaout_discarded,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_fastqout_discarded,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_randseed,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sample_pct,
        option_sample_size,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_fastx_syncpairs,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastaout_orphans,
        option_fastaout_orphans_rev,
        option_fastaout_rev,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_fastqout_orphans,
        option_fastqout_orphans_rev,
        option_fastqout_rev,
        option_gzip_decompress,
        option_log,
        option_no_progress,
        option_quiet,
        option_read_separators,
        option_reverse,
        option_threads,
        -1, },

      { option_fastx_uniques,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_asciiout,
        option_fastq_qmax,
        option_fastq_qmaxout,
        option_fastq_qmin,
        option_fastq_qminout,
        option_fastq_qout_max,
        option_fastqout,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxuniquesize,
        option_minseqlength,
        option_minuniquesize,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_strand,
        option_tabbedout,
        option_threads,
        option_topn,
        option_uc,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_h,
        option_log,
        option_quiet,
        option_threads,
        -1, },

      { option_help,
        option_log,
        option_quiet,
        option_threads,
        -1, },

      { option_makeudb_usearch,
        option_bzip2_decompress,
        option_dbmask,
        option_gzip_decompress,
        option_hardmask,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_threads,
        option_wordlength,
        -1, },

      { option_maskfasta,
        option_bzip2_decompress,
        option_fasta_width,
        option_gzip_decompress,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_max_unmasked_pct,
        option_maxseqlength,
        option_min_unmasked_pct,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_orient,
        option_bzip2_decompress,
        option_db,
        option_dbmask,
        option_fasta_width,
        option_fastaout,
        option_fastqout,
        option_gzip_decompress,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_tabbedout,
        option_threads,
        option_wordlength,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_rereplicate,
        option_bzip2_decompress,
        option_fasta_width,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_scramble,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastaout,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_fastqout,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_randseed,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_scramble_kmer,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_search_exact,
        option_alnout,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_db,
        option_dbmask,
        option_dbmatched,
        option_dbnotmatched,
        option_fasta_width,
        option_fastapairs,
        option_gzip_decompress,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxhits,
        option_maxqsize,
        option_maxqt,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_mincols,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_mismatch,
        option_mothur_shared_out,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_qmask,
        option_qsegout,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_uc_allhits,
        option_userfields,
        option_userout,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      /* --search_global is --usearch_global without the k-mer pre-filter, so
         this row is that one with a different primary option. The options
         that only steer the index it does not build -- --maxaccepts,
         --maxrejects, --minwordmatches, --wordlength, --slots and --pattern
         -- stay accepted rather than rejected, so that a command line moved
         over from --usearch_global keeps working; the manual page lists them
         as ignored. --qmask and --dbmask are NOT in that group: they are
         inert for alignment while masking is soft, but --hardmask turns the
         masked bases into N and then they change the alignment. */
      { option_search_global,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_db,
        option_dbmask,
        option_dbmatched,
        option_dbnotmatched,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_lca_cutoff,
        option_lcaout,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_pattern,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_uc_allhits,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      /* --search_oligodb reports every occurrence of every oligo, so it has
         none of the options that select or order hits (--maxaccepts,
         --maxhits, --top_hits_only, --id), and none of the per-query or
         per-target outputs (--matched, --dbmatched, --otutabout...): what
         it produces is a list of positions. */
      { option_search_oligodb,
        option_alnout,
        option_blast6out,
        option_bzip2_decompress,
        option_db,
        option_gzip_decompress,
        option_hardmask,
        option_log,
        option_maxdiffs,
        option_maxgaps,
        option_n_mismatch,
        option_no_progress,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_rowlen,
        option_sizein,
        option_strand,
        option_target_cov,
        option_threads,
        option_userfields,
        option_userout,
        -1, },

      { option_sff_convert,
        option_fastq_asciiout,
        option_fastq_qmaxout,
        option_fastq_qminout,
        option_fastqout,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sff_clip,
        option_sizeout,
        option_threads,
        -1, },

      { option_shuffle,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_randseed,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_topn,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_sintax,
        option_bzip2_decompress,
        option_db,
        option_dbmask,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_label_suffix,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_quiet,
        option_randseed,
        option_sintax_cutoff,
        option_sintax_random,
        option_strand,
        option_tabbedout,
        option_threads,
        option_wordlength,
        -1, },

      { option_sortbylength,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_minseqlength,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_topn,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_sortbysize,
        option_bzip2_decompress,
        option_fasta_width,
        option_fastq_ascii,
        option_fastq_qmax,
        option_fastq_qmin,
        option_gzip_decompress,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_maxseqlength,
        option_maxsize,
        option_minseqlength,
        option_minsize,
        option_no_progress,
        option_notrunclabels,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_topn,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_uchime2_denovo,
        option_abskew,
        option_alignwidth,
        option_borderline,
        option_chimeras,
        option_dn,
        option_fasta_score,
        option_fasta_width,
        option_gapext,
        option_gapopen,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_maxseqlength,
        option_mindiffs,
        option_mindiv,
        option_minh,
        option_minseqlength,
        option_mismatch,
        option_no_progress,
        option_nonchimeras,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_uchimealns,
        option_uchimeout,
        option_uchimeout5,
        option_xee,
        option_xlength,
        option_xn,
        option_xsize,
        -1, },

      { option_uchime3_denovo,
        option_abskew,
        option_alignwidth,
        option_borderline,
        option_chimeras,
        option_dn,
        option_fasta_score,
        option_fasta_width,
        option_gapext,
        option_gapopen,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_maxseqlength,
        option_mindiffs,
        option_mindiv,
        option_minh,
        option_minseqlength,
        option_mismatch,
        option_no_progress,
        option_nonchimeras,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_uchimealns,
        option_uchimeout,
        option_uchimeout5,
        option_xee,
        option_xlength,
        option_xn,
        option_xsize,
        -1, },

      { option_uchime_denovo,
        option_abskew,
        option_alignwidth,
        option_borderline,
        option_chimeras,
        option_dn,
        option_fasta_score,
        option_fasta_width,
        option_gapext,
        option_gapopen,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_maxseqlength,
        option_mindiffs,
        option_mindiv,
        option_minh,
        option_minseqlength,
        option_mismatch,
        option_no_progress,
        option_nonchimeras,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_uchimealns,
        option_uchimeout,
        option_uchimeout5,
        option_xee,
        option_xlength,
        option_xn,
        option_xsize,
        -1, },

      { option_uchime_ref,
        option_abskew,
        option_alignwidth,
        option_borderline,
        option_chimeras,
        option_db,
        option_dbmask,
        option_dn,
        option_fasta_score,
        option_fasta_width,
        option_gapext,
        option_gapopen,
        option_hardmask,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_match,
        option_maxseqlength,
        option_mindiffs,
        option_mindiv,
        option_minh,
        option_minseqlength,
        option_mismatch,
        option_no_progress,
        option_nonchimeras,
        option_notrunclabels,
        option_qmask,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeout,
        option_strand,
        option_threads,
        option_uchimealns,
        option_uchimeout,
        option_uchimeout5,
        option_xee,
        option_xlength,
        option_xn,
        option_xsize,
        -1, },

      { option_udb2fasta,
        option_fasta_width,
        option_label_suffix,
        option_lengthout,
        option_log,
        option_no_progress,
        option_output,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_sample,
        option_sizein,
        option_sizeout,
        option_threads,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_udbinfo,
        option_log,
        option_quiet,
        option_threads,
        -1, },

      { option_udbstats,
        option_log,
        option_no_progress,
        option_quiet,
        option_threads,
        -1, },

      { option_usearch_global,
        option_alnout,
        option_band,
        option_biomout,
        option_blast6out,
        option_bzip2_decompress,
        option_db,
        option_dbmask,
        option_dbmatched,
        option_dbnotmatched,
        option_fasta_width,
        option_fastapairs,
        option_fulldp,
        option_gapext,
        option_gapopen,
        option_gzip_decompress,
        option_hardmask,
        option_hspw,
        option_id,
        option_iddef,
        option_idprefix,
        option_idsuffix,
        option_label_suffix,
        option_lca_cutoff,
        option_lcaout,
        option_leftjust,
        option_lengthout,
        option_log,
        option_match,
        option_matched,
        option_maxaccepts,
        option_maxdiffs,
        option_maxgaps,
        option_maxhits,
        option_maxid,
        option_maxqsize,
        option_maxqt,
        option_maxrejects,
        option_maxseqlength,
        option_maxsizeratio,
        option_maxsl,
        option_maxsubs,
        option_mid,
        option_mincols,
        option_minhsp,
        option_minqt,
        option_minseqlength,
        option_minsizeratio,
        option_minsl,
        option_mintsize,
        option_minwordmatches,
        option_mismatch,
        option_mothur_shared_out,
        option_n_mismatch,
        option_no_progress,
        option_notmatched,
        option_notrunclabels,
        option_otutabout,
        option_output_no_hits,
        option_pattern,
        option_qmask,
        option_qsegout,
        option_query_cov,
        option_quiet,
        option_relabel,
        option_relabel_keep,
        option_relabel_md5,
        option_relabel_self,
        option_relabel_sha1,
        option_rightjust,
        option_rowlen,
        option_samheader,
        option_samout,
        option_sample,
        option_self,
        option_selfid,
        option_sizein,
        option_sizeout,
        option_slots,
        option_strand,
        option_target_cov,
        option_threads,
        option_top_hits_only,
        option_tsegout,
        option_uc,
        option_uc_allhits,
        option_userfields,
        option_userout,
        option_weak_id,
        option_wordlength,
        option_xdrop_nw,
        option_xee,
        option_xlength,
        option_xsize,
        -1, },

      { option_v,
        option_log,
        option_quiet,
        option_threads,
        -1, },

      { option_version,
        option_log,
        option_quiet,
        option_threads,
        -1, },
      },};

  /*
    The command each valid_options row selects, in the same order as the rows
    above. resolve_command() finds the requested command's row index k, and
    command_of_row[k] is the resolved Command the dispatcher switches on -- so
    the pointer-test re-derivation in the old dispatch chain is gone. This array
    MUST stay aligned with valid_options one row per entry (the --h/--help and
    --v/--version alias rows both map to Command::help / Command::version). The
    validate_option_tables() startup check guards the invariants a positional
    array cannot express on its own (see below).
  */
  constexpr std::array<Command, number_of_commands> command_of_row =
    {{
      Command::allpairs_global,   // option_allpairs_global
      Command::chimeras_denovo,   // option_chimeras_denovo
      Command::cluster_fast,      // option_cluster_fast
      Command::cluster_size,      // option_cluster_size
      Command::cluster_smallmem,  // option_cluster_smallmem
      Command::cluster_unoise,    // option_cluster_unoise
      Command::cut,               // option_cut
      Command::derep_fulllength,  // option_derep_fulllength
      Command::derep_id,          // option_derep_id
      Command::derep_prefix,      // option_derep_prefix
      Command::derep_smallmem,    // option_derep_smallmem
      Command::fasta2fastq,       // option_fasta2fastq
      Command::fastq_chars,       // option_fastq_chars
      Command::fastq_convert,     // option_fastq_convert
      Command::fastq_eestats,     // option_fastq_eestats
      Command::fastq_eestats2,    // option_fastq_eestats2
      Command::fastq_filter,      // option_fastq_filter
      Command::fastq_join,        // option_fastq_join
      Command::fastq_mergepairs,  // option_fastq_mergepairs
      Command::fastq_stats,       // option_fastq_stats
      Command::fastx_filter,      // option_fastx_filter
      Command::fastx_getseq,      // option_fastx_getseq
      Command::fastx_getseqs,     // option_fastx_getseqs
      Command::fastx_getsubseq,   // option_fastx_getsubseq
      Command::fastx_mask,        // option_fastx_mask
      Command::fastx_revcomp,     // option_fastx_revcomp
      Command::fastx_subsample,   // option_fastx_subsample
      Command::fastx_syncpairs,   // option_fastx_syncpairs
      Command::fastx_uniques,     // option_fastx_uniques
      Command::help,              // option_h
      Command::help,              // option_help
      Command::makeudb_usearch,   // option_makeudb_usearch
      Command::maskfasta,         // option_maskfasta
      Command::orient,            // option_orient
      Command::rereplicate,       // option_rereplicate
      Command::scramble,          // option_scramble
      Command::search_exact,      // option_search_exact
      Command::search_global,     // option_search_global
      Command::search_oligodb,    // option_search_oligodb
      Command::sff_convert,       // option_sff_convert
      Command::shuffle,           // option_shuffle
      Command::sintax,            // option_sintax
      Command::sortbylength,      // option_sortbylength
      Command::sortbysize,        // option_sortbysize
      Command::uchime2_denovo,    // option_uchime2_denovo
      Command::uchime3_denovo,    // option_uchime3_denovo
      Command::uchime_denovo,     // option_uchime_denovo
      Command::uchime_ref,        // option_uchime_ref
      Command::udb2fasta,         // option_udb2fasta
      Command::udbinfo,           // option_udbinfo
      Command::udbstats,          // option_udbstats
      Command::usearch_global,    // option_usearch_global
      Command::version,           // option_v
      Command::version,            // option_version
    },};

  /*
    The options that name a result file, and the Parameters field holding the
    filename the parser stored there. This is the third piece of option
    metadata, alongside option_specs (name, argument) and valid_options (which
    command accepts what): it says which options *are* outputs, once, for every
    command. --log is deliberately absent, it is a report about the run rather
    than one of its results.
  */
  struct OutputOptionSpec
  {
    int option;
    char * Parameters::* filename;
  };

  constexpr std::array<OutputOptionSpec, 34> output_options =
    {{
      {option_alnout,            &Parameters::opt_alnout},
      {option_biomout,           &Parameters::opt_biomout},
      {option_blast6out,         &Parameters::opt_blast6out},
      {option_borderline,        &Parameters::opt_borderline},
      {option_centroids,         &Parameters::opt_centroids},
      {option_chimeras,          &Parameters::opt_chimeras},
      {option_clusters,          &Parameters::opt_clusters},
      {option_consout,           &Parameters::opt_consout},
      {option_dbmatched,         &Parameters::opt_dbmatched},
      {option_dbnotmatched,      &Parameters::opt_dbnotmatched},
      {option_fastapairs,        &Parameters::opt_fastapairs},
      {option_lcaout,            &Parameters::opt_lcaout},
      {option_matched,           &Parameters::opt_matched},
      {option_mothur_shared_out, &Parameters::opt_mothur_shared_out},
      {option_msaout,            &Parameters::opt_msaout},
      {option_nonchimeras,       &Parameters::opt_nonchimeras},
      {option_notmatched,        &Parameters::opt_notmatched},
      {option_otutabout,         &Parameters::opt_otutabout},
      {option_profile,           &Parameters::opt_profile},
      {option_qsegout,           &Parameters::opt_qsegout},
      {option_samout,            &Parameters::opt_samout},
      {option_tabbedout,         &Parameters::opt_tabbedout},
      {option_tsegout,           &Parameters::opt_tsegout},
      {option_uc,                &Parameters::opt_uc},
      {option_uchimealns,        &Parameters::opt_uchimealns},
      {option_uchimeout,         &Parameters::opt_uchimeout},
      {option_userout,           &Parameters::opt_userout},
      /* --fastq_mergepairs writes its own family of result files */
      {option_eetabbedout,       &Parameters::opt_eetabbedout},
      {option_fastaout,          &Parameters::opt_fastaout},
      {option_fastaout_notmerged_fwd, &Parameters::opt_fastaout_notmerged_fwd},
      {option_fastaout_notmerged_rev, &Parameters::opt_fastaout_notmerged_rev},
      {option_fastqout,          &Parameters::opt_fastqout},
      {option_fastqout_notmerged_fwd, &Parameters::opt_fastqout_notmerged_fwd},
      {option_fastqout_notmerged_rev, &Parameters::opt_fastqout_notmerged_rev},
    },};

  /*
    Commands that refuse to run unless at least one of the output options they
    accept names a file. Every other command writes to stdout, or reports
    statistics, so giving it no output option is not an error. Which options
    count is not spelled out here: it follows from output_options above and
    from the command's own valid_options row.
  */
  constexpr std::array<int, 15> commands_requiring_an_output =
    {{
      option_allpairs_global,
      option_chimeras_denovo,
      option_cluster_fast,
      option_cluster_size,
      option_cluster_smallmem,
      option_cluster_unoise,
      option_fastq_mergepairs,
      option_search_exact,
      option_search_global,
      option_search_oligodb,
      option_uchime2_denovo,
      option_uchime3_denovo,
      option_uchime_denovo,
      option_uchime_ref,
      option_usearch_global,
    },};

  /* Does this valid_options row accept that option? A row is terminated by -1,
     and the entries past the terminator are value-initialised zeros, which
     would otherwise read as option_abskew -- so the search stops there. */
  auto command_accepts_option(std::array<int, max_number_of_options_per_command> const & row,
                              int const option) -> bool
  {
    auto const end_of_row = std::find(row.begin(), row.end(), -1);
    return std::find(row.begin(), end_of_row, option) != end_of_row;
  }

  /*
    Startup consistency check for the option metadata that must stay in sync:
    the option_* enum (parser), the valid_options matrix (validator), and
    command_of_row (dispatcher). C++11's std::array::operator[] is not constexpr
    (that arrived in C++14, which this codebase does not yet use), so these
    invariants cannot be static_assert-ed and are verified once here, at CLI
    startup, instead. A failure is a programming error -- a desynced table --
    and is reported via fatal() so it can never pass unnoticed. args_init() is
    CLI-only, so the library configuration path never runs this.
  */
  auto validate_option_tables() -> void
  {
    /* every matrix entry is the -1 row terminator or a real option index */
    for (auto const & row : valid_options)
      {
        for (int const entry : row)
          {
            if ((entry < -1) or (entry >= option_count))
              {
                fatal("internal error: valid_options holds an out-of-range option index");
              }
          }
      }

    /* rows are in canonical order (ascending primary option), the order
       command_of_row is written against, so a reordered or duplicated command
       row cannot silently point the dispatcher at the wrong handler */
    for (std::size_t row = 1; row < valid_options.size(); ++row)
      {
        if (valid_options[row][0] <= valid_options[row - 1][0])
          {
            fatal("internal error: valid_options rows are not sorted by primary option");
          }
      }

    /* every command row resolves to a real command (none would mean a row was
       added to valid_options without a matching command_of_row entry) */
    for (Command const command : command_of_row)
      {
        if (command == Command::none)
          {
            fatal("internal error: command_of_row has an unmapped row");
          }
      }

    /* every output option is a real option, and each is declared once */
    for (auto const & spec : output_options)
      {
        if ((spec.option < 0) or (spec.option >= option_count))
          {
            fatal("internal error: output_options holds an out-of-range option index");
          }
        auto const same_option = [&](OutputOptionSpec const & other) -> bool {
          return other.option == spec.option;
        };
        if (std::count_if(output_options.begin(), output_options.end(), same_option) != 1)
          {
            fatal("internal error: output_options lists an option twice");
          }
      }

    /* every command required to produce an output is a real command, and
       accepts at least one output option -- otherwise it could never run */
    for (int const command_option : commands_requiring_an_output)
      {
        auto const is_the_command = [&](std::array<int, max_number_of_options_per_command> const & row) -> bool {
          return row[0] == command_option;
        };
        auto const row = std::find_if(valid_options.begin(), valid_options.end(), is_the_command);
        if (row == valid_options.end())
          {
            fatal("internal error: commands_requiring_an_output names an unknown command");
          }
        auto const accepted = [&](OutputOptionSpec const & spec) -> bool {
          return command_accepts_option(*row, spec.option);
        };
        if (std::none_of(output_options.begin(), output_options.end(), accepted))
          {
            fatal("internal error: a command required to produce an output accepts no output option");
          }
      }
  }

  /* Recover the spelling the user actually typed for the option getopt has
     just matched. getopt accepts any unambiguous abbreviation of a long option
     name, so a command line can name an option vsearch never declared and
     still run: --thread is taken for --threads. That is convenient, but it is
     silent, and it is how --query was taken for --query_cov until --query was
     given a declaration of its own (see case option_query below).

     getopt has already consumed the option and, when it takes one, its
     argument. For the separate form ("--name" "value") optarg is the next argv
     entry, so the option itself is two back; for "--name=value" optarg points
     inside the current entry, and for a flag optarg is null -- in both of
     those the option is one back. getopt_long_only accepts a long option
     written with one dash or two, hence the two-character test. */
  auto typed_option_name(char * const * const argv) -> std::string
  {
    auto const offset = ((optarg != nullptr) and (optarg == argv[optind - 1])) ? 2 : 1;
    assert(optind > offset);  // argv[0] is the program name, never an option
    std::string name {argv[optind - offset]};
    name.erase(0, name.compare(0, 2, "--") == 0 ? 2 : 1);
    auto const equals = name.find('=');
    if (equals != std::string::npos)
      {
        name.resize(equals);
      }
    return name;
  }


  /* Parse the command line with getopt: set each recognised option's
     Parameters field, record which options were seen in the returned
     vector (indexed by the option_* enum), and terminate on an ambiguous
     or illegal option or a stray non-option argument. */
  auto parse_options(int const argc, char ** argv,
                     std::array<struct option, number_of_options> const & long_options,
                     struct Parameters & parameters) -> std::vector<bool>
  {
    std::vector<bool> options_selected(static_cast<std::size_t>(option_count));

    int options_index = 0;
    int val = 0;  // recognized long option: return 'val' if 'flag' is nullptr

    while ((val = getopt_long_only(argc, argv, "", long_options.data(),
                                 &options_index)) == 0)
      {
        if (options_index < option_count)
          {
            options_selected[static_cast<size_t>(options_index)] = true;
          }

        /* an option that was abbreviated rather than spelled out still names
           exactly one option, so it is honoured; it is only reported */
        {
          auto const * const declared = long_options[static_cast<std::size_t>(options_index)].name;
          auto const typed = typed_option_name(argv);
          if (typed != declared)
            {
              vsearch::warn("Option --" + typed + " is an abbreviation of --"
                            + declared + "; spell it out, as an abbreviation "
                            "stops working when a new option makes it ambiguous");
            }
        }

        switch (options_index)
          {
          case option_help:
            parameters.opt_help = true;
            break;

          case option_version:
            parameters.opt_version = true;
            break;

          case option_alnout:
            parameters.opt_alnout = optarg;
            break;

          case option_usearch_global:
            parameters.input_filename = optarg;
            break;

          case option_db:
            parameters.opt_db = optarg;
            break;

          case option_id:
            parameters.opt_id = args_getdouble(optarg);
            break;

          case option_maxaccepts:
            parameters.opt_maxaccepts = args_getlong(optarg);
            break;

          case option_maxrejects:
            parameters.opt_maxrejects = args_getlong(optarg);
            /* -1 is reserved as the "not set" sentinel (resolved later
               to a command-specific default: 8 for --cluster_fast, 32
               otherwise). Reject negative values here, before that
               fixup, so that an explicit -1 is refused like any other
               negative value instead of being read as "unset". */
            if (parameters.opt_maxrejects < 0)
              {
                fatal("The argument to --maxrejects must not be negative");
              }
            break;

          case option_wordlength:
            parameters.opt_wordlength = args_getlong(optarg);
            /* 0 is reserved as the "not set" sentinel (resolved later
               to a command-specific default); reject an explicit 0 so
               the user-facing range matches the manpage (3..15). */
            if ((parameters.opt_wordlength < 3) or (parameters.opt_wordlength > 15))
              {
                fatal("Argument to --wordlength must be in the range 3 to 15");
              }
            break;

          case option_match:
            parameters.opt_match = args_getlong(optarg);
            break;

          case option_mismatch:
            parameters.opt_mismatch = args_getlong(optarg);
            break;

          case option_fulldp:
            vsearch::warn("Option --fulldp is ignored");
            break;

          case option_strand:
            if (are_same_string(optarg, "plus"))
              {
                parameters.opt_strand = false;
              }
            else if (are_same_string(optarg, "both"))
              {
                parameters.opt_strand = true;
              }
            else
              {
                fatal("The argument to --strand must be plus or both");
              }
            break;

          case option_threads:
            parameters.opt_threads = static_cast<int64_t>(args_getdouble(optarg));
            break;

          case option_gapopen:
            args_get_gap_penalty_string(optarg, true, parameters);
            break;

          case option_gapext:
            args_get_gap_penalty_string(optarg, false, parameters);
            break;

          case option_rowlen:
            parameters.opt_rowlen = args_getlong(optarg);
            break;

          case option_userfields:
            if (not parse_userfields_arg(optarg, parameters))
              {
                fatal("Unrecognized userfield argument");
              }
            break;

          case option_userout:
            parameters.opt_userout = optarg;
            break;

          case option_self:
            parameters.opt_self = true;
            break;

          case option_blast6out:
            parameters.opt_blast6out = optarg;
            break;

          case option_uc:
            parameters.opt_uc = optarg;
            break;

          case option_weak_id:
            parameters.opt_weak_id = args_getdouble(optarg);
            break;

          case option_uc_allhits:
            parameters.opt_uc_allhits = true;
            break;

          case option_notrunclabels:
            parameters.opt_notrunclabels = true;
            break;

          case option_sortbysize:
            parameters.input_filename = optarg;
            break;

          case option_output:
            parameters.opt_output = optarg;
            break;

          case option_minsize:
            parameters.opt_minsize = args_getlong(optarg);
            if (parameters.opt_minsize <= 0)
              {
                fatal("The argument to --minsize must be at least 1");
              }
            break;

          case option_maxsize:
            parameters.opt_maxsize = args_getlong(optarg);
            break;

          case option_relabel:
            parameters.opt_relabel = optarg;
            break;

          case option_sizeout:
            parameters.opt_sizeout = true;
            break;

          case option_derep_fulllength:
            parameters.input_filename = optarg;
            break;

          case option_minseqlength:
            parameters.opt_minseqlength = args_getlong(optarg);
            if (parameters.opt_minseqlength < 0)
              {
                fatal("The argument to --minseqlength must not be negative");
              }
            break;

          case option_minuniquesize:
            parameters.opt_minuniquesize = args_getlong(optarg);
            break;

          case option_topn:
            parameters.opt_topn = args_getlong(optarg);
            /* < 1, not == 0: the manual page specifies a positive integer, and
               a negative value used to pass this guard and then read as "no
               limit" through the unsigned casts in truncate_deck() and
               derep.cpp, silently ignoring the option */
            if (parameters.opt_topn < 1)
              {
                fatal("The argument to --topn must be greater than zero");
              }
            break;

          case option_maxseqlength:
            parameters.opt_maxseqlength = args_getlong(optarg);
            break;

          case option_sizein:
            parameters.opt_sizein = true;
            break;

          case option_sortbylength:
            parameters.input_filename = optarg;
            break;

          case option_matched:
            parameters.opt_matched = optarg;
            break;

          case option_notmatched:
            parameters.opt_notmatched = optarg;
            break;

          case option_dbmatched:
            parameters.opt_dbmatched = optarg;
            break;

          case option_dbnotmatched:
            parameters.opt_dbnotmatched = optarg;
            break;

          case option_fastapairs:
            parameters.opt_fastapairs = optarg;
            break;

          case option_output_no_hits:
            parameters.opt_output_no_hits = true;
            break;

          case option_maxhits:
            parameters.opt_maxhits = args_getlong(optarg);
            break;

          case option_top_hits_only:
            parameters.opt_top_hits_only = true;
            break;

          case option_fasta_width:
            parameters.opt_fasta_width = args_getlong(optarg);
            break;

          /* --query is not a vsearch option: it is how usearch 5 named the
             query file, which vsearch passes as the argument of the search
             command itself. The name is declared in option_specs only so that
             it stops being an abbreviation of another option: getopt accepts
             any unambiguous prefix of a long option name, and "query_cov" was
             the sole name beginning with "query", so --query silently meant
             --query_cov and a query file reached args_getdouble() as the
             anonymous "Illegal option argument". Declaring the name gives it an
             exact match of its own, and this diagnostic. It belongs to no
             valid_options row, and the fatal below fires during parsing, so no
             command can ever accept it. */
          case option_query:
            fatal("--query is not a vsearch option: the query file is the "
                  "argument of the search command itself, as in "
                  "'--usearch_global queries.fasta'. To bound the fraction of "
                  "the query covered by the alignment, spell out --query_cov");

          case option_query_cov:
            parameters.opt_query_cov = args_getdouble(optarg);
            if ((parameters.opt_query_cov < 0.0) or (parameters.opt_query_cov > 1.0))
              {
                fatal("The argument to --query_cov must be in the range 0.0 to 1.0");
              }
            break;

          case option_target_cov:
            parameters.opt_target_cov = args_getdouble(optarg);
            if ((parameters.opt_target_cov < 0.0) or (parameters.opt_target_cov > 1.0))
              {
                fatal("The argument to --target_cov must be in the range 0.0 to 1.0");
              }
            break;

          case option_idprefix:
            parameters.opt_idprefix = args_getlong(optarg);
            if (parameters.opt_idprefix < 0)
              {
                fatal("The argument to --idprefix must not be negative");
              }
            break;

          case option_idsuffix:
            parameters.opt_idsuffix = args_getlong(optarg);
            if (parameters.opt_idsuffix < 0)
              {
                fatal("The argument to --idsuffix must not be negative");
              }
            break;

          case option_minqt:
            parameters.opt_minqt = args_getdouble(optarg);
            break;

          case option_maxqt:
            parameters.opt_maxqt = args_getdouble(optarg);
            break;

          case option_minsl:
            parameters.opt_minsl = args_getdouble(optarg);
            break;

          case option_maxsl:
            parameters.opt_maxsl = args_getdouble(optarg);
            break;

          case option_leftjust:
            parameters.opt_leftjust = true;
            break;

          case option_rightjust:
            parameters.opt_rightjust = true;
            break;

          case option_selfid:
            parameters.opt_selfid = true;
            break;

          case option_maxid:
            parameters.opt_maxid = args_getdouble(optarg);
            break;

          case option_minsizeratio:
            parameters.opt_minsizeratio = args_getdouble(optarg);
            break;

          case option_maxsizeratio:
            parameters.opt_maxsizeratio = args_getdouble(optarg);
            break;

          case option_maxdiffs:
            parameters.opt_maxdiffs = args_getlong(optarg);
            if (parameters.opt_maxdiffs < 0)
              {
                fatal("The argument to --maxdiffs must not be negative");
              }
            break;

          case option_maxsubs:
            parameters.opt_maxsubs = args_getlong(optarg);
            if (parameters.opt_maxsubs < 0)
              {
                fatal("The argument to --maxsubs must not be negative");
              }
            break;

          case option_maxgaps:
            parameters.opt_maxgaps = args_getlong(optarg);
            if (parameters.opt_maxgaps < 0)
              {
                fatal("The argument to --maxgaps must not be negative");
              }
            break;

          case option_mincols:
            parameters.opt_mincols = args_getlong(optarg);
            if (parameters.opt_mincols < 0)
              {
                fatal("The argument to --mincols must not be negative");
              }
            break;

          case option_maxqsize:
            parameters.opt_maxqsize = args_getlong(optarg);
            if (parameters.opt_maxqsize < 0)
              {
                fatal("The argument to --maxqsize must not be negative");
              }
            break;

          case option_mintsize:
            parameters.opt_mintsize = args_getlong(optarg);
            if (parameters.opt_mintsize < 0)
              {
                fatal("The argument to --mintsize must not be negative");
              }
            break;

          case option_mid:
            parameters.opt_mid = args_getdouble(optarg);
            break;

          case option_scramble:
            parameters.input_filename = optarg;
            break;

          case option_scramble_kmer:
            parameters.opt_scramble_kmer = args_getlong(optarg);
            /* K = 1 is mononucleotide scrambling; K >= 2 preserves the
               counts of all j-mers for j <= K (Eulerian-path sampling).
               The upper bound comes from the sampler's vertex ids: the
               (K-1)-mers are packed into a uint64_t, 8 bytes, hence
               K <= 9 (documented in the manual). */
            if ((parameters.opt_scramble_kmer < 1) or (parameters.opt_scramble_kmer > 9))
              {
                fatal("The argument to --scramble_kmer must be in the range 1 to 9");
              }
            break;

          case option_shuffle:
            parameters.input_filename = optarg;
            break;

          case option_randseed:
            parameters.opt_randseed = args_getlong(optarg);
            break;

          case option_maskfasta:
            parameters.input_filename = optarg;
            break;

          case option_hardmask:
            parameters.opt_hardmask = true;
            break;

          case option_qmask:
            if (are_same_string(optarg, "none"))
              {
                parameters.opt_qmask = Masking::none;
              }
            else if (are_same_string(optarg, "dust"))
              {
                parameters.opt_qmask = Masking::dust;
              }
            else if (are_same_string(optarg, "soft"))
              {
                parameters.opt_qmask = Masking::soft;
              }
            else
              {
                parameters.opt_qmask = Masking::error;
              }
            break;

          case option_dbmask:
            if (are_same_string(optarg, "none"))
              {
                parameters.opt_dbmask = Masking::none;
              }
            else if (are_same_string(optarg, "dust"))
              {
                parameters.opt_dbmask = Masking::dust;
              }
            else if (are_same_string(optarg, "soft"))
              {
                parameters.opt_dbmask = Masking::soft;
              }
            else
              {
                parameters.opt_dbmask = Masking::error;
              }
            break;

          case option_cluster_smallmem:
            parameters.input_filename = optarg;
            break;

          case option_cluster_fast:
            parameters.input_filename = optarg;
            break;

          case option_centroids:
            parameters.opt_centroids = optarg;
            break;

          case option_clusters:
            parameters.opt_clusters = optarg;
            break;

          case option_consout:
            parameters.opt_consout = optarg;
            break;

          case option_cons_notruncate:
            parameters.opt_cons_notruncate = true;
            break;

          case option_cons_truncate:
            vsearch::warn("Option --cons_truncate is ignored");
            parameters.opt_cons_truncate = true;
            break;

          case option_msaout:
            parameters.opt_msaout = optarg;
            break;

          case option_usersort:
            parameters.opt_usersort = true;
            break;

          case option_xn:
            parameters.opt_xn = args_getdouble(optarg);
            break;

          case option_iddef:
            parameters.opt_iddef = static_cast<IdentityDefinition>(args_getlong(optarg));
            break;

          case option_slots:
            vsearch::warn("Option --slots is ignored");
            /* the value is not stored, but a non-numeric argument is still
               rejected, as it always was */
            static_cast<void>(args_getlong(optarg));
            break;

          case option_pattern:
            vsearch::warn("Option --pattern is ignored");
            parameters.opt_pattern = optarg;
            break;

          case option_maxclustersize:
            parameters.opt_maxclustersize = args_getlong(optarg);
            break;

          case option_minclustersize:
            parameters.opt_minclustersize = args_getlong(optarg);
            break;

          case option_maxuniquesize:
            parameters.opt_maxuniquesize = args_getlong(optarg);
            break;

          case option_abskew:
            parameters.opt_abskew = args_getdouble(optarg);
            break;

          case option_chimeras:
            parameters.opt_chimeras = optarg;
            break;

          case option_dn:
            parameters.opt_dn = args_getdouble(optarg);
            break;

          case option_mindiffs:
            parameters.opt_mindiffs = static_cast<int>(args_getlong(optarg));
            break;

          case option_mindiv:
            parameters.opt_mindiv = args_getdouble(optarg);
            break;

          case option_minh:
            parameters.opt_minh = args_getdouble(optarg);
            break;

          case option_nonchimeras:
            parameters.opt_nonchimeras = optarg;
            break;

          case option_uchime_denovo:
            parameters.input_filename = optarg;
            break;

          case option_uchime_ref:
            parameters.input_filename = optarg;
            break;

          case option_uchimealns:
            parameters.opt_uchimealns = optarg;
            break;

          case option_uchimeout:
            parameters.opt_uchimeout = optarg;
            break;

          case option_uchimeout5:
            parameters.opt_uchimeout5 = true;
            break;

          case option_alignwidth:
            parameters.opt_alignwidth = static_cast<int>(args_getlong(optarg));
            break;

          case option_allpairs_global:
            parameters.input_filename = optarg;
            break;

          case option_acceptall:
            parameters.opt_acceptall = true;
            break;

          case option_allow_fewer:
            parameters.opt_allow_fewer = true;
            break;

          case option_cluster_size:
            parameters.input_filename = optarg;
            break;

          case option_samout:
            parameters.opt_samout = optarg;
            break;

          case option_log:
            parameters.opt_log = optarg;
            break;

          case option_quiet:
            parameters.opt_quiet = true;
            break;

          case option_fastx_subsample:
            parameters.input_filename = optarg;
            break;

          case option_sample_pct:
            parameters.opt_sample_pct = args_getdouble(optarg);
            break;

          case option_fastq_chars:
            parameters.input_filename = optarg;
            break;

          case option_profile:
            parameters.opt_profile = optarg;
            break;

          case option_sample_size:
            parameters.opt_sample_size = args_getlong(optarg);
            break;

          case option_fastaout:
            parameters.opt_fastaout = optarg;
            break;

          case option_xsize:
            parameters.opt_xsize = true;
            break;

          case option_clusterout_id:
            parameters.opt_clusterout_id = true;
            break;

          case option_clusterout_sort:
            parameters.opt_clusterout_sort = true;
            break;

          case option_borderline:
            parameters.opt_borderline = optarg;
            break;

          case option_relabel_sha1:
            parameters.opt_relabel_sha1 = true;
            break;

          case option_relabel_md5:
            parameters.opt_relabel_md5 = true;
            break;

          case option_derep_prefix:
            parameters.input_filename = optarg;
            break;

          case option_fastq_filter:
            parameters.input_filename = optarg;
            break;

          case option_fastqout:
            parameters.opt_fastqout = optarg;
            break;

          case option_fastaout_discarded:
            parameters.opt_fastaout_discarded = optarg;
            break;

          case option_fastqout_discarded:
            parameters.opt_fastqout_discarded = optarg;
            break;

          case option_fastx_syncpairs:
            parameters.input_filename = optarg;
            break;

          case option_fastaout_orphans:
            parameters.opt_fastaout_orphans = optarg;
            break;

          case option_fastaout_orphans_rev:
            parameters.opt_fastaout_orphans_rev = optarg;
            break;

          case option_fastqout_orphans:
            parameters.opt_fastqout_orphans = optarg;
            break;

          case option_fastqout_orphans_rev:
            parameters.opt_fastqout_orphans_rev = optarg;
            break;

          case option_read_separators:
            parameters.opt_read_separators = optarg;
            break;

          case option_fastq_truncqual:
            parameters.opt_fastq_truncqual = args_getlong(optarg);
            break;

          case option_fastq_maxee:
            parameters.opt_fastq_maxee = args_getdouble(optarg);
            break;

          case option_fastq_trunclen:
            parameters.opt_fastq_trunclen = args_getlong(optarg);
            break;

          case option_fastq_minlen:
            parameters.opt_fastq_minlen = args_getlong(optarg);
            break;

          case option_fastq_stripleft:
            parameters.opt_fastq_stripleft = args_getlong(optarg);
            break;

          case option_fastq_maxee_rate:
            parameters.opt_fastq_maxee_rate = args_getdouble(optarg);
            break;

          case option_fastq_maxns:
            parameters.opt_fastq_maxns = args_getlong(optarg);
            break;

          case option_eeout:
            parameters.opt_eeout = true;
            break;

          case option_fastq_ascii:
            parameters.opt_fastq_ascii = args_get_ascii_offset(optarg);
            break;

          case option_fastq_qmin:
            parameters.opt_fastq_qmin = args_getlong(optarg);
            break;

          case option_fastq_qmax:
            parameters.opt_fastq_qmax = args_getlong(optarg);
            break;

          case option_fastq_qmaxout:
            parameters.opt_fastq_qmaxout = args_getlong(optarg);
            break;

          case option_fastq_stats:
            parameters.input_filename = optarg;
            break;

          case option_fastq_tail:
            parameters.opt_fastq_tail = args_getlong(optarg);
            break;

          case option_fastx_revcomp:
            parameters.input_filename = optarg;
            break;

          case option_label_suffix:
            parameters.opt_label_suffix = optarg;
            break;

          case option_h:
            parameters.opt_help = true;
            break;

          case option_samheader:
            parameters.opt_samheader = true;
            break;

          case option_sizeorder:
            parameters.opt_sizeorder = true;
            break;

          case option_minwordmatches:
            parameters.opt_minwordmatches = args_getlong(optarg);
            if (parameters.opt_minwordmatches < 0)
              {
                fatal("The argument to --minwordmatches must not be negative");
              }
            break;

          case option_v:
            parameters.opt_version = true;
            break;

          case option_relabel_keep:
            parameters.opt_relabel_keep = true;
            break;

          case option_search_exact:
            parameters.input_filename = optarg;
            break;

          case option_search_global:
            parameters.input_filename = optarg;
            break;

          case option_search_oligodb:
            parameters.input_filename = optarg;
            break;

          case option_fastx_mask:
            parameters.input_filename = optarg;
            break;

          case option_min_unmasked_pct:
            parameters.opt_min_unmasked_pct = args_getdouble(optarg);
            break;

          case option_max_unmasked_pct:
            parameters.opt_max_unmasked_pct = args_getdouble(optarg);
            break;

          case option_fastq_convert:
            parameters.input_filename = optarg;
            break;

          case option_fastq_asciiout:
            parameters.opt_fastq_asciiout = args_get_ascii_offset(optarg);
            break;

          case option_fastq_qminout:
            parameters.opt_fastq_qminout = args_getlong(optarg);
            break;

          case option_fastq_mergepairs:
            parameters.input_filename = optarg;
            break;

          case option_fastq_eeout:
            parameters.opt_fastq_eeout = true;
            break;

          case option_fastqout_notmerged_fwd:
            parameters.opt_fastqout_notmerged_fwd = optarg;
            break;

          case option_fastqout_notmerged_rev:
            parameters.opt_fastqout_notmerged_rev = optarg;
            break;

          case option_fastq_minovlen:
            parameters.opt_fastq_minovlen = args_getlong(optarg);
            break;

          case option_fastq_minmergelen:
            parameters.opt_fastq_minmergelen = args_getlong(optarg);
            break;

          case option_fastq_maxmergelen:
            parameters.opt_fastq_maxmergelen = args_getlong(optarg);
            break;

          case option_fastq_nostagger:
            parameters.opt_fastq_nostagger = true;
            break;

          case option_fastq_allowmergestagger:
            parameters.opt_fastq_allowmergestagger = true;
            break;

          case option_fastq_maxdiffs:
            parameters.opt_fastq_maxdiffs = args_getlong(optarg);
            break;

          case option_fastaout_notmerged_fwd:
            parameters.opt_fastaout_notmerged_fwd = optarg;
            break;

          case option_fastaout_notmerged_rev:
            parameters.opt_fastaout_notmerged_rev = optarg;
            break;

          case option_reverse:
            parameters.opt_reverse = optarg;
            break;

          case option_eetabbedout:
            parameters.opt_eetabbedout = optarg;
            break;

          case option_fasta_score:
            parameters.opt_fasta_score = true;
            break;

          case option_fastq_eestats:
            parameters.input_filename = optarg;
            break;

          case option_rereplicate:
            parameters.input_filename = optarg;
            break;

          case option_xdrop_nw:
            /* xdrop_nw ignored */
            vsearch::warn("Option --xdrop_nw is ignored");
            break;

          case option_minhsp:
            /* minhsp ignored */
            vsearch::warn("Option --minhsp is ignored");
            break;

          case option_band:
            /* band ignored */
            vsearch::warn("Option --band is ignored");
            break;

          case option_hspw:
            /* hspw ignored */
            vsearch::warn("Option --hspw is ignored");
            break;

          case option_gzip_decompress:
            parameters.opt_gzip_decompress = true;
            break;

          case option_bzip2_decompress:
            parameters.opt_bzip2_decompress = true;
            break;

          case option_fastq_maxlen:
            parameters.opt_fastq_maxlen = args_getlong(optarg);
            break;

          case option_fastq_truncee:
            parameters.opt_fastq_truncee = args_getdouble(optarg);
            break;

          case option_fastx_filter:
            parameters.input_filename = optarg;
            break;

          case option_otutabout:
            parameters.opt_otutabout = optarg;
            break;

          case option_mothur_shared_out:
            parameters.opt_mothur_shared_out = optarg;
            break;

          case option_biomout:
            parameters.opt_biomout = optarg;
            break;

          case option_fastq_trunclen_keep:
            parameters.opt_fastq_trunclen_keep = args_getlong(optarg);
            break;

          case option_fastq_stripright:
            parameters.opt_fastq_stripright = args_getlong(optarg);
            break;

          case option_no_progress:
            parameters.opt_no_progress = true;
            break;

          case option_fastq_eestats2:
            parameters.input_filename = optarg;
            break;

          case option_ee_cutoffs:
            args_get_ee_cutoffs(optarg, parameters);
            break;

          case option_length_cutoffs:
            args_get_length_cutoffs(optarg, parameters);
            break;

          case option_makeudb_usearch:
            parameters.input_filename = optarg;
            break;

          case option_udb2fasta:
            parameters.input_filename = optarg;
            break;

          case option_udbinfo:
            parameters.input_filename = optarg;
            break;

          case option_udbstats:
            parameters.input_filename = optarg;
            break;

          case option_cluster_unoise:
            parameters.input_filename = optarg;
            break;

          case option_unoise_alpha:
            parameters.opt_unoise_alpha = args_getdouble(optarg);
            break;

          case option_uchime2_denovo:
            parameters.input_filename = optarg;
            break;

          case option_uchime3_denovo:
            parameters.input_filename = optarg;
            break;

          case option_sintax:
            parameters.input_filename = optarg;
            break;

          case option_sintax_cutoff:
            parameters.opt_sintax_cutoff = args_getdouble(optarg);
            break;

          case option_tabbedout:
            parameters.opt_tabbedout = optarg;
            break;

          case option_fastq_maxdiffpct:
            parameters.opt_fastq_maxdiffpct = args_getdouble(optarg);
            if ((parameters.opt_fastq_maxdiffpct < 0.0) or
                (parameters.opt_fastq_maxdiffpct > 100.0))
              {
                fatal("The argument to --fastq_maxdiffpct must be in the range 0.0 to 100.0");
              }
            break;

          case option_fastq_join:
            parameters.input_filename = optarg;
            break;

          case option_join_padgap:
            parameters.opt_join_padgap = optarg;
            break;

          case option_join_padgapq:
            parameters.opt_join_padgapq = optarg;
            parameters.opt_join_padgapq_set_by_user = true;
            break;

          case option_sff_convert:
            parameters.input_filename = optarg;
            break;

          case option_sff_clip:
            parameters.opt_sff_clip = true;
            break;

          case option_fastaout_rev:
            parameters.opt_fastaout_rev = optarg;
            break;

          case option_fastaout_discarded_rev:
            parameters.opt_fastaout_discarded_rev = optarg;
            break;

          case option_fastqout_rev:
            parameters.opt_fastqout_rev = optarg;
            break;

          case option_fastqout_discarded_rev:
            parameters.opt_fastqout_discarded_rev = optarg;
            break;

          case option_xee:
            parameters.opt_xee = true;
            break;

          case option_fastx_getseq:
            parameters.input_filename = optarg;
            break;

          case option_fastx_getseqs:
            parameters.input_filename = optarg;
            break;

          case option_fastx_getsubseq:
            parameters.input_filename = optarg;
            break;

          case option_label_substr_match:
            parameters.opt_label_substr_match = true;
            break;

          case option_label:
            parameters.opt_label = optarg;
            break;

          case option_subseq_start:
            parameters.opt_subseq_start = args_getlong(optarg);
            break;

          case option_subseq_end:
            parameters.opt_subseq_end = args_getlong(optarg);
            break;

          case option_notmatchedfq:
            parameters.opt_notmatchedfq = optarg;
            break;

          case option_label_field:
            parameters.opt_label_field = optarg;
            break;

          case option_label_word:
            parameters.opt_label_word = optarg;
            break;

          case option_label_words:
            parameters.opt_label_words = optarg;
            break;

          case option_labels:
            parameters.opt_labels = optarg;
            break;

          case option_cut:
            parameters.input_filename = optarg;
            break;

          case option_cut_pattern:
            parameters.opt_cut_pattern = optarg;
            break;

          case option_relabel_self:
            parameters.opt_relabel_self = true;
            break;

          case option_derep_id:
            parameters.input_filename = optarg;
            break;

          case option_orient:
            parameters.input_filename = optarg;
            break;

          case option_fasta2fastq:
            parameters.input_filename = optarg;
            break;

          case option_lcaout:
            parameters.opt_lcaout = optarg;
            break;

          case option_lca_cutoff:
            parameters.opt_lca_cutoff = args_getdouble(optarg);
            break;

          case option_fastx_uniques:
            parameters.input_filename = optarg;
            break;

          case option_fastq_qout_max:
            parameters.opt_fastq_qout_max = true;
            break;

          case option_fastq_solexa:
            parameters.opt_fastq_solexa = true;
            break;

          case option_sample:
            /* truncate at first ';' or blank, per manpage: these
               characters are header separators in fasta/fastq labels
               and would break downstream parsing if left in. */
            optarg[std::strcspn(optarg, "; \t\r\n\v\f")] = '\0';
            parameters.opt_sample = optarg;
            /* Nothing left to write means a bare ';sample=' in every
               header, which --otutabout reads back as a column with no
               name: say so rather than annotate silently. */
            if (*parameters.opt_sample == '\0')
              {
                vsearch::warn("--sample is empty or starts with ';' or a blank "
                              "character: headers will carry a bare ';sample=' "
                              "annotation");
              }
            break;

          case option_qsegout:
            parameters.opt_qsegout = optarg;
            break;

          case option_tsegout:
            parameters.opt_tsegout = optarg;
            break;

          case option_derep_smallmem:
            parameters.input_filename = optarg;
            break;

          case option_lengthout:
            parameters.opt_lengthout = true;
            break;

          case option_xlength:
            parameters.opt_xlength = true;
            break;

          case option_chimeras_denovo:
            parameters.input_filename = optarg;
            break;

          case option_chimeras_length_min:
            parameters.opt_chimeras_length_min = static_cast<int>(args_getlong(optarg));
            break;

          case option_chimeras_parts:
            parameters.opt_chimeras_parts = static_cast<int>(args_getlong(optarg));
            break;

          case option_chimeras_parents_max:
            parameters.opt_chimeras_parents_max = static_cast<int>(args_getlong(optarg));
            break;

          case option_chimeras_diff_pct:
            parameters.opt_chimeras_diff_pct = args_getdouble(optarg);
            break;

          case option_sintax_random:
            parameters.opt_sintax_random = true;
            break;

          case option_n_mismatch:
            parameters.opt_n_mismatch = true;
            break;

          case option_fastq_minqual:
            parameters.opt_fastq_minqual = args_getlong(optarg);
            break;

          case option_fastq_truncee_rate:
            parameters.opt_fastq_truncee_rate = args_getdouble(optarg);
            break;

          case option_centroid_sizeout:
            parameters.opt_centroid_sizeout = true;
            break;

          default:
            fatal("Internal error in option parsing");
          }
      }

    /* Terminate if ambiguous or illegal options have been detected */
    if (val != -1)
      {
        std::exit(EXIT_FAILURE);
      }

    /* Terminate after reporting any extra non-option arguments */
    if (optind < argc)
      {
        fatal(std::string("Unrecognized string on command line (")
              + std::string(argv[optind])
              + ")");
      }

    return options_selected;
  }

  /* Identify the single requested command (its row in valid_options), warn if
     options were given with no command, and fatally reject any option that is
     not valid for the chosen command. Returns the command's row index. */
  auto resolve_command(std::vector<bool> const & options_selected,
                       std::array<struct option, number_of_options> const & long_options) -> int
  {
    /* check that only one commmand is specified */
    int commands = 0;
    int k = -1;
    for (int i = 0; i < static_cast<int>(number_of_commands); i++)
      {
        if (options_selected[static_cast<size_t>(valid_options[static_cast<size_t>(i)][0])])
          {
            ++commands;
            k = i;
          }
      }
    if (commands > 1)
      {
        fatal("More than one command specified");
      }

    /* check that only valid options are specified */
    if (commands == 0)
      {
        /* check if any options are specified */
        bool any_options = false;
        for (bool const i: options_selected)
          {
            if (i)
              {
                any_options = true;
              }
          }
        if (any_options)
          {
            vsearch::warn("Options given, but no valid command specified.");
          }
      }
    else
      {
        int invalid_options = 0;
        for (int i = 0; i < option_count; i++)
          {
            if (options_selected[static_cast<size_t>(i)])
              {
                int j = 0;
                bool option_is_valid = false;
                while ((static_cast<size_t>(j) < max_number_of_options_per_command) and
                       (valid_options[static_cast<size_t>(k)][static_cast<size_t>(j)] >= 0))
                  {
                    if (valid_options[static_cast<size_t>(k)][static_cast<size_t>(j)] == i)
                      {
                        option_is_valid = true;
                        break;
                      }
                    ++j;
                  }
                if (not option_is_valid)
                  {
                    ++invalid_options;

                    if (invalid_options == 1)
                      {
                        fprint(stderr, "Fatal error: Invalid options to command ");
                        std::fputs(long_options[static_cast<size_t>(valid_options[static_cast<size_t>(k)][0])].name, stderr);
                        fprint(stderr, '\n');
                        fprint(stderr, "Invalid option(s):");
                      }
                    fprint(stderr, " --");
                    std::fputs(long_options[static_cast<size_t>(i)].name, stderr);
                  }
              }
          }

        if (invalid_options > 0)
          {
            fprint(stderr, "\nThe valid options for the ");
            std::fputs(long_options[static_cast<size_t>(valid_options[static_cast<size_t>(k)][0])].name, stderr);
            fprint(stderr, " command are:");
            int count = 0;
            for (int j = 1;
                 (static_cast<size_t>(j) < max_number_of_options_per_command) and
                 (valid_options[static_cast<size_t>(k)][static_cast<size_t>(j)] >= 0);
                 j++)
              {
                fprint(stderr, " --");
                std::fputs(long_options[static_cast<size_t>(valid_options[static_cast<size_t>(k)][static_cast<size_t>(j)])].name, stderr);
                ++count;
              }
            if (count == 0)
              {
                fprint(stderr, " (none)");
              }
            fprint(stderr, '\n');
            std::exit(EXIT_FAILURE);
          }
      }
    return k;
  }

  /* The commands that run a worker pool; every other command is
     single-threaded, and --threads above 1 draws a warning there. */
  auto is_multithreaded(Command const command) -> bool
  {
    switch (command)
      {
      case Command::allpairs_global:
      /* the four denovo chimera commands run in batches that reproduce their
         single-threaded result (chimera_denovo_batches in core/chimera.cpp) */
      case Command::chimeras_denovo:
      case Command::cluster_fast:
      case Command::cluster_size:
      case Command::cluster_smallmem:
      case Command::cluster_unoise:
      case Command::fastq_mergepairs:
      case Command::fastx_mask:
      /* Partially: only its masking phase is parallel (apply_masking ->
         dust_all, the same work-stealing pool --fastx_mask and the database
         side of --usearch_global already use). Reading, indexing and writing
         the UDB stay serial, so the speed-up is bounded by the masking share
         of the run, and past a handful of threads it is bounded instead by
         dust_all's per-sequence mutex. */
      case Command::makeudb_usearch:
      case Command::maskfasta:
      case Command::search_exact:
      case Command::search_global:
      case Command::search_oligodb:
      case Command::sintax:
      case Command::uchime2_denovo:
      case Command::uchime3_denovo:
      case Command::uchime_denovo:
      case Command::uchime_ref:
      case Command::usearch_global:
        return true;
      default:
        return false;
      }
  }

  /* The five chimera-detection commands, all served by core/chimera.cpp. */
  auto is_chimera_command(Command const command) -> bool
  {
    switch (command)
      {
      case Command::uchime_denovo:
      case Command::uchime2_denovo:
      case Command::uchime3_denovo:
      case Command::uchime_ref:
      case Command::chimeras_denovo:
        return true;
      default:
        return false;
      }
  }


  /* the detection algorithm a chimera command runs (see commands/uchime*.cpp
     and commands/chimeras_denovo.cpp) */
  auto chimera_mode(Command const command) -> ChimeraMode
  {
    assert(is_chimera_command(command));
    switch (command)
      {
      case Command::uchime_ref:
        return ChimeraMode::uchime_ref;
      case Command::uchime_denovo:
        return ChimeraMode::uchime_denovo;
      case Command::uchime2_denovo:
        return ChimeraMode::uchime2_denovo;
      case Command::uchime3_denovo:
        return ChimeraMode::uchime3_denovo;
      case Command::chimeras_denovo:
      default:
        return ChimeraMode::chimeras_denovo;
      }
  }

  /* The four clustering commands, all served by core/cluster.cpp. */
  auto is_clustering_command(Command const command) -> bool
  {
    switch (command)
      {
      case Command::cluster_fast:
      case Command::cluster_size:
      case Command::cluster_smallmem:
      case Command::cluster_unoise:
        return true;
      default:
        return false;
      }
  }

  /* The commands whose default --minseqlength is 32 rather than 1: they index
     or compare k-mers, and a sequence shorter than a word is not usable. */
  auto has_long_minseqlength_default(Command const command) -> bool
  {
    switch (command)
      {
      case Command::cluster_fast:
      case Command::cluster_size:
      case Command::cluster_smallmem:
      case Command::cluster_unoise:
      case Command::derep_fulllength:
      case Command::derep_id:
      case Command::derep_prefix:
      case Command::makeudb_usearch:
      case Command::sintax:
      case Command::usearch_global:
        return true;
      default:
        return false;
      }
  }

  /* Resolve the thread count: validate the --threads range, use all cores for
     the multithreaded commands (otherwise force a single thread, warning if the
     user asked for more), and warn about --sintax --randseed across threads. */
  auto configure_threads(int const k, Command const command,
                         std::array<struct option, number_of_options> const & long_options,
                         struct Parameters & parameters) -> void
  {
    /* multi-threaded commands */

    validate_thread_count(parameters.opt_threads);

    if (is_multithreaded(command))
      {
        if (parameters.opt_threads == 0)
          {
            /* The cores this run may use, not the machine's; see os/system.hpp
               and the same default in parameters.cpp. */
            parameters.opt_threads = system_get_available_cores();
          }
      }
    else
      {
        /* k < 0 means no command was given (see the caller), and there is then
           no command name to put in the warning; valid_options[(size_t) -1]
           was an out-of-bounds read, so `vsearch --threads 2` with no command
           crashed here instead of reaching the usage summary. */
        if ((parameters.opt_threads > 1) and (k >= 0))
          {
            vsearch::warn(std::string("The ")
                          + long_options[static_cast<size_t>(valid_options[static_cast<size_t>(k)][0])].name
                          + " command does not support multithreading.\nOnly 1 thread used.");
          }
        parameters.opt_threads = 1;
      }
    /* a stale warning about --sintax --randseed with multiple threads was
       removed here: the per-query RNG is seeded from a per-query substream,
       so the classification is reproducible whatever the thread count (as
       the manual states, and as tested) */
  }

  /* The origin of the quality symbols this command writes. Only the CLI can
     work this out: it is the one caller that knows which command was asked
     for. A library session sets no opt_<command> pointer at all, which is why
     QualityOrigin is a parameter everywhere else rather than something derived
     from the struct. */
  auto cli_quality_origin(Command const command) -> QualityOrigin
  {
    if (command == Command::fastq_mergepairs)
      {
        return QualityOrigin::merged;
      }
    if (command == Command::fasta2fastq)
      {
        return QualityOrigin::generated;
      }
    return QualityOrigin::passed_through;
  }


  /* --fastq_qmax and --fastq_qmaxout default to the highest score the chosen
     encoding can represent. That ceiling is 126 - offset, so it is only known
     once --fastq_ascii and --fastq_asciiout have been parsed: the member
     initializers in Parameters state the Sanger value (93), and this lowers it
     to 62 when the Solexa offset was requested and the bound itself was not.
     An explicit --fastq_qmax is never touched, so the sum rules in
     validate_option_values() still reject a bound the offset cannot carry.

     Doing it here rather than in the initializer is what keeps
     --fastq_ascii 64 working: a flat default of 93 would make 64 + 93 = 157
     fail the sum rule before a single byte was read. */
  auto resolve_quality_bound_defaults(std::vector<bool> const & options_selected,
                                      Command const command,
                                      struct Parameters & parameters) -> void
  {
    if (not options_selected[option_fastq_qmax])
      {
        parameters.opt_fastq_qmax =
          highest_printable_ascii - parameters.opt_fastq_ascii;
      }

    /* --fastq_solexa reads scores on the Solexa scale, whose floor is -5.
       The input range check runs before the conversion, on the raw Solexa
       score, so without this default every genuine Solexa file would stop on
       its first low-quality symbol -- and the --fastq_qmin message carries no
       "please use" hint the way the --fastq_qmax one does. An explicit
       --fastq_qmin still wins, and the bound is resolved here rather than in
       apply_command_defaults() so that validate_option_values() below still
       puts it through the sum rules.

       The matching ceiling needs no code: --fastq_solexa requires
       --fastq_ascii 64, and the block above already derives 62 from it. */
    if (parameters.opt_fastq_solexa and
        (not options_selected[option_fastq_qmin]))
      {
        parameters.opt_fastq_qmin = solexa_lowest_quality;
      }

    if (not options_selected[option_fastq_qmaxout])
      {
        /* --fastq_qmaxout follows the input bound where quality passes
           *through* vsearch (--fastq_convert, --fastx_uniques,
           --sff_convert), and keeps the pre-2.32.0 41 where vsearch
           *generates* the score:

           - --fasta2fastq has no input quality at all and fills every
             position with the highest score the option allows, so the new
             ceiling would promote its fabricated scores from Q41 to Q93,
             asserting a confidence the invented data does not have;
           - --fastq_mergepairs caps the Edgar & Flyvbjerg posterior of a
             merged base, which is a computed quantity rather than a symbol
             read from a file. At 93 two agreeing Q40 bases score Q85 instead
             of the clamped Q41, which changes the output of the most-used
             command for every user, Illumina included.

           The --fastq_mergepairs half is a deliberate deviation from
           torognes/vsearch#609, which asks for --fastq_qmaxout 93
           unconditionally. Reviewed and kept on 2026-08-29, on the grounds
           above, and recorded in the v2.32.0 changelog entry; mapping
           --fastq_mergepairs to QualityOrigin::passed_through in
           cli_quality_origin() is the whole of the change needed to follow
           #609 literally, should that be revisited.

           The rule itself now lives in resolve_fastq_qmaxout() so that
           MergePairs can apply the same one in a library session, where there
           is no command to read it off. */
        parameters.opt_fastq_qmaxout =
          resolve_fastq_qmaxout(parameters, cli_quality_origin(command));
      }

    /* From here on the CLI's consumers -- fasta2fastq.cpp, fastq_convert.cpp,
       sff_convert.cpp and derep.cpp -- read opt_fastq_qmaxout directly, which
       is only correct because this function has just settled it. A command
       reaching them without passing through here would clamp every quality to
       the sentinel. */
    assert(parameters.opt_fastq_qmaxout != fastq_qmaxout_unset);
  }


  /* Validate option value ranges (fatal on out-of-range input) and resolve the
     co-dependent defaults that must be settled alongside the range checks
     (weak_id, maxrejects, wordlength, ...). */
  auto validate_option_values(std::vector<bool> const & options_selected,
                              Command const command,
                              struct Parameters & parameters) -> void
  {
    if (command == Command::cluster_unoise)
      {
        /* 0.90 is the UNOISE default identity floor, not a forced value:
           a user-supplied --weak_id takes precedence (it used to be
           silently overwritten). The clamp below is skipped for unoise,
           whose --id is unused and left at its sentinel. */
        if (not options_selected[option_weak_id])
          {
            parameters.opt_weak_id = 0.90;
          }
      }
    else
      if (parameters.opt_weak_id > parameters.opt_id)
        {
          parameters.opt_weak_id = parameters.opt_id;
        }

    if (parameters.opt_maxrejects == -1)
      {
        if (command == Command::cluster_fast)
          {
            parameters.opt_maxrejects = 8;
          }
        else
          {
            parameters.opt_maxrejects = 32;
          }
      }

    if (parameters.opt_wordlength == 0)
      {
        /* set default word length */
        if (command == Command::orient)
          {
            parameters.opt_wordlength = 12;
          }
        else
          {
            parameters.opt_wordlength = 8;
          }
      }

    /* Both scores take the full 16-bit signed range on
       purpose: a zero or negative --match and a positive
       --mismatch are accepted (see the manual). */
    if ((parameters.opt_match > max_alignment_score) or
        (parameters.opt_match < -max_alignment_score))
      {
        fatal("The argument to --match must be in the range -32767 to 32767");
      }

    if ((parameters.opt_mismatch > max_alignment_score) or
        (parameters.opt_mismatch < -max_alignment_score))
      {
        fatal("The argument to --mismatch must be in the range -32767 to 32767");
      }


    if (parameters.opt_alignwidth < 0)
      {
        fatal("The argument to --alignwidth must not be negative");
      }

    if (parameters.opt_rowlen < 0)
      {
        fatal("The argument to --rowlen must not be negative");
      }

    if (parameters.opt_qmask == Masking::error)
      {
        fatal("The argument to --qmask must be none, dust or soft");
      }

    if (parameters.opt_dbmask == Masking::error)
      {
        fatal("The argument to --dbmask must be none, dust or soft");
      }

    if ((parameters.opt_sample_pct < 0.0) or (parameters.opt_sample_pct > 100.0))
      {
        fatal("The argument to --sample_pct must be in the range 0.0 to 100.0");
      }

    if (parameters.opt_sample_size < 0)
      {
        fatal("The argument to --sample_size must not be negative");
      }

    if ((((parameters.opt_relabel != nullptr) ? 1 : 0) +
         static_cast<int>(parameters.opt_relabel_md5) +
         static_cast<int>(parameters.opt_relabel_self) +
         static_cast<int>(parameters.opt_relabel_sha1)) > 1)
      {
        fatal("Specify only one of --relabel, --relabel_self, --relabel_sha1, or --relabel_md5");
      }

    if (parameters.opt_fastq_tail < 1)
      {
        fatal("The argument to --fastq_tail must be greater than zero");
      }

    if ((parameters.opt_min_unmasked_pct < 0.0) or (parameters.opt_min_unmasked_pct > 100.0))
      {
        fatal("The argument to --min_unmasked_pct must be between 0.0 and 100.0");
      }

    if ((parameters.opt_max_unmasked_pct < 0.0) or (parameters.opt_max_unmasked_pct > 100.0))
      {
        fatal("The argument to --max_unmasked_pct must be between 0.0 and 100.0");
      }

    if (parameters.opt_min_unmasked_pct > parameters.opt_max_unmasked_pct)
      {
        fatal("The argument to --min_unmasked_pct cannot be larger than --max_unmasked_pct");
      }

    if ((parameters.opt_fastq_ascii != 33) and (parameters.opt_fastq_ascii != 64))
      {
        fatal("The argument to --fastq_ascii must be 33 or 64");
      }

    /* Solexa scores share the offset 64 with phred+64 and nothing else, so
       reading them at any other offset is meaningless rather than merely
       unusual. Rejecting at parse time keeps the question out of the
       conversion table in commands/fastq_convert.cpp. Placed after the check
       above, so an invalid offset is reported as such first. */
    if (parameters.opt_fastq_solexa and
        (parameters.opt_fastq_ascii != solexa_ascii_offset))
      {
        fatal("--fastq_solexa requires --fastq_ascii 64");
      }

    if (parameters.opt_fastq_qmin > parameters.opt_fastq_qmax)
      {
        fatal("The argument to --fastq_qmin cannot be greater than --fastq_qmax");
      }

    if (parameters.opt_fastq_ascii + parameters.opt_fastq_qmin < lowest_printable_ascii)
      {
        fatal("Sum of arguments to --fastq_ascii and --fastq_qmin must be no less than 33");
      }

    if (parameters.opt_fastq_ascii + parameters.opt_fastq_qmax > highest_printable_ascii)
      {
        fatal("Sum of arguments to --fastq_ascii and --fastq_qmax must be no more than 126");
      }

    if (parameters.opt_fastq_qminout > parameters.opt_fastq_qmaxout)
      {
        fatal("The argument to --fastq_qminout cannot be larger than --fastq_qmaxout");
      }

    if ((parameters.opt_fastq_asciiout != 33) and (parameters.opt_fastq_asciiout != 64))
      {
        fatal("The argument to --fastq_asciiout must be 33 or 64");
      }

    /* Both output bounds are stated against the offset this command writes
       with, not against --fastq_asciiout unconditionally: --fastq_mergepairs
       encodes with --fastq_ascii and does not accept --fastq_asciiout. Naming
       the wrong offset erred in both directions -- it left the ceiling's whole
       range 63..93 unguarded, so --fastq_ascii 64 --fastq_qmaxout 93 wrote
       byte 157 (a SIGSEGV in 2.31.0); and it refused a --fastq_qminout that
       offset 64 represents perfectly well, since 64 - 31 is still '!'. */
    auto const origin = cli_quality_origin(command);
    auto const output_offset = fastq_output_offset(parameters, origin);
    std::string const offset_option =
      (origin == QualityOrigin::merged) ? "--fastq_ascii" : "--fastq_asciiout";

    if (output_offset + parameters.opt_fastq_qminout < lowest_printable_ascii)
      {
        fatal("Sum of arguments to " + offset_option
              + " and --fastq_qminout must be no less than 33");
      }

    if (output_offset + parameters.opt_fastq_qmaxout > highest_printable_ascii)
      {
        fatal("Sum of arguments to " + offset_option
              + " and --fastq_qmaxout must be no more than 126");
      }

    if (parameters.opt_gzip_decompress and parameters.opt_bzip2_decompress)
      {
        fatal("Specify either --gzip_decompress or --bzip2_decompress, not both");
      }

    if (parameters.opt_cons_notruncate and parameters.opt_cons_truncate)
      {
        fatal("Specify either --cons_truncate or --cons_notruncate, not both");
      }

    /* --db and the query both map "-" to a duplicate of standard input, so
       giving "-" to both makes the two readers race over the same stream and
       silently return no hits. Reject that ambiguous spelling; feed one of
       them through an explicit stream path (/dev/stdin, a named pipe, or a
       process substitution) instead. --db is only valid for the five search
       commands, so a non-null --db means the input file is one of their
       queries; every other command leaves --db unset and cannot reach the
       fatal below. */
    {
      auto const reads_stdin = [](char const * name) -> bool {
        return (name != nullptr) and (std::strcmp(name, "-") == 0);
      };
      if (reads_stdin(parameters.opt_db) and reads_stdin(parameters.input_filename))
        {
          fatal("Cannot read both the query and the database from standard "
                "input; give one of them an explicit path such as /dev/stdin, "
                "a named pipe, or a process substitution");
        }
    }

    if ((parameters.opt_sintax_cutoff < 0.0) or (parameters.opt_sintax_cutoff > 1.0))
      {
        fatal("The argument to sintax_cutoff must be in the range 0.0 to 1.0");
      }

    if ((parameters.opt_lca_cutoff <= 0.5) or (parameters.opt_lca_cutoff > 1.0))
      {
        fatal("The argument to lca_cutoff must be larger than 0.5, but not larger than 1.0");
      }

    if (parameters.opt_minuniquesize < 1)
      {
        fatal("The argument to minuniquesize must be at least 1");
      }

    if (parameters.opt_maxuniquesize < 1)
      {
        fatal("The argument to maxuniquesize must be at least 1");
      }

    /* An inverted range is legal but selects nothing: warn instead of
       silently writing an empty file. Only the abundance filter is
       concerned; a --uc output is not abundance-filtered and stays
       complete. */
    if (parameters.opt_minuniquesize > parameters.opt_maxuniquesize)
      {
        vsearch::warn("--minuniquesize is larger than --maxuniquesize: "
                      "no sequence will satisfy the abundance filter");
      }

    if (parameters.opt_minclustersize < 1)
      {
        fatal("The argument to minclustersize must be at least 1");
      }

    if (parameters.opt_maxclustersize < 1)
      {
        fatal("The argument to maxclustersize must be at least 1");
      }

    /* Same as the minuniquesize/maxuniquesize warning above: an inverted
       range selects no cluster for the filtered outputs (issue #263). */
    if (parameters.opt_minclustersize > parameters.opt_maxclustersize)
      {
        vsearch::warn("--minclustersize is larger than --maxclustersize: "
                      "no cluster will satisfy the cluster size filter");
      }

    /* the cluster size filter only acts on outputs written once clusters
       are complete (issue #263); without any of them it does nothing */
    auto const has_cluster_size_filter =
      options_selected[option_minclustersize] or options_selected[option_maxclustersize];
    auto const has_filtered_output =
      (parameters.opt_clusters != nullptr) or (parameters.opt_centroids != nullptr) or
      (parameters.opt_consout != nullptr) or (parameters.opt_msaout != nullptr) or
      (parameters.opt_profile != nullptr);
    if (has_cluster_size_filter and not has_filtered_output)
      {
        vsearch::warn("--minclustersize and --maxclustersize have no effect without "
                      "--clusters, --centroids, --consout, --msaout or --profile");
      }

    if (parameters.opt_maxsize < 1)
      {
        fatal("The argument to maxsize must be at least 1");
      }

    if (parameters.opt_maxhits < 0)
      {
        fatal("The argument to maxhits cannot be negative");
      }

    if (parameters.opt_chimeras_length_min < 1)
      {
        fatal("The argument to chimeras_length_min must be at least 1");
      }

    if ((parameters.opt_chimeras_diff_pct < 0.0) or (parameters.opt_chimeras_diff_pct > 50.0))
      {
        fatal("The argument to chimeras_diff_pct must be in the range 0.0 to 50.0");
      }

    if (options_selected[option_chimeras_parts] and
        ((parameters.opt_chimeras_parts < 2) or (parameters.opt_chimeras_parts > 100)))
      {
        fatal("The argument to chimeras_parts must be in the range 2 to 100");
      }

    /* --fasta_width accepts 0 to disable line wrapping (documented);
       reject only negative values. */
    if (parameters.opt_fasta_width < 0)
      {
        fatal("The argument to --fasta_width cannot be negative");
      }

    if (parameters.opt_maxseqlength < 1)
      {
        fatal("The argument to --maxseqlength must be a positive integer");
      }

    // The sequence length is narrowed to int in the search/cluster/chimera
    // engine (searchinfo_s::qseqlen, sized as qseqlen + buffer_headroom), so a
    // longer sequence would wrap negative and overflow the per-query buffer. Cap
    // the option at INT_MAX - buffer_headroom so that cannot happen; this mirrors
    // the header length limit enforced in fastx_filter_header.
    static constexpr int maxseqlength_limit =
      std::numeric_limits<int>::max() - buffer_headroom;
    if (parameters.opt_maxseqlength > maxseqlength_limit)
      {
        std::string const message =
          std::string("The argument to --maxseqlength cannot exceed ")
          + decimal::to_text(maxseqlength_limit)
          + " (INT_MAX - "
          + decimal::to_text(buffer_headroom)
          + ")";
        fatal(message);
      }

    if ((command == Command::chimeras_denovo) and (not options_selected[option_alignwidth]))
      {
        parameters.opt_alignwidth = 60;
      }

    /* --xn weights the 'no' votes of the uchime scoring function, which
       --chimeras_denovo never evaluates: it routes to eval_parents_long(),
       where a called query is chimeric by construction. The option is
       accepted for the four --uchime* commands only, and the log already
       omits xn/dn/xa for this one. */
    if ((command == Command::chimeras_denovo) and options_selected[option_xn])
      {
        vsearch::warn("Option --xn is ignored by --chimeras_denovo "
                      "(it only affects the --uchime* commands)");
      }
  }


  /* The one argument of --relabel that is not a literal prefix: '@' asks for
     the sample identifier derived from the input file name (usearch
     compatibility, torognes/vsearch#202). Only the whole argument counts --
     "@x", "x@" and "@@" stay literal, as they do in usearch. */
  constexpr char const * relabel_at_argument = "@";

  /* Resolve '@' into that identifier, once. The header printer runs for every
     record written, so deriving it there would rebuild a std::string per
     record.

     Runs after validate_option_values(), which is what lets its "Specify only
     one of --relabel, --relabel_self, ..." check reject --relabel @
     --relabel_md5 while knowing nothing about '@': at that point the option is
     still spelled in opt_relabel. Clearing opt_relabel here afterwards leaves
     exactly one of the five relabel modes selected, which is the invariant
     every consumer switches on. */
  auto resolve_relabel_at(struct Parameters & parameters) -> void
  {
    if ((parameters.opt_relabel == nullptr) or
        (std::strcmp(parameters.opt_relabel, relabel_at_argument) != 0))
      {
        return;
      }

    /* No command means no input file name. The missing-command error is the
       one the user needs; a complaint about --relabel would bury it. */
    if (parameters.input_filename == nullptr)
      {
        return;
      }

    /* Standard input has no name to derive from, and is the one case that
       errors: '>-.1' is a header nobody asked for, and a refusal can be
       relaxed later where a silent fallback could not be tightened. The other
       stream spellings -- /dev/stdin, the /dev/fd/N of a process
       substitution, a named pipe -- do have names, and a named pipe called
       'runA_1.fifo' is exactly the case whose name should be used, so they
       are treated as the ordinary paths they are. */
    if (std::strcmp(parameters.input_filename, "-") == 0)
      {
        fatal("--relabel @ requires a file name; standard input ('-') has none");
      }

    parameters.opt_relabel_sample = vsearch::sample_identifier(parameters.input_filename);
    parameters.opt_relabel_at = true;
    parameters.opt_relabel = nullptr;

    /* A name starting with '_' or '.' derives nothing. usearch allows that
       silently and writes '>.1'; vsearch writes the same record and says why,
       as --sample already does when its own argument truncates to nothing. */
    if (parameters.opt_relabel_sample.empty())
      {
        vsearch::warn(std::string {"--relabel @ derived an empty sample identifier from '"} +
                      parameters.input_filename +
                      "': labels will be '.1', '.2', ...");
      }
  }


  /* Apply the generic sentinel fixups and the command-specific defaults
     (minsize, abskew, minseqlength, sintax label handling). */
  auto apply_command_defaults(std::vector<bool> const & options_selected,
                              Command const command,
                              struct Parameters & parameters) -> void
  {
    /* TODO: check valid range of gap penalties */

    /* adapt/adjust parameters */

    /* Resolve the derived values (maxhits/minwordmatches sentinels, gap-penalty
       adjustment) and validate the shared ranges. The command-aware defaults
       for weak_id/maxrejects/wordlength/threads were already applied by
       validate_option_values() and configure_threads(), so the CLI calls these
       two helpers directly rather than the vsearch_apply_defaults_fixups()
       umbrella (whose generic defaults would be redundant no-ops here).
       Command-specific overrides (abskew, minsize for unoise) follow below. */
    parameters_resolve_derived(parameters);
    parameters_validate(parameters);

    /* set default opt_minsize depending on command */
    if (parameters.opt_minsize == 0)
      {
        if (command == Command::cluster_unoise)
          {
            parameters.opt_minsize = 8;
          }
        else
          {
            parameters.opt_minsize = 1;
          }
      }

    /* set default opt_abskew depending on command */
    if (not options_selected[option_abskew])
      {
        if (command == Command::chimeras_denovo)
          {
            parameters.opt_abskew = abskew_default_chimeras_denovo;
          }
        else if (command == Command::uchime3_denovo)
          {
            parameters.opt_abskew = abskew_default_uchime3;
          }
        else
          {
            parameters.opt_abskew = abskew_default;
          }
      }

    /* set default opt_minseqlength depending on command */

    if (parameters.opt_minseqlength < 0)
      {
        if (has_long_minseqlength_default(command))
          {
            parameters.opt_minseqlength = 32;
          }
        else
          {
            parameters.opt_minseqlength = 1;
          }
      }

    /* Same as the minuniquesize/maxuniquesize warning above, for the
       length filter; checked here because opt_minseqlength is a -1
       sentinel until the command default just resolved it. */
    if (parameters.opt_minseqlength > parameters.opt_maxseqlength)
      {
        vsearch::warn("--minseqlength is larger than --maxseqlength: "
                      "no sequence will satisfy the length filter");
      }

    if (command == Command::sintax)
      {
      parameters.opt_notrunclabels = true;
      }

    /* Command-specific option overrides, moved here from the former
       dispatch-time cmd_* wrappers so the command handlers receive a fully
       resolved, unmodified Parameters. */
    if (command == Command::allpairs_global)
      {
        parameters.opt_strand = false;
        parameters.opt_uc_allhits = true;
      }

    /* --search_oligodb looks for every occurrence of short oligos: on both
       strands, without masking (a primer site may well be low-complexity),
       within usearch's default of two differences, and reporting occurrences
       truncated by a read end as long as three quarters of the oligo lie
       inside the read: at one half, random partial matches at read ends
       outnumbered the real truncated barcodes seven to one on a nanopore
       run (1.7 M reads, 96 barcodes of 24 nt, --maxdiffs 3, 2026-09-29:
       2,456,380 against 340,343), and at three quarters they are 1,181
       against 38,879. */
    if (command == Command::search_oligodb)
      {
        if (not options_selected[option_strand])
          {
            parameters.opt_strand = true;
          }
        if (not options_selected[option_qmask])
          {
            parameters.opt_qmask = Masking::none;
          }
        if (not options_selected[option_maxdiffs])
          {
            parameters.opt_maxdiffs = default_oligo_maxdiffs;
          }
        if (not options_selected[option_target_cov])
          {
            parameters.opt_target_cov = default_oligo_target_cov;
          }
      }

    if (command == Command::rereplicate)
      {
        parameters.opt_xsize = true;
      }

    if ((command == Command::fastq_join) and
        (not parameters.opt_join_padgapq_set_by_user))
      {
        // Q40 with an offset of 33 ('I') or of 64 ('h'); the default
        // quality padding always matches the sequence padding in length
        // (the manual documents this, and --join_padgap alone used to be
        // fatal when its length differed from the fixed 8-char default)
        auto const quality_padding_symbol =
          (parameters.opt_fastq_ascii != sanger_ascii_offset) ? 'h' : 'I';
        parameters.opt_join_padgapq =
          std::string(parameters.opt_join_padgap.length(), quality_padding_symbol);
      }
  }


  /* Validate the chimera-detection options. Relocated verbatim from the former
     cmd_chimera(); runs only when a chimera command is active and after
     apply_command_defaults() has resolved opt_abskew's command-specific default,
     so it sees exactly the configuration the command dispatch used to. */
  auto validate_chimera_options(Command const command,
                                struct Parameters const & parameters) -> void
  {
    if (not is_chimera_command(command))
      {
        return;
      }

    if ((command == Command::uchime_ref) and (parameters.opt_db == nullptr))
      {
        fatal("Database filename not specified with --db");
      }

    if (parameters.opt_abskew < abskew_minimum)
      {
        fatal("Argument to --abskew must be >= 1.0");
      }

    chimera_validate_parameters(parameters, chimera_mode(command));
  }


  /* A command listed in commands_requiring_an_output must be given at least one
     of the output options its valid_options row accepts. Both halves of that
     sentence are read from the option tables, so an output option added to a
     command's row counts here as soon as it is declared in output_options --
     the six hand-maintained option chains this replaced had each drifted from
     the rows they were meant to mirror. `row` is the index resolve_command()
     returned; a negative value means no command was given, which the parser
     has already reported. */
  auto validate_outputs_specified(int const row, struct Parameters const & parameters) -> void
  {
    if (row < 0)
      {
        return;
      }
    auto const & accepted_options = valid_options[static_cast<std::size_t>(row)];
    auto const requires_an_output =
      std::find(commands_requiring_an_output.begin(),
                commands_requiring_an_output.end(),
                accepted_options[0]) != commands_requiring_an_output.end();
    if (not requires_an_output)
      {
        return;
      }

    auto const is_specified = [&](OutputOptionSpec const & spec) -> bool {
      return (parameters.*spec.filename != nullptr) and
        command_accepts_option(accepted_options, spec.option);
    };
    if (std::none_of(output_options.begin(), output_options.end(), is_specified))
      {
        fatal("No output files specified");
      }
  }


  /* Validate the requirements of the remaining commands. Relocated from the
     former cmd_* dispatch wrappers so that all command-line validation happens
     during args_init(); each block runs only when its command is active and
     after apply_command_defaults() has resolved the relevant defaults, so it
     sees exactly the configuration the command dispatch used to. */
  auto validate_command_requirements(Command const command,
                                     struct Parameters const & parameters) -> void
  {
    auto const is_identity_in_range = (parameters.opt_id >= 0.0) and (parameters.opt_id <= 1.0);
    if ((command == Command::allpairs_global) and
        (not parameters.opt_acceptall) and (not is_identity_in_range))
      {
        fatal("Specify either --acceptall or --id with an identity from 0.0 to 1.0");
      }

    if (command == Command::usearch_global)
      {
        if (parameters.opt_db == nullptr)
          {
            fatal("Database filename not specified with --db");
          }

        if ((parameters.opt_id < 0.0) or (parameters.opt_id > 1.0))
          {
            fatal("Identity between 0.0 and 1.0 must be specified with --id");
          }
      }

    /* the same two requirements as --usearch_global: the pre-filter is what
       differs between the two commands, not what they need to run */
    if (command == Command::search_global)
      {
        if (parameters.opt_db == nullptr)
          {
            fatal("Database filename not specified with --db");
          }

        if ((parameters.opt_id < 0.0) or (parameters.opt_id > 1.0))
          {
            fatal("Identity between 0.0 and 1.0 must be specified with --id");
          }
      }

    if ((command == Command::search_exact) and (parameters.opt_db == nullptr))
      {
        fatal("Database filename not specified with --db");
      }

    if ((command == Command::search_oligodb) and (parameters.opt_db == nullptr))
      {
        fatal("Oligo database filename not specified with --db");
      }

    if (command == Command::fastx_subsample)
      {
        if ((parameters.opt_fastaout == nullptr) and (parameters.opt_fastqout == nullptr))
          {
            fatal("Specify output files for subsampling with --fastaout and/or --fastqout");
          }

        if ((parameters.opt_sample_pct > 0) == (parameters.opt_sample_size > 0))
          {
            fatal("Specify either --sample_pct or --sample_size");
          }

        /* --allow_fewer reinterprets --sample_size as an upper bound, and a
           percentage of the input can never exceed it, so the flag is a strict
           no-op here; the combination signals a misunderstanding of
           --sample_pct worth pointing out. Checked here rather than in the
           switch above because it depends on a second option, which may still
           be unparsed when this one is seen. */
        if (parameters.opt_allow_fewer and (parameters.opt_sample_pct > 0))
          {
            vsearch::warn("Option --allow_fewer is ignored with --sample_pct");
          }
      }

    if (is_clustering_command(command) and
        (command != Command::cluster_unoise) and
        ((parameters.opt_id < 0.0) or (parameters.opt_id > 1.0)))
      {
        fatal("Identity between 0.0 and 1.0 must be specified with --id");
      }

    if (command == Command::fastq_mergepairs)
      {
        if (parameters.opt_reverse == nullptr)
          {
            fatal("No reverse reads file specified with --reverse");
          }
        if (parameters.opt_fastq_maxdiffs < 0) {
          fatal("Argument to --fastq_maxdiffs must be positive");
        }
        if (parameters.opt_fastq_maxee <= 0.0) {
          /* expected error is the sum of per-base error probabilities;
             probabilities are strictly positive (min quality score is 93,
             corresponding to probability ~1e-9.3), so the sum cannot be
             zero or negative. A null or negative threshold would always
             reject every read and is almost certainly a user mistake. */
          fatal("Argument to --fastq_maxee must be a strictly positive number");
        }
        if (parameters.opt_fastq_maxlen < 1) {
          fatal("Argument to --fastq_maxlen must be a positive integer");
        }
        if (parameters.opt_fastq_minlen < 1) {
          fatal("Argument to --fastq_minlen must be a positive integer");
        }
        if (parameters.opt_fastq_maxns < 0) {
          fatal("Argument to --fastq_maxns must be a non-negative integer");
        }
        if (parameters.opt_fastq_maxmergelen < 1) {
          fatal("Argument to --fastq_maxmergelen must be a positive integer");
        }
        if (parameters.opt_fastq_minmergelen < 0) {
          fatal("Argument to --fastq_minmergelen must be a non-negative integer");
        }
        {
          /* Quality score range: 0..93 (Phred scores encoded in fastq).
             The default value is std::numeric_limits<long>::min(), meaning
             "no truncation"; skip the range check in that case so the default
             is preserved. */
          if ((parameters.opt_fastq_truncqual != fastq_truncqual_unset) and
              ((parameters.opt_fastq_truncqual < 0) or (parameters.opt_fastq_truncqual > 93))) {
            fatal("Argument to --fastq_truncqual must be in range 0..93");
          }
        }
      }

    if (command == Command::fastq_join)
      {
        if (is_not_ASCII(parameters.opt_join_padgap)) {
          fatal("Option --join_padgap contains non-ASCII characters");
        }
        if (is_not_ASCII(parameters.opt_join_padgapq)) {
          fatal("Option --join_padgapq contains non-ASCII characters");
        }
      }
  }
}  // end of anonymous namespace


auto args_init(int const argc, char ** argv, struct Parameters & parameters) -> Command
{
  validate_option_tables();

  parameters.runtime.progname = argv[0];

  /* The option parser (parse_options) populates this Parameters
     (self-defaulting), which is the single configuration source the run reads
     from. */

  /* Library defaults to quiet; the CLI needs output. */
  parameters.opt_quiet = false;
  parameters.opt_no_progress = false;

  opterr = 1;

  auto const long_options = build_long_options();

  auto const options_selected = parse_options(argc, argv, long_options, parameters);

  int const k = resolve_command(options_selected, long_options);

  /* Resolve the command once, here where its row index k is known, and return
     it to main() so the dispatcher switches on it instead of re-deriving the
     command identity from ~50 opt_* pointer tests. k < 0 means no command. */
  Command const command = (k >= 0)
    ? command_of_row[static_cast<std::size_t>(k)]
    : Command::none;

  configure_threads(k, command, long_options, parameters);

  resolve_quality_bound_defaults(options_selected, command, parameters);

  validate_option_values(options_selected, command, parameters);

  resolve_relabel_at(parameters);

  apply_command_defaults(options_selected, command, parameters);

  validate_outputs_specified(k, parameters);

  validate_chimera_options(command, parameters);

  validate_command_requirements(command, parameters);

  // refactoring: C++17 <filesystem> std::filesystem::is_regular_file
  // check if stderr is referring to a terminal
  //  - fileno() returns a file descriptor (fd)
  //  - isatty() returns 1 if a file descriptor refers to a terminal
  parameters.opt_stderr_is_tty = (isatty(fileno(stderr)) == 1);

  /* Configuration is now fully resolved in `parameters` (parsed options,
     command-specific defaults and the sentinel fixups above); the compute
     engines read it directly, and the resolved command is returned for
     dispatch. */
  return command;
}
