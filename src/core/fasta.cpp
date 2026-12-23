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

#include "core/fasta.hpp"
#include "utils/view.hpp"
#include "core/seq_record.hpp"
#include "vsearch.hpp"
#include "core/attributes.hpp"
#include "core/db.hpp"
#include "core/fastx.hpp"
#include "core/fastx_char_class.hpp"  // vsearch::CharClass, class_of
#include "core/illegal_character.hpp"  // vsearch::illegal_character_message
#include "utils/base_mapping.hpp"  // Mapping, map_accepted_base
#include "utils/fatal.hpp"
#include "utils/print_record.hpp"  // OutputRecord, fprint
#include "utils/print_view.hpp"  // fprint
#include <algorithm>  // std::min
#include <array>
#include <cassert>  // assert
#include <cstdint> // int64_t, uint64_t
#include <cstdio>  // std::FILE, std::size_t
#include <iterator>  // std::next
#include <memory>  // std::unique_ptr


// anonymous namespace: limit visibility and usage to this translation unit
namespace {


  enum struct Action : unsigned char {
    warn,    // (0) symbol is stripped, with a warning
    accept,  // (1)
    fatal,   // (2) '.', '-' and the C0 controls; the reporter picks the wording
    skip,    // (3) symbol is stripped, silently (tab, VT, FF, CR)
    count,   // (4) track the number of lines
  };


  /* How to handle an input character in a FASTA sequence: one row per byte
     class (see core/fastx_char_class.hpp). The fallback carries 190 of the 256
     bytes -- a printable that is not IUPAC, a space and a high byte are all
     stripped with a warning.

     C++11 constexpr allows a single return statement -- no if, no switch -- so
     the chain below can only be nested conditional operators. */
  constexpr auto sequence_policy(vsearch::CharClass const character_class) noexcept -> Action {
    return character_class == vsearch::CharClass::iupac           ? Action::accept
      : character_class == vsearch::CharClass::line_feed          ? Action::count
      : character_class == vsearch::CharClass::carriage_return    ? Action::skip
      : character_class == vsearch::CharClass::blank_control      ? Action::skip
      : character_class == vsearch::CharClass::control            ? Action::fatal
      : character_class == vsearch::CharClass::dot_dash           ? Action::fatal
      : Action::warn;  // space, del_or_high, printable_other
  }


  constexpr std::array<Action, byte_range> char_actions =
    vsearch::expanded_policy<Action, sequence_policy>();


  auto map_action(char const nucleotide) -> Action {
    auto const current_char = static_cast<unsigned char>(nucleotide);
    return char_actions[current_char];
  }


  auto report_illegal_symbol_and_exit(fastx_handle input_handle, unsigned char const symbol, uint64_t const line_number) -> void {
    /* Which wording applies is a property of the byte, not of the table: only
       '-' '.' (printable) and the C0 controls (not) reach here, and this is the
       same test fastq.cpp makes at its own report time. */
    std::string const message =
      vsearch::illegal_character_message(vsearch::IllegalField::sequence,
                                         vsearch::IllegalFormat::fasta,
                                         symbol, line_number);
    /* deferred-error mode (see fastx.h): record and return instead of
       exiting, so a worker thread does not std::exit() with siblings live */
    if (input_handle->defers_errors()) {
      input_handle->set_deferred_error(message);
      return;
    }
    fatal(message);
  }


}  // end of anonymous namespace


auto fasta_open(char const * filename, struct Parameters const & parameters) -> std::unique_ptr<fastx_s>
{
  // fastx_open hands back an owning unique_ptr; on the fatal() path below it
  // frees the handle as the stack unwinds (library session), otherwise it is
  // moved out to the caller, which owns the reader by RAII.
  auto input_handle = fastx_open(filename, parameters);

  if (input_handle->is_fastq_input() and not input_handle->is_empty_input())
    {
      fatal(std::string("FASTA file expected, FASTQ file found (")
            + std::string(filename)
            + ")");
    }

  assert(input_handle != nullptr);
  return input_handle;
}


template <Mapping mapping>
auto fasta_filter_sequence(fastx_handle input_handle) -> void
{
  /* Strip unwanted characters from the sequence and raise warnings or
     errors on certain characters. */

  auto * dest = input_handle->sequence_buffer.data();

  /* bounded by the recorded length, not by a NUL terminator: a NUL inside a
     sequence line used to end the scan, silently dropping the rest of the
     record (and leaving it unchecked for illegal characters). The length bound
     is what lets byte 0 reach the table, which reports it like the other
     unprintable symbols. Writes trail reads by construction, so the filtering
     stays in place. */
  for (auto const symbol : input_handle->sequence_buffer.view())
    {
      auto const current_char = static_cast<unsigned char>(symbol);
      auto const action = map_action(symbol);

      /* Fast path: nucleotides dominate the input, so test the common
         'accept' action with a single, well-predicted branch. Handling it
         inside the switch let the compiler lower the switch to a jump table
         whose per-character indirect branch mispredicts on every byte. */
      if (action == Action::accept)
        {
          /* legal character */
          *dest = map_accepted_base<mapping>(symbol);
          dest = std::next(dest);
        }
      else
        {
          switch (action)
            {
            case Action::warn:
              /* stripped */
              input_handle->record_stripped(current_char);
              break;

            case Action::fatal:
              /* fatal character, printable or not */
              report_illegal_symbol_and_exit(input_handle, current_char, input_handle->lineno);
              if (input_handle->error) { return; }
              break;

            case Action::skip:
              /* silently stripped chars (whitespace) */
              break;

            case Action::count:
              /* newline (silently stripped) */
              ++input_handle->lineno;
              break;

            case Action::accept:
              /* handled above on the fast path */
              break;
            }
        }
    }

  /* add nullchar after sequence */
  *dest = '\0';
  input_handle->sequence_buffer.length = static_cast<uint64_t>(dest - input_handle->sequence_buffer.data());
}


auto fasta_next(fastx_handle input_handle,
                HeaderTruncation const truncation,
                Mapping const char_mapping) -> bool
{
  input_handle->lineno_start = input_handle->lineno;

  input_handle->header_buffer.length = 0;
  input_handle->header_buffer.data()[0] = 0;
  input_handle->sequence_buffer.length = 0;
  input_handle->sequence_buffer.data()[0] = 0;

  std::size_t rest = fastx_file_fill_buffer(input_handle);

  if (rest == 0)
    {
      return false;
    }

  /* read header */

  /* check initial > character */

  /* guaranteed by two invariants, so an assertion rather than a check:
     fastx_open() rejects any input whose first byte is neither '>' nor '@'
     ("File type not recognized."), and the sequence loop below stops only at
     end of file or at the '>' starting the next record -- so every call lands
     on '>' or on end of file (returned above) */
  assert(input_handle->file_buffer.peek() == '>');
  ++input_handle->file_buffer.position;

  bool header_complete = false;
  while (not header_complete)
    {
      /* get more data if buffer empty*/
      rest = fastx_file_fill_buffer(input_handle);
      if (rest == 0)
        {
          if (input_handle->defers_errors())
            {
              input_handle->set_deferred_error("Invalid FASTA - header must be terminated with newline");
              return false;
            }
          fatal("Invalid FASTA - header must be terminated with newline");
        }

      /* copy to header buffer */
      auto const fragment = scan_line_fragment(input_handle);
      input_handle->header_buffer.extend(fragment.view);
      consume_fragment(input_handle, fragment);
      if (fragment.has_newline)
        {
          ++input_handle->lineno;
        }
      header_complete = fragment.has_newline;
    }

  /* read one or more sequence lines */

  // the header loop above consumed a full LF-terminated line
  bool previous_line_complete = true;
  /* a line starting with ';' is a comment (the comment lines of the
     original FASTA format), skipped like the ones before the first record
     (fastx_skip_leading_comments()). Consumed here, off the hot path, up to
     and including its line feed, the only byte kept: fasta_filter_sequence()
     counts it, so later line numbers stay right. */
  auto const skip_comment_line = [input_handle]() -> void {
    while (true)
      {
        auto const fragment = scan_line_fragment(input_handle);
        consume_fragment(input_handle, fragment);
        if (fragment.has_newline)
          {
            input_handle->sequence_buffer.extend(fragment.view.last(1));
            return;
          }
        if (fastx_file_fill_buffer(input_handle) == 0)
          {
            return;
          }
      }
  };
  while (true)
    {
      /* get more data, if necessary */
      rest = fastx_file_fill_buffer(input_handle);

      /* end if no more data */
      if (rest == 0)
        {
          break;
        }

      if (previous_line_complete)
        {
          auto const first = input_handle->file_buffer.peek();
          /* end if new sequence starts */
          if (first == '>')
            {
              break;
            }
          if (first == ';')
            {
              skip_comment_line();
              continue;
            }
        }

      auto const fragment = scan_line_fragment(input_handle);
      input_handle->sequence_buffer.extend(fragment.view);
      consume_fragment(input_handle, fragment);
      previous_line_complete = fragment.has_newline;
    }

  ++input_handle->seqno;

  fastx_filter_header(input_handle, truncation);
  /* The mapping is a compile-time fact at every caller (see
     base_mapping.hpp), so the parser is specialized once per record rather
     than reading a table per accepted byte. Mapping has exactly two
     members, so this dispatch is exhaustive by construction; it used to
     take a table pointer, and an assert had to stand in for what the type
     now guarantees. */
  if (char_mapping == Mapping::upcase)
    {
      fasta_filter_sequence<Mapping::upcase>(input_handle);
    }
  else
    {
      fasta_filter_sequence<Mapping::none>(input_handle);
    }
  fastx_filter_sequence_length(input_handle);

  return true;
}


/* fasta output */

namespace {
/* Into a record rather than at a stream: folding is two stream calls per
   --fasta_width bytes, so an 80-column sequence cost a call every 40 bytes of
   output and a 40-column one a call every 20. Buffered, the fold is one write
   per full buffer, and an unfolded sequence longer than the buffer still goes
   straight through (see put() in utils/print_record.hpp).

   OutputRecord's 256 bytes rather than a wider sink of its own: measured on
   300 000 records, 256 is worth -2.0 % at --fasta_width 80 and -6.5 % at 40,
   and a 2048-byte buffer adds 0.6 points to each -- not enough to justify a
   second sink. On a 10 MB sequence the two are indistinguishable (8.9 ms
   against 10.1 ms unbuffered, either capacity). */
auto fasta_print_sequence(OutputRecord & record, View<char> const seq, std::size_t const len, int const width) -> void
{
  /*
    The actual length of the sequence may be longer than "len", but only
    "len" characters are printed.

    Specify width of lines - zero (or <1) means linearize (all on one line).
  */

  if (width < 1)  // no sequence folding
    {
      fprint(record, seq.first(len));
      fprint(record, '\n');
    }
  else  // sequence folding every 'width'
    {
      auto const width_u = static_cast<std::size_t>(width);
      for (std::size_t i = 0; i < len; i += width_u)
        {
          fprint(record, seq.subspan(i, std::min(len - i, width_u)));
          fprint(record, '\n');
        }
    }
}
}  // anonymous namespace


auto fasta_print(std::FILE * output_handle, View<char> const header,
                 View<char> const seq,
                 struct Parameters const & parameters) -> void
{
  OutputRecord record {output_handle};
  fprint(record, '>');
  fprint(record, header);
  fprint(record, '\n');
  fasta_print_sequence(record, seq, seq.size(),
                       static_cast<int>(parameters.opt_fasta_width));
}


auto fasta_print_general(std::FILE * output_handle,
                         View<char> const seq,
                         View<char> const header,
                         OutputAnnotations const & annotations,
                         struct Parameters const & parameters) -> void
{
  OutputRecord record {output_handle};
  fprint(record, '>');

  /* the annotation chain reaches the stream through record.stream(), which
     flushes first so the record stays in order: it ends in a helper that emits
     a header in chunks (see the note in utils/print_record.hpp). Everything
     after it is buffered. */
  fprint_header_annotations(record.stream(), seq, header, annotations, parameters);

  fprint(record, '\n');

  fasta_print_sequence(record, seq, seq.size(),
                       static_cast<int>(parameters.opt_fasta_width));
}


/* Deliberately a second copy of the body above, rather than both calling one
   shared helper. With 50 call sites reaching fasta_print_general(), the
   forwarding call that factoring costs is not free: GCC keeps a body with two
   callers out of line -- `inline` and an anonymous namespace do not change
   that -- so every record paid 12 instructions on top of the 69 the body
   itself takes, +22,000 Ir on a 2000-record --fastx_filter run under
   callgrind. Ten duplicated lines buy that back; keep the two in step. */
auto fasta_print_prefixed(std::FILE * output_handle,
                          char const * const prefix,
                          View<char> const seq,
                          View<char> const header,
                          OutputAnnotations const & annotations,
                          struct Parameters const & parameters) -> void
{
  /* the three --msaout/--consout/--profile writers all pass a literal; an
     absent prefix is spelled fasta_print_general() */
  assert(prefix != nullptr);

  OutputRecord record {output_handle};
  fprint(record, '>');

  /* prefix and annotations both reach the stream through record.stream(),
     which flushes first so the record stays in order: the prefix is a
     NUL-terminated char const * whose length only std::fputs knows, and the
     annotation chain ends in a helper that emits a header in chunks (see the
     note in utils/print_record.hpp). Everything after them is buffered. */
  std::fputs(prefix, record.stream());

  fprint_header_annotations(record.stream(), seq, header, annotations, parameters);

  fprint(record, '\n');

  fasta_print_sequence(record, seq, seq.size(),
                       static_cast<int>(parameters.opt_fasta_width));
}


auto fasta_print_general(std::FILE * output_handle,
                         SeqRecord const & record,
                         OutputAnnotations const & annotations,
                         struct Parameters const & parameters) -> void
{
  fasta_print_general(output_handle,
                      record.sequence,
                      record.header,
                      annotations,
                      parameters);
}


// A single uint64_t ordinal parameter: it is the widest unsigned type, so
// every caller (passing int, size_t or uint64_t, all non-negative 1-based
// counters) converts without narrowing or sign-change. Two overloads taking
// int and size_t were ambiguous for a uint64_t argument on platforms where
// uint64_t, size_t and int are all distinct types (e.g. macOS).
auto fasta_print_db_relabel(std::FILE * output_handle,
                            uint64_t const seqno,
                            uint64_t const ordinal,
                            struct Database const & db,
                            struct Parameters const & parameters) -> void
{
  fasta_print_general(output_handle,
                      db.record(seqno),
                      OutputAnnotations{db.getabundance(seqno), static_cast<int64_t>(ordinal)},
                      parameters);
}


auto fasta_print_db(std::FILE * output_handle, uint64_t const seqno,
                    struct Database const & db,
                    struct Parameters const & parameters) -> void
{
  fasta_print_general(output_handle,
                      db.record(seqno),
                      OutputAnnotations{db.getabundance(seqno), 0},
                      parameters);
}
