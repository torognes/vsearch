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

#include "vsearch.hpp"
#include "commands/allpairs_global.hpp"
#include "commands/uchime_denovo.hpp"
#include "commands/uchime2_denovo.hpp"
#include "commands/uchime3_denovo.hpp"
#include "commands/uchime_ref.hpp"
#include "commands/chimeras_denovo.hpp"
#include "cli.h"
#include "commands/cluster_fast.hpp"
#include "commands/cluster_smallmem.hpp"
#include "commands/cluster_size.hpp"
#include "commands/cluster_unoise.hpp"
#include "commands/cut.hpp"
#include "commands/derep_fulllength.hpp"
#include "commands/derep_id.hpp"
#include "commands/fastx_uniques.hpp"
#include "commands/derep_prefix.hpp"
#include "commands/derep_smallmem.hpp"
#include "os/dynlibs.hpp"
#include "os/system.hpp"  // system_get_cores, system_get_available_cores,
                          // system_get_memtotal, system_get_memlimit
#include "commands/fastq_eestats.hpp"
#include "commands/fastq_eestats2.hpp"
#include "commands/fasta2fastq.hpp"
#include "commands/fastq_chars.hpp"
#include "commands/fastq_join.hpp"
#include "commands/fastq_mergepairs.hpp"
#include "commands/fastq_convert.hpp"
#include "commands/fastq_stats.hpp"
#include "commands/fastx_revcomp.hpp"
#include "commands/fastx_subsample.hpp"
#include "commands/fastx_syncpairs.hpp"
#include "commands/fastq_filter.hpp"
#include "commands/fastx_filter.hpp"
#include "commands/fastx_getseq.hpp"
#include "commands/fastx_getseqs.hpp"
#include "commands/fastx_getsubseq.hpp"
#include "commands/help.hpp"
#include "commands/fastx_mask.hpp"
#include "commands/maskfasta.hpp"
#include "commands/orient.hpp"
#include "commands/rereplicate.hpp"
#include "commands/usearch_global.hpp"
#include "commands/scramble.hpp"
#include "commands/search_exact.hpp"
#include "commands/search_global.hpp"
#include "commands/search_oligodb.hpp"
#include "commands/sff_convert.hpp"
#include "commands/shuffle.hpp"
#include "commands/sintax.hpp"
#include "commands/sortbylength.hpp"
#include "commands/sortbysize.hpp"
#include "commands/makeudb_usearch.hpp"
#include "commands/udb2fasta.hpp"
#include "commands/udbinfo.hpp"
#include "commands/udbstats.hpp"
#include "commands/version.hpp"
#include "utils/compare_strings_nocase.hpp"
#include "arch/cpu_features.hpp"
#include "utils/fatal.hpp"
#include "utils/logfile.hpp"  // LogFile
#include "utils/decimal_digits.hpp"  // decimal::Buffer, decimal::to_decimal
#include "utils/print_view.hpp"  // fprint
#include "utils/prog_id.hpp"  // PROG_NAME, PROG_VERSION, PROG_ARCH
#include "utils/view.hpp"
#include <array>
#include <cerrno>  // errno, ERANGE
#include <cstdint>  // uint64_t
#include <cstdio>  // std::FILE, std::size_t, std::snprintf
#include <cstdlib>  // std::exit, EXIT_FAILURE
#include <cstring>  // std::strlen
#include <iterator>  // std::next
#include <new>  // std::set_new_handler
#include <numeric>  // std::accumulate
#include <string>
#include <unistd.h>  // write, _exit, STDERR_FILENO


/* Standalone CLI entry point: main(), the command dispatcher, and their
   internal-linkage helpers. Listed only in the vsearch executable's sources
   (never libvsearch_core), so the library defines no main() and cannot clash
   with an embedding application's entry point. */
namespace {
auto usage_hint(struct Parameters const & parameters) -> void {
  if (parameters.opt_quiet) { return ; }
  fprint(stderr, "For more help, please enter: ");
  std::fputs(parameters.runtime.progname, stderr);
  fprint(stderr, " --help\nFor further details, please consult the manual by entering: man vsearch\n\nSelected command examples:\n\nvsearch --allpairs_global FILENAME --id 0.5 --alnout FILENAME\nvsearch --cluster_size FILENAME --id 0.97 --centroids FILENAME\nvsearch --cut FILENAME --cut_pattern G^AATT_C --fastaout FILENAME\nvsearch --fastq_chars FILENAME\nvsearch --fastq_convert FILENAME --fastqout FILENAME --fastq_ascii 64\nvsearch --fastq_eestats FILENAME --output FILENAME\nvsearch --fastq_eestats2 FILENAME --output FILENAME\nvsearch --fastq_mergepairs FILENAME --reverse FILENAME --fastqout FILENAME\nvsearch --fastq_stats FILENAME --log FILENAME\nvsearch --fastx_filter FILENAME --fastaout FILENAME --fastq_trunclen 100\nvsearch --fastx_getseq FILENAME --label LABEL --fastaout FILENAME\nvsearch --fastx_mask FILENAME --fastaout FILENAME\nvsearch --fastx_revcomp FILENAME --fastqout FILENAME\nvsearch --fastx_subsample FILENAME --fastaout FILENAME --sample_pct 1\nvsearch --fastx_uniques FILENAME --fastaout FILENAME\nvsearch --makeudb_usearch FILENAME --output FILENAME\nvsearch --search_exact FILENAME --db FILENAME --alnout FILENAME\nvsearch --sff_convert FILENAME --output FILENAME --sff_clip\nvsearch --shuffle FILENAME --output FILENAME\nvsearch --sintax FILENAME --db FILENAME --tabbedout FILENAME\nvsearch --sortbylength FILENAME --output FILENAME\nvsearch --sortbysize FILENAME --output FILENAME\nvsearch --uchime_denovo FILENAME --nonchimeras FILENAME\nvsearch --uchime_ref FILENAME --db FILENAME --nonchimeras FILENAME\nvsearch --usearch_global FILENAME --db FILENAME --id 0.97 --alnout FILENAME\n\nOther commands: cluster_fast, cluster_smallmem, cluster_unoise, cut,\n                derep_id, derep_fulllength, derep_prefix, derep_smallmem,\n                fasta2fastq, fastq_filter, fastq_join, fastx_getseqs,\n                fastx_getsubseq, fastx_syncpairs, maskfasta, orient, rereplicate,\n                scramble, search_global, search_oligodb, uchime2_denovo,\n                uchime3_denovo, udb2fasta, udbinfo, udbstats, version\n\n");
}


auto one_decimal(double const value) -> std::string
{
  /* One snprintf, for the "%.1f" alone: formatting a fixed-precision double
     byte-identically is the one thing nothing simpler does, which is why a
     double field keeps its own std::fprintf everywhere in the tree.
     Everything around it is text. */
  static constexpr std::size_t digits_width = 32;
  std::array<char, digits_width> digits {{}};
  static_cast<void>(std::snprintf(digits.data(), digits.size(), "%.1f", value));
  return {digits.data()};
}


auto gigabytes_text(uint64_t const bytes) -> std::string
{
  static constexpr auto one_gigabyte = double{1024 * 1024 * 1024};
  return one_decimal(static_cast<double>(bytes) / one_gigabyte) + "GB";
}


auto memory_limit_text(uint64_t const bytes) -> std::string
{
  /* A cgroup limit can be a few tens of megabytes -- the reporter of issue
     #584 had 50 MB -- which "%.1f" gigabytes renders as "0.0GB". Below one
     gigabyte the limit is therefore given in megabytes, the same switch the
     --log file's "Max memory" line makes (utils/logfile.cpp).

     The machine's own figure keeps its unit unconditionally, so the header of a
     run that no limit applies to is byte-identical to what it has always been,
     on a host of any size. */
  static constexpr uint64_t bytes_per_gibibyte {uint64_t{1} << 30U};
  if (bytes >= bytes_per_gibibyte) { return gigabytes_text(bytes); }
  static constexpr auto one_megabyte = double{1024 * 1024};
  return one_decimal(static_cast<double>(bytes) / one_megabyte) + "MB";
}


auto fill_prog_header(struct Parameters & parameters) -> void
{
  /* Both figures are reported as "limit/total" when a limit applies to this
     run, and as the machine's figure alone when none does -- so an unconfined
     run's header is what it has always been, and a confined one says so
     instead of silently overstating the machine by orders of magnitude (issue
     #584: a session held to 50 MB and one core was told it had 500+ GB and 128
     cores). Both halves are what makes the confinement diagnosable; the limit
     alone would read as a machine that small.

     The header is built as a std::string rather than into an 80-character
     buffer that was then copied into one, so the line can no longer be
     silently truncated; at 24 cores and 125 GB it is about 50 characters, and
     the widest form this adds is about 20 more, so no reachable input was
     being truncated before either. */
  auto const memtotal = system_get_memtotal();
  auto const memlimit = system_get_memlimit();
  auto const memory = (memlimit < memtotal)
    ? memory_limit_text(memlimit) + "/" + gigabytes_text(memtotal)
    : gigabytes_text(memtotal);

  auto const cores = system_get_cores();
  auto const available_cores = system_get_available_cores();
  auto const processors = (available_cores < cores)
    ? decimal::to_text(available_cores) + "/" + decimal::to_text(cores)
    : decimal::to_text(cores);

  parameters.runtime.prog_header =
    std::string(PROG_NAME) + " v" + PROG_VERSION + "_" + PROG_ARCH + ", "
    + memory + " RAM, " + processors + " cores";
}


auto getentirecommandline(int const argc, char * const * argv) -> std::string
{
  std::string command_line;
  if (argc <= 0)
    {
      return command_line;
    }

  // Size the result up front so it is built in a single allocation: the sum
  // of every argument's length plus one separating space between adjacent
  // arguments.
  auto const total_length =
    std::accumulate(argv, std::next(argv, argc),
                    static_cast<std::string::size_type>(argc - 1),
                    [](std::string::size_type const sum, char const * const argument)
                    { return sum + std::strlen(argument); });
  command_line.reserve(total_length);

  for (int i = 0; i < argc; ++i)
    {
      if (i > 0)
        {
          command_line += ' ';
        }
      command_line += argv[i];
    }
  return command_line;
}


auto show_header(struct Parameters const & parameters) -> void {
  if (parameters.opt_quiet) { return ; }
  fprint(stderr, View<char>{parameters.runtime.prog_header.data(), parameters.runtime.prog_header.size()});
  fprint(stderr, '\n');
  fprint(stderr, "https://github.com/torognes/vsearch\n");
  fprint(stderr, '\n');
}
}  // end of anonymous namespace


namespace {

/* Installed via std::set_new_handler so that a failed C++ allocation
   (std::vector, std::string, ...) reports the same friendly message as the
   xmalloc path instead of throwing std::bad_alloc, which under -fno-exceptions
   would call std::terminate()/abort(). The handler runs while memory is
   exhausted, so it must not allocate: it writes a fixed string with write(2)
   and leaves via _exit() without flushing stdio. This catches a refused
   allocation (operator new gets nullptr); it cannot catch a kernel OOM kill
   of an overcommitted allocation. */
[[noreturn]] auto vsearch_new_handler() -> void
{
  static char const message[] = "\n\nFatal error: Unable to allocate enough memory.\n";
  ssize_t const written = write(STDERR_FILENO, message, sizeof(message) - 1);
  (void) written;
  _exit(EXIT_FAILURE);
}


/* Run the command selected on the command line. The command was resolved once
   during parsing (args_init) and is passed in, so dispatch is a plain table
   lookup rather than a chain of opt_* pointer tests. Configuration is fully
   resolved by args_init(), so this reads `parameters` without modifying it; an
   unrecognised (or empty) command falls through to usage_hint() via default. */
auto dispatch_command(struct Parameters const & parameters, Command const command) -> void
{
  switch (command)
    {
    case Command::help:             help(parameters);             break;
    case Command::version:          version(parameters);          break;
    case Command::allpairs_global:  allpairs_global(parameters);  break;
    case Command::usearch_global:   usearch_global(parameters);   break;
    case Command::search_exact:     search_exact(parameters);     break;
    case Command::search_global:    search_global(parameters);    break;
    case Command::search_oligodb:   search_oligodb(parameters);   break;
    case Command::sintax:           sintax(parameters);           break;
    case Command::orient:           orient(parameters);           break;
    case Command::cluster_fast:     cluster_fast(parameters);     break;
    case Command::cluster_smallmem: cluster_smallmem(parameters); break;
    case Command::cluster_size:     cluster_size(parameters);     break;
    case Command::cluster_unoise:   cluster_unoise(parameters);   break;
    case Command::uchime_denovo:    uchime_denovo(parameters);    break;
    case Command::uchime2_denovo:   uchime2_denovo(parameters);   break;
    case Command::uchime3_denovo:   uchime3_denovo(parameters);   break;
    case Command::uchime_ref:       uchime_ref(parameters);       break;
    case Command::chimeras_denovo:  chimeras_denovo(parameters);  break;
    case Command::derep_fulllength: derep_fulllength(parameters); break;
    case Command::derep_prefix:     derep_prefix(parameters);     break;
    case Command::derep_id:         derep_id(parameters);         break;
    case Command::derep_smallmem:   derep_smallmem(parameters);   break;
    case Command::fastq_chars:      fastq_chars(parameters);      break;
    case Command::fastq_stats:      fastq_stats(parameters);      break;
    case Command::fastq_filter:     fastq_filter(parameters);     break;
    case Command::fastx_filter:     fastx_filter(parameters);     break;
    case Command::fastq_convert:    fastq_convert(parameters);    break;
    case Command::fastq_eestats:    fastq_eestats(parameters);    break;
    case Command::fastq_eestats2:   fastq_eestats2(parameters);   break;
    case Command::fastq_join:       fastq_join(parameters);       break;
    case Command::fastq_mergepairs: fastq_mergepairs(parameters); break;
    case Command::fastx_uniques:    fastx_uniques(parameters);    break;
    case Command::fastx_mask:       fastx_mask(parameters);       break;
    case Command::fastx_revcomp:    fastx_revcomp(parameters);    break;
    case Command::fastx_syncpairs:  fastx_syncpairs(parameters);  break;
    case Command::fastx_getseq:     fastx_getseq(parameters);     break;
    case Command::fastx_getseqs:    fastx_getseqs(parameters);    break;
    case Command::fastx_getsubseq:  fastx_getsubseq(parameters);  break;
    case Command::fastx_subsample:  subsample(parameters);        break;
    case Command::fasta2fastq:      fasta2fastq(parameters);      break;
    case Command::cut:              cut(parameters);              break;
    case Command::scramble:         scramble(parameters);         break;
    case Command::shuffle:          shuffle(parameters);          break;
    case Command::sortbylength:     sortbylength(parameters);     break;
    case Command::sortbysize:       sortbysize(parameters);       break;
    case Command::rereplicate:      rereplicate(parameters);      break;
    case Command::maskfasta:        maskfasta(parameters);        break;
    case Command::sff_convert:      sff_convert(parameters);      break;
    case Command::makeudb_usearch:  makeudb_usearch(parameters);  break;
    case Command::udb2fasta:        udb2fasta(parameters);        break;
    case Command::udbinfo:          udbinfo(parameters);          break;
    case Command::udbstats:         udbstats(parameters);         break;
    default:                        usage_hint(parameters);       break;
    }
}


/* Output written directly to stdout is not closed through an OutputFileHandle
   (whose CheckedCloseOutputHandle deleter surfaces deferred write errors), so
   surface any deferred write error here (full disk, quota, or a broken pipe
   such as `vsearch ... | head`) rather than exiting 0 with truncated output
   (I1). */
auto flush_stdout() -> void
{
  if ((std::fflush(stdout) != 0) or (std::ferror(stdout) != 0))
    {
      fatal("Unable to write to standard output (disk full, quota exceeded, or broken pipe?)");
    }
}

}  // end of anonymous namespace


auto main(int const argc, char** argv) -> int
{
  std::set_new_handler(vsearch_new_handler);

  struct Parameters parameters;

  fill_prog_header(parameters);

  parameters.runtime.command_line = getentirecommandline(argc, argv);

  cpu_features_detect(parameters);

  Command const command = args_init(argc, argv, parameters);

  /* The log file's Started banner and Finished/elapsed/max-memory footer are
     written by the LogFile constructor and destructor; the explicit scope
     makes the destructor (and hence the footer) run before the stdout flush
     check below, matching the original ordering. */
  {
    LogFile const log_file(parameters);

    show_header(parameters);

    /* RAII: loads the optional compression libraries here and closes them
       when this scope ends (replaces the former dynlibs_open/close pair,
       whose close ran outside this block). */
    DynamicLibraries const dynamic_libraries;
    parameters.runtime.dyn_libs = &dynamic_libraries;

    cpu_features_test(parameters);

    dispatch_command(parameters, command);
  }

  flush_stdout();
}
