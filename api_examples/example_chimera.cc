/*
 * example_chimera.cc — Chimera detection using the vsearch library API.
 *
 * Part 1: Loads reference sequences from a FASTA file, then classifies each
 * query sequence as chimeric (Y), non-chimeric (N), or borderline (?).
 * Output matches vsearch --uchime_ref --uchimeout format (18 tab-separated
 * columns). Run with no arguments; paths are hardcoded to data/ directory.
 *
 * Part 2: Self-validating batch vs sequential comparison.
 *
 * Build:  g++ -std=c++11 -O3 -I../src -o example_chimera example_chimera.cc ../src/libvsearch.a -lpthread -ldl
 * Run:    ./example_chimera
 * Verify: diff <(sort output.tsv) <(sort data/expected_chimera.tsv)
 */

#include "vsearch_api.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

/* Simple FASTA reader — reads all sequences into memory. */
static void read_fasta(const char * path,
                       std::vector<std::string> & labels,
                       std::vector<std::string> & sequences) {
    std::FILE * fp = std::fopen(path, "r");
    if (fp == nullptr) {
        std::fprintf(stderr, "Error: cannot open %s\n", path);
        return;
    }
    char line[65536];
    std::string label;
    std::string seq;
    while (std::fgets(line, sizeof(line), fp) != nullptr) {
        /* strip newline */
        char * nl = std::strchr(line, '\n');
        if (nl != nullptr) { *nl = '\0'; }
        nl = std::strchr(line, '\r');
        if (nl != nullptr) { *nl = '\0'; }
        if (line[0] == '>') {
            if (!label.empty()) {
                labels.push_back(label);
                sequences.push_back(seq);
            }
            label = line + 1;
            seq.clear();
        } else {
            seq += line;
        }
    }
    if (!label.empty()) {
        labels.push_back(label);
        sequences.push_back(seq);
    }
    std::fclose(fp);
}


/* --- Part 1: TSV output for diff comparison --- */
static int run_chimera_tsv() {
    struct Parameters parameters;
    parameters.opt_wordlength = 8;
    VsearchSession const session(parameters);

    std::vector<std::string> ref_labels, ref_seqs;
    read_fasta("data/chimera_ref.fasta", ref_labels, ref_seqs);

    Database db;
    db.init();
    for (size_t i = 0; i < ref_labels.size(); i++) {
        db.add(false, SeqRecord{View<char>{ref_labels[i].c_str(), ref_labels[i].size()},
                                View<char>{ref_seqs[i].c_str(), ref_seqs[i].size()},
                                View<char>{}}, 1);
    }
    dust_all(db, parameters);
    Dbindex dbindex;
    dbindex.prepare(parameters.opt_dbmask, db, parameters);
    dbindex.add_all_sequences(parameters.opt_dbmask, db, parameters);

    struct chimera_info_s * ci = chimera_info_alloc();
    chimera_detect_init(ci, parameters, dbindex, db);

    std::vector<std::string> query_labels, query_seqs;
    read_fasta("data/chimera_queries.fasta", query_labels, query_seqs);

    for (size_t i = 0; i < query_labels.size(); i++) {
        struct chimera_result_s result;
        chimera_detect_single(ci,
                              query_record_s{make_view(query_labels[i]),
                                             make_view(query_seqs[i]), 1},
                              &result);

        if (result.flag == 'N') {
            std::printf("%.4f\t%s\t*\t*\t*\t*\t*\t*\t*\t*\t"
                        "0\t0\t0\t0\t0\t0\t*\t%c\n",
                        result.score, result.query_label.data(), result.flag);
        } else {
            std::printf("%.4f\t%s\t%s\t%s\t%s\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f\t"
                        "%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%c\n",
                        result.score,
                        result.query_label.data(),
                        result.parent_a_label.data(),
                        result.parent_b_label.data(),
                        result.closest_parent_label.data(),
                        result.id_query_model,
                        result.id_query_a,
                        result.id_query_b,
                        result.id_a_b,
                        result.id_query_top,
                        result.left_yes, result.left_no, result.left_abstain,
                        result.right_yes, result.right_no, result.right_abstain,
                        result.divergence,
                        result.flag);
        }
    }

    chimera_detect_cleanup(ci);
    chimera_info_free(ci);
    dbindex.clear();
    db.clear();

    return 0;
}


/* --- Part 2: Self-validating batch vs sequential comparison --- */
static int run_batch_tests()
{
  int failures = 0;

  struct Parameters parameters;
  parameters.opt_wordlength = 8;
  parameters.opt_threads = 2;
  VsearchSession const session(parameters);

  std::vector<std::string> ref_labels, ref_seqs;
  read_fasta("data/chimera_ref.fasta", ref_labels, ref_seqs);

  Database db;
  db.init();
  for (size_t i = 0; i < ref_labels.size(); i++)
    {
      db.add(false, SeqRecord{View<char>{ref_labels[i].c_str(), ref_labels[i].size()},
                              View<char>{ref_seqs[i].c_str(), ref_seqs[i].size()},
                              View<char>{}}, 1);
    }
  dust_all(db, parameters);
  Dbindex dbindex;
  dbindex.prepare(parameters.opt_dbmask, db, parameters);
  dbindex.add_all_sequences(parameters.opt_dbmask, db, parameters);

  std::vector<std::string> query_labels, query_seqs;
  read_fasta("data/chimera_queries.fasta", query_labels, query_seqs);
  int const nq = static_cast<int>(query_labels.size());

  /* Sequential */
  std::vector<struct chimera_result_s> seq_results(nq);
  {
    struct chimera_info_s * ci = chimera_info_alloc();
    chimera_detect_init(ci, parameters, dbindex, db);

    for (int i = 0; i < nq; i++)
      {
        chimera_detect_single(ci,
                              query_record_s{make_view(query_labels[i]),
                                             make_view(query_seqs[i]),
                                             1},
                              &seq_results[i]);
      }

    chimera_detect_cleanup(ci);
    chimera_info_free(ci);
  }

  /* Batch */
  std::vector<struct query_record_s> queries(nq);
  for (int i = 0; i < nq; i++)
    {
      queries[i] = query_record_s{make_view(query_labels[i]),
                                  make_view(query_seqs[i]),
                                  1};
    }

  std::vector<struct chimera_result_s> batch_results(nq);
  chimera_detect_batch(parameters, dbindex, db,
                       make_view(queries), make_span(batch_results));

  /* Compare */
  for (int i = 0; i < nq; i++)
    {
      auto const & sr = seq_results[i];
      auto const & br = batch_results[i];

      bool mismatch = (sr.flag != br.flag) ||
                      (std::fabs(sr.score - br.score) > 0.001);
      if (sr.flag != 'N')
        {
          mismatch = mismatch ||
            (std::strcmp(sr.parent_a_label.data(), br.parent_a_label.data()) != 0) ||
            (std::strcmp(sr.parent_b_label.data(), br.parent_b_label.data()) != 0) ||
            (std::fabs(sr.id_query_a - br.id_query_a) > 0.1) ||
            (std::fabs(sr.id_query_b - br.id_query_b) > 0.1) ||
            (sr.left_yes != br.left_yes) ||
            (sr.right_yes != br.right_yes);
        }
      if (mismatch)
        {
          std::fprintf(stderr,
                       "FAIL: batch chimera query %d: flag=%c/score=%.4f "
                       "!= flag=%c/score=%.4f\n",
                       i, br.flag, br.score, sr.flag, sr.score);
          ++failures;
        }
    }

  if (failures == 0)
    {
      std::fprintf(stderr, "PASS: batch chimera matches sequential "
                   "(%d queries, %ld threads)\n", nq, (long) parameters.opt_threads);
    }

  dbindex.clear();
  db.clear();

  return failures;
}


/* Flags of every query, de novo mode `mode`, against references of
   abundance `ref_abundance`, each query given abundance `query_abundance`.
   `abskew` 0.0 leaves opt_abskew unset, as a library caller does. */
static std::string denovo_flags(ChimeraMode const mode,
                                double const abskew,
                                int64_t const ref_abundance,
                                int64_t const query_abundance)
{
  struct Parameters parameters;
  parameters.opt_wordlength = 8;
  parameters.opt_threads = 1;
  if (abskew > 0.0)
    {
      parameters.opt_abskew = abskew;
    }
  VsearchSession const session(parameters);

  std::vector<std::string> ref_labels, ref_seqs;
  read_fasta("data/chimera_ref.fasta", ref_labels, ref_seqs);

  Database db;
  db.init();
  for (size_t i = 0; i < ref_labels.size(); i++)
    {
      db.add(false, SeqRecord{make_view(ref_labels[i]), make_view(ref_seqs[i]),
                              View<char>{}}, ref_abundance);
    }
  dust_all(db, parameters);
  Dbindex dbindex;
  dbindex.prepare(parameters.opt_dbmask, db, parameters);
  dbindex.add_all_sequences(parameters.opt_dbmask, db, parameters);

  std::vector<std::string> query_labels, query_seqs;
  read_fasta("data/chimera_queries.fasta", query_labels, query_seqs);

  std::string flags;
  struct chimera_info_s * ci = chimera_info_alloc();
  chimera_detect_init(ci, parameters, dbindex, db, mode);
  for (size_t i = 0; i < query_labels.size(); i++)
    {
      struct chimera_result_s result;
      chimera_detect_single(ci,
                            query_record_s{make_view(query_labels[i]),
                                           make_view(query_seqs[i]),
                                           query_abundance},
                            &result);
      flags += result.flag;
    }
  chimera_detect_cleanup(ci);
  chimera_info_free(ci);

  dbindex.clear();
  db.clear();
  return flags;
}


/* torognes/vsearch#660: an unset opt_abskew (0.0) used to disable the
   abundance skew check in de novo mode (1/0 = inf). It now takes the default
   of the matching command, as the command line does. References have
   abundance 32: queries of abundance 1 pass every default skew (2.0, 16.0,
   1.0), queries of abundance 64 pass none. */
static int run_abskew_default_tests()
{
  struct Case { ChimeraMode mode; double default_abskew; char const * name; };
  Case const cases[] = {
    { ChimeraMode::uchime_denovo,   2.0,  "uchime_denovo"   },
    { ChimeraMode::uchime3_denovo,  16.0, "uchime3_denovo"  },
    { ChimeraMode::chimeras_denovo, 1.0,  "chimeras_denovo" },
  };
  constexpr int64_t ref_abundance = 32;
  constexpr int64_t passing_query = 1;
  constexpr int64_t failing_query = 64;

  int failures = 0;
  for (auto const & c : cases)
    {
      auto const passing = denovo_flags(c.mode, c.default_abskew, ref_abundance, passing_query);
      auto const failing = denovo_flags(c.mode, c.default_abskew, ref_abundance, failing_query);
      auto const unset = denovo_flags(c.mode, 0.0, ref_abundance, failing_query);

      /* the data must make the skew check matter, or the test proves nothing */
      if ((passing.find('Y') == std::string::npos) or (failing.find('Y') != std::string::npos))
        {
          std::fprintf(stderr, "FAIL: abskew %s: skew check does not matter here "
                       "(passing=%s failing=%s)\n", c.name, passing.c_str(), failing.c_str());
          ++failures;
          continue;
        }
      if (unset != failing)
        {
          std::fprintf(stderr, "FAIL: abskew %s: unset gives %s, default %.1f gives %s\n",
                       c.name, unset.c_str(), c.default_abskew, failing.c_str());
          ++failures;
          continue;
        }
      std::fprintf(stderr, "PASS: abskew %s: unset is the default %.1f\n",
                   c.name, c.default_abskew);
    }
  return failures;
}


/* The uchime scoring options had no range check on the library path: the
   command line rejected --dn 0, but a library caller's opt_dn = 0 reached the
   h-score, whose 'no' denominator it lets fall to 0. chimera_detect_init() and
   chimera_detect_batch() now refuse the same values as the command line, with
   the same messages; uchime2/uchime3 do not read --mindiffs, --mindiv or
   --minh and still accept any value there. */
enum struct Entry : unsigned char { single, batch };

static std::string scoring_error(ChimeraMode const mode, Entry const entry,
                                 void (*const set)(struct Parameters &))
{
  struct Parameters parameters;
  parameters.opt_wordlength = 8;
  parameters.opt_threads = 1;
  set(parameters);
  VsearchSession const session(parameters);

  std::vector<std::string> ref_labels, ref_seqs;
  read_fasta("data/chimera_ref.fasta", ref_labels, ref_seqs);
  Database db;
  db.init();
  for (size_t i = 0; i < ref_labels.size(); i++)
    {
      db.add(false, SeqRecord{make_view(ref_labels[i]), make_view(ref_seqs[i]),
                              View<char>{}}, 1);
    }
  dust_all(db, parameters);
  Dbindex dbindex;
  dbindex.prepare(parameters.opt_dbmask, db, parameters);
  dbindex.add_all_sequences(parameters.opt_dbmask, db, parameters);

  try
    {
      if (entry == Entry::single)
        {
          struct chimera_info_s * ci = chimera_info_alloc();
          try
            {
              chimera_detect_init(ci, parameters, dbindex, db, mode);
            }
          catch (...)
            {
              chimera_info_free(ci);
              throw;
            }
          chimera_detect_cleanup(ci);
          chimera_info_free(ci);
        }
      else
        {
          std::string const label = "query";
          std::string const sequence = ref_seqs.front();
          std::vector<struct query_record_s> queries {
            query_record_s{make_view(label), make_view(sequence), 1}};
          std::vector<struct chimera_result_s> results(queries.size());
          chimera_detect_batch(parameters, dbindex, db,
                               make_view(queries), make_span(results), mode);
        }
    }
  catch (VsearchError const & error)
    {
      return error.message;
    }
  return "";
}


static int run_scoring_validation_tests()
{
  struct Case {
    ChimeraMode mode;
    Entry entry;
    void (*set)(struct Parameters &);
    char const * expected;  /* "" when the value must be accepted */
    char const * name;
  };
  Case const cases[] = {
    { ChimeraMode::uchime_ref, Entry::single,
      [](struct Parameters & p) { p.opt_dn = 0.0; },
      "Argument to --dn must be > 0", "dn 0" },
    { ChimeraMode::uchime_ref, Entry::single,
      [](struct Parameters & p) { p.opt_xn = 1.0; },
      "Argument to --xn must be > 1", "xn 1" },
    { ChimeraMode::uchime_denovo, Entry::single,
      [](struct Parameters & p) { p.opt_mindiffs = 0; },
      "Argument to --mindiffs must be > 0", "mindiffs 0" },
    { ChimeraMode::uchime_ref, Entry::single,
      [](struct Parameters & p) { p.opt_mindiv = 0.0; },
      "Argument to --mindiv must be > 0", "mindiv 0" },
    { ChimeraMode::chimeras_denovo, Entry::single,
      [](struct Parameters & p) { p.opt_minh = -1.0; },
      "Argument to --minh must be > 0", "minh -1" },
    { ChimeraMode::uchime_ref, Entry::batch,
      [](struct Parameters & p) { p.opt_dn = 0.0; },
      "Argument to --dn must be > 0", "dn 0 (batch)" },
    { ChimeraMode::uchime3_denovo, Entry::batch,
      [](struct Parameters & p) { p.opt_xn = 0.5; },
      "Argument to --xn must be > 1", "xn 0.5 (batch, uchime3)" },
    { ChimeraMode::uchime2_denovo, Entry::single,
      [](struct Parameters & p) { p.opt_mindiffs = 0; p.opt_mindiv = 0.0; p.opt_minh = 0.0; },
      "", "uchime2 ignores mindiffs, mindiv, minh" },
    { ChimeraMode::uchime3_denovo, Entry::batch,
      [](struct Parameters & p) { p.opt_mindiffs = 0; p.opt_mindiv = 0.0; p.opt_minh = 0.0; },
      "", "uchime3 ignores mindiffs, mindiv, minh (batch)" },
    { ChimeraMode::uchime_ref, Entry::single,
      [](struct Parameters &) {},
      "", "defaults" },
  };

  int failures = 0;
  for (auto const & c : cases)
    {
      auto const message = scoring_error(c.mode, c.entry, c.set);
      if (message.find(c.expected) == std::string::npos or
          (c.expected[0] == '\0' and not message.empty()))
        {
          std::fprintf(stderr, "FAIL: scoring options %s: expected \"%s\", got \"%s\"\n",
                       c.name, c.expected, message.c_str());
          ++failures;
          continue;
        }
      std::fprintf(stderr, "PASS: scoring options %s\n", c.name);
    }
  return failures;
}


int main() {
    int rc = run_chimera_tsv();
    if (rc != 0)
      {
        return rc;
      }

    int failures = run_batch_tests();
    failures += run_abskew_default_tests();
    failures += run_scoring_validation_tests();
    return failures == 0 ? 0 : 1;
}
