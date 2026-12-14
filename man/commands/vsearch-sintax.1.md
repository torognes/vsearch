% vsearch-sintax(1) version 2.33.0 | vsearch manual
% Torbjørn Rognes, Tomás Flouri, and Frédéric Mahé
#(./fragments/date.md)

# NAME

vsearch \-\-sintax --- classify sequences using the SINTAX algorithm


# SYNOPSIS

| **vsearch** **\-\-sintax** _fastxfile_ **\-\-db** _filename_ **\-\-tabbedout** _filename_ \[**\-\-sintax_cutoff** _real_] \[_options_]


# DESCRIPTION

The vsearch command `--sintax` classifies query sequences from a fasta or
fastq file using the SINTAX algorithm (Edgar 2016, doi:10.1101/074161), a
non-Bayesian method for taxonomic classification. The reference database is
specified with `--db`. Results are written to `--tabbedout`.

Classification works by finding the database sequence with the most shared
k-mers with each query across 100 bootstrap resamples of the query's k-mers.
Each replicate draws 32 of the query's *unique* k-mers (queries with fewer
than 32 unique k-mers are never classified), and only counts when the
best-matching database sequence shares at least 2 of the drawn k-mers with
the query; the taxonomy of that sequence is then recorded. A query is
classified when at least half of the 100 replicates counted; the frequency
of agreement at each taxonomic rank, divided by the number of counted
replicates, is reported as a bootstrap confidence value. Ranks are decided
from the highest down: at each rank, the replicates whose taxon is not the
most frequent one are no longer counted at the lower ranks, so confidence
values never increase from one rank to the next. Each value is a share of
all counted replicates, as in the SINTAX paper, not a product of the values
of the higher ranks: usearch 12 multiplies them, so the two tools report
different confidence values on the same data. Unclassified
queries produce an output line with empty taxonomy, strand and cutoff
columns. Use `--sintax_cutoff` to filter ranks below a confidence
threshold.

The reference database must contain taxonomic annotations in the sequence
headers. Each header must include a `;tax=` field followed by a
comma-separated list of taxonomic identifiers. Each identifier starts with a
rank letter (`d` domain, `k` kingdom, `p` phylum, `c` class, `o` order,
`f` family, `g` genus, `s` species, `t` strain), a colon, and the taxon name.
Commas and semicolons are not allowed in taxon names. Example:

```text
>X80725;tax=d:Bacteria,p:Proteobacteria,c:Gammaproteobacteria,o:Enterobacteriales,f:Enterobacteriaceae,g:Escherichia,s:Escherichia_coli
ACGT...
```

The `--notrunclabels` option is **on by default** for `--sintax`, allowing
spaces in taxonomic identifiers.

When ties occur between database sequences with equally many k-mer matches,
the shortest (and then earliest) sequence is chosen by default. The option
`--sintax_random` is strongly recommended instead, as it breaks ties by a
random draw and avoids a bias towards shorter reference sequences.

For reproducible results, set a fixed seed with `--randseed`. The
classification is then identical regardless of the number of threads and
reproducible across platforms. (Output lines are written in processing
order, which can vary with `--threads`; sort the output if a fixed line
order is also required.)

Both strands can be searched with `--strand both`. Databases in UDB format are
supported (see [`vsearch-udb(5)`](../formats/vsearch-udb.5.md)). This command
is multi-threaded.


# OPTIONS

## mandatory options

#(./fragments/option_db_sintax.md)
: Note: a UDB database stores sequences that were masked when it was
  built, so it gives the same classifications as the fasta file it was
  built from only when both were masked the same way. A UDB built by
  [`vsearch-makeudb_usearch(1)`](./vsearch-makeudb_usearch.1.md) with its
  default *dust* masking matches a fasta database used with the default
  `--dbmask dust`; a UDB built with `--dbmask none` matches a fasta
  database used with `--dbmask none` (see `--dbmask` below).

#(./fragments/option_tabbedout_sintax.md)


## core options

#(./fragments/option_dbmask.md)
: Note: masked regions of the reference sequences are left out of the
  *k*-mer index, so they play no part in classification. With *dust*
  (the default), the case of the input is ignored: low-complexity
  regions are masked and everything else is indexed, so an all-lowercase
  reference database is classified against normally. With *soft*, every
  lowercase region is masked instead, and a reference database written
  in lowercase letters yields no *k*-mer at all: every query is then left
  unclassified (vsearch warns about such database sequences). Use *none*
  to index every region. Queries are never masked. This option has no
  effect on a UDB database, whose sequences were masked when the UDB was
  built (see `--db`).

#(./fragments/option_randseed.md)

#(./fragments/option_sintax_cutoff.md)

#(./fragments/option_sintax_random.md)

#(./fragments/option_strand.md)

#(./fragments/option_threads.md)


## secondary options

#(./fragments/option_bzip2_decompress.md)

#(./fragments/option_fastq_ascii.md)

#(./fragments/option_fastq_qmax_ignored.md)

#(./fragments/option_fastq_qmin_ignored.md)

#(./fragments/option_gzip_decompress.md)

#(./fragments/option_label_suffix.md)

#(./fragments/option_log.md)

`--maxseqlength` *positive integer*
: Discard database sequences longer than *positive integer* (50,000
  nucleotides by default).

`--minseqlength` *positive integer*
: Discard database sequences shorter than *positive integer* (32
  nucleotides by default).

#(./fragments/option_no_progress.md)

#(./fragments/option_notrunclabels.md)
: Always implied with `--sintax` (headers are never truncated, so that
  taxonomy annotations may contain spaces); it cannot be disabled.

#(./fragments/option_quiet.md)

#(./fragments/option_wordlength_8.md)


# EXAMPLES

Classify query sequences against a taxonomy-annotated reference database,
writing all confidence values to the output:

```sh
vsearch \
    --sintax queries.fasta \
    --db reference.fasta \
    --tabbedout classification.tsv
```

Classify and report only ranks with at least 80% bootstrap support
(`--sintax_cutoff 0.8`), using the recommended tie-breaking option and
searching both strands:

```sh
vsearch \
    --sintax queries.fasta \
    --db reference.fasta \
    --sintax_cutoff 0.8 \
    --sintax_random \
    --strand both \
    --tabbedout classification.tsv
```

Produce reproducible results using a fixed random seed:

```sh
vsearch \
    --sintax queries.fasta \
    --db reference.fasta \
    --sintax_cutoff 0.8 \
    --sintax_random \
    --randseed 42 \
    --tabbedout classification.tsv
```


# SEE ALSO

[`vsearch-usearch_global(1)`](./vsearch-usearch_global.1.md),
[`vsearch-makeudb_usearch(1)`](./vsearch-makeudb_usearch.1.md),
[`vsearch-fasta(5)`](../formats/vsearch-fasta.5.md),
[`vsearch-fastq(5)`](../formats/vsearch-fastq.5.md),
[`vsearch-udb(5)`](../formats/vsearch-udb.5.md)


#(./fragments/footer.md)
