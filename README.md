# Annostat

[![PyPI](https://img.shields.io/pypi/v/annostat)](https://pypi.org/project/annostat/)
[![CI](https://github.com/dpatel511/annostat/actions/workflows/ci.yml/badge.svg)](https://github.com/dpatel511/annostat/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/dpatel511/annostat/blob/main/LICENSE)

Validate, analyze and compare bacterial annotations from matching **FASTA and
GFF3** files or from **GenBank** files (Prokka `.gbk`, Bakta `.gbff`, NCBI
`_genomic.gbff`). Outputs include offline HTML reports, JSON/TSV results, CDS FASTA
exports and editable SVG plots. Annostat analyzes existing annotations; it does
not annotate genomes or establish biological correctness.

This README describes **1.4.0**. Check `annostat --version`; package indexes
may provide an earlier release. See the changelog for version-specific fixes.

## Installation

Python **3.10+** is required. Matplotlib and Biopython install automatically.

```bash
python -m pip install annostat
annostat --version
```

Use an isolated environment: `python3 -m venv .venv`, then
`source .venv/bin/activate` on Linux/WSL/macOS or
`.\.venv\Scripts\Activate.ps1` in Windows PowerShell.

Bioconda is available on Linux, WSL and macOS:

```bash
conda create -n annostat -c conda-forge -c bioconda --strict-channel-priority annostat
conda activate annostat
```

For development or an unreleased fix:

```bash
git clone https://github.com/dpatel511/annostat.git
cd annostat
python -m pip install -e .
```

## Quick start

From a source checkout, use the included example files:

```bash
annostat validate -f data/GCF_000007145.1.fna -g data/GCF_000007145.1.gff3
annostat analyze -f data/GCF_000007145.1.fna -g data/GCF_000007145.1.gff3 -o results
```

Open `results/report.html`. Use `summary.json` for machine-readable metrics,
`tables/` for counts and QC findings, `sequences/` for CDS nucleotide/protein
FASTA files, and `plots/` for SVG figures. `--table-format tsv` selects a TSV
feature overview; the default is CSV. `--profile` adds peak Python-memory
measurement and stage timings.

A GenBank file holds both sequences and annotations; use it instead of `-f`/`-g`
(`annostat validate --genbank annotation.gbff`, `annostat analyze --genbank
annotation.gbff -o results`). In `compare`, `--genbank-genome LABEL FILE` can be
mixed with `--genome LABEL FASTA GFF3`; datasets keep their command-line order
(the first is A). See [GenBank input](#genbank-input) for how records are read.

## Choose the comparison mode

| Mode | Input | Result |
|---|---|---|
| `compare` | Two or more annotations | Aggregate counts, normalized profiles and pairwise metric differences |
| `compare --gene-level` | Exactly two annotations of identical genome sequences and IDs | Also matches individual CDS models and compares predicted proteins |

Aggregate comparison:

```bash
annostat compare \
  --genome A genome-a.fna annotation-a.gff3 \
  --genome B genome-b.fna annotation-b.gff3 -o comparison
```

CDS-level comparison on the same unchanged assembly:

```bash
annostat compare --gene-level \
  --genome RefSeq genome.fna refseq.gff3 \
  --genome Bakta genome.fna bakta.gff3 -o gene-comparison
```

The gene-level report opens with differences/review findings; All relationships
retains access to unchanged pairs. Ambiguous links can be inspected together as
a locus with per-source CDS counts and coordinate tracks. These groups do not
establish gene split/merge events.

A product-label matrix separates missing descriptions, explicit hypothetical
labels and other product text among accepted identical-protein pairs. Select a
count to inspect those pairs. Other product text does not establish a known
function. The matrix is also available in `tables/gene_product_status.tsv`.

Open `gene-comparison/comparison.html` and inspect a CDS to connect its coordinates,
translation context and alignment to the classification. `comparison.txt` is the
text summary; all relationships remain in `tables/gene_comparisons.tsv` and JSON.
Unresolved loci also show overlapping source pseudogene/RNA records, opposite-strand
CDSs and sequence-edge context, with original identifiers and explicit overlap
measurements. All observations are in `tables/gene_context.tsv`; they do not
establish why the annotations differ or identify the correct model.

**Matching uses CDS structure, strand and frame, not gene names.** Exact unique
matches anchor the comparison, followed by mutually unique start/stop alternatives.
Other overlaps remain unresolved. Equal first-codon letters can occur at different
positions: TTG can initiate a shorter model but encode L internally in a longer
model. Reports distinguish each model's first-codon positions and first predicted
amino acid from aligned shared-codon differences.

See the [gene-comparison reference](https://github.com/dpatel511/annostat/blob/main/docs/gene-comparison.md) for rules, columns,
formulas and limitations, or the [demonstration](https://github.com/dpatel511/annostat/blob/main/docs/gene-level-demo.md) for a
short presentation using real annotation files.

## Worked examples

"Why did my gene count change?" answered on public annotations, with inputs,
hashes, exact commands and expected output ([overview](https://github.com/dpatel511/annostat/blob/main/docs/examples/README.md)):

- [Same genome, two tools](https://github.com/dpatel511/annostat/blob/main/docs/examples/same-genome-two-tools.md):
  RefSeq, Prokka and Bakta on *B. subtilis*; the count difference split into
  per-model outcomes.
- [Same tool, new version](https://github.com/dpatel511/annostat/blob/main/docs/examples/same-tool-new-version.md):
  Bakta 1.1 and 1.12.2; identical models and proteins, changed product text.
- [Wrong genetic code](https://github.com/dpatel511/annostat/blob/main/docs/examples/wrong-genetic-code.md):
  *M. genitalium* Bakta output read with table 11, table 4 and from GenBank.
- [Draft assembly](https://github.com/dpatel511/annostat/blob/main/docs/examples/draft-assembly.md):
  partial CDSs at contig edges and NCBI's translated incomplete final codon.

## Annostat and other tools

Measured on 45 pairs of public bacterial annotations; versions, commands and full tables
are in the [tool comparison](https://github.com/dpatel511/annostat/blob/main/docs/tool-comparison.md).

- **gffcompare** with `--strict-match -e 0` finds the same identical CDS models as
  Annostat in all 45 pairs. It is much faster and reports sensitivity and precision; use
  it when only coordinates matter. With default settings, its `=` also covers models
  whose start or stop differs.
- **AGAT** groups genes that overlap. About a quarter of the identical CDS models are
  reported in a group with neighbouring genes, and its 1:1 case includes changed starts
  and stops.
- **Annostat** gives every CDS model one outcome and reports how the predicted protein
  changed. It needs identical DNA in both inputs.

## Other workflows

Filters create additional exports and do not change the full analysis. All enabled
criteria must be satisfied:

```bash
annostat analyze -f genome.fna -g annotation.gff3 -o results \
  --min-cds-length 300 --max-cds-length 900 --require-cog --exclude-hypothetical
```

Aggregate completed single-annotation analyses; sample directory names must be
unique. This does not aggregate gene-comparison tables:

```bash
annostat summarize results/sample-a results/sample-b -o cohort
```

Downloads require the optional official
[NCBI Datasets CLI](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/command-line-tools/download-and-install/)
and internet access. Local analysis works offline and does not transmit inputs:

```bash
annostat fetch GCF_000007145.1 -o ncbi-data
annostat compare --genome Sample sample.fna sample.gff3 \
  --reference GCF_000007145.1 -o reference-comparison
```

Run `annostat COMMAND --help` for options. `inspect` is an alias for `analyze`;
the older option-only invocation is deprecated. `python -m annostat` is equivalent
to the installed command.

## GenBank input

GenBank records are read one at a time (Biopython) into the same sequences and
GFF3-style features that FASTA + GFF3 give, so validation, analysis and comparison
are shared:

- The sequence ID is `ACCESSION.VERSION`, else the LOCUS name. A record without
  sequence (CONTIG or WGS master record) is a `GENBANK_PARSE` validation error.
  Each `source` becomes a `region`, with `Is_circular=true` for circular LOCUS
  topology.
- Each location part is one row (1-based inclusive) sharing one ID: the
  `locus_tag`, else `protein_id`, else `cds:<seqid>:<start>-<end><strand>`. A
  circular `join()` across the origin becomes one row ending past the sequence
  length, as in NCBI GFF3. `codon_start` gives the phase. Fuzzy `<`/`>` ends give
  `partial=true` with `start_range=.,N`/`end_range=N,.` on the genomic side.
- Qualifiers become attributes (`db_xref` → `Dbxref`, `note` → `Note`; flags such
  as `/pseudo` → `true`; `/ribosomal_slippage` → `exception=ribosomal slippage`).
  Each CDS keeps its own `/transl_table`, so Bakta *Mycoplasma* GenBank needs no
  `--genetic-code`. A gene with `/pseudo` or `/pseudogene` is a `pseudogene`, and
  features sharing a gene's `locus_tag` take it as `Parent` (mRNA-CDS links are
  not inferred). Non-CDS feature keys are kept as types (for example `misc_RNA`,
  `regulatory`), so feature and RNA counts can differ from a GFF3 export of the
  same annotation.
- A wrapped qualifier line does not record whether it broke at a space; Biopython
  joins with one, so a few long product names can gain a space (for example
  `...-1- phosphate`).
- Organism and assembly header lines are not read, so comparisons report the
  taxonomic scope as not determined, and GenBank features carry no GFF3
  source column, so the "annotation source fields differ" note is not shown.
- GenBank fuzzy ends are reported as partial even where a GFF3 export of the same
  annotation omits the marker (Bakta GFF3 does), which changes partial QC and
  initiator recoding for those CDSs.

On the public audit assemblies (RefSeq, Bakta 1.1/1.12.2, Prokka, Pyrodigal),
GenBank and FASTA + GFF3 gave the same CDS models and nucleotide sequences.
Proteins, CDS QC and consequences differed only on CDSs with fuzzy GenBank ends
that the GFF3 does not mark, and labels only in line-wrap whitespace or where the
source GenBank and GFF3 texts themselves disagree (HOMD Prokka files).
`examples/check_genbank_equivalence.py` reruns that check and lists each expected
difference.

## Scientific scope

- FASTA IDs are the first whitespace-delimited header tokens and must match GFF3
  IDs. Coordinates are **1-based inclusive**; strand and phase matter.
- Repeated CDS IDs count once and join multipart rows; the feature overview
  retains individual GFF3 rows. Phase continuity is validated. Circular
  coordinates extending past the sequence length require a `region` with
  `Is_circular=true`. Gene comparison does not align different or rotated assemblies.
  Reconcile coordinates rather than renaming IDs to bypass checks.
- Spliced gene → mRNA → CDS models (for example funannotate fungal output) are
  read as one CDS model per transcript CDS ID; alternative isoforms stay separate.
  The report shows gene, mRNA, CDS-model and CDS-row counts. CDSs inherit
  `product`/`Dbxref` from their mRNA, then gene. Use `--genetic-code 1` for
  nuclear fungal inputs without `transl_table`. Overlaps between isoforms of one
  gene are not QC overlap/duplicate findings. A gene's `Name` counts as its symbol
  when it has no `gene` attribute and the name is not its ID or locus tag, and COG
  categories are read from `note=COG:X` when `Dbxref` has none (funannotate). mRNAs
  are not counted as RNA features. The 5S/16S/23S rRNA check runs only for
  bacterial tables (4, 11, 25); tRNA coverage also reads yeast-style names such as
  `tD(GUC)`.
- NCBI tables **1, 3, 4, 11 and 25** are supported, per CDS. A CDS's own GFF3 or GenBank
  `transl_table` (or its sequence `region`'s) applies to that CDS; every other CDS
  uses `analyze --genetic-code TABLE` / `compare --genetic-code LABEL TABLE`, else a
  table declared by every CDS, else the bacterial default 11. RefSeq fungal GFF3
  declares tables only on mitochondrial CDSs, so pass `--genetic-code 1` for their
  nuclear genes. Rows of one CDS that declare different tables are rejected, as is
  an override when every CDS declares another table. Reports list per-table CDS counts.
  When at least 10 CDS models (and 5%) have internal stops that another supported
  table would read as amino acids for 90% of them, analysis adds one
  `possible_genetic_code_mismatch` QC warning naming the codon and those tables
  (for example Bakta GFF3 of *Mycoplasma*, which declares no `transl_table`).
  Tables 3, 4 and 25 share stop codons, so the hint cannot choose among them; a
  genome without TGA stops analyzed with table 4 produces no internal stops.
- Initiator M is a translation rule, not experimental evidence. Nonzero initial
  phase and 5′ partial markers prevent initiator recoding. Supported contiguous
  codon `transl_except` annotations include standard amino acids, Sec, Pyl, TERM
  and OTHER (X). Unapplied exception entries produce
  an `unapplied_translation_exception` QC warning; affected accepted pairs have
  limited protein evidence. Their exported translations/lengths are provisional.
  Complex exception positions still need external verification.
- GC is **G+C divided by A+C+G+T**; ambiguity-only genomes have unavailable GC.
  Assembly length includes ambiguous bases. Coding density uses the union of CDS
  intervals, counting overlaps once.
- COG coverage uses CDS with source-provided categories divided by all CDS.
  Category profiles use category assignments; a CDS can have several categories.
  Missing categories are unavailable, not biological zero. Gene-symbol and COG-ID
  Jaccard scores compare labels, not orthologs or ANI.
- First-codon counts include partial CDSs and do not prove initiation. Pooled codon
  usage includes complete codons, including terminal stops; incomplete trailing
  bases are excluded. CDS histograms disclose a lower empirical 99th-percentile view cutoff;
  mean and median use all CDS lengths.
- QC findings identify records for review. Unmatched calls do not establish gene
  absence; annotation differences do not establish DNA mutations, altered function,
  statistical significance or which annotation is correct.

## Outputs and reproducibility

| Workflow | Files to start with |
|---|---|
| `analyze` | `report.html`, `summary.json`, `tables/`, `sequences/`, `plots/` |
| `validate` | `validation.json` and `validation.tsv` when findings exist |
| `compare` | `comparison.html`, `comparison.json`, dataset/pairwise TSV tables and SVG plots |
| `compare --gene-level` | Also `comparison.txt`, `tables/gene_comparisons.tsv`, `tables/gene_models.tsv`, `tables/gene_product_status.tsv`, `tables/gene_context.tsv`, `plots/gene_consequences.svg` |
| `summarize` | `cohort.html`, `cohort.tsv`, `cohort.json` |

Standalone validation writes nothing for clean inputs. Full analysis retains
`validation/validation.json`; its TSV is written only for findings. COG plots are
omitted when category data is unavailable. Reports work offline; the interactive
gene table requires JavaScript, while TSV/JSON/text exports do not. An analysis
summary's `output_files` list records generated files.

JSON records schemas, input SHA-256 hashes and calculation policy. Scientific
fingerprints exclude paths and timings. Missing measurements remain `null`/`NA`,
separate from zero. Cohorts flag mixed versions or calculation policies;
regenerate inputs consistently before comparing their metrics.

## Terminal output and troubleshooting

Progress and diagnostics go to **stderr**, final summaries to **stdout**.
Terminal output escapes characters its selected encoding cannot represent;
report files retain UTF-8 text:

```bash
annostat analyze -f genome.fna -g annotation.gff3 -o results >summary.txt 2>run.log
```

`--quiet` suppresses routine output; errors remain visible. Exit status **0**
means success, **1** means a validation threshold was reached, and **2** means
invalid options or a runtime failure. Validation defaults to `--fail-on error`;
use `--fail-on warning` for stricter CI or `--fail-on never` to retain findings
without failing a pipeline. Its PASS/FAIL label describes structural validity,
independently of that exit policy.

If the command is missing, activate its environment or use `python -m annostat`.
`--gene-level` belongs to `compare` and needs 1.1.0 or newer. For input errors,
inspect `validate` output before changing files. For bug reports, include the
version, command, error and a small non-sensitive example in the
[issue tracker](https://github.com/dpatel511/annostat/issues).

See the [release and Bioconda automation guide](https://github.com/dpatel511/annostat/blob/main/docs/releasing.md) for publishing and recipe-update expectations.

## Development and references

```bash
python -m compileall -q annostat tests
python -m unittest discover -v
```

Translation and coordinates follow the [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)
and [NCBI GFF3 documentation](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).
See the [1.1.1 validation record](https://github.com/dpatel511/annostat/blob/main/docs/validation-1.1.1.md) for the tested panel and limits, and the [changelog](https://github.com/dpatel511/annostat/blob/main/CHANGELOG.md) for release changes. Computational consistency
and source checks do not replace independent biological validation.

The optional [multi-tool public-data audit](https://github.com/dpatel511/annostat/blob/main/docs/annotation-panel-testing.md)
checks five assemblies, source proteins, scientific exports and browser rendering.
