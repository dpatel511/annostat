# Changelog

All notable changes to Annostat are documented in this file. The Python package
and command-line executable retain the lowercase technical name `annostat`.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `compare --gene-level` writes `tables/gene_models.tsv`: one row per CDS model
  and source with its structural outcome (the same assignment as
  `model_outcomes`, so per-outcome counts match), the IDs and relationships of
  all counterparts giving that outcome, the protein consequence of accepted
  pairs, protein length, product, gene and product status. `start`/`end` follow
  GFF3 (1-based inclusive, `start` <= `end` on both strands); a model crossing
  the origin of a circular sequence of length L ends at L plus its last base
  after the origin (e.g. 298..315 on a 300 bp sequence). `segments` keeps
  biological order. The text summary and HTML
  downloads link the table; an aggregate rerun removes it. Gene schema 1.8.
  The independent panel oracle checks the table in both comparison directions.
- Read GenBank input (Prokka `.gbk`, Bakta `.gbff`, NCBI `_genomic.gbff`):
  `validate`/`analyze --genbank FILE` (mutually exclusive with `-f`/`-g`) and
  `compare --genbank-genome LABEL FILE`, repeatable and mixable with `--genome`
  in command-line order; `--genetic-code LABEL TABLE` applies to either. Records
  become the same internal sequences and GFF3-style features as FASTA + GFF3:
  `ACCESSION.VERSION` (else LOCUS name) as sequence ID; a `region` per `source`,
  circular for circular topology; one row per location part with the
  `locus_tag` (else `protein_id`, else coordinates) as ID; origin-spanning joins
  as one row ending past the sequence length; `codon_start` as phase; fuzzy ends
  as `partial`/`start_range`/`end_range`; per-CDS `/transl_table`,
  `/transl_except`, `/pseudo`, `/ribosomal_slippage` (as `exception`) and
  `/db_xref` (as `Dbxref`). A record without sequence is an error under the new
  validation rule `GENBANK_PARSE` (ruleset 2026.12.1); skipped between-base
  features and Biopython parser warnings are `GENBANK_PARSE` warnings. Validation, analysis and comparison
  outputs record `input_format` (`gff3` or `genbank`); GenBank inputs record the
  GenBank path and SHA-256, validation `record_counts` use `genbank_records` and
  `feature_rows`, and a table declared by every CDS is reported with
  `genetic_code_source` `genbank`. Validation schema 1.1, analysis schema 1.5,
  comparison schema 1.3. `examples/check_genbank_equivalence.py` compares both
  input forms on the public audit manifests by CDS coordinates. Known limits:
  wrapped GenBank qualifiers can gain a space in long product names; non-CDS
  feature keys keep their GenBank names, so feature and RNA counts can differ
  from a GFF3 export; organism/assembly header lines are not read, so the
  comparison taxonomic scope is not determined for GenBank inputs.
- Worked examples in `docs/examples/`, linked from the README, answering "why did
  my gene count change?" on public annotations with input hashes, exact commands
  and expected output: RefSeq, Prokka 1.14.6 and Bakta 1.12.2 on *B. subtilis*
  (count difference split into per-model outcomes, with a DNA-verified sequence-ID
  reconciliation for Prokka), Bakta 1.1 against 1.12.2 on five genomes (identical
  models and proteins; product-text, case and punctuation changes), *M. genitalium*
  Bakta output with and without table 4 and from GenBank, and a 135-contig draft
  assembly (partial CDSs at contig edges and NCBI's translated incomplete final
  codon).
- A measured comparison with gffcompare 0.12.10 and AGAT 1.7.0 on the 45 public audit
  pairs, `docs/tool-comparison.md`, with a README summary (#59).
  `examples/compare_other_tools.py` runs both tools and rebuilds the outcome tables.

### Fixed

- The per-model outcome `no_overlap` ("No overlapping call") also counted models that
  overlap a same-strand model of the other annotation when that model was already in
  an accepted pair (1.3.0 and 1.4.0; 23% of these models in the public audits). They
  now have their own outcome `overlaps_paired`, with the overlapped models as
  partners in `tables/gene_models.tsv` and in the new trailing columns
  `overlaps_paired_ids` and `overlaps_paired_relationships` of
  `tables/gene_comparisons.tsv` and the JSON relationships. `no_overlap` counts and
  its protein-length profile change; pairs, consequences, relationship statuses and
  `unmatched_cds_counts` do not. Part of gene schema 1.8. The panel oracle now
  derives both outcomes from genomic positions (#67).

## [1.4.0] - 2026-12-03

### Added

- A current-version public audit (`examples/annotation-audit-2026-11-manifest.json`):
  RefSeq records as served on 2026-11-21, Bakta 1.1 and Bakta 1.12.2 (database
  6.0) on the five panel assemblies, with each record's annotation pipeline/date.
  The panel preparer and checker accept `--manifest`, and the preparer accepts
  locally supplied outputs. The independent oracle now also recomputes CDS row
  counts, per-CDS genetic-code counts, recognized starts and per-model outcomes,
  and checks pseudogene proteins that a source FAA lists without a GenBank
  translation.
- Extend the current-version audit with NCBI table 4 (*Mycoplasmoides genitalium*
  GCF_040556925.1) and two draft assemblies (GCF_025234795.1, 135 contigs;
  GCF_006539825.1, 68 contigs) annotated by RefSeq PGAP and Bakta 1.12.2. Manifest
  tools may record a `genetic_code` that the checker passes to Annostat, because
  Bakta 1.12.2 GFF3 declares no `transl_table`. The oracle accepts NCBI's
  translated incomplete final codon on 3'-partial CDSs and contigs without CDSs.
- Flag a likely genetic-code mismatch: when at least 10 CDS models and 5% of CDS
  models have unexplained internal stops and another supported table would leave
  at least 90% of them without internal stops, `analyze` and `compare` add one
  `possible_genetic_code_mismatch` QC warning. Analysis JSON adds
  `genetic_code_check` (null otherwise) and the terminal summary and HTML report
  name the codon and the tables that translate it. Analysis schema 1.4,
  calculation policy `annotation-metrics-1.7`; translations are unchanged.

### Fixed

- Classify CDS models on circular sequences that share both biological ends with
  a differently spliced counterpart as `internal_change` rather than
  `partial_overlap`. Such overlaps now report 0 bp start and stop deltas; other
  circular non-boundary overlaps keep unavailable deltas.

## [1.3.0] - 2026-11-20

### Fixed

- Remove bacterial assumptions from fungal analyses: report and CLI titles no
  longer say "bacterial"; the 5S/16S/23S rRNA check runs only for bacterial
  translation tables (4, 11, 25); mRNAs are no longer counted as RNA features;
  tRNA coverage recognizes yeast-style names such as `tD(GUC)1` (RefSeq
  *A. fumigatus* previously reported all 20 amino acids missing).
- Read funannotate functional labels: a gene's `Name` is its symbol when it has
  no `gene` attribute and differs from its ID and locus tag, and COG categories
  fall back to `note=COG:X` when `Dbxref` has none. Calculation
  policy advances to `annotation-metrics-1.6`; bacterial outputs are unchanged.
- Translate each CDS with its own NCBI table. A GFF3 that declared
  `transl_table` on only some CDSs (RefSeq fungal mitochondrial genes) previously
  had that table applied to every CDS: 1,030 of 5,136 *S. pombe* RefSeq proteins
  were mistranslated with table 4. CDSs without a declaration now use the
  selected or default table, `--genetic-code` no longer conflicts with partial
  declarations, and validation flags only rows of one CDS that disagree.
- Count each first codon once in the start-codon plot. Under tables without a GTG
  or TTG initiator (1, 3), such first codons were counted both in their own bar and
  as unrecognized.
- Prevent redirected terminal summaries from crashing on source labels or paths
  outside the selected output encoding (for example Greek letters with Windows
  CP1252). Such characters use backslash escapes; UTF-8 report files retain
  their original text.

### Added

- Classify every CDS model of each source once by its most similar
  relationship (unchanged, start or stop changed, non-unique identical structure
  or boundary alternative, same ends with different internal structure, partial
  overlap, frame disagreement, no overlapping call), exported as
  `model_outcomes` with profiles of models without an overlapping call. Gene
  JSON schema advances to 1.7.
- NCBI table 3 (yeast mitochondrial) for per-CDS `transl_table=3` and
  `--genetic-code 3`.
- `genetic_code_counts` and `recognized_start_count` in analysis JSON and
  comparison dataset profiles (TSV `genetic_code_counts`); reports show per-CDS
  table counts when several tables are used. Analysis schema 1.3, comparison
  schema 1.2, validation ruleset 2026.11.1, calculation policy
  `annotation-metrics-1.5`.
- Redesigned gene-level comparison report as a concise scientific report: a
  one-sentence result, four summary statistics, a figure assigning every CDS
  model to one outcome, short key findings linked to their evidence rows,
  numbered tables and figures (including a B−A protein-length histogram and a
  shaded product-label matrix) and a compact Methods section. Repeated caveats
  were consolidated into Methods. Measurements, exports and the evidence table
  are unchanged; a filter for any interpretable protein difference is added.
- `examples/check_fungal_comparison.py`, an independent checker for spliced
  gene/mRNA/CDS analyses and gene-level comparisons.
- Support NCBI translation table 1 (standard code; TTG/CTG/ATG initiators) in
  `analyze --genetic-code 1`, `compare --genetic-code LABEL 1` and GFF3
  `transl_table=1`. The bacterial default remains table 11.
- Report CDS GFF3 rows (`cds_row_count`) separately from CDS models, with gene
  and mRNA counts in the HTML annotation summary.
- Explain product-label differences among accepted CDS pairs with reliable
  identical predicted proteins. HTML and text summaries separate missing,
  explicitly hypothetical and other product text, with named denominators,
  gene-symbol missingness and distinct unresolved-model counts.
- Link product-status counts to their evidence rows and export the nine-cell
  matrix in `tables/gene_product_status.tsv`. Relationship exports add
  `product_status_a/b`; gene JSON schema advances to 1.6. Matching, translation
  calculations and calculation policy are unchanged. Product labels do not
  establish function or annotation correctness.

### Changed

- Reorganize the gene-level report around these per-model outcomes: one
  summary sentence and outcome table, then paired-model differences, unpaired
  models, product-label changes with examples, evidence and Methods.
  Relationship-row counts move to Methods.
- CDSs whose parent is an mRNA/transcript inherit `product`, `Dbxref` and other
  source attributes from that transcript and its gene (CDS values take precedence).
- QC no longer reports overlapping, contained or adjacent-duplicate CDS findings
  between rows of one multipart CDS or between alternative transcripts of one
  gene.

## [1.2.0] - 2026-11-11

### Added

- Source observations for unresolved same-assembly CDS loci: overlapping
  gene-only pseudogene/RNA records, opposite-strand CDSs and sequence-edge
  context, with original source attributes and explicit physical-base coverage.
  HTML locus inspection, text summaries and `tables/gene_context.tsv` expose
  this separate evidence layer; gene JSON schema advances to 1.5. Matching,
  protein calculations, existing relationship columns and calculation policy
  are unchanged. Context does not select or correct an annotation.
- A checksum-pinned, five-assembly annotation audit with independent source
  protein, CDS correspondence, exported-table and SVG-geometry checks, plus an
  optional offline browser suite. Public data remain outside the repository.

### Fixed

- Keep interactive coordinate/count grouping consistent with exported reports
  across browser locales, and label the consequence-plot axis as accepted pairs.

### Changed

- Focus gene-report tables on differences/review findings by default, retaining
  all relationships through an explicit view and complete exports. Source A/B
  columns and accepted-pair terminology are consistent across the gene report.
- Group ambiguous CDS links into locus views with distinct per-source model
  counts, candidate-link inspection, shared-coordinate diagrams and optional
  grey neighbouring CDS context. Repeated exact structures are explained
  separately from other overlapping alternatives; no split/merge is inferred.
- Include up to three ambiguous overlap groups in the text interpretation.
  These locus views retain existing CDS relationship rows and protein measurements.
  Source-context exports advance the gene schema to 1.5 as described above;
  matching rules and calculation policy remain unchanged.

## [1.1.2] - 2026-10-30

### Fixed

- Retain unapplied source `transl_except` entries and emit a per-CDS QC warning
  rather than silently treating the translation as complete. Accepted gene pairs
  with unapplied entries have limited protein evidence and unavailable alignment
  statistics; matching and literal `protein_identical` remain unchanged.
- Do not map out-of-range exception coordinates onto unrelated codons by modulo.

### Changed

- Append `unapplied_transl_except_a/b` to gene exports (gene schema 1.4), expose
  the entries in HTML/text and advance calculation policy to `annotation-metrics-1.3`.
- Exercise gene-level reports, exception QC, quiet mode and aggregate cleanup
  from the installed wheel in CI. Preserve a compact, checksum-locked public
  Bakta/RefSeq regression manifest and offline verification script.

## [1.1.1] - 2026-10-28

### Fixed

- Do not apply initiator-methionine recoding to a CDS with nonzero initial phase;
  keep the same incomplete-start interpretation in sequence QC and gene reports.
- Apply standard amino-acid `transl_except` assignments and remove explicit
  terminal termination consistently while retaining genuine internal stops.
- Stabilize Jensen-Shannon distance calculations for proportional profiles and
  deterministic label ordering, avoiding negative-roundoff square-root failures.
- Expose model-specific first-codon genomic positions, first predicted amino acid,
  and translation context in HTML, text, JSON and TSV. Initiation-context notes
  identify shared-codon coordinates and both protein positions; equal first-codon
  labels at different loci are no longer left unexplained.
- Display both gene labels in the evidence browser and describe first-codon
  counts without treating partial-CDS codons as demonstrated initiators.
- Use contrasting cell-label text on the actual COG heatmap colors, keeping
  low and high category percentages readable.
- Reserve a fixed physical margin above plot titles so browser SVG text bounds
  remain inside the figure even on short plots.

### Changed

- Shorten the README and move detailed CDS comparison methods and field definitions
  into a dedicated reference. Gene schema is 1.3 (additive context fields);
  calculation policy is `annotation-metrics-1.2`. Other schemas remain 1.1.

## [1.1.0] - 2026-10-27

### Added

- Opt-in `annostat compare --gene-level` for two annotations of identical
  genome sequences, with CDS relationship TSV/JSON results and an offline HTML
  review section. Matching reports exact structures, boundary alternatives,
  frame disagreements, ambiguous overlaps, and unmatched calls without
  interpreting annotation differences as biological absence or accuracy.
- Side-by-side CDS coordinates, phases, nucleotide/protein lengths, translation
  tables, selected annotation attributes, boundary deltas, and translated-protein
  equality. Coordinates are 1-based inclusive; matching accounts for multipart
  and circular-origin CDS models.
- Coordinate-preserving protein consequences for resolved CDS pairs, including
  terminal differences, initiator-methionine recoding, other translation-context
  differences, signed amino-acid deltas, and codon-mapped mismatch/gap counts.
  Unknown/stop-containing translations and unresolved codon correspondence are
  marked limited, without arbitrary protein gap placement.
- Complete offline searchable/filterable/paginated gene relationship table,
  source-model detail, downloadable locus SVG, and changed/full protein
  alignments. DataTables 3.1.4 and its MIT license are bundled locally.
- Gene-level `comparison.txt` interpretation summary and editable
  `plots/gene_consequences.svg`, with resolved-pair denominators and unresolved
  correspondence reported separately.
- Review guidance and text examples grouped by terminal boundary changes,
  translation context, limited protein evidence, and unresolved correspondence;
  retain uncertain cases alongside measured changes, with explicit coordinates.
- A WSL demo script and walkthrough contrasting aggregate and gene-level reports,
  with verified Bacillus Bakta/RefSeq examples and biological interpretation limits.

### Changed

- Separate CLI progress and diagnostics on stderr from final summaries on stdout.
  Comparison output explicitly identifies aggregate versus gene-level mode and
  reports accepted CDS pairs, protein consequences, denominators, and unmatched
  calls. Expected runtime failures use concise errors without a usage dump.
- Document researcher-facing annotation-review workflows, interpretation limits,
  installation through Bioconda, and the manual release-tag default of 1.1.0.
- Redesign gene-level HTML as a scientific findings brief: per-source pairing
  coverage, explicit protein/structural denominators, length-shift descriptives,
  direct category-to-evidence navigation, and readable gene details with separate
  gap/mismatch highlighting and expandable source context. Stored evidence and
  aggregate-mode reports retain their scientific calculations.
- Gene-level schema is 1.2; analysis, comparison, and cohort schemas are 1.1.
  Evidence columns, calculation-policy provenance, consequence counts, and
  per-annotation unmatched counts are retained. CDS matching rules are unchanged;
  aggregate plots are secondary in gene mode.
- Add Biopython >=1.85 as a runtime dependency. Protein differences do not
  establish functional effects or which annotation is correct.

### Fixed

- Handle validation output-write failures without an unhandled traceback; show
  validation failure thresholds, exit status, and a bounded diagnostic preview.
- Reserve plot header space in points so titles, descriptions, and axes do not
  overlap on short figures.
- Apply unambiguous parent-gene attributes consistently before translation, QC,
  and counting in all analysis/comparison modes, with explicit CDS values taking
  precedence; disclose mixed legacy/current calculation policies in cohorts.
- Report undefined GC and zero-CDS percentages/medians as unavailable across
  JSON, tables, reports, terminal output, and plots; retain true measured zeros.
- Calculate COG-ID overlap independently of category availability and exclude
  blank gene attributes from named-CDS counts.
- Distinguish stop-codon reassignment at unchanged CDS boundaries from an actual
  terminal boundary change.

### Compatibility

- Gene-level comparison is opt-in. Existing aggregate comparisons and
  single-annotation workflows remain available; consumers should account for
  the schema updates and unavailable values described above.
- Runtime dependencies are Matplotlib >=3.10 and Biopython >=1.85.
- CLI progress moves from stdout to stderr. Exit statuses remain 0 for success,
  1 for a reached validation threshold, and 2 for invalid options or runtime errors.

## [1.0.3] - 2026-08-23

### Changed

- Full analysis retains `validation.json` provenance for clean inputs but writes
  `validation.tsv` only when validation findings are present.
- Plot generation now uses Matplotlib's headless SVG backend for stronger axes,
  layout, typography, and comparison heatmaps while retaining existing filenames
  and offline report behavior.
- CDS-length plots now disclose and focus the main histogram on the 99th
  percentile when extreme values would obscure the observed distribution.
- Comparative overview plots retain missing COG rows within their intended panel.
- Installation documentation now accurately identifies Matplotlib as a required
  runtime dependency.
- PyPI metadata now identifies the author and canonical project URLs.
- Repository identity links now consistently use the canonical GitHub location.

## [1.0.2] - 2026-08-19

### Changed

- Single-genome and comparative workflows reuse the FASTA and GFF3 records
  loaded during validation instead of parsing both inputs a second time.
- Comparative input hashes now reuse the deterministic validation hashes rather
  than reading each source file again.
- The reusable single-annotation workflow now lives outside the CLI module while
  retaining the existing `annostat.cli.run_analysis` compatibility import.
- Profiling cleanup now stops memory tracing when analysis raises an exception.
- Single-genome JSON summaries now declare analysis schema version `1.0`
  without contributing metadata to the scientific fingerprint. Package-version
  metadata is likewise excluded so fingerprint comparisons remain release-neutral.

## [1.0.1]

### Added

- `annostat analyze` as the canonical single-annotation workflow.
- Installed-package CI checks for validation, analysis, cohort summarization,
  comparison, scientific reference counts, JSON, HTML, and SVG outputs.
- Wheel and source-distribution build, metadata, contents, and isolated-install
  verification on every pull request.

### Changed

- Reorganized the README around installation, quick start, command reference,
  outputs, interpretation, troubleshooting, and development.
- Reduced redundant CI combinations while retaining every supported Python
  version on Linux plus representative Windows and macOS coverage.
- Updated package license metadata to the current SPDX-based format.

### Deprecated

- The option-only `annostat -f ... -g ...` form remains functional but now
  directs users to the explicit `annostat analyze` command. `annostat inspect`
  remains fully supported.

### Fixed

- Manual release runs validate that the selected tag matches the package version,
  safely skip files already present on PyPI, and can recover GitHub asset uploads.
- Standalone validation no longer creates empty result files when no issues are
  found, while full analysis retains validation provenance.
- Genome GC percentage excludes ambiguous bases from its denominator.
- Start-codon plots account explicitly for CDS records shorter than one codon.
- Validation help and README examples describe conditional validation outputs.

## [1.0.0]

### Added

- Separate `annostat validate` and `annostat inspect` workflows so deterministic
  structural failures are not conflated with context-dependent biological review
  findings.
- Versioned validation rules with stable identifiers, scientific rationale,
  source URLs, canonical JSON/TSV output, input SHA-256 hashes, and reproducible
  scientific fingerprints.
- `annostat summarize` for MultiQC-style aggregation of completed inspections
  into deterministic cohort HTML, TSV, and JSON reports.
- Correct biological joining and phase validation for multipart CDS features on
  both strands.
- Translation tables 4, 11, and 25 with annotation-aware selection from GFF3
  `transl_table` attributes and safe table-11 fallback.
- Position-specific `transl_except` support for selenocysteine, pyrrolysine,
  termination, and conservative `OTHER`-to-`X` translation.
- A top-level command overview for `annostat --help` while retaining the legacy
  `annostat -f ... -g ...` inspection form.
- Per-genome `--genetic-code LABEL TABLE` overrides for comparative analysis.

### Changed

- Completed the command-specific help for validation, cohort summarization, and
  NCBI fetching with examples, option descriptions, and exit-status guidance.
- Replaced assignment-specific wording in active user and API documentation with
  tool-focused language.
- Declared the MIT license, supported Python versions, scientific audience, and
  repository links in the installable package metadata.
- Inspection and comparison now reject explicit genetic-code selections that
  conflict with a translation table declared by the annotation.
- Start-codon metrics use every initiator recognized by the selected NCBI table,
  rather than counting only ATG, GTG, and TTG.
- Comparison reports retain the selected genetic code and its provenance for
  every dataset.

### Fixed

- Mistyped subcommands now produce a direct unknown-command error with the valid
  choices instead of being interpreted as an incomplete legacy inspection.
- Alternative initiator codons are converted to methionine only for CDS records
  with a complete 5-prime boundary; partial N-termini preserve the ordinary codon
  translation.
- Terminal `transl_except` residues are retained after normal stop-codon trimming.
- Translation-table selection now reads NCBI `region` declarations as well as CDS
  declarations.
- Anonymous CDS rows remain distinct in feature and CDS-density counts, while
  repeated explicit IDs are still joined as multipart features.
- Partial-feature QC suppresses only the affected biological boundary check.
- Comparative analysis now performs structural validation before calculating any
  scientific profiles.
- Reusing an output directory removes obsolete Annostat table/filter variants
  without deleting unrelated user files.
- Circular features may extend their end into virtual origin-spanning coordinates,
  but their start must remain within the real sequence coordinate range.
- Multipart CDS median lengths in comparative reports now use the complete
  joined biological feature rather than the first GFF3 segment.
- NCBI assembly accessions prefixed with `NCBI_Assembly:` and taxonomy URLs using
  `wwwtax.cgi?id=` are normalized for report metadata and links.
- Table-25 annotations no longer generate false internal-stop warnings or
  incorrect proteins when no manual CLI option is supplied.

## [0.5.0]

### Added

- `annostat compare` for normalized, QC-aware comparison of two or more labelled
  FASTA/GFF3 annotation datasets.
- Dataset metrics and pairwise TSV tables containing scalar deltas,
  Jensen-Shannon COG/start-profile distances, and exact gene-symbol/COG-ID
  Jaccard overlap.
- A self-contained comparative HTML report with SHA-256 input provenance,
  interpretation warnings, and explicit scientific limitations.
- Two focused comparison figures: a normalized annotation overview and an
  adaptive two-genome COG difference chart or multi-genome heatmap.
- Optional NCBI connectivity through `annostat fetch` and repeatable
  `annostat compare --reference`, using the official NCBI Datasets CLI.
- Versioned GCF/GCA accession validation and path-safe extraction of downloaded
  NCBI data packages.

### Changed

- Updated the package version to 0.5.0.
- Expanded CLI help and README documentation for local and accession-based
  comparative workflows.
- Dataset labels are taxonomically neutral; local GFF3 and NCBI assembly
  metadata now identify organisms and same-species or different-species pairs.
- Simplified the comparative HTML report, moved detailed reproducibility data
  into a collapsed section and JSON, and corrected wide-table/figure layout.
- External NCBI assemblies are now presented as first-class comparison
  references rather than only as standalone downloads.

### Fixed

- Missing COG annotations from sources such as current NCBI RefSeq GFF3
  packages are reported as unavailable rather than as zero coverage.
- COG overlap, distance, and comparison plots are omitted whenever an involved
  dataset lacks COG data, preventing misleading comparisons against zero.

### Scientific scope

- Gene-symbol overlap is explicitly reported as annotation-label similarity,
  not orthology or core/accessory genome inference.
- Annostat does not implement approximate ANI, phylogeny, or homolog clustering;
  those analyses remain delegated to specialized tools.

## [0.4.0]

### Added

- A consolidated `tables/annotation_issues.csv` containing conservative
  annotation-quality findings with severity, coordinates, related features, and
  human-readable details.
- Detection of overlapping and fully contained CDS pairs, explicitly marked
  pseudogenes, partial features, adjacent duplicate annotations, non-triplet
  CDS lengths, internal stop codons, and ambiguous coding bases.
- Structural-RNA completeness checks for 5S, 16S, and 23S rRNAs and tRNAs for
  the 20 standard amino acids.
- Genome GC percentage, non-duplicated coding density, CDS density, and
  severity-grouped QC counts in `summary.json`, the CLI, and the HTML report.
- Optional filtered CDS exports through `--min-cds-length`,
  `--max-cds-length`, `--require-cog`, and `--exclude-hypothetical`.

### Changed

- Filtered records are written separately under `filtered/`; the complete
  assignment-required analysis and outputs always remain unchanged.
- The HTML report now includes annotation-quality findings and documents active
  filter criteria without adding another default plot.
- Updated the package version to 0.4.0.

## [0.3.0]

### Added

- A self-contained offline `report.html` containing the main annotation metrics,
  provenance, performance information, codon summary, and embedded SVG figures.
- `--profile` for peak Python-memory measurement and per-stage terminal timings.
- Structured `tables/`, `sequences/`, and `plots/` output directories.
- Mean and median markers in the CDS-length distribution.
- Counts and percentages in the COG and start-codon charts.
- The five most-used codons in `summary.json` and the HTML report.

### Changed

- CDS extraction, translation, codon accumulation, and FASTA export now operate
  as a streaming pipeline.
- Translation and codon counting share one codon traversal.
- FASTA records are written in buffered blocks rather than one line per write.
- Feature and COG statistics are calculated in a single pass.
- Start codons are grouped as ATG, GTG, TTG, and Other in the visualization while
  the complete raw counts remain available in `start_codons.csv`.
- Updated the package version to 0.3.0.

### Removed

- The default 64-codon heatmap. Codon usage remains fully available in the
  assignment-required `codon_usage.csv` percentage table.

### Performance

- The supplied `GCF_000007145.1` dataset averaged 0.480 seconds versus 0.562
  seconds for version 0.2.0 in the same local benchmark, a 14.6% improvement
  while also generating the new HTML report.

### Compatibility

- All six table and FASTA outputs shared with version 0.2.0 remain byte-for-byte
  identical for both supplied datasets.

## [0.2.0]

### Added

- `--version` for reporting the installed annostat version.
- `--quiet` for scripts and automated workflows that do not need console output.
- Five-stage progress reporting for parsing, extraction, analysis, export, and plotting.
- A structured terminal summary showing genome size, feature counts, annotation
  percentages, standard start-codon usage, output location, and runtime.
- Version and input-file provenance in `summary.json`.
- A start-codon usage chart.
- A 64-codon usage heatmap grouped by codon position.
- Full descriptions for COG functional-category labels.
- Accessible titles, descriptions, roles, and data tooltips in generated SVG files.
- Regression tests for version output, quiet mode, progress reporting, summaries,
  and SVG validity.

### Changed

- Redesigned the COG-category chart with descriptive labels, gridlines, and a
  consistent scientific-report theme.
- Replaced the CDS-length bar representation with a true vertical histogram.
- Expanded CLI help with stable command naming, clearer metavariables, defaults,
  examples, and output descriptions.
- Expanded the README with a complete example command and representative output.
- Increased the generated visualization set from two charts to four.

### Compatibility

- Core summaries and all six scientific table/FASTA outputs remain identical to
  version 0.1.0 for both supplied reference datasets.
- The additional reporting and visualizations introduce no measurable runtime
  regression in the project benchmark.

## [0.1.0]

### Added

- Modular GFF3 and multi-record FASTA parsers.
- Structured feature and CDS sequence models.
- Counts for CDS, RNA types, feature types, hypothetical proteins, gene
  annotations, and COG-annotated CDS.
- Individual handling of multi-letter COG categories such as `COG:OE`.
- Strand-aware CDS extraction using 1-based inclusive GFF3 coordinates.
- Circular chromosome and plasmid origin-crossing sequence extraction.
- Bacterial genetic-code translation with alternative start-codon handling.
- Nucleotide and amino-acid multi-FASTA exports.
- CSV or TSV feature overviews with empty values preserved.
- Codon-usage percentages, start-codon counts, and COG-category tables.
- COG-category and CDS-length SVG visualizations.
- An `argparse` command-line interface and installable `annostat` entry point.
- Unit and end-to-end tests covering parsing, coordinates, translation, analysis,
  circular sequences, direct CLI execution, and generated outputs.

### Fixed

- Invalid GFF3 fields now produce contextual validation errors.
- Empty FASTA headers, empty records, duplicate identifiers, and sequence data
  before a header are rejected with clear errors.
- Direct execution through `python3 annostat/cli.py` resolves package imports
  correctly.
