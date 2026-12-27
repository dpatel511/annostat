# Gene-level CDS comparison

Use the existing comparison command with `--gene-level` to review changes
between annotation pipelines or annotation versions on the same genome:

```bash
annostat compare --gene-level \
  --genome A genome.fna annotation-a.gff3 \
  --genome B genome.fna annotation-b.gff3 \
  -o comparison
```

This mode requires exactly two annotations, identical FASTA sequence IDs and
bases, and explicit `+`/`-` CDS strands. FASTA descriptions, wrapping, record
order, and letter case may differ. Both GFF3 files must use the same unchanged
assembly coordinates; supplying a FASTA does not prove a GFF3 file's original
assembly. Rotated circular genomes and changed assemblies require coordinate
reconciliation before comparison.

Either annotation can instead be a GenBank file (`--genbank-genome A
annotation-a.gbff`); its record IDs (`ACCESSION.VERSION`, else LOCUS name) and
sequences must then match the other input in the same way. Inputs keep their
command-line order across `--genome` and `--genbank-genome`.

The normal outputs remain available. `tables/gene_comparisons.tsv`,
`comparison.json`, and a new section in `comparison.html` additionally report
exact CDS models, unique start/stop alternatives, frame disagreements, other
overlap candidates, ambiguous relationships, unmatched calls, annotation
attribute changes, and translated-protein consequences. CDS sequences are
processed once per annotation; coordinates, metadata, hashes, and translated
proteins are retained for matching and consequence calculations, not CDS DNA.

All reported coordinates are **1-based inclusive**. Multipart CDSs count once,
and circular-origin blocks retain their biological order. Positive boundary
deltas point downstream in the CDS strand direction; circular deltas are only
reported for exact matches, supported boundary alternatives and overlaps that share
both biological ends (0 bp). Names and locus
tags do not establish correspondence. A counterpart must overlap on the same
sequence and strand. Exact models anchor matching, followed by unique,
frame-compatible boundary alternatives. Other overlaps remain candidates or
ambiguous relationships; many-to-one relationships are not automatically
declared split/merge events. RNA features and gene-only pseudogene records are
outside the CDS matching scope; unambiguous parent-gene attributes are retained.

Exact structural agreement is `2 * E / (N_A + N_B)`, where `N_A` and `N_B` count
biological CDS models and `E` sums the shared multiplicity of each exact
structure (ordered coding blocks and phase). Duplicate models can therefore
agree structurally while their ID correspondence remains ambiguous. Empty CDS
sets have unavailable agreement, not 100%. Status/relationship counts count
table rows, not distinct genes. Unmatched calls do not demonstrate biological
absence, and changed descriptions do not establish conflicting functions.
The HTML contains every relationship in a searchable, sortable, paginated table,
with protein-evidence and structural filters. Selecting a row opens the two
source models, an editable/downloadable locus SVG, changed residues, and a
protein-alignment window centered on the first difference. Full alignments are
expandable. DataTables 3.1.4 is bundled under its MIT license; the self-contained
HTML makes no CDN requests. JavaScript is needed for the table; TSV, JSON, and
text outputs remain usable without it.

`comparison.txt` provides a concise interpretation summary and up to three
examples per review group: terminal boundary differences, translation context,
limited protein evidence, and unresolved correspondence. Measured absolute length
changes are largest first within each group; unavailable lengths follow. This is
not a functional-impact ranking. The HTML opens with the main findings, per-source
pairing coverage, and separate protein/structural breakdowns. Percentages name
their denominators; all-model structural agreement includes its formula.
Protein-length direction, median absolute change, and signed range summarize
interpretable differences only, excluding limited and unresolved evidence.
Each protein category links directly to its evidence rows. Gene details separate
the interpretation, boundary measurements, locus diagram, and alignment, with
full source context expandable. Experimental support is not assessed.
`plots/gene_consequences.svg` counts protein consequences among accepted pairs
only. Re-running without `--gene-level` removes the gene-specific text, plot and
relationship/context tables, and returns to the aggregate report.

Protein evidence has five categories: `identical`, `terminal_only`,
`initiator_recoding`, `translation_difference`, and `limited`. Unaccepted
correspondence is `unresolved` and excluded from protein-consequence counts.
Accepted pairs use **ordered genomic codon coordinates**, preserving initial
phase, strand, multipart order, and circular-origin wrapping. No protein-score
optimization is used to move residues away from known genomic correspondence.
An alternative start codon can translate as M at initiation but as V/L/I within
the longer CDS; this is reported explicitly as initiation context, not an
internal DNA mutation. Different tables/exceptions can change the predicted
translation even when the CDS coordinates are identical.

Identity is identical residues divided by **all alignment columns, including
gaps**; substitutions count non-gap mismatches, and `gap_aa` counts columns
containing a gap. Length/terminal deltas are **B minus A** in amino acids.
Empty translations, unknown/internal-stop residues, and missing, repeated, or
unordered codon correspondence receive limited evidence, not fabricated zero
differences. Known codon mappings do not need quadratic dynamic programming or
its resource cutoff. Terminal-only classification requires a compatible changed
CDS boundary: terminal stop reassignment at unchanged coordinates is a translation
context difference. These calculations do not predict functional effects, select
a correct annotation, or provide statistical tests.

## Read the evidence

For a runnable WSL demonstration, verified real-data examples, and an explanation
of what to show, see the [gene-level walkthrough](gene-level-demo.md).

Start with `comparison.html`. Its summary assigns every CDS model of each
source to exactly one outcome, by its most similar relationship row: paired
(unchanged structure, start changed, stop changed) or not paired (identical
structure that is not unique, start/stop alternative that is not unique, same
start and stop with different internal structure, other partial overlap, frame
disagreement, overlap only with already paired models, no overlapping call).
A model has no overlapping call (`no_overlap`) only if no CDS of the other source
shares a base with it on the same strand. `overlaps_paired` marks a model that does
overlap, but only models already in an accepted pair with another model; its row
keeps the status `unmatched` and lists them in `overlaps_paired_ids` and
`overlaps_paired_relationships`. An unpaired model that also overlaps another
unpaired model is classified by that relationship, not by the paired one.
Per-source counts sum to that source's CDS models and are exported as `gene_level_comparison.model_outcomes` (gene schema
1.8) and in `comparison.txt`; relationship-row counts appear only in Methods,
because one model can occupy several rows. Models without an overlapping call
are profiled (median protein length, explicit-hypothetical share) against
paired models of the same source. These outcomes describe structure only and
do not establish gene gain or loss. `tables/gene_models.tsv` (gene schema 1.8)
lists every CDS model once per source (A rows, then B, each sorted by sequence ID,
start and ID) with its outcome, the IDs and relationships of all counterparts
whose rows give that outcome, or for `overlaps_paired` all overlapped paired models
(sorted by ID, `;`-separated, blank without an overlapping call), the protein
consequence for accepted pairs only, and its own protein length, product, gene and product status. `start` and `end` follow GFF3:
1-based inclusive with `start` <= `end` on both strands, the lowest and highest
covered positions. A model crossing the origin of a circular sequence of length
L uses the GFF3 circular convention: `start` is its first position before the
origin and `end` is L plus its last position after the origin (298..315 for
`298-300;1-15` on a 300 bp sequence, on either strand). `segments` keeps
biological order. Then filter and inspect
individual relationships. Aggregate profiles are secondary. Use
`comparison.txt` for a short summary and `tables/gene_comparisons.tsv` for all
side-by-side evidence:

| Finding | Useful follow-up | Interpretation limit |
|---|---|---|
| Exact structure and identical translated protein | Identify unchanged CDS models | Agreement is not independent evidence of correctness |
| `start_shift` or `stop_shift` | Inspect the boundary and protein-length difference | Neither annotation is automatically preferred |
| `frame_disagreement` | Inspect phase, coordinates, and source exception annotations | Not proof of a biological frameshift |
| Identical protein with a changed product description | Separate label changes from protein-sequence changes | Different descriptions do not prove different functions |
| `unmatched`, `candidate`, or `ambiguous` correspondence | Reconcile calls using the source annotations and external evidence | Not proof of gene absence or a split/merge event |

The complete table includes:

| Column(s) | Meaning |
|---|---|
| `dataset_a`, `dataset_b`, `id_a`, `id_b` | Source labels and CDS identifiers |
| `seqid`, `strand`, `segments_a`, `segments_b`, `phase_a`, `phase_b` | Location and coding structure; segment coordinates are 1-based inclusive |
| `cds_length_a`, `cds_length_b`, `protein_length_a`, `protein_length_b` | CDS length in nucleotides and translated-protein length in amino acids |
| `gene_a`, `gene_b`, `product_a`, `product_b`, `dbxref_a`, `dbxref_b` | Side-by-side names, descriptions, and database cross-references when supplied |
| `overlap_bp`, `start_delta_bp`, `stop_delta_bp` | Shared physical bases and strand-aware boundary shifts from A to B |
| `product_status_a`, `product_status_b` | Missing / explicitly hypothetical / other product text; null for no counterpart |
| `protein_identical`, `changed_attributes` | Equality of Annostat-translated protein sequences and the names of differing annotation attributes |
| `start_codon_a`, `start_codon_b`, `genetic_code_a`, `genetic_code_b` | First translated codon and translation table; not proof of initiation |
| `protein_consequence`, `consequence_note` | Descriptive protein category and reason; unresolved correspondence is not a protein comparison |
| `protein_length_delta_aa`, `n_terminal_delta_aa`, `c_terminal_delta_aa` | B minus A in aa; terminal deltas only when measurable, otherwise null |
| `identical_aa`, `substitution_count`, `gap_aa`, `alignment_identity_percent` | Explicit aligned counts and identity including gap columns; null if not assigned |
| `shared_codon_count`, `initiator_mismatch_count`, `internal_mismatch_count` | Shared genomic codons, initiation-specific mismatches, and other codon-mapped mismatches; not DNA mutations |
| `n_terminal_residues_a/b`, `c_terminal_residues_a/b` | Extra terminal residues in the indicated predicted protein; their cause is distinguished by the consequence category |
| `alignment_method`, `alignment_ambiguous`, `alignment_a`, `alignment_b` | Method and aligned sequences for changed, resolvable pairs; unchanged sequences are not duplicated |

Gene-level JSON schema **1.5** records these fields, `consequence_counts`,
`unmatched_cds_counts`, and method details. Matching/status rules and existing columns are retained; first-codon context
fields are documented below. In TSV, null values are blank; in JSON they are `null`.
The legacy `protein_identical` field records literal translation equality, even
for strings containing unknown residues; `protein_consequence=limited` prevents
that equality from being presented as reliable residue-level evidence.

Analysis, comparison, and cohort JSON schemas are **1.1**. The
`calculation_policy` marker records the shared normalization/metric policy.
Unambiguous parent-gene attributes are applied consistently before translation,
QC, and counting; explicit CDS attributes take precedence and original input
files are not edited. Feature tables are normalized views, not literal GFF dumps.
Blank gene values are not counted as names. COG-ID overlap is evaluated
independently of letter-category availability. GC with no A/C/G/T bases and
CDS-based percentages/medians with no CDSs are unavailable, not zero. Comparison
TSVs use blank nulls; cohort tables retain their `NA` representation. Cohorts
disclose mixed calculation policies, including legacy inputs; regenerate old
analyses consistently before interpreting cross-policy differences.

Genetic-code selections, pseudogene/partial markers, and translation-exception
attributes are also retained. Missing values are empty in TSV and `null` in JSON;
an unmatched row has no protein-equality result, not a value of `false`.
The JSON data is under `gene_level_comparison`, with CDS counts, exact-model
agreement, status/relationship row counts, and the full relationship list.

The HTML preview does not yet display all these columns or rank findings by
biological importance. Use the TSV or JSON for complete review. Neither the
agreement percentage nor the relationship labels are accuracy estimates,
statistical significance tests, or evidence of gene gain/loss between organisms.


## First codons and amino acids

First codons belong to each model's own coding boundary. Equal DNA triplets are
not necessarily the same genomic occurrence. In the frozen Bacillus example,
RefSeq `yacD` and Bakta `SurA` both begin with TTG, at positions 80802 and 80844
respectively (1-based inclusive). At bases 80844,80845,80846, RefSeq residue 15
is L, while Bakta residue 1 is M under the initiator rule. Both models' own first
amino acid is M. This does not establish a DNA substitution.

| Paired fields (`_a` / `_b`) | Meaning |
|---|---|
| `start_codon` | First complete translated DNA triplet after phase adjustment; not proof of initiation |
| `first_codon_positions` | Three genomic bases in translation order, 1-based; may cross the circular origin |
| `first_amino_acid` | First residue actually present in the predicted protein |
| `start_context` | `initiator`, `incomplete_start`, `translation_exception`, `unrecognized_codon`, or `unavailable` |

Initiation-context notes identify the shared genomic codon and the different
1-based protein positions. Nonzero initial phase or a 5′ partial marker prevents
initiator recoding; an explicit first-codon exception takes precedence. The first
codon labels do not describe every codon in the alignment.

Version 1.1.1 introduced gene schema 1.3 and calculation policy
`annotation-metrics-1.2`. Version 1.1.2 advances them to 1.4 and
`annotation-metrics-1.3` for unapplied-exception evidence.
Analysis/comparison/cohort schemas remain 1.1.

## Unapplied translation exceptions (1.1.2)

`unapplied_transl_except_a/b` are appended TSV/JSON fields containing the source
entries that could not be parsed, assigned a supported amino acid, or mapped to
one complete CDS codon. An empty string means no unapplied entries; null denotes
an absent counterpart. Multipart repeats of the same entry are counted once.
Supported entries are still applied when other entries on that CDS are unsupported.
A supported native terminal TERM annotation is handled even when the stop has
already been trimmed from the protein export.

The analysis QC table reports `unapplied_translation_exception` as a warning.
Accepted pairs involving these CDSs retain genomic correspondence but have
`protein_consequence=limited`, a reason naming the affected side, and null
alignment/length-delta statistics. Source lengths and translated FASTA sequences
remain available as provisional calculations. `protein_identical` still compares
the literal computed strings; true does not mean all exceptions were applied.
HTML/text show the limitation; the complete source entries remain in TSV/JSON.
This is a QC review finding, not a new structural-validation failure threshold.

See [the frozen public-data check](public-data-check.md) for repeatable regression
checks distinct from experimental biological validation.

## Reviewing ambiguous loci (1.2.0)

The HTML table starts in **Differences / needs review**. It includes unaccepted
relationships, structural/protein differences, and changed source attributes
other than Dbxref alone (including gene/product labels and translation context).
A changed label does not prove a changed function. **All relationships** restores
unchanged rows; overview counts and TSV/JSON exports always include all rows.
Category-count buttons switch to All relationships before applying their category,
so identical-protein rows are still inspectable. The visible-row counter describes
current filters, not the denominator of scientific percentages.

The source columns use fixed A/B order. **Accepted pair**, **Candidate pair**,
**Ambiguous correspondence** and **Unmatched call** describe correspondence;
protein-evidence categories remain a separate measurement. Accepted-pair wording
is also used in the text and consequence figure.

For ambiguous correspondence, inspecting one row opens its full **Ambiguous
overlap group**: unresolved links connected through shared CDS IDs on the same
sequence and strand. The display counts distinct CDS models per source separately
from relationship rows, shows every group member on a shared **1-based inclusive**
coordinate axis, and lets the user inspect each candidate link. Two A calls linked
to one B call form one review group, not two independent discoveries. Duplicate
exact structures receive an ID-assignment explanation; ordinary overlaps alone
do not make accepted exact anchors ambiguous.

This is a presentation of existing unresolved links, not a new matching algorithm
or evidence that a gene split, fused, is absent, or has a different function. No
protein consequence is assigned to unaccepted links. The group view does not
change the row-based counters in JSON/TSV. The text summary lists up to three
ambiguous groups by source IDs; the HTML retains all groups and links.

The optional **Show neighbouring CDS calls** control adds overlapping context
and the nearest left/right flanking call from each source. Grey neighbours,
including opposite-strand neighbours, are context only and are not added to the
ambiguity group. Source colours identify A/B, not confidence; outlined arrows
identify the currently inspected link. One lane is used per CDS so coincident
or overlapping calls remain visible. Multipart blocks retain separate coordinates.
For circular-origin models, context expansion is disabled; inspect their blocks
and source segment table rather than inferring a linear flanking region.

These views still require the same unchanged assembly. Matching different strains
or species would require separate sequence-based correspondence and is outside
this reporting change.

## Source context for unresolved CDSs

Annostat 1.2.0 adds a **Source observations** panel when inspecting an
unmatched, candidate or ambiguous locus. This is a separate context layer:
accepted pairs, correspondence rules and protein calculations are unchanged.

The panel checks the **other annotation** for overlapping gene-only records
explicitly marked `pseudo`/`pseudogene`, RNA features (excluding protein-coding
`mRNA` containers), and opposite-strand CDS models. A gene-only pseudogene has no
CDS descendant through `Parent` links; its RNA children do not exclude it.
Multipart records with the same explicit ID count once. The original source
identifiers, source column and decoded attributes remain available. Existing
partial/pseudogene/exception fields describe the selected CDS's own annotation,
including the established parent-inheritance rules.

A CDS touching coordinate 1 or the sequence length also receives sequence-edge
context. Circularity is taken from that CDS's source annotation. Without an
explicit circular declaration, the report says **not declared**; it does not
assume the sequence is linear or that the CDS is truncated.

All intervals are **1-based inclusive**. Overlap is the number of distinct
physical genomic bases shared by the CDS and source feature, on the same
sequence ID. Coverage is `100 × overlap_bp / covered_bp`, with separate CDS and
source-feature denominators. These use interval unions, normalize circular
wrapping and exclude intervening gaps; phase is not trimmed and repeated/slippage
bases are counted once. RNA/pseudogene observations retain either or unspecified
strand; opposite-strand CDS observations require explicit opposing strands.

Gene schema **1.5** adds `source_context` to the gene-level JSON: distinct
unresolved-model counts, methods and observations. Existing relationship rows
and columns are unchanged, as is the calculation policy. Every observation is
also in `tables/gene_context.tsv`, keyed by dataset, sequence ID, CDS strand and
CDS ID. `source_attributes` is a JSON array of decoded original source rows
(start, end, phase and attributes); `feature_segments` is their normalized
physical union, not a proposed coding path. Boundary-only observations have null
feature/overlap measurements (blank in TSV). An empty table retains its header.

The HTML shows all observations for the selected unresolved group and supports
searching source-feature identifiers/attributes. The text summary shows counts
and up to five observations, naming the full exports. Models without a qualifying
observation are explicitly uninformative: no observation does not mean no gene.
A pseudogene/RNA overlap is a source assertion, not a functional classification
or proof of why a call differs. No annotation is chosen, joined or corrected.

Representations follow the [NCBI GFF3 documentation](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).

## Product labels on identical predicted proteins

The gene-level report also separates protein-sequence differences from source
description differences. The **Product labels** table uses only accepted pairs
with `protein_consequence=identical`. Different predicted proteins, limited
translation evidence and unresolved links are excluded.

Rows identify source A and columns identify B. Each product belongs to one of
three descriptive categories:

| Category | Definition |
|---|---|
| Missing product | Absent or blank `product` attribute |
| Explicit hypothetical | Product contains the case-insensitive substring `hypothetical protein` |
| Other product text | Any other nonempty product, including DUF/UPF and uncertain descriptions |

Counts and percentages use **all reliable identical-protein pairs**, including
missing descriptions. The nine cells sum to that denominator; zero-denominator
percentages are unavailable (`null` in JSON, blank in TSV). Nonzero percentages
below 0.1% display as `<0.1%`; exports retain the numeric value. Each nonzero HTML
cell filters the evidence table to its pairs. The Product labels selector clears
its filter; protein-category buttons also clear it.

The report separately counts differences in exported product text after
whitespace normalization, comparing case-sensitively and treating absent/blank
values alike. Gene-symbol provided/missing counts use the same identical-protein
denominator. Unresolved counts identify distinct CDS models in each source,
rather than counting every many-to-many relationship row.

For example, “A has other product text; B is explicitly hypothetical” means the
same predicted protein has different descriptions. It does **not** establish a
newly resolved function or which annotation is correct. A source without product
fields appears as missing, rather than as fully characterized. This is a source
label convention, not a controlled functional-ontology comparison.

These measurements appear in HTML, `comparison.txt`, and
`gene_level_comparison.description_summary` in JSON. The matrix is also exported
as `tables/gene_product_status.tsv`, including both source labels, status
categories, pair counts, denominator and percentage. Relationship TSV/JSON adds
`product_status_a` and `product_status_b`; a missing counterpart has null status,
distinct from an existing CDS with a missing product. The additive gene schema
is **1.6**. Matching, translation calculations and calculation policy are unchanged.
Re-running aggregate comparison removes this gene-specific table.

## Spliced fungal models (table 1)

Gene → mRNA → CDS annotations such as funannotate output are compared with the
same structural rules. Each transcript's repeated CDS ID is one model with
ordered blocks in transcription order; GFF3 phase is checked in that direction.
Alternative isoforms are separate models and are never merged by gene ID. Select
the nuclear standard code with `--genetic-code LABEL 1` when the GFF3 has no
`transl_table`.

Isoforms of one gene can have **identical CDS structure** (for example differing
only in UTRs). Such duplicates cannot be paired uniquely, so they remain
`ambiguous` rows with relationship `exact`, even in a self-comparison;
`exact_model_count` still counts them. Proteins with internal `*` keep their
structural relationship and receive `protein_consequence=limited`. Incomplete
trailing bases are not translated, whereas GenBank `/translation` may include an
unambiguous partial final codon. Matching does not establish orthology between
isoforms or gene versions.

Evidence scope: fungal translations were checked against RefSeq proteins, while
fungal gene-level comparison has so far been tested on constructed models only.
The five-assembly public audit covers bacterial table-11 annotations.
