# Roadmap — agreed 2026-12-03

Technical plan for Annostat after 1.4.0. It is based on a review of literature,
community threads and comparable tools (2026-12-03), summarized in §1. Every
milestone states the problem with its evidence, a design, how it is validated, when
it is done, and its risks. Coordinates are 1-based inclusive throughout.

## 1. Positioning and evidence

**Positioning (agreed 2026-11-20): bacteria first.**
- **Core question:** a protein-aware answer to "what changed between two annotations
  of the same genome?" (re-annotation, tool change, version change).
- **Method:** CDS models are matched by genomic structure and frame, never by ID or
  name. Each model of each source is assigned one structural outcome. Accepted pairs
  get measured protein consequences (identical, terminal-only, initiation context,
  translation difference, limited). Product and gene-symbol changes are reported among
  identical proteins. NCBI tables 1/3/4/11/25 apply per CDS, with `transl_except`,
  circular and multipart CDSs.
- **Not in scope:**
  - assembly or de novo annotation;
  - comparing different assemblies (LiftoffTools);
  - pangenome correction (Panaroo);
  - completeness scoring (BUSCO, OMArk, PSAURON).

  These tools are cited as complementary.

**Community demand.** From 25 opened GitHub issues and forum threads. Counts are among
the opened threads, not prevalence; Biostars, SEQanswers and Reddit were mostly
unreadable.

| Need (threads) | Examples | Annostat 1.4.0 | Milestone |
|---|---|---|---|
| Why CDS calls or counts differ between tools, versions or runs (~8) | [Prokka #633](https://github.com/tseemann/prokka/issues/633), [#521](https://github.com/tseemann/prokka/issues/521), [Bakta #459](https://github.com/oschwengers/bakta/issues/459), [pyrodigal #42](https://github.com/althonos/pyrodigal/issues/42), [PGAP #25](https://github.com/ncbi/pgap/issues/25) | Yes on identical DNA (per-model outcomes) | M2, M4; rotation in §6 |
| Match genes when IDs change; list genes per category (~8) | [AGAT #435](https://github.com/NBISweden/AGAT/issues/435), [#190](https://github.com/NBISweden/AGAT/issues/190), [gffcompare #73](https://github.com/gpertea/gffcompare/issues/73), [#92](https://github.com/gpertea/gffcompare/issues/92), [Biostars 81787](https://test.biostars.org/p/81787/) | Matching yes; per-model ID list only via relationship rows | M2 |
| Genetic code / translation table (~4) | [Prokka #203](https://github.com/tseemann/prokka/issues/203), [Roary #243](https://github.com/sanger-pathogens/Roary/issues/243), [Bakta #323](https://github.com/oschwengers/bakta/issues/323) | Yes (per-CDS tables; mismatch hint in 1.4.0) | M5 (`/transl_table` from GenBank) |
| Start-codon or boundary differences (~3) | [Bakta #460](https://github.com/oschwengers/bakta/issues/460), pyrodigal #42 | Yes (start/stop changed, initiation context) | M6 (start accuracy) |
| Symbol or "hypothetical" coverage differences | [Bakta #448](https://github.com/oschwengers/bakta/issues/448), [#459](https://github.com/oschwengers/bakta/issues/459), PGAP #25 | Yes (product-status matrix) | M4 (examples) |
| Inputs that tools fail to parse (~3) | [Panaroo #177](https://github.com/gtonkinhill/panaroo/issues/177), [Galaxy 17315](https://help.galaxyproject.org/t/gffcompare-problem-producing-a-combined-gtf/17315), [funannotate #1067](https://github.com/nextgenusfs/funannotate/issues/1067) | GFF3 + FASTA only | M5 |

**Literature.**
- **Count-only comparisons.** Annotator comparisons publish CDS counts only. *E. coli*
  O26:H11 gives DFAST 5,740, Prokka 5,759 and RefSeq/PGAP 6,243
  ([PMC5860143](https://pmc.ncbi.nlm.nih.gov/articles/PMC5860143)).
- **Start sites are the weak point.** Gene finders agree with proteomic and
  conservation evidence at 88–95% and are biased upstream (AssessORF,
  [doi:10.1093/bioinformatics/btz714](https://doi.org/10.1093/bioinformatics/btz714)).
  Experimental start evidence covers about 22% of *E. coli* genes.
- **Gene-finder benchmarks** score 3′ ends and starts separately (Prodigal, Hyatt et al.
  2010, [doi:10.1186/1471-2105-11-119](https://doi.org/10.1186/1471-2105-11-119)).
- **Release-to-release tracking for eukaryotes** uses nucleotide-overlap edit distance
  (AED, Eilbeck et al. 2009,
  [doi:10.1186/1471-2105-10-67](https://doi.org/10.1186/1471-2105-10-67)).

**Comparable tools** (documentation and GitHub, 2026-12-03):
- **gffcompare** (v0.12.10): transcript intron chains, with CDS chains checked only by
  `--cds-match` for `=`/`~` codes (PR #91, 2024).
- **AGAT** `agat_sp_compare_two_annotations.pl` (v1.7.0): gene overlap, with named
  1:1, 1:n, n:1 and n:m case files.
- **Mikado compare:** transcript precision, recall and F1.
- **ORFcompare** (ORFanage 1.2.0): in-frame and out-of-frame CDS bases per transcript
  pair.
- **LiftoffTools:** variant effects across two assemblies.

None of these documents protein consequences together with per-CDS NCBI tables and
circular or multipart CDSs. That is "not documented", not proven absent. No tool named
"CDScompare" exists.

## 2. Principles

- **Same-DNA contract.** Gene-level comparison requires identical sequences and IDs
  (checked by hash). Matching never uses names, locus tags or products. Disagreement
  is reported, not judged as error. A designated reference (M6) measures agreement,
  not correctness.
- **Versioned outputs.** Each new field, table or QC rule bumps the analysis,
  comparison or gene schema, or the calculation policy, once per release, with a
  CHANGELOG entry.
- **Measured claims only.** Comparisons with other tools state inputs, hashes,
  versions, exact commands and environment. No speed claim from
  single runs: use the median of at least 3.
- **Every feature PR runs a public audit** and reports PASS/FAIL counts from the
  script's lines. The independent oracle
  (`examples/annotation_panel_oracle.py`) imports no Annostat code and is extended
  for each new output.

## 3. Done (history)

| Release | Content |
|---|---|
| 1.0–1.2 | Validation, analysis, aggregate and gene-level comparison, offline reports, five-assembly public panel |
| 1.3.0 (2026-11-20) | Per-CDS NCBI tables 1/3/4/11/25, spliced fungal models, per-model outcomes, outcome-based report |
| 1.4.0 (2026-12-03) | Circular same-ends outcome fix, genetic-code mismatch hint (analysis schema 1.4, policy `annotation-metrics-1.7`), current-version audit: 8 assemblies, 18 pairs, 77,336 published proteins checked |

## 4. Milestones

Effort: S ≈ 1 day, M ≈ 2–4 days, L ≈ a week or more, excluding review time.

### M1 Audit deposit and citation — labels `validation`, `release`, `documentation`; later (deferred 2026-12-03); S–M

**Problem.** The current-version audit pins Bakta 1.12.2 outputs by hash, but they
exist only locally. Bakta Web deletes the jobs 30 days after submission
(submitted 2026-11-20 to 2026-11-22, so deleted about 2026-12-20 to 2026-12-22), and a
rerun may not reproduce the same bytes. Others cannot
reproduce the audit, and Annostat has no DOI to cite.

**Design.**
- **Deposit.** A Zenodo dataset record with one archive per assembly holding
  `bakta.{fna,gff3,gbff,faa,json}`. The JSON records the Bakta and database versions
  and the run time. Add a README with the Bakta Web configuration (genus, species,
  strain, table, complete flag; no job secrets), the source RefSeq accessions and a
  SHA-256 manifest.
  - License: CC BY 4.0, after checking that the Bakta database sources allow
    redistribution of the derived annotations.
  - Size: estimated from the files before upload.
  - The maintainer uploads from their account.
- **Manifest.** `annotation-audit-2026-11-manifest.json` gains `downloads` entries
  (URL, bytes, SHA-256) for the deposit archives. A per-tool archive field generalizes
  `archive_tool`, so the preparer extracts Bakta 1.12.2 like Bakta 1.1 and
  `--supplied` becomes optional. Frozen hashes stay unchanged.
- **Software DOI.** Enable Zenodo's GitHub integration (maintainer action) so each release
  gets a version DOI; add the concept DOI badge to the README.
- **`CITATION.cff`** (cff-version 1.2.0): title, author (with ORCID if the author chooses), version,
  date-released, DOI, repository-code, license MIT. Validate with `cffconvert`.

**Validation.** A fresh `prepare_annotation_panel.py` run downloading from Zenodo
reproduces every pinned hash. The full current-version audit then passes all 8
assemblies and 18 pairs.

**Done when** the manifest and README cite the DOIs, the download-based prepare and
audit pass, and GitHub shows "Cite this repository".

**Risks.** Redistribution terms for the annotation content; Zenodo record metadata
cannot be fully changed after publication.

### M2 Per-model outcome table — labels `enhancement`, `output-format`; 1.5.0; S

**Problem.** Users ask for "the gene IDs in each category" (AGAT #435; gffcompare
#73/#92). Annostat assigns every model one outcome (`model_outcomes` counts), but the
IDs are only recoverable from relationship rows, where one model can appear in
several rows.

**Design.**
- New `tables/gene_models.tsv` with one row per CDS model per source:
  - `source`, `id`, `seqid`, `strand`, `start`, `end`, `segments` (biological order);
  - `outcome` (the 10 labels), the partner ID(s) of the row that defined the outcome,
    and `relationship`;
  - `protein_consequence` (accepted pairs only), `protein_length_aa`, `product`,
    `gene` and `product_status`.
- The outcome rule is the existing `row_outcome` ranking, so counts equal
  `model_outcomes.counts`.
- HTML Table 1 rows link to a filtered view. The text summary names the file. Gene
  schema becomes 1.8 (a new table); JSON is unchanged.

**Validation.**
- Unit tests: row count equals the CDS models of each source, and counts per outcome
  equal `model_outcomes`.
- Oracle: rebuilds the table from its own graph (`expected_outcomes`) and compares row
  by row, including partner IDs.
- Real data: current-version audit.

**Done when** the oracle check passes on the 18 audit pairs and 27 frozen pairs in both
directions.

### M3 Measured comparison with other tools — labels `validation`, `documentation`; 1.5.0; M

**Problem.** Reviewers and users ask "why not gffcompare or AGAT?". Today the answer is
based on documentation, not measurement.

**Design.**
- **Inputs:** the 18 current-audit pairs and 27 frozen-panel pairs.
- **Tools** (Bioconda availability and exact options checked at run time;
  environment size disclosed before installing):
  - gffcompare 0.12.10;
  - AGAT 1.7.0 `agat_sp_compare_two_annotations.pl`;
  - ORFanage 1.2.0 `orfcompare`.
- **Conversion.** Prokaryotic GFF3 has gene→CDS without transcripts, so each CDS model
  becomes one transcript whose exons are its CDS segments, plus CDS lines, written in
  GTF.
  - The conversion script is part of the record, and its choices are documented
    (origin-spanning CDSs, multipart CDSs, pseudogenes).
  - Run gffcompare with and without `--cds-match`, and with `--strict-match -e 0`
    (gffcompare #92 asks exactly this).
- **Measurements.**
  - A contingency table of Annostat per-model outcome against gffcompare class code
    (`.tmap`), and against AGAT case category (1⇒1, 1⇒0, 0⇒1, 1⇒n, n⇒1, n⇒m).
  - The ORFcompare in-frame/out-of-frame base fractions for Annostat
    `frame_disagreement` and start/stop-changed pairs.
  - Concrete loci where the tools differ, with genomic coordinates and proteins.
  - Runtime and peak memory (median of 3, same machine).
- **Output.** `docs/tool-comparison.md` with versions, commands, hashes and counts, plus
  a README section "Annostat and other tools" stating only measured differences.

**Validation.** Counts are recomputed from raw tool outputs by a script that is
recorded, not committed unless the maintainer asks. Any Annostat discrepancy found is filed as a
`bug`, one issue at a time.

**Done when** the document covers all three tools on all 45 pairs and each README
statement points to a measured table.

**Risks.**
- The conversion to transcripts can bias gffcompare and AGAT. Mitigation: report the
  conversion and test one alternative (gffread-produced GTF).
- AGAT runtime on the 13 Mb *Sorangium* genome.

### M4 Worked examples: "Why did my gene count change?" — label `documentation`; 1.5.0; S–M

**Problem.** The most common question (§1) has no worked answer in Annostat's
documentation. The measured audit findings are hidden in `docs/annotation-panel-testing.md`.

**Design.** `docs/examples/` pages, each built from public data with `annostat fetch`
plus the M1 deposit. Each page gives exact commands, an expected terminal excerpt and
the interpretation:

1. **Same genome, two tools.** *B. subtilis* GCF_000009045.1: RefSeq vs Bakta 1.12.2,
   and Prokka 1.14.6 (HOMD 11.02) vs Bakta 1.12.2.
   - The per-model outcomes partition each source's CDS models, so the count difference
     decomposes exactly: (models without an overlapping call in B − in A), plus the
     difference in non-unique and ambiguous structures.
2. **Same tool, new version.** Bakta 1.1 vs 1.12.2:
   - identical structures and proteins for every accepted pair;
   - 1,040–5,798 identical proteins per genome with different product text;
   - the case- and punctuation-only share shown separately.
3. **Wrong genetic code.** *M. genitalium* GCF_040556925.1 Bakta output with and
   without `--genetic-code 4`: 372/522 proteins with internal TGA stops, and the
   1.4.0 hint.
4. **Draft assembly.** *E. mexicanum* GCF_025234795.1 (135 contigs): partial CDSs at
   contig edges, and NCBI's translated incomplete final codon against Annostat's
   exclusion of incomplete codons.

**Validation.** Each page's numbers are regenerated by its commands and checked against
the audit records and hashes before merge.

**Done when** the four pages are linked from the README, and a fresh environment
reproduces every number shown.

**Inputs without M1.** RefSeq (`annostat fetch`), Bakta 1.1 (Zenodo record 5253552)
and Prokka 1.14.6 (HOMD 11.02) are public downloads. Bakta 1.12.2 outputs are not yet
deposited, so pages 2 and 3 give the Bakta Web/CLI configuration and the pinned hashes;
a rerun that does not reproduce those hashes is reported, not silently accepted.

### M5 GenBank input — labels `enhancement`, `output-format`; 1.5.0; M–L

**Problem.**
- Prokka (`.gbk`), Bakta (`.gbff`) and NCBI (`_genomic.gbff`) ship GenBank. Users
  currently need FASTA + GFF3 with matching IDs, a step the community reports as
  error-prone (§1).
- GenBank also carries `/transl_table` per CDS. Bakta's GFF3 does not, which caused the
  silent table-11 mistranslation of *Mycoplasma* annotations (1.4.0 hint).

**Design.**
- **CLI** (extend existing commands rather than adding new ones):
  - `validate` and `analyze` gain `--genbank FILE`, mutually exclusive with `-f/-g`;
  - `compare` gains `--genbank-genome LABEL FILE`, repeatable and mixable with
    `--genome LABEL FASTA GFF3`.

  Final names are agreed in the issue.
- **Parser** (`parsers.py`, Biopython `SeqIO.parse(..., "genbank")`, streamed per
  record):
  - **Sequences:** `record.id` (ACCESSION.VERSION, or the LOCUS name when absent:
    Prokka) → sequence. A record without sequence (CONTIG/WGS master) is a validation
    error.
  - **Topology:** LOCUS `circular` → synthetic `region` feature with
    `Is_circular=true`, so the existing circular logic applies.
  - **Features → `Feature`:**
    - `CDS`, `gene`, `rRNA`, `tRNA`, `tmRNA`, `ncRNA`, `misc_RNA`, `repeat_region`.
    - IDs: CDS `ID` = `locus_tag`, else `protein_id`, else a deterministic
      `cds:<seqid>:<start>-<end><strand>`.
    - `CompoundLocation` parts become segments in biological order. `join()` across the
      origin maps onto the existing origin-spanning representation.
    - `codon_start` − 1 → phase of the 5′ segment.
    - Fuzzy `<`/`>` positions → 5′/3′ partial (`start_range`/`end_range` semantics, as
      for GFF3).
    - Qualifiers → attributes: `product`, `gene`, `db_xref`→`Dbxref`, `pseudo`,
      `pseudogene`, `transl_table`, `transl_except`, `exception`, `note`.
  - **Provenance:** the input hash covers the GenBank file; `input_files` records it
    with `format: genbank`.
- **Schemas.** Analysis and comparison schema bump for `input_format`. Scientific
  outputs are otherwise identical by construction.

**Validation.**
- **Unit tests:** both strands, multipart and origin-spanning `join`, fuzzy ends,
  `codon_start` 2/3, `transl_except`, pseudogenes, LOCUS-only names, missing sequence.
- **Equivalence on real data:** for every current-audit annotation with GenBank (RefSeq
  `.gbff`, Bakta 1.1 and 1.12.2 `.gbff`) and frozen-panel Prokka `.gbk`:
  - `analyze` and `compare --gene-level` from GenBank equal FASTA + GFF3 on CDS models,
    exported proteins, outcomes, consequences, QC findings and labels;
  - provenance fields and any documented GFF3/GenBank feature-count differences are
    excluded;
  - the oracle runs on the GenBank-derived outputs.
- **Table:** Bakta *M. genitalium* via GenBank yields table 4 with no hint.

**Done when** all audit annotations pass the equivalence check, and the analysis of
Bakta *M. genitalium* from GenBank reproduces Bakta's 522 proteins.

**Risks.**
- GenBank dialects (Prokka LOCUS truncation, missing ACCESSION).
- Features without `locus_tag`.
- Memory on large `.gbff`: stream records and keep only sequence and features.

### M6 Reference mode: agreement metrics and start accuracy — labels `enhancement`, `output-format`, `validation`; 1.6.0; M

**Problem.**
- Users benchmarking annotators want sensitivity and precision against a chosen
  reference (AGAT #190, Mikado/gffcompare metrics).
- The prokaryote literature scores 3′ ends and starts separately (Prodigal 2010) and
  reports an upstream start bias (AssessORF).
- Annostat has all the relationships but no reference-oriented summary.

**Design.**
- **CLI.** `compare --gene-level --truth LABEL` (not `--reference`, which already names
  an NCBI accession option) designates one of the two inputs. Without it, nothing
  changes.
- **Metrics** for the designated reference R and query Q, with denominators stated in
  every output:
  - **Exact CDS structure:** Sn = R models in accepted exact pairs / R models;
    Pr = same / Q models.
  - **3′-end agreement:**
    - Sn₃′ = R models with a same-strand, same-frame counterpart sharing the stop codon
      position / R models; Pr₃′ is the same over Q.
    - Sources are accepted exact and start-shift pairs, plus unaccepted rows with the
      same stop.
    - Models in ambiguous groups count once.
  - **Start accuracy among 3′-matched pairs:** the fraction with identical start, plus
    the signed start offset distribution in codons (negative = query upstream).
  - **Protein level:** R models with an identical protein in Q / R models.
  - **Strata:** complete versus partial (contig-edge or explicit partial) CDSs, and
    pseudogenes, reported separately and not mixed into the main denominators.
- **Outputs.** JSON `agreement` block, TSV `tables/gene_agreement.tsv`, an HTML panel
  and text lines. Gene schema bump.
- **Wording.** "Agreement with <label>", never "accuracy", unless an external evidence
  set is supplied (later, §6).

**Validation.**
- The oracle recomputes every metric from its own graph and paths.
- Synthetic tests: both strands, circular, multipart, an upstream and a downstream
  start shift, and a frame disagreement with the same stop codon.
- On the audit, RefSeq is the truth for 8 assemblies against Bakta 1.12.2. Start
  offsets are cross-checked against the existing `start_delta_bp`.

**Done when** the oracle check passes on all audit pairs in both truth directions.

### M7 Split and fusion classes — labels `enhancement`, `output-format`; 1.6.0; M

**Problem.** AGAT users rely on named 1:n and n:1 cases. Merged and fragmented genes are
a known class of annotation differences (GeneValidator flags merged genes; Panaroo
corrects fragmented genes). Annostat reports such loci only as "ambiguous" groups.

**Design.** Within each connected component of the frame-compatible overlap graph
(the existing locus groups):
- **`split`:** one A model and n ≥ 2 B models. Each B is frame-compatible with A, the B
  models do not overlap each other, they are ordered along A's coding path, and their
  union covers ≥ 90% of A's coding positions (threshold agreed in the issue).
- **`fusion`:** the mirror case.
- **`complex`:** any other n:m component. 1:1 non-accepted components keep their
  existing outcomes.
- Export `locus_class` in `gene_loci` JSON and `gene_models.tsv` (M2), add an HTML
  locus label and a gene schema bump. Per-model outcomes are unchanged; the class is a
  locus-level annotation.

**Validation.**
- The oracle classifies components from its own paths.
- Synthetic cases: split on both strands, across the circular origin, partial cover
  below the threshold, a mixed-frame component.
- Real data: counts per class on the audit pairs, with five loci of each class
  inspected and listed in the PR.

**Done when** the oracle agrees on all audit pairs and the inspected loci are recorded.

### M8 Integration — label `integration`; after 1.6.0; M per target

- **Galaxy tool wrapper.** Annostat is on Bioconda. Bakta and Prokka are already used
  in Galaxy, so `analyze` and `compare --gene-level` fit annotation workflows there.
- **nf-core module** `annostat/compare`.
- **MultiQC:** consider a module reading the analysis JSON (schema 1.4+) for QC counts
  and table counts.

Each submission's text is approved by the maintainer first. **Done when** accepted
upstream.

### M9 Publication — label `documentation`; after 1.6.0; L

Application note (Bioinformatics or Microbial Genomics; JOSS if its current contributor
rules allow a single-author project).

- **Statement of need:** protein-aware comparison of bacterial annotations of the same
  assembly.
- **Evidence:** M3 (tools), M4 (examples), M6 (agreement and starts) and the public
  audits.

**Done when** submitted.

## 5. Release plan (proposed)

- **1.5.0:** M2, M3, M4, M5 (evidence and easier input). One schema bump per
  affected schema. M1 (Zenodo deposit and citation) is deferred.
- **1.6.0:** M6, M7 (benchmarking users).
- **Then:** M8, and M9 after 1.6.0.

Each release has a tracking issue with checkboxes, and each milestone an issue in the
pmdshodh format: Problem, Proposal, Done when. Issues are opened only for the next
release's milestones; the following release's issues are opened after it is released.

## 6. Later, or needing a scope decision

- **Rotated circular genomes** (Prokka #633): identical circular DNA with a different
  origin.
  - Approach: detect offset k with `B == A[k:] + A[:k]` (seed search in A+A), map B
    coordinates with `((pos − 1 + k) mod L) + 1`, reuse the origin-spanning CDS logic,
    and report k in provenance.
  - This changes the "identical sequences" contract, so it needs an agreed scope change first.
- **External start evidence** for M6: experimentally verified starts (N-terminal
  proteomics; for example *E. coli*, about 22% of genes) as an optional evidence set,
  labelled partial.
- **Fungal audit tier:** needs a second public annotation of a RefSeq fungus on
  identical DNA (none found yet).
- **Table 25 audit case:** no public pair chosen yet.

## 7. Open items carried forward

- Bioconda 1.4.0: the bot's recipe update is not yet merged; check the channel before
  claiming availability.
- M1 deferred (2026-12-03). The Bakta Web jobs are deleted about 2026-12-20 to
  2026-12-22; the outputs stay pinned by hash in the local audit records.
