# Annostat, gffcompare and AGAT on the same annotation pairs

gffcompare and AGAT also compare two annotations of one genome. This page measures
what each tool reports for the same bacterial CDS models, where the results agree and
where they answer different questions. Coordinates are 1-based inclusive.

**In short**

- With exact-end matching (`--strict-match -e 0`), gffcompare's `=` and Annostat's
  `unchanged` are **the same models in all 45 pairs**: every `=` model is `unchanged`, and
  every `unchanged` model is `=`.
- gffcompare's counts of missed and novel exons equal Annostat's `no_overlap` counts for
  both annotations in all 45 pairs.
- With default settings, gffcompare's `=` for a single-exon gene allows different ends.
  About 9% of default `=` calls on current annotations have a different start or stop,
  and most of those change the predicted protein.
- AGAT groups genes by overlap. About one in four of the genes that are identical in both
  annotations is reported inside a group of several genes, because bacterial genes often
  overlap their neighbours.
- **gffcompare is the better choice when only coordinates matter.** It is far faster and
  reports sensitivity and precision, which Annostat does not. Annostat adds the protein
  consequence and an outcome for every model, for two annotations of identical DNA.

## Data, versions and settings

- **Pairs:** the 18 pairs of the
  [current-version audit](../examples/annotation-audit-2026-11-manifest.json) (8
  assemblies; RefSeq, Bakta 1.1, Bakta 1.12.2) and the 27 pairs of the
  [frozen panel](../examples/annotation-panel-manifest.json) (5 assemblies; RefSeq,
  Bakta 1.1, Prokka 1.14.6, Pyrodigal 3.7.1). The manifests give accessions, sources and
  SHA-256 hashes. The two sets share five comparisons, so their totals must not be added.
- **Tools:** gffcompare 0.12.10, gffread 0.12.9 and AGAT 1.7.0 from Bioconda; Annostat's
  development version for 1.5.0 (gene schema 1.8). The Conda environment with gffcompare
  and gffread was a 45 MB download (182 MB installed); the one with AGAT was 350 MB
  (1.7 GB installed).
- **Direction:** annotation A is the reference (`-r`, `--gff1`) and B the query. Tables
  count B models unless stated otherwise.

| Tool | Command |
|---|---|
| gffcompare, default | `gffcompare -r a.gtf -o default b.gtf` |
| gffcompare, exact ends | `gffcompare --strict-match -e 0 -r a.gtf -o strict b.gtf` |
| gffcompare, CDS check | `gffcompare --strict-match -e 0 --cds-match -r a.gtf -o cds b.gtf` |
| AGAT | `agat_sp_compare_two_annotations.pl --gff1 a.gff3 --gff2 b.gff3 -o agat` |
| Annostat | `annostat compare --gene-level --genome A a.fna a.gff3 --genome B b.fna b.gff3 -o out` |

### Conversion

gffcompare and AGAT work with transcripts and exons, which bacterial GFF3 files usually
lack for coding genes. Each CDS model was therefore written as one gene with one transcript
whose exons are the CDS segments, with matching CDS lines and phases (GTF for gffcompare,
GFF3 for AGAT). Strands and coordinates were not changed; special characters in IDs were
percent-encoded. Pseudogenes that have a CDS were kept;
non-coding genes and pseudogenes without a CDS were left out. No CDS model in these pairs
crosses the origin of a circular sequence; the [script](#reproduce-the-tables) stops at
such models.

As a check on this choice, gffread wrote GTF directly from the original files
(`gffread -C -T`). The number of strict `=` calls was the same in all 45 pairs. The
original Bakta GFF3 files needed one change first: gffcompare and gffread stop with "Error
parsing strand (?)" on Bakta's origin-of-replication rows, whose strand is `?`. This
affected 31 of the 32 pairs with a Bakta annotation, and only those rows were removed.

gffcompare read the original files of the other 14 pairs without conversion. In 5 of them it
then also counted matching non-coding transcripts: 3,877 `=` calls instead of 3,743 for
*B. subtilis* RefSeq against Prokka. Convert or filter first if only CDSs should count.

## gffcompare

### Exact ends: the same answer

Codes for B models with `--strict-match -e 0`, current-version audit (71,489 models):

| Annostat outcome | `=` | `~` | `c` | `k` | `e` | `o` | `p` | `u` | `x` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unchanged | 62,774 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| start_changed | 0 | 5,971 | 353 | 183 | 0 | 0 | 0 | 0 | 0 |
| stop_changed | 0 | 143 | 201 | 12 | 0 | 0 | 0 | 0 | 0 |
| boundary_alternative | 0 | 14 | 190 | 21 | 0 | 0 | 0 | 0 | 0 |
| partial_overlap | 0 | 32 | 49 | 19 | 2 | 7 | 0 | 0 | 0 |
| frame_disagreement | 0 | 41 | 94 | 8 | 0 | 29 | 0 | 0 | 0 |
| overlaps_paired | 0 | 18 | 214 | 0 | 0 | 204 | 0 | 0 | 0 |
| no_overlap | 0 | 0 | 0 | 0 | 0 | 0 | 500 | 182 | 228 |

Frozen panel (101,027 models):

| Annostat outcome | `=` | `~` | `c` | `k` | `e` | `o` | `p` | `u` | `x` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unchanged | 91,502 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| start_changed | 0 | 6,098 | 386 | 190 | 0 | 0 | 0 | 0 | 0 |
| stop_changed | 0 | 222 | 201 | 71 | 0 | 0 | 0 | 0 | 0 |
| boundary_alternative | 0 | 25 | 200 | 51 | 0 | 0 | 0 | 0 | 0 |
| partial_overlap | 0 | 33 | 51 | 29 | 2 | 6 | 0 | 0 | 0 |
| frame_disagreement | 0 | 59 | 86 | 20 | 0 | 39 | 0 | 0 | 0 |
| overlaps_paired | 0 | 18 | 207 | 0 | 0 | 249 | 0 | 0 | 0 |
| no_overlap | 0 | 0 | 0 | 0 | 0 | 0 | 744 | 304 | 234 |

The two tools also agree on models without a counterpart: `no_overlap` models only get the
codes `p` (near but not overlapping), `u` (nothing nearby) and `x` (opposite strand).
gffcompare's "Missed exons" and "Novel exons" equal the `no_overlap` counts of A and B in
all 45 pairs, for example 76 and 65 for *B. subtilis* RefSeq against Bakta 1.12.2.

This comparison exposed an error in Annostat 1.3.0 and 1.4.0, which also counted models
that overlap an already paired model as having no overlapping call
([#67](https://github.com/dpatel511/annostat/issues/67)). The tables use the corrected
outcomes.

### Default settings: `=` includes changed starts and stops

By default, gffcompare gives a single-exon model `=` when it overlaps the reference model
enough, even if its ends differ. In these data, such models shared at least 70% of the
longer model.

| Default `=` calls | Current (68,993) | Frozen (97,957) |
|---|---:|---:|
| Same coordinates (`unchanged`) | 62,774 | 91,502 |
| Start changed | 5,971 | 6,098 |
| Stop changed | 143 | 222 |
| No accepted Annostat pair | 105 | 135 |
| **Protein:** identical | 62,781 | 91,511 |
| **Protein:** residues added or missing at an end | 3,765 | 3,924 |
| **Protein:** also a different residue at a shared start codon | 2,296 | 2,283 |
| **Protein:** limited evidence, no definite comparison | 46 | 104 |

The protein rows and the models without an accepted pair add up to the total. Default `=` is suited to transcript assemblies, whose ends are uncertain. For bacterial
genes, use `--strict-match -e 0` when a changed start codon matters.

`--cds-match` changes no code from `=` in the strict runs. It turns every `~` into `_`
(CDS chains differ) and does not say how the protein differs.

### Example loci

| Locus | A | B | gffcompare default / strict | Annostat |
|---|---|---|---|---|
| *B. subtilis* `abrB`, − strand | RefSeq 44848–45138, 96 aa | Bakta 1.12.2 44848–45132, 94 aa | `=` / `~` | start_changed; residues missing at the start |
| *B. subtilis* `yacD`, + strand | RefSeq 80802–81695, 297 aa | Bakta 1.12.2 80844–81695, 283 aa | `=` / `~` | start_changed; residues missing and a different residue at the shared start codon |
| *L. casei* NZ_AP012544.1, + strand | RefSeq WP_162483681.1 380569–380715, 48 aa | Bakta 1.12.2 HPIBKM_00399 380567–380731, 54 aa | `=` / `~` | frame_disagreement: starts 2 bp apart, so the two proteins are read in different frames |
| *L. casei* NZ_AP012544.1, + strand | RefSeq LBCZ_RS01095 (pseudogene) 228725–230416 | Bakta 1.1 HPIBKM_01145 228725–230416 | `=` / `=` | unchanged structure, but the first residue differs: RefSeq marks the 5′ end as partial |

### Reference handling

On *B. subtilis*, gffcompare loads 4,236 of the 4,237 RefSeq models. It drops
YP_009514005.1 (3717326–3717805, +) as a duplicate of NP_391488.1 (3717238–3717825, +),
which contains it in another reading frame. It also merges the two segments of
NP_391409.1 (3627139–3628167 and 3628169–3628240), because introns shorter than 5 bases
are closed unless `--no-merge` is given.

## AGAT

AGAT places genes that overlap on the same strand into cases such as 1:1 or 1:n. Outcomes
of B models by case, current-version audit:

| Annostat outcome | 1:1 | 1:n, n:1 or n:m | only in B (0:1) |
|---|---:|---:|---:|
| unchanged | 47,079 | 15,570 | 125 |
| start_changed | 4,957 | 1,466 | 84 |
| stop_changed | 149 | 203 | 4 |
| boundary_alternative | 0 | 217 | 8 |
| partial_overlap | 38 | 64 | 7 |
| frame_disagreement | 96 | 67 | 9 |
| overlaps_paired | 3 | 418 | 15 |
| no_overlap | 0 | 0 | 910 |

Frozen panel:

| Annostat outcome | 1:1 | 1:n, n:1 or n:m | only in B (0:1) |
|---|---:|---:|---:|
| unchanged | 68,862 | 22,523 | 117 |
| start_changed | 5,045 | 1,520 | 109 |
| stop_changed | 205 | 283 | 6 |
| boundary_alternative | 0 | 267 | 9 |
| partial_overlap | 36 | 80 | 5 |
| frame_disagreement | 119 | 74 | 11 |
| overlaps_paired | 2 | 457 | 15 |
| no_overlap | 0 | 0 | 1,282 |

- **1:1 does not mean identical.** It includes changed starts, changed stops and pairs in
  different reading frames.
- **Groups are common in bacteria.** Neighbouring genes that overlap by a few bases are
  joined, so 25% of the `unchanged` models are in a larger group.
- **"Only in one file" can include identical genes.** This happened to 125 B models and 91
  A models in the current-version audit (117 and 110 in the frozen panel). In every case
  AGAT had put the identical counterpart into a group with a neighbouring gene. Two genes
  are enough to reproduce it: with A = 101–400 and 421–720, and B = 101–430 and 421–720,
  AGAT 1.7.0 reports a 2:1 group (both A genes with the first B gene) and lists the second
  B gene as unique, although 421–720 is in both files.

## Run time and memory

RefSeq against Bakta 1.12.2, median elapsed time and peak memory of three runs. The tools ran
one at a time, in turns, on an Intel Core i5-13500H laptop under WSL 2 (Ubuntu 24.04), with
inputs and programs on the Linux disk. gffcompare used the exact-ends command. Annostat ran
on Python 3.10 with `-q`, and with `--genetic-code` 4 for the *M. genitalium* Bakta file.

| Genome | gffcompare | AGAT | Annostat |
|---|---:|---:|---:|
| *M. genitalium* (0.58 Mb) | 0.02 s / 12 MB | 3.4 s / 84 MB | 1.7 s / 91 MB |
| *B. subtilis* (4.2 Mb) | 0.13 s / 18 MB | 9.1 s / 159 MB | 5.9 s / 209 MB |
| *S. cellulosum* (13 Mb) | 0.34 s / 37 MB | 26.6 s / 270 MB | 14.6 s / 361 MB |

The work differs. gffcompare and AGAT read only annotations, already converted; conversion
time is not included. Annostat also reads both genomes, translates every CDS, aligns changed
proteins and writes HTML, JSON and TSV reports.

The laptop was not fully idle: other processes ran briefly. A second complete set of runs
gave AGAT and Annostat medians within 17% of these, so treat the times as approximate.

## Which tool answers which question

| Question | Tool |
|---|---|
| Are the coordinates the same? | gffcompare with `--strict-match -e 0`, or Annostat (same result here) |
| What are sensitivity and precision against a reference? | gffcompare |
| How do transcripts from many samples compare? | gffcompare (not tested here) |
| Which genes overlap one or several genes of the other file? | AGAT |
| Did the predicted protein change, and how? | Annostat |
| Which models changed start, stop or frame, listed by ID? | Annostat (`tables/gene_models.tsv`) |

## Reproduce one pair

The inputs are the RefSeq and Bakta 1.12.2 files of the
[*B. subtilis* example](examples/same-genome-two-tools.md), in the same `bsub` folder.
The Bakta output is not publicly deposited; see
[how it was produced](examples/README.md#bakta-1122-outputs).

```bash
conda create -n gffcmp -c conda-forge -c bioconda gffcompare=0.12.10 gffread=0.12.9
conda activate gffcmp
awk -F'\t' '/^##FASTA/{exit} /^#/ || $7!="?"' GCF_000009045.1_ASM904v1_genomic.gff > refseq.gff3
awk -F'\t' '/^##FASTA/{exit} /^#/ || $7!="?"' bakta-1.12.2/annotation.gff3 > bakta.gff3
gffread -C -T refseq.gff3 -o refseq.gtf
gffread -C -T bakta.gff3 -o bakta.gtf
gffcompare -r refseq.gtf -o default bakta.gtf
gffcompare --strict-match -e 0 -r refseq.gtf -o strict bakta.gtf
awk -F'\t' '$3=="="' default.bakta.gtf.tmap | wc -l
awk -F'\t' '$3=="="' strict.bakta.gtf.tmap | wc -l
grep -E 'Missed exons|Novel exons' strict.stats
```

Expected output of the last three commands:

```text
4111
3753
          Missed exons:      76/4238	(  1.8%)
           Novel exons:      65/4224	(  1.5%)
```

## Reproduce the tables

[`examples/compare_other_tools.py`](../examples/compare_other_tools.py) converts the
annotations, runs gffcompare and AGAT, and prints the outcome tables on this page. It reads
the output folder of `examples/check_annotation_panel.py` for one panel; see
[panel testing](annotation-panel-testing.md) for the inputs. gffcompare and
`agat_sp_compare_two_annotations.pl` must be on `PATH`; they can come from separate Conda
environments.

```bash
python examples/compare_other_tools.py \
  --audit tmp/annotation-panel/results --output tmp/tool-comparison-frozen
python examples/compare_other_tools.py \
  --audit tmp/current-audit/results --output tmp/tool-comparison-current
```

It stops if a model is missing from, or repeated in, the output of either tool. Counts for
each pair are written to `counts.json`.

## Limits

- Only bacterial annotations were compared, and nearly all models have one segment.
  gffcompare and AGAT were designed mainly for genes with introns; nothing here measures
  them on that task.
- The five frozen-panel assemblies are also in the current-version audit, and the
  annotation tools share gene-finding ancestry. The pairs are not independent samples.
- Agreement between tools is not evidence that a gene model is correct.
- AGAT was measured on the converted files only.
- The script covers the outcome tables, the default `=` table, the `--cds-match` result and
  the missed and novel exon counts. The example loci, the gffread check, the runs on
  unconverted files and the run times were measured separately.
- The Bakta 1.12.2 outputs are not publicly deposited, so others cannot reproduce the exact
  counts of the pairs that use them. The frozen panel uses public sources only.
- Results apply to the versions and settings listed above.
- ORFcompare was not included. The program is only on ORFanage's `main` branch, not in
  release 1.2.0 or its Bioconda package (checked 2026-12-27).
