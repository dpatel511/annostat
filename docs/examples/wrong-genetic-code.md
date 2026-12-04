# Wrong genetic code: why do most proteins contain stops?

*Mycoplasmoides genitalium* G37 (GCF_040556925.1, one 580,076 bp chromosome)
uses NCBI translation table 4, where TGA encodes tryptophan instead of a stop.
Bakta 1.12.2 annotated it with table 4, but its GFF3 does not declare
`transl_table` (its GenBank file does). Read from GFF3 without a table, the
models are translated with the default table 11.

## Inputs

All four files are Bakta 1.12.2 outputs (database 6.0 full, Bakta Web run
2026-11-22 on the RefSeq genomic FASTA; complete genome, genus *Mycoplasmoides*,
species *genitalium*, strain G37, translation table 4, contig headers kept; see
[Bakta 1.12.2 outputs](README.md#bakta-1122-outputs)):

| File | SHA-256 |
|---|---|
| `bakta-1.12.2/annotation.fna` | `2534d417281c98ba06b2775a4c8f32c0a7ce63aff02ca1915172433c942b1036` |
| `bakta-1.12.2/annotation.gff3` | `5c7762545b2d0622c3f5a87c30764a31909d75ab59ea208d793a8c141bea5e32` |
| `bakta-1.12.2/annotation.gbff` | `ca56d1b6dea3c944916febf4f2b30b8c4b8dc72fb6d2a1c79cd98fce605c5efe` |
| `bakta-1.12.2/annotation.faa` | `974899734d5885868dc9a0dcf52b051bdb961fd42febfa4bf799081a44619ade` |

## Commands

```bash
mkdir -p mgen && cd mgen    # with the Bakta outputs in mgen/bakta-1.12.2/
sha256sum bakta-1.12.2/annotation.*
annostat analyze -f bakta-1.12.2/annotation.fna -g bakta-1.12.2/annotation.gff3 -o gff3-default
annostat analyze -f bakta-1.12.2/annotation.fna -g bakta-1.12.2/annotation.gff3 \
  --genetic-code 4 -o gff3-table4
annostat analyze --genbank bakta-1.12.2/annotation.gbff -o genbank
cut -d, -f1,2 gff3-default/tables/annotation_issues.csv | sort | uniq -c
```

Expected output (trimmed), from the three runs in order:

```text
  Features                  566
  CDS                       522
  QC review                 373 warnings, 199 informational findings
  Genetic code check        372/522 CDS models stop internally at TGA; tables 3, 4, 25 translate it

  Features                  566
  CDS                       522
  QC review                 0 warnings, 199 informational findings

  Features                  1,130
  CDS                       522
  QC review                 2 warnings, 200 informational findings

      7 adjacent_duplicate_annotation,info
    191 cds_overlap,info
    372 internal_stop_codon,warning
      1 issue_type,severity
      1 possible_genetic_code_mismatch,warning
      1 pseudogene,info
```

## Reading the result

- **Without a table** (`gff3-default`): 372 of 522 CDS models translate with an
  internal stop. Each is an `internal_stop_codon` warning in
  `tables/annotation_issues.csv`, and one `possible_genetic_code_mismatch`
  warning summarizes them: the stops are TGA, and tables 3, 4 and 25 would
  translate all 372. `summary.json` records `genetic_code_source: "default"` and
  the same counts under `genetic_code_check`. The warning is a hint to check the
  organism's genetic code, not a diagnosis.
- **With `--genetic-code 4`** (`gff3-table4`): the internal-stop warnings and the
  hint disappear; `genetic_code_source` is `command_line`.
- **From GenBank** (`genbank`): each CDS carries `/transl_table=4`, so no option
  is needed (`genetic_code_source: "genbank"`). The GenBank run has 1,130
  features against 566 because GenBank `gene` records, which this GFF3 lacks, are
  kept as features (`tables/features.csv`), and 2 warnings because the
  pseudogene IFAENP_0538 has a fuzzy end
  (`complement(<552863..553297)`) that the GFF3 does not mark as partial.

The translated proteins can be checked against Bakta's own protein FASTA:

```bash
python - <<'EOF'
from Bio import SeqIO
bakta = {r.id: str(r.seq) for r in SeqIO.parse("bakta-1.12.2/annotation.faa", "fasta")}
flagged = {line.split(",")[3] for line in open("gff3-default/tables/annotation_issues.csv", encoding="utf-8")
           if line.startswith("internal_stop_codon,")}
for run in ("gff3-default", "gff3-table4", "genbank"):
    ours = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(run + "/sequences/cds_protein.fasta", "fasta")}
    differ = [i for i in ours if ours[i] != bakta.get(i)]
    print(f"{run}: {len(ours) - len(differ)}/{len(ours)} proteins identical to annotation.faa;",
          "differing without an internal-stop finding:", [i for i in differ if i not in flagged])
EOF
```

```text
gff3-default: 149/522 proteins identical to annotation.faa; differing without an internal-stop finding: ['IFAENP_0538']
gff3-table4: 522/522 proteins identical to annotation.faa; differing without an internal-stop finding: []
genbank: 522/522 proteins identical to annotation.faa; differing without an internal-stop finding: []
```

With table 11, 373 proteins differ: the 372 flagged models and IFAENP_0538, which
Bakta marks as a pseudogene (`pseudogene=unitary`). Models marked as pseudogenes
are not checked for internal stops.

## What this does not establish

- Agreement with `annotation.faa` shows that Annostat and Bakta translate the
  same coordinates the same way under table 4. It does not validate the gene
  models or the proteins experimentally.
- The hint is a heuristic on internal stops; it does not identify the organism's
  genetic code. Use the table known for the organism (NCBI Taxonomy lists it).
- These numbers hold for the listed files; a new Bakta run that does not
  reproduce the hashes may differ.
