# Draft assembly: how do contig edges change the CDS count?

*Exiguobacterium mexicanum* GCF_025234795.1 is a draft assembly of 135 contigs
(2,928,986 bp). RefSeq (PGAP 6.11) has 3,064 CDS models and Bakta 1.12.2 has
2,987. Genes cut by a contig end are annotated differently by the two sources.

## Inputs

| File | Source and annotation version | SHA-256 |
|---|---|---|
| `GCF_025234795.1_ASM2523479v1_genomic.fna` | NCBI RefSeq FTP (gunzipped) | `641be97e925c30fc54d70658a621d4b897bdc9b9683bebefe1b546b64bdae6eb` |
| `GCF_025234795.1_ASM2523479v1_genomic.gff` | RefSeq PGAP 6.11, annotation date 2026-08-03 | `02710b04aab1156c3e85f5de171069a66fc1fe9b245d1a65c4b2d50267b9bc8a` |
| `GCF_025234795.1_ASM2523479v1_protein.faa` | as above | `eb616f9d4666f3782244e858a21a3e44b49caa107c81843d2f0fb0754eef70c9` |
| `bakta-1.12.2/annotation.fna` | Bakta 1.12.2, database 6.0 (full), [configuration](README.md#bakta-1122-outputs) | `4f5ba9958462c2cb2bc70aac2aa80fe815441dfb3faac07f36559092e18517f2` |
| `bakta-1.12.2/annotation.gff3` | as above; Bakta Web run 2026-11-22 on the RefSeq FASTA | `c90fe44f4e0513dfa358448085a49c684bfc2e03927ae27348df96fd411526b0` |

Bakta configuration: not a complete genome, genus *Exiguobacterium*, species
*mexicanum*, strain IMTB_3094, translation table 11, contig headers kept.

## Commands

```bash
mkdir -p emex && cd emex    # with the Bakta outputs in emex/bakta-1.12.2/
p=GCF_025234795.1_ASM2523479v1
for f in genomic.fna genomic.gff protein.faa; do
  curl -fsSLO https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/025/234/795/$p/${p}_$f.gz
done
gunzip ${p}_*.gz
sha256sum ${p}_* bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3
annostat analyze -f ${p}_genomic.fna -g ${p}_genomic.gff -o refseq
annostat compare --gene-level \
  --genome RefSeq ${p}_genomic.fna ${p}_genomic.gff \
  --genome Bakta bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3 \
  -o refseq-vs-bakta
grep -A10 '^CDS model outcomes' refseq-vs-bakta/comparison.txt
grep -c '^partial_feature,' refseq/tables/annotation_issues.csv
grep -c 'partial=true' bakta-1.12.2/annotation.gff3
grep -c '^     CDS .*[<>]' bakta-1.12.2/annotation.gbff
```

Expected output (trimmed):

```text
  QC review                 346 warnings, 584 informational findings
  RefSeq: 3,064 CDS; 116 without an accepted pair; 114 unmatched
  Bakta: 2,987 CDS; 39 without an accepted pair; 38 unmatched
CDS model outcomes (each model counted once; A / B):
Unchanged structure: 2,644 / 2,644
Start changed: 298 / 298
Stop changed: 6 / 6
Identical structure, not unique: 0 / 0
Start/stop alternative, not unique: 2 / 1
[three more outcomes with 0 / 0]
Overlaps only already paired models: 25 / 6
No overlapping call: 89 / 32
337
0
0
```

The CDS difference is 3,064 − 2,987 = (89 − 32) + (25 − 6) + (2 − 1) = 77. RefSeq marks
partial genes with `partial=true` (and `start_range`/`end_range`); the 337
`partial_feature` QC warnings count partial GFF3 rows of every type (the 164
partial CDS rows below plus genes, pseudogenes, rRNAs and exons), not CDS models. This Bakta output marks no partial feature,
neither in its GFF3 nor as `<`/`>` CDS locations in its GenBank file (the two
`0` lines).

## Partial CDSs and outcomes

This snippet lists RefSeq's partial CDS models, counts those touching position 1
or the last base of their contig, tabulates their outcomes, and compares
Annostat's RefSeq translations (`refseq/sequences/cds_protein.fasta`) with
NCBI's proteins by `protein_id`:

```bash
python - <<'EOF'
import collections, csv
from Bio import SeqIO
p = "GCF_025234795.1_ASM2523479v1"
size = {r.id: len(r) for r in SeqIO.parse(p + "_genomic.fna", "fasta")}
partial, edge, pid = set(), set(), {}
for line in open(p + "_genomic.gff", encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    if len(f) != 9 or f[2] != "CDS":
        continue
    attr = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
    pid[attr["ID"]] = attr.get("protein_id")
    if attr.get("partial") == "true":
        partial.add(attr["ID"])
        if f[3] == "1" or int(f[4]) == size[f[0]]:
            edge.add(attr["ID"])
with open("refseq-vs-bakta/tables/gene_models.tsv", encoding="utf-8", newline="") as t:
    outcome = {r["id"]: r["outcome"] for r in csv.DictReader(t, delimiter="\t") if r["source"] == "RefSeq"}
print("partial", len(partial), "at a contig end", len(edge), collections.Counter(outcome[i] for i in partial))
ncbi = {r.id: str(r.seq) for r in SeqIO.parse(p + "_protein.faa", "fasta")}
ours = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse("refseq/sequences/cds_protein.fasta", "fasta")}
longer = [i for i in ours if pid.get(i) and ncbi[pid[i]][:-1] == ours[i]]
same = [i for i in ours if pid.get(i) and ncbi[pid[i]] == ours[i]]
print("identical", len(same), "NCBI one residue longer", len(longer))
x = "cds-WP_260570666.1"    # NZ_JANIEJ010000011.1:59081-59532 (+)
contig = next(r for r in SeqIO.parse(p + "_genomic.fna", "fasta") if r.id == "NZ_JANIEJ010000011.1")
cds = contig.seq[59080:59532]
print(x, x in longer, "contig", len(contig), "CDS bp", len(cds), "codons", len(cds) // 3,
      "trailing", cds[len(cds) // 3 * 3:], "NCBI", len(ncbi[pid[x]]), ncbi[pid[x]][-6:],
      "Annostat", len(ours[x]), ours[x][-5:])
EOF
```

```text
partial 164 at a contig end 158 Counter({'no_overlap': 74, 'start_changed': 60, 'overlaps_paired': 22, 'stop_changed': 4, 'unchanged': 3, 'boundary_alternative': 1})
identical 3030 NCBI one residue longer 13
cds-WP_260570666.1 True contig 59532 CDS bp 452 codons 150 trailing CG NCBI 151 ALELSR Annostat 150 ALELS
```

158 of the 164 partial CDS models touch a contig end. 74 of RefSeq's 89 models
without an overlapping call are partial; without them, RefSeq would have 15 such
models against Bakta's 32. Another 22 partial models overlap only Bakta models that
are already paired with another RefSeq CDS (`overlaps_paired`). Partial models that do pair mostly have a changed
start or stop (60 and 4); their protein differences are in
`tables/gene_comparisons.tsv` (`protein_consequence`).

## One residue more in NCBI's protein

`cds-WP_260570666.1` (locus tag NQG36_RS04260, chemotaxis protein CheW) is
NZ_JANIEJ010000011.1:59081–59532, + strand, phase 0, `end_range=59532,.`; the
contig is 59,532 bp. Its 452 bp hold 150 complete codons (59081–59530) and two
trailing bases, `CG` at 59531–59532. Every `CGN` codon encodes arginine in
table 11, so NCBI translates the incomplete codon: WP_260570666.1 has 151 aa
ending `ALELSR`. Annostat translates complete codons only and exports 150 aa
ending `ALELS`. In the comparison this model has no overlapping Bakta call.

## What this does not establish

- A partial CDS at a contig end is a fragment of the assembly, not evidence for
  or against the gene. A missing Bakta call there is not a missing gene.
- The two `limited` pairs are RefSeq CDSs marked `pseudo=true` whose
  translations contain internal stops; no residue-level consequence is assigned.
  The 2 / 1 start/stop alternatives are two RefSeq CDSs and one longer Bakta CDS
  at NZ_JANIEJ010000009.1:47243–48628 (+); this is not a split or merge
  inference. Both appear in `tables/gene_comparisons.tsv` (`protein_consequence`
  `limited`; `status` `ambiguous`).
- Agreement with NCBI's proteins is computational consistency, not experimental
  validation. A new Bakta run that does not reproduce the hashes may differ.
