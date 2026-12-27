# Same genome, two tools: why do the CDS counts differ?

*Bacillus subtilis* 168 (GCF_000009045.1, one 4,215,606 bp chromosome) has
4,237 CDS models in RefSeq and 4,224 in Bakta 1.12.2. Which models make up the
difference of 13?

## Inputs

| File | Source and annotation version | SHA-256 |
|---|---|---|
| `GCF_000009045.1_ASM904v1_genomic.fna` | NCBI RefSeq FTP (gunzipped) | `59c09816fb55fb1a0b42d0715f627bb42018a19c6bf933c9cb37f6058ee4737e` |
| `GCF_000009045.1_ASM904v1_genomic.gff` | RefSeq annotation as served 2026-11-21; the record has no PGAP annotation comment | `3c877fd4660b532ecbce74c423c000a73751dc5a04104d0e84653c299720f542` |
| `bakta-1.12.2/annotation.fna` | Bakta 1.12.2, database 6.0 (full), [configuration](README.md#bakta-1122-outputs) | `5ca2715d58d9546ab491d22c58d520ce73e3d1cd90c50aedf8cfa3e42403f0a0` |
| `bakta-1.12.2/annotation.gff3` | as above; Bakta Web run 2026-11-20 on the RefSeq FASTA | `5499c7739e8ac3e468f7b4150dfcc73e73154a00be6f0907cc976f776dd87cfc` |
| `GCA_000009045.1.fna` | [HOMD 11.02](https://www.homd.org/ftp/genomes/PROKKA/V11.02/) Prokka 1.14.6 (LOCUS date 06-JAN-2025 in HOMD's `GCA_000009045.1.gbk`) | `58ffe7972cd28dac03f17460e3ba1fc1fea7a00b82c5bdfb4727427d282752ca` |
| `GCA_000009045.1.gff` | as above | `c1280d535a299bf5ab8f3672de1d3b0f951cacb9ee52d9e472561f80f9fd6419` |

Bakta configuration: complete genome, genus *Bacillus*, species *subtilis*,
strain 168, translation table 11, contig headers kept.

## RefSeq against Bakta 1.12.2

```bash
mkdir -p bsub && cd bsub    # with the Bakta outputs in bsub/bakta-1.12.2/
base=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/045/GCF_000009045.1_ASM904v1
curl -fsSLO $base/GCF_000009045.1_ASM904v1_genomic.fna.gz
curl -fsSLO $base/GCF_000009045.1_ASM904v1_genomic.gff.gz
gunzip GCF_000009045.1_ASM904v1_genomic.*.gz
sha256sum GCF_000009045.1_ASM904v1_genomic.* bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3
annostat compare --gene-level \
  --genome RefSeq GCF_000009045.1_ASM904v1_genomic.fna GCF_000009045.1_ASM904v1_genomic.gff \
  --genome Bakta bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3 \
  -o refseq-vs-bakta
cut -f1,8 refseq-vs-bakta/tables/gene_models.tsv | sort | uniq -c
```

Expected output (trimmed):

```text
  Accepted CDS pairs        4,138
  RefSeq: 4,237 CDS; 99 without an accepted pair; 95 unmatched
  Bakta: 4,224 CDS; 86 without an accepted pair; 81 unmatched
      3 Bakta	frame_disagreement
     65 Bakta	no_overlap
     16 Bakta	overlaps_paired
      2 Bakta	partial_overlap
    385 Bakta	start_changed
   3753 Bakta	unchanged
      3 RefSeq	frame_disagreement
     76 RefSeq	no_overlap
     19 RefSeq	overlaps_paired
      1 RefSeq	partial_overlap
    385 RefSeq	start_changed
   3753 RefSeq	unchanged
      1 source	outcome
```

## Reading the result

Every CDS model has exactly one outcome per source (`tables/gene_models.tsv`,
column 8; `comparison.txt` lists the same counts under "CDS model outcomes"), so
the outcomes sum to each source's CDS count:

- RefSeq: 3,753 unchanged + 385 start changed + 1 partial overlap + 3 frame
  disagreements + 19 that overlap only Bakta models already paired with another
  RefSeq CDS + 76 without an overlapping call = 4,237
- Bakta: 3,753 + 385 + 2 + 3 + 16 + 65 = 4,224

Each accepted pair contributes one model to each side, so the paired outcomes
(unchanged, start changed, stop changed) are always equal. The difference comes
only from the unpaired outcomes:
4,237 − 4,224 = (76 − 65) + (19 − 16) + (1 − 2) + (3 − 3) = 13.

To list the models behind a number, filter `tables/gene_models.tsv` by `source`
(column 1) and `outcome` (column 8). It gives coordinates (1-based inclusive),
counterpart IDs and relationships, protein length, product and gene symbol:

```bash
awk -F'\t' '$1=="Bakta" && $8=="no_overlap"' refseq-vs-bakta/tables/gene_models.tsv
awk -F'\t' '$1=="Bakta" && $6=="gene_only_pseudogene_overlap" {print $3}' \
  refseq-vs-bakta/tables/gene_context.tsv | sort -u | wc -l
```

The second command prints 35: that many of Bakta's 86 unpaired models overlap a
RefSeq gene-only pseudogene record (`tables/gene_context.tsv`). Start changes
(385 pairs) do not change the count, but they change proteins: `comparison.txt`
reports 3,753 identical proteins, 253 terminal-only and 132 initiation-context
differences among the 4,138 accepted pairs.

## Prokka 1.14.6 against Bakta 1.12.2

Gene-level comparison requires the same sequence IDs and DNA. The HOMD Prokka
files name the chromosome `GCA_000009045.1|AL009126.3`, while RefSeq and Bakta use
`NC_000964.3`. Renaming is only valid after checking that the DNA is identical,
so the commands below hash both sequences first, then change only the sequence ID
(GNU `sed`; `\t` is a tab). They need the RefSeq FASTA from above.

```bash
homd=https://www.homd.org/ftp/genomes/PROKKA/V11.02
curl -fsSLO $homd/fna/GCA_000009045.1.fna
curl -fsSLO $homd/gff/GCA_000009045.1.gff
sha256sum GCA_000009045.1.fna GCA_000009045.1.gff
for f in GCA_000009045.1.fna GCF_000009045.1_ASM904v1_genomic.fna; do
  grep -v '>' "$f" | tr -d '\r\n' | tr a-z A-Z | sha256sum
done
sed -e 's/^GCA_000009045\.1|##gff-version 3$/##gff-version 3/' \
    -e 's/^##sequence-region GCA_000009045\.1|AL009126\.3 /##sequence-region NC_000964.3 /' \
    -e 's/^GCA_000009045\.1|AL009126\.3\t/NC_000964.3\t/' \
    GCA_000009045.1.gff > prokka-NC_000964.3.gff3
sha256sum prokka-NC_000964.3.gff3
annostat compare --gene-level \
  --genome Prokka GCF_000009045.1_ASM904v1_genomic.fna prokka-NC_000964.3.gff3 \
  --genome Bakta bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3 \
  -o prokka-vs-bakta
awk -F'\t' '$3=="CDS" {print FILENAME, $2}' prokka-NC_000964.3.gff3 \
  bakta-1.12.2/annotation.gff3 | sort | uniq -c
awk -F'\t' 'NR==FNR {if ($1=="Bakta" && $8!="unchanged") aa[$2]=$12 " aa " $8; next}
  $3=="CDS" && match($9, /ID=[^;]+/) && (id=substr($9, RSTART+3, RLENGTH-3)) in aa {
  print id, aa[id], $2}' prokka-vs-bakta/tables/gene_models.tsv bakta-1.12.2/annotation.gff3
```

Both sequence hashes must be
`71572ae0b98f44a6382b29e194e56c1f7d87477be8f53915fb06816f886b17b7`; otherwise
stop. The renamed GFF3 hashes to
`9a908cc7b7e0c0d1c9f121fb6cdb562e34dacbf07f7bf2b1d24d38daa62b5f5f`, the file the
public panel prepares (`examples/prepare_annotation_panel.py`). Result:

```text
  Prokka: 4,214 CDS; 1 without an accepted pair; 1 unmatched
  Bakta: 4,224 CDS; 11 without an accepted pair; 11 unmatched
     10 bakta-1.12.2/annotation.gff3 Bakta
   4214 bakta-1.12.2/annotation.gff3 Pyrodigal
   4214 prokka-NC_000964.3.gff3 Prodigal:002006
```

All 4,213 accepted pairs have unchanged structure and identical proteins, so the
difference of 10 is 11 − 1 unpaired models. The last command lists Bakta's 11 with
their outcome and GFF3 source: ten `Bakta` CDSs (20–29 aa) without an overlapping
call and one `Pyrodigal` CDS (KBPOGL_02146, 229 aa) that overlaps an already paired
Prokka model in another reading frame (`overlaps_paired`). All other CDSs of both files come from
Prodigal-family gene finders, so this agreement is not independent confirmation.

## What this does not establish

- Unpaired models are disagreements between annotations, not gene gain or loss
  and not errors in either annotation.
- Agreement is not correctness: no CDS here was checked against experimental
  evidence, and neither source is treated as the reference.
- Counts hold for these exact files. A new Bakta run, a database update or a
  RefSeq file changed in place can give other numbers; check the hashes first.
