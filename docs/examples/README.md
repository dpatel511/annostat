# Worked examples: why did my gene count change?

Each page answers one common question with public annotations of a public
genome: the inputs and their SHA-256 hashes, the exact commands, an excerpt of
the expected terminal output, how to read the result, and what it does not
establish.

| Page | Question | Data |
|---|---|---|
| [Same genome, two tools](same-genome-two-tools.md) | Which CDS models make up the count difference? | *B. subtilis* GCF_000009045.1: RefSeq, Prokka 1.14.6 and Bakta 1.12.2 |
| [Same tool, new version](same-tool-new-version.md) | Did the models change, or only their descriptions? | Bakta 1.1 and 1.12.2 on five complete genomes |
| [Wrong genetic code](wrong-genetic-code.md) | Why do most proteins contain internal stops? | *M. genitalium* GCF_040556925.1, Bakta 1.12.2 (table 4) |
| [Draft assembly](draft-assembly.md) | How do contig edges change the count and the proteins? | *E. mexicanum* GCF_025234795.1 (135 contigs): RefSeq and Bakta 1.12.2 |

## Requirements

- The pages use `tables/gene_models.tsv` and `--genbank`, which are not in
  Annostat 1.4.0. Until the next release, install from a source checkout
  (`python -m pip install -e .`, see the main README).
- A POSIX shell with `curl`, `gunzip`, `tar`, `sha256sum` and GNU `sed`. Python
  snippets use Biopython, which Annostat installs.
- RefSeq files are downloaded from the NCBI FTP site, whose files the hashes
  pin. `annostat fetch` uses NCBI Datasets instead and downloads only the genome
  FASTA and GFF3 (not the protein FASTA used on the draft-assembly page); its
  files were not compared with these hashes.
- Compare each `sha256sum` result with the hash on the page before reading the
  numbers. NCBI can replace RefSeq files without changing the accession or the
  annotation date, so a different hash can mean different numbers.

The terminal excerpts are trimmed: lines with local paths, timings and the
version header are omitted. Coordinates are 1-based inclusive throughout.

## Bakta 1.12.2 outputs

The Bakta 1.12.2 outputs were produced with the [Bakta Web](https://bakta.computational.bio)
API (Bakta 1.12.2, database 6.0 full, backend 1.1.0) on each RefSeq genomic FASTA
on 2026-11-20 to 2026-11-22, with original contig headers, the assembly's
translation table and the genus, species and strain given on each page. They are
not publicly deposited. Their hashes are pinned in
[`examples/annotation-audit-2026-11-manifest.json`](../../examples/annotation-audit-2026-11-manifest.json)
(`bakta_config` records the settings). Save a rerun's outputs as
`bakta-1.12.2/annotation.{fna,gff3,gbff,faa}`. A rerun, whether on Bakta Web or
with the Bakta command line, may not reproduce those bytes; if the hashes differ,
the numbers on these pages may differ too.

The Bakta 1.1 outputs are the published benchmark examples in
[Zenodo record 5253552](https://doi.org/10.5281/zenodo.5253552).

## Limits common to all pages

- Annostat compares annotations of identical DNA. A difference between two
  annotations is a disagreement, not an error in either one, and agreement is
  not correctness.
- Nothing here is experimental validation. Agreement with a source's protein
  FASTA shows that the same coordinates translate the same way.
- Every number is from Annostat runs on the listed files. The same files are
  checked independently by the public audit described in
  [annotation-panel-testing.md](../annotation-panel-testing.md).
