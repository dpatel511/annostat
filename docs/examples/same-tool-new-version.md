# Same tool, new version: what changed between Bakta 1.1 and 1.12.2?

The same *Bacillus subtilis* 168 chromosome (GCF_000009045.1) annotated by
Bakta 1.1 (database 3.0, 2021) and Bakta 1.12.2 (database 6.0, 2026) has 4,225
and 4,224 CDS models. Did the gene models change, or only their descriptions?

## Inputs

| File | Source and annotation version | SHA-256 |
|---|---|---|
| `GCF_000009045.1-bakta-1.1.tar.gz` | [Zenodo record 5253552](https://doi.org/10.5281/zenodo.5253552), Bakta 1.1 benchmark examples (files dated 2021-08-24) | `b8877d6bd4d71271ae884970d8f15f9655ac331e3faa8b4196e5b08e1815899f` |
| `bakta-1.1/GCF_000009045.1.fna` | archive member | `8e5441988e87d86e2a56296333973248ab1d22335217071e2434ed613f4f1092` |
| `bakta-1.1/GCF_000009045.1.gff3` | archive member; Bakta 1.1, database 3.0 | `64b42d6c5b82b4b3a5c48d4b516c410b5d298a9f02ce3d46938ec130e067f33f` |
| `bakta-1.12.2/annotation.fna` | Bakta 1.12.2, database 6.0 (full), [configuration](README.md#bakta-1122-outputs) as on the [previous page](same-genome-two-tools.md#inputs) | `5ca2715d58d9546ab491d22c58d520ce73e3d1cd90c50aedf8cfa3e42403f0a0` |
| `bakta-1.12.2/annotation.gff3` | as above; Bakta Web run 2026-11-20 | `5499c7739e8ac3e468f7b4150dfcc73e73154a00be6f0907cc976f776dd87cfc` |

## Commands

```bash
mkdir -p bakta-versions && cd bakta-versions    # with bakta-1.12.2/ as above
curl -fsSL -o GCF_000009045.1-bakta-1.1.tar.gz \
  'https://zenodo.org/record/5253552/files/GCF_000009045.1-Bacillus-subtilis-subsp.-subtilis.tar.gz?download=1'
tar -xzf GCF_000009045.1-bakta-1.1.tar.gz
mv GCF_000009045.1-Bacillus-subtilis-subsp.-subtilis bakta-1.1
sha256sum GCF_000009045.1-bakta-1.1.tar.gz bakta-1.1/GCF_000009045.1.fna \
  bakta-1.1/GCF_000009045.1.gff3 bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3
annostat compare --gene-level \
  --genome Bakta-1.1 bakta-1.1/GCF_000009045.1.fna bakta-1.1/GCF_000009045.1.gff3 \
  --genome Bakta-1.12.2 bakta-1.12.2/annotation.fna bakta-1.12.2/annotation.gff3 \
  -o bakta-1.1-vs-1.12.2
grep -E 'Unchanged|No overlapping|^Identical protein|different product text' \
  bakta-1.1-vs-1.12.2/comparison.txt
```

Expected output (trimmed):

```text
  Accepted CDS pairs        4,224
  Exact shared models       4,224
  Identical proteins        4,224 (100.00% of accepted pairs)
  Bakta-1.1: 4,225 CDS; 1 without an accepted pair; 1 unmatched
  Bakta-1.12.2: 4,224 CDS; 0 without an accepted pair; 0 unmatched
Unchanged structure: 4,224 / 4,224
No overlapping call: 1 / 0
Identical protein: 4,224 / 4,224 accepted pairs
1,040 of 4,224 identical-protein pairs have different product text (normalized whitespace; missing and blank treated alike).
```

## Reading the result

Every accepted pair has an unchanged structure and an identical predicted
protein; the count difference is one Bakta 1.1 model without an overlapping call
(`tables/gene_models.tsv`, outcome `no_overlap`). What changed is product text:
1,040 of the 4,224 identical proteins carry different descriptions.

The product-label matrix in `comparison.txt` and `tables/gene_product_status.tsv`
shows how many moved between categories: 19 pairs went from an explicit
hypothetical label to other product text, 5 the other way, and 53 are
hypothetical in both.

Many of the 1,040 differ only in case or punctuation. This snippet applies the
report's rule (whitespace normalized, case-sensitive) and then two looser ones:
equal after case folding, and equal after case folding with every character
that is not a letter or digit removed (spaces, hyphens, commas, slashes and
other punctuation):

```bash
python - bakta-1.1-vs-1.12.2/tables/gene_comparisons.tsv <<'EOF'
import csv, sys
def norm(s): return " ".join((s or "").split())
def alnum(s): return "".join(c for c in norm(s).casefold() if c.isalnum())
with open(sys.argv[1], encoding="utf-8", newline="") as f:
    rows = [r for r in csv.DictReader(f, delimiter="\t") if r["protein_consequence"] == "identical"]
diff = [r for r in rows if norm(r["product_a"]) != norm(r["product_b"])]
case = sum(norm(r["product_a"]).casefold() == norm(r["product_b"]).casefold() for r in diff)
punct = sum(alnum(r["product_a"]) == alnum(r["product_b"]) for r in diff)
print(f"identical proteins {len(rows)}; different text {len(diff)}; case only {case}; "
      f"case, spaces or punctuation only {punct}; other wording {len(diff) - punct}")
EOF
```

```text
identical proteins 4224; different text 1040; case only 205; case, spaces or punctuation only 230; other wording 810
```

Examples: `Pur operon repressor` → `pur operon repressor` (case only);
`Protein-arginine kinase` → `protein arginine kinase` (punctuation);
`Thymidylate kinase` → `dTMP kinase` (other wording).

The same commands, with each accession's archive from the same Zenodo record and
its Bakta 1.12.2 outputs (all hashes in
`examples/annotation-audit-2026-11-manifest.json`), give for the five Bakta 1.1
benchmark genomes in the public audit:

| Assembly | CDS 1.1 / 1.12.2 | Accepted pairs | Unpaired models 1.1 / 1.12.2 | Different text | Case only | Case, spaces or punctuation only | Other wording |
|---|---:|---:|---:|---:|---:|---:|---:|
| GCF_000009045.1 *B. subtilis* | 4,225 / 4,224 | 4,224 | 1 / 0 | 1,040 | 205 | 230 | 810 |
| GCF_000829055.1 *L. casei* | 2,893 / 2,893 | 2,893 | 0 / 0 | 1,795 | 191 | 209 | 1,586 |
| GCF_000817005.1 *S. pneumoniae* | 2,267 / 2,268 | 2,266 | 1 / 2 | 1,432 | 159 | 174 | 1,258 |
| GCF_000013425.1 *S. aureus* | 2,644 / 2,641 | 2,637 | 7 / 4 | 1,727 | 194 | 213 | 1,514 |
| GCF_000067165.1 *S. cellulosum* | 9,654 / 9,650 | 9,650 | 4 / 0 | 5,798 | 351 | 395 | 5,403 |

In all five, every accepted pair has unchanged structure and an identical
protein. Every unpaired model has no overlapping call (`no_overlap`), except two
*S. aureus* Bakta 1.1 models that overlap only already paired Bakta 1.12.2 models
(`overlaps_paired`).

## What this does not establish

- A changed description of an identical protein is a label change. It does not
  show that the function changed, or that either label is correct.
- "Other product text" is any non-hypothetical description, not a demonstrated
  function. Case and punctuation rules here are descriptive conventions.
- Identical gene models across versions are consistency, not validation. These
  figures hold for these files only; a new Bakta 1.12.2 run that does not
  reproduce the listed hashes may differ.
