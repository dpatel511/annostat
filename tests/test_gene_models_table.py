"""Per-model outcome table (tables/gene_models.tsv) of the gene-level comparison."""

from __future__ import annotations

import csv
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from annostat.comparison import GenomeInput, run_comparison
from annostat.gene_comparison import GENE_MODEL_COLUMNS, _genomic_span

CIRCULAR = "chr\ttest\tregion\t1\t300\t.\t+\t.\tID=chr;Is_circular=true"


class GeneModelsTableTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.fasta = self.root / "genome.fna"
        self.fasta.write_text(">chr\n" + "ATG" * 100 + "\n", encoding="utf-8")
        self.output = self.root / "results"

    def dataset(self, label, rows):
        gff = self.root / f"{label}.gff3"
        gff.write_text("##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8")
        return GenomeInput(label, self.fasta, gff)

    def cds(self, identifier, start, end, strand="+", attributes=""):
        return f"chr\ttest\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID={identifier}{attributes}"

    def compare(self, rows_a, rows_b):
        summary = run_comparison([self.dataset("A", rows_a), self.dataset("B", rows_b)], self.output, gene_level=True)
        with (self.output / "tables" / "gene_models.tsv").open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.assertEqual(tuple(reader.fieldnames), GENE_MODEL_COLUMNS)
            table = list(reader)
        return summary["gene_level_comparison"], table

    def mixed(self):
        # 1-based inclusive. Outcomes per A model: u unchanged, s start changed, d1/d2 duplicate
        # structure, solo no overlap (minus strand), long two boundary alternatives, fr stop changed.
        return self.compare(
            [self.cds("u", 1, 30), self.cds("s", 31, 60), self.cds("d1", 91, 120), self.cds("d2", 91, 120),
             self.cds("solo", 151, 180, "-"), self.cds("long", 181, 270), self.cds("fr", 271, 300, "-")],
            [self.cds("U", 1, 30), self.cds("S", 34, 60), self.cds("D", 91, 120), self.cds("p2", 241, 270),
             self.cds("p1", 181, 210), self.cds("FR", 272, 300, "-"), self.cds("x", 151, 159)],
        )

    def test_one_row_per_model_with_model_outcome_counts(self):
        gene, table = self.mixed()
        self.assertEqual(Counter(row["source"] for row in table), gene["cds_counts"])
        self.assertEqual([row["source"] for row in table], ["A"] * 7 + ["B"] * 7)
        for label in ("A", "B"):
            tally = Counter(row["outcome"] for row in table if row["source"] == label)
            self.assertEqual({key: tally[key] for key in gene["model_outcomes"]["counts"][label]},
                             gene["model_outcomes"]["counts"][label])
        outcomes = {(row["source"], row["id"]): row["outcome"] for row in table}
        self.assertEqual(outcomes, {
            ("A", "u"): "unchanged", ("A", "s"): "start_changed", ("A", "d1"): "duplicate_structure",
            ("A", "d2"): "duplicate_structure", ("A", "solo"): "no_overlap", ("A", "long"): "boundary_alternative",
            ("A", "fr"): "stop_changed", ("B", "U"): "unchanged", ("B", "S"): "start_changed",
            ("B", "D"): "duplicate_structure", ("B", "x"): "no_overlap", ("B", "p1"): "boundary_alternative",
            ("B", "p2"): "boundary_alternative", ("B", "FR"): "stop_changed",
        })
        # Sorted by seqid, biological start, ID within each source.
        self.assertEqual([row["id"] for row in table if row["source"] == "A"],
                         ["u", "s", "d1", "d2", "solo", "long", "fr"])
        self.assertEqual([row["id"] for row in table if row["source"] == "B"],
                         ["U", "S", "D", "x", "p1", "p2", "FR"])

    def test_all_best_partners_are_sorted_with_aligned_relationships(self):
        _, table = self.mixed()
        rows = {(row["source"], row["id"]): row for row in table}
        self.assertEqual((rows["A", "long"]["partner_ids"], rows["A", "long"]["partner_relationships"]),
                         ("p1;p2", "stop_shift;start_shift"))
        self.assertEqual((rows["B", "D"]["partner_ids"], rows["B", "D"]["partner_relationships"]),
                         ("d1;d2", "exact;exact"))
        self.assertEqual((rows["A", "s"]["partner_ids"], rows["A", "s"]["partner_relationships"]), ("S", "start_shift"))
        for key in (("A", "solo"), ("B", "x")):
            self.assertEqual((rows[key]["partner_ids"], rows[key]["partner_relationships"]), ("", ""))

    def test_partners_with_a_less_similar_outcome_are_excluded(self):
        # long has two ambiguous stop alternatives (x, x2) and one frame-compatible partial overlap (y).
        _, table = self.compare([self.cds("long", 1, 90)],
                                [self.cds("x2", 1, 30), self.cds("y", 46, 120), self.cds("x", 1, 30)])
        rows = {(row["source"], row["id"]): row for row in table}
        self.assertEqual(rows["A", "long"]["outcome"], "boundary_alternative")
        self.assertEqual((rows["A", "long"]["partner_ids"], rows["A", "long"]["partner_relationships"]),
                         ("x;x2", "stop_shift;stop_shift"))
        self.assertEqual((rows["B", "y"]["outcome"], rows["B", "y"]["partner_ids"]), ("partial_overlap", "long"))

    def test_protein_consequence_only_for_accepted_pairs_and_nulls_are_blank(self):
        gene, table = self.compare(
            [self.cds("u", 1, 30, attributes=";product=hypothetical protein;gene=abc"), self.cds("d1", 91, 120),
             self.cds("d2", 91, 120), self.cds("solo", 151, 180, "-")],
            [self.cds("U", 1, 30), self.cds("D", 91, 120)],
        )
        rows = {(row["source"], row["id"]): row for row in table}
        accepted = next(row for row in gene["relationships"] if row["status"] == "matched")
        self.assertEqual(rows["A", "u"]["protein_consequence"], accepted["protein_consequence"])
        self.assertEqual(rows["A", "u"]["protein_consequence"], "identical")
        self.assertEqual((rows["A", "u"]["product"], rows["A", "u"]["gene"], rows["A", "u"]["product_status"]),
                         ("hypothetical protein", "abc", "explicit_hypothetical"))
        self.assertEqual((rows["B", "U"]["product"], rows["B", "U"]["gene"], rows["B", "U"]["product_status"]),
                         ("", "", "missing"))
        for key in (("A", "d1"), ("A", "d2"), ("B", "D"), ("A", "solo")):
            self.assertEqual(rows[key]["protein_consequence"], "")
        self.assertEqual(rows["A", "solo"]["protein_length_aa"], "10")
        self.assertNotIn("None", (self.output / "tables" / "gene_models.tsv").read_text(encoding="utf-8"))

    def test_coordinates_on_both_strands_and_across_a_circular_origin(self):
        # GFF3 start <= end (1-based inclusive); an origin-spanning model ends at L + its last post-origin base.
        # Segments stay in biological order.
        _, table = self.compare(
            [CIRCULAR, self.cds("ori", 298, 315), self.cds("ori_minus", 298, 315, "-"), self.cds("minus", 31, 60, "-"),
             self.cds("split", 91, 120, "-"), self.cds("split", 151, 180, "-"), self.cds("plus", 211, 240)],
            [CIRCULAR, self.cds("ori_b", 1, 15)],
        )
        rows = {row["id"]: (row["strand"], row["start"], row["end"], row["segments"]) for row in table}
        self.assertEqual(rows["ori"], ("+", "298", "315", "298-300;1-15"))
        self.assertEqual(rows["ori_minus"], ("-", "298", "315", "1-15;298-300"))
        self.assertEqual(rows["ori_b"], ("+", "1", "15", "1-15"))
        self.assertEqual(rows["minus"], ("-", "31", "60", "31-60"))
        self.assertEqual(rows["split"], ("-", "91", "180", "151-180;91-120"))
        self.assertEqual(rows["plus"], ("+", "211", "240", "211-240"))
        self.assertEqual([row["id"] for row in table if row["source"] == "A"], ["minus", "split", "plus", "ori", "ori_minus"])

    def test_only_circular_sequences_wrap_the_span(self):
        self.assertEqual(_genomic_span([(298, 300), (1, 15)], "+", 300), (298, 315))
        self.assertEqual(_genomic_span([(1, 15), (298, 300)], "-", 300), (298, 315))
        self.assertEqual(_genomic_span([(298, 300), (1, 15)], "+", None), (1, 300))
        self.assertEqual(_genomic_span([(4, 300), (1, 3)], "+", 300), (4, 303))
        self.assertEqual(_genomic_span([(1, 300)], "-", 300), (1, 300))

    def test_model_overlapping_only_paired_models_is_not_no_overlap(self):
        # Every extra B model lies inside an A model whose exact B counterpart is already paired; "free" overlaps nothing.
        gene, table = self.compare(
            [CIRCULAR, self.cds("p", 31, 90), self.cds("m", 121, 180, "-"), self.cds("ori", 292, 315)],
            [CIRCULAR, self.cds("P", 31, 90), self.cds("M", 121, 180, "-"), self.cds("ORI", 292, 315),
             self.cds("p_in", 61, 90), self.cds("p_frame", 41, 61), self.cds("m_in", 121, 150, "-"),
             self.cds("ori_in", 298, 309), self.cds("free", 211, 240), self.cds("other_strand", 211, 240, "-")],
        )
        rows = {row["id"]: (row["outcome"], row["partner_ids"], row["partner_relationships"]) for row in table}
        self.assertEqual(rows["P"], ("unchanged", "p", "exact"))
        self.assertEqual(rows["p_in"], ("overlaps_paired", "p", "start_shift"))
        self.assertEqual(rows["p_frame"], ("overlaps_paired", "p", "frame_disagreement"))
        self.assertEqual(rows["m_in"], ("overlaps_paired", "m", "start_shift"))
        self.assertEqual(rows["ori_in"], ("overlaps_paired", "ori", "overlap"))
        self.assertEqual(rows["free"], ("no_overlap", "", ""))
        self.assertEqual(rows["other_strand"], ("no_overlap", "", ""))
        counts = gene["model_outcomes"]["counts"]["B"]
        self.assertEqual((counts["overlaps_paired"], counts["no_overlap"]), (4, 2))
        self.assertEqual(gene["model_outcomes"]["profiles"]["B"]["no_overlap"]["models"], 2)
        # The relationship status is unchanged: these models still have no accepted, candidate or ambiguous counterpart.
        self.assertEqual(gene["unmatched_cds_counts"], {"A": 0, "B": 6})
        saved = {row["id_b"]: row for row in gene["relationships"] if row["status"] == "unmatched"}
        self.assertEqual((saved["p_in"]["overlaps_paired_ids"], saved["p_in"]["overlaps_paired_relationships"]), ("p", "start_shift"))
        self.assertIsNone(saved["free"]["overlaps_paired_ids"])

    def test_all_overlapped_paired_models_are_listed_for_either_source(self):
        _, table = self.compare(
            [self.cds("a2", 61, 90), self.cds("a1", 31, 60), self.cds("across", 46, 75)],
            [self.cds("b1", 31, 60), self.cds("b2", 61, 90)],
        )
        across = next(row for row in table if row["id"] == "across")
        self.assertEqual((across["outcome"], across["partner_ids"], across["partner_relationships"], across["protein_consequence"]),
                         ("overlaps_paired", "b1;b2", "overlap;overlap", ""))

    def test_empty_annotations_write_only_the_header(self):
        _, table = self.compare([], [])
        self.assertEqual(table, [])

    def test_aggregate_rerun_removes_the_model_table(self):
        self.mixed()
        path = self.output / "tables" / "gene_models.tsv"
        self.assertTrue(path.exists())
        run_comparison([self.dataset("A", [self.cds("a", 1, 30)]), self.dataset("B", [self.cds("b", 1, 30)])], self.output)
        self.assertFalse(path.exists())

    def test_text_summary_and_html_link_the_model_table(self):
        self.mixed()
        text = (self.output / "comparison.txt").read_text(encoding="utf-8")
        self.assertIn("Per-model outcomes and partner IDs: tables/gene_models.tsv", text)
        self.assertIn('href="tables/gene_models.tsv"', (self.output / "comparison.html").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
