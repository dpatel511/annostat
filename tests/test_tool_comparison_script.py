"""Conversion and tabulation in examples/compare_other_tools.py; the external tools are not run."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

from annostat.comparison import GenomeInput, run_comparison

SCRIPT = Path(__file__).resolve().parents[1] / "examples" / "compare_other_tools.py"
SPEC = importlib.util.spec_from_file_location("compare_other_tools", SCRIPT)
tools = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(tools)


class ToolComparisonScriptTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.tables = self.root / "results" / "tables"

    def compare(self, rows_a, rows_b, header=""):
        fasta = self.root / "genome.fna"
        fasta.write_text(">chr\n" + "ATG" * 100 + "\n", encoding="utf-8")
        inputs = []
        for label, rows in (("A", rows_a), ("B", rows_b)):
            gff = self.root / f"{label}.gff3"
            gff.write_text("##gff-version 3\n" + header + "".join(
                f"chr\ttest\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tID={name}\n"
                for name, start, end, strand, phase in rows), encoding="utf-8")
            inputs.append(GenomeInput(label, fasta, gff))
        run_comparison(inputs, self.root / "results", gene_level=True)
        return tools.read_models(self.tables)

    def test_conversion_keeps_coordinates_strand_and_segment_phases(self):
        # Minus strand: the 10 bp segment 101-110 is translated first, so 51-70 has phase 2.
        rows = [("m%3B1", 51, 70, "-", 2), ("m%3B1", 101, 110, "-", 0), ("p", 200, 229, "+", 0)]
        models_a, _ = self.compare(rows, rows)
        tools.write_annotation(models_a, self.root / "a")
        gtf = [line.split("\t") for line in (self.root / "a.gtf").read_text(encoding="utf-8").splitlines()]
        self.assertEqual([(f[2], f[3], f[4], f[6], f[7]) for f in gtf], [
            ("transcript", "51", "110", "-", "."),
            ("exon", "51", "70", "-", "."), ("exon", "101", "110", "-", "."),
            ("CDS", "51", "70", "-", "2"), ("CDS", "101", "110", "-", "0"),
            ("transcript", "200", "229", "+", "."), ("exon", "200", "229", "+", "."), ("CDS", "200", "229", "+", "0"),
        ])
        self.assertEqual(gtf[0][8], 'gene_id "g.m%3B1"; transcript_id "m%3B1";')
        gff = (self.root / "a.gff3").read_text(encoding="utf-8").splitlines()
        self.assertEqual(gff[0], "##gff-version 3")
        self.assertEqual([line.split("\t")[2] for line in gff[1:]],
                         ["gene", "mRNA", "exon", "exon", "CDS", "CDS", "gene", "mRNA", "exon", "CDS"])

    def test_origin_spanning_models_are_refused(self):
        circular = "chr\ttest\tregion\t1\t300\t.\t+\t.\tID=chr;Is_circular=true\n"
        for strand in "+-":
            with self.subTest(strand=strand):
                rows = [("wrap", 286, 315, strand, 0)]
                models_a, _ = self.compare(rows, rows, circular)
                with self.assertRaisesRegex(SystemExit, "origin"):
                    tools.write_annotation(models_a, self.root / "a")

    def tool_output(self, codes, agat):
        """Write the files the two tools produce; codes maps B id to (default, strict, cds)."""
        folder = self.root / "tools"
        (folder / "agat").mkdir(parents=True)
        for column, mode in enumerate(("default", "strict", "cds")):
            (folder / f"{mode}.b.gtf.tmap").write_text("ref_id\tclass_code\tqry_id\n" + "".join(
                f"x\t{code[column]}\t{name}\n" for name, code in codes.items()), encoding="utf-8")
        (folder / "strict.stats").write_text(
            "          Missed exons:       1/4\t( 25.0%)\n           Novel exons:       1/4\t( 25.0%)\n", encoding="utf-8")
        for name, text in agat.items():
            (folder / "agat" / f"gene@mrna@cds_{name}_id_list.txt").write_text(text, encoding="utf-8")
        return folder

    def models(self):
        return self.compare([("Same", 1, 30, "+", 0), ("Start", 61, 120, "+", 0), ("OnlyA", 151, 180, "-", 0)],
                            [("same", 1, 30, "+", 0), ("start", 67, 120, "+", 0), ("onlyB", 241, 270, "+", 0)])

    codes = {"same": "===", "start": "=~_", "onlyB": "uuu"}

    def test_tabulation_counts_outcomes_by_class_code_and_agat_case(self):
        folder = self.tool_output(self.codes, {
            "2_1": "g.same, g.start | g.start\n", "0_1": "- | g.same\n- | g.onlyb\n", "1_0": "g.onlya | -\n"})
        counts = tools.tabulate(*self.models(), folder)
        self.assertEqual(counts["models"], [3, 3])
        self.assertEqual(counts["default"], {"unchanged|=": 1, "start_changed|=": 1, "no_overlap|u": 1})
        self.assertEqual(counts["strict"], {"unchanged|=": 1, "start_changed|~": 1, "no_overlap|u": 1})
        self.assertEqual(counts["strict_to_cds"], {"=|=": 1, "~|_": 1, "u|u": 1})
        self.assertEqual(sum(counts["default_equal_protein"].values()), 2)
        self.assertEqual(counts["default_equal_protein"]["identical"], 1)
        self.assertEqual(counts["agat_b"], {"start_changed|group": 1, "unchanged|only in B": 1, "no_overlap|only in B": 1})
        self.assertEqual(counts["agat_a"], {"unchanged|group": 1, "start_changed|group": 1, "no_overlap|only in A": 1})
        self.assertEqual(counts["exons_without_match"], [1, 1])
        self.assertEqual(counts["no_overlap"], [1, 1])

    def test_a_model_missing_from_or_repeated_by_either_tool_is_an_error(self):
        models = self.models()
        complete = {"1_1": "g.same | g.same\ng.start | g.start\n", "0_1": "- | g.onlyb\n", "1_0": "g.onlya | -\n"}
        folder = self.tool_output({k: v for k, v in self.codes.items() if k != "onlyB"}, complete)
        with self.assertRaisesRegex(SystemExit, "gffcompare"):
            tools.tabulate(*models, folder)
        for mode in ("default", "strict", "cds"):
            with (folder / f"{mode}.b.gtf.tmap").open("a", encoding="utf-8") as handle:
                handle.write("-\tu\tonlyB\n")
        tools.tabulate(*models, folder)
        for only_in_a in ("", "g.onlya | -\ng.onlya | -\n"):
            (folder / "agat" / "gene@mrna@cds_1_0_id_list.txt").write_text(only_in_a, encoding="utf-8")
            with self.assertRaisesRegex(SystemExit, "AGAT"):
                tools.tabulate(*models, folder)
        with (folder / "strict.b.gtf.tmap").open("a", encoding="utf-8") as handle:
            handle.write("-\tu\tonlyB\n")
        with self.assertRaisesRegex(SystemExit, "gffcompare"):
            tools.tabulate(*models, folder)


if __name__ == "__main__":
    unittest.main()
