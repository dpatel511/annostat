"""GenBank input must give the same CDS models as the equivalent FASTA + GFF3."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from annostat.sequences import inherit_cds_attributes, iter_cds_sequences, resolve_genetic_code
from annostat.validation import load_and_validate_annotation, load_and_validate_genbank


def genbank_record(name, sequence, features, *, accession=None, circular=True, length=None):
    """Write one GenBank flat-file record; features are (key, location, qualifiers)."""
    topology = "circular" if circular else "linear  "
    length = len(sequence) if length is None else length
    lines = [f"LOCUS       {name:<16}{length:>12} bp    DNA     {topology} BCT 01-JAN-2026"]
    if accession:
        lines += [f"ACCESSION   {accession.split('.')[0]}", f"VERSION     {accession}"]
    lines += ["SOURCE      Testus syntheticus", "  ORGANISM  Testus syntheticus", "            Bacteria."]
    lines.append("FEATURES             Location/Qualifiers")
    for key, location, qualifiers in features:
        lines.append(f"     {key:<16}{location}")
        lines += [f"                     /{qualifier}" for qualifier in qualifiers]
    if sequence:
        lines.append("ORIGIN")
        for offset in range(0, len(sequence), 60):
            chunk = sequence[offset:offset + 60].lower()
            lines.append(f"{offset + 1:>9} " + " ".join(chunk[i:i + 10] for i in range(0, len(chunk), 10)))
    lines.append("//")
    return "\n".join(lines) + "\n"


def place(length, pieces):
    """Return a C-filled sequence with each (1-based start, bases) placed."""
    sequence = ["C"] * length
    for start, bases in pieces:
        sequence[start - 1:start - 1 + len(bases)] = bases
    return "".join(sequence)


# Record 1 (ACCESSION.VERSION, circular, 120 bp). Coordinates are 1-based inclusive.
FIRST = place(120, [
    (10, "ATGAAATAA"),                    # A: plus strand, MK
    (21, "TTAGGGCAT"),                    # B: minus strand, reverse complement of ATGCCCTAA (MP)
    (31, "ATGGC"), (37, "AAAATGA"),       # C: join with a skipped base; second row phase 1 (MAK)
    (46, "CGCAGCAGC"),                    # D: <46..>54, codon_start 2 (AA)
    (57, "TCCACATGG"),                    # E: complement(57..>65), codon_start 3 (MW)
    (68, "ATGTGATGGTAA"),                 # F: table 4 with a transl_except at 71..73 (MUW)
    (82, "ATGTAGTAA"),                    # G: pseudo with an internal stop
    (117, "ATGA"), (1, "AATAA"),          # H: join(117..120,1..5) across the origin (MK)
])
FIRST_FEATURES = [
    ("source", "1..120", ['organism="Testus syntheticus"', 'db_xref="taxon:12345"']),
    ("gene", "10..18", ['locus_tag="A"', 'gene="aaa"']),
    ("CDS", "10..18", ['locus_tag="A"', 'gene="aaa"', 'product="alpha protein"', 'db_xref="COG:L"',
                       'db_xref="UniRef:X1"', 'note="first note"', 'transl_table=11']),
    ("CDS", "complement(21..29)", ['locus_tag="B"', 'product="beta"']),
    ("CDS", "join(31..35,37..43)", ['locus_tag="C"', "ribosomal_slippage", 'product="gamma"']),
    ("CDS", "<46..>54", ['locus_tag="D"', "codon_start=2", 'product="delta"']),
    ("CDS", "complement(57..>65)", ['locus_tag="E"', "codon_start=3", 'product="epsilon"']),
    ("CDS", "68..79", ['locus_tag="F"', "transl_table=4", "transl_except=(pos:71..73,aa:Sec)",
                       'product="phi"']),
    ("gene", "82..90", ['locus_tag="G"', "pseudo"]),
    ("CDS", "82..90", ['locus_tag="G"', "pseudo", 'product="gee"']),
    ("tRNA", "complement(95..105)", ['locus_tag="T1"', 'product="tRNA-Ala"']),
    ("CDS", "join(117..120,1..5)", ['locus_tag="H"', 'product="eta"']),
]
FIRST_GFF = """\
NC_TEST.1\t.\tregion\t1\t120\t.\t+\t.\tID=r1;Is_circular=true
NC_TEST.1\t.\tgene\t10\t18\t.\t+\t.\tID=gene-A;locus_tag=A;gene=aaa
NC_TEST.1\t.\tCDS\t10\t18\t.\t+\t0\tID=A;Parent=gene-A;locus_tag=A;gene=aaa;product=alpha protein;Dbxref=COG:L,UniRef:X1;Note=first note;transl_table=11
NC_TEST.1\t.\tCDS\t21\t29\t.\t-\t0\tID=B;locus_tag=B;product=beta
NC_TEST.1\t.\tCDS\t31\t35\t.\t+\t0\tID=C;locus_tag=C;exception=ribosomal slippage;product=gamma
NC_TEST.1\t.\tCDS\t37\t43\t.\t+\t1\tID=C;locus_tag=C;exception=ribosomal slippage;product=gamma
NC_TEST.1\t.\tCDS\t46\t54\t.\t+\t1\tID=D;locus_tag=D;product=delta;partial=true;start_range=.,46;end_range=54,.
NC_TEST.1\t.\tCDS\t57\t65\t.\t-\t2\tID=E;locus_tag=E;product=epsilon;partial=true;end_range=65,.
NC_TEST.1\t.\tCDS\t68\t79\t.\t+\t0\tID=F;locus_tag=F;transl_table=4;transl_except=(pos:71..73%2Caa:Sec);product=phi
NC_TEST.1\t.\tpseudogene\t82\t90\t.\t+\t.\tID=gene-G;locus_tag=G;pseudo=true
NC_TEST.1\t.\tCDS\t82\t90\t.\t+\t0\tID=G;Parent=gene-G;locus_tag=G;pseudo=true;product=gee
NC_TEST.1\t.\ttRNA\t95\t105\t.\t-\t.\tID=T1;locus_tag=T1;product=tRNA-Ala
NC_TEST.1\t.\tCDS\t117\t125\t.\t+\t0\tID=H;locus_tag=H;product=eta
"""
# Record 2 (LOCUS name only, circular, 30 bp): a minus-strand CDS across the origin.
SECOND = place(30, [(25, "TTAGGG"), (1, "CAT")])
SECOND_FEATURES = [("CDS", "complement(join(25..30,1..3))", ['locus_tag="I"', 'product="iota"'])]
SECOND_GFF = """\
chrB\t.\tregion\t1\t30\t.\t+\t.\tID=r2;Is_circular=true
chrB\t.\tCDS\t25\t33\t.\t-\t0\tID=I;locus_tag=I;product=iota
"""
LABELS = ("gene", "product", "Dbxref", "pseudo", "partial", "start_range", "end_range",
          "transl_except", "exception", "transl_table")


def write_inputs(root):
    genbank = root / "test.gbff"
    genbank.write_text(genbank_record("NC_TEST", FIRST, FIRST_FEATURES, accession="NC_TEST.1")
                       + genbank_record("chrB", SECOND, SECOND_FEATURES), encoding="utf-8")
    fasta, gff = root / "test.fna", root / "test.gff3"
    fasta.write_text(f">NC_TEST.1\n{FIRST}\n>chrB\n{SECOND}\n", encoding="utf-8")
    gff.write_text("##gff-version 3\n" + FIRST_GFF + SECOND_GFF, encoding="utf-8")
    return genbank, fasta, gff


def cds_records(validated):
    features = inherit_cds_attributes(validated.features)
    circular = frozenset(f.seqid for f in features if f.type == "region" and f.attributes.get("Is_circular") == "true")
    records = iter_cds_sequences(features, validated.genome, circular,
                                 genetic_code=resolve_genetic_code(features))
    return {
        (record.feature.seqid, record.feature.strand,
         tuple((part.start, part.end, part.phase) for part in record.segments)): record
        for record in records
    }


def annostat(*arguments, cwd=None):
    return subprocess.run([sys.executable, "-m", "annostat", *map(str, arguments)],
                          capture_output=True, text=True, encoding="utf-8", cwd=cwd)


class GenBankInputTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.genbank, self.fasta, self.gff = write_inputs(self.root)

    def tearDown(self):
        self.temporary.cleanup()

    def test_constructs_match_equivalent_fasta_and_gff3(self):
        from_genbank = load_and_validate_genbank(self.genbank)
        from_gff = load_and_validate_annotation(self.fasta, self.gff)
        self.assertTrue(from_genbank.validation["valid"], from_genbank.validation["findings"])
        self.assertTrue(from_gff.validation["valid"], from_gff.validation["findings"])
        self.assertEqual(from_genbank.genome, from_gff.genome)
        genbank_records, gff_records = cds_records(from_genbank), cds_records(from_gff)
        self.assertEqual(genbank_records.keys(), gff_records.keys())
        self.assertEqual(len(genbank_records), 9)
        for key, record in genbank_records.items():
            other = gff_records[key]
            with self.subTest(cds=record.feature.id):
                self.assertEqual(record.feature.id, other.feature.id)
                self.assertEqual((record.nucleotide, record.protein, record.genetic_code,
                                  record.translation_exception_indices),
                                 (other.nucleotide, other.protein, other.genetic_code,
                                  other.translation_exception_indices))
                self.assertEqual({name: record.feature.attributes.get(name) for name in LABELS},
                                 {name: other.feature.attributes.get(name) for name in LABELS})
        proteins = {record.feature.id: record.protein for record in genbank_records.values()}
        self.assertEqual(proteins, {"A": "MK", "B": "MP", "C": "MAK", "D": "AA", "E": "MW",
                                    "F": "MUW", "G": "M*", "H": "MK", "I": "MP"})

    def test_rows_coordinates_phase_and_partial_markers(self):
        validated = load_and_validate_genbank(self.genbank)
        rows = {}
        for feature in validated.features:
            rows.setdefault((feature.type, feature.attributes["ID"]), []).append(feature)
        cds = {identifier: parts for (kind, identifier), parts in rows.items() if kind == "CDS"}
        self.assertEqual([(p.start, p.end, p.strand, p.phase) for p in cds["C"]],
                         [(31, 35, "+", 0), (37, 43, "+", 1)])
        self.assertEqual([(p.start, p.end, p.strand) for p in cds["H"]], [(117, 125, "+")])
        self.assertEqual([(p.start, p.end, p.strand) for p in cds["I"]], [(25, 33, "-")])
        self.assertEqual((cds["D"][0].phase, cds["D"][0].attributes["start_range"],
                          cds["D"][0].attributes["end_range"]), (1, ".,46", "54,."))
        self.assertEqual((cds["E"][0].phase, cds["E"][0].attributes["end_range"]), (2, "65,."))
        self.assertNotIn("start_range", cds["E"][0].attributes)
        self.assertEqual(cds["A"][0].attributes["Dbxref"], "COG:L,UniRef:X1")
        self.assertEqual(cds["A"][0].attributes["Note"], "first note")
        self.assertEqual(cds["A"][0].attributes["Parent"], "gene-A")
        self.assertEqual(cds["G"][0].attributes["pseudo"], "true")
        self.assertEqual(rows[("pseudogene", "gene-G")][0].attributes["pseudo"], "true")
        self.assertIn(("region", "NC_TEST.1:1..120"), rows)
        self.assertEqual(rows[("region", "chrB:1..30")][0].attributes["Is_circular"], "true")
        self.assertEqual(sorted(validated.genome), ["NC_TEST.1", "chrB"])
        self.assertEqual(validated.validation["input_format"], "genbank")
        self.assertEqual(set(validated.validation["input_sha256"]), {"genbank"})

    def test_record_without_sequence_is_a_validation_error(self):
        master = self.root / "master.gbff"
        master.write_text(genbank_record("NC_TEST", "", [("source", "1..120", [])], accession="NC_TEST.1", length=120)
                          .replace("//\n", "CONTIG      join(AB000001.1:1..120)\n//\n"), encoding="utf-8")
        result = load_and_validate_genbank(master).validation
        self.assertFalse(result["valid"])
        self.assertEqual(result["rule_counts"], {"GENBANK_PARSE": 1})
        self.assertIn("has no sequence", result["findings"][0]["message"])

    def test_linear_join_across_the_end_is_rejected(self):
        linear = self.root / "linear.gbff"
        linear.write_text(genbank_record("chrL", SECOND, [("CDS", "join(25..30,1..3)", ['locus_tag="L"'])],
                                         circular=False), encoding="utf-8")
        result = load_and_validate_genbank(linear).validation
        self.assertFalse(result["valid"])
        self.assertIn("ordered biologically", result["findings"][0]["message"])

    def test_duplicate_locus_tags_stay_separate_and_between_sites_are_skipped(self):
        path = self.root / "duplicates.gbff"
        path.write_text(genbank_record("chrD", place(30, [(1, "ATGAAATAA"), (13, "ATGCCCTAA")]), [
            ("CDS", "1..9", ['locus_tag="X"', 'protein_id="P1.1"']),
            ("CDS", "13..21", ['locus_tag="X"', 'protein_id="P2.1"']),
            ("misc_feature", "24^25", ['note="site"']),
        ], circular=False), encoding="utf-8")
        validated = load_and_validate_genbank(path)
        self.assertTrue(validated.validation["valid"])
        self.assertEqual([f.attributes["ID"] for f in validated.features if f.type == "CDS"], ["X", "P2.1"])
        self.assertNotIn("misc_feature", {f.type for f in validated.features})
        self.assertEqual(validated.validation["rule_counts"], {"GENBANK_PARSE": 1})
        self.assertEqual(validated.validation["findings"][0]["severity"], "warning")

    def test_cli_rejects_mixed_inputs_before_processing(self):
        for command in ("analyze", "validate"):
            with self.subTest(command=command):
                result = annostat(command, "--genbank", self.genbank, "-f", self.fasta, "-o", self.root / "x")
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stdout, "")
                self.assertIn("usage:", result.stderr)
                self.assertIn("--genbank cannot be combined with -f/--fasta or -g/--gff", result.stderr)
                self.assertFalse((self.root / "x").exists())
        result = annostat("analyze", "-f", self.fasta, "-o", self.root / "x")
        self.assertEqual(result.returncode, 2)
        self.assertIn("provide both -f/--fasta and -g/--gff, or --genbank", result.stderr)

    def test_cli_validate_and_analyze_genbank(self):
        result = annostat("validate", "--genbank", self.genbank, "-o", self.root / "validation")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("annotation validation PASS", result.stdout)
        output = self.root / "analysis"
        result = annostat("analyze", "--genbank", self.genbank, "-o", output)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("GenBank", result.stderr)
        self.assertIn("Analysis summary", result.stdout)
        summary = json.loads((output / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["input_format"], "genbank")
        self.assertEqual(summary["schema_version"], "1.5")
        self.assertEqual(summary["input_files"], {"genbank": str(self.genbank)})
        self.assertEqual((summary["cds_count"], summary["genetic_code_counts"]), (9, {"4": 1, "11": 8}))
        self.assertEqual(summary["circular_sequence_ids"], ["NC_TEST.1", "chrB"])
        self.assertIn("test.gbff (GenBank sequences and annotations)",
                      (output / "report.html").read_text(encoding="utf-8"))

    def test_cli_compare_mixes_inputs_in_command_line_order(self):
        output = self.root / "comparison"
        result = annostat("compare", "--gene-level", "--genbank-genome", "GB", self.genbank,
                          "--genome", "GFF", self.fasta, self.gff, "-o", output)
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = json.loads((output / "comparison.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["schema_version"], "1.3")
        self.assertEqual([(d["label"], d["input_format"]) for d in summary["datasets"]],
                         [("GB", "genbank"), ("GFF", "gff3")])
        gene = summary["gene_level_comparison"]
        self.assertEqual(gene["status_counts"], {"matched": 9})
        # The pseudo CDS has an internal stop, so its residue-level consequence is limited.
        self.assertEqual(gene["consequence_counts"], {"identical": 8, "limited": 1})
        # GenBank organism lines are not read, so the taxonomic scope stays undetermined.
        self.assertIsNone(summary["datasets"][0]["organism_name"])
        self.assertEqual(summary["taxonomic_scope"], "not_determined")

    def test_cli_genetic_code_override_applies_to_genbank_dataset(self):
        plain = self.root / "plain.gbff"
        plain.write_text(genbank_record("chrP", place(30, [(1, "ATGTGATGGTAA")]),
                                        [("CDS", "1..12", ['locus_tag="P"'])], circular=False), encoding="utf-8")
        output = self.root / "override"
        result = annostat("compare", "--genbank-genome", "P", plain, "--genbank-genome", "Q", plain,
                          "--genetic-code", "P", "4", "-o", output, "-q")
        self.assertEqual(result.returncode, 0, result.stderr)
        profiles = json.loads((output / "comparison.json").read_text(encoding="utf-8"))["datasets"]
        self.assertEqual([(p["genetic_code"], p["genetic_code_source"]) for p in profiles],
                         [(4, "command_line"), (11, "default")])
        result = annostat("compare", "--genbank-genome", "P", plain, "--genome", "Q", self.fasta, self.gff,
                          "--genetic-code", "R", "4", "-o", self.root / "bad")
        self.assertEqual(result.returncode, 2)
        self.assertIn("--genetic-code label does not match an input: R", result.stderr)


if __name__ == "__main__":
    unittest.main()
