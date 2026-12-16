import csv
import gzip
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from decimal import Decimal
from types import SimpleNamespace

from asfate import cli, genomes
from asfate.annotate import accepted
from asfate.inf_as_ko import HERE, Predictor, self_test

BASE = Path(__file__).resolve().parent.parent
EXAMPLES = BASE / "examples"


class Interface(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)

    def predict(self, file, dest, *extras, ok=True):
        log = io.StringIO()
        with redirect_stdout(log), redirect_stderr(log):
            code = cli.main(["predict", "-i", str(file), "-o", str(dest), *map(str, extras)])
        self.assertEqual(code, 0 if ok else 2, log.getvalue())
        if ok:
            return json.loads((dest/"run.json").read_text(encoding="utf-8"))
        return log.getvalue()

    def test_01_self_test(self):
        qa = self_test()
        self.assertEqual(qa["validation_MAGs_replayed"], 767)
        self.assertLess(qa["max_probability_error"], 1e-10)

    def test_02_sparse_and_full(self):
        m1 = self.predict(EXAMPLES/"example_KO.tsv.gz", self.d/"full", "--strict-ko")
        m2 = self.predict(EXAMPLES/"example_sparse_KO.tsv.gz", self.d/"sparse")
        self.assertEqual(m1["classes"], {"Loss": 1, "Uncertain": 1, "Enriched": 1})
        self.assertEqual(m1["outputs_sha256"], m2["outputs_sha256"])
        self.assertGreater(len(m2["added_zero_KOs"]), 0)
        self.assertEqual(m1["added_zero_KOs"], [])
        self.assertFalse((self.d/"full/genome_qc.tsv").exists())

    def test_03_transpose_duplicate_extra_prefix_order_and_ids(self):
        a, b = self.d/"features.csv", self.d/"transposed.tsv.gz"
        a.write_text("Genome_ID,K00005,ko:K00003,KEGG::K00003,K99999\nsample_B,0,0,1,1\nsample_A,1,0,0,0\n",
                     encoding="utf8")
        with gzip.open(b, "wt", encoding="utf-8") as f:
            f.write("KO\tsample_B\tsample_A\nK00003\t1\t0\nK00005\t0\t1\n")
        x = self.predict(a, self.d/"a")
        y = self.predict(b, self.d/"b")
        self.assertEqual(x["outputs_sha256"], y["outputs_sha256"])
        self.assertEqual(x["ignored_extra_KOs"], ["K99999"])
        self.assertEqual(x["duplicate_KOs_merged_by_OR"], {"K00003": 2})
        self.assertEqual(y["input_orientation"], "columns")
        with gzip.open(self.d/"a/KO_matrix.tsv.gz", "rt") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        self.assertEqual(rows[0][1:], Predictor().names)
        self.assertEqual(rows[1][:4], ["sample_B","1","0","0"])
        self.assertEqual(rows[2][:4], ["sample_A","0","0","1"])

    def test_04_invalid_matrices_never_publish(self):
        for sample in ["g,NA", "g,", "g,2", "g,0.5", "g,1\ng,0", "g,1,1", "g,1\ng2,"]:
            src = self.d/"bad.csv"
            src.write_text("Genome_ID,K00003\n"+sample+"\n", encoding="utf8")
            self.predict(src, self.d/"result", "--batch-size", "1", ok=False)
            self.assertFalse((self.d/"result").exists())
        src.write_text("Genome_ID,K99999\ng,1\n", encoding="utf8")
        self.assertIn("no recognized", self.predict(src, self.d/"result", ok=False))
        self.predict(EXAMPLES/"example_sparse_KO.tsv.gz", self.d/"result", "--strict-ko", ok=False)

    def test_05_assemblies_and_missing_profiles(self):
        a, b = self.d/"one.fasta", self.d/"two.fna.gz"
        a.write_text(">a\nACGTT\n>b\nATGNN\n", encoding="ascii")
        with gzip.open(b, "wt") as f:
            f.write(">c\nctgat\n")
        self.assertEqual([g for g, _ in genomes.assemblies(self.d)], ["one","two"])
        self.assertEqual(list(genomes.sequences(a)), [b"ACGTT",b"ATGNN"])
        self.assertEqual(list(genomes.sequences(b)), [b"CTGAT"])
        self.assertEqual(genomes.mode_for(a), "fasta")
        (self.d/"ko_list").write_text("knum\tthreshold\tscore_type\nK00003\t10\tfull\n")
        self.assertIn("lack curated thresholds", self.predict(a, self.d/"out", "--db", self.d, ok=False))
        (self.d/"one.fa").write_text(">d\nACGT\n")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            genomes.assemblies(self.d)
        a.write_text(">protein\nMKTELPVE\n")
        with self.assertRaisesRegex(ValueError, "non-DNA"):
            list(genomes.dna_records(a, {"Contigs": 0, "Bases": 0}))

    def test_06_input_and_completed_results_are_protected(self):
        path = self.d/"dest"
        path.mkdir()
        (path/"existing.txt").write_text("preserve")
        self.predict(EXAMPLES/"example_KO.tsv.gz", path, ok=False)
        self.assertEqual((path/"existing.txt").read_text(), "preserve")
        self.assertEqual(len(list(path.iterdir())), 1)

    def test_07_full_cli_replay(self):
        self.predict(HERE/"tests/validation_KO.tsv.gz",self.d/"replay","--strict-ko")
        def read(path):
            with path.open(encoding="utf8") as stream:
                return list(csv.DictReader(stream, delimiter="\t"))
        expected = read(HERE/"tests/validation_expected.tsv")
        observed = read(self.d/"replay/predictions.tsv")
        self.assertEqual(len(observed), len(expected))
        for p, q in zip(expected, observed):
            self.assertEqual(p["Genome_ID"], q["Genome_ID"])
            self.assertEqual(p["Predicted_class"], q["Predicted_class"])
            self.assertLess(abs(float(p["P_Enriched"])-float(q["P_Enriched"])), 1e-10)

    @unittest.skipUnless(os.getenv("ASFATE_TEST_GENOMES") and os.getenv("ASFATE_DB"),
                         "Set ASFATE_TEST_GENOMES and ASFATE_DB for the local FASTA test")
    def test_08_real_fasta_roundtrip(self):
        first = self.predict(os.environ["ASFATE_TEST_GENOMES"], self.d/"fa", "--strict-db")
        second = self.predict(self.d/"fa/KO_matrix.tsv.gz", self.d/"ko", "--strict-ko")
        for name in ("predictions.tsv", "prediction_details.tsv", "KO_matrix.tsv.gz"):
            self.assertEqual(first["outputs_sha256"][name], second["outputs_sha256"][name])

    def test_09_native_filter_and_one_decimal_screen(self):
        calls = []
        def strict(hit, threshold, factor, kind, return_failed_threshold):
            calls.append((factor, kind, return_failed_threshold))
            if hit.score >= threshold:
                return threshold, hit.score, 1e-9
        def h(name, score, included=True):
            return SimpleNamespace(name=name, included=included, reported=True, score=score,
                                   best_domain=SimpleNamespace(score=99.55))
        hits = [h(b"not_included", 99.0, False), h(b"below", 10.01),
                h(b"rounded_below", 10.04), h(b"pass", 10.08)]
        result = list(accepted(hits, "K00003", Decimal("10.03"), "full", strict, False))
        self.assertEqual(result, ["pass"])
        self.assertEqual(calls, [(1.0, "full", False)] * 3)
        self.assertEqual(list(accepted([h("one", 10.0)], "K28504", Decimal("99.0"),
                                      "domain", None, True)), ["one"])


if __name__ == "__main__":
    unittest.main()
