import contextlib
import io
import json
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]


def calculate(template, *args):
    calculator = str(ROOT / "prs_calculation.py")
    vcf = ROOT / "test" / f"NA12718.{template}.vcf"
    argv = [calculator, *args, str(ROOT / "template_tsv" / f"{template}.tsv"), str(vcf)]
    stdout, stderr = io.StringIO(), io.StringIO()
    with patch.object(sys, "argv", argv), contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        results = runpy.run_path(calculator, run_name="__main__")
    return stdout.getvalue(), stderr.getvalue(), results


class JsonOutputTest(unittest.TestCase):
    def test_json_preserves_scores_and_output(self):
        for template in ("BCAC_309_hg38", "OCAC_36_hg38"):
            for no_vcf in (True, False):
                with self.subTest(template=template, no_vcf=no_vcf), tempfile.TemporaryDirectory() as directory:
                    output = Path(directory) / "out.vcf"
                    report = Path(directory) / "out.json"
                    args = ["-o", str(output), "--dec_places", "1"]
                    if no_vcf:
                        args.append("--novcf")
                    before, before_errors, baseline = calculate(template, *args)
                    before_vcf = None if no_vcf else output.read_bytes()
                    self.assertFalse(report.exists())
                    after, after_errors, exported = calculate(template, *args, "--json_output", str(report))
                    self.assertEqual((before, before_errors), (after, after_errors))
                    self.assertEqual(output.exists(), not no_vcf)
                    if not no_vcf:
                        self.assertEqual(output.read_bytes(), before_vcf)
                    data = json.loads(report.read_text(encoding="utf-8"))
                    self.assertEqual(data["output_vcf"], None if no_vcf else str(output))
                    for metric, variable in (("raw", "PRS_SUM"), ("z_score", "ZSCORE"), ("percentile", "PERC")):
                        for key, suffix in (("value", ""), ("min", "_MIN"), ("max", "_MAX")):
                            name = variable + suffix
                            self.assertEqual(exported[name], baseline[name])
                            self.assertEqual(data["prs"][metric][key], baseline[name])
                    self.assertNotEqual(data["prs"]["raw"]["value"], round(baseline["PRS_SUM"], 1))
                    self.assertEqual(data["imputation"]["count"], len(baseline["FOUND"]) - baseline["nvalid"])
                    imputed = data["imputation"]["variants"]
                    indices = [i for i, found in enumerate(baseline["FOUND"])
                               if not found or baseline["DP"][i] < baseline["MINDP"]]
                    self.assertEqual(len(imputed), len(indices))
                    ancestry_index = baseline["ANCS"].index(baseline["ANC"])
                    for entry, i in zip(imputed, indices):
                        locus = baseline["REF_VARS"][i]
                        self.assertEqual(entry["dosage"], 2 * baseline["AFS"][locus][ancestry_index])
                        reason = "low_depth" if baseline["FOUND"][i] else "not_genotyped"
                        self.assertEqual(entry["reason"], reason)

    def test_explicit_ancestry_skips_check(self):
        with tempfile.TemporaryDirectory() as directory:
            report = Path(directory) / "out.json"
            calculate("BCAC_309_hg38", "--novcf", "--anc", "EUR", "--json_output", str(report))
            data = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(data["ancestry"], {"assigned": "EUR", "check": None})
