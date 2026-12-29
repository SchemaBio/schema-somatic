import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/filter_somatic_vcf.py"
HEADER = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


class SolvusTest(unittest.TestCase):
    def test_invalid_late_record_preserves_existing_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, out, summary = root / "in.vcf", root / "out.vcf.gz", root / "summary.json"
            row = "1\t1\t.\tA\tT\t.\tPASS\tAD=95,5;VAF=0.05;NDP=0;F1R2=2;F2R1=3;STRAND=2,3;DUPLEX=0\n"
            source.write_text(HEADER + row + row.replace("NDP=0", "NDP=3"))
            out.write_bytes(b"previous result")
            summary.write_text("{}")
            result = subprocess.run([sys.executable, SCRIPT, "--mode", "solvus-single", "-i", source,
                                     "-o", out, "--summary", summary], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"tumor-only Solvus", result.stderr)
            self.assertEqual(out.read_bytes(), b"previous result")
            self.assertEqual(summary.read_text(), "{}")
            self.assertEqual(set(root.iterdir()), {source, out, summary})

    def test_rejects_reprocessing_empty_vcf(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, out, again = [Path(tmp) / n for n in ("in.vcf", "out.vcf.gz", "again.vcf")]
            source.write_text(HEADER)
            cmd = [sys.executable, SCRIPT, "--mode", "solvus-single"]
            subprocess.run([*cmd, "-i", source, "-o", out], check=True)
            result = subprocess.run([*cmd, "-i", out, "-o", again], capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"SB_REVIEW", result.stderr)
            self.assertFalse(again.exists())

    def test_recall_and_review_tiers(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, out, summary, hot = [Path(tmp) / n for n in ("in.vcf", "out.vcf", "s.json", "hot.vcf")]
            hot.write_text(HEADER + "1\t7\t.\tA\tT\t.\tPASS\t.\n")
            rows = [
                (5, .005, 2, "GERMLINE", 0), (5, .01, 2, "GERMLINE", 0),
                (5, .01, 0, "LOW_EV", 0), (4, .01, 2, "LOW_EV", 0),
                (5, .004, 2, "LOW_EV", 0), (1, .001, 0, "PASS", 0),
                (1, .001, 0, "LOW_EV", 0), (1, .001, 0, "LOW_EV", 1),
            ]
            source.write_text(HEADER + "".join(
                f"1\t{i}\t.\tA\tT\t.\t{label}\tAD=100,{ad};VAF={af};NDP=0;"
                f"F1R2={n};F2R1=3;STRAND=2,3;DUPLEX={dup}\n"
                for i, (ad, af, n, label, dup) in enumerate(rows, 1)))
            subprocess.run([sys.executable, SCRIPT, "--mode", "solvus-single", "-i", source,
                            "-o", out, "--summary", summary, "--hotspot-vcf", hot], check=True)
            calls = {int(l.split("\t")[1]): l for l in out.read_text().splitlines() if not l.startswith("#")}
            self.assertEqual(set(calls), {1, 2, 3, 6, 7, 8})
            self.assertEqual([i for i, l in calls.items() if l.endswith("=reserve")], [1, 3])
            self.assertIn("\tGERMLINE\t", calls[2])
            self.assertEqual(json.loads(summary.read_text())["counts"]["primary"], 4)
