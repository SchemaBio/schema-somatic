import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/filter_somatic_vcf.py"
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


class HotspotTest(unittest.TestCase):
    def test_hotspots_are_allele_specific_and_do_not_change_filter(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, catalog = root / "in.vcf", root / "catalog.vcf.gz"
            source.write_text(
                HEADER + "\tFORMAT\tT\n"
                "1\t20\t.\tAC\tGC,A,TC\t.\t.\tTLOD=8,1,0\tGT:AD\t0/1:99,5,1,0\n"
                "MT\t30\t.\tG\tC\t.\t.\tTLOD=-2\tGT:AD\t0/0:50,0\n"
                "1\t50\t.\tG\tC\t.\t.\t.\tGT:AD\t0/1:20,4\n"
            )
            with gzip.open(catalog, "wt") as fh:
                fh.write(
                    HEADER + "\n"
                    "chr1\t20\t.\tA\tG\t.\tPASS\t.\n"
                    "chr1\t20\t.\tAC\tA\t.\tLowQual\t.\n"
                    "chr1\t19\t.\tGA\tGT\t.\tPASS\t.\n"
                    "chrM\t30\t.\tG\tT,C\t.\t.\t.\n"
                )

            def run(input_file, output, annotate):
                cmd = [sys.executable, str(SCRIPT), "--mode", "single", "-i", str(input_file),
                       "-o", str(output), "--summary", str(root / "summary.json")]
                if annotate:
                    cmd += ["--hotspot-vcf", str(catalog)]
                subprocess.run(cmd, check=True)
                return [s.split("\t") for s in output.read_text().splitlines() if not s.startswith("#")]

            baseline = run(source, root / "baseline.vcf", False)
            marked = run(source, root / "marked.vcf", True)
            self.assertEqual([r[:7] + r[8:] for r in marked], [r[:7] + r[8:] for r in baseline])
            self.assertEqual([r[7].split(";")[-1] for r in marked],
                             ["HOTSPOT_ALT=1,0,1", "HOTSPOT_ALT=1", "HOTSPOT_ALT=0"])
            self.assertIn("weak_evidence", marked[1][6])
            self.assertEqual(json.loads((root / "summary.json").read_text())["hotspot_alt_count"], 3)
            again = run(root / "marked.vcf", root / "again.vcf", True)
            self.assertEqual(again, marked)
            self.assertEqual((root / "again.vcf").read_text().count("##INFO=<ID=HOTSPOT_ALT,"), 1)
