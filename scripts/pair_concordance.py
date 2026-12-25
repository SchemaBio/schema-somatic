#!/usr/bin/env python3
"""Lightweight Tumor-Normal Paired Sample Concordance Checker.

Verifies that paired tumor and normal BAMs originate from the same individual
without requiring external SNP databases (works on any cancer panel or WES,
GRCh37 or GRCh38).

Strategy:
  1. Evenly subsamples autosomal intervals from the target BED up to --max-bases
     (default 150 kb across all autosomes), keeping bcftools mpileup runtime to
     ~5-10 seconds even on 1500x-2000x panels.
  2. Optionally adds candidate germline SNP coordinates from --snv-vcf.
  3. Runs bcftools mpileup + call jointly on normal and tumor BAMs, then compares
     high-depth biallelic autosomal SNP genotypes (hom-ALT, het, and AF Pearson r).
  4. Emits a JSON summary and per-site TSV (reusable by estimate_contamination.py
     when propose_variants skipped inactive germline regions).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

AUTOSOME_RE = re.compile(r"^([1-9]|1[0-9]|2[0-2])$")


def detect_fasta_chr_prefix(fasta: str) -> bool:
    fai = Path(fasta + ".fai")
    if fai.is_file():
        with fai.open("r", encoding="utf-8") as fh:
            first = fh.readline().split("\t", 1)[0].strip()
            return first.startswith("chr")
    with open(fasta, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].strip().split()[0].startswith("chr")
    return False


def norm_autosome(chrom: str, use_chr: bool) -> Optional[str]:
    base = chrom[3:] if chrom.startswith("chr") else chrom
    if not AUTOSOME_RE.match(base):
        return None
    return f"chr{base}" if use_chr else base


def load_and_subsample_bed(bed_path: Path, use_chr: bool, max_bases: int) -> List[Tuple[str, int, int]]:
    intervals: List[Tuple[str, int, int]] = []
    with bed_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(("#", "track", "browser")):
                continue
            cols = s.split("\t")
            if len(cols) < 3:
                continue
            chrom = norm_autosome(cols[0], use_chr)
            if chrom is None:
                continue
            start, end = int(cols[1]), int(cols[2])
            if end <= start:
                end = start + 1
            intervals.append((chrom, start, end))

    if not intervals:
        return []

    total_bases = sum(e - s for _, s, e in intervals)
    if max_bases <= 0 or total_bases <= max_bases:
        return intervals

    # Uniformly stride across all intervals so every autosome is proportionally sampled.
    n = len(intervals)
    target_n = max(1, int(n * (max_bases / total_bases)))
    step = n / target_n
    sampled: List[Tuple[str, int, int]] = []
    acc = 0.0
    used_bases = 0
    while int(acc) < n and used_bases < max_bases:
        iv = intervals[int(acc)]
        sampled.append(iv)
        used_bases += iv[2] - iv[1]
        acc += step
    return sampled


def extract_vcf_germline_regions(vcf_path: Path, use_chr: bool, limit: int = 500) -> List[Tuple[str, int, int]]:
    regions: List[Tuple[str, int, int]] = []
    opener = gzip.open if vcf_path.suffix in {".gz", ".bgz"} else open
    with opener(vcf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            if len(cols[3]) != 1 or "," in cols[4] or len(cols[4]) != 1:
                continue
            flt = cols[6]
            info = cols[7]
            if "germline" not in flt and "POPAF=" not in info:
                continue
            if "germline" not in flt:
                # Only keep common population SNPs (POPAF < 2.0 => AF > 0.01)
                m = re.search(r"(?:^|;)POPAF=([^;]+)", info)
                if not m:
                    continue
                try:
                    if float(m.group(1).split(",")[0]) >= 2.0:
                        continue
                except ValueError:
                    continue
            chrom = norm_autosome(cols[0], use_chr)
            if chrom is None:
                continue
            pos = int(cols[1])
            regions.append((chrom, pos - 1, pos))
            if len(regions) >= limit:
                break
    return regions


def merge_regions(regions: List[Tuple[str, int, int]]) -> List[Tuple[str, int, int]]:
    if not regions:
        return []
    regions.sort()
    merged: List[Tuple[str, int, int]] = [regions[0]]
    for c, s, e in regions[1:]:
        lc, ls, le = merged[-1]
        if c == lc and s <= le:
            merged[-1] = (lc, ls, max(le, e))
        else:
            merged.append((c, s, e))
    return merged


def call_gt(af: float, hom_min: float = 0.85, het_min: float = 0.20, het_max: float = 0.80, ref_max: float = 0.05) -> str:
    if af >= hom_min:
        return "1/1"
    if het_min <= af <= het_max:
        return "0/1"
    if af <= ref_max:
        return "0/0"
    return "./."


def pearson_r(xs: List[float], ys: List[float]) -> Optional[float]:
    n = len(xs)
    if n < 3:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx <= 1e-12 or vy <= 1e-12:
        return None
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return cov / math.sqrt(vx * vy)


def run_joint_pileup(
    normal_bam: str,
    tumor_bam: str,
    fasta: str,
    regions_bed: str,
    threads: int,
    max_dp: int,
    min_dp: int,
) -> List[Dict]:
    mpileup_cmd = [
        "bcftools",
        "mpileup",
        "-f",
        fasta,
        "-R",
        regions_bed,
        "-q",
        "20",
        "-Q",
        "20",
        "-d",
        str(max_dp),
        "--skip-indels",
        "-a",
        "FORMAT/AD,FORMAT/DP",
        "--threads",
        str(threads),
        normal_bam,
        tumor_bam,
    ]
    call_cmd = [
        "bcftools",
        "call",
        "-mv",
        "--threads",
        str(threads),
        "-Ov",
    ]
    p1 = subprocess.Popen(mpileup_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(call_cmd, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert p1.stdout is not None
    p1.stdout.close()

    sites: List[Dict] = []
    assert p2.stdout is not None
    for line in p2.stdout:
        if line.startswith("#"):
            continue
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) < 11:
            continue
        chrom, pos_s, _vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
        if len(ref) != 1 or "," in alt or len(alt) != 1:
            continue
        fmt = cols[8].split(":")
        nd = dict(zip(fmt, cols[9].split(":")))
        td = dict(zip(fmt, cols[10].split(":")))
        try:
            nad = [int(x) for x in nd.get("AD", "0,0").split(",")[:2]]
            tad = [int(x) for x in td.get("AD", "0,0").split(",")[:2]]
        except ValueError:
            continue
        if len(nad) < 2 or len(tad) < 2:
            continue
        ndp = nad[0] + nad[1]
        tdp = tad[0] + tad[1]
        if ndp < min_dp or tdp < min_dp:
            continue
        naf = nad[1] / ndp
        taf = tad[1] / tdp
        ngt = call_gt(naf)
        tgt = call_gt(taf)
        if ngt == "./." or tgt == "./.":
            continue
        if ngt == "0/0" and tgt == "0/0":
            continue
        sites.append(
            {
                "chrom": chrom,
                "pos": int(pos_s),
                "ref": ref,
                "alt": alt,
                "normal_gt": ngt,
                "normal_dp": ndp,
                "normal_ref": nad[0],
                "normal_alt": nad[1],
                "normal_af": round(naf, 6),
                "tumor_gt": tgt,
                "tumor_dp": tdp,
                "tumor_ref": tad[0],
                "tumor_alt": tad[1],
                "tumor_af": round(taf, 6),
                "concordant": "true" if ngt == tgt else "false",
            }
        )

    stderr = p2.stderr.read() if p2.stderr else ""
    p2.wait()
    p1.wait()
    if p2.returncode != 0:
        print(f"Error running bcftools mpileup/call: {stderr}", file=sys.stderr)
        sys.exit(1)
    return sites


def main() -> None:
    parser = argparse.ArgumentParser(description="Lightweight tumor-normal paired concordance check.")
    parser.add_argument("--tumor-bam", required=True, help="Indexed tumor BAM")
    parser.add_argument("--normal-bam", required=True, help="Indexed normal BAM")
    parser.add_argument("--fasta", required=True, help="Reference FASTA")
    parser.add_argument("--bed", type=Path, help="Optional target BED file")
    parser.add_argument("--snv-vcf", type=Path, help="Optional SNV VCF to include candidate germline sites")
    parser.add_argument("--tumor-sample", default="tumor", help="Tumor sample label")
    parser.add_argument("--normal-sample", default="normal", help="Normal sample label")
    parser.add_argument("--max-bases", type=int, default=150000, help="Max BED bases to sample (default: 150000)")
    parser.add_argument("--min-dp", type=int, default=30, help="Min depth in both BAMs (default: 30)")
    parser.add_argument("--max-dp", type=int, default=200, help="Max bcftools mpileup depth (default: 200)")
    parser.add_argument("--threads", type=int, default=2, help="Threads for bcftools (default: 2)")
    parser.add_argument("--min-sites", type=int, default=10, help="Min informative germline sites for PASS (default: 10)")
    parser.add_argument("--match-threshold", type=float, default=0.90, help="Min germline concordance for MATCHED (default: 0.90)")
    parser.add_argument("--warn-threshold", type=float, default=0.75, help="Min germline concordance for WARN (default: 0.75)")
    parser.add_argument("--output-json", required=True, type=Path, help="Output JSON report")
    parser.add_argument("--output-tsv", required=True, type=Path, help="Output per-site TSV")
    args = parser.parse_args()

    use_chr = detect_fasta_chr_prefix(args.fasta)
    regions: List[Tuple[str, int, int]] = []
    if args.bed is not None and args.bed.is_file():
        regions.extend(load_and_subsample_bed(args.bed, use_chr, args.max_bases))
    if args.snv_vcf is not None and args.snv_vcf.is_file():
        regions.extend(extract_vcf_germline_regions(args.snv_vcf, use_chr))
    regions = merge_regions(regions)

    sampled_bases = sum(e - s for _, s, e in regions)
    sites: List[Dict] = []
    if regions:
        with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp:
            for c, s, e in regions:
                tmp.write(f"{c}\t{s}\t{e}\n")
            bed_tmp = tmp.name
        try:
            sites = run_joint_pileup(
                args.normal_bam,
                args.tumor_bam,
                args.fasta,
                bed_tmp,
                args.threads,
                args.max_dp,
                args.min_dp,
            )
        finally:
            if os.path.exists(bed_tmp):
                os.remove(bed_tmp)

    # Normal germline sites (normal is 0/1 or 1/1): primary metric, unaffected by somatic mutations.
    norm_germ = [s for s in sites if s["normal_gt"] in {"0/1", "1/1"}]
    norm_germ_conc = sum(1 for s in norm_germ if s["normal_gt"] == s["tumor_gt"])

    hom_sites = [s for s in norm_germ if s["normal_gt"] == "1/1"]
    hom_conc = sum(1 for s in hom_sites if s["tumor_gt"] == "1/1")

    het_sites = [s for s in norm_germ if s["normal_gt"] == "0/1"]
    het_conc = sum(1 for s in het_sites if s["tumor_gt"] == "0/1")

    sym_conc = sum(1 for s in sites if s["normal_gt"] == s["tumor_gt"])
    r_val = pearson_r([s["normal_af"] for s in sites], [s["tumor_af"] for s in sites])

    germ_rate = (norm_germ_conc / len(norm_germ)) if norm_germ else None
    hom_rate = (hom_conc / len(hom_sites)) if hom_sites else None
    het_rate = (het_conc / len(het_sites)) if het_sites else None
    sym_rate = (sym_conc / len(sites)) if sites else None

    if len(norm_germ) < args.min_sites:
        status = "INSUFFICIENT_SITES"
        is_matched = None
    elif (
        germ_rate is not None
        and germ_rate >= args.match_threshold
        and (r_val is None or r_val >= 0.85)
        and (hom_rate is None or len(hom_sites) < 5 or hom_rate >= args.match_threshold)
    ):
        status = "MATCHED"
        is_matched = True
    elif germ_rate is not None and germ_rate >= args.warn_threshold:
        status = "WARN"
        is_matched = False
    else:
        status = "MISMATCH"
        is_matched = False

    report = {
        "tumor_sample": args.tumor_sample,
        "normal_sample": args.normal_sample,
        "status": status,
        "is_matched": is_matched,
        "sampled_regions": len(regions),
        "sampled_bases": sampled_bases,
        "min_dp": args.min_dp,
        "normal_germline_sites": len(norm_germ),
        "normal_germline_concordant": norm_germ_conc,
        "normal_germline_concordance": round(germ_rate, 6) if germ_rate is not None else None,
        "hom_alt_sites": len(hom_sites),
        "hom_alt_concordant": hom_conc,
        "hom_alt_concordance": round(hom_rate, 6) if hom_rate is not None else None,
        "het_sites": len(het_sites),
        "het_concordant": het_conc,
        "het_concordance": round(het_rate, 6) if het_rate is not None else None,
        "symmetric_informative_sites": len(sites),
        "symmetric_concordant": sym_conc,
        "symmetric_concordance": round(sym_rate, 6) if sym_rate is not None else None,
        "af_pearson_r": round(r_val, 6) if r_val is not None else None,
        "thresholds": {
            "min_sites": args.min_sites,
            "match_threshold": args.match_threshold,
            "warn_threshold": args.warn_threshold,
        },
    }

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    tsv_fields = [
        "chrom",
        "pos",
        "ref",
        "alt",
        "normal_gt",
        "normal_dp",
        "normal_ref",
        "normal_alt",
        "normal_af",
        "tumor_gt",
        "tumor_dp",
        "tumor_ref",
        "tumor_alt",
        "tumor_af",
        "concordant",
    ]
    args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_tsv.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=tsv_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for s in sites:
            writer.writerow(s)


if __name__ == "__main__":
    main()
