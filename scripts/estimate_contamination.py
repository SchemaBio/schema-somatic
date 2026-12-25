#!/usr/bin/env python3
"""Estimate cross-sample DNA contamination from B-allele frequency (BAF) of SNV VCF sites.

Primary input:
  SNV module VCF (e.g., SubSNV filtered_vcf). Evaluates biallelic autosomal SNVs with
  sufficient depth (DP >= --min-dp):
    1. Homozygous-ALT germline SNPs (AF >= 0.85): in an uncontaminated sample,
       REF read fraction equals sequencing error (~0.001). Under contamination fraction alpha
       from an unrelated individual carrying REF at frequency (1 - p), expected REF fraction
       is alpha * (1 - p) + eps. Uses trimmed sites (dropping top/bottom 10% when n >= 10)
       to resist local mapping/copy-number outliers; applies population-weighted MLE when
       INFO/POPAF is available, or factor 2x (average 1 - p = 0.5) otherwise.
    2. Heterozygous germline SNPs (0.25 <= AF <= 0.75): reports BAF median, IQR, and MAD
       as secondary QC indicators.

Pair-mode supplement:
  Because propose_variants skips inactive germline regions by default in paired mode,
  the SNV VCF alone may contain too few (< --min-hom-sites) homozygous-ALT germline SNPs.
  When --supplement-sites-tsv (from pair_concordance.py) is provided and VCF hom-ALT sites
  are insufficient, normal-confirmed germline BAF sites are merged automatically at zero
  extra BAM I/O cost.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

AUTOSOME_RE = re.compile(r"^([1-9]|1[0-9]|2[0-2])$")


def open_text_read(path: Path):
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def is_autosome(chrom: str) -> bool:
    base = chrom[3:] if chrom.startswith("chr") else chrom
    return bool(AUTOSOME_RE.match(base))


def median(vals: List[float]) -> Optional[float]:
    if not vals:
        return None
    s = sorted(vals)
    n = len(s)
    mid = n // 2
    return s[mid] if n % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])


def quantile(vals: List[float], q: float) -> Optional[float]:
    if not vals:
        return None
    s = sorted(vals)
    idx = q * (len(s) - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return s[lo]
    return s[lo] + (idx - lo) * (s[hi] - s[lo])


def parse_vcf_baf_sites(
    vcf_path: Path,
    sample_override: Optional[str],
    min_dp: int,
    hom_min_af: float,
    het_min_af: float,
    het_max_af: float,
) -> Tuple[str, List[Dict], List[Dict]]:
    header_tumor: Optional[str] = None
    sample_idx = 0
    sample_name = sample_override or "tumor"

    hom_sites: List[Dict] = []
    het_sites: List[Dict] = []

    with open_text_read(vcf_path) as fh:
        for line in fh:
            if line.startswith("##tumor_sample="):
                header_tumor = line[len("##tumor_sample=") :].strip()
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\r\n").split("\t")
                samples = cols[9:] if len(cols) > 9 else []
                target = sample_override or header_tumor
                if target and target in samples:
                    sample_idx = samples.index(target)
                    sample_name = target
                elif samples:
                    sample_idx = 0
                    sample_name = samples[0]
                continue

            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom, pos_s, _vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
            if not is_autosome(chrom):
                continue
            if len(ref) != 1 or "," in alt or len(alt) != 1:
                continue

            fmt = cols[8].split(":")
            s_col = cols[9 + sample_idx] if (9 + sample_idx) < len(cols) else cols[9]
            sd = dict(zip(fmt, s_col.split(":")))
            ad_raw = sd.get("AD", "")
            if not ad_raw or ad_raw == ".":
                continue
            try:
                ad = [int(x) for x in ad_raw.split(",")[:2]]
            except ValueError:
                continue
            if len(ad) < 2:
                continue
            ref_ad, alt_ad = ad[0], ad[1]
            dp = ref_ad + alt_ad
            if dp < min_dp:
                continue
            af = alt_ad / dp

            pop_af: Optional[float] = None
            m = re.search(r"(?:^|;)POPAF=([^;]+)", cols[7])
            if m:
                try:
                    neg_log10 = float(m.group(1).split(",")[0])
                    if math.isfinite(neg_log10) and neg_log10 < 5.5:
                        val = 10.0 ** (-neg_log10)
                        if 0.01 <= val <= 0.99:
                            pop_af = val
                except ValueError:
                    pass

            rec = {
                "chrom": chrom,
                "pos": int(pos_s),
                "ref": ref,
                "alt": alt,
                "dp": dp,
                "ref_ad": ref_ad,
                "alt_ad": alt_ad,
                "baf": af,
                "ref_frac": ref_ad / dp,
                "pop_af": pop_af,
                "origin": "snv_vcf",
            }
            if af >= hom_min_af:
                hom_sites.append(rec)
            elif het_min_af <= af <= het_max_af:
                het_sites.append(rec)

    return sample_name, hom_sites, het_sites


def load_supplement_sites(
    tsv_path: Path,
    min_dp: int,
    hom_min_af: float,
    het_min_af: float,
    het_max_af: float,
) -> Tuple[List[Dict], List[Dict]]:
    hom_sites: List[Dict] = []
    het_sites: List[Dict] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = row.get("chrom", "")
            if not is_autosome(chrom):
                continue
            try:
                pos = int(row["pos"])
                tdp = int(row["tumor_dp"])
                tref = int(row["tumor_ref"])
                talt = int(row["tumor_alt"])
            except (KeyError, ValueError):
                continue
            if tdp < min_dp:
                continue
            taf = talt / tdp
            norm_gt = row.get("normal_gt", "")
            rec = {
                "chrom": chrom,
                "pos": pos,
                "ref": row.get("ref", ""),
                "alt": row.get("alt", ""),
                "dp": tdp,
                "ref_ad": tref,
                "alt_ad": talt,
                "baf": taf,
                "ref_frac": tref / tdp,
                "pop_af": None,
                "origin": "pair_germline_baf",
            }
            if norm_gt == "1/1" and taf >= hom_min_af:
                hom_sites.append(rec)
            elif norm_gt == "0/1" and het_min_af <= taf <= het_max_af:
                het_sites.append(rec)
    return hom_sites, het_sites


def merge_unique_sites(primary: List[Dict], extra: List[Dict]) -> List[Dict]:
    seen = {(s["chrom"], s["pos"]) for s in primary}
    out = list(primary)
    for s in extra:
        key = (s["chrom"], s["pos"])
        if key not in seen:
            seen.add(key)
            out.append(s)
    return out


def estimate_from_hom_sites(
    hom_sites: List[Dict],
    base_error_rate: float,
    default_one_minus_p: float,
) -> Tuple[Optional[float], Dict]:
    if not hom_sites:
        return None, {
            "method": "none",
            "hom_alt_ref_frac_pooled": None,
            "hom_alt_ref_frac_trimmed": None,
            "hom_alt_ref_frac_median": None,
            "hom_alt_total_dp": 0,
            "hom_alt_total_ref": 0,
            "popaf_informed_sites": 0,
        }

    total_dp = sum(s["dp"] for s in hom_sites)
    total_ref = sum(s["ref_ad"] for s in hom_sites)
    pooled_ref_frac = total_ref / total_dp if total_dp > 0 else 0.0
    med_ref_frac = median([s["ref_frac"] for s in hom_sites])

    # Trim top/bottom 10% by ref_frac when >= 10 sites to protect against isolated CN/mapping artifacts.
    ordered = sorted(hom_sites, key=lambda s: s["ref_frac"])
    trim_k = len(ordered) // 10 if len(ordered) >= 10 else 0
    trimmed = ordered[trim_k : len(ordered) - trim_k] if trim_k > 0 else ordered

    trim_dp = sum(s["dp"] for s in trimmed)
    trim_ref = sum(s["ref_ad"] for s in trimmed)
    trim_ref_frac = trim_ref / trim_dp if trim_dp > 0 else 0.0

    pop_sites = [s for s in trimmed if s["pop_af"] is not None]
    if len(pop_sites) >= 10:
        num = sum(s["ref_ad"] - base_error_rate * s["dp"] for s in pop_sites)
        den = sum(s["dp"] * (1.0 - s["pop_af"]) for s in pop_sites)
        alpha = max(0.0, min(1.0, num / den)) if den > 0 else 0.0
        method = "popaf_weighted_hom_alt_baf"
    else:
        alpha = max(0.0, min(1.0, (trim_ref_frac - base_error_rate) / default_one_minus_p))
        method = "trimmed_hom_alt_baf"

    return alpha, {
        "method": method,
        "hom_alt_ref_frac_pooled": round(pooled_ref_frac, 6),
        "hom_alt_ref_frac_trimmed": round(trim_ref_frac, 6),
        "hom_alt_ref_frac_median": round(med_ref_frac, 6) if med_ref_frac is not None else None,
        "hom_alt_total_dp": total_dp,
        "hom_alt_total_ref": total_ref,
        "popaf_informed_sites": len(pop_sites),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Estimate DNA contamination using BAF from SNV VCF.")
    parser.add_argument("-i", "--vcf", required=True, type=Path, help="Input SNV VCF (.vcf/.vcf.gz)")
    parser.add_argument("--sample", help="Tumor sample name override")
    parser.add_argument(
        "--supplement-sites-tsv",
        type=Path,
        help="Optional germline BAF sites TSV (e.g. from pair_concordance.py) used when VCF hom-ALT sites < --min-hom-sites",
    )
    parser.add_argument("--min-dp", type=int, default=30, help="Min read depth per BAF site (default: 30)")
    parser.add_argument("--hom-min-af", type=float, default=0.85, help="Min AF for hom-ALT germline SNP (default: 0.85)")
    parser.add_argument("--het-min-af", type=float, default=0.25, help="Min AF for het germline SNP (default: 0.25)")
    parser.add_argument("--het-max-af", type=float, default=0.75, help="Max AF for het germline SNP (default: 0.75)")
    parser.add_argument("--min-hom-sites", type=int, default=20, help="Min VCF hom-ALT sites before using supplement (default: 20)")
    parser.add_argument("--min-sites-warn", type=int, default=10, help="Min hom-ALT sites for confident call (default: 10)")
    parser.add_argument("--base-error-rate", type=float, default=0.001, help="Expected baseline sequencing error rate (default: 0.001)")
    parser.add_argument("--default-ref-freq", type=float, default=0.5, help="Default (1 - pop_af) when POPAF is absent (default: 0.5)")
    parser.add_argument("--warn-threshold", type=float, default=0.02, help="Contamination fraction WARN threshold (default: 0.02)")
    parser.add_argument("--fail-threshold", type=float, default=0.05, help="Contamination fraction HIGH_CONTAMINATION threshold (default: 0.05)")
    parser.add_argument("--output-json", required=True, type=Path, help="Output JSON summary")
    parser.add_argument("--output-tsv", required=True, type=Path, help="Output BAF sites TSV")
    args = parser.parse_args()

    sample_name, vcf_hom, vcf_het = parse_vcf_baf_sites(
        args.vcf, args.sample, args.min_dp, args.hom_min_af, args.het_min_af, args.het_max_af
    )

    source = "snv_vcf"
    hom_sites = vcf_hom
    het_sites = vcf_het

    if len(vcf_hom) < args.min_hom_sites and args.supplement_sites_tsv is not None and args.supplement_sites_tsv.is_file():
        sup_hom, sup_het = load_supplement_sites(
            args.supplement_sites_tsv, args.min_dp, args.hom_min_af, args.het_min_af, args.het_max_af
        )
        if sup_hom or sup_het:
            hom_sites = merge_unique_sites(vcf_hom, sup_hom)
            het_sites = merge_unique_sites(vcf_het, sup_het)
            source = "snv_vcf+pair_germline_baf" if vcf_hom else "pair_germline_baf"

    alpha, hom_metrics = estimate_from_hom_sites(hom_sites, args.base_error_rate, args.default_ref_freq)

    het_bafs = [s["baf"] for s in het_sites]
    het_med = median(het_bafs)
    het_q25 = quantile(het_bafs, 0.25)
    het_q75 = quantile(het_bafs, 0.75)
    het_iqr = (het_q75 - het_q25) if (het_q25 is not None and het_q75 is not None) else None
    het_mad = median([abs(x - het_med) for x in het_bafs]) if het_med is not None else None

    if len(hom_sites) < args.min_sites_warn or alpha is None:
        status = "LOW_SITES"
    elif alpha >= args.fail_threshold:
        status = "HIGH_CONTAMINATION"
    elif alpha >= args.warn_threshold:
        status = "WARN"
    else:
        status = "PASS"

    report = {
        "sample": sample_name,
        "status": status,
        "source": source,
        "contamination": round(alpha, 6) if alpha is not None else None,
        "contamination_pct": round(alpha * 100.0, 4) if alpha is not None else None,
        "vcf_hom_alt_sites": len(vcf_hom),
        "vcf_het_sites": len(vcf_het),
        "hom_alt_sites": len(hom_sites),
        "het_sites": len(het_sites),
        **hom_metrics,
        "het_baf_median": round(het_med, 6) if het_med is not None else None,
        "het_baf_iqr": round(het_iqr, 6) if het_iqr is not None else None,
        "het_baf_mad": round(het_mad, 6) if het_mad is not None else None,
        "thresholds": {
            "min_dp": args.min_dp,
            "min_sites_warn": args.min_sites_warn,
            "base_error_rate": args.base_error_rate,
            "warn_threshold": args.warn_threshold,
            "fail_threshold": args.fail_threshold,
        },
    }

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
    fields = ["site_class", "origin", "chrom", "pos", "ref", "alt", "dp", "ref_ad", "alt_ad", "baf", "ref_frac", "pop_af"]
    with args.output_tsv.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for cls, lst in (("HOM_ALT", hom_sites), ("HET", het_sites)):
            for s in lst:
                writer.writerow(
                    {
                        "site_class": cls,
                        "origin": s["origin"],
                        "chrom": s["chrom"],
                        "pos": s["pos"],
                        "ref": s["ref"],
                        "alt": s["alt"],
                        "dp": s["dp"],
                        "ref_ad": s["ref_ad"],
                        "alt_ad": s["alt_ad"],
                        "baf": f"{s['baf']:.6f}",
                        "ref_frac": f"{s['ref_frac']:.6f}",
                        "pop_af": "" if s["pop_af"] is None else f"{s['pop_af']:.6f}",
                    }
                )


if __name__ == "__main__":
    main()
