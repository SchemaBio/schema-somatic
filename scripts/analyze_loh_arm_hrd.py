#!/usr/bin/env python3
"""Integrated Chromosome Arm-Level CNV, Segment LOH/cnLOH, and HRD (GIS) Analyzer.

Pure Python stdlib (Python 3.9+), running directly on CNVkit (.cnr / .call.cns)
plus germline heterozygous SNP BAFs (from pair_concordance.sites.tsv and/or SNV VCF).

Outputs:
  1. <prefix>.arm_cnv.tsv / .arm_cnv.json:
     Chromosome arm-level gain/loss (1p..22q) using cytoBand centromere bounds
     (auto-loaded from cytoBand.bed.gz with built-in GRCh37/GRCh38 fallback).
  2. <prefix>.loh.tsv / .loh.json:
     Segment-level allele-specific copy number (major_cn, minor_cn), LOH, cnLOH,
     and allelic imbalance (AI) calls.
  3. <prefix>.hrd.json:
     Homologous Recombination Deficiency Genomic Instability Score
     (GIS = HRD-LOH + LST + TAI, standard threshold >= 42) with explicit panel
     coverage / SNP density confidence flags.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

AUTOSOMES = [str(i) for i in range(1, 23)]
AUTOSOME_SET = set(AUTOSOMES)
ACROCENTRIC_P = {"13", "14", "15", "21", "22"}

# Built-in fallback centromere (cent_start, cent_end) & chrom_len for GRCh37 / GRCh38.
DEFAULT_CYTO_BOUNDS: Dict[str, Dict[str, Tuple[int, int, int]]] = {
    "GRCh37": {
        "1": (121535434, 124535434, 249250621), "2": (92326171, 95326171, 243199373),
        "3": (90504854, 93504854, 198022430),   "4": (49660117, 52660117, 191154276),
        "5": (46405641, 49405641, 180915260),   "6": (58830166, 61830166, 171115067),
        "7": (58054331, 61054331, 159138663),   "8": (43838887, 46838887, 146364022),
        "9": (47367679, 50367679, 141213431),   "10": (39254935, 42254935, 135534747),
        "11": (51644205, 54644205, 135006516),  "12": (34856694, 37856694, 133851895),
        "13": (16000000, 19000000, 115169878),  "14": (16000000, 19000000, 107349540),
        "15": (17000000, 20000000, 102531392),  "16": (35335801, 38335801, 90354753),
        "17": (22263006, 25263006, 81195210),   "18": (15460898, 18460898, 78077248),
        "19": (24681782, 27681782, 59128983),   "20": (26369569, 29369569, 63025520),
        "21": (11288129, 14288129, 48129895),   "22": (13000000, 16000000, 51304566),
    },
    "GRCh38": {
        "1": (122026459, 125184587, 248956422), "2": (92188145, 94090557, 242193529),
        "3": (90772458, 93655574, 198295559),   "4": (49708100, 51743951, 190214555),
        "5": (46485900, 50059807, 181538259),   "6": (58553888, 59829934, 170805979),
        "7": (58169653, 60828234, 159345973),   "8": (44033744, 45877265, 145138636),
        "9": (43236167, 45518558, 138394717),   "10": (39686682, 41593521, 133797422),
        "11": (51078348, 54425074, 135086622),  "12": (34769407, 37185252, 133275309),
        "13": (16000000, 18051248, 114364328),  "14": (16000000, 18173523, 107043718),
        "15": (17000000, 19725254, 101991189),  "16": (36311158, 38280682, 90338345),
        "17": (22813679, 26885980, 83257441),   "18": (15460899, 20861206, 80373285),
        "19": (24498980, 27190874, 58617616),   "20": (26436232, 30038348, 64444167),
        "21": (10864560, 12915808, 46709983),   "22": (12954788, 15054318, 50818468),
    },
}


def norm_chrom(chrom: str) -> str:
    return chrom[3:] if chrom.startswith("chr") else chrom


def open_text(path: Path):
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def weighted_median(vals_weights: List[Tuple[float, float]]) -> Optional[float]:
    if not vals_weights:
        return None
    items = sorted((v, max(w, 1e-6)) for v, w in vals_weights)
    total = sum(w for _, w in items)
    half = total / 2.0
    acc = 0.0
    for v, w in items:
        acc += w
        if acc >= half:
            return v
    return items[-1][0]


def median(vals: List[float]) -> Optional[float]:
    if not vals:
        return None
    s = sorted(vals)
    n = len(s)
    m = n // 2
    return s[m] if n % 2 == 1 else 0.5 * (s[m - 1] + s[m])


def load_cyto_bounds(cytoband_bed: Optional[Path], assembly: str) -> Dict[str, Tuple[int, int, int]]:
    bounds = dict(DEFAULT_CYTO_BOUNDS.get(assembly, DEFAULT_CYTO_BOUNDS["GRCh37"]))
    if not cytoband_bed or not cytoband_bed.is_file():
        return bounds

    p_end: Dict[str, int] = {}
    q_start: Dict[str, int] = {}
    c_max: Dict[str, int] = defaultdict(int)
    with open_text(cytoband_bed) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 4:
                continue
            c = norm_chrom(cols[0])
            if c not in AUTOSOME_SET:
                continue
            s, e, band = int(cols[1]), int(cols[2]), cols[3]
            if e > c_max[c]:
                c_max[c] = e
            if band.startswith("p"):
                p_end[c] = max(p_end.get(c, 0), e)
            elif band.startswith("q"):
                q_start[c] = min(q_start.get(c, 10**12), s)

    for c in AUTOSOMES:
        if c in p_end and c in q_start and c in c_max:
            cs = min(p_end[c], q_start[c])
            ce = max(p_end[c], q_start[c])
            bounds[c] = (cs, ce, c_max[c])
    return bounds


def load_cnr(cnr_path: Path) -> Dict[str, List[Dict]]:
    by_c: Dict[str, List[Dict]] = defaultdict(list)
    with cnr_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = norm_chrom(row.get("chromosome", ""))
            if c not in AUTOSOME_SET:
                continue
            try:
                s, e = int(row["start"]), int(row["end"])
                l2 = float(row["log2"])
                w = float(row.get("weight") or 1.0)
                d = float(row.get("depth") or 0.0)
            except (KeyError, ValueError):
                continue
            if not math.isfinite(l2) or e <= s:
                continue
            by_c[c].append({"start": s, "end": e, "log2": l2, "weight": w, "depth": d, "gene": row.get("gene", "")})
    return by_c


def load_cns(cns_path: Path) -> Dict[str, List[Dict]]:
    by_c: Dict[str, List[Dict]] = defaultdict(list)
    with cns_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = norm_chrom(row.get("chromosome", ""))
            if c not in AUTOSOME_SET:
                continue
            try:
                s, e = int(row["start"]), int(row["end"])
                l2 = float(row["log2"])
                probes = int(float(row.get("probes") or 1))
                w = float(row.get("weight") or probes)
            except (KeyError, ValueError):
                continue
            if not math.isfinite(l2) or e <= s:
                continue
            cn_raw = row.get("cn")
            cn_int = int(cn_raw) if cn_raw not in (None, "", ".") else max(0, round(2.0 * (2.0 ** min(l2, 20.0))))
            by_c[c].append(
                {
                    "chrom": c,
                    "start": s,
                    "end": e,
                    "length": e - s,
                    "log2": l2,
                    "cn": cn_int,
                    "cn_exact": 2.0 * (2.0 ** min(l2, 20.0)),
                    "probes": probes,
                    "weight": w,
                }
            )
    for c in by_c:
        by_c[c].sort(key=lambda x: x["start"])
    return by_c


def load_het_snps(
    pair_tsv: Optional[Path],
    snv_vcf: Optional[Path],
    sample_override: Optional[str],
    min_dp: int,
) -> Tuple[Dict[str, List[Tuple[int, float, int]]], str]:
    """Load autosomal germline heterozygous SNP BAFs in tumor: chrom -> [(pos, baf, dp)]."""
    snps: Dict[str, List[Tuple[int, float, int]]] = defaultdict(list)
    seen = set()
    sources = []

    if pair_tsv and pair_tsv.is_file():
        n_added = 0
        with pair_tsv.open("r", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("normal_gt") != "0/1":
                    continue
                c = norm_chrom(row.get("chrom", ""))
                if c not in AUTOSOME_SET:
                    continue
                try:
                    pos = int(row["pos"])
                    tdp = int(row["tumor_dp"])
                    taf = float(row["tumor_af"])
                except (KeyError, ValueError):
                    continue
                if tdp < min_dp or (c, pos) in seen:
                    continue
                seen.add((c, pos))
                snps[c].append((pos, taf, tdp))
                n_added += 1
        if n_added > 0:
            sources.append("pair_concordance")

    if snv_vcf and snv_vcf.is_file():
        n_added = 0
        sample_idx = 0
        header_tumor: Optional[str] = None
        with open_text(snv_vcf) as fh:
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
                    continue
                cols = line.rstrip("\r\n").split("\t")
                if len(cols) < 10:
                    continue
                c = norm_chrom(cols[0])
                if c not in AUTOSOME_SET:
                    continue
                if len(cols[3]) != 1 or "," in cols[4] or len(cols[4]) != 1:
                    continue
                pos = int(cols[1])
                if (c, pos) in seen:
                    continue
                fmt = cols[8].split(":")
                # In pair mode, prefer normal-confirmed het; in single mode, use germline/POPAF or 0.15..0.85 SNPs.
                if len(cols) >= 11:
                    n_idx = 1 if sample_idx == 0 else 0
                    nd = dict(zip(fmt, cols[9 + n_idx].split(":")))
                    nad = [int(x) for x in nd.get("AD", "0,0").split(",")[:2] if x.isdigit()]
                    if len(nad) < 2 or sum(nad) < min_dp:
                        continue
                    naf = nad[1] / sum(nad)
                    if not (0.25 <= naf <= 0.75):
                        continue
                td = dict(zip(fmt, cols[9 + sample_idx].split(":")))
                tad = [int(x) for x in td.get("AD", "0,0").split(",")[:2] if x.isdigit()]
                if len(tad) < 2 or sum(tad) < min_dp:
                    continue
                taf = tad[1] / sum(tad)
                if len(cols) == 10 and not (0.05 <= taf <= 0.95):
                    continue
                seen.add((c, pos))
                snps[c].append((pos, taf, sum(tad)))
                n_added += 1
        if n_added > 0:
            sources.append("snv_vcf")

    for c in snps:
        snps[c].sort()
    return snps, "+".join(sources) if sources else "none"


def call_arm_cnv(
    cnr_by_c: Dict[str, List[Dict]],
    cns_by_c: Dict[str, List[Dict]],
    cyto: Dict[str, Tuple[int, int, int]],
    gain_log2: float,
    loss_log2: float,
    min_arm_frac: float,
    min_arm_bins: int,
) -> List[Dict]:
    arm_rows: List[Dict] = []
    for c in AUTOSOMES:
        cent_s, cent_e, chrom_len = cyto[c]
        arm_defs = [
            (f"{c}p", 0, cent_s, c in ACROCENTRIC_P),
            (f"{c}q", cent_e, chrom_len, False),
        ]
        for arm_name, a_start, a_end, is_acro in arm_defs:
            arm_len = max(1, a_end - a_start)
            bins = [b for b in cnr_by_c.get(c, []) if b["end"] > a_start and b["start"] < a_end and b["log2"] > -15.0]
            target_bins = [b for b in bins if b["gene"] != "Antitarget"]
            wmed = weighted_median([(b["log2"], b["weight"]) for b in bins])

            # Compute altered length fractions from segments overlapping this arm
            cov_bp = 0
            gain_bp = 0
            loss_bp = 0
            for seg in cns_by_c.get(c, []):
                ov = min(seg["end"], a_end) - max(seg["start"], a_start)
                if ov <= 0:
                    continue
                cov_bp += ov
                if seg["log2"] >= gain_log2:
                    gain_bp += ov
                elif seg["log2"] <= loss_log2:
                    loss_bp += ov

            denom = cov_bp if cov_bp > 0 else arm_len
            frac_gain = gain_bp / denom
            frac_loss = loss_bp / denom

            if is_acro or len(bins) < min_arm_bins or wmed is None:
                status = "INSUFFICIENT_COVERAGE"
                cn_exact = None
            else:
                cn_exact = 2.0 * (2.0 ** min(wmed, 20.0))
                if (wmed >= gain_log2 and frac_gain >= min_arm_frac) or (wmed >= gain_log2 + 0.15 and frac_gain >= 0.35):
                    status = "ARM_GAIN"
                elif (wmed <= loss_log2 and frac_loss >= min_arm_frac) or (wmed <= loss_log2 - 0.15 and frac_loss >= 0.35):
                    status = "ARM_LOSS"
                else:
                    status = "NEUTRAL"

            arm_rows.append(
                {
                    "arm": arm_name,
                    "chrom": c,
                    "arm_start": a_start,
                    "arm_end": a_end,
                    "arm_length_mb": round(arm_len / 1e6, 2),
                    "total_bins": len(bins),
                    "target_bins": len(target_bins),
                    "weighted_log2": "" if wmed is None else f"{wmed:.4f}",
                    "cn_exact": "" if cn_exact is None else f"{cn_exact:.3f}",
                    "frac_gain": f"{frac_gain:.4f}",
                    "frac_loss": f"{frac_loss:.4f}",
                    "status": status,
                }
            )
    return arm_rows


def call_loh_segments(
    cns_by_c: Dict[str, List[Dict]],
    het_snps: Dict[str, List[Tuple[int, float, int]]],
    min_het_snps: int,
) -> List[Dict]:
    loh_rows: List[Dict] = []
    for c in AUTOSOMES:
        c_snps = het_snps.get(c, [])
        for seg in cns_by_c.get(c, []):
            in_seg = [baf for pos, baf, _ in c_snps if seg["start"] <= pos <= seg["end"]]
            n_het = len(in_seg)
            total_cn = seg["cn_exact"]
            cn_int = seg["cn"]
            if n_het >= min_het_snps:
                devs = [abs(b - 0.5) for b in in_seg]
                med_dev = median(devs) or 0.0
                frac_imb = sum(1 for d in devs if d >= 0.20) / n_het
                baf_major = min(1.0, 0.5 + med_dev)
                major_cn = max(0, round(total_cn * baf_major))
                minor_cn = max(0, round(total_cn * (1.0 - baf_major)))
                if cn_int == 0 or total_cn <= 0.5:
                    loh_state = "HOM_DEL"
                elif cn_int == 1 or (seg["log2"] <= -0.45 and med_dev >= 0.15):
                    loh_state = "DEL_LOH"
                elif cn_int == 2 and (minor_cn == 0 or (med_dev >= 0.25 and frac_imb >= 0.60)):
                    loh_state = "CN_LOH"
                elif cn_int >= 3 and minor_cn == 0 and med_dev >= 0.25:
                    loh_state = "GAIN_LOH"
                elif med_dev >= 0.18 and frac_imb >= 0.50:
                    loh_state = "ALLELIC_IMBALANCE"
                else:
                    loh_state = "BALANCED"
            else:
                med_dev = None
                frac_imb = None
                major_cn = None
                minor_cn = None
                if cn_int == 0 or total_cn <= 0.5:
                    loh_state = "HOM_DEL"
                elif cn_int == 1 and seg["log2"] <= -0.55 and seg["length"] >= 5_000_000:
                    loh_state = "DEL_LOH_CN_ONLY"
                else:
                    loh_state = "NO_HET_SNPS"

            loh_rows.append(
                {
                    "chrom": c,
                    "start": seg["start"],
                    "end": seg["end"],
                    "length_mb": round(seg["length"] / 1e6, 3),
                    "probes": seg["probes"],
                    "log2": round(seg["log2"], 4),
                    "cn": cn_int,
                    "cn_exact": round(total_cn, 3),
                    "het_snps": n_het,
                    "median_baf_dev": "" if med_dev is None else f"{med_dev:.4f}",
                    "frac_imbalanced": "" if frac_imb is None else f"{frac_imb:.4f}",
                    "major_cn": "" if major_cn is None else str(major_cn),
                    "minor_cn": "" if minor_cn is None else str(minor_cn),
                    "loh_state": loh_state,
                }
            )
    return loh_rows


def compute_hrd_gis(
    loh_rows: List[Dict],
    cyto: Dict[str, Tuple[int, int, int]],
    total_het_snps: int,
    gis_threshold: int,
) -> Dict:
    by_c: Dict[str, List[Dict]] = defaultdict(list)
    for r in loh_rows:
        by_c[r["chrom"]].append(r)

    loh_states = {"CN_LOH", "DEL_LOH", "GAIN_LOH", "DEL_LOH_CN_ONLY"}
    ai_states = loh_states | {"ALLELIC_IMBALANCE", "HOM_DEL"}

    hrd_loh = 0
    lst = 0
    tai = 0
    details = {"loh_events": [], "lst_breakpoints": [], "tai_events": []}

    for c in AUTOSOMES:
        segs = sorted(by_c.get(c, []), key=lambda x: x["start"])
        if not segs:
            continue
        cent_s, cent_e, chrom_len = cyto[c]
        cent_mid = (cent_s + cent_e) // 2

        # 1. HRD-LOH: LOH regions > 15 Mb not spanning whole chromosome (< 90% chrom_len)
        for s in segs:
            span = s["end"] - s["start"]
            if s["loh_state"] in loh_states and span > 15_000_000 and span < 0.90 * chrom_len:
                hrd_loh += 1
                details["loh_events"].append(f"chr{c}:{s['start']}-{s['end']}({span/1e6:.1f}Mb,{s['loh_state']})")

        # 2. TAI: allelic imbalance or non-diploid segment >= 11 Mb touching telomere without crossing centromere
        for s in segs:
            span = s["end"] - s["start"]
            is_ai = s["loh_state"] in ai_states or (s["cn"] != 2 and abs(s["log2"]) >= 0.35)
            if not is_ai or span < 11_000_000:
                continue
            crosses_cent = s["start"] < cent_s and s["end"] > cent_e
            if crosses_cent:
                continue
            touches_p_telo = s["start"] <= 1_500_000 and s["end"] <= cent_e
            touches_q_telo = s["end"] >= chrom_len - 1_500_000 and s["start"] >= cent_s
            if touches_p_telo or touches_q_telo:
                tai += 1
                arm_tag = "p" if touches_p_telo else "q"
                details["tai_events"].append(f"chr{c}{arm_tag}:{s['start']}-{s['end']}({span/1e6:.1f}Mb)")

        # 3. LST: smooth segments < 3 Mb, then count adjacent segments >= 10 Mb on same arm with gap < 3 Mb and distinct state
        for arm_label, arm_s, arm_e in (("p", 0, cent_mid), ("q", cent_mid, chrom_len)):
            arm_segs = []
            for s in segs:
                ov_s = max(s["start"], arm_s)
                ov_e = min(s["end"], arm_e)
                if ov_e - ov_s < 3_000_000:
                    continue
                state = (s["cn"], s["loh_state"] in loh_states)
                if arm_segs and arm_segs[-1]["state"] == state and (ov_s - arm_segs[-1]["end"]) < 3_000_000:
                    arm_segs[-1]["end"] = ov_e
                else:
                    arm_segs.append({"start": ov_s, "end": ov_e, "state": state})
            for a, b in zip(arm_segs, arm_segs[1:]):
                if (a["end"] - a["start"]) >= 10_000_000 and (b["end"] - b["start"]) >= 10_000_000:
                    if (b["start"] - a["end"]) < 3_000_000 and a["state"] != b["state"]:
                        lst += 1
                        details["lst_breakpoints"].append(f"chr{c}{arm_label}:{a['end']}-{b['start']}")

    gis = hrd_loh + lst + tai
    low_snp_density = total_het_snps < 100
    status = "HRD_POSITIVE" if gis >= gis_threshold else "HRD_NEGATIVE"
    return {
        "hrd_loh": hrd_loh,
        "lst": lst,
        "tai": tai,
        "gis_score": gis,
        "gis_threshold": gis_threshold,
        "status": status,
        "total_het_snps": total_het_snps,
        "confidence": "LOW_PANEL_SNP_DENSITY" if low_snp_density else "STANDARD",
        "note": (
            "GIS score computed on <100 germline het SNPs (typical for small targeted panels); "
            "clinical HRD-GIS >= 42 requires WES/WGS or genome-wide SNP backbone."
            if low_snp_density
            else "Genome-wide SNP density sufficient for GIS evaluation."
        ),
        "events": details,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Chromosome arm-level CNV, LOH/cnLOH, and HRD-GIS analyzer.")
    parser.add_argument("--sample", required=True, help="Sample name")
    parser.add_argument("--cnr", required=True, type=Path, help="CNVkit .cnr bin ratios file")
    parser.add_argument("--cns", required=True, type=Path, help="CNVkit .call.cns segmented calls file")
    parser.add_argument("--assembly", default="GRCh37", choices=["GRCh37", "GRCh38"], help="Reference assembly")
    parser.add_argument("--cytoband", type=Path, help="Optional cytoBand.bed.gz for centromere bounds")
    parser.add_argument("--pair-concordance-tsv", type=Path, help="Optional pair_concordance.sites.tsv for het BAFs")
    parser.add_argument("--snv-vcf", type=Path, help="Optional SNV VCF for het BAFs")
    parser.add_argument("--min-het-dp", type=int, default=20, help="Min depth for het SNP BAFs (default: 20)")
    parser.add_argument("--min-het-snps", type=int, default=3, help="Min het SNPs per segment for LOH call (default: 3)")
    parser.add_argument("--arm-gain-log2", type=float, default=0.30, help="Arm gain log2 threshold (default: 0.30)")
    parser.add_argument("--arm-loss-log2", type=float, default=-0.35, help="Arm loss log2 threshold (default: -0.35)")
    parser.add_argument("--min-arm-frac", type=float, default=0.50, help="Min altered arm length fraction (default: 0.50)")
    parser.add_argument("--min-arm-bins", type=int, default=5, help="Min bins per arm (default: 5)")
    parser.add_argument("--hrd-threshold", type=int, default=42, help="HRD GIS positive threshold (default: 42)")
    parser.add_argument("--out-prefix", required=True, type=Path, help="Output file prefix")
    args = parser.parse_args()

    cyto = load_cyto_bounds(args.cytoband, args.assembly)
    cnr_by_c = load_cnr(args.cnr)
    cns_by_c = load_cns(args.cns)
    het_snps, baf_source = load_het_snps(args.pair_concordance_tsv, args.snv_vcf, args.sample, args.min_het_dp)
    total_het = sum(len(v) for v in het_snps.values())

    arm_rows = call_arm_cnv(
        cnr_by_c, cns_by_c, cyto, args.arm_gain_log2, args.arm_loss_log2, args.min_arm_frac, args.min_arm_bins
    )
    loh_rows = call_loh_segments(cns_by_c, het_snps, args.min_het_snps)
    hrd = compute_hrd_gis(loh_rows, cyto, total_het, args.hrd_threshold)

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    pfx = str(args.out_prefix)

    # 1. Write arm-level CNV TSV + JSON
    arm_fields = [
        "arm", "chrom", "arm_start", "arm_end", "arm_length_mb",
        "total_bins", "target_bins", "weighted_log2", "cn_exact",
        "frac_gain", "frac_loss", "status",
    ]
    with open(f"{pfx}.arm_cnv.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=arm_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(arm_rows)

    arm_summary = {
        "sample": args.sample,
        "assembly": args.assembly,
        "gains": [r["arm"] for r in arm_rows if r["status"] == "ARM_GAIN"],
        "losses": [r["arm"] for r in arm_rows if r["status"] == "ARM_LOSS"],
        "evaluated_arms": sum(1 for r in arm_rows if r["status"] != "INSUFFICIENT_COVERAGE"),
        "arms": arm_rows,
    }
    Path(f"{pfx}.arm_cnv.json").write_text(json.dumps(arm_summary, indent=2) + "\n", encoding="utf-8")

    # 2. Write LOH TSV + JSON
    loh_fields = [
        "chrom", "start", "end", "length_mb", "probes", "log2", "cn", "cn_exact",
        "het_snps", "median_baf_dev", "frac_imbalanced", "major_cn", "minor_cn", "loh_state",
    ]
    with open(f"{pfx}.loh.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=loh_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(loh_rows)

    loh_summary = {
        "sample": args.sample,
        "assembly": args.assembly,
        "baf_source": baf_source,
        "total_het_snps": total_het,
        "total_segments": len(loh_rows),
        "loh_segments": [r for r in loh_rows if r["loh_state"] in {"CN_LOH", "DEL_LOH", "GAIN_LOH", "DEL_LOH_CN_ONLY"}],
        "cn_loh_count": sum(1 for r in loh_rows if r["loh_state"] == "CN_LOH"),
        "del_loh_count": sum(1 for r in loh_rows if r["loh_state"] in {"DEL_LOH", "DEL_LOH_CN_ONLY"}),
        "ai_count": sum(1 for r in loh_rows if r["loh_state"] == "ALLELIC_IMBALANCE"),
    }
    Path(f"{pfx}.loh.json").write_text(json.dumps(loh_summary, indent=2) + "\n", encoding="utf-8")

    # 3. Write HRD JSON
    hrd_out = {
        "sample": args.sample,
        "assembly": args.assembly,
        "baf_source": baf_source,
        **hrd,
    }
    Path(f"{pfx}.hrd.json").write_text(json.dumps(hrd_out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
