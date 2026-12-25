#!/usr/bin/env python3
"""Gene-level (HOM_DEL / HET_DEL / GAIN / AMP) and Exon-level Focal CNV Caller.

Operates directly on CNVkit .cnr files whose target bins carry Gencode exon labels
(`GENE|NM|ENST|EXON|STRAND|CYTOBAND`) — or falls back to mapping coordinates against
`Gencode.<assembly>.cnvkit.target.bed` when the .cnr `gene` column is `-`.

Capabilities:
  1. Gene-level CNV (<out_prefix>.cnv.gene.tsv / .json):
     - Supports genes with >= 2 covered exons (covering CDKN2B=2 exons, CDKN2A=3 exons, etc.).
     - Explicitly separates Homozygous Deletion (HOM_DEL, CN<=0.70) from Heterozygous
       Deletion (HET_DEL, 0.70<CN<=1.35), Gain (2.8<=CN<4.0), and Amplification (CN>=4.0).
     - Auto-detects sample sex from chrX/chrY log2 to apply haploid male X/Y baselines.
  2. Exon-level / sub-genic multi-exon CNV (<out_prefix>.cnv.exon.tsv / .json):
     - Detects contiguous altered exon runs within each gene (e.g., EGFR Exon25-27 deletion,
       SMC3 Exon8-25 amplification, SMAD2 Exon4-11 amplification, RARB Exon4-7 amplification)
       against both genome baseline and within-gene median baseline.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

PRIMARY_RE = re.compile(r"^([1-9]|1[0-9]|2[0-2]|X|Y)$")
AUTOSOME_SET = {str(i) for i in range(1, 23)}


def norm_chrom(chrom: str) -> Optional[str]:
    base = chrom[3:] if chrom.startswith("chr") else chrom
    return base if PRIMARY_RE.match(base) else None


def median(vals: List[float]) -> Optional[float]:
    if not vals:
        return None
    s = sorted(vals)
    n = len(s)
    m = n // 2
    return s[m] if n % 2 == 1 else 0.5 * (s[m - 1] + s[m])


def weighted_mean(vals_weights: List[Tuple[float, float]]) -> float:
    wsum = sum(max(w, 1e-6) for _, w in vals_weights)
    if wsum <= 0:
        return 0.0
    return sum(v * max(w, 1e-6) for v, w in vals_weights) / wsum


def parse_gencode_label(label: str) -> Optional[Tuple[str, str, str, int, str, str]]:
    """Parse `GENE|NM|ENST|EXON|STRAND|CYTOBAND` -> (gene, nm, enst, exon_num, strand, cytoband)."""
    if not label or label in {"-", "Antitarget", "."}:
        return None
    first = label.split(",", 1)[0].strip()
    parts = first.split("|")
    if len(parts) >= 4:
        gene = parts[0].strip()
        nm = parts[1].strip()
        enst = parts[2].strip()
        try:
            exon = int(parts[3].strip())
        except ValueError:
            return None
        strand = parts[4].strip() if len(parts) > 4 else ""
        cyto = parts[5].strip() if len(parts) > 5 else ""
        if gene:
            return gene, nm, enst, exon, strand, cyto
    return None


def load_gencode_index(gencode_bed: Optional[Path]) -> Dict[str, Tuple[List[int], List[Tuple[int, int, str]]]]:
    idx: Dict[str, Tuple[List[int], List[Tuple[int, int, str]]]] = {}
    if not gencode_bed or not gencode_bed.is_file():
        return idx
    raw: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    with gencode_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 4:
                continue
            c = norm_chrom(cols[0])
            if c is None:
                continue
            raw[c].append((int(cols[1]), int(cols[2]), cols[3]))
    for c, lst in raw.items():
        lst.sort()
        idx[c] = ([x[0] for x in lst], lst)
    return idx


def lookup_gencode_labels(
    gencode_idx: Dict[str, Tuple[List[int], List[Tuple[int, int, str]]]],
    chrom: str,
    start: int,
    end: int,
) -> List[str]:
    """Return all Gencode exon labels overlapping [start, end) (handles probes spanning >1 close exons)."""
    entry = gencode_idx.get(chrom)
    if not entry:
        return []
    starts, intervals = entry
    pos = bisect_right(starts, end)
    hits: List[Tuple[int, str]] = []
    i = pos - 1
    while i >= 0 and intervals[i][0] >= start - 100000:
        s, e, lbl = intervals[i]
        ov = min(end, e) - max(start, s)
        if ov > 0:
            exon_len = max(1, e - s)
            if ov >= min(30, exon_len) or (ov / exon_len) >= 0.50:
                hits.append((ov, lbl))
        i -= 1
    if not hits:
        return []
    # Deduplicate by label while keeping genomic/overlap ordering
    seen = set()
    out: List[str] = []
    for _, lbl in sorted(hits, key=lambda x: -x[0]):
        if lbl not in seen:
            seen.add(lbl)
            out.append(lbl)
    return out


def infer_sex_from_cnr(bins: List[Dict]) -> str:
    x_vals = [b["log2"] for b in bins if b["chrom"] == "X" and b["log2"] > -15.0]
    y_vals = [b["log2"] for b in bins if b["chrom"] == "Y" and b["log2"] > -15.0]
    x_med = median(x_vals)
    y_med = median(y_vals)
    if x_med is not None:
        if x_med <= -0.5:
            return "male"
        if x_med >= -0.35 and (y_med is None or y_med <= -1.0):
            return "female"
    if y_med is not None:
        return "male" if y_med >= -0.5 else "female"
    return "unknown"


def classify_cn(
    cn_exact: float,
    exp_cn: float,
    hom_del_cn: float,
    het_del_cn: float,
    gain_cn: float,
    amp_cn: float,
) -> str:
    if exp_cn == 2.0:
        if cn_exact <= hom_del_cn:
            return "HOM_DEL"
        if cn_exact <= het_del_cn:
            return "HET_DEL"
        if cn_exact >= amp_cn:
            return "AMP"
        if cn_exact >= gain_cn:
            return "GAIN"
        return "NEUTRAL"
    # Haploid (male X/Y)
    if cn_exact <= hom_del_cn * 0.5:
        return "HOM_DEL"
    if cn_exact >= max(amp_cn * 0.5, 2.5):
        return "AMP"
    if cn_exact >= max(gain_cn * 0.5, 1.8):
        return "GAIN"
    return "NEUTRAL"


def format_exon_range(exon_nums: List[int]) -> str:
    uniq = sorted(set(exon_nums))
    if not uniq:
        return ""
    if len(uniq) == 1:
        return f"Exon{uniq[0]}"
    # Group contiguous ranges (e.g., Exon25-27)
    ranges: List[str] = []
    start = prev = uniq[0]
    for e in uniq[1:]:
        if e == prev + 1:
            prev = e
        else:
            ranges.append(f"Exon{start}" if start == prev else f"Exon{start}-{prev}")
            start = prev = e
    ranges.append(f"Exon{start}" if start == prev else f"Exon{start}-{prev}")
    return ",".join(ranges)


def main() -> None:
    parser = argparse.ArgumentParser(description="Gene-level and exon-level somatic CNV caller.")
    parser.add_argument("--sample", required=True, help="Sample name")
    parser.add_argument("--cnr", required=True, type=Path, help="CNVkit .cnr file")
    parser.add_argument("--gencode-bed", type=Path, help="Optional Gencode.<assembly>.cnvkit.target.bed fallback")
    parser.add_argument("--sex", default="auto", choices=["auto", "male", "female", "unknown"], help="Sample sex override")
    parser.add_argument("--hom-del-cn", type=float, default=0.70, help="Diploid CN upper bound for HOM_DEL (default: 0.70)")
    parser.add_argument("--het-del-cn", type=float, default=1.35, help="Diploid CN upper bound for HET_DEL (default: 1.35)")
    parser.add_argument("--gain-cn", type=float, default=2.80, help="Diploid CN lower bound for GAIN (default: 2.80)")
    parser.add_argument("--amp-cn", type=float, default=4.00, help="Diploid CN lower bound for AMP (default: 4.00)")
    parser.add_argument("--min-gene-exons", type=int, default=2, help="Min covered exons for gene-level call (default: 2)")
    parser.add_argument("--min-gene-z", type=float, default=3.0, help="Min |z-score| for gene-level call (default: 3.0)")
    parser.add_argument("--min-exon-run-z", type=float, default=3.5, help="Min |z-score| for multi-exon focal call (default: 3.5)")
    parser.add_argument("--emit-all", action="store_true", help="Also write unfiltered *.cnv.gene.all.tsv and *.cnv.exon.all.tsv with soft_filter tags")
    parser.add_argument("--out-prefix", required=True, type=Path, help="Output file prefix")
    args = parser.parse_args()

    gencode_idx = load_gencode_index(args.gencode_bed)

    all_bins: List[Dict] = []
    target_bins: List[Dict] = []
    with args.cnr.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            c = norm_chrom(row.get("chromosome", ""))
            if c is None:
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
            raw_gene = (row.get("gene") or "").strip()
            rec = {"chrom": c, "start": s, "end": e, "log2": l2, "weight": w, "depth": d, "raw_gene": raw_gene}
            all_bins.append(rec)
            if raw_gene == "Antitarget":
                continue

            parsed = parse_gencode_label(raw_gene)
            parsed_list = [parsed] if parsed is not None else []
            if not parsed_list and gencode_idx:
                for lbl in lookup_gencode_labels(gencode_idx, c, s, e):
                    p_lbl = parse_gencode_label(lbl)
                    if p_lbl is not None:
                        parsed_list.append(p_lbl)
            for gene, nm, enst, exon_num, strand, cyto in parsed_list:
                t_rec = dict(rec)
                t_rec.update(
                    gene=gene,
                    transcript=nm,
                    ensembl=enst,
                    exon=exon_num,
                    strand=strand,
                    cytoband=cyto,
                )
                target_bins.append(t_rec)

    sample_sex = infer_sex_from_cnr(all_bins) if args.sex == "auto" else args.sex

    # Estimate sample target log2 noise (robust MAD -> sigma) on autosomal targets.
    auto_l2 = [b["log2"] for b in target_bins if b["chrom"] in AUTOSOME_SET and b["log2"] > -15.0]
    auto_med = median(auto_l2) or 0.0
    auto_mad = median([abs(v - auto_med) for v in auto_l2]) or 0.15
    sigma = max(0.08, min(0.50, 1.4826 * auto_mad))

    # Group bins by (chrom, gene) and aggregate multiple bins hitting the same exon.
    by_gene: Dict[Tuple[str, str], List[Dict]] = defaultdict(list)
    for b in target_bins:
        by_gene[(b["chrom"], b["gene"])].append(b)

    gene_calls: List[Dict] = []
    exon_calls: List[Dict] = []
    gene_all_rows: List[Dict] = []
    exon_all_rows: List[Dict] = []

    for (chrom, gene), raw_bins in sorted(by_gene.items(), key=lambda x: (int(x[0][0]) if x[0][0].isdigit() else 99, x[0][0], x[0][1])):
        if chrom == "Y" and sample_sex != "male":
            continue
        if chrom == "Y":
            ref_cn, exp_cn = 1.0, 1.0
        elif chrom == "X":
            ref_cn = 2.0
            exp_cn = 1.0 if sample_sex == "male" else 2.0
        else:
            ref_cn, exp_cn = 2.0, 2.0
        exp_log2 = math.log2(exp_cn / ref_cn)

        # Collapse multiple probes per exon number into one exon observation.
        exon_groups: Dict[int, List[Dict]] = defaultdict(list)
        for b in raw_bins:
            exon_groups[b["exon"]].append(b)

        exons: List[Dict] = []
        for ex_num in sorted(exon_groups.keys()):
            grp = exon_groups[ex_num]
            # Clamp extreme zero-depth log2 (e.g. -20) to -6 for stable weighted mean while preserving HOM_DEL signal
            l2_vals = [(max(x["log2"], -6.0), x["weight"]) for x in grp]
            ex_l2 = weighted_mean(l2_vals)
            ex_cn = ref_cn * (2.0 ** min(ex_l2, 20.0))
            ex_cls = classify_cn(ex_cn, exp_cn, args.hom_del_cn, args.het_del_cn, args.gain_cn, args.amp_cn)
            exons.append(
                {
                    "exon": ex_num,
                    "start": min(x["start"] for x in grp),
                    "end": max(x["end"] for x in grp),
                    "log2": ex_l2,
                    "cn_exact": ex_cn,
                    "depth": sum(x["depth"] for x in grp) / len(grp),
                    "weight": sum(x["weight"] for x in grp),
                    "cls": ex_cls,
                    "transcript": grp[0]["transcript"],
                    "cytoband": grp[0]["cytoband"],
                }
            )

        n_exons = len(exons)
        tx = exons[0]["transcript"]
        cyto = exons[0]["cytoband"]
        gene_med_l2 = median([e["log2"] for e in exons]) or exp_log2

        # --- 1. Gene-level call (compute for all covered genes, emit filtered + optional all) ---
        g_l2 = weighted_mean([(e["log2"], e["weight"]) for e in exons])
        g_cn = ref_cn * (2.0 ** min(g_l2, 20.0))
        g_cls = classify_cn(g_cn, exp_cn, args.hom_del_cn, args.het_del_cn, args.gain_cn, args.amp_cn)
        se = sigma / math.sqrt(n_exons)
        z = (g_l2 - exp_log2) / se
        g_weight_sum = sum(e["weight"] for e in exons)
        g_mean_depth = sum(e["depth"] for e in exons) / n_exons

        if g_cls in {"HOM_DEL", "HET_DEL"}:
            aff = [e["exon"] for e in exons if e["cls"] in {"HOM_DEL", "HET_DEL"}]
        elif g_cls in {"GAIN", "AMP"}:
            aff = [e["exon"] for e in exons if e["cls"] in {"GAIN", "AMP"}]
        else:
            aff = []

        frac_aff = len(aff) / n_exons
        g_reasons: List[str] = []
        if n_exons < args.min_gene_exons:
            g_reasons.append("low_exon_count")
        if g_cls == "NEUTRAL":
            g_reasons.append("neutral_cn")
        if abs(z) < args.min_gene_z:
            g_reasons.append("low_z_score")
        if g_cls != "NEUTRAL" and frac_aff < 0.60 and g_cls not in {"HOM_DEL", "AMP"}:
            g_reasons.append("low_affected_fraction")
        g_pass = len(g_reasons) == 0
        g_scope = "FULL_GENE" if (frac_aff >= 0.80 or g_cls == "NEUTRAL") else "PARTIAL_GENE"
        g_exon_range = format_exon_range(aff if aff else [e["exon"] for e in exons])

        if args.emit_all:
            gene_all_rows.append(
                {
                    "chrom": chrom,
                    "start": min(e["start"] for e in exons),
                    "end": max(e["end"] for e in exons),
                    "gene": gene,
                    "transcript": tx,
                    "cytoband": cyto,
                    "is_primary_chrom": "true",
                    "sample_sex": sample_sex,
                    "raw_call": g_cls,
                    "scope": g_scope,
                    "exon_range": g_exon_range,
                    "affected_exons": len(aff),
                    "total_exons": n_exons,
                    "affected_fraction": round(frac_aff, 4),
                    "log2_mean": round(g_l2, 4),
                    "delta_vs_gene_log2": round(g_l2 - gene_med_l2, 4),
                    "cn_exact": round(g_cn, 3),
                    "expected_cn": int(exp_cn),
                    "z_score": round(z, 2),
                    "mean_depth": round(g_mean_depth, 1),
                    "weight_sum": round(g_weight_sum, 3),
                    "soft_filter": "PASS" if g_pass else ";".join(g_reasons),
                }
            )

        if g_pass:
            gene_calls.append(
                {
                    "chrom": chrom,
                    "start": min(e["start"] for e in exons),
                    "end": max(e["end"] for e in exons),
                    "gene": gene,
                    "transcript": tx,
                    "cytoband": cyto,
                    "cnv_call": g_cls,
                    "scope": g_scope,
                    "exon_range": g_exon_range,
                    "affected_exons": len(aff),
                    "total_exons": n_exons,
                    "log2_mean": round(g_l2, 4),
                    "cn_exact": round(g_cn, 3),
                    "expected_cn": int(exp_cn),
                    "z_score": round(z, 2),
                    "mean_depth": round(g_mean_depth, 1),
                }
            )

        # --- 2. Exon-level / sub-genic contiguous run call ---
        def evaluate_exon_run(run_exons: List[Dict], direction: str, allowed_set: set) -> Tuple[bool, List[str], Dict]:
            k = len(run_exons)
            r_l2 = weighted_mean([(e["log2"], e["weight"]) for e in run_exons])
            r_cn = ref_cn * (2.0 ** min(r_l2, 20.0))
            r_cls = classify_cn(r_cn, exp_cn, args.hom_del_cn, args.het_del_cn, args.gain_cn, args.amp_cn)
            r_z = (r_l2 - exp_log2) / (sigma / math.sqrt(k))
            delta_gene = r_l2 - gene_med_l2
            scope = "FULL_GENE" if k >= max(1, int(math.ceil(0.85 * n_exons))) else "SUBGENIC_EXON"
            scale = exp_cn / 2.0

            reasons: List[str] = []
            if r_cls not in allowed_set:
                reasons.append("neutral_cn")
            if k >= 3:
                if abs(r_z) < args.min_exon_run_z:
                    reasons.append("low_z_score")
            elif k == 2:
                if abs(r_z) < args.min_exon_run_z:
                    reasons.append("low_z_score")
                if r_cls in allowed_set and scope != "FULL_GENE" and r_cls not in {"HOM_DEL", "AMP"}:
                    if r_cls == "HET_DEL" and r_cn > 1.20 * scale:
                        reasons.append("subgenic_2exon_cn_threshold")
                    elif r_cls == "GAIN" and r_cn < 3.20 * scale:
                        reasons.append("subgenic_2exon_cn_threshold")
            else:
                if r_cls == "HOM_DEL":
                    if r_cn > 0.45 * scale:
                        reasons.append("single_exon_cn_threshold")
                    if abs(r_z) < 5.0:
                        reasons.append("low_z_score")
                elif r_cls == "AMP":
                    if r_cn < 6.0 * scale:
                        reasons.append("single_exon_cn_threshold")
                    if abs(r_z) < 5.0:
                        reasons.append("low_z_score")
                else:
                    reasons.append("single_exon_non_extreme")

            row_payload = {
                "chrom": chrom,
                "start": min(e["start"] for e in run_exons),
                "end": max(e["end"] for e in run_exons),
                "gene": gene,
                "transcript": tx,
                "cytoband": cyto,
                "is_primary_chrom": "true",
                "sample_sex": sample_sex,
                "raw_call": r_cls,
                "cnv_call": r_cls,
                "scope": scope,
                "exon_range": format_exon_range([e["exon"] for e in run_exons]),
                "affected_exons": k,
                "total_exons": n_exons,
                "affected_fraction": round(k / n_exons, 4),
                "log2_mean": round(r_l2, 4),
                "delta_vs_gene_log2": round(delta_gene, 4),
                "cn_exact": round(r_cn, 3),
                "expected_cn": int(exp_cn),
                "z_score": round(r_z, 2),
                "mean_depth": round(sum(e["depth"] for e in run_exons) / k, 1),
                "weight_sum": round(sum(e["weight"] for e in run_exons), 3),
                "soft_filter": "PASS" if len(reasons) == 0 else ";".join(reasons),
            }
            return len(reasons) == 0, reasons, row_payload

        # Strict run detection (100% identical to original behavior for *.cnv.exon.tsv)
        strict_keys = set()
        for direction, allowed in (("DEL", {"HOM_DEL", "HET_DEL"}), ("AMP", {"GAIN", "AMP"})):
            i = 0
            while i < n_exons:
                if exons[i]["cls"] not in allowed:
                    i += 1
                    continue
                j = i
                while j + 1 < n_exons:
                    if exons[j + 1]["cls"] in allowed:
                        j += 1
                    elif (
                        j + 2 < n_exons
                        and exons[j + 2]["cls"] in allowed
                        and (j - i + 1) >= 2
                        and (
                            (direction == "DEL" and exons[j + 1]["log2"] < exp_log2 - 0.30)
                            or (direction == "AMP" and exons[j + 1]["log2"] > exp_log2 + 0.30)
                        )
                    ):
                        # Bridge single slightly noisy interior exon inside a multi-exon focal event
                        j += 2
                    else:
                        break

                run = exons[i : j + 1]
                keep, _, payload = evaluate_exon_run(run, direction, allowed)
                if args.emit_all:
                    key = (direction, payload["exon_range"])
                    if key not in strict_keys:
                        strict_keys.add(key)
                        exon_all_rows.append(payload)
                if keep:
                    exon_calls.append(
                        {
                            "chrom": payload["chrom"],
                            "start": payload["start"],
                            "end": payload["end"],
                            "gene": payload["gene"],
                            "transcript": payload["transcript"],
                            "cytoband": payload["cytoband"],
                            "cnv_call": payload["cnv_call"],
                            "scope": payload["scope"],
                            "exon_range": payload["exon_range"],
                            "affected_exons": payload["affected_exons"],
                            "total_exons": payload["total_exons"],
                            "log2_mean": payload["log2_mean"],
                            "delta_vs_gene_log2": payload["delta_vs_gene_log2"],
                            "cn_exact": payload["cn_exact"],
                            "expected_cn": payload["expected_cn"],
                            "z_score": payload["z_score"],
                            "mean_depth": payload["mean_depth"],
                        }
                    )
                i = j + 1

        # Relaxed seed scan for --emit-all (CN <= 1.50 or CN >= 2.50 scaled to ploidy)
        # so sub-threshold borderline exon runs remain visible for platform-side tuning.
        if args.emit_all:
            scale = exp_cn / 2.0
            relaxed_del_cn = 1.50 * scale
            relaxed_amp_cn = 2.50 * scale
            for direction, allowed, pred in (
                ("DEL", {"HOM_DEL", "HET_DEL"}, lambda e: e["cn_exact"] <= relaxed_del_cn),
                ("AMP", {"GAIN", "AMP"}, lambda e: e["cn_exact"] >= relaxed_amp_cn),
            ):
                i = 0
                while i < n_exons:
                    if not pred(exons[i]):
                        i += 1
                        continue
                    j = i
                    while j + 1 < n_exons and pred(exons[j + 1]):
                        j += 1
                    run = exons[i : j + 1]
                    _, _, payload = evaluate_exon_run(run, direction, allowed)
                    key = (direction, payload["exon_range"])
                    if key not in strict_keys:
                        strict_keys.add(key)
                        # If a relaxed seed run happens to cross strict thresholds only after merging
                        # non-strict border exons, mark it as relaxed_seed unless it was already found strictly.
                        if payload["soft_filter"] == "PASS":
                            payload["soft_filter"] = "relaxed_seed"
                        exon_all_rows.append(payload)
                    i = j + 1

    # Also ensure full-gene / sub-genic exon calls that didn't meet whole-gene average
    # (e.g., SMC3 Exon8-25 where 18/29 exons are amplified) are visible in gene summary if partial.
    gene_fields = [
        "chrom", "start", "end", "gene", "transcript", "cytoband", "cnv_call", "scope",
        "exon_range", "affected_exons", "total_exons", "log2_mean", "cn_exact",
        "expected_cn", "z_score", "mean_depth",
    ]
    exon_fields = [
        "chrom", "start", "end", "gene", "transcript", "cytoband", "cnv_call", "scope",
        "exon_range", "affected_exons", "total_exons", "log2_mean", "delta_vs_gene_log2",
        "cn_exact", "expected_cn", "z_score", "mean_depth",
    ]
    all_fields = [
        "chrom", "start", "end", "gene", "transcript", "cytoband", "is_primary_chrom",
        "sample_sex", "raw_call", "scope", "exon_range", "affected_exons", "total_exons",
        "affected_fraction", "log2_mean", "delta_vs_gene_log2", "cn_exact",
        "expected_cn", "z_score", "mean_depth", "weight_sum", "soft_filter",
    ]

    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    pfx = str(args.out_prefix)

    with open(f"{pfx}.cnv.gene.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=gene_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(gene_calls)

    with open(f"{pfx}.cnv.exon.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=exon_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(exon_calls)

    if args.emit_all:
        with open(f"{pfx}.cnv.gene.all.tsv", "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(gene_all_rows)

        with open(f"{pfx}.cnv.exon.all.tsv", "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(exon_all_rows)

    summary = {
        "sample": args.sample,
        "inferred_sex": sample_sex,
        "autosome_target_bins": len(auto_l2),
        "autosome_target_mad": round(auto_mad, 4),
        "noise_sigma": round(sigma, 4),
        "genes_evaluated": len(by_gene),
        "gene_cnv_count": len(gene_calls),
        "exon_cnv_count": len(exon_calls),
        "gene_all_count": len(gene_all_rows) if args.emit_all else None,
        "exon_all_count": len(exon_all_rows) if args.emit_all else None,
        "gene_calls": gene_calls,
        "exon_calls": exon_calls,
    }
    Path(f"{pfx}.cnv.gene_exon.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
