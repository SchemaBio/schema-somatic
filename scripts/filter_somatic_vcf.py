#!/usr/bin/env python3
"""Subset relaxed Solvus candidates with --mode solvus-single, retaining original FILTER.
For single and pair, apply GATK FilterMutectCalls-aligned FILTER tags to propose_variants VCF output.

Uses only annotations actually emitted by Permutect/propose_variants v1.0.0:
  INFO:   DP, ECNTH, NALOD, NLOD, OTHERAF, PON, POPAF, RPA, RU, STR, TLOD
  FORMAT: AD, DP, F1R2, F2R1, FAD, GT

Tag policy:
  - panel_of_normals: paired mode only (omitted in single/tumor-only mode).
  - germline: only emitted when --has-germline-resource is set.
  - weak_evidence, low_allele_frac, strand_bias, strict_strand, multiallelic,
    clustered_events, slippage: applied when the required annotations are present.
  - normal_artifact: paired mode only; flags when propose_variants NALOD > max_normal_artifact_lod
    (positive log10 odds of artifact in normal) with normal_af >= 0.1 * tumor_af, or when normal
    directly carries >= min_normal_artifact_alt reads with normal_af >= max_normal_artifact_ratio * tumor_af.
  - germline: in single mode uses POPAF < -log10(max_population_af); in paired mode prioritizes
    matched-normal NLOD (< max_germline_nlod), and only uses POPAF when matched-normal evidence
    does not strongly rule out germline (NLOD < pair_germline_nlod_guard).

Pure Python stdlib (compatible with Python 3.9+).
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Dict, Iterator, List, Optional, TextIO, Tuple


FILTER_DESCRIPTIONS: Dict[str, str] = {
    "panel_of_normals": "Blacklisted site in panel of normals",
    "germline": "Evidence indicates this site is germline, not somatic",
    "normal_artifact": "Artifact in normal sample",
    "weak_evidence": "Mutation does not meet tumor log-odds likelihood threshold",
    "low_allele_frac": "Tumor allele fraction is below minimum threshold",
    "strand_bias": "Orientation/strand bias detected from F1R2/F2R1 counts",
    "strict_strand": "Insufficient alt read support on one orientation (F1R2/F2R1)",
    "multiallelic": "Site filtered because too many alt alleles exceed tumor LOD threshold",
    "clustered_events": "Events are clustered on the same haplotype (ECNTH)",
    "slippage": "Indel in short tandem repeat consistent with polymerase slippage",
}

MULTIALLELIC_LOD_THRESHOLD = 5.0
MIN_NORMAL_ARTIFACT_RATIO = 0.1


def open_text_read(path: Path) -> TextIO:
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def open_text_write(path: Path) -> TextIO:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        return gzip.open(path, "wt", encoding="utf-8")
    return path.open("w", encoding="utf-8")


def hotspot_key(chrom: str, pos: int, ref: str, alt: str) -> Tuple[str, int, str, str]:
    """Compare individual alleles even if another ALT required extra VCF padding."""
    name = chrom.removeprefix("chr")
    if name in ("M", "MT"):
        chrom = "MT"
    elif name in ("X", "Y") or name.isdigit():
        chrom = name
    ref, alt = ref.upper(), alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    return chrom, pos, ref, alt


def load_hotspots(path: Path) -> set[Tuple[str, int, str, str]]:
    keys = set()
    with open_text_read(path) as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                continue
            chrom, pos, _, ref, alts, _, status, _ = line.split("\t", 7)
            if status not in (".", "PASS"):
                continue
            for alt in alts.split(","):
                if alt != ref and alt and not set(alt.upper()) - set("ACGTN"):
                    keys.add(hotspot_key(chrom, int(pos), ref, alt))
    return keys


def parse_info(info_str: str) -> Tuple[set[str], Dict[str, str]]:
    flags: set[str] = set()
    values: Dict[str, str] = {}
    if not info_str or info_str == ".":
        return flags, values
    for token in info_str.split(";"):
        if not token:
            continue
        if "=" in token:
            key, val = token.split("=", 1)
            values[key] = val
        else:
            flags.add(token)
    return flags, values


def parse_float_list(raw: Optional[str]) -> List[float]:
    if not raw or raw == ".":
        return []
    out: List[float] = []
    for item in raw.split(","):
        if item in {"", "."}:
            continue
        try:
            val = float(item)
            if math.isfinite(val):
                out.append(val)
        except ValueError:
            continue
    return out


def parse_float_list_aligned(raw: Optional[str], expected_len: int) -> List[Optional[float]]:
    if not raw or raw == ".":
        return [None] * expected_len
    parts = raw.split(",")
    out: List[Optional[float]] = []
    for idx in range(expected_len):
        if idx >= len(parts) or parts[idx] in {"", "."}:
            out.append(None)
            continue
        try:
            val = float(parts[idx])
            out.append(val if math.isfinite(val) else None)
        except ValueError:
            out.append(None)
    return out


def parse_int_list_aligned(raw: Optional[str], expected_len: int) -> List[Optional[int]]:
    if not raw or raw == ".":
        return [None] * expected_len
    parts = raw.split(",")
    out: List[Optional[int]] = []
    for idx in range(expected_len):
        if idx >= len(parts) or parts[idx] in {"", "."}:
            out.append(None)
            continue
        try:
            out.append(int(float(parts[idx])))
        except ValueError:
            out.append(None)
    return out


def parse_sample_fields(fmt: str, sample_col: str) -> Dict[str, str]:
    keys = fmt.split(":")
    vals = sample_col.split(":")
    return {k: vals[i] if i < len(vals) else "." for i, k in enumerate(keys)}


def _log_hypergeom(a: int, b: int, c: int, d: int) -> float:
    r1 = a + b
    r2 = c + d
    c1 = a + c
    c2 = b + d
    n = r1 + r2
    return (
        math.lgamma(r1 + 1)
        + math.lgamma(r2 + 1)
        + math.lgamma(c1 + 1)
        + math.lgamma(c2 + 1)
        - math.lgamma(n + 1)
        - math.lgamma(a + 1)
        - math.lgamma(b + 1)
        - math.lgamma(c + 1)
        - math.lgamma(d + 1)
    )


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher's exact test p-value for a 2x2 contingency table."""
    if min(a, b, c, d) < 0:
        return 1.0
    r1 = a + b
    r2 = c + d
    c1 = a + c
    if r1 + r2 == 0 or r1 == 0 or r2 == 0 or c1 == 0 or (b + d) == 0:
        return 1.0
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    log_obs = _log_hypergeom(a, b, c, d)
    p_sum = 0.0
    for x in range(lo, hi + 1):
        lp = _log_hypergeom(x, r1 - x, c1 - x, r2 - c1 + x)
        if lp <= log_obs + 1e-12:
            p_sum += math.exp(lp)
    return min(1.0, p_sum)


def binomial_sf(k: int, n: int, p: float) -> float:
    """Binomial upper tail probability P(X >= k) for X ~ Binomial(n, p)."""
    if n <= 0 or k > n:
        return 0.0
    if k <= 0:
        return 1.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    log_n_fact = math.lgamma(n + 1)
    log_p = math.log(p)
    log_q = math.log1p(-p)
    total = 0.0
    for x in range(k, n + 1):
        lp = (
            log_n_fact
            - math.lgamma(x + 1)
            - math.lgamma(n - x + 1)
            + x * log_p
            + (n - x) * log_q
        )
        total += math.exp(lp)
    return min(1.0, total)


def select_best_alt_index(tlods: List[Optional[float]], num_alts: int) -> int:
    best_idx = 0
    best_val: Optional[float] = None
    for idx in range(num_alts):
        val = tlods[idx]
        if val is not None and (best_val is None or val > best_val):
            best_val = val
            best_idx = idx
    return best_idx


def active_filter_names(mode: str, has_germline_resource: bool, min_allele_fraction: float) -> List[str]:
    names: List[str] = []
    if mode == "pair":
        names.append("panel_of_normals")
    if has_germline_resource:
        names.append("germline")
    if mode == "pair":
        names.append("normal_artifact")
    names.append("weak_evidence")
    if min_allele_fraction > 0.0:
        names.append("low_allele_frac")
    names.extend(["strand_bias", "strict_strand", "multiallelic", "clustered_events", "slippage"])
    return names


def resolve_sample_indices(
    sample_names: List[str],
    header_tumor: Optional[str],
    header_normal: Optional[str],
    cli_tumor: Optional[str],
    cli_normal: Optional[str],
    mode: str,
) -> Tuple[Optional[int], Optional[int]]:
    if not sample_names:
        return None, None
    tumor_name = cli_tumor or header_tumor
    normal_name = cli_normal or header_normal

    tumor_idx: Optional[int] = None
    normal_idx: Optional[int] = None

    if tumor_name and tumor_name in sample_names:
        tumor_idx = sample_names.index(tumor_name)
    if mode == "pair" and normal_name and normal_name in sample_names:
        normal_idx = sample_names.index(normal_name)

    if tumor_idx is None:
        if mode == "pair" and len(sample_names) >= 2:
            if normal_idx is not None:
                tumor_idx = next((i for i in range(len(sample_names)) if i != normal_idx), 0)
            else:
                tumor_idx = len(sample_names) - 1
        else:
            tumor_idx = 0

    if mode == "pair" and normal_idx is None and len(sample_names) >= 2:
        normal_idx = next((i for i in range(len(sample_names)) if i != tumor_idx), None)

    return tumor_idx, normal_idx


def evaluate_record(
    ref: str,
    alts: List[str],
    info_flags: set[str],
    info_vals: Dict[str, str],
    fmt: str,
    samples: List[str],
    tumor_idx: Optional[int],
    normal_idx: Optional[int],
    args: argparse.Namespace,
    max_popaf_threshold: Optional[float],
) -> List[str]:
    num_alts = len(alts)
    num_alleles = num_alts + 1
    tlods = parse_float_list_aligned(info_vals.get("TLOD"), num_alts)
    best_idx = select_best_alt_index(tlods, num_alts)
    best_tlod = tlods[best_idx]
    allele_idx = best_idx + 1

    tumor_fields = parse_sample_fields(fmt, samples[tumor_idx]) if tumor_idx is not None and tumor_idx < len(samples) else {}
    normal_fields = parse_sample_fields(fmt, samples[normal_idx]) if normal_idx is not None and normal_idx < len(samples) else {}

    t_ad = parse_int_list_aligned(tumor_fields.get("AD"), num_alleles)
    t_ref_ad = t_ad[0] if t_ad[0] is not None else 0
    t_alt_ad = t_ad[allele_idx] if t_ad[allele_idx] is not None else 0
    t_depth = sum(v for v in t_ad if v is not None)
    tumor_af = (t_alt_ad / t_depth) if t_depth > 0 else 0.0

    n_ad = parse_int_list_aligned(normal_fields.get("AD"), num_alleles) if normal_fields else []
    n_depth = sum(v for v in n_ad if v is not None) if n_ad else 0
    n_alt_ad = (n_ad[allele_idx] if allele_idx < len(n_ad) and n_ad[allele_idx] is not None else 0) if n_ad else 0
    normal_af = (n_alt_ad / n_depth) if n_depth > 0 else 0.0

    filters: List[str] = []

    # 1. Panel of Normals (paired mode only)
    if args.mode == "pair" and "PON" in info_flags:
        filters.append("panel_of_normals")

    # 2. Germline risk (only when germline resource was provided)
    if args.has_germline_resource:
        is_germline = False
        popafs = parse_float_list_aligned(info_vals.get("POPAF"), num_alts) if max_popaf_threshold is not None else []
        best_popaf = popafs[best_idx] if best_idx < len(popafs) else None
        if args.mode == "pair":
            nlods = parse_float_list_aligned(info_vals.get("NLOD"), num_alts)
            best_nlod = nlods[best_idx]
            # Mutect2/propose_variants NLOD convention: negative favors diploid germline in normal,
            # large positive strongly favors hom-ref in normal (e.g., 0/2357 alt -> NLOD ~ +600).
            if best_nlod is not None and best_nlod < args.max_germline_nlod:
                is_germline = True
            elif (
                max_popaf_threshold is not None
                and best_popaf is not None
                and best_popaf < max_popaf_threshold
                and (best_nlod is None or best_nlod < args.pair_germline_nlod_guard)
            ):
                is_germline = True
        else:
            if max_popaf_threshold is not None and best_popaf is not None and best_popaf < max_popaf_threshold:
                is_germline = True
        if is_germline:
            filters.append("germline")

    # 3. Normal artifact (paired mode only)
    # Note: propose_variants defines NALOD as POSITIVE log10 odds of artifact in normal
    # ("Log 10 odds of artifact in normal with same allele fraction as tumor"), opposite to GATK's -log10.
    if args.mode == "pair" and normal_fields and n_depth > 0 and t_depth > 0:
        nalods = parse_float_list_aligned(info_vals.get("NALOD"), num_alts)
        best_nalod = nalods[best_idx]
        nalod_hit = (
            best_nalod is not None
            and normal_af >= MIN_NORMAL_ARTIFACT_RATIO * tumor_af
            and best_nalod > args.max_normal_artifact_lod
        )
        ratio_hit = (
            args.min_normal_artifact_alt > 0
            and n_alt_ad >= args.min_normal_artifact_alt
            and normal_af >= args.max_normal_artifact_ratio * tumor_af
        )
        if nalod_hit or ratio_hit:
            filters.append("normal_artifact")

    # 4. Weak tumor evidence
    if best_tlod is not None and best_tlod < args.min_tlod:
        filters.append("weak_evidence")

    # 5. Low tumor allele fraction (optional, disabled when threshold == 0.0)
    if args.min_allele_fraction > 0.0 and t_depth > 0 and tumor_af < args.min_allele_fraction:
        filters.append("low_allele_frac")

    # 6. Orientation/strand bias derived from F1R2/F2R1 (propose_variants does not emit SB)
    if tumor_fields and "F1R2" in tumor_fields and "F2R1" in tumor_fields:
        f1r2 = parse_int_list_aligned(tumor_fields.get("F1R2"), num_alleles)
        f2r1 = parse_int_list_aligned(tumor_fields.get("F2R1"), num_alleles)
        ref_f1r2 = f1r2[0]
        ref_f2r1 = f2r1[0]
        alt_f1r2 = f1r2[allele_idx]
        alt_f2r1 = f2r1[allele_idx]
        if None not in (ref_f1r2, ref_f2r1, alt_f1r2, alt_f2r1):
            alt_total = alt_f1r2 + alt_f2r1  # type: ignore[operator]
            if alt_total >= args.min_strand_depth:
                pval = fisher_exact_two_sided(
                    ref_f1r2, ref_f2r1, alt_f1r2, alt_f2r1  # type: ignore[arg-type]
                )
                if pval < args.strand_bias_pvalue:
                    filters.append("strand_bias")
                if min(alt_f1r2, alt_f2r1) < args.min_strand_reads:  # type: ignore[type-var]
                    filters.append("strict_strand")

    # 7. Multiallelic locus (GATK MultiallelicFilter threshold = 5.0)
    passing_alts = sum(1 for v in parse_float_list(info_vals.get("TLOD")) if v > MULTIALLELIC_LOD_THRESHOLD)
    if passing_alts > args.max_alt_alleles:
        filters.append("multiallelic")

    # 8. Clustered events on same haplotype (GATK ClusteredEventsFilter uses > max_events_in_haplotype)
    ecnths = parse_int_list_aligned(info_vals.get("ECNTH"), num_alts)
    valid_ecnths = [v for v in ecnths if v is not None]
    if valid_ecnths and max(valid_ecnths) > args.max_events_in_haplotype:
        filters.append("clustered_events")

    # 9. Polymerase slippage in STRs (aligned with GATK PolymeraseSlippageFilter)
    if "STR" in info_flags and "RU" in info_vals and "RPA" in info_vals and t_depth > 0:
        ru = info_vals["RU"]
        rpa = parse_int_list_aligned(info_vals.get("RPA"), num_alleles)
        rpa_ref = rpa[0]
        rpa_alt = rpa[allele_idx]
        if ru and rpa_ref is not None and rpa_alt is not None:
            is_indel = len(ref) != len(alts[best_idx])
            if (
                is_indel
                and len(ru) * rpa_ref >= args.min_slippage_length
                and abs(rpa_ref - rpa_alt) == 1
            ):
                p_slip = binomial_sf(t_alt_ad, t_depth, args.slippage_rate)
                if p_slip >= args.slippage_pvalue:
                    filters.append("slippage")

    return filters


@contextmanager
def atomic_vcf_output(path: Path) -> Iterator[TextIO]:
    """Publish a VCF only after all records have been validated and written."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        with open_text_write(staged) as output:
            yield output
        staged.replace(path)


def filter_solvus(args: argparse.Namespace, hotspots: set[Tuple[str, int, str, str]]) -> None:
    """Subset relaxed tumor-only calls without reclassifying their somatic status."""
    if args.min_alt_reads < 0 or not 0 <= args.min_allele_fraction <= 1:
        raise ValueError("Expected nonnegative ALT depth and VAF in [0,1]")
    paths = [p.resolve() for p in (args.input, args.output, args.summary, args.hotspot_vcf) if p]
    if len(paths) != len(set(paths)):
        raise ValueError("Input, output, hotspots and summary must be distinct")
    counts: Counter = Counter()
    labels: Counter = Counter()
    header = False
    with open_text_read(args.input) as src, atomic_vcf_output(args.output) as dst:
        for line in src:
            if line.startswith("#"):
                if line.startswith("##INFO=<ID=SB_REVIEW,"):
                    raise ValueError("Expected unprocessed Solvus VCF without SB_REVIEW")
                if line.startswith("#CHROM\t"):
                    if header:
                        raise ValueError("Duplicate VCF column header")
                    header = True
                    dst.write('##INFO=<ID=SB_REVIEW,Number=1,Type=String,Description="Review tier only, not somatic status: primary or reserve">\n')
                    dst.write(f"##schema_solvus_min_ad={args.min_alt_reads}\n")
                    dst.write(f"##schema_solvus_min_vaf={args.min_allele_fraction}\n")
                dst.write(line)
                continue
            if not header:
                raise ValueError("Missing VCF column header")
            chrom, pos, _, ref, alt, _, label, raw = line.rstrip().split("\t")
            flags, info = parse_info(raw)
            if "," in alt or int(info["NDP"]) != 0 or "SB_REVIEW" in info or "SB_REVIEW" in flags:
                raise ValueError(f"Expected unprocessed biallelic tumor-only Solvus at {chrom}:{pos}")
            _, ad = map(int, info["AD"].split(","))
            af = float(info["VAF"])
            if not 0 <= af <= 1 or ad < 0:
                raise ValueError(f"Invalid AD/VAF at {chrom}:{pos}")
            counts["input"] += 1
            if label == "PASS":
                reason = "caller_pass"
            elif hotspots and hotspot_key(chrom, int(pos), ref, alt) in hotspots:
                reason = "hotspot"
            elif int(info["DUPLEX"]) > 0:
                reason = "duplex"
            elif ad < args.min_alt_reads:
                counts["below_ad"] += 1
                continue
            elif af < args.min_allele_fraction:
                counts["below_vaf"] += 1
                continue
            else:
                reason = "depth_vaf"
            # Orientation is a ranking signal only. Retain one-sided low AF calls.
            balanced = min(int(info["F1R2"]), int(info["F2R1"]),
                           *map(int, info["STRAND"].split(","))) >= 2
            tier = "primary" if reason != "depth_vaf" or (balanced and af >= 0.01) else "reserve"
            counts[reason] += 1
            counts[tier] += 1
            counts["kept"] += 1
            labels[label] += 1
            dst.write(line.rstrip() + f";SB_REVIEW={tier}\n")
        if not header:
            raise ValueError("Missing VCF column header")
    if args.summary:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        summary_data = {
            "counts": counts,
            "original_filters": labels,
            "min_alt_reads": args.min_alt_reads,
            "min_vaf": args.min_allele_fraction,
        }
        args.summary.write_text(json.dumps(summary_data, indent=2) + "\n", encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Filter propose_variants or subset relaxed Solvus tumor-only candidates (use --min-allele-fraction 0.005 for high recall)."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input VCF (.vcf/.vcf.gz/.vcf.bgz)")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output VCF (.vcf/.vcf.gz)")
    parser.add_argument("--mode", required=True, choices=["single", "pair", "solvus-single"], help="Calling mode")
    parser.add_argument(
        "--has-germline-resource",
        action="store_true",
        help="Enable germline FILTER tag (omit when no germline resource VCF was supplied).",
    )
    parser.add_argument("--tumor-sample", help="Tumor sample name override")
    parser.add_argument("--normal-sample", help="Normal sample name override")
    parser.add_argument("--hotspot-vcf", type=Path, help="Normalized hotspot VCF for annotating called alleles with INFO/HOTSPOT_ALT")
    parser.add_argument("--min-tlod", type=float, default=6.3, help="Minimum TLOD for weak_evidence (default: 6.3)")
    parser.add_argument(
        "--max-population-af",
        type=float,
        default=0.001,
        help="Max population AF for germline filter via POPAF=-log10(AF) (default: 0.001)",
    )
    parser.add_argument(
        "--max-germline-nlod",
        type=float,
        default=0.0,
        help="Paired-mode NLOD threshold below which site is tagged germline when germline resource is set (default: 0.0)",
    )
    parser.add_argument(
        "--pair-germline-nlod-guard",
        type=float,
        default=2.2,
        help="Paired-mode NLOD upper bound below which POPAF can trigger germline tag (default: 2.2)",
    )
    parser.add_argument(
        "--max-normal-artifact-lod",
        type=float,
        default=0.0,
        help="Paired-mode propose_variants NALOD threshold above which site is tagged normal_artifact (default: 0.0)",
    )
    parser.add_argument(
        "--min-normal-artifact-alt",
        type=int,
        default=2,
        help="Minimum normal alt reads to trigger empirical normal_artifact ratio filter (0 disables; default: 2)",
    )
    parser.add_argument(
        "--max-normal-artifact-ratio",
        type=float,
        default=0.2,
        help="Minimum normal_af / tumor_af ratio for empirical normal_artifact filter (default: 0.2)",
    )
    parser.add_argument(
        "--min-allele-fraction",
        type=float,
        default=None,
        help="Minimum VAF (solvus-single: 0.005, otherwise 0.01; 0 disables)",
    )
    parser.add_argument(
        "--min-strand-reads",
        type=int,
        default=1,
        help="Minimum alt reads in each of F1R2/F2R1 for strict_strand (default: 1)",
    )
    parser.add_argument(
        "--min-strand-depth",
        type=int,
        default=4,
        help="Minimum total alt F1R2+F2R1 count before applying strand filters (default: 4)",
    )
    parser.add_argument(
        "--strand-bias-pvalue",
        type=float,
        default=0.001,
        help="Two-sided Fisher exact test p-value threshold for strand_bias (default: 0.001)",
    )
    parser.add_argument(
        "--max-alt-alleles",
        type=int,
        default=2,
        help="Max passing alt alleles (TLOD > 5.0) before multiallelic tag (default: 2)",
    )
    parser.add_argument(
        "--max-events-in-haplotype",
        type=int,
        default=2,
        help="Max haplotype events (ECNTH) before clustered_events tag (default: 2)",
    )
    parser.add_argument(
        "--min-slippage-length",
        type=int,
        default=8,
        help="Min STR repeat length (len(RU)*RPA[0]) for slippage filter (default: 8)",
    )
    parser.add_argument(
        "--slippage-rate",
        type=float,
        default=0.003,
        help="Expected PCR slippage error rate for slippage filter (default: 0.003)",
    )
    parser.add_argument(
        "--slippage-pvalue",
        type=float,
        default=0.01,
        help="Binomial survival p-value threshold for slippage filter (default: 0.01)",
    )
    parser.add_argument("--min-alt-reads", type=int, default=5, help="Solvus only, minimum ALT depth")
    parser.add_argument("--summary", type=Path, help="Optional JSON summary output path")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    if args.min_allele_fraction is None:
        args.min_allele_fraction = 0.005 if args.mode == "solvus-single" else 0.01
    hotspots = load_hotspots(args.hotspot_vcf) if args.hotspot_vcf else None
    if args.mode == "solvus-single":
        filter_solvus(args, hotspots or set())
        return
    hotspot_alt_count = 0

    max_popaf_threshold: Optional[float] = None
    if args.has_germline_resource:
        if not (0.0 < args.max_population_af <= 1.0):
            parser.error("--max-population-af must be in (0, 1]")
        max_popaf_threshold = -math.log10(args.max_population_af)

    enabled_filters = active_filter_names(args.mode, args.has_germline_resource, args.min_allele_fraction)
    existing_filter_ids: set[str] = set()
    header_tumor: Optional[str] = None
    header_normal: Optional[str] = None
    tumor_idx: Optional[int] = None
    normal_idx: Optional[int] = None
    filters_injected = False

    total_records = 0
    pass_records = 0
    tag_counts: Counter[str] = Counter()

    def write_filter_headers(fh: TextIO) -> None:
        nonlocal filters_injected
        if filters_injected:
            return
        if hotspots is not None:
            fh.write('##INFO=<ID=HOTSPOT_ALT,Number=A,Type=Integer,Description="ALT matches the hotspot catalog (1=yes, 0=no), independent of read support">\n')
        if "PASS" not in existing_filter_ids:
            fh.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        for fname in enabled_filters:
            if fname not in existing_filter_ids:
                desc = FILTER_DESCRIPTIONS[fname]
                fh.write(f'##FILTER=<ID={fname},Description="{desc}">\n')
        filters_injected = True

    with open_text_read(args.input) as fin, open_text_write(args.output) as fout:
        for raw_line in fin:
            if raw_line.startswith("##"):
                if hotspots is not None and raw_line.startswith("##INFO=<ID=HOTSPOT_ALT,"):
                    continue
                if raw_line.startswith("##FILTER=<ID="):
                    fid = raw_line[len("##FILTER=<ID=") :].split(",", 1)[0].split(">", 1)[0]
                    existing_filter_ids.add(fid)
                elif raw_line.startswith("##tumor_sample="):
                    header_tumor = raw_line[len("##tumor_sample=") :].strip()
                elif raw_line.startswith("##normal_sample="):
                    header_normal = raw_line[len("##normal_sample=") :].strip()
                elif raw_line.startswith("##filtering_status="):
                    fout.write("##filtering_status=Filtered by filter_somatic_vcf.py (GATK-aligned tags)\n")
                    continue
                fout.write(raw_line)
                continue

            if raw_line.startswith("#CHROM"):
                write_filter_headers(fout)
                fout.write(raw_line)
                cols = raw_line.rstrip("\r\n").split("\t")
                sample_names = cols[9:] if len(cols) > 9 else []
                tumor_idx, normal_idx = resolve_sample_indices(
                    sample_names,
                    header_tumor,
                    header_normal,
                    args.tumor_sample,
                    args.normal_sample,
                    args.mode,
                )
                continue

            stripped = raw_line.rstrip("\r\n")
            if not stripped:
                continue
            fields = stripped.split("\t")
            if len(fields) < 8:
                fout.write(raw_line)
                continue

            ref = fields[3]
            alts = fields[4].split(",")
            info_flags, info_vals = parse_info(fields[7])
            if hotspots is not None:
                hits = [int(hotspot_key(fields[0], int(fields[1]), ref, alt) in hotspots) for alt in alts]
                hotspot_alt_count += sum(hits)
                tokens = [v for v in fields[7].split(";") if v not in ("", ".") and not v.startswith("HOTSPOT_ALT=")]
                tokens.append("HOTSPOT_ALT=" + ",".join(map(str, hits)))
                fields[7] = ";".join(tokens)
            fmt = fields[8] if len(fields) > 8 else ""
            samples = fields[9:] if len(fields) > 9 else []

            tags = evaluate_record(
                ref=ref,
                alts=alts,
                info_flags=info_flags,
                info_vals=info_vals,
                fmt=fmt,
                samples=samples,
                tumor_idx=tumor_idx,
                normal_idx=normal_idx,
                args=args,
                max_popaf_threshold=max_popaf_threshold,
            )

            total_records += 1
            if not tags:
                fields[6] = "PASS"
                pass_records += 1
            else:
                fields[6] = ";".join(tags)
                for t in tags:
                    tag_counts[t] += 1

            fout.write("\t".join(fields) + "\n")

    if args.summary:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        summary_data = {
            "mode": args.mode,
            "has_germline_resource": args.has_germline_resource,
            "total_records": total_records,
            "hotspot_alt_count": hotspot_alt_count if hotspots is not None else None,
            "pass_records": pass_records,
            "filtered_records": total_records - pass_records,
            "enabled_filters": enabled_filters,
            "tag_counts": {k: tag_counts.get(k, 0) for k in enabled_filters},
        }
        args.summary.write_text(json.dumps(summary_data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
