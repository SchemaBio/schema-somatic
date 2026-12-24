#!/usr/bin/env python3
"""Filter and assign FILTER tags to Loligo v0.0.1 SV/fusion VCF records.

Designed around Loligo's actual VCF 4.2 fields:
  FILTER:     BUDGET_EXCEEDED
  INFO:       SVTYPE, END, SVLEN, MATEID, EVENT, EVENTTYPE, IMPRECISE,
              SR, CIGAR, PE, SC, UNIQ_FRAG, DUP_FRAG, AMBIG_FRAG,
              MEAN_MAPQ, DEPTH_A, DEPTH_B, AF, METHODS, TECH_FLAGS,
              TARGET_A, TARGET_B
  TECH_FLAGS: LOW_MAPQ, AMBIGUOUS_MAPPING, PAIR_ONLY, CLIP_ONLY, UNRESOLVED,
              BUDGET_EXCEEDED
  METHODS:    sa_split, cigar_event, discordant_pair, soft_clip,
              clip_consensus, clip_pe_rescue

Key behavior:
  - Event-aware (two-pass): records sharing INFO/EVENT (e.g., paired BND rows)
    receive the exact same ordered union of FILTER tags so no half-events leak.
  - Supports matched-normal VCF filtering (`germline`) and Panel-of-Normals VCF
    filtering (`panel_of_normals`), enabled only when the corresponding VCF is given.
  - Pure Python stdlib (compatible with Python 3.9+).
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, TextIO, Tuple


FILTER_DESCRIPTIONS: Dict[str, str] = {
    "BUDGET_EXCEEDED": "Candidate cluster reached Loligo deterministic work budget limit",
    "panel_of_normals": "Breakpoint matches a recurrent artifact in Panel of Normals",
    "germline": "Breakpoint matches a candidate observed in the matched normal sample",
    "low_support": "Insufficient supporting fragments (UNIQ_FRAG, SR+CIGAR, PE, or SC)",
    "low_depth": "Minimum breakend read depth min(DEPTH_A,DEPTH_B) below threshold",
    "low_af": "Approximate allele fraction AF=UNIQ_FRAG/max(DEPTH_A,DEPTH_B) below threshold",
    "low_mapq": "Low mean mapping quality or LOW_MAPQ technical flag",
    "ambiguous_mapping": "High fraction of ambiguous/multi-mapping fragments (AMBIG_FRAG/UNIQ_FRAG)",
    "unpaired_breakend": "Unresolved single-end breakend (CLIP_ONLY or UNRESOLVED)",
    "short_event": "Intra-chromosomal SV span/length below minimum threshold",
    "high_dup_ratio": "Duplicate fragment fraction exceeds threshold",
}

BND_ALT_RE = re.compile(r"([\[\]])([^:\[\]]+):(\d+)([\[\]])")


def open_text_read(path: Path) -> TextIO:
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def open_text_write(path: Path) -> TextIO:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        return gzip.open(path, "wt", encoding="utf-8")
    return path.open("w", encoding="utf-8")


def parse_info(info_str: str) -> Tuple[Set[str], Dict[str, str]]:
    flags: Set[str] = set()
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


def parse_int(val: Optional[str]) -> Optional[int]:
    if val is None or val in {"", "."}:
        return None
    try:
        return int(val)
    except ValueError:
        return None


def parse_float(val: Optional[str]) -> Optional[float]:
    if val is None or val in {"", "."}:
        return None
    try:
        return float(val)
    except ValueError:
        return None


def parse_csv_set(val: Optional[str]) -> Set[str]:
    if not val or val == ".":
        return set()
    return {item.strip() for item in val.split(",") if item.strip()}


def parse_bnd_alt(alt: str) -> Optional[Tuple[str, int, str]]:
    """Parse VCF 4.2 BND ALT string into (mate_chrom, mate_pos, bracket_type)."""
    match = BND_ALT_RE.search(alt)
    if not match:
        return None
    b_open, chrom, pos_str, b_close = match.groups()
    if b_open != b_close:
        return None
    # Distinguish mate orientation side: N[c:p[ (right_fwd), N]c:p] (right_rev),
    # [c:p[N (left_fwd), ]c:p]N (left_rev).
    is_right_join = alt.startswith(match.group(0)) is False
    side = "R" if is_right_join else "L"
    return chrom, int(pos_str), f"{side}{b_open}"


def canonical_breakend_key(
    chrom: str,
    pos: int,
    alt: str,
    info_vals: Dict[str, str],
) -> Tuple[str, Tuple]:
    """Return ('paired', (c1, p1, c2, p2, orient)) | ('symbolic', (chrom, svtype, pos, end)) | ('single', (chrom, pos))."""
    svtype = info_vals.get("SVTYPE", "")
    if svtype == "BND":
        mate = parse_bnd_alt(alt)
        if mate is not None:
            mchrom, mpos, morient = mate
            a = (chrom, pos)
            b = (mchrom, mpos)
            if a <= b:
                return ("paired", (a[0], a[1], b[0], b[1], morient))
            return ("paired", (b[0], b[1], a[0], a[1], morient))
        return ("single", (chrom, pos))
    end = parse_int(info_vals.get("END")) or pos
    return ("symbolic", (chrom, svtype, pos, end))


class BreakpointIndex:
    """Fast bucketed index for matching SV breakends within tolerance `match_dist`."""

    def __init__(self, match_dist: int) -> None:
        self.match_dist = max(0, match_dist)
        self.bucket_size = max(1, self.match_dist)
        self.paired: Dict[Tuple[str, str, int], List[Tuple[int, int]]] = defaultdict(list)
        self.symbolic: Dict[Tuple[str, str, int], List[Tuple[int, int]]] = defaultdict(list)
        self.single: Dict[Tuple[str, int], List[int]] = defaultdict(list)

    def add_vcf(self, path: Path) -> None:
        with open_text_read(path) as fh:
            for raw_line in fh:
                if not raw_line or raw_line.startswith("#"):
                    continue
                cols = raw_line.rstrip("\r\n").split("\t")
                if len(cols) < 8:
                    continue
                chrom = cols[0]
                pos = int(cols[1])
                alt = cols[4].split(",", 1)[0]
                _, info_vals = parse_info(cols[7])
                kind, data = canonical_breakend_key(chrom, pos, alt, info_vals)
                if kind == "paired":
                    c1, p1, c2, p2, _ = data
                    b = p1 // self.bucket_size
                    self.paired[(c1, c2, b)].append((p1, p2))
                elif kind == "symbolic":
                    c, svtype, p1, p2 = data
                    b = p1 // self.bucket_size
                    self.symbolic[(c, svtype, b)].append((p1, p2))
                else:
                    c, p1 = data
                    b = p1 // self.bucket_size
                    self.single[(c, b)].append(p1)

    def matches(self, chrom: str, pos: int, alt: str, info_vals: Dict[str, str]) -> bool:
        d = self.match_dist
        kind, data = canonical_breakend_key(chrom, pos, alt, info_vals)
        if kind == "paired":
            c1, p1, c2, p2, _ = data
            b = p1 // self.bucket_size
            for nb in (b - 1, b, b + 1):
                for np1, np2 in self.paired.get((c1, c2, nb), ()):
                    if abs(p1 - np1) <= d and abs(p2 - np2) <= d:
                        return True
            return False
        if kind == "symbolic":
            c, svtype, p1, p2 = data
            b = p1 // self.bucket_size
            for nb in (b - 1, b, b + 1):
                for np1, np2 in self.symbolic.get((c, svtype, nb), ()):
                    if abs(p1 - np1) <= d and abs(p2 - np2) <= d:
                        return True
            return False
        c, p1 = data
        b = p1 // self.bucket_size
        for nb in (b - 1, b, b + 1):
            for np1 in self.single.get((c, nb), ()):
                if abs(p1 - np1) <= d:
                    return True
        return False


def active_filter_names(
    has_pon: bool,
    has_normal: bool,
    filter_single_breakends: bool,
    include_single_sample: bool,
) -> List[str]:
    names = ["BUDGET_EXCEEDED"]
    if has_pon:
        names.append("panel_of_normals")
    if has_normal:
        names.append("germline")
    if include_single_sample:
        names.extend(["low_support", "low_depth", "low_af", "low_mapq", "ambiguous_mapping"])
        if filter_single_breakends:
            names.append("unpaired_breakend")
        names.extend(["short_event", "high_dup_ratio"])
    return names


def event_span_bp(
    chrom: str,
    pos: int,
    alt: str,
    info_vals: Dict[str, str],
) -> Optional[int]:
    """Return intra-chromosomal event span/length in bp, or None for inter-chromosomal/single breakends."""
    svtype = info_vals.get("SVTYPE", "")
    svlen = parse_int(info_vals.get("SVLEN"))
    if svlen is not None and svtype in {"DEL", "DUP", "INV", "INS"}:
        return abs(svlen)
    if svtype == "BND":
        mate = parse_bnd_alt(alt)
        if mate is not None and mate[0] == chrom:
            return abs(mate[1] - pos)
    return None


def evaluate_record(
    chrom: str,
    pos: int,
    alt: str,
    raw_filter: str,
    info_flags: Set[str],
    info_vals: Dict[str, str],
    args: argparse.Namespace,
    pon_index: Optional[BreakpointIndex],
    normal_index: Optional[BreakpointIndex],
    apply_single_sample: bool,
) -> List[str]:
    tags: List[str] = []
    tech_flags = parse_csv_set(info_vals.get("TECH_FLAGS"))
    methods = parse_csv_set(info_vals.get("METHODS"))
    raw_filters = [tok.strip() for tok in raw_filter.split(";") if tok.strip() and tok.strip() not in {".", "PASS"}]

    # Preserve pre-existing non-PASS FILTER tags (e.g., from Loligo built-in soft-filtering).
    for tok in raw_filters:
        if tok not in tags:
            tags.append(tok)

    if "BUDGET_EXCEEDED" in tech_flags and "BUDGET_EXCEEDED" not in tags:
        tags.append("BUDGET_EXCEEDED")

    if pon_index is not None and pon_index.matches(chrom, pos, alt, info_vals):
        if "panel_of_normals" not in tags:
            tags.append("panel_of_normals")

    if normal_index is not None and normal_index.matches(chrom, pos, alt, info_vals):
        if "germline" not in tags:
            tags.append("germline")

    if not apply_single_sample:
        return tags

    uniq_frag = parse_int(info_vals.get("UNIQ_FRAG"))
    sr = parse_int(info_vals.get("SR")) or 0
    cigar = parse_int(info_vals.get("CIGAR")) or 0
    pe = parse_int(info_vals.get("PE")) or 0
    sc = parse_int(info_vals.get("SC")) or 0
    is_pair_only = "PAIR_ONLY" in tech_flags
    is_clip_only = "CLIP_ONLY" in tech_flags
    is_imprecise = "IMPRECISE" in info_flags
    is_clip_pe_rescue = "clip_pe_rescue" in methods

    if uniq_frag is not None and uniq_frag < args.min_uniq_frag:
        tags.append("low_support")
    elif is_clip_only:
        if sc < args.min_clip_only:
            tags.append("low_support")
    elif is_pair_only or is_imprecise:
        if pe < args.min_pe_only or (is_clip_pe_rescue and sc < args.min_clip_only):
            tags.append("low_support")
    else:
        # Exact paired breakpoint: require both split/CIGAR and discordant-pair evidence.
        if (sr + cigar) < args.min_exact_support or pe < args.min_paired_pe:
            tags.append("low_support")

    depth_a = parse_int(info_vals.get("DEPTH_A"))
    depth_b = parse_int(info_vals.get("DEPTH_B"))
    if depth_a is not None and depth_b is not None and min(depth_a, depth_b) < args.min_depth:
        tags.append("low_depth")

    af = parse_float(info_vals.get("AF"))
    if af is not None and af < args.min_af:
        tags.append("low_af")

    mean_mapq = parse_float(info_vals.get("MEAN_MAPQ"))
    if "LOW_MAPQ" in tech_flags or (mean_mapq is not None and mean_mapq < args.min_mean_mapq):
        tags.append("low_mapq")

    # Loligo sets TECH_FLAGS=AMBIGUOUS_MAPPING whenever any SA:Z/secondary fragment exists
    # (AMBIG_FRAG often equals SR on genuine split-read fusions), so filter strictly by ratio.
    ambig_frag = parse_int(info_vals.get("AMBIG_FRAG")) or 0
    if uniq_frag is not None and uniq_frag > 0 and (ambig_frag / uniq_frag) > args.max_ambig_frac:
        tags.append("ambiguous_mapping")

    if args.filter_single_breakends and (is_clip_only or "UNRESOLVED" in tech_flags):
        tags.append("unpaired_breakend")

    span = event_span_bp(chrom, pos, alt, info_vals)
    if span is not None:
        min_span = args.min_imprecise_sv_size if (is_imprecise or is_pair_only) else args.min_sv_size
        if span < min_span:
            tags.append("short_event")

    dup_frag = parse_int(info_vals.get("DUP_FRAG")) or 0
    if uniq_frag is not None and dup_frag > 0:
        dup_ratio = dup_frag / (uniq_frag + dup_frag)
        if dup_ratio > args.max_dup_frac:
            tags.append("high_dup_ratio")

    return tags


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Assign event-consistent FILTER tags to Loligo SV/fusion VCF."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input Loligo VCF (.vcf/.vcf.gz/.vcf.bgz)")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output filtered VCF (.vcf/.vcf.gz)")
    parser.add_argument("--pass-output", type=Path, help="Optional PASS-only VCF output path (to accelerate VepSV)")
    parser.add_argument(
        "--mode",
        choices=("auto", "merge", "full"),
        default="auto",
        help=(
            "merge: preserve Loligo built-in soft FILTER tags and only append germline/panel_of_normals; "
            "full: also apply single-sample soft-filter rules; "
            "auto: use merge when header declares built-in soft-filter tags, else full (default: auto)"
        ),
    )
    parser.add_argument("--normal-vcf", type=Path, help="Matched normal Loligo VCF for germline tagging")
    parser.add_argument("--pon-vcf", type=Path, help="Panel-of-Normals SV VCF for panel_of_normals tagging")
    parser.add_argument("--match-dist", type=int, default=50, help="Breakpoint matching tolerance in bp (default: 50)")
    parser.add_argument("--min-uniq-frag", type=int, default=4, help="Min UNIQ_FRAG support (default: 4)")
    parser.add_argument("--min-exact-support", type=int, default=3, help="Min SR+CIGAR support for exact paired events (default: 3)")
    parser.add_argument("--min-paired-pe", type=int, default=2, help="Min PE support for exact paired events (default: 2)")
    parser.add_argument("--min-pe-only", type=int, default=5, help="Min PE support for PAIR_ONLY/IMPRECISE events (default: 5)")
    parser.add_argument("--min-clip-only", type=int, default=6, help="Min SC support for CLIP_ONLY/clip_pe_rescue events (default: 6)")
    parser.add_argument("--min-depth", type=int, default=10, help="Min breakend depth min(DEPTH_A,DEPTH_B) (default: 10)")
    parser.add_argument("--min-af", type=float, default=0.005, help="Min AF=UNIQ_FRAG/max(DEPTH_A,DEPTH_B) (default: 0.005)")
    parser.add_argument("--min-mean-mapq", type=float, default=20.0, help="Min MEAN_MAPQ (default: 20.0)")
    parser.add_argument("--max-ambig-frac", type=float, default=0.5, help="Max AMBIG_FRAG/UNIQ_FRAG ratio (default: 0.5)")
    parser.add_argument("--min-sv-size", type=int, default=100, help="Min intra-chromosomal SV size in bp for exact events (default: 100)")
    parser.add_argument(
        "--min-imprecise-sv-size",
        type=int,
        default=1000,
        help="Min intra-chromosomal SV size in bp for IMPRECISE/PAIR_ONLY events (default: 1000)",
    )
    parser.add_argument("--max-dup-frac", type=float, default=0.85, help="Max DUP_FRAG/(UNIQ_FRAG+DUP_FRAG) ratio (default: 0.85)")
    parser.add_argument(
        "--keep-single-breakends",
        dest="filter_single_breakends",
        action="store_false",
        default=True,
        help="Do not tag CLIP_ONLY / UNRESOLVED single breakends as unpaired_breakend",
    )
    parser.add_argument("--summary", type=Path, help="Optional JSON summary path")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    pon_index: Optional[BreakpointIndex] = None
    if args.pon_vcf is not None:
        pon_index = BreakpointIndex(args.match_dist)
        pon_index.add_vcf(args.pon_vcf)

    normal_index: Optional[BreakpointIndex] = None
    if args.normal_vcf is not None:
        normal_index = BreakpointIndex(args.match_dist)
        normal_index.add_vcf(args.normal_vcf)

    header_lines: List[str] = []
    chrom_line: Optional[str] = None
    existing_filter_ids: Set[str] = set()
    raw_records: List[List[str]] = []

    with open_text_read(args.input) as fin:
        for raw_line in fin:
            if raw_line.startswith("##"):
                if raw_line.startswith("##FILTER=<ID="):
                    fid = raw_line[len("##FILTER=<ID=") :].split(",", 1)[0].split(">", 1)[0]
                    existing_filter_ids.add(fid)
                header_lines.append(raw_line)
                continue
            if raw_line.startswith("#CHROM"):
                chrom_line = raw_line
                continue
            stripped = raw_line.rstrip("\r\n")
            if not stripped:
                continue
            cols = stripped.split("\t")
            if len(cols) < 8:
                continue
            raw_records.append(cols)

    has_builtin_soft_filter = "PASS" in existing_filter_ids and "low_support" in existing_filter_ids
    if args.mode == "merge":
        apply_single_sample = False
    elif args.mode == "full":
        apply_single_sample = True
    else:
        apply_single_sample = not has_builtin_soft_filter

    enabled_filters = active_filter_names(
        has_pon=pon_index is not None,
        has_normal=normal_index is not None,
        filter_single_breakends=args.filter_single_breakends,
        include_single_sample=apply_single_sample,
    )
    canonical_order = [
        "BUDGET_EXCEEDED",
        "panel_of_normals",
        "germline",
        "low_support",
        "low_depth",
        "low_af",
        "low_mapq",
        "ambiguous_mapping",
        "unpaired_breakend",
        "short_event",
        "high_dup_ratio",
    ]
    filter_order = {name: idx for idx, name in enumerate(canonical_order)}

    records: List[List[str]] = []
    event_tags: Dict[str, Set[str]] = defaultdict(set)
    record_event_keys: List[str] = []

    for cols in raw_records:
        chrom = cols[0]
        pos = int(cols[1])
        rec_id = cols[2]
        alt = cols[4].split(",", 1)[0]
        raw_filter = cols[6]
        info_flags, info_vals = parse_info(cols[7])

        tags = evaluate_record(
            chrom=chrom,
            pos=pos,
            alt=alt,
            raw_filter=raw_filter,
            info_flags=info_flags,
            info_vals=info_vals,
            args=args,
            pon_index=pon_index,
            normal_index=normal_index,
            apply_single_sample=apply_single_sample,
        )
        ev_key = info_vals.get("EVENT") or (rec_id if rec_id != "." else f"{chrom}:{pos}:{alt}")
        event_tags[ev_key].update(tags)
        record_event_keys.append(ev_key)
        records.append(cols)

    total_records = len(records)
    pass_records = 0
    tag_counts: Counter[str] = Counter()
    event_pass_counts: Dict[str, bool] = {}
    pass_lines: List[str] = []

    with open_text_write(args.output) as fout:
        for line in header_lines:
            fout.write(line)
        if "PASS" not in existing_filter_ids:
            fout.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        for fname in enabled_filters:
            if fname not in existing_filter_ids:
                fout.write(f'##FILTER=<ID={fname},Description="{FILTER_DESCRIPTIONS[fname]}">\n')
        if chrom_line is not None:
            fout.write(chrom_line)

        for cols, ev_key in zip(records, record_event_keys):
            ordered = sorted(event_tags[ev_key], key=lambda t: (filter_order.get(t, 999), t))
            if not ordered:
                cols[6] = "PASS"
                pass_records += 1
                event_pass_counts[ev_key] = True
                line_out = "\t".join(cols) + "\n"
                if args.pass_output is not None:
                    pass_lines.append(line_out)
            else:
                cols[6] = ";".join(ordered)
                event_pass_counts[ev_key] = False
                for t in ordered:
                    tag_counts[t] += 1
                line_out = "\t".join(cols) + "\n"
            fout.write(line_out)

    if args.pass_output is not None:
        with open_text_write(args.pass_output) as fpass:
            for line in header_lines:
                fpass.write(line)
            if "PASS" not in existing_filter_ids:
                fpass.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
            for fname in enabled_filters:
                if fname not in existing_filter_ids:
                    fpass.write(f'##FILTER=<ID={fname},Description="{FILTER_DESCRIPTIONS[fname]}">\n')
            if chrom_line is not None:
                fpass.write(chrom_line)
            for line_out in pass_lines:
                fpass.write(line_out)

    if args.summary:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        total_events = len(event_pass_counts)
        pass_events = sum(1 for ok in event_pass_counts.values() if ok)
        summary_tags = sorted(set(enabled_filters) | set(tag_counts.keys()), key=lambda t: (filter_order.get(t, 999), t))
        summary_data = {
            "mode_requested": args.mode,
            "mode_effective": "full" if apply_single_sample else "merge",
            "has_builtin_soft_filter": has_builtin_soft_filter,
            "total_records": total_records,
            "pass_records": pass_records,
            "filtered_records": total_records - pass_records,
            "total_events": total_events,
            "pass_events": pass_events,
            "filtered_events": total_events - pass_events,
            "has_normal_vcf": normal_index is not None,
            "has_pon_vcf": pon_index is not None,
            "enabled_filters": enabled_filters,
            "tag_counts": {k: tag_counts.get(k, 0) for k in summary_tags},
        }
        args.summary.write_text(json.dumps(summary_data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
