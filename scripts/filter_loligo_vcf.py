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
    "low_support": "Insufficient unique non-duplicate supporting fragments",
    "low_af": "Approximate allele fraction AF=UNIQ_FRAG/max(DEPTH_A,DEPTH_B) below threshold",
    "low_mapq": "Low mean mapping quality or LOW_MAPQ technical flag",
    "ambiguous_mapping": "High fraction of ambiguous/multi-mapping fragments or AMBIGUOUS_MAPPING flag",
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
) -> List[str]:
    names = ["BUDGET_EXCEEDED"]
    if has_pon:
        names.append("panel_of_normals")
    if has_normal:
        names.append("germline")
    names.extend(["low_support", "low_af", "low_mapq", "ambiguous_mapping"])
    if filter_single_breakends:
        names.append("unpaired_breakend")
    names.extend(["short_event", "high_dup_ratio"])
    return names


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
) -> List[str]:
    tags: List[str] = []
    tech_flags = parse_csv_set(info_vals.get("TECH_FLAGS"))
    raw_filters = {tok.strip() for tok in raw_filter.split(";") if tok.strip() and tok.strip() not in {".", "PASS"}}

    if "BUDGET_EXCEEDED" in raw_filters or "BUDGET_EXCEEDED" in tech_flags:
        tags.append("BUDGET_EXCEEDED")

    if pon_index is not None and pon_index.matches(chrom, pos, alt, info_vals):
        tags.append("panel_of_normals")

    if normal_index is not None and normal_index.matches(chrom, pos, alt, info_vals):
        tags.append("germline")

    uniq_frag = parse_int(info_vals.get("UNIQ_FRAG"))
    pe = parse_int(info_vals.get("PE")) or 0
    sc = parse_int(info_vals.get("SC")) or 0
    is_pair_only = "PAIR_ONLY" in tech_flags
    is_clip_only = "CLIP_ONLY" in tech_flags
    if uniq_frag is not None:
        if uniq_frag < args.min_uniq_frag:
            tags.append("low_support")
        elif is_pair_only and pe < args.min_pe_only:
            tags.append("low_support")
        elif is_clip_only and sc < args.min_clip_only:
            tags.append("low_support")

    af = parse_float(info_vals.get("AF"))
    if af is not None and af < args.min_af:
        tags.append("low_af")

    mean_mapq = parse_float(info_vals.get("MEAN_MAPQ"))
    if "LOW_MAPQ" in tech_flags or (mean_mapq is not None and mean_mapq < args.min_mean_mapq):
        tags.append("low_mapq")

    ambig_frag = parse_int(info_vals.get("AMBIG_FRAG")) or 0
    if "AMBIGUOUS_MAPPING" in tech_flags or (
        uniq_frag is not None and uniq_frag > 0 and (ambig_frag / uniq_frag) > args.max_ambig_frac
    ):
        tags.append("ambiguous_mapping")

    if args.filter_single_breakends and (is_clip_only or "UNRESOLVED" in tech_flags):
        tags.append("unpaired_breakend")

    svtype = info_vals.get("SVTYPE", "")
    svlen = parse_int(info_vals.get("SVLEN"))
    if svlen is not None and svtype in {"DEL", "DUP", "INV", "INS"} and abs(svlen) < args.min_sv_size:
        tags.append("short_event")
    elif svtype == "BND":
        mate = parse_bnd_alt(alt)
        eventtype = info_vals.get("EVENTTYPE", "")
        if mate is not None and mate[0] == chrom and eventtype in {"DEL", "DUP", "INV"}:
            if abs(mate[1] - pos) < args.min_sv_size:
                tags.append("short_event")

    dup_frag = parse_int(info_vals.get("DUP_FRAG")) or 0
    if uniq_frag is not None and dup_frag > 0:
        dup_ratio = dup_frag / (uniq_frag + dup_frag)
        if dup_ratio > args.max_dup_frac:
            tags.append("high_dup_ratio")

    return tags


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Assign event-consistent FILTER tags to Loligo v0.0.1 SV/fusion VCF."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input Loligo VCF (.vcf/.vcf.gz/.vcf.bgz)")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output filtered VCF (.vcf/.vcf.gz)")
    parser.add_argument("--normal-vcf", type=Path, help="Matched normal Loligo VCF for germline tagging")
    parser.add_argument("--pon-vcf", type=Path, help="Panel-of-Normals SV VCF for panel_of_normals tagging")
    parser.add_argument("--match-dist", type=int, default=50, help="Breakpoint matching tolerance in bp (default: 50)")
    parser.add_argument("--min-uniq-frag", type=int, default=4, help="Min UNIQ_FRAG support (default: 4)")
    parser.add_argument("--min-pe-only", type=int, default=5, help="Min PE support for PAIR_ONLY events (default: 5)")
    parser.add_argument("--min-clip-only", type=int, default=6, help="Min SC support for CLIP_ONLY events (default: 6)")
    parser.add_argument("--min-af", type=float, default=0.005, help="Min AF=UNIQ_FRAG/max(DEPTH_A,DEPTH_B) (default: 0.005)")
    parser.add_argument("--min-mean-mapq", type=float, default=20.0, help="Min MEAN_MAPQ (default: 20.0)")
    parser.add_argument("--max-ambig-frac", type=float, default=0.5, help="Max AMBIG_FRAG/UNIQ_FRAG ratio (default: 0.5)")
    parser.add_argument("--min-sv-size", type=int, default=50, help="Min intra-chromosomal SV size in bp (default: 50)")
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

    enabled_filters = active_filter_names(
        has_pon=pon_index is not None,
        has_normal=normal_index is not None,
        filter_single_breakends=args.filter_single_breakends,
    )
    filter_order = {name: idx for idx, name in enumerate(enabled_filters)}

    header_lines: List[str] = []
    chrom_line: Optional[str] = None
    existing_filter_ids: Set[str] = set()
    records: List[List[str]] = []
    event_tags: Dict[str, Set[str]] = defaultdict(set)
    record_event_keys: List[str] = []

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
            )
            ev_key = info_vals.get("EVENT") or (rec_id if rec_id != "." else f"{chrom}:{pos}:{alt}")
            event_tags[ev_key].update(tags)
            record_event_keys.append(ev_key)
            records.append(cols)

    total_records = len(records)
    pass_records = 0
    tag_counts: Counter[str] = Counter()
    event_pass_counts: Dict[str, bool] = {}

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
            ordered = sorted(event_tags[ev_key], key=lambda t: filter_order.get(t, 999))
            if not ordered:
                cols[6] = "PASS"
                pass_records += 1
                event_pass_counts[ev_key] = True
            else:
                cols[6] = ";".join(ordered)
                event_pass_counts[ev_key] = False
                for t in ordered:
                    tag_counts[t] += 1
            fout.write("\t".join(cols) + "\n")

    if args.summary:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        total_events = len(event_pass_counts)
        pass_events = sum(1 for ok in event_pass_counts.values() if ok)
        summary_data = {
            "total_records": total_records,
            "pass_records": pass_records,
            "filtered_records": total_records - pass_records,
            "total_events": total_events,
            "pass_events": pass_events,
            "filtered_events": total_events - pass_events,
            "has_normal_vcf": normal_index is not None,
            "has_pon_vcf": pon_index is not None,
            "enabled_filters": enabled_filters,
            "tag_counts": {k: tag_counts.get(k, 0) for k in enabled_filters},
        }
        args.summary.write_text(json.dumps(summary_data, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
