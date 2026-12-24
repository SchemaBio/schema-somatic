#!/usr/bin/env python3
"""Format VepSV-annotated Loligo VCF into one-row-per-EVENT SV/fusion TSV report.

Key behaviors:
  - Uses VepSV CSQ Allele marker (local breakend contains '.' and no '['/']') so
    each BND record picks annotations for its own genomic coordinate rather than
    its remote mate.
  - Selects the best transcript per breakend with priority:
      protein_coding > other biotypes, MANE_SELECT > CANONICAL=YES,
      has EXON/INTRON, highest IMPACT, smallest DISTANCE, deterministic tie-break.
  - Infers fusion partner role (5p vs 3p) from BND bracket retained side and
    transcript STRAND:
      strand +1: left-retained (N[... or N]...) -> 5p, right-retained ([...N or ]...N) -> 3p
      strand -1: right-retained -> 5p, left-retained -> 3p
    When one breakend is 5p and the other is 3p (IN_ORIENTATION), partner A is
    always ordered as the 5p gene so fusion_name is canonical `5p--3p`.
  - Optionally annotates coding reading frame (`IN_FRAME` / `OUT_OF_FRAME` / `UNKNOWN` / `NA`)
    using a RefSeq GTF (e.g. `hg19.ncbiRefSeq.gtf.gz`), matching exact transcript ID first
    and falling back to versionless `NM_*` IDs.
  - Annotates reciprocal balanced events (`is_reciprocal`, `reciprocal_event_id`) when two
    distinct paired BND events match both coordinates within `--reciprocal-dist` and carry
    opposite `retained_side` orientations on both breakends.
  - Enhances IGH rearrangement / enhancer-hijacking annotation (`is_igh_rearrangement`,
    `igh_mechanism`, `igh_region`) using a configurable region JSON (`data/igh_regions.json`)
    covering IGH (14q32) and classic partner breakpoint radii (CCND1, MYC, BCL2,
    FGFR3/NSD2 joint intergenic span, BCL6, MAF, MAFB) for GRCh37/GRCh38.
  - Pure Python stdlib (compatible with Python 3.9+).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, TextIO, Tuple

BND_ALT_RE = re.compile(r"([\[\]])([^:\[\]]+):(\d+)([\[\]])")
CYTOBAND_PREFIX_RE = re.compile(r"^[pqPQ]")
GTF_TX_RE = re.compile(r'transcript_id "([^"]+)"')

IMPACT_RANK = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3, "": 4}
CLASS_RANK = {"FUSION": 0, "IGH_REARRANGEMENT": 0, "INTRAGENIC_SV": 1, "INTERGENIC_SV": 2, "SINGLE_BREAKEND": 3}

REPORT_COLUMNS = [
    "event_id",
    "sv_class",
    "event_type",
    "filter",
    "fusion_name",
    "orientation_status",
    "reading_frame",
    "frame_detail",
    "is_reciprocal",
    "reciprocal_event_id",
    "is_igh_rearrangement",
    "igh_mechanism",
    "igh_region",
    "span_bp",
    "af",
    "uniq_frag",
    "dp",
    "sr",
    "cigar",
    "pe",
    "sc",
    "dup_frag",
    "ambig_frag",
    "mean_mapq",
    "depth_a",
    "depth_b",
    "chrom_a",
    "pos_a",
    "cytoband_a",
    "gene_a",
    "hgnc_a",
    "transcript_a",
    "strand_a",
    "biotype_a",
    "exon_a",
    "intron_a",
    "consequence_a",
    "impact_a",
    "domains_a",
    "nearest_a",
    "distance_a",
    "target_a",
    "retained_side_a",
    "role_a",
    "cipos_a",
    "alt_a",
    "chrom_b",
    "pos_b",
    "cytoband_b",
    "gene_b",
    "hgnc_b",
    "transcript_b",
    "strand_b",
    "biotype_b",
    "exon_b",
    "intron_b",
    "consequence_b",
    "impact_b",
    "domains_b",
    "nearest_b",
    "distance_b",
    "target_b",
    "retained_side_b",
    "role_b",
    "cipos_b",
    "alt_b",
    "imprecise",
    "homlen",
    "homseq",
    "methods",
    "tech_flags",
]


def open_text_read(path: Path) -> TextIO:
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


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


def parse_bnd_mate(alt: str) -> Tuple[Optional[str], Optional[int], str]:
    """Return (mate_chrom, mate_pos, retained_side) where retained_side in {'L', 'R', ''}."""
    match = BND_ALT_RE.search(alt)
    if not match:
        return None, None, ""
    b_open, chrom, pos_str, b_close = match.groups()
    if b_open != b_close:
        return None, None, ""
    retained = "L" if match.start() > 0 else "R"
    return chrom, int(pos_str), retained


def infer_partner_role(retained_side: str, strand: str) -> str:
    if retained_side not in {"L", "R"} or strand not in {"1", "-1"}:
        return ""
    if strand == "1":
        return "5p" if retained_side == "L" else "3p"
    return "5p" if retained_side == "R" else "3p"


EVENT_TYPE_LABELS = {
    "DEL": "Deletion",
    "DUP": "Duplication",
    "INV": "Inversion",
    "INS": "Insertion",
    "TRA": "Translocation",
}


def classify_event_type(
    raw_svtype: str,
    raw_eventtype: str,
    side_a: Dict[str, str],
    side_b: Dict[str, str],
    is_single: bool,
) -> str:
    if raw_eventtype in EVENT_TYPE_LABELS:
        return EVENT_TYPE_LABELS[raw_eventtype]
    if raw_svtype in EVENT_TYPE_LABELS:
        return EVENT_TYPE_LABELS[raw_svtype]
    if is_single:
        return "Breakend"
    chrom_a, chrom_b = side_a["chrom"], side_b["chrom"]
    if chrom_a and chrom_b:
        if chrom_a != chrom_b:
            return "Translocation"
        pos_a, pos_b = parse_int(side_a["pos"]), parse_int(side_b["pos"])
        ret_a, ret_b = side_a["retained_side"], side_b["retained_side"]
        if pos_a is not None and pos_b is not None and ret_a in {"L", "R"} and ret_b in {"L", "R"}:
            if pos_a <= pos_b:
                left_ret, right_ret = ret_a, ret_b
            else:
                left_ret, right_ret = ret_b, ret_a
            if left_ret == right_ret:
                return "Inversion"
            if left_ret == "L" and right_ret == "R":
                return "Deletion"
            if left_ret == "R" and right_ret == "L":
                return "Duplication"
    return "Breakend"


def format_cytoband(chrom: str, cytoband: str) -> str:
    if not cytoband:
        return ""
    if CYTOBAND_PREFIX_RE.match(cytoband):
        return f"{chrom}{cytoband}"
    return cytoband


def pick_best_csq(
    csq_raw: str,
    csq_fields: List[str],
    is_bnd: bool,
) -> Dict[str, str]:
    if not csq_raw or not csq_fields:
        return {}
    entries = [dict(zip(csq_fields, item.split("|"))) for item in csq_raw.split(",") if item]
    if not entries:
        return {}

    if is_bnd:
        local_entries = [
            e
            for e in entries
            if "." in e.get("Allele", "") and "[" not in e.get("Allele", "") and "]" not in e.get("Allele", "")
        ]
        if local_entries:
            entries = local_entries

    def rank_key(e: Dict[str, str]) -> Tuple:
        is_protein_coding = 0 if e.get("BIOTYPE") == "protein_coding" else 1
        has_symbol = 0 if e.get("SYMBOL") else 1
        has_mane = 0 if e.get("MANE_SELECT") else 1
        is_canonical = 0 if e.get("CANONICAL") == "YES" else 1
        has_exin = 0 if (e.get("EXON") or e.get("INTRON")) else 1
        impact = IMPACT_RANK.get(e.get("IMPACT", ""), 4)
        dist = parse_int(e.get("DISTANCE"))
        dist_val = abs(dist) if dist is not None else 10**9
        return (
            is_protein_coding,
            has_symbol,
            has_mane,
            is_canonical,
            has_exin,
            impact,
            dist_val,
            e.get("SYMBOL", ""),
            e.get("Feature", ""),
        )

    return min(entries, key=rank_key)


def build_side_fields(rec: Dict, target_flag: bool) -> Dict[str, str]:
    csq = rec["csq"]
    strand = csq.get("STRAND", "")
    retained = rec["retained_side"]
    return {
        "chrom": rec["chrom"],
        "pos": str(rec["pos"]),
        "cytoband": format_cytoband(rec["chrom"], csq.get("cytoBand", "")),
        "target": "true" if target_flag else "false",
        "retained_side": retained,
        "role": infer_partner_role(retained, strand),
        "gene": csq.get("SYMBOL", ""),
        "hgnc": csq.get("HGNC_ID", ""),
        "transcript": csq.get("Feature", ""),
        "strand": strand,
        "biotype": csq.get("BIOTYPE", ""),
        "exon": csq.get("EXON", ""),
        "intron": csq.get("INTRON", ""),
        "consequence": csq.get("Consequence", ""),
        "impact": csq.get("IMPACT", ""),
        "domains": csq.get("DOMAINS", ""),
        "nearest": csq.get("NEAREST", ""),
        "distance": csq.get("DISTANCE", ""),
        "cipos": rec["info_vals"].get("CIPOS", ""),
        "alt": rec["alt"],
    }


def empty_side_fields() -> Dict[str, str]:
    return {
        "chrom": "",
        "pos": "",
        "cytoband": "",
        "target": "",
        "retained_side": "",
        "role": "",
        "gene": "",
        "hgnc": "",
        "transcript": "",
        "strand": "",
        "biotype": "",
        "exon": "",
        "intron": "",
        "consequence": "",
        "impact": "",
        "domains": "",
        "nearest": "",
        "distance": "",
        "cipos": "",
        "alt": "",
    }


def summarize_event(event_id: str, recs: List[Dict]) -> Dict[str, str]:
    recs_sorted = sorted(recs, key=lambda r: (r["id"], r["chrom"], r["pos"]))
    primary = recs_sorted[0]
    info_flags = primary["info_flags"]
    info_vals = primary["info_vals"]
    svtype = info_vals.get("SVTYPE", "")
    raw_eventtype = info_vals.get("EVENTTYPE", "")

    target_a_flag = "TARGET_A" in info_flags
    target_b_flag = "TARGET_B" in info_flags

    if len(recs_sorted) >= 2 and svtype == "BND":
        r1, r2 = recs_sorted[0], recs_sorted[1]
        side_a = build_side_fields(r1, target_a_flag)
        side_b = build_side_fields(r2, target_b_flag)
        if r1["chrom"] == r2["chrom"]:
            span_bp = str(abs(r2["pos"] - r1["pos"]))
        else:
            span_bp = ""
    elif svtype != "BND":
        side_a = build_side_fields(primary, target_a_flag)
        end_pos = parse_int(info_vals.get("END"))
        svlen = parse_int(info_vals.get("SVLEN"))
        side_b = empty_side_fields()
        side_b["chrom"] = primary["chrom"]
        side_b["pos"] = str(end_pos) if end_pos is not None else ""
        side_b["target"] = "true" if target_b_flag else ""
        span_bp = str(abs(svlen)) if svlen is not None else (
            str(abs(end_pos - primary["pos"])) if end_pos is not None else ""
        )
    else:
        mate_chrom, mate_pos, _ = parse_bnd_mate(primary["alt"])
        side_a = build_side_fields(primary, target_a_flag)
        side_b = empty_side_fields()
        if mate_chrom is not None and mate_pos is not None:
            side_b["chrom"] = mate_chrom
            side_b["pos"] = str(mate_pos)
            span_bp = str(abs(mate_pos - primary["pos"])) if mate_chrom == primary["chrom"] else ""
        else:
            span_bp = ""

    # Determine orientation and canonical 5p--3p order for paired breakends.
    roles = {side_a["role"], side_b["role"]}
    if len(recs_sorted) >= 2 and svtype == "BND":
        if roles == {"5p", "3p"}:
            orientation_status = "IN_ORIENTATION"
            if side_a["role"] == "3p" and side_b["role"] == "5p":
                side_a, side_b = side_b, side_a
        elif roles == {"5p"}:
            orientation_status = "HEAD_TO_HEAD"
        elif roles == {"3p"}:
            orientation_status = "TAIL_TO_TAIL"
        else:
            orientation_status = "UNKNOWN"
    else:
        orientation_status = "SINGLE_END" if len(recs_sorted) == 1 and svtype == "BND" else "NA"

    gene_a = side_a["gene"]
    gene_b = side_b["gene"]
    is_single_end = len(recs_sorted) == 1 and svtype == "BND" and not side_b["chrom"]
    event_type = classify_event_type(svtype, raw_eventtype, side_a, side_b, is_single_end)
    if is_single_end:
        sv_class = "SINGLE_BREAKEND"
        fusion_name = gene_a or side_a["nearest"] or "intergenic"
    elif svtype != "BND":
        sv_class = "INTRAGENIC_SV" if gene_a else "INTERGENIC_SV"
        fusion_name = gene_a or side_a["nearest"] or "intergenic"
    elif gene_a and gene_b:
        if gene_a == gene_b:
            sv_class = "INTRAGENIC_SV"
            fusion_name = gene_a
        else:
            sv_class = "FUSION"
            fusion_name = f"{gene_a}--{gene_b}"
    else:
        sv_class = "INTERGENIC_SV"
        left = gene_a or (f"intergenic({side_a['nearest']})" if side_a["nearest"] else "intergenic")
        right = gene_b or (f"intergenic({side_b['nearest']})" if side_b["nearest"] else "intergenic")
        fusion_name = f"{left}--{right}"

    depth_a_val = parse_int(info_vals.get("DEPTH_A"))
    depth_b_val = parse_int(info_vals.get("DEPTH_B"))
    if depth_a_val is not None and depth_b_val is not None:
        dp_str = str(max(depth_a_val, depth_b_val))
    elif depth_a_val is not None:
        dp_str = str(depth_a_val)
    elif depth_b_val is not None:
        dp_str = str(depth_b_val)
    else:
        dp_str = ""

    row: Dict[str, str] = {
        "event_id": event_id,
        "sv_class": sv_class,
        "event_type": event_type,
        "filter": primary["filter"],
        "fusion_name": fusion_name,
        "orientation_status": orientation_status,
        "span_bp": span_bp,
        "af": info_vals.get("AF", ""),
        "uniq_frag": info_vals.get("UNIQ_FRAG", ""),
        "dp": dp_str,
        "sr": info_vals.get("SR", ""),
        "cigar": info_vals.get("CIGAR", ""),
        "pe": info_vals.get("PE", ""),
        "sc": info_vals.get("SC", ""),
        "dup_frag": info_vals.get("DUP_FRAG", ""),
        "ambig_frag": info_vals.get("AMBIG_FRAG", ""),
        "mean_mapq": info_vals.get("MEAN_MAPQ", ""),
        "depth_a": info_vals.get("DEPTH_A", ""),
        "depth_b": info_vals.get("DEPTH_B", ""),
        "imprecise": "true" if "IMPRECISE" in info_flags else "false",
        "cipos_a": side_a["cipos"],
        "cipos_b": side_b["cipos"],
        "homlen": info_vals.get("HOMLEN", ""),
        "homseq": info_vals.get("HOMSEQ", ""),
        "methods": info_vals.get("METHODS", ""),
        "tech_flags": info_vals.get("TECH_FLAGS", ""),
        "alt_a": side_a["alt"],
        "alt_b": side_b["alt"],
    }
    for key in (
        "chrom",
        "pos",
        "cytoband",
        "target",
        "retained_side",
        "role",
        "gene",
        "hgnc",
        "transcript",
        "strand",
        "biotype",
        "exon",
        "intron",
        "consequence",
        "impact",
        "domains",
        "nearest",
        "distance",
    ):
        row[f"{key}_a"] = side_a[key]
        row[f"{key}_b"] = side_b[key]
    return row


def norm_chrom(chrom: str) -> str:
    if chrom == "chrM":
        return "MT"
    if chrom.startswith("chr"):
        return chrom[3:]
    return chrom


def load_gtf_cds(
    gtf_path: Path,
    needed_exact: Set[str],
    needed_base: Set[str],
) -> Tuple[Dict[str, Tuple[str, str, List[Tuple[int, int, int]]]], Dict[str, List[str]]]:
    """Load CDS exons only for transcripts referenced in the VCF.

    Returns:
      - exact_map: transcript_id -> (norm_chrom, strand, [(start, end, frame), ...] ordered 5'->3')
      - base_index: versionless_id -> sorted list of transcript_ids present in exact_map
    """
    raw: Dict[str, Tuple[str, str, List[Tuple[int, int, int]]]] = {}
    if not needed_exact and not needed_base:
        return raw, {}

    tmp_cds: Dict[str, List[Tuple[str, int, int, str, int]]] = defaultdict(list)
    with open_text_read(gtf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            m = GTF_TX_RE.search(cols[8])
            if not m:
                continue
            tid = m.group(1)
            tbase = tid.split(".", 1)[0]
            if tid not in needed_exact and tbase not in needed_base:
                continue
            frame_str = cols[7]
            if frame_str not in {"0", "1", "2"}:
                continue
            tmp_cds[tid].append((norm_chrom(cols[0]), int(cols[3]), int(cols[4]), cols[6], int(frame_str)))

    base_index: Dict[str, List[str]] = defaultdict(list)
    for tid, items in tmp_cds.items():
        chrom = items[0][0]
        strand = items[0][3]
        ordered = sorted(
            ((s, e, fr) for _, s, e, _, fr in items),
            key=lambda x: x[0],
            reverse=(strand == "-"),
        )
        raw[tid] = (chrom, strand, ordered)
        base_index[tid.split(".", 1)[0]].append(tid)

    for tbase in base_index:
        base_index[tbase].sort()
    return raw, base_index


def resolve_gtf_tx(
    tx_id: str,
    exact_map: Dict[str, Tuple[str, str, List[Tuple[int, int, int]]]],
    base_index: Dict[str, List[str]],
) -> Tuple[Optional[str], Optional[Tuple[str, str, List[Tuple[int, int, int]]]], bool]:
    if not tx_id:
        return None, None, False
    if tx_id in exact_map:
        return tx_id, exact_map[tx_id], False
    tbase = tx_id.split(".", 1)[0]
    matches = base_index.get(tbase)
    if matches:
        chosen = matches[-1]
        return chosen, exact_map[chosen], True
    return None, None, False


def cds_phase_5p(
    cds_exons: List[Tuple[int, int, int]],
    strand: str,
    pos: int,
    homlen: int,
) -> Tuple[Optional[int], str]:
    """Return (trailing_bases_mod3, label) for the 5' fusion partner."""
    last_idx: Optional[int] = None
    last_note = ""
    for idx, (s, e, fr) in enumerate(cds_exons, start=1):
        cds_len = e - s + 1
        if strand == "+":
            # Fully retained exon (allowing microhomology tolerance at the donor edge).
            if e <= pos + homlen:
                last_idx = idx
                last_note = f"CDS{idx}(tail={(cds_len - fr) % 3})"
                tail = (cds_len - fr) % 3
            elif s < pos < e:
                # Exonic cut strictly inside CDS: donor edge lost; report direct retained prefix.
                kept = pos - s + 1
                if kept > 0:
                    return (kept - fr) % 3, f"CDS{idx}_partial(tail={(kept - fr) % 3})"
                break
        else:
            if s >= pos - homlen:
                last_idx = idx
                last_note = f"CDS{idx}(tail={(cds_len - fr) % 3})"
                tail = (cds_len - fr) % 3
            elif s < pos < e:
                kept = e - pos + 1
                if kept > 0:
                    return (kept - fr) % 3, f"CDS{idx}_partial(tail={(kept - fr) % 3})"
                break
    if last_idx is None:
        return None, "before_cds"
    return tail, last_note


def cds_phase_3p(
    cds_exons: List[Tuple[int, int, int]],
    strand: str,
    pos: int,
    homlen: int,
) -> Tuple[Optional[int], str]:
    """Return (leading_bases_needed_mod3, label) for the 3' fusion partner."""
    for idx, (s, e, fr) in enumerate(cds_exons, start=1):
        if strand == "+":
            if s >= pos - homlen:
                return fr % 3, f"CDS{idx}(lead={fr % 3})"
        else:
            if e <= pos + homlen:
                return fr % 3, f"CDS{idx}(lead={fr % 3})"
    return None, "after_cds"


def predict_reading_frame(
    row: Dict[str, str],
    exact_map: Dict[str, Tuple[str, str, List[Tuple[int, int, int]]]],
    base_index: Dict[str, List[str]],
    gtf_loaded: bool,
) -> Tuple[str, str]:
    if row["sv_class"] != "FUSION":
        return "NA", ""
    if row["orientation_status"] != "IN_ORIENTATION":
        return "UNKNOWN", f"orientation={row['orientation_status']}"
    if not gtf_loaded:
        return "UNKNOWN", "missing_gtf"
    if row["biotype_a"] != "protein_coding" or row["biotype_b"] != "protein_coding":
        return "UNKNOWN", "non_coding_partner"

    pos_a = parse_int(row["pos_a"])
    pos_b = parse_int(row["pos_b"])
    if pos_a is None or pos_b is None:
        return "UNKNOWN", "missing_pos"
    homlen = parse_int(row["homlen"]) or 0

    tid_a, tx_a, ver_fb_a = resolve_gtf_tx(row["transcript_a"], exact_map, base_index)
    tid_b, tx_b, ver_fb_b = resolve_gtf_tx(row["transcript_b"], exact_map, base_index)
    if tx_a is None or tx_b is None:
        missing = []
        if tx_a is None:
            missing.append(row["transcript_a"] or row["gene_a"])
        if tx_b is None:
            missing.append(row["transcript_b"] or row["gene_b"])
        return "UNKNOWN", f"tx_not_in_gtf:{','.join(missing)}"

    chrom_a, strand_a, cds_a = tx_a
    chrom_b, strand_b, cds_b = tx_b
    if chrom_a != norm_chrom(row["chrom_a"]) or chrom_b != norm_chrom(row["chrom_b"]):
        return "UNKNOWN", "chrom_mismatch"

    tail_a, label_a = cds_phase_5p(cds_a, strand_a, pos_a, homlen)
    lead_b, label_b = cds_phase_3p(cds_b, strand_b, pos_b, homlen)
    if tail_a is None or lead_b is None:
        return "UNKNOWN", f"{row['gene_a']}:{label_a}+{row['gene_b']}:{label_b}"

    status = "IN_FRAME" if (tail_a + lead_b) % 3 == 0 else "OUT_OF_FRAME"
    notes = [f"{row['gene_a']}:{label_a}+{row['gene_b']}:{label_b}"]
    if ver_fb_a:
        notes.append(f"ver_a={tid_a}")
    if ver_fb_b:
        notes.append(f"ver_b={tid_b}")
    return status, ";".join(notes)


def annotate_reciprocal_events(rows: List[Dict[str, str]], reciprocal_dist: int) -> None:
    """Link pairs of distinct BND events with matching coordinates and opposite retained_side on both ends."""
    matches: Dict[int, List[Tuple[int, str]]] = defaultdict(list)

    if reciprocal_dist >= 0:
        bucket_size = max(1, reciprocal_dist)
        opp_side = {"L": "R", "R": "L"}
        buckets: Dict[Tuple[str, str, str, str, int, int], List[Tuple[int, int, int]]] = defaultdict(list)
        paired_events: List[Tuple[int, str, int, str, str, int, str]] = []

        for i, r in enumerate(rows):
            ret_a = r["retained_side_a"]
            ret_b = r["retained_side_b"]
            if not (r["chrom_a"] and r["chrom_b"] and ret_a in opp_side and ret_b in opp_side):
                continue
            pos_a = parse_int(r["pos_a"])
            pos_b = parse_int(r["pos_b"])
            if pos_a is None or pos_b is None:
                continue
            chrom_a = r["chrom_a"]
            chrom_b = r["chrom_b"]
            paired_events.append((i, chrom_a, pos_a, ret_a, chrom_b, pos_b, ret_b))
            buckets[(chrom_a, chrom_b, ret_a, ret_b, pos_a // bucket_size, pos_b // bucket_size)].append(
                (i, pos_a, pos_b)
            )

        for i, chrom_a, pos_a, ret_a, chrom_b, pos_b, ret_b in paired_events:
            pair_best: Dict[int, int] = {}
            opp_a = opp_side[ret_a]
            opp_b = opp_side[ret_b]
            for q_ca, q_pa, q_ra, q_cb, q_pb, q_rb in (
                # Direct mapping (A<->A, B<->B)
                (chrom_a, pos_a, opp_a, chrom_b, pos_b, opp_b),
                # Swapped mapping (A<->B, B<->A)
                (chrom_b, pos_b, opp_b, chrom_a, pos_a, opp_a),
            ):
                ba = q_pa // bucket_size
                bb = q_pb // bucket_size
                for da in (-1, 0, 1):
                    for db in (-1, 0, 1):
                        for j, jp1, jp2 in buckets.get((q_ca, q_cb, q_ra, q_rb, ba + da, bb + db), ()):
                            if j <= i:
                                continue
                            d1 = abs(q_pa - jp1)
                            d2 = abs(q_pb - jp2)
                            if d1 <= reciprocal_dist and d2 <= reciprocal_dist:
                                cand = d1 + d2
                                prev = pair_best.get(j)
                                if prev is None or cand < prev:
                                    pair_best[j] = cand

            for j, best_dist in pair_best.items():
                matches[i].append((best_dist, rows[j]["event_id"]))
                matches[j].append((best_dist, rows[i]["event_id"]))

    for i, r in enumerate(rows):
        if i in matches:
            ordered = sorted(matches[i], key=lambda x: (x[0], x[1]))
            r["is_reciprocal"] = "true"
            r["reciprocal_event_id"] = ",".join(eid for _, eid in ordered)
        else:
            r["is_reciprocal"] = "false"
            r["reciprocal_event_id"] = ""


def annotate_igh_events(
    rows: List[Dict[str, str]],
    igh_cfg: Optional[Dict],
) -> None:
    """Enhance IGH enhancer-hijacking rearrangements without overwriting raw VEP gene columns."""
    for r in rows:
        r["is_igh_rearrangement"] = "false"
        r["igh_mechanism"] = ""
        r["igh_region"] = ""

    if not igh_cfg:
        return

    igh_locus = igh_cfg.get("igh")
    partners = igh_cfg.get("partners", [])
    if not igh_locus:
        return

    igh_chrom = norm_chrom(str(igh_locus["chrom"]))
    igh_start = int(igh_locus["start"])
    igh_end = int(igh_locus["end"])

    def in_igh(chrom: str, pos: Optional[int]) -> bool:
        return pos is not None and norm_chrom(chrom) == igh_chrom and igh_start <= pos <= igh_end

    def match_partner_region(chrom: str, pos: Optional[int], vep_gene: str) -> Tuple[Optional[str], Optional[str]]:
        if pos is not None:
            nc = norm_chrom(chrom)
            for p in partners:
                if norm_chrom(str(p["chrom"])) != nc:
                    continue
                for reg in p.get("regions", []):
                    if int(reg["start"]) <= pos <= int(reg["end"]):
                        return str(p["name"]), str(reg["label"])
        # Fall back to exact VEP gene match for classic partners whose body isn't listed (e.g., BCL6 introns).
        gene_upper = vep_gene.upper()
        for p in partners:
            pname = str(p["name"])
            if gene_upper and (gene_upper == pname.upper() or gene_upper in pname.upper().split("/")):
                return pname, f"{gene_upper}_gene"
        return None, None

    for r in rows:
        pos_a = parse_int(r["pos_a"])
        pos_b = parse_int(r["pos_b"])
        a_is_igh = in_igh(r["chrom_a"], pos_a)
        b_is_igh = in_igh(r["chrom_b"], pos_b)
        if not (a_is_igh or b_is_igh):
            continue
        if a_is_igh and b_is_igh:
            r["is_igh_rearrangement"] = "true"
            r["igh_mechanism"] = "IGH_INTERNAL"
            r["igh_region"] = "IGH"
            continue

        partner_side = "b" if a_is_igh else "a"
        partner_chrom = r[f"chrom_{partner_side}"]
        partner_pos = pos_b if a_is_igh else pos_a
        partner_vep_gene = r[f"gene_{partner_side}"]
        partner_nearest = r[f"nearest_{partner_side}"]

        matched_name, matched_region = match_partner_region(partner_chrom, partner_pos, partner_vep_gene)
        r["is_igh_rearrangement"] = "true"
        if r["sv_class"] != "SINGLE_BREAKEND":
            r["sv_class"] = "IGH_REARRANGEMENT"

        if matched_name is not None:
            r["igh_region"] = matched_region or ""
            if r["reading_frame"] == "IN_FRAME":
                r["igh_mechanism"] = "IN_FRAME_FUSION"
            else:
                r["igh_mechanism"] = "ENHANCER_HIJACKING"
                r["reading_frame"] = "NA"
                r["frame_detail"] = f"enhancer_hijacking({matched_region})"
            r["fusion_name"] = f"IGH--{matched_name}"
        else:
            r["igh_region"] = "IGH"
            if partner_vep_gene:
                r["igh_mechanism"] = "IN_FRAME_FUSION" if r["reading_frame"] == "IN_FRAME" else "IGH_OTHER"
                r["fusion_name"] = f"IGH--{partner_vep_gene}"
            else:
                r["igh_mechanism"] = "IGH_OTHER"
                label = f"intergenic({partner_nearest})" if partner_nearest else "intergenic"
                r["fusion_name"] = f"IGH--{label}"


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Summarize VepSV-annotated Loligo VCF into one-row-per-EVENT TSV report."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input VepSV VCF (.vcf/.vcf.gz)")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output TSV report path")
    parser.add_argument("--gtf", type=Path, help="Optional RefSeq GTF (.gtf/.gtf.gz) for reading_frame prediction")
    parser.add_argument("--igh-regions", type=Path, help="Optional JSON defining IGH and partner radii")
    parser.add_argument("--assembly", default="GRCh37", help="Genome assembly key in --igh-regions (default: GRCh37)")
    parser.add_argument(
        "--reciprocal-dist",
        type=int,
        default=50,
        help="Max coordinate tolerance (bp) per breakend for reciprocal event matching (default: 50)",
    )
    args = parser.parse_args()

    csq_fields: List[str] = []
    events: Dict[str, List[Dict]] = defaultdict(list)

    with open_text_read(args.input) as fin:
        for raw_line in fin:
            if raw_line.startswith("##INFO=<ID=CSQ,"):
                match = re.search(r"Format:\s*([^\">]+)", raw_line)
                if match:
                    csq_fields = match.group(1).strip().split("|")
                continue
            if raw_line.startswith("#"):
                continue
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0]
            pos = int(cols[1])
            rec_id = cols[2]
            alt = cols[4].split(",", 1)[0]
            filt = cols[6]
            info_flags, info_vals = parse_info(cols[7])
            svtype = info_vals.get("SVTYPE", "")
            is_bnd = svtype == "BND"
            _, _, retained_side = parse_bnd_mate(alt) if is_bnd else (None, None, "")
            csq = pick_best_csq(info_vals.get("CSQ", ""), csq_fields, is_bnd=is_bnd)
            ev_key = info_vals.get("EVENT") or (rec_id if rec_id != "." else f"{chrom}:{pos}:{alt}")
            events[ev_key].append(
                {
                    "chrom": chrom,
                    "pos": pos,
                    "id": rec_id,
                    "alt": alt,
                    "filter": filt,
                    "info_flags": info_flags,
                    "info_vals": info_vals,
                    "retained_side": retained_side,
                    "csq": csq,
                }
            )

    rows = [summarize_event(ev_id, recs) for ev_id, recs in events.items()]

    # Load GTF only when at least one in-orientation coding fusion candidate exists.
    needed_exact: Set[str] = set()
    needed_base: Set[str] = set()
    for r in rows:
        if (
            r["sv_class"] == "FUSION"
            and r["orientation_status"] == "IN_ORIENTATION"
            and r["biotype_a"] == "protein_coding"
            and r["biotype_b"] == "protein_coding"
        ):
            for t in (r["transcript_a"], r["transcript_b"]):
                if t:
                    needed_exact.add(t)
                    needed_base.add(t.split(".", 1)[0])

    gtf_loaded = False
    exact_map: Dict[str, Tuple[str, str, List[Tuple[int, int, int]]]] = {}
    base_index: Dict[str, List[str]] = {}
    if args.gtf is not None and args.gtf.is_file() and (needed_exact or needed_base):
        exact_map, base_index = load_gtf_cds(args.gtf, needed_exact, needed_base)
        gtf_loaded = True

    for r in rows:
        frame_status, frame_detail = predict_reading_frame(r, exact_map, base_index, gtf_loaded)
        r["reading_frame"] = frame_status
        r["frame_detail"] = frame_detail

    annotate_reciprocal_events(rows, args.reciprocal_dist)

    igh_cfg: Optional[Dict] = None
    if args.igh_regions is not None and args.igh_regions.is_file():
        all_igh = json.loads(args.igh_regions.read_text(encoding="utf-8"))
        igh_cfg = all_igh.get(args.assembly)
    annotate_igh_events(rows, igh_cfg)

    def row_sort_key(r: Dict[str, str]) -> Tuple:
        af = parse_float(r["af"])
        return (
            0 if r["filter"] == "PASS" else 1,
            0 if af is not None else 1,
            -(af if af is not None else 0.0),
            CLASS_RANK.get(r["sv_class"], 99),
            1 if r["igh_mechanism"] == "IGH_INTERNAL" else 0,
            0
            if (
                r["reading_frame"] == "IN_FRAME"
                or r["igh_mechanism"] in {"ENHANCER_HIJACKING", "IN_FRAME_FUSION"}
            )
            else 1,
            0 if r["orientation_status"] == "IN_ORIENTATION" else 1,
            -(parse_int(r["uniq_frag"]) or 0),
            r["event_id"],
        )

    rows.sort(key=row_sort_key)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=REPORT_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


if __name__ == "__main__":
    main()
