#!/usr/bin/env python3
"""Build LymphgenRS JSON feature input from schema-somatic SNV, SV, Gene-CNV, and Arm-CNV outputs.

Follows pzweuj/LymphgenRS JSON specification (Wright et al., Cancer Cell 2020):
  - Somatic mutations: gene symbol -> 1 (PASS HIGH/MODERATE somatic mutation),
    0 (covered in panel BED / Gencode target without mutation), or omitted/null.
  - MYD88 split: MYD88_L265P (p.Leu265Pro / p.L265P or chr3:38182641 T>C GRCh37 /
    chr3:38141150 T>C GRCh38) vs MYD88_Other.
  - Translocations: BCL2, BCL6, MYC -> 1 if PASS rearrangement/enhancer-hijacking
    detected in sv_report, 0 if sv_report provided without hit, null otherwise.
  - Focal gene CNV: <GENE>_HOMDEL, <GENE>_HETLOSS, <GENE>_GAIN, <GENE>_AMP from
    gene-level CNV report.
  - Arm-level CNV: <ARM>_GAIN, <ARM>_HETLOSS (e.g., 1q_GAIN, 17p_HETLOSS, 6q_HETLOSS)
    from arm-level CNV report.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from pathlib import Path
from typing import Dict, Optional, Set, Tuple

# Core LymphGen 2.0 signature genes to explicitly mark wild-type (0) when covered by the panel.
LYMPHGEN_CORE_GENES = {
    "MYD88", "CD79B", "PIM1", "PRDM1", "BTG1", "BTG2", "ETV6", "MPEG1", "TBL1XR1",
    "IGLL5", "OSBPL10", "HLA-A", "HLA-B", "HLA-C", "B2M", "CD58", "KLHL14", "TOX",
    "NOTCH2", "BCL6", "TNFAIP3", "UBE2A", "CD70", "CCND3", "DTX1", "SPEN", "TMSB4X",
    "EZH2", "CREBBP", "KMT2D", "TNFRSF14", "BCL2", "IRF8", "MEF2B", "GNA13", "S1PR2",
    "FOXO1", "EP300", "ARID1A", "POU2F2", "SOCS1", "SGK1", "TET2", "NFKBIA", "STAT3",
    "JUNB", "DUSP2", "CLTC", "ZFP36L1", "NOTCH1", "TP53", "CDKN2A", "REL", "PTEN",
    "ATM", "MYC", "ID3", "TCF3", "CCND1", "CARD11", "KLHL6", "BCL10", "BIRC3", "TRAF3",
}

MYD88_L265P_POS = {("3", 38182641), ("3", 38141150)}


def open_text(path: Path):
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def parse_covered_genes(gencode_target_bed: Optional[Path]) -> Set[str]:
    covered: Set[str] = set()
    if not gencode_target_bed or not gencode_target_bed.is_file():
        return covered
    with gencode_target_bed.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) >= 4 and cols[3] not in {"", "-", "Antitarget"}:
                gene = cols[3].split("|", 1)[0].strip()
                if gene:
                    covered.add(gene)
    return covered


def parse_snv_vcf(vcf_path: Path) -> Tuple[Set[str], bool, bool]:
    mutated: Set[str] = set()
    myd88_l265p = False
    myd88_other = False
    csq_fields = []

    with open_text(vcf_path) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ,"):
                m = re.search(r"Format:\s*([^\">]+)", line)
                if m:
                    csq_fields = m.group(1).strip().split("|")
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8 or cols[6] != "PASS":
                continue
            chrom = cols[0][3:] if cols[0].startswith("chr") else cols[0]
            pos = int(cols[1])
            info_m = re.search(r"(?:^|;)CSQ=([^;]+)", cols[7])
            if not info_m or not csq_fields:
                continue
            for item in info_m.group(1).split(","):
                entry = dict(zip(csq_fields, item.split("|")))
                impact = entry.get("IMPACT", "")
                symbol = entry.get("SYMBOL", "").strip()
                if not symbol or impact not in {"HIGH", "MODERATE"}:
                    continue
                if symbol == "MYD88":
                    hgvsp = entry.get("HGVSp", "")
                    if (
                        (chrom, pos) in MYD88_L265P_POS
                        or "p.Leu265Pro" in hgvsp
                        or "p.L265P" in hgvsp
                        or "p.Leu273Pro" in hgvsp
                    ):
                        myd88_l265p = True
                    else:
                        myd88_other = True
                else:
                    mutated.add(symbol)
    return mutated, myd88_l265p, myd88_other


def parse_sv_translocations(sv_report: Optional[Path]) -> Dict[str, Optional[int]]:
    res: Dict[str, Optional[int]] = {"BCL2": None, "BCL6": None, "MYC": None}
    if not sv_report or not sv_report.is_file():
        return res
    res = {"BCL2": 0, "BCL6": 0, "MYC": 0}
    with sv_report.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("filter") != "PASS":
                continue
            fname = (row.get("fusion_name") or "").upper()
            ga = (row.get("gene_a") or "").upper()
            gb = (row.get("gene_b") or "").upper()
            region = (row.get("igh_region") or "").upper()
            fname_tokens = [tok for tok in re.split(r"[-/,:;\s]+", fname) if tok]
            for target in ("BCL2", "BCL6", "MYC"):
                if (
                    any(tok == target or tok.startswith(target + "_") for tok in fname_tokens)
                    or ga == target
                    or gb == target
                    or region == target
                    or region.startswith(target + "_")
                ):
                    res[target] = 1
    return res


def parse_gene_cnv(gene_cnv_tsv: Optional[Path]) -> Dict[str, int]:
    features: Dict[str, int] = {}
    if not gene_cnv_tsv or not gene_cnv_tsv.is_file():
        return features
    suffix_map = {
        "HOM_DEL": "_HOMDEL",
        "HET_DEL": "_HETLOSS",
        "GAIN": "_GAIN",
        "AMP": "_AMP",
    }
    with gene_cnv_tsv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene = (row.get("gene") or "").strip()
            call = (row.get("cnv_call") or "").strip().upper()
            if not gene:
                continue
            if call in suffix_map:
                features[f"{gene}{suffix_map[call]}"] = 1
    return features


def parse_arm_cnv(arm_cnv_tsv: Optional[Path]) -> Dict[str, int]:
    features: Dict[str, int] = {}
    if not arm_cnv_tsv or not arm_cnv_tsv.is_file():
        return features
    with arm_cnv_tsv.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            arm = (row.get("arm") or "").strip()
            status = (row.get("status") or "").strip().upper()
            if not arm or status == "INSUFFICIENT_COVERAGE":
                continue
            if status == "ARM_GAIN":
                features[f"{arm}_GAIN"] = 1
                features[f"{arm}_HETLOSS"] = 0
            elif status == "ARM_LOSS":
                features[f"{arm}_HETLOSS"] = 1
                features[f"{arm}_GAIN"] = 0
            elif status == "NEUTRAL":
                features[f"{arm}_GAIN"] = 0
                features[f"{arm}_HETLOSS"] = 0
    return features


def main() -> None:
    parser = argparse.ArgumentParser(description="Build LymphgenRS single-sample JSON input.")
    parser.add_argument("--snv-vcf", required=True, type=Path, help="VEP-annotated somatic SNV VCF")
    parser.add_argument("--sv-report", type=Path, help="Optional FormatSvReport TSV for BCL2/BCL6/MYC translocations")
    parser.add_argument("--gene-cnv", type=Path, help="Optional gene-level CNV TSV")
    parser.add_argument("--arm-cnv", type=Path, help="Optional arm-level CNV TSV")
    parser.add_argument("--target-bed", type=Path, help="Optional annotated target BED (GENE|...) to mark tested wild-type genes as 0")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output LymphGen JSON path")
    args = parser.parse_args()

    covered = parse_covered_genes(args.target_bed)
    mutated, myd88_l265p, myd88_other = parse_snv_vcf(args.snv_vcf)
    translocations = parse_sv_translocations(args.sv_report)
    gene_cnv_feats = parse_gene_cnv(args.gene_cnv)
    arm_cnv_feats = parse_arm_cnv(args.arm_cnv)

    features: Dict[str, Optional[int]] = {}

    # Mark covered core LymphGen genes as wild-type (0) unless mutated
    tested_core = (covered & LYMPHGEN_CORE_GENES) if covered else set()
    for g in sorted(tested_core):
        if g == "MYD88":
            features["MYD88_L265P"] = 1 if myd88_l265p else 0
            features["MYD88_Other"] = 1 if myd88_other else 0
        elif g in {"BCL2", "BCL6", "MYC"}:
            # In LymphgenRS JSON, bare BCL2/BCL6/MYC keys are FISH translocations.
            continue
        else:
            features[g] = 1 if g in mutated else 0

    # Ensure all observed PASS mutations are present
    if myd88_l265p or myd88_other:
        features["MYD88_L265P"] = 1 if myd88_l265p else 0
        features["MYD88_Other"] = 1 if myd88_other else 0
    for g in sorted(mutated):
        if g in {"BCL2", "BCL6", "MYC"}:
            continue
        features[g] = 1

    # Add FISH / SV translocation keys
    for k, v in translocations.items():
        features[k] = v

    # Add focal gene CNV and arm-level CNV keys
    features.update(gene_cnv_feats)
    features.update(arm_cnv_feats)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(features, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
