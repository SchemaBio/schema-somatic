#!/usr/bin/env python3
"""Sample Identity Fingerprint Generator (aligned with schema-germline).

Generate a unique identity fingerprint from the 24 Pengelly SNP loci using
bcftools mpileup/call, automatically adapting chromosome 'chr' prefixes to the
reference FASTA and reporting covered/confident site counts for panel awareness.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple


def detect_fasta_chr_prefix(fasta: str) -> bool:
    fai = Path(fasta + ".fai")
    if fai.is_file():
        with fai.open("r", encoding="utf-8") as fh:
            first = fh.readline().split("\t", 1)[0].strip()
            return first.startswith("chr")
    with open(fasta, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                contig = line[1:].strip().split()[0]
                return contig.startswith("chr")
    return False


def load_snp_positions(snp_file: str, assembly: str, use_chr: bool) -> List[Tuple[str, str, str, str]]:
    """Load SNP positions from pengelly_snp.txt."""
    col_map = {"grch37": 1, "grch38": 2}
    pos_col = col_map.get(assembly.lower(), 2)
    positions: List[Tuple[str, str, str, str]] = []
    with open(snp_file, "r", encoding="utf-8") as f:
        _header = f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 5:
                raw_c = parts[0]
                base_c = raw_c[3:] if raw_c.startswith("chr") else raw_c
                chrom = f"chr{base_c}" if use_chr else base_c
                pos = parts[pos_col]
                rsid = parts[3]
                gene = parts[4]
                positions.append((chrom, pos, rsid, gene))
    return positions


def create_position_file(positions: List[Tuple[str, str, str, str]], output_file: str) -> None:
    with open(output_file, "w", encoding="utf-8") as f:
        for chrom, pos, _rsid, _gene in positions:
            pos_int = int(pos)
            f.write(f"{chrom}\t{pos_int - 1}\t{pos_int}\n")


def run_bcftools_mpileup(
    bam: str,
    fasta: str,
    positions_file: str,
    output_vcf: str,
    threads: int = 1,
    max_dp: int = 500,
) -> str:
    mpileup_cmd = [
        "bcftools",
        "mpileup",
        "-f",
        fasta,
        "-R",
        positions_file,
        "-a",
        "AD,DP",
        "-d",
        str(max_dp),
        "--threads",
        str(threads),
        bam,
    ]
    call_cmd = [
        "bcftools",
        "call",
        "--ploidy",
        "2",
        "-c",
        "-Ov",
        "-o",
        output_vcf,
    ]
    mpileup_proc = subprocess.Popen(mpileup_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    call_proc = subprocess.Popen(call_cmd, stdin=mpileup_proc.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    assert mpileup_proc.stdout is not None
    mpileup_proc.stdout.close()
    _stdout, stderr = call_proc.communicate()
    mpileup_proc.wait()
    if call_proc.returncode != 0:
        print(f"Error running bcftools: {stderr.decode(errors='replace')}", file=sys.stderr)
        sys.exit(1)
    return output_vcf


def determine_genotype(
    ref: str,
    alts: List[str],
    ref_depth: int,
    alt_depths: List[int],
    dp: int,
    min_dp: int,
    min_af: float,
    max_af_het: float,
) -> Tuple[str, str]:
    if dp < min_dp:
        return "./.", "low_depth"

    alleles = [ref] + alts
    depths = [ref_depth] + alt_depths
    frequencies = sorted(((d / dp, a, d) for d, a in zip(depths, alleles)), key=lambda x: x[0], reverse=True)
    significant_alleles = [(af, allele) for af, allele, depth in frequencies if af >= min_af and depth > 0]

    if len(significant_alleles) == 0:
        return ref + ref, "confident"
    if len(significant_alleles) == 1:
        af, allele = significant_alleles[0]
        if af >= max_af_het:
            return allele + allele, "confident"
        if allele != ref:
            return "".join(sorted([ref, allele])), "confident"
        return ref + ref, "confident"
    if len(significant_alleles) == 2:
        af1, allele1 = significant_alleles[0]
        af2, allele2 = significant_alleles[1]
        ratio = min(af1, af2) / max(af1, af2)
        gt = "".join(sorted([allele1, allele2]))
        return gt, ("confident" if ratio > 0.5 else "ambiguous")
    top2 = sorted([significant_alleles[0][1], significant_alleles[1][1]])
    return "".join(top2), "ambiguous"


def extract_genotypes(
    vcf_file: str,
    positions: List[Tuple[str, str, str, str]],
    min_dp: int = 10,
    min_af: float = 0.15,
    max_af_het: float = 0.85,
) -> Dict[str, Dict]:
    pos_lookup = {(chrom, pos): (rsid, gene) for chrom, pos, rsid, gene in positions}
    genotypes: Dict[str, Dict] = {}

    with open(vcf_file, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 10:
                continue
            key = (parts[0], parts[1])
            if key not in pos_lookup:
                continue
            rsid, gene = pos_lookup[key]
            ref = parts[3]
            alt = parts[4]
            alt_list = [] if alt == "." else alt.split(",")

            field_dict = dict(zip(parts[8].split(":"), parts[9].split(":")))
            dp = int(field_dict.get("DP", 0) or 0)
            ad_str = field_dict.get("AD", "0")
            ad_values = [int(x) for x in ad_str.split(",") if x not in {"", "."}]
            ref_depth = ad_values[0] if ad_values else 0
            alt_depths = ad_values[1:] if len(ad_values) > 1 else []
            ad_total = sum(ad_values) if ad_values else dp
            eff_dp = ad_total if ad_total > 0 else dp

            genotype, status = determine_genotype(
                ref, alt_list, ref_depth, alt_depths, eff_dp, min_dp, min_af, max_af_het
            )
            af_values = [d / eff_dp if eff_dp > 0 else 0.0 for d in ad_values]

            genotypes[rsid] = {
                "gene": gene,
                "chrom": parts[0],
                "pos": parts[1],
                "genotype": genotype,
                "ref": ref,
                "alt": alt if alt != "." else ref,
                "dp": eff_dp,
                "ad": ad_str,
                "af": ",".join(f"{af:.2f}" for af in af_values),
                "status": status,
            }

    # Include uncovered Pengelly loci explicitly so panel coverage is always transparent.
    for chrom, pos, rsid, gene in positions:
        if rsid not in genotypes:
            genotypes[rsid] = {
                "gene": gene,
                "chrom": chrom,
                "pos": pos,
                "genotype": "./.",
                "ref": ".",
                "alt": ".",
                "dp": 0,
                "ad": "0",
                "af": "0.00",
                "status": "no_coverage",
            }
    return genotypes


def generate_fingerprint(genotypes: Dict[str, Dict]) -> str:
    sorted_rsids = sorted(genotypes.keys(), key=lambda x: int(x.replace("rs", "")))
    return ";".join(f"{rsid}={genotypes[rsid]['genotype']}" for rsid in sorted_rsids)


def generate_hash_fingerprint(genotypes: Dict[str, Dict]) -> str:
    return hashlib.sha256(generate_fingerprint(genotypes).encode("utf-8")).hexdigest()[:16]


def write_output(genotypes: Dict[str, Dict], output_file: str, fmt: str = "json") -> None:
    sorted_rsids = sorted(genotypes.keys(), key=lambda x: int(x.replace("rs", "")))
    covered = sum(1 for g in genotypes.values() if g["status"] not in {"low_depth", "no_coverage"})
    confident = sum(1 for g in genotypes.values() if g["status"] == "confident")

    with open(output_file, "w", encoding="utf-8") as f:
        if fmt == "tsv":
            f.write("rsid\tgene\tchrom\tpos\tgenotype\tref\talt\tdp\tad\taf\tstatus\n")
            for rsid in sorted_rsids:
                g = genotypes[rsid]
                f.write(
                    f"{rsid}\t{g['gene']}\t{g['chrom']}\t{g['pos']}\t"
                    f"{g['genotype']}\t{g['ref']}\t{g['alt']}\t{g['dp']}\t"
                    f"{g['ad']}\t{g['af']}\t{g['status']}\n"
                )
        elif fmt == "json":
            output = {
                "fingerprint": generate_fingerprint(genotypes),
                "fingerprint_hash": generate_hash_fingerprint(genotypes),
                "total_sites": len(sorted_rsids),
                "covered_sites": covered,
                "confident_sites": confident,
                "genotypes": {rsid: genotypes[rsid] for rsid in sorted_rsids},
            }
            json.dump(output, f, indent=2)
            f.write("\n")
        else:
            f.write(f"# Fingerprint: {generate_fingerprint(genotypes)}\n")
            f.write(f"# Hash: {generate_hash_fingerprint(genotypes)}\n")
            f.write(f"# Covered: {covered}/{len(sorted_rsids)} (Confident: {confident})\n")
            f.write("# Genotypes:\n")
            for rsid in sorted_rsids:
                g = genotypes[rsid]
                f.write(f"{rsid}\t{g['genotype']}\t{g['dp']}\t{g['status']}\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate sample identity fingerprint from Pengelly SNP panel.")
    parser.add_argument("-b", "--bam", required=True, help="Input indexed BAM file")
    parser.add_argument("-f", "--fasta", required=True, help="Reference FASTA file")
    parser.add_argument("-s", "--snp-file", required=True, help="Pengelly SNP positions file")
    parser.add_argument("-o", "--output", required=True, help="Output file path")
    parser.add_argument("-a", "--assembly", default="grch37", choices=["grch37", "grch38"], help="Reference assembly")
    parser.add_argument("-t", "--threads", type=int, default=1, help="Threads for bcftools (default: 1)")
    parser.add_argument("--format", default="json", choices=["tsv", "json", "fingerprint"], help="Output format")
    parser.add_argument("--min-dp", type=int, default=10, help="Minimum depth threshold (default: 10)")
    parser.add_argument("--max-dp", type=int, default=500, help="Maximum mpileup depth (default: 500)")
    parser.add_argument("--min-af", type=float, default=0.15, help="Minimum AF to count allele (default: 0.15)")
    parser.add_argument("--max-af-het", type=float, default=0.85, help="Max AF for het; above is hom-ALT (default: 0.85)")
    parser.add_argument("--keep-vcf", action="store_true", help="Keep intermediate VCF file")
    args = parser.parse_args()

    use_chr = detect_fasta_chr_prefix(args.fasta)
    positions = load_snp_positions(args.snp_file, args.assembly, use_chr=use_chr)

    with tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False) as tmp:
        create_position_file(positions, tmp.name)
        positions_file = tmp.name

    try:
        vcf_file = args.output + ".tmp.vcf"
        run_bcftools_mpileup(args.bam, args.fasta, positions_file, vcf_file, args.threads, args.max_dp)
        genotypes = extract_genotypes(vcf_file, positions, args.min_dp, args.min_af, args.max_af_het)
        write_output(genotypes, args.output, args.format)
        if not args.keep_vcf and os.path.exists(vcf_file):
            os.remove(vcf_file)
    finally:
        if os.path.exists(positions_file):
            os.remove(positions_file)


if __name__ == "__main__":
    main()
