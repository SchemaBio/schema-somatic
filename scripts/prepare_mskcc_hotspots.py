#!/usr/bin/env python3
"""Prepare an indexed MSKCC hotspot VCF for propose_variants using the calling reference."""

import argparse
import gzip
import subprocess
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import pysam


# Match propose_variants' chromosome aliases and default assembly-region padding.
PADDING = 100
PAIRS = [(str(i), f"chr{i}") for i in range(1, 23)] + [("X", "chrX"), ("Y", "chrY"), ("MT", "chrM")]
ALIASES = dict(PAIRS + [(b, a) for a, b in PAIRS])


def regions(bed, contigs):
    """Return merged, zero-based intervals in resource order, or None for the full resource."""
    if not bed:
        return None
    spans = defaultdict(list)
    opener = gzip.open if bed.endswith(".gz") else open
    with opener(bed, "rt") as stream:
        for line in stream:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            name, start, end = line.split()[:3]
            chrom = name if name in contigs else ALIASES.get(name)
            if chrom in contigs:
                spans[chrom].append((max(0, int(start) - PADDING), int(end) + PADDING))

    result = []
    for chrom in contigs:
        for start, end in sorted(spans[chrom]):
            if result and result[-1][0] == chrom and start <= result[-1][2]:
                result[-1] = (chrom, result[-1][1], max(result[-1][2], end))
            else:
                result.append((chrom, start, end))
    return result


def prepare_hotspots(source, intervals, fasta, output):
    """Convert cancerhotspots_maf2vcf dash alleles using MSKCC MAF start-position conventions."""
    # https://github.com/mskcc/vcf2maf/blob/main/maf2vcf.pl
    names = {
        chrom: chrom if chrom in fasta.references else ALIASES.get(chrom)
        for chrom in source.contigs
    }

    @lru_cache(maxsize=4)
    def block(chrom, start):
        return fasta.fetch(chrom, start, start + 65536).upper()

    def bases(chrom, start, length):
        chunk = start // 65536 * 65536
        if start + length > chunk + 65536:
            return fasta.fetch(chrom, start, start + length).upper()
        return block(chrom, chunk)[start - chunk:start - chunk + length]

    if intervals is None:
        intervals = [(chrom, None, None) for chrom in source.contigs]
    written = skipped = 0
    with open("sites.vcf", "w") as out:
        print("##fileformat=VCFv4.2", file=out)
        for chrom, ref_name in names.items():
            if ref_name in fasta.references:
                print(f"##contig=<ID={ref_name},length={fasta.get_reference_length(ref_name)}>", file=out)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", file=out)
        for chrom, start, end in intervals:
            name = names[chrom]
            if name not in fasta.references:
                raise ValueError(f"No reference contig for {chrom}")
            for line in source.fetch(chrom, start, end):
                _, pos, _, ref, alt, _, status, _ = line.split("\t", 7)
                if status not in ("PASS", "."):
                    continue
                pos = int(pos)
                ref, alt = ref.upper(), alt.upper()
                if ref == "-":
                    # The insertion follows POS. A deletion starts at POS and needs the previous base.
                    ref = bases(name, pos - 1, 1)
                    alt = ref + alt
                elif alt == "-" or (len(ref) != len(alt) and ref[0] != alt[0]):
                    if pos <= 1:
                        raise ValueError(f"Missing left anchor at {chrom}:{pos}")
                    pos -= 1
                    anchor = bases(name, pos - 1, 1)
                    ref = anchor + ref
                    alt = anchor if alt == "-" else anchor + alt
                if (not ref or ref == alt or set(ref + alt) - set("ACGT")
                        or ref != bases(name, pos - 1, len(ref))):
                    if skipped < 5:
                        print(f"Skipping invalid or mismatched hotspot {name}:{pos} {ref}>{alt}", file=sys.stderr)
                    skipped += 1
                    continue
                print(name, pos, ".", ref, alt, ".", "PASS", ".", sep="\t", file=out)
                written += 1
    print(f"Hotspots before normalization: {written}, invalid or mismatched REF: {skipped}", file=sys.stderr)
    if skipped and not written:
        raise ValueError("No valid hotspot alleles remain. Check the reference assembly.")
    subprocess.run(["bcftools", "sort", "-Ob", "-o", "sites.bcf", "sites.vcf"], check=True)
    Path("sites.vcf").unlink()
    subprocess.run(["bcftools", "norm", "-f", fasta.filename.decode(), "-d", "exact",
                    "-Oz", "-o", output, "sites.bcf"], check=True)
    Path("sites.bcf").unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf")
    parser.add_argument("fasta")
    parser.add_argument("bed", nargs="?", default="")
    args = parser.parse_args()
    output = "hotspot.vcf.gz"
    index = next((p for p in (args.vcf + ".tbi", args.vcf + ".csi") if Path(p).is_file()), None)
    if not index:
        parser.error("The hotspot VCF needs a .tbi or .csi index")
    with pysam.TabixFile(args.vcf, index=index) as source, pysam.FastaFile(args.fasta) as fasta:
        intervals = regions(args.bed, source.contigs)
        prepare_hotspots(source, intervals, fasta, output)
    subprocess.run(["bcftools", "index", "-t", output], check=True)


if __name__ == "__main__":
    main()
