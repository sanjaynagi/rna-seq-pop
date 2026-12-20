#!/usr/bin/env python3
"""Build a BED file of VOI regions or split batched mpileup allele counts per mutation."""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

HEADER = "chrom\tpos\tref\tcov\tA\tC\tG\tT\t*\t-\t+\tX\n"


def sanitize_token(value, pattern, replacement="_"):
    return re.sub(pattern, replacement, str(value).strip())


def load_mutations(path):
    """Read mutation TSV and compute unique mutIDs matching Snakefile / R / notebook logic."""
    rows = []
    counts = defaultdict(int)
    with open(path, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            name_tok = sanitize_token(row["Name"], r"\s+")
            loc_tok = sanitize_token(row["Location"], r"[^A-Za-z0-9._-]")
            base_id = f"{name_tok}__{loc_tok}"
            counts[base_id] += 1
            mut_id = base_id if counts[base_id] == 1 else f"{base_id}__dup{counts[base_id]}"
            chrom, start, end = parse_location(row["Location"])
            rows.append((mut_id, chrom, start, end))
    return rows


def parse_location(location):
    loc = str(location).strip()
    chrom, pos_part = loc.split(":", 1)
    if "-" in pos_part:
        start_s, end_s = pos_part.split("-", 1)
        start, end = int(start_s), int(end_s)
    else:
        start = end = int(pos_part)
    return chrom, start, end


def write_bed(mutations, bed_path):
    intervals = sorted({(chrom, max(0, start - 1), end) for _, chrom, start, end in mutations})
    Path(bed_path).parent.mkdir(parents=True, exist_ok=True)
    with open(bed_path, "w", encoding="utf-8") as fh:
        for chrom, start0, end in intervals:
            fh.write(f"{chrom}\t{start0}\t{end}\n")


def split_stream(mutations, sample, outdir, stream):
    by_chrom = defaultdict(list)
    buffers = {}
    for mut_id, chrom, start, end in mutations:
        by_chrom[chrom].append((start, end, mut_id))
        buffers[mut_id] = [HEADER]

    for i, line in enumerate(stream):
        if i == 0 and line.startswith("chrom\t"):
            continue
        if not line.strip():
            continue
        parts = line.split("\t", 2)
        chrom = parts[0]
        if chrom not in by_chrom:
            continue
        pos = int(parts[1])
        for start, end, mut_id in by_chrom[chrom]:
            if start <= pos <= end:
                buffers[mut_id].append(line)

    out_root = Path(outdir)
    for mut_id, lines in buffers.items():
        target = out_root / mut_id / f"{sample}_allele_counts.tsv"
        target.parent.mkdir(parents=True, exist_ok=True)
        with open(target, "w", encoding="utf-8") as fh:
            fh.writelines(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutations", required=True, help="Path to VOI mutations TSV")
    parser.add_argument("--write-bed", help="Write deduplicated BED intervals and exit")
    parser.add_argument("--sample", help="Sample ID for output filenames")
    parser.add_argument("--outdir", help="Root directory for per-mutation count TSVs")
    args = parser.parse_args()

    mutations = load_mutations(args.mutations)
    if args.write_bed:
        write_bed(mutations, args.write_bed)
        return

    if not args.sample or not args.outdir:
        parser.error("--sample and --outdir are required unless --write-bed is set")

    split_stream(mutations, args.sample, args.outdir, sys.stdin)


if __name__ == "__main__":
    main()
