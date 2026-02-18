#!/usr/bin/env python3
"""Annotate peaks with genomic categories and distance to TSS."""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import tempfile
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Annotate MACS2 peaks with categories.")
    parser.add_argument("--peaks", required=True, help="MACS2 narrowPeak file")
    parser.add_argument("--transcripts", help="Transcript BED")
    parser.add_argument("--exons", help="Exon BED")
    parser.add_argument("--utr5", help="5' UTR BED")
    parser.add_argument("--utr3", help="3' UTR BED")
    parser.add_argument("--utr", help="UTR BED")
    parser.add_argument("--noncoding", help="Non-coding transcript BED")
    parser.add_argument("--tss", help="TSS BED")
    parser.add_argument("--promoter", help="Promoter BED")
    parser.add_argument("--moore-cre", help="Moore cCRE BED (4th column = class)")
    parser.add_argument("--out-a", help="Output TSV for scheme A")
    parser.add_argument("--out-b", help="Output TSV for scheme B")
    parser.add_argument("--out-c", help="Output TSV for scheme C")
    return parser.parse_args()


def run(cmd: list[str]) -> str:
    try:
        result = subprocess.run(cmd, check=True, text=True, capture_output=True)
        return result.stdout
    except subprocess.CalledProcessError as e:
        # Print stderr to help debugging when called from Snakemake/cluster
        out = e.output or ""
        err = e.stderr or ""
        print(f"Command failed: {' '.join(e.cmd)}", flush=True)
        if out:
            print("--- STDOUT ---", flush=True)
            print(out, flush=True)
            print("--- END STDOUT ---", flush=True)
        if err:
            print("--- STDERR ---", flush=True)
            print(err, flush=True)
            print("--- END STDERR ---", flush=True)
        raise


def write_peak_bed(peaks_path: str, out_path: str) -> None:
    with open(peaks_path, "r") as inp, open(out_path, "w") as out:
        for i, line in enumerate(inp, start=1):
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, start, end = parts[0], parts[1], parts[2]
            name = parts[3] if len(parts) > 3 and parts[3] else f"peak_{i}"
            out.write(f"{chrom}\t{start}\t{end}\t{name}\n")


def load_peak_ids(path: str) -> set[str]:
    peaks = set()
    with open(path, "r") as handle:
        for line in handle:
            if not line.strip():
                continue
            peaks.add(line.rstrip("\n").split("\t")[3])
    return peaks


def overlap_peak_ids(peaks_bed: str, feature_bed: str) -> set[str]:
    if not feature_bed:
        return set()
    cmd = ["bedtools", "intersect", "-a", peaks_bed, "-b", feature_bed, "-wa", "-u"]
    output = run(cmd)
    ids = set()
    for line in output.splitlines():
        if not line.strip():
            continue
        ids.add(line.split("\t")[3])
    return ids


def write_counts(path: str, counts: dict[str, int]) -> None:
    total = sum(counts.values())
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["category", "count", "total"])
        for key, value in counts.items():
            writer.writerow([key, value, total])


def annotate_scheme_a(args: argparse.Namespace, peaks_bed: str) -> None:
    all_peaks = load_peak_ids(peaks_bed)

    tss = overlap_peak_ids(peaks_bed, args.tss)
    promoter = overlap_peak_ids(peaks_bed, args.promoter) - tss
    utr5 = overlap_peak_ids(peaks_bed, args.utr5) - tss - promoter
    utr3 = overlap_peak_ids(peaks_bed, args.utr3) - tss - promoter - utr5
    utr = overlap_peak_ids(peaks_bed, args.utr) - tss - promoter - utr5 - utr3
    exon = overlap_peak_ids(peaks_bed, args.exons) - tss - promoter - utr5 - utr3 - utr
    noncoding = overlap_peak_ids(peaks_bed, args.noncoding) - tss - promoter - utr5 - utr3 - utr - exon
    transcript = overlap_peak_ids(peaks_bed, args.transcripts) - tss - promoter - utr5 - utr3 - utr - exon - noncoding
    intron = transcript
    intergenic = all_peaks - tss - promoter - utr5 - utr3 - utr - exon - noncoding - intron

    counts = {
        "TSS": len(tss),
        "Promoter": len(promoter),
        "5' UTR": len(utr5),
        "3' UTR": len(utr3),
        "UTR": len(utr),
        "Exon": len(exon),
        "Non-coding": len(noncoding),
        "Intron": len(intron),
        "Intergenic": len(intergenic),
    }

    if args.out_a:
        write_counts(args.out_a, counts)


def annotate_scheme_b(args: argparse.Namespace, peaks_bed: str) -> None:
    if not args.tss or not args.out_b:
        return

    cmd = ["bedtools", "closest", "-a", peaks_bed, "-b", args.tss, "-d"]
    output = run(cmd)

    bins = {"<1 kb": 0, "1–10 kb": 0, "10–100 kb": 0, ">=100 kb": 0}
    for line in output.splitlines():
        if not line.strip():
            continue
        distance = int(line.split("\t")[-1])
        if distance < 1000:
            bins["<1 kb"] += 1
        elif distance < 10000:
            bins["1–10 kb"] += 1
        elif distance < 100000:
            bins["10–100 kb"] += 1
        else:
            bins[">=100 kb"] += 1

    write_counts(args.out_b, bins)


def annotate_scheme_c(args: argparse.Namespace, peaks_bed: str) -> None:
    if not args.moore_cre or not args.out_c:
        return

    cmd = ["bedtools", "intersect", "-a", peaks_bed, "-b", args.moore_cre, "-wa", "-wb"]
    output = run(cmd)

    categories = {
        "Promoter": 0,
        "Proximal enhancer": 0,
        "Distal enhancer": 0,
        "Chromatin accessibility with H3K4me3": 0,
        "Chromatin accessibility with CTCF": 0,
        "Chromatin accessibility": 0,
        "Transcription factor binding site": 0,
        "Other": 0,
    }

    assigned: dict[str, str] = {}
    for line in output.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        peak_id = parts[3]
        feature_class = parts[-1].strip()
        if peak_id in assigned:
            continue
        if feature_class in categories:
            assigned[peak_id] = feature_class
        else:
            assigned[peak_id] = "Other"

    for cls in assigned.values():
        categories[cls] = categories.get(cls, 0) + 1

    write_counts(args.out_c, categories)


def main() -> None:
    args = parse_args()

    with tempfile.TemporaryDirectory() as tmpdir:
        peaks_bed = os.path.join(tmpdir, "peaks.bed")
        write_peak_bed(args.peaks, peaks_bed)

        if args.out_a:
            annotate_scheme_a(args, peaks_bed)
        if args.out_b:
            annotate_scheme_b(args, peaks_bed)
        if args.out_c:
            annotate_scheme_c(args, peaks_bed)


if __name__ == "__main__":
    main()
