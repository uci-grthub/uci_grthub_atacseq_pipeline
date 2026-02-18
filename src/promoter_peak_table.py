#!/usr/bin/env python3
"""Create a table of peaks overlapping promoter regions with gene names."""

from __future__ import annotations

import argparse
import csv
import subprocess
import tempfile


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Promoter peak table")
    parser.add_argument("--peaks", required=True, help="MACS2 narrowPeak file")
    parser.add_argument("--promoter", required=True, help="Promoter BED with gene name in 4th column")
    parser.add_argument("--sample", required=True, help="Sample name")
    parser.add_argument("--output", required=True, help="Output TSV")
    return parser.parse_args()


def run(cmd: list[str]) -> str:
    result = subprocess.run(cmd, check=True, text=True, capture_output=True)
    return result.stdout


def main() -> None:
    args = parse_args()

    with tempfile.TemporaryDirectory() as tmpdir:
        cmd = ["bedtools", "intersect", "-a", args.peaks, "-b", args.promoter, "-wa", "-wb"]
        output = run(cmd)

        with open(args.output, "w", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow([
                "sample",
                "peak_id",
                "chrom",
                "start",
                "end",
                "signal_value",
                "gene_name",
            ])
            for line in output.splitlines():
                if not line.strip():
                    continue
                parts = line.split("\t")
                chrom, start, end = parts[0], parts[1], parts[2]
                peak_id = parts[3]
                signal_value = parts[6] if len(parts) > 6 else ""
                gene_name = parts[-1]
                writer.writerow([args.sample, peak_id, chrom, start, end, signal_value, gene_name])


if __name__ == "__main__":
    main()
