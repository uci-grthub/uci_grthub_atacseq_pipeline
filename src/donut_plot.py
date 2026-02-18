#!/usr/bin/env python3
"""Create a donut plot from a category-count TSV."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Donut plot from category counts")
    parser.add_argument("--input", required=True, help="TSV with category/count/total")
    parser.add_argument("--output", required=True, help="Output PNG path")
    parser.add_argument("--title", default="", help="Plot title")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    categories: list[str] = []
    counts: list[int] = []
    total = 0

    with open(args.input, "r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            categories.append(row["category"])
            count = int(row["count"])
            counts.append(count)
            total = int(row["total"])

    fig, ax = plt.subplots(figsize=(6, 6))
    wedges, texts = ax.pie(counts, startangle=90)
    centre_circle = plt.Circle((0, 0), 0.60, fc="white")
    fig.gca().add_artist(centre_circle)
    ax.set_title(args.title)
    ax.axis("equal")

    ax.text(0, 0, f"{total}", ha="center", va="center", fontsize=14)

    ax.legend(wedges, categories, loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8)
    plt.tight_layout()

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(args.output, dpi=200)


if __name__ == "__main__":
    main()
