#!/usr/bin/env python3
"""Plot GC-content distribution for AGT 21-nt siRNA target candidates.

The main siRNA ranking script scores 21-nt windows from the AGT CDS after
removing windows that are too close to the CDS ends, have GC content outside
30-52%, or contain 4-base homopolymer runs. This plot shows the distribution for
every possible 21-nt CDS window and the eligible ranked pool.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt


REPO_ROOT = Path(__file__).resolve().parents[1]
FASTA_PATH = REPO_ROOT / "data" / "AGT_NM_001384479.1_CDS.fasta"
OUT_PNG = REPO_ROOT / "results" / "gc_content_histogram.png"
OUT_SVG = REPO_ROOT / "results" / "gc_content_histogram.svg"

WINDOW_SIZE = 21
MIN_GC_PERCENT = 30.0
MAX_GC_PERCENT = 52.0
MIN_START_OFFSET = 50
MIN_END_OFFSET = 75


def read_fasta_sequence(path: Path) -> str:
    lines = [
        line.strip().upper()
        for line in path.read_text().splitlines()
        if line.strip() and not line.startswith(">")
    ]
    return "".join(lines)


def gc_count(seq: str) -> int:
    return sum(base in "GC" for base in seq)


def gc_percent(seq: str) -> float:
    return gc_count(seq) / len(seq) * 100


def has_homopolymer_run(seq: str) -> bool:
    return any(base * 4 in seq for base in "ATGC")


def passes_ranker_filters(seq: str, start_index: int, cds_length: int) -> bool:
    gc = gc_percent(seq)
    if gc < MIN_GC_PERCENT or gc > MAX_GC_PERCENT:
        return False
    if has_homopolymer_run(seq):
        return False
    if start_index < MIN_START_OFFSET:
        return False
    if start_index > cds_length - MIN_END_OFFSET:
        return False
    return True


def count_windows(cds: str) -> tuple[Counter[int], Counter[int]]:
    all_counts: Counter[int] = Counter()
    eligible_counts: Counter[int] = Counter()

    for start in range(0, len(cds) - WINDOW_SIZE + 1):
        window = cds[start : start + WINDOW_SIZE]
        count = gc_count(window)
        all_counts[count] += 1
        if passes_ranker_filters(window, start, len(cds)):
            eligible_counts[count] += 1

    return all_counts, eligible_counts


def main() -> None:
    cds = read_fasta_sequence(FASTA_PATH)
    all_counts, eligible_counts = count_windows(cds)

    all_gc_counts = list(range(0, WINDOW_SIZE + 1))
    x_values = [count / WINDOW_SIZE * 100 for count in all_gc_counts]
    all_y = [all_counts[count] for count in all_gc_counts]
    eligible_y = [eligible_counts[count] for count in all_gc_counts]

    total_windows = sum(all_counts.values())
    eligible_windows = sum(eligible_counts.values())

    fig, ax = plt.subplots(figsize=(10, 5.8))
    bin_step = 100 / WINDOW_SIZE

    ax.bar(
        x_values,
        all_y,
        width=bin_step * 0.88,
        color="#C9CED6",
        edgecolor="#7B8490",
        linewidth=0.8,
        label=f"All AGT 21-nt windows (n={total_windows})",
    )
    ax.bar(
        x_values,
        eligible_y,
        width=bin_step * 0.52,
        color="#2F7DBD",
        edgecolor="#1E4F79",
        linewidth=0.8,
        label=f"Eligible ranked candidates (n={eligible_windows})",
    )

    ax.axvspan(
        MIN_GC_PERCENT,
        MAX_GC_PERCENT,
        color="#2F7DBD",
        alpha=0.08,
        label="Ranker GC filter: 30-52%",
    )

    ax.set_xlabel("GC content of 21-nt target site (%)")
    ax.set_ylabel("Number of candidate windows")
    ax.set_xlim(-2, 102)
    ax.set_xticks(range(0, 101, 10))
    ax.grid(axis="y", alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout()
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=220)
    fig.savefig(OUT_SVG)
    plt.close(fig)

    print(f"Wrote {OUT_PNG}")
    print(f"Wrote {OUT_SVG}")
    print(f"Total 21-nt AGT windows: {total_windows}")
    print(f"Eligible ranked candidates: {eligible_windows}")
    print("Eligible GC counts:")
    for count in sorted(eligible_counts):
        percent = count / WINDOW_SIZE * 100
        print(f"  {count:2d}/21 = {percent:4.1f}%: {eligible_counts[count]}")


if __name__ == "__main__":
    main()
