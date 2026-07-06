#!/usr/bin/env python3
"""Analyze secondary structure and pairwise interactions of AGT siRNA candidates.

The analysis uses the ViennaRNA nearest-neighbor model at 37 C. It treats the
sequences exactly as listed in the candidate CSV (unmodified, blunt 21-mers).
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import RNA


R_KCAL = 0.00198720425864083
TEMPERATURE_C = 37.0
TEMPERATURE_K = TEMPERATURE_C + 273.15
WINDOW_SIZE = 120
MAX_BP_SPAN = 100
TARGET_LENGTH = 21
NO_DIMER_ENERGY = 10000.0


@dataclass(frozen=True)
class Strand:
    label: str
    candidate_rank: int
    kind: str
    sequence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--candidates",
        type=Path,
        default=Path("results/top10_sirna_candidates.csv"),
    )
    parser.add_argument(
        "--fasta",
        type=Path,
        default=Path("data/AGT_NM_001384479.1_CDS.fasta"),
    )
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def read_fasta(path: Path) -> str:
    lines = path.read_text().splitlines()
    sequence = "".join(line.strip() for line in lines if not line.startswith(">"))
    sequence = sequence.upper().replace("T", "U")
    if not sequence or set(sequence) - set("ACGU"):
        raise ValueError(f"Invalid RNA/DNA FASTA sequence in {path}")
    return sequence


def read_candidates(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"No candidates found in {path}")
    return rows


def model_details() -> RNA.md:
    md = RNA.md()
    md.temperature = TEMPERATURE_C
    return md


def monomer_fold(sequence: str) -> tuple[str, float]:
    structure, energy = RNA.fold_compound(sequence, model_details()).mfe()
    return structure, float(energy)


def dimer_fold(
    sequence_a: str,
    sequence_b: str,
    monomer_energy_a: float,
    monomer_energy_b: float,
) -> tuple[str, float | None, float | None]:
    structure, complex_energy = RNA.fold_compound(
        f"{sequence_a}&{sequence_b}", model_details()
    ).mfe()
    complex_energy = float(complex_energy)
    if complex_energy >= NO_DIMER_ENERGY:
        return "." * len(sequence_a) + "&" + "." * len(sequence_b), None, None
    structure = structure[: len(sequence_a)] + "&" + structure[len(sequence_a) :]
    association_energy = complex_energy - monomer_energy_a - monomer_energy_b
    return structure, complex_energy, association_energy


def is_intended_pair(a: Strand, b: Strand) -> bool:
    return a.candidate_rank == b.candidate_rank and a.kind != b.kind


def candidate_strands(rows: list[dict[str, str]]) -> list[Strand]:
    strands: list[Strand] = []
    for row in rows:
        rank = int(row["rank"])
        guide = row["antisense_guide_rna"].upper().replace("T", "U")
        passenger = row["sense_passenger_rna"].upper().replace("T", "U")
        strands.extend(
            [
                Strand(f"C{rank:02d}-G", rank, "guide", guide),
                Strand(f"C{rank:02d}-P", rank, "passenger", passenger),
            ]
        )
    return strands


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def create_plot(
    output_path: Path,
    strands: list[Strand],
    association_matrix: np.ndarray,
    intended_mask: np.ndarray,
    summaries: list[dict[str, object]],
) -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
        }
    )
    fig = plt.figure(figsize=(20, 15), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, width_ratios=[1.45, 1.0])

    # Panel A: all unintended cross-dimers and homodimers. Intended pairs are masked.
    ax_heat = fig.add_subplot(grid[:, 0])
    heat_values = association_matrix.copy()
    heat_values[intended_mask] = np.nan
    cmap = plt.colormaps["magma"].copy()
    cmap.set_bad("#eeeeee")
    lower = min(-2.0, float(np.nanmin(heat_values)))
    image = ax_heat.imshow(heat_values, cmap=cmap, vmin=lower, vmax=0.0)
    labels = [strand.label.replace("C0", "").replace("C", "") for strand in strands]
    ax_heat.set_xticks(range(len(strands)), labels, rotation=90, fontsize=9)
    ax_heat.set_yticks(range(len(strands)), labels, fontsize=9)
    ax_heat.set_title("A. Unintended strand association (intended pairs masked)", pad=14)
    ax_heat.set_xlabel("G = guide; P = passenger")
    for i in range(len(strands)):
        ax_heat.add_patch(
            plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#46b5d1", lw=1.1)
        )
    for i, j in zip(*np.where(intended_mask)):
        ax_heat.text(j, i, "×", ha="center", va="center", color="#777777", fontsize=8)
    colorbar = fig.colorbar(image, ax=ax_heat, fraction=0.035, pad=0.025)
    colorbar.set_label("Association ΔG (kcal/mol)\nmore negative = stronger")

    ranks = np.array([int(row["rank"]) for row in summaries])
    x = np.arange(len(ranks))

    # Panel B: local target accessibility expressed as energetic opening cost.
    ax_access = fig.add_subplot(grid[0, 1])
    opening = np.array([float(row["target_opening_dg_kcal_mol"]) for row in summaries])
    bars = ax_access.bar(x, opening, color="#2a9d8f")
    ax_access.set_xticks(x, ranks)
    ax_access.set_ylabel("Opening ΔG (kcal/mol)")
    ax_access.set_title("B. AGT target-site opening cost (lower is better)")
    ax_access.grid(axis="y", alpha=0.2)
    for bar, value in zip(bars, opening):
        ax_access.text(
            bar.get_x() + bar.get_width() / 2,
            value + 0.15,
            f"{value:.1f}",
            ha="center",
            va="bottom",
            fontsize=8,
        )

    # Panel C: propensity of individual strands to form internal structures.
    ax_self = fig.add_subplot(grid[1, 1])
    guide_self = np.array([float(row["guide_self_mfe_kcal_mol"]) for row in summaries])
    passenger_self = np.array(
        [float(row["passenger_self_mfe_kcal_mol"]) for row in summaries]
    )
    width = 0.38
    ax_self.bar(x - width / 2, guide_self, width, label="Guide", color="#457b9d")
    ax_self.bar(
        x + width / 2, passenger_self, width, label="Passenger", color="#a8dadc"
    )
    ax_self.axhline(0, color="#333333", lw=0.8)
    ax_self.set_xticks(x, ranks)
    ax_self.set_ylabel("Self-fold MFE (kcal/mol)")
    ax_self.set_title("C. Strand self-folding (more negative = more stable)")
    ax_self.legend(frameon=False, ncol=2)
    ax_self.grid(axis="y", alpha=0.2)

    # Panel D: intended duplexes compared with each candidate's strongest pool competitor.
    ax_compare = fig.add_subplot(grid[2, 1])
    intended = np.array(
        [float(row["intended_duplex_association_dg_kcal_mol"]) for row in summaries]
    )
    unintended = np.array(
        [float(row["strongest_unintended_association_dg_kcal_mol"]) for row in summaries]
    )
    ax_compare.bar(x - width / 2, intended, width, label="Intended G–P", color="#264653")
    competitor_bars = ax_compare.bar(
        x + width / 2,
        unintended,
        width,
        label="Strongest unintended",
        color="#e76f51",
    )
    ax_compare.axhline(0, color="#333333", lw=0.8)
    ax_compare.set_xticks(x, ranks)
    ax_compare.set_xlabel("Original candidate rank")
    ax_compare.set_ylabel("Association ΔG (kcal/mol)")
    ax_compare.set_title("D. Intended duplex vs strongest unintended pool interaction")
    ax_compare.legend(frameon=False, ncol=2)
    ax_compare.grid(axis="y", alpha=0.2)
    for bar, row in zip(competitor_bars, summaries):
        ax_compare.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 0.8,
            str(row["strongest_unintended_partner"]),
            rotation=90,
            ha="center",
            va="bottom",
            fontsize=7,
        )

    fig.suptitle(
        "AGT siRNA secondary-structure screen\n"
        "ViennaRNA 2.7.2, unmodified 21-nt RNA, 37 °C",
        fontsize=18,
        fontweight="bold",
    )
    fig.savefig(output_path, dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(output_path.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def dot_bracket_pairs(structure: str) -> list[tuple[int, int]]:
    """Return zero-based base-pair indices from a dot-bracket structure."""
    stack: list[int] = []
    pairs: list[tuple[int, int]] = []
    for index, symbol in enumerate(structure):
        if symbol == "(":
            stack.append(index)
        elif symbol == ")":
            if not stack:
                raise ValueError(f"Unbalanced structure: {structure}")
            pairs.append((stack.pop(), index))
    if stack:
        raise ValueError(f"Unbalanced structure: {structure}")
    return pairs


def create_circular_guide_plot(
    output_path: Path,
    strands: list[Strand],
    monomer: dict[str, dict[str, object]],
) -> None:
    """Draw each guide as a circle with chords for intramolecular base pairs."""
    guides = [strand for strand in strands if strand.kind == "guide"]
    base_colors = {
        "A": "#2a9d8f",
        "C": "#457b9d",
        "G": "#7b2cbf",
        "U": "#e76f51",
    }
    fig, axes = plt.subplots(2, 5, figsize=(20, 9), constrained_layout=True)
    for ax, strand in zip(axes.flat, guides):
        sequence = strand.sequence
        structure = str(monomer[strand.label]["structure"])
        energy = float(monomer[strand.label]["energy"])
        pairs = dot_bracket_pairs(structure)
        angles = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, len(sequence), endpoint=False)
        xs = np.cos(angles)
        ys = np.sin(angles)

        ax.add_patch(plt.Circle((0, 0), 1.0, fill=False, color="#c7c7c7", lw=1.3))
        for i, j in pairs:
            ax.plot(
                [xs[i], xs[j]],
                [ys[i], ys[j]],
                color="#1d3557",
                lw=2.0,
                alpha=0.75,
                zorder=1,
            )
        for index, base in enumerate(sequence):
            ax.scatter(
                xs[index],
                ys[index],
                s=360,
                color=base_colors[base],
                edgecolor="white",
                linewidth=1.2,
                zorder=2,
            )
            ax.text(
                xs[index],
                ys[index],
                base,
                color="white",
                ha="center",
                va="center",
                fontsize=9,
                fontweight="bold",
                zorder=3,
            )
        ax.text(xs[0] - 0.06, ys[0] + 0.20, "5′", ha="center", fontsize=9)
        ax.text(xs[-1] + 0.06, ys[-1] + 0.20, "3′", ha="center", fontsize=9)
        status = "No self-pairs" if not pairs else f"{len(pairs)} self-pairs"
        title_color = "#16856f" if not pairs else "#9d3f2f"
        ax.set_title(
            f"Candidate {strand.candidate_rank}\n{status}; MFE {energy:.1f} kcal/mol",
            color=title_color,
            fontsize=12,
            fontweight="bold",
        )
        ax.set_aspect("equal")
        ax.set_xlim(-1.28, 1.28)
        ax.set_ylim(-1.28, 1.28)
        ax.axis("off")

    legend_handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=color,
            markeredgecolor="none",
            markersize=10,
            label=base,
        )
        for base, color in base_colors.items()
    ]
    legend_handles.append(
        plt.Line2D([0], [0], color="#1d3557", lw=2, label="Predicted self-pair")
    )
    fig.legend(handles=legend_handles, loc="lower center", ncol=5, frameon=False)
    fig.suptitle(
        "Guide-strand self-pairing circles\n"
        "Chords connect nucleotides paired in the ViennaRNA minimum-energy structure",
        fontsize=18,
        fontweight="bold",
    )
    fig.savefig(output_path, dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(output_path.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    candidates = read_candidates(args.candidates)
    cds = read_fasta(args.fasta)
    strands = candidate_strands(candidates)

    monomer = {}
    for strand in strands:
        structure, energy = monomer_fold(strand.sequence)
        monomer[strand.label] = {"structure": structure, "energy": energy}

    pairwise_rows: list[dict[str, object]] = []
    pair_lookup: dict[tuple[str, str], dict[str, object]] = {}
    matrix = np.zeros((len(strands), len(strands)), dtype=float)
    intended_mask = np.zeros_like(matrix, dtype=bool)

    for i, strand_a in enumerate(strands):
        for j in range(i, len(strands)):
            strand_b = strands[j]
            intended = is_intended_pair(strand_a, strand_b)
            structure, complex_energy, association_energy = dimer_fold(
                strand_a.sequence,
                strand_b.sequence,
                monomer[strand_a.label]["energy"],
                monomer[strand_b.label]["energy"],
            )
            plot_energy = 0.0 if association_energy is None else min(0.0, association_energy)
            matrix[i, j] = matrix[j, i] = plot_energy
            intended_mask[i, j] = intended_mask[j, i] = intended
            row = {
                "strand_a": strand_a.label,
                "strand_b": strand_b.label,
                "sequence_a": strand_a.sequence,
                "sequence_b": strand_b.sequence,
                "relationship": (
                    "homodimer"
                    if i == j
                    else "intended_duplex"
                    if intended
                    else "unintended_cross_dimer"
                ),
                "structure": structure,
                "complex_mfe_kcal_mol": (
                    "" if complex_energy is None else f"{complex_energy:.3f}"
                ),
                "association_dg_kcal_mol": (
                    "" if association_energy is None else f"{association_energy:.3f}"
                ),
            }
            pairwise_rows.append(row)
            pair_lookup[(strand_a.label, strand_b.label)] = row
            pair_lookup[(strand_b.label, strand_a.label)] = row

    unpaired = RNA.pfl_fold_up(cds, TARGET_LENGTH, WINDOW_SIZE, MAX_BP_SPAN)
    summaries: list[dict[str, object]] = []
    for candidate in candidates:
        rank = int(candidate["rank"])
        guide_label = f"C{rank:02d}-G"
        passenger_label = f"C{rank:02d}-P"
        position = int(candidate["cds_position"])
        target_unpaired_probability = float(unpaired[position][TARGET_LENGTH])
        opening_energy = -R_KCAL * TEMPERATURE_K * math.log(target_unpaired_probability)

        intended_row = pair_lookup[(guide_label, passenger_label)]
        guide_homodimer = pair_lookup[(guide_label, guide_label)]
        passenger_homodimer = pair_lookup[(passenger_label, passenger_label)]
        candidate_labels = {guide_label, passenger_label}
        competing = [
            row
            for row in pairwise_rows
            if row["relationship"] != "intended_duplex"
            and row["association_dg_kcal_mol"] != ""
            and (row["strand_a"] in candidate_labels or row["strand_b"] in candidate_labels)
        ]
        strongest = min(competing, key=lambda row: float(row["association_dg_kcal_mol"]))
        partner = f"{strongest['strand_a']}:{strongest['strand_b']}"

        summaries.append(
            {
                "rank": rank,
                "original_sequence_score": candidate["score"],
                "cds_position": position,
                "target_unpaired_probability_21nt": f"{target_unpaired_probability:.10g}",
                "target_opening_dg_kcal_mol": f"{opening_energy:.3f}",
                "guide_self_structure": monomer[guide_label]["structure"],
                "guide_self_mfe_kcal_mol": f"{monomer[guide_label]['energy']:.3f}",
                "passenger_self_structure": monomer[passenger_label]["structure"],
                "passenger_self_mfe_kcal_mol": f"{monomer[passenger_label]['energy']:.3f}",
                "guide_homodimer_structure": guide_homodimer["structure"],
                "guide_homodimer_association_dg_kcal_mol": guide_homodimer[
                    "association_dg_kcal_mol"
                ],
                "passenger_homodimer_structure": passenger_homodimer["structure"],
                "passenger_homodimer_association_dg_kcal_mol": passenger_homodimer[
                    "association_dg_kcal_mol"
                ],
                "intended_duplex_structure": intended_row["structure"],
                "intended_duplex_association_dg_kcal_mol": intended_row[
                    "association_dg_kcal_mol"
                ],
                "strongest_unintended_partner": partner,
                "strongest_unintended_association_dg_kcal_mol": strongest[
                    "association_dg_kcal_mol"
                ],
            }
        )

    pairwise_path = args.output_dir / "pairwise_secondary_structure_interactions.csv"
    summary_path = args.output_dir / "secondary_structure_summary.csv"
    plot_path = args.output_dir / "secondary_structure_analysis.png"
    circle_plot_path = args.output_dir / "guide_self_pairing_circles.png"
    write_csv(pairwise_path, pairwise_rows, list(pairwise_rows[0].keys()))
    write_csv(summary_path, summaries, list(summaries[0].keys()))
    create_plot(plot_path, strands, matrix, intended_mask, summaries)
    create_circular_guide_plot(circle_plot_path, strands, monomer)

    print(f"ViennaRNA version: {RNA.__version__}")
    print(f"Wrote {summary_path}")
    print(f"Wrote {pairwise_path}")
    print(f"Wrote {plot_path}")
    print(f"Wrote {plot_path.with_suffix('.svg')}")
    print(f"Wrote {circle_plot_path}")
    print(f"Wrote {circle_plot_path.with_suffix('.svg')}")


if __name__ == "__main__":
    main()
