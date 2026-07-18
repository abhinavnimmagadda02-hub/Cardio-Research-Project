# AGT siRNA Candidate Design

This folder contains an in-silico siRNA candidate screen for human angiotensinogen (`AGT`) using the current reviewed MANE Select RefSeq transcript.

## Target

- Gene: `AGT` / angiotensinogen
- Organism: human
- Transcript: `NM_001384479.1`
- Protein: `NP_001371408.1`
- Coding sequence: positions `68..1498`
- Source: NCBI RefSeq

## Files

- `data/AGT_NM_001384479.1_CDS.fasta`: coding sequence used for candidate generation
- `results/top10_sirna_candidates.csv`: top 10 candidate siRNA guide sequences and feature values
- `scripts/rank_agt_sirna.js`: reproducible no-dependency scoring script
- `scripts/plot_gc_content_histogram.py`: GC-content distribution plot for AGT 21-nt candidate sites
- `scripts/analyze_secondary_structure.py`: ViennaRNA folding, interaction, and target-accessibility analysis
- `results/gc_content_histogram.png`: GC-content histogram for all AGT 21-nt windows and the eligible ranked pool
- `results/secondary_structure_summary.csv`: per-candidate structural metrics
- `results/pairwise_secondary_structure_interactions.csv`: all guide/passenger pair predictions
- `results/secondary_structure_analysis.png`: structural-risk summary and pairwise heatmap
- `results/guide_self_pairing_circles.png`: circular guide-strand self-pairing diagram
- `results/secondary_structure_findings.md`: interpretation of the main structural results

## Secondary-structure analysis

Install the analysis dependencies and run from the repository root:

```bash
python3 -m pip install -r requirements-secondary-structure.txt
python3 scripts/analyze_secondary_structure.py
```

The calculation uses ViennaRNA at 37 °C and models the unmodified, blunt 21-nt
sequences exactly as listed in the candidate CSV. Target accessibility is the
probability that the full 21-nt CDS site is unpaired in a local ensemble
(`RNAplfold` model, window 120 nt, maximum base-pair span 100 nt). Pairwise
association energies compare each cofolded complex with the independently
folded monomers. More-negative association energies indicate stronger pairing;
lower target-opening energies indicate a more accessible AGT site.

The pairwise energies are comparative MFE predictions rather than equilibrium
complex concentrations. See `results/secondary_structure_findings.md` for the
main observations and interpretation limits.

## Notes

These are computational research candidates only. They require off-target screening, variant/isoform checks, immune-motif review, chemical modification planning, delivery design, and wet-lab validation before any therapeutic interpretation.
