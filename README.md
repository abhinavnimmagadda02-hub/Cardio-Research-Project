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

## Notes

These are computational research candidates only. They require off-target screening, variant/isoform checks, immune-motif review, chemical modification planning, delivery design, and wet-lab validation before any therapeutic interpretation.

