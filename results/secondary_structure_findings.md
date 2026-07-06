# Secondary-structure findings

## Main observations

- Candidate 3 has the most accessible predicted AGT site (opening ΔG 3.59
  kcal/mol), but its guide also has the strongest intramolecular fold (MFE
  -5.50 kcal/mol). Its intended duplex therefore pays the largest modeled
  unfolding penalty.
- Candidate 1 has the next-most-accessible site (4.53 kcal/mol) and neither
  strand has a stable predicted monomer fold. If candidates are tested
  individually, it has the cleanest qualitative structural profile of this
  set. In a pool, however, its guide pairs strongly with candidate 10's guide
  (association ΔG -14.50 kcal/mol).
- Candidate 4 has the third-most-accessible site (5.75 kcal/mol) and no stable
  monomer fold, but candidate 4 guide–candidate 5 guide is the strongest
  unintended pool interaction (-16.60 kcal/mol).
- Candidate 2 has by far the least accessible modeled target site (opening ΔG
  10.82 kcal/mol; full-site unpaired probability 2.38e-8).
- Candidate 7 has the strongest guide and passenger homodimers (-11.80 and
  -11.00 kcal/mol), making it the clearest self-association concern.
- Intended guide–passenger association is substantially stronger (-29.40 to
  -36.20 kcal/mol) than any modeled unintended interaction (strongest:
  -16.60 kcal/mol). This favors correct duplex annealing under the model, but
  it does not eliminate concentration-dependent cross-association in a pool.

## Strongest unintended interactions

| Strand A | Strand B | Association ΔG (kcal/mol) |
|---|---|---:|
| C04-G | C05-G | -16.60 |
| C01-G | C10-G | -14.50 |
| C07-P | C08-P | -14.20 |
| C03-P | C06-G | -12.60 |
| C04-P | C10-G | -12.30 |
| C02-P | C07-P | -11.90 |
| C07-G | C07-G | -11.80 |

## Interpretation limits

These are comparative thermodynamic predictions, not efficacy or safety
measurements. The model uses the unmodified, blunt 21-nt sequences in the CSV
at 37 °C. It does not include oligonucleotide concentration, salt formulation,
chemical modifications, proteins, delivery chemistry, or kinetics. AGT target
accessibility is calculated from the available CDS rather than the complete
transcript with UTRs. Concentration-aware analysis should be repeated using the
final duplex architecture and formulation before deciding whether candidates
can be pooled.
