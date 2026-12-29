# Aggregate results (non-patient-level)

These are aggregate figures from the manuscript; no individual-level records are included.

## Sample flow

| Step | n |
|---|---|
| NICU admissions screened | 3,214 |
| Pediatric amino acid PN orders during NICU stay | 825 |
| PN start age and weight both ascertainable | 459 |
| Direct bilirubin measured during admission (analytic cohort) | 436 |
| PNAC (main definition) | 60 (13.8%) |
| No PNAC | 376 |

## Main association

| Group | n | PNAC | Rate |
|---|---|---|---|
| Delayed initiation (>3 d) | 232 | 41 | 17.7% |
| Early initiation (<=3 d) | 204 | 19 | 9.3% |

- Crude OR 2.09 (95% CI 1.17-3.73)
- Adjusted OR 1.99 (95% CI 1.07-3.69), p = 0.030 (adjusted for birth weight, sepsis, NEC, surgery)
- Continuous age at initiation, per +7 days: aOR 1.18 (1.08-1.29)

## Threshold sensitivity (delayed > cut-off days, adjusted OR)

| Cut-off | >2 d | >3 d | >5 d | >7 d | >10 d |
|---|---|---|---|---|---|
| OR | 2.07 | 1.99 | 2.27 | 2.83 | 3.57 |

All monotonically increasing and statistically significant.

## Confounding-by-indication checks

- Excluding NEC and surgery: aOR 2.35 (1.10-5.00)
- E-value (point estimate) 3.04; E-value (CI lower bound) 1.31
- MIMIC-III product-level enteral feeding (descriptive, low event count; not validation):
  among delayed-initiation stays, 50/123 (40.7%) had EN in the 3 days before PN start vs
  25/932 (2.7%) among early-initiation stays; within the delayed group, PNAC was
  2.0% among those with prior EN vs 5.5% among those without.

## Practice context

- Initiation <=24 h: 19.0%; <=48 h: 36.5%; median 3.5 days.
