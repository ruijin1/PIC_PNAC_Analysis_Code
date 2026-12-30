# Delayed initiation of parenteral nutrition and parenteral nutrition-associated cholestasis in the NICU

Analysis code for a retrospective cohort study of neonates admitted to a Chinese pediatric
intensive care unit (PIC database), examining the association between the timing of parenteral
nutrition (PN) initiation and parenteral nutrition-associated cholestasis (PNAC).

> **Data availability.** Individual-level patient data are **not** distributed with this
> repository. The PIC database is governed by a data-use agreement (DUA) and the MIMIC-III
> database requires credentialed access on PhysioNet. The SQL scripts below reproduce the
> cohort extraction from an authorized local database instance; the Python scripts operate on
> the exported, de-identified cohort CSVs, which you must supply in `data/`.

## Study definitions

- **Exposure:** delayed PN initiation, defined as starting PN at age > 3 days after birth
  (continuous exposure: age at PN initiation per +7 days).
- **Outcome (main definition):** PNAC = PN duration >= 14 days **and** peak direct bilirubin
  > 2 mg/dL (34.2 umol/L). Nine alternative definitions are evaluated in sensitivity analyses
  (direct bilirubin > 1.5 / 2.0 / 3.0 mg/dL x PN duration >= 7 / 14 / 21 days).
- **Adjustment set:** birth weight, sepsis, necrotizing enterocolitis (NEC), surgery. PN
  duration is deliberately **not** adjusted for, as it lies on the causal pathway between
  exposure and outcome (overadjustment for a mediator).

## Main results

In the analytic cohort of 436 infants (60 PNAC cases, 13.8%), delayed initiation was
associated with higher PNAC risk: crude OR 2.09 (95% CI 1.17-3.73), adjusted OR 1.99
(1.07-3.69), p = 0.030; per +7 days, aOR 1.18 (1.08-1.29). Estimates were stable across
nine outcome definitions, exposure-threshold sensitivities (>2, >3, >5, >7, >10 days:
OR 2.07, 1.99, 2.27, 2.83, 3.57), and after excluding NEC/surgery (aOR 2.35, 1.10-5.00).
The E-value for the point estimate was 3.04 (CI lower bound 1.31).

**Interpretation.** These are associations, not causal effects. Because enteric feeding
volumes are not captured in PIC, confounding by indication (delayed PN as a marker of
feeding intolerance or illness severity) cannot be excluded; the analyses are framed as
hypothesis-generating.

## Repository layout

```
sql/                                  Cohort extraction and external-comparison queries
  01_export_cohort.sql                Main analytic cohort (PIC) -> :'out_csv'
  02_export_cohort_with_dose.sql      Cohort + cumulative AA/lipid dose (PIC) -> :'out_csv'
  03_mimic_cohort_overview.sql        MIMIC-III NICU PN cohort overview
  04_mimic_crude_or.sql               MIMIC-III crude OR for delayed initiation
  05_mimic_feed_alignment.sql         MIMIC-III chartevents (itemid 3663) feeding alignment
  06_mimic_en_item_check.sql          MIMIC-III product-level enteral nutrition item inventory
  07_mimic_en_analysis.sql            MIMIC-III EN coverage and +/-2 d window
  08_mimic_en_stratified.sql          MIMIC-III EN before PN and PNAC stratification
python/                               Statistical analysis and figure generation
  01_main_analysis.py                 Sample flow, baseline table, main & sensitivity models
  02_exposure_reconstruction.py       Cumulative dose vs initiation timing (negative evidence)
  03_subgroups_and_evalue.py          Subgroups, strata, VanderWeele E-value
  04_sensitivity_and_dose_response.py Threshold sensitivity, missing-data, dose-response
  05_qi_feasibility.py                QI / guideline-adherence framing feasibility check
  06_fig1_study_flow.py               Figure 1: study flow diagram
  07_fig2_forest.py                   Figure 2: outcome-definition sensitivity forest plot
  08_fig3_subgroup.py                 Figure 3: subgroup / stratified forest plot
  09_fig4_distribution.py             Figure 4: age-at-initiation distribution & ECDF
results_summary/                      Aggregate (non-patient-level) summary
  main_results.md                     Key numeric results for quick reference
```

## Requirements

```
python >= 3.9
pandas, numpy, scipy, statsmodels, matplotlib, pillow
```

Install with `pip install -r requirements.txt`.

## Reproducing the analysis

1. **Export the cohort (authorized PIC access only).** Run the SQL scripts with psql and pass
   the output path via the `out_csv` variable:

   ```bash
   psql -v out_csv=./data/pn_cohort.csv -f sql/01_export_cohort.sql
   psql -v out_csv=./data/pn_cohort2.csv -f sql/02_export_cohort_with_dose.sql
   ```

2. **Run the analyses.** Set `PIC_DATA_DIR` to the folder containing the CSVs and
   `PIC_OUT_DIR` to the desired output folder (both default to `data` and `results`):

   ```bash
   export PIC_DATA_DIR=./data
   export PIC_OUT_DIR=./results
   python python/01_main_analysis.py
   python python/02_exposure_reconstruction.py
   python python/03_subgroups_and_evalue.py
   python python/04_sensitivity_and_dose_response.py
   python python/05_qi_feasibility.py
   python python/06_fig1_study_flow.py
   python python/07_fig2_forest.py
   python python/08_fig3_subgroup.py
   python python/09_fig4_distribution.py
   ```

   On Windows PowerShell, use `$env:PIC_DATA_DIR = ".\\data"` and
   `$env:PIC_OUT_DIR = ".\\results"`.

3. The MIMIC-III queries (`sql/03`–`sql/08`) are descriptive external-comparison checks and
   require credentialed MIMIC-III access on PhysioNet. They are **not** an external validation
   cohort.

## Privacy and compliance

- No patient-level records, no direct identifiers, and no local machine paths are stored here.
- `data/` and `results/` are git-ignored so exported CSVs and generated figures are never
  committed accidentally.
- The MIMIC-III queries reference only standard PhysioNet table/column names and item labels.

## License

Code is released under the MIT License (see `LICENSE`). Database access remains subject to
the respective data-use agreements.
