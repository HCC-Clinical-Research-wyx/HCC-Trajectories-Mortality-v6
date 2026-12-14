# From manuscript items to code and outputs

All paths in the output column are relative to the restricted directory passed as `--work`. The main text uses study table numbering 1–4. The numbered files such as Table_03 or Table_09 in the analytical modules use the original software's workstream numbers.

| Manuscript item | Source file or folder | Output or check |
|---|---|---|
| Cohort and measurements | `cohort/` and `lab/` | `audit/cohort/`, `audit/lab/`. Strict and broad index admissions are selected separately. |
| Table 1, Figure S1 | `full/baseline.R` | `results/baseline/`. Pairwise Spearman coefficients and observed denominators. |
| Table 2 | `lcmm/`, `survival/`, `full/rmst.R` | `lcmm/results/`, `results/survival/` and `results/revision/time/`. The class-1 contrast includes adjusted OR, descriptive HR and adjusted RMST. |
| Table 3 | `prediction/` | `results/prediction/landmark_performance.csv`, scenario strict_median. The correction is recalculated with documented seeds. |
| Table 4 | `secondary/`, `multistart/`, `survival/` | `evaluation/` and `results/survival/Table_09_trajectory_ipw_sensitivity.csv`. Two versions distinguish historical recovery and the fixed ranking rule. |
| Final table joins | `full/tables.py` | `results/manuscript/`, including an HTML view and CSV tables. |
| Figure 1 | `full/flow.R` and `full/flow_plots.R` | Sequential landmark exclusions and the separate trajectory branch. |
| Figure 2 and S2 | `full/class_descriptions.R`, `full/Fig2.R` and `full/S2.R` | Means and SEs over observed windows within ordered modal classes. |
| Figure 3 and S4 | `survival/run_survival.R` | Kaplan–Meier curves, numbers at risk and 48 subgroup contrasts. |
| Figures 4, 5 and S3 | `prediction/run_prediction.R` and `prediction/prediction_figures.R` | Apparent ROC, grouped apparent calibration and decision curves in common complete cases. |

All graphics go to `figures/` as PDF and PNG. To regenerate **every** graphic after fitting, run `--only baseline prediction survival trajectories interventions graphics tables validate`. The prediction stage resamples the models. Rerun `pool` too if changing the extended model specification.

## Supplement and reviewer requests

| Supplement | Implementation | Output relative to work |
|---|---|---|
| A1–A4 | `full/flow.R` | `results/revision/flow/`. Counts, measurement availability, exclusions, discharge sensitivity and contrasts in clinical characteristics. |
| A5–A6 | `lcmm/run_lcmm.R`, `lcmm/rebuild_associations.R`, `full/class_descriptions.R` and `full/posterior.R` | `lcmm/results/` and `results/revision/traj/`. All 28 candidates, selection, entropy, posterior certainty, counts and observed levels. |
| A7–A8 | `full/posterior.R` | `results/revision/traj/trajectory_global.csv`, `trajectory_contrasts.csv` and `pseudoclass_*.csv`. First-window subset, linear and natural spline adjustment. Five hundred posterior draws per marker conditional on the fitted mixture. |
| A9 | `full/rmst.R` and `survival/run_survival.R` | `results/revision/time/adjusted_rmst.csv` and `results/survival/`. HC3 intervals, date-only timing sensitivity, Cox diagnostics and unadjusted survival. The RMST calculation assumes no earlier loss before the day-90 horizon in the endpoint coding. |
| A10 | `prediction/`, `imputation/`, `full/mi_coefficients.R` and `full/pool_shrink.R` | `results/prediction/landmark_comparisons.csv` and `results/revision/pred/mi48_*.csv`. Nested likelihood ratios, signed-change equivalence, 20 imputations, Rubin variance of paired apparent AUC differences and D1. Outcome-assisted imputation is a sensitivity analysis. |
| A11 | `full/pool_shrink.R` | `results/revision/pred/extended_*.csv`. Post hoc sample-size scenarios, uniform shrinkage, re-estimated intercept and paired validation. This bootstrap has its own random stream. Compare shrunk and unshrunk performance within this file. |
| A12 | `eicu/endpoints.R` and `full/eicu_transfer.R` | `eicu_v2/from_source/outcomes/` and `results/eicu/`. Hospital mortality and missing outcomes, enumeration over one stay per person, separate training and transfer. Restricted scores are never published. |
| A13 | Explanatory scope and methodological references | Narrative material, no additional fitted analysis. |
| A14 | `extra/` | `extra/summary/`. Linkage, blood AFP, procedure, renal therapy and medication counts. |
| A15–A17 | `full/interventions.R`, `full/posterior_treatment.R` and `full/clinical_plots.R` | `results/clinical/summary/`. Alternative renal therapy definitions, procedural exclusions and covariate adjustments, initial value adjustment and posterior draws. |
| A18–A19 | `secondary/sensitivity.R`, `multistart/` and `secondary/evaluate_18.R` | `evaluation/` and `locked_search/summary/`. Refit alternatives and separate the independent and post hoc rules. |
| A20 | `full_source.py`, `eicu/verify_eicu.py`, `eicu/verify_cohort.py` and `eicu/audit_eicu_outcomes.py` | `eicu_v2/from_source/`. Manifest, second implementation, timing, outcome uncertainty and discharge linkage. |

The measurement summaries for the index cohort and the conditional inpatient risk set at hour 72 answer different questions. The inverse probability weighted models address measurement availability within the latter risk set. They do not remove the conditioning on hospitalization. Model terms for same-admission diagnoses or procedures are retrospective. Availability at a prediction time cannot be inferred solely from the diagnosis code.

## Output safeguards

`results/checks/workflow_checks.csv` records end-of-run checks. The optional archive mode also compares primary class labels and numerical summaries by key. An archive-free run cannot independently certify correspondence with private stored labels. Numeric deltas, excluded candidates and unstable solutions should be retained in the author audit. No historical numerical results are substituted for new results. Graphs and result tables require a separate disclosure review before dissemination.
