# Complete-case landmark prediction and internal validation

This is a retrospective reconstruction from the independently rebuilt MIMIC-IV cohort and laboratory tables. The historical model objects and individual predictions are not inputs. No prior clinical outcome or trajectory class is used as a predictor. The time origin is hospital admission. The endpoint remains all-cause death by day 90 after admission.

## Run

Set HCC_REBUILD_WORK to an authorized work area outside this code tree. Complete the cohort and laboratory extraction stages first. Run the following command from this folder, or supply the full script path. The script uses R 4.6.1 with standard base and recommended packages. No package installation is required for this module.

    Rscript --vanilla run_prediction.R

The script reads lab/analytic_strict_hcc_dynamic_features.csv.gz, lab/analytic_broad_hcc_dynamic_features.csv.gz, lab/last_meld_scores.csv.gz and lab/hcc_biomarker_window_summaries.csv.gz. The output area must be writable. Existing aggregate files and fitted objects of the same names are replaced. To avoid stale outputs use a fresh work directory for each complete analysis.

With HCC_AUDIT=1, set HCC_ZIP to the trusted historical study ZIP file. The code then compares the new outputs against eight aggregate Table 04 and Table 08 reference files. This comparison runs only after model fitting, metric estimation and figure rendering. Historical corrected metrics are reported solely as comparison values.

## Estimand and complete cases

All three prediction landmarks use only patients alive and admitted at that hour. Hospital discharge and any recorded inpatient death must occur strictly after the landmark. No future measurements or completed trajectories enter the prediction models. Recorded specimen time can differ from result availability. Coded comorbidities may have been finalized at discharge and were not independently confirmed to be available in real time.

At 24 hours all models use the patients with current MELD-Na and WBC. At 48 and 72 hours model comparisons use the patients with both current and previous values for these two variables. The preceding window is the immediately previous 24-hour period. Thus, each contrast uses exactly the same individuals. The strict HCC analysis uses window medians. Sensitivity analyses use medians in the broader cohort or the last laboratory values in each window in the strict cohort. The script checks that models within each scenario and landmark share the same risk-set size, complete-case count and event count. See `landmark_performance.csv` in the restricted workspace for these counts. The [eICU feasibility analysis](#separate-eicu-check) uses a different endpoint and defines its training sample separately for each model.

The main analysis has 11 logistic models. The benchmark uses the current laboratory approximation of MELD-Na. The current model adds WBC. At 48 and 72 hours the two-window model adds the two signed changes from the immediately previous window. Given current values, previous values span the same linear predictor. Replacing changes with previous values produced probabilities within 2 × 10^-15 in all six comparisons on this system. The extended model adds standardized age, male sex, cirrhosis, viral hepatitis, alcohol-related liver disease, diabetes, chronic kidney disease and metastatic cancer to the current model at 24 hours or to the two-window model at later landmarks. The 10 sensitivity fits use the current and, where possible, the two-window models with alternative cohort or measurement definitions.

All continuous predictors are centered and divided by sample standard deviations within each analysis sample. The binary references are female sex and absence of each diagnosis. Wald intervals use 1.96 standard errors. The nested likelihood-ratio tests concern joint model fit. No nested-model DeLong hypothesis test is used. Single-model apparent AUC intervals use the nonparametric case and control placement variance and normal limits constrained to [0,1]. They describe apparent discrimination conditional on the fitted scores.

## Internal validation

Primary models use 1,000 bootstrap resamples each. Sensitivity models use 500. Across the three primary landmarks and both sensitivity scenarios there are 16,000 model refits. Entire patients are sampled with replacement. At a given landmark and scenario all models use the same draw indices. Each resample refits all coefficients. The full-cohort standardization is held fixed because it is a change of units in an unpenalized logistic regression with intercept. An equivalent model refitted with internal rescaling gives the same predictions. Precomputed windows, the risk set and observed-case status are fixed. This checks overfitting within the selected analysis population.

Apparent metrics comprise AUC, mean squared probability error (Brier score), calibration-in-the-large with the logit coefficient fixed at one, and the slope from a calibration regression with a free intercept. Bootstrap optimism is the mean difference between a metric on the resample and on the original sample, using the same resampled coefficients. Corrected estimates subtract that difference from the apparent value. Lower Brier scores indicate better predictions. Bootstrap Monte Carlo standard errors are the standard deviation of the paired differences divided by the square root of the number of successful resamples. They describe simulation uncertainty only. The same calculation is used for the paired corrected AUC differences.

Seeds are 520000 + 1000 times the scenario index + landmark hour, in the order strict-median, broad-median, strict-last. The R RNG choices are Mersenne-Twister, Inversion and Rejection. Neither original draw indices nor historical seeds were available. Exact numerical agreement with the historical optimism corrections is therefore not expected.

Singular or nonconverged fits and nonfinite metrics are excluded and counted. Fits with a numerical warning or an absolute coefficient above 12 are flagged for a separate sensitivity check. The stability report compares corrected estimates with and without flagged resamples. The calibration solver uses a safeguarded fallback for extreme logits.

## Output index

Aggregate CSV files are written under `results/prediction/`. Keep the tables and figures in the restricted workspace. Calibration and event summaries can include small groups.

| File | Content |
| --- | --- |
| landmark_performance.csv | 21 models, sample sizes, events, AIC, apparent and corrected metrics, single-model AUC intervals and bootstrap MCSEs |
| landmark_predictor_scaling.csv | Predictor names, centering and scale values by scenario and landmark |
| landmark_coefficients.csv | 100 coefficients and associated pointwise Wald statistics and odds ratios |
| landmark_comparisons.csv | 12 nested model tests, apparent AUC changes and paired optimism-corrected changes |
| landmark_equivalence.csv | Previous-value and signed-change comparisons for each pair of windows |
| landmark_bootstrap_stability.csv | Convergence and large-coefficient screening, optimism, MCSEs and exclusion sensitivity |
| landmark_calibration.csv | Model-specific quantile risk groups and observed fractions |
| landmark_dca.csv | Apparent decision curves at thresholds from 0.05 to 0.80 in increments of 0.01 |
| audit_agreement.csv | Optional comparison counts, maximum errors, tolerances and status |
| audit_differences.csv | Optional model-level numerical differences from historical values |

Operating points for apparent ROC curves are calculated from tied-score blocks in memory. The calibration plot groups predictions using ten empirical probability intervals with conventional type-7 quantiles, so group sizes may differ for tied scores. Decision curves count scores at or above each threshold as positive. Net benefit is the number of true positives minus false positives weighted by threshold odds, divided by sample size. Treat-all and treat-none policies are both included. AUC comparisons and decision curves refer to distinct quantities.

The figures directory contains Figure_4_ROC, Figure_5_calibration and Figure_S3_DCA in PDF and 300 dpi PNG formats. All three use apparent primary-cohort estimates. To read the legend, Current includes both markers and Two-window includes the signed changes as well. Only current, benchmark and extended models exist at hour 24. The DCA y-axis is cropped at -0.10 and 0.40 for visibility. The full values are available in the aggregate file. The fitted RDS files include individual-level information in prediction/private/ and must never be distributed.

## Comparison with archived summaries

The audit aligns each output with its reference by model, scenario and landmark where applicable. The default absolute tolerance is 10^-7. Near-ties in predicted scores can change AUC rankings, so the audit allows a difference of 0.00002 for apparent AUCs, their interval limits and AUC differences. Corrected metrics use new bootstrap draws. The audit reports their numerical differences separately, without applying the deterministic thresholds. Keep these corrections separate from the shrinkage validation and historical estimates.

## Separate eICU check

The [transfer script](../full/eicu_transfer.R) uses the strict MIMIC-IV laboratory table and the private inputs prepared by the [eICU module](../eicu/METHODS.md). It fits three MIMIC-IV models for death before hospital discharge. The current-only models at 24 and 48 hours require current values. The 48-hour two-window model also requires previous values. The script standardizes predictors with training means and standard deviations and uses no held-out eICU outcomes for fitting or adjustment.

Unknown hospital discharge status remains missing. The optional audit compares overlapping predictions with their archived values. Feasibility counts and fitted coefficient summaries are written to `results/eicu/`. Keep all outputs in restricted storage, including individual predictions, training models and linkage keys. This analysis addresses transfer feasibility for in-hospital mortality. It cannot establish external predictive performance for death by day 90.
