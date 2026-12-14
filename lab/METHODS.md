# Rebuilding the laboratory pipeline

## Scope and reproducibility

This is a new implementation of the study's laboratory extraction and feature engineering, reconstructed from the archived specifications and outputs. The original extraction script was unavailable. The executable code reads the local MIMIC-IV v2.2 release and the independently reconstructed admission cohort. It does not read laboratory values from archived result tables when deriving features. The default full workflow requires no historical archive.

The root command below regenerates the qualifying admissions, streams the source tables, and rebuilds the laboratory and prediction features.

    python -B run.py --work "PRIVATE_WORK_DIRECTORY" --mimic "PATH_TO_MIMIC_ZIP" --stage extract --refresh

To run the laboratory module alone after cohort extraction, set `MIMIC_ZIP` and `HCC_REBUILD_WORK` to authorized absolute paths. Run `python -B lab/rebuild_lab.py --source-only` from the release root. The default cohort input relative to the work directory is `cohort/cohort_hcc_dynamic.csv.gz`. Override this with `HCC_COHORT` if needed. `HCC_LAB_SUMMARY` can override the protected `audit/lab/` report location. Keep every write location outside the release directory.

The source-only option skips private comparisons. The standalone author audit requires `HCC_ZIP` and omits `--source-only`. The optional `--archived-keys` fallback uses historical admission keys. It is incompatible with `--source-only` and cannot be counted as an independent reconstruction.

The lab cache key combines the input member CRC, its size, sorted admission keys and selected item IDs. The cache contains restricted data. Use `--refresh` for a new source scan. Do not reuse reports from earlier runs.

## Derivation

1. Read the union of the independently selected first strict HCC and broad primary liver cancer admissions. The `strict_hcc` and `primary_liver_cancer` indicators select the respective index admissions. Do not substitute the preselection flags.

2. Check 19 blood laboratory item identifiers against d_labitems. Stream all 118,171,367 labevents records and require both the patient and the admission key. The scan counts logical CSV records and handles quoted multiline fields. Use charttime, excluding records outside the inclusive interval from six hours before admission through 72 hours after admission. Require a finite valuenum and the marker-specific bounds reported in Table_02_biomarker_range_qc.csv. No unit conversion or numeric substitution from free text is performed.
3. Retain the first source record when the same admission, marker, timestamp and numerical result coincide. This rule also applies across laboratory item aliases. Distinct results at the same time remain in their original relative order. Sort the retained rows by admission, marker and chart time. The long file preserves preadmission observations for auditing. Exclude them from all measurement summaries.
4. Divide the remaining results into [0, 24), [24, 48) and [48, 72] hours. Within each observed admission, marker and window, calculate the first, last, median, minimum, maximum, count, and times of the first and last observations. Pivot the medians for primary analyses. Empty windows remain missing. In the last-value sensitivity analysis, use each component's final recorded result within its window.
5. Compute signed changes from consecutive windows and from the first to the third. Percentage changes are 100 times the difference divided by the earlier median when nonzero. The full 0-72 hour mean, sample standard deviation, minimum, maximum, count, ordinary least squares slope per hour and coefficient of variation use individual charted values. They do not use the three window medians. With no observed values the count is also missing. Sample SD and coefficient of variation require at least two observations. A slope requires at least two distinct times.
6. Require bilirubin, INR, creatinine and sodium in the same window for either score. Their exact sample times need not coincide. Floor bilirubin and INR at 1, constrain creatinine to 1-4 mg/dL and sodium to 125-137 mmol/L. Compute MELD as 3.78 ln(bilirubin) + 11.2 ln(INR) + 9.57 ln(creatinine) + 6.43 and restrict it to 6-40. With g = 137 minus sodium, compute MELD-Na as MELD + 1.32 g - 0.033 MELD g, again restricted to 6-40. Use unrounded values. These are laboratory approximations without a dialysis substitution.
7. At 24, 48 and 72 hours, count only patients still hospitalized and alive. Use current MELD-Na and white blood cell count at all landmarks, requiring both previous values as well at 48 and 72 hours for common complete-case comparisons. Trajectory eligibility at 72 hours independently requires at least two observed windows for that marker.

## Timing checks and interpretation

The source study table retained admission-linked tests through hour 72 without clipping at discharge. The workflow checks that an admission-linked measurement charted after discharge cannot enter an eligible model at or after its measurement time. Do not treat it as evidence of post-discharge monitoring. Chart time alone does not establish availability to clinicians at prediction time.

## Verification

The optional author audit compares the original and rebuilt tables in row and column order. The 23 admission, covariate and outcome columns, all identifiers, timestamps and labels require exact agreement. Numeric features are compared with absolute tolerance 1e-8. Missingness must match in every cell. This is a value comparison, not a test of byte identity for compressed files.

Compare laboratory events, window summaries, feature tables for the union and strict cohort, item selection, extraction completeness, feature availability and range checks. Check the trajectory admission sets for the primary biomarkers and the broad-median, strict-last and ICD-10 C22.0 median specifications. These checks address sample membership. Class fitting is tested separately. Broad-only features and the last-value score are checked through their union and window inputs because there were no separate historical exports.

The aggregate reports are table_verification.csv, field_verification.csv, trajectory_membership.csv, landmark_counts.csv, laboratory_filter_counts.csv and the four reconstructed Table_01 and Table_02 CSV files. No patient keys are present in these reports.

## Private files created by the script

- lab_candidates_*.csv.gz is the restricted candidate cache.
- hcc_core_labs_minus6_to_72h.csv.gz and hcc_biomarker_window_summaries.csv.gz hold the events and observed windows. Their admission keys preserve the source study's trailing .0 convention. Read those keys numerically when linking to the feature tables.
- analytic_hcc_dynamic_features.csv.gz, analytic_strict_hcc_dynamic_features.csv.gz and analytic_broad_hcc_dynamic_features.csv.gz are the union, strict and broad analytic feature tables.
- last_meld_scores.csv.gz contains both composite scores calculated from last observations within each window.
- landmark_features.csv.gz contains three rows per union admission. The inpatient_alive flag defines the risk set. The common_complete flag also enforces laboratory availability. The death_90d column retains the admission-level outcome, so subset to the applicable risk set before using it. Trajectory eligibility fields apply only to the 72-hour row.

Rerunning replaces the generated files in these locations. Ensure that the private work area points to authorized storage. Never include the private lab subdirectory in a public code release.
