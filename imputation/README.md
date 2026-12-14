# Reconstructing the original 48-hour imputation

The archived mids object recorded a call to mice 3.15.0 with m = 20, maxit = 20, seed = 20260819, the imputation methods, the visit sequence, factor levels and the predictor matrix. This reconstruction uses those settings and the newly extracted clinical data to generate a new, genuine mids object. No historical filled values initialize the chains. No original analysis script was recovered.

## Installation

The tested configuration used R 4.6.1 on Windows x64 with mice 3.15.0 and Rcpp 1.1.2. The optional installer requires R 4.6 or later for SHA-256 checks. It uses current CRAN imports and the mice 3.15.0 Windows UCRT binary from the [2023-01-18 Posit snapshot](https://packagemanager.posit.co/cran/2023-01-18/bin/windows/contrib/4.2/mice_3.15.0.zip), built for R 4.2.0 and tested here on R 4.6.1. On other platforms or with MICE_INSTALL_SOURCE=1 it uses the [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/mice/mice_3.15.0.tar.gz). Source installation needs a working C++ toolchain. Binary compatibility and floating-point behavior can differ on other platforms.

The packages are not redistributed. The installer requires an explicit HCC_R_LIB, has no patient inputs, and uses the network only if installation is needed. Skip it when the dependencies are available. Use a fresh library to avoid interfering with other projects. Run these commands in PowerShell from this module's directory.

    $env:HCC_R_LIB = "D:/HCC_R_packages"
    Rscript --vanilla install_mice.R

## Rebuild offline

Set HCC_REBUILD_WORK to a private work area that already contains lab/analytic_strict_hcc_dynamic_features.csv.gz. Keep the cohort in the reconstructed admission order. The 48-hour window requires a patient to remain alive and hospitalized at hour 48. Prior measurements refer to hours [0,24), current measurements to [24,48). The script checks that all eight clinical covariates and the binary day-90 outcome are fully observed. It compares the missing-data pattern for each laboratory variable with its source column. The local `run_settings.csv` reports the risk set, death count and number of complete cases before imputation.

    $env:HCC_REBUILD_WORK = "D:/HCC_private"
    $env:HCC_AUDIT = "0"
    Rscript --vanilla run_imputation.R

The script places the new imputation object in imputation/private/mice_landmark48_m20.rds. This contains individual-level study data and must remain in the restricted environment. The script writes aggregate counts, run settings and any requested audit summaries to `results/imputation/`. Keep these reports in restricted storage. A repeat run replaces that module's outputs. Use a fresh workspace to avoid mixing earlier audit files with new runs.

The fixed visit order is current MELD-Na, previous MELD-Na, current WBC and previous WBC. The local `target_counts.csv` reports observed and missing counts, the number of imputed cells and donor checks for each target. Each incomplete variable uses predictive mean matching with mice 3.15.0 defaults (five donors, matching type 1). Predictors include all other columns. The outcome row of the predictor matrix is zero. Outcome information was used for imputation, so the estimates address sensitivity to missingness and cannot establish real-time deployment performance. The working assumption is missing at random conditional on the imputation variables.

## Optional audit

For authors with the trusted historical results ZIP, set HCC_AUDIT=1 and HCC_ZIP to its full path. Then rerun run_imputation.R. Only after saving the newly generated mids does the audit open data/derived/mice_landmark48_m20.rds inside the archive. Never load untrusted serialized R objects.

The checks compare row order, fields and levels, missingness, settings, every imputed value, and 1,600 chain means and 1,600 chain variances. The numeric comparison tolerance is 1e-8. The tested run reproduced all numeric imputations and chain summaries exactly and had an identical final RNG state. A second run with the archive unavailable and auditing switched off yielded the same SHA-256 digest as the newly generated audit-mode object on the same day. The historical object itself can differ in creation date or internal attributes. The downstream model fitting and pooling are separate steps.

