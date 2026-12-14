# Reconstructed latent class trajectory models

This reconstruction fits seven Gaussian latent class mixed models for the MIMIC-IV HCC index cohort. The fitted models use biomarker measurements only. No mortality outcome enters class estimation. The original model search script, random seeds and discarded parameter vectors are unavailable.

## Inputs and software

Use R with **lcmm** and its required dependencies. Testing used R 4.6.1, lcmm 2.2.2 and marqLevAlg 2.0.8 on Windows. The lcmm binary was built under R 4.6.2. The historical fitting environment was not recorded in full. Only use authorized local copies of the data. Never load an untrusted RDS file.

The default input is `$HCC_REBUILD_WORK/lab/analytic_strict_hcc_dynamic_features.csv.gz`. When this table is absent, automatic selection falls back to `data/derived/analytic_strict_hcc_dynamic_features.csv.gz` inside `HCC_ZIP`. Set `LCMM_INPUT` explicitly for a controlled run. Both input formats require the original column names. Set the private work directory explicitly. Supply an archive path only for an authorized comparison.

The scripts use a standalone local library if `LCMM_R_LIB` is set. The following PowerShell commands are examples. Run them from the folder containing `run_lcmm.R` and `lcmm_model.R`. Set the temporary directory before launching R.

```powershell
$env:HCC_REBUILD_WORK = 'D:/HCC_rebuild_work'
$env:HCC_ZIP = 'D:/private/trusted_study_archive.zip'
$env:LCMM_R_LIB = "$env:HCC_REBUILD_WORK/lcmm/library"
$env:TEMP = "$env:HCC_REBUILD_WORK/lcmm/tmp"
$env:TMP = $env:TEMP
$env:TMPDIR = $env:TEMP
New-Item -ItemType Directory -Force -Path $env:LCMM_R_LIB,$env:TEMP | Out-Null
$Rscript = 'Rscript.exe'
# One-time installation when lcmm is absent
& $Rscript --vanilla -e "install.packages('lcmm', lib=Sys.getenv('LCMM_R_LIB'), repos='https://cloud.r-project.org', type='win.binary')"
```

## Execution

**Independent search from the rebuilt laboratory table.** This mode can operate without the original archive. No archived fit, starting vector or class index is used for fitting. Use one worker if resources are limited.

```powershell
$env:LCMM_INPUT = 'rebuilt'
$env:LCMM_MODE = 'independent'
$env:LCMM_CORES = '4'
$env:LCMM_STARTS = '10'
$env:LCMM_SHORT_ITER = '25'
$env:LCMM_SEED = '2604936'
$env:LCMM_OUT = "$env:HCC_REBUILD_WORK/lcmm/independent_results"
& $Rscript --vanilla run_lcmm.R
```

**Replay from the stored final-stage starting vectors.** This requires the archived seven selected models and the original assignment file. Select `archive` to use the exact stored clinical inputs, or `rebuilt` to check the newly extracted table against the selected model inputs.

```powershell
$env:LCMM_INPUT = 'archive'
$env:LCMM_MODE = 'replay'
$env:LCMM_OUT = "$env:HCC_REBUILD_WORK/lcmm/replay_results"
& $Rscript --vanilla run_lcmm.R
```

Set `LCMM_MODE=both` to run both procedures and report independent versus archived diagnostics. Set `LCMM_COMPARE_ARCHIVE=1` to include archival comparisons during an independent run with an available archive. The default mode is `both`, with one worker. Without an explicit output path the script writes aggregate CSV files to `$HCC_REBUILD_WORK/lcmm/results`. Use separate directories for distinct runs to avoid overwriting earlier results.

**Private models.** The default produces only summaries. With `LCMM_SAVE_PRIVATE=1`, individual fitted objects are also saved to `$HCC_REBUILD_WORK/lcmm/private/`. This directory must remain local and outside any distributable package. These objects contain restricted patient-level values and posterior probabilities. Repeated runs of the same mode and input type overwrite the corresponding private models.

## Reconstructed specification

The strict cohort has 997 index admissions. The 72-hour risk set retains patients who are alive and still hospitalized at that time. The numeric key ranks admission identifiers in ascending order within this risk set. Each marker requires at least two observed windows from [0,24), [24,48) and [48,72] hours. We use untransformed window medians, or the laboratory MELD-Na score. Observed values are centered and divided by their sample standard deviation separately for each marker across all available patient-window observations in the marker-specific sample. Missing windows are omitted.

The archived `hlme` calls use fixed and class-specific intercepts, time and squared time, with window indices 0, 1 and 2. They specify a patient random intercept and proportional class-specific random-effect variance (`nwg=TRUE`). We refit this specification by explicit model calls. No recorded call or source file from the archive is executed.

- **Replay** reads the numeric starting vector in each selected model's stored call, checks the reconstructed observation sequence and standardized data, and re-optimizes with at most 200 iterations. These starts are already near a solution. This verifies the final optimization and classification, without recovering the initial multistart search.
- **Independent search** fits the one-class reference and considers two, three and four classes. For each marker and class count, we draw 10 random starts from the one-class fit and perform up to 25 iterations per start. We pass the highest finite log likelihood among converged or iteration-limited starts to a final 200-iteration optimization. The seed for a candidate is the configured seed plus 100 times the marker index plus the class count. The index follows the `markers` vector in `lcmm_model.R`. This is a new, deterministic search design. Different local optima may change the selected count or assignments.

A candidate must converge with code 1, have at least 5% modal assignments in every class and achieve mean assigned posterior probability at least 0.65. We select the smallest BIC among eligible two- to four-class solutions. If none qualifies, no solution is selected. Labels increase with the observed mean standardized biomarker value among patient-window records allocated to each class. Class-specific probabilities average the posterior probability of the assigned class within each class. Normalized entropy is one plus the sum of p log p across patients and classes divided by n log K, with zero terms contributing zero.

## Outputs and interpretation

Keep generated tables and diagnostics in the restricted workspace. Candidate models can contain very small classes, including models that fail the quality screen.

- `run_settings.csv` records software and configuration.
- `input_check.csv` compares the reconstructed data with the analytic archive for each marker, when both sources are used. The script also checks that the two identifiers, subject ordering and observed windows agree.
- `replay_compare.csv` checks BIC, posterior differences and agreement with both the ordered stored model and assigned classes. Verification requires convergence, an absolute BIC difference below 0.00001, posterior deviations below 0.0001 and identical modal assignments. `replay_quality.csv` and `replay_classes.csv` give model and class summaries.
- `independent_quality.csv` gives the one-class reference and 21 candidate diagnostics. When present, BIC differences equal new minus archived values. `independent_classes.csv` gives the newly estimated class summaries. `independent_starts.csv` describes preliminary runs and the chosen starting point for each final fit. `independent_compare.csv` compares posteriors at each historically selected class count. Check the independent BIC selection separately before drawing conclusions.

The additional posterior diagnostics from independent models apply to those fits only. They cannot recover the missing posterior matrices for the 14 discarded historical candidates. Any change of selected solution requires downstream outcome analyses to be repeated for that solution. Distinct starts and platform-specific numerical differences can affect mixed model optimization.

## Tested reconstruction

The local validation summaries used the rebuilt laboratory table, archived checks and the independent search defined above. The primary rerun uses the default seed, ten starts and 25 preliminary iterations. Set `LCMM_MODE=both`, `LCMM_INPUT=rebuilt`, and `LCMM_CORES=10` to repeat it. The number of workers changes scheduling. Each marker and class count receives its own deterministic seed.

All 9,900 observed patient-window values and their standardized counterparts agreed exactly across the two data sources. Replay of the final optimization reproduced all 3,509 class assignments across seven markers. The same individual can contribute assignments for several markers.

For the seven selected fits, all 3,509 ordered modal assignments agreed with the archived fits. The largest absolute differences were 5.50 x 10^-8 for BIC and at most 7.19 x 10^-6 for individual posterior probabilities. Check `independent_quality.csv` for each candidate's convergence code, class count, minimum class proportion, posterior probability and BIC difference. A BIC discrepancy for an excluded candidate can indicate a different local optimum even when the selected assignments agree.

The sodium three-class model reached the 200-iteration limit in both analyses. Its numerical diagnostics are provided only for auditing. The new candidate results are a sensitivity analysis of optimization and model selection. They must be labeled separately from the archived BIC table.
