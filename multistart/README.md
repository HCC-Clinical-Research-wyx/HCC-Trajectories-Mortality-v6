# Targeted ICD-10 sensitivity model search

## Question and interpretation

This module addresses the three marker fits that disagreed with a previous reconstruction of the ICD-10 C22.0 sensitivity analysis. The original random seeds, preliminary starts and complete fitting history are unknown. The search reuses the class counts under investigation. It does not select a new number of classes and does not estimate mortality associations.

The search fixes two classes for INR, four for platelets and three for WBC. For each marker, compare the lowest BIC among converged fits with the lowest BIC among fits that also satisfy the quality criteria. A converged solution can fail the minimum class size or posterior probability requirement. Inspect how often each solution recurs across random and feature-based starts. A solution reached by only one start warrants caution.

The optional archive audit tests whether the search could recover a historical solution. Agreement requires identical patient sets, identical ordered labels, an absolute BIC difference below 0.001 and the same quality decision. Check convergence codes separately. Stored membership probabilities allow comparison of the assigned probability only. Recovering a historical solution does not establish its optimality, stability or suitability for clinical prediction.

## Reproduction

The complete rules appear in `protocol.md`. The protocol and fitting script were checksummed before running the search. The aggregate ranking was frozen before reading the reference results. Checksums identify file contents and do not constitute external preregistration. The marker set was chosen after the first reconstruction showed discrepancies. The optimization phase did not read the original models, classes, parameter estimates or day-90 outcomes. It used in-hospital death time only to establish eligibility at 72 hours.

Testing used R 4.6.1 and lcmm 2.2.2 on Windows. Set `LCMM_DIR` to the directory containing the accompanying `lcmm_model.R`. Set `HCC_REBUILD_WORK` to the folder containing the rebuilt `lab/analytic_hcc_dynamic_features.csv.gz`. Only the optional `audit.R` step requires `HCC_ZIP` and the trusted historical archive. Copy the module and its sibling `lcmm` directory into a clean, restricted workspace. Run the commands below from the private copy of `multistart`. The scripts write fitted objects and summaries beside their own source files. No call requires more than one worker when executed sequentially.

```powershell
$env:HCC_REBUILD_WORK = 'D:/HCC_rebuild_work'
$env:HCC_ZIP = 'D:/private/trusted_study_archive.zip'
$env:LCMM_DIR = (Resolve-Path '../lcmm').Path
$env:LCMM_R_LIB = "$env:HCC_REBUILD_WORK/lcmm/library"
$env:TEMP = (New-Item -ItemType Directory -Force -Path './tmp').FullName
$env:TMP = $env:TEMP
$env:TMPDIR = $env:TEMP
foreach ($worker in 1..3) {
    & Rscript.exe --vanilla search.R $worker
    if ($LASTEXITCODE -ne 0) { throw 'Search failed' }
}
& Rscript.exe --vanilla rank.R
if ($LASTEXITCODE -ne 0) { throw 'Ranking failed' }
# Optional archive comparison. Omit the last two commands without archive access.
& Rscript.exe --vanilla audit.R
if ($LASTEXITCODE -ne 0) { throw 'Archive comparison failed' }
```

Alternatively, the three search commands may run concurrently in three local R processes. All workers must finish before ranking. Monte Carlo streams are keyed by marker and start index. No adaptive starts are added after archival comparison. The aggregation step uses the 180 completed trial records. It writes `summary/frozen_checksums.csv`. The audit verifies the checksums of its upstream scripts, protocol and rankings before proceeding.

## File guide

Keep all generated files in restricted storage. Even aggregate tables can include small class proportions and exact agreement counts.

- `summary/starts.csv` contains all 180 preliminary and final optimization diagnostics. The three `worker_*.csv` files are intermediate partitions. `summary/solutions.csv` summarizes the resulting groups of fits. The primary choice and the unrestricted converged choice are both reported in `summary/selection.csv`.
- `summary/audit_checks.csv` compares every run with the historical reference. `summary/audit_solutions.csv` gives comparisons by numerical solution. `summary/audit_report.csv` gives matching frequencies by start family and both selections by marker.
- **Private outputs.** Each successful posterior calculation writes `private/<marker>_<two-digit start>.rds`. This object includes an hlme model, restricted linked labels, a class summary and the diagnostic row. The audit reports the first matching start in `first_matching_start`. The independent ranking reports the quality-screened choice in `best_eligible_start`. Keep the two selections distinct. Never redistribute private files or include them in an analysis package.
