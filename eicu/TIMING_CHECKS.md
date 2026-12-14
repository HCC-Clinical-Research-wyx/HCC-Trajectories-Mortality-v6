# Supplementary checks of hospital outcomes and laboratory timing

Run in an authorized local environment with Python 3.10 or newer and standard-library modules.

    python -B audit_eicu_outcomes.py --source "PATH_TO_FULL_EICU_DIRECTORY" --archive "PATH_TO_STUDY_ZIP" --out "PATH_TO_LOCAL_SUMMARY"

The source folder must directly contain the eICU-CRD 2.0 compressed patient, diagnosis, apachePatientResult and lab CSVs. Only output files in the chosen summary folder are replaced. The optional --archive argument adds keyed comparisons to the historical eICU analytic cohort and window summaries. Omit it to run from the full source alone. The --outcome-only option skips laboratory assessment. This script is specific to the study and release, with full-table row counts and cohort linkage checks.

## Hospital disposition

The code independently selects diagnosis records containing the exact dot-normalized tokens 1550 or C220. Among ICU units with a qualifying diagnosis in the same hospital admission, it uses the lowest unit visit number and numeric unit key as a tie-break. It looks for corroboration in every ICU unit linked to the hospital admission, including units without a matching diagnosis code. It also cross-checks all available actualhospitalmortality records in apachePatientResult at the admission level. The script accepts only explicit Alive or Expired status. It never substitutes ICU discharge status, disposition text, predicted mortality or another admission's outcome.

The discharge_linkage.csv report partitions admissions by whether hospital discharge status was recorded. It summarizes other ICU records and APACHE evidence, including conflicting observations. APACHE rows may draw on the same underlying administrative data, so agreement is an internal consistency check.

## Laboratory timing

The primary analysis groups results by labresultoffset at collection and uses the within-window median. Windows measured from ICU admission are [0, 1440), [1440, 2880) and [2880, 4320] minutes. Exact duplicates by ICU unit, marker, collection time and result are counted once. Each time-specific comparison requires continued ICU stay and all four MELD-Na components and white blood cells in the current window. The history model additionally requires the same five analytes in the prior window.

At each landmark, a separate sensitivity calculation retains only rows with a nonmissing labresultrevisedoffset no later than the prediction cutoff and recomputes the window medians. At hour 48 or 72 this cutoff applies to both windows, including any previous values revised before the prediction time. The revision timestamp need not be the time of first result availability. Losing a record under this rule does not prove that an earlier result was unavailable. No clinical outcome is replaced, no performance estimate is claimed and no patient-level files are created. Retain the aggregate reports locally until the applicable small-cell disclosure review.


The laboratory_audit.csv report counts missing revision offsets and offsets that precede collection before deduplication. The revision_timing.csv report compares eligibility, outcomes and medians after the revision-time restriction. The primary collection windows remain unchanged.

## Joint diagnosis and laboratory timing

The separate combined_timing.csv stress test also requires at least one exact qualifying ICD-coded diagnosis record on the selected ICU stay with diagnosisoffset less than or equal to the landmark in minutes. It keeps the earliest qualifying recorded offset for each selected ICU stay. No diagnosis is transferred from another ICU unit or hospital admission. Missing recorded times do not qualify. This tests timing of coding within the independently selected population. It cannot establish when clinicians first knew the HCC diagnosis. Current laboratory collection windows and previous-window requirements are unchanged. Subsequent revisions after the landmark are excluded. The retained_n, known_retained and deaths_retained columns are stay counts. The median_changed column counts retained stays with at least one required median differing from its original collection-only value, using an absolute and relative tolerance of 1e-10. It does not count excluded stays as changed values.
