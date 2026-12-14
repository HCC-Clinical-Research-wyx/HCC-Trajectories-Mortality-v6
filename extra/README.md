# Linking additional MIMIC-IV records to the rebuilt HCC cohort

This extension reproduces the source checks for blood AFP, renal replacement therapy (RRT), liver procedures and selected cancer medications. Run it after rebuilding the strict cohort and the laboratory feature table. It uses Python 3.10 or newer with the standard library only.

## Inputs and commands

In an authorized local environment, set the path to the [MIMIC-IV v2.2 ZIP file](https://physionet.org/content/mimiciv/2.2/) and a separate, restricted working directory. The source ZIP must retain the distributed inner paths under `mimic-iv-2.2/hosp/` and `mimic-iv-2.2/icu/`. The preceding laboratory step must have produced `lab/analytic_strict_hcc_dynamic_features.csv.gz` inside the working directory.

From the folder containing this README, run the following PowerShell commands. Replace both example paths with authorized local locations.

```powershell
$env:MIMIC_ZIP = 'D:/mimic-iv-2.2.zip'
$env:HCC_REBUILD_WORK = 'D:/HCC_rebuild_work'
python -B run_extra.py
```

The default runner executes the four source scans sequentially to limit peak memory, reconstructs the analysis populations and checks the results. The workflow does not read the original study ZIP, fitted models or trajectory assignments. It checks expected source schemas, relevant dictionary entries and full record counts. It uses the laboratory ZIP member's stored CRC and hashes only the small reconstructed strict-cohort table to identify a compatible local AFP cache. Change the cache directory or remove the prior AFP cache in the restricted workspace after changing result classification rules.

For a targeted rerun, invoke `python -B rrt.py`, `python -B afp.py`, `python -B liver.py` or `python -B medication.py`. Once all four scans have completed in the same workspace, `python -B run_extra.py --check-only` regenerates the combined denominators and checks the tables without repeating the scans. The code-only package omits historical reference CSVs. Without the separate local reference folder the script skips the optional comparison.

## Population reconstruction

Each patient contributes one strict index admission. The scripts match both patient and admission identifiers. Inpatients at each landmark have a discharge time strictly after the landmark with no prior or simultaneous recorded inpatient death. The 72-hour trajectory samples require at least two finite summaries across the three 24-hour windows among these inpatients. The RRT module reconstructs the two renal samples directly. The combined check repeats the eligibility assessment for all seven markers, so each marker has its own denominator.

| Population in `exposure_denominators.csv` | Inclusion rule |
|---|---|
| `all_admissions` | All strict index admissions |
| `inpatient_72h` | Alive and hospitalized at hour 72 |
| `meld_na` | Meets trajectory eligibility using calculated window scores |
| `bilirubin_total`, `inr`, `creatinine`, `sodium`, `wbc`, `platelet` | Meets trajectory eligibility using window medians for the indicated laboratory marker |

## Restricted files and summaries

The runner writes its outputs under `HCC_REBUILD_WORK/extra/`. The `private/` subfolder contains restricted linkage keys, clinical indicators and the AFP cache. Keep the entire working directory in the authorized environment and exclude it from code archives and public repositories. Some summaries contain unmasked counts. Even masked tables can reveal small counts by comparison with overlapping populations, totals or percentages.

| Module | Restricted files | Aggregate outputs inside `summary/` |
|---|---|---|
| [AFP](methods/afp.md) | `afp.csv` and a compressed event flag cache | `afp/` includes the assay dictionary, source record audit, cohort verification and patient coverage |
| [RRT](methods/rrt.md) | `rrt_primary.csv`, `rrt.csv` | `rrt/` includes the source counts and primary and expanded treatment flags by population |
| [Liver procedures](methods/liver.md) | `liver.csv` | `liver/` includes procedure coverage and counts by timing definition |
| [Medications](methods/medication.md) | `med.csv` | `med/` includes eMAR and prescription source checks and patient counts |

The runner always recreates `summary/exposure_denominators.csv` with 12 indicators for each of nine populations. In a restricted local copy, authors with historical summaries in `reference/` beside `run_extra.py` can also compare this table and the 11 module summaries against those files. Keep that folder out of the distribution. Use `--no-compare` to skip the historical check even if the folder exists.

When the comparison runs, `summary/aggregate_agreement.csv` reports cell counts and discrepancies for each table. Comparison ignores row order, allows an absolute tolerance of 1e-10 for unrounded percentages in the combined table and requires all other entries to agree exactly. Agreement of masked cells verifies the displayed category only. The optional comparison cannot establish that every patient-level classification agrees.

The renal union combines the inclusive-date and extended 72-hour definitions. The broad treatment screen combines early local procedures, transplantation, the exploratory arterial chemotherapy screen and recorded administration of a listed agent. These flags support sensitivity analyses. They cannot identify treatment intent or disease stage. Whole-stay evidence may occur after a landmark and must be excluded from earlier predictions.
