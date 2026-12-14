# Rebuilding the HCC cohorts and mortality endpoints

This is a reconstructed implementation for the hospital module of [MIMIC-IV v2.2](https://physionet.org/content/mimiciv/2.2/). It starts from the raw admissions, patients, diagnoses and diagnosis dictionary tables. The original study archive is used only for the final checks. The reconstructed rules reproduce the archived variables in this cohort. Other rules could agree on these observations while differing for codes or combinations that did not occur.

## Run

From the release root, use Python 3.10+ and an authorized copy of the MIMIC-IV v2.2 ZIP with the original compressed files under `mimic-iv-2.2/hosp/`. This command builds the cohort followed by the laboratory measurements.

    python -B run.py --work "PRIVATE_WORK_DIRECTORY" --mimic "PATH_TO_MIMIC_ZIP" --stage extract --refresh

To run only the cohort component, set `MIMIC_ZIP` to the source ZIP path. Supply two distinct, protected output locations outside the code folder.

    python -B cohort/restore_cohort.py --private-dir "PRIVATE_WORK_DIRECTORY/cohort" --summary-dir "PRIVATE_WORK_DIRECTORY/audit/cohort" --no-verify

The independent run checks the [v2.2 source table sizes](https://github.com/MIT-LCP/mimic-code/blob/5dc6117100ce2a4e42d8a6c9c05ca0a8f295c399/mimic-iv/buildmimic/postgres/validate.sql), schema, cohort selection and time ordering. An author with a trusted comparison ZIP may set `HCC_ZIP` and omit `--no-verify` in the second command. Keep audit runs separate to avoid mixing files from different runs.

## Admission selection

We used all diagnosis positions, with ICD codes stripped of dots and surrounding spaces. Strict HCC requires ICD-9-CM 155.0 or ICD-10-CM C22.0. The broader definition accepts ICD-9-CM 155.0 or 155.2 or any ICD-10-CM C22 code except C22.1. For each definition independently, the first qualifying admission was chosen by hospital admission timestamp, breaking ties by ascending numeric admission ID. Within an admission, the representative diagnosis gives priority to the strict definition and then the lowest diagnosis sequence number. Age equals anchor age plus admission year minus anchor year.

Select each definition independently. A patient may have different index admissions in the two definitions. Use `strict_hcc` and `primary_liver_cancer` for analytic membership. The flags `has_strict` and `has_broad` refer to the admission before selection. Do not add the two cohort sizes to obtain the number of unique admissions.

## Reconstructed clinical indicators

We used prefix matching across all diagnoses of the index hospitalization after normalizing each code. This approach may incorporate discharge coding that was unavailable at the landmark.

| Archived field | ICD-9-CM prefixes | ICD-10-CM prefixes |
|---|---|---|
| cirrhosis | 5712, 5715, 5716 | K703, K74 |
| viral_hepatitis | 070 | B16, B17, B18, B19 |
| alcohol_liver | 5710, 5711, 5712, 5713 | K70 |
| diabetes | 250 | E08, E09, E10, E11, E13 |
| chronic_kidney | 585 | N18 |
| metastatic_cancer | 196, 197, 198, 199 | C77, C78, C79 |

These indicators reflect historical coding choices and may have different specificity across ICD versions. K74 includes fibrosis, and ICD-9-CM 199 includes malignancies of unspecified site. The indicator labeled metastatic cancer is therefore an imperfect proxy for disease extent. Exact numerical replication cannot establish clinical validity or the original intent of a coding rule.

## Death and landmark timing

In-hospital death uses the hospital discharge disposition flag `hospital_expire_flag`. Its agreement with a recorded inpatient death timestamp is checked. The all-cause death indicators use an inclusive calendar-day difference of 0 through 30, 90 or 365 between admission and the recorded date of death. A missing date contributes a zero indicator, following the archived ascertainment convention. This convention cannot detect unrecorded deaths.

Patients remain eligible for inpatient reassessment if discharge and any recorded inpatient death occur strictly after the landmark. For discharged patients with only a death date, the date spans midnight through the next midnight, exclusive of the latter. If a landmark falls inside that interval, death timing is labeled ambiguous and retained as a separate count. The 24-hour audit also assigns the earliest possible time to each date-only death to reproduce the original convention. The precision report separates exact timestamps, dates known to precede the cutoff and dates that overlap it.

For inpatients at hour 72, restricted time alive runs from hour 72 to day 90 after admission, a maximum of 87 days. We use the exact inpatient death timestamp if available. For a death date alone, the three versions use the start of that day, noon and the final second of that day. Times are capped at day 90 and the archived 90-day indicator is held fixed. These timing conventions address uncertain date precision. They do not address incomplete event ascertainment.

## Files and checks

Keep both patient-level files inside the authorized environment. Exclude them from all shared deliverables.

- `cohort_hcc_dynamic.csv.gz` contains the 40 reconstructed fields in the original union-row order.
- `landmark_flags.csv.gz` contains the two linkage keys, cohort and death indicators, elapsed hours, death-time bounds, status and eligibility at each landmark, and restricted survival times. An empty upper or lower bound indicates no known death time. Date-only upper bounds are exclusive. Exact timestamps have identical bounds.

The main runner writes the following tables to `audit/cohort/` in the private work area. Agreement files require the optional author audit.

- `cohort_counts.csv` and `landmark_counts.csv` summarize both definitions without using laboratory availability.
- `field_agreement.csv` compares keys, order and every raw string representation across the 40 cohort columns and the 23 non-laboratory fields in both analysis feature tables. Verification fails on any discrepancy.
- `time_agreement.csv` compares the 24-hour early-death count and all 12 unadjusted restricted mean survival time differences with the original reports. This last check holds archived trajectory labels fixed. Laboratory extraction and class fitting are separate procedures.
