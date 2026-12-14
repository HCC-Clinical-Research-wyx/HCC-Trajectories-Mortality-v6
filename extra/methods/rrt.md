# Renal replacement therapy ascertainment

## Population and linkage

The analysis covers one index admission per patient in the rebuilt strict hepatocellular carcinoma (HCC) cohort. Matching requires agreement on both subject and admission identifiers and the index admission and discharge timestamps. The script verifies dictionary entries and the complete row counts of seven MIMIC-IV v2.2 source tables. Events from other admissions do not contribute. An absence of qualifying records indicates no documented treatment by these rules. Events at other hospitals and preadmission dialysis schedules are unavailable.

## Primary definition

A hospital procedure code or evidence of delivered ICU treatment qualified. Duplicate signals count once per admission.

- The hospital source is procedures_icd. ICD-9-CM procedure codes are 39.95 and 54.98. ICD-10-PCS codes are 5A1D00Z, 5A1D60Z, 5A1D70Z, 5A1D80Z, 5A1D90Z and 3E1M39Z. An ICD procedure must fall between the admission and discharge calendar dates, inclusive.
- The ICU source is procedureevents. Eligible item IDs are 225441, 225802, 225803, 225805 and 225809, covering hemodialysis, continuous therapy and peritoneal dialysis. The recorded value must be positive, end time must exceed start time, and the start time must fall within the admission. Accepted statuses after case and whitespace normalization are FinishedRunning, Stopped, Changed and Paused. Canceled, rewritten and unknown statuses, isolated slow continuous ultrafiltration (SCUF), dialysis access procedures and filter changes alone do not qualify.
- The primary early indicator counts an eligible procedure starting through 72 hours, inclusive, or an ICD procedure on a date before the 72-hour boundary date. Date-only records cannot establish the hour. A separate inclusive-date sensitivity analysis also counts procedures coded on the boundary date. The stricter definition may miss some procedures that occurred before the cutoff. The inclusive definition may count procedures performed after it.

## Expanded sensitivity definition

The expanded definition retains the strict primary indicator and adds selected markers of delivered treatment from the [MIT-LCP RRT concept](https://github.com/MIT-LCP/mimic-code/blob/main/mimic-iv/concepts/treatment/rrt.sql). This adaptation emphasizes delivered treatment. Its thresholds and concordance rules differ from the broader dialysis-present field.

- Additional chart evidence requires a positive numeric hemodialysis output (226499), peritoneal dialysis input or output (225806, 225807), dialysate rate (224154), or replacement rate (224153, 228005, 228006). The chart time must lie within the admission.
- Blood flow (224144), hourly fluid removal (224191) or ultrafiltrate output (226457) qualifies only when positive and accompanied at the same ICU stay and chart time by a continuous hemofiltration or hemodialysis mode (227290, CVVH, CVVHD or CVVHDF). A mode entry alone, a removal goal, an unachieved removal volume, catheter status, or circuit documentation alone does not qualify.
- Inputevents adds CRRT-specific potassium chloride or calcium gluconate (227536, 227525) with positive administered amount, positive duration and the accepted statuses above. The infusion must start during admission. This is a treatment proxy and is confined to the sensitivity definition.
- The expanded indicators exclude supplemental signals coinciding with a charted SCUF mode or falling in a documented active SCUF interval (225955) during the same ICU stay. The early indicator uses chart or start times through 72 hours inclusive. No date-only boundary-day codes are added by this extension.

## Output interpretation

The denominators in rrt_summary.csv identify the full cohort, inpatients alive at the three landmarks and the two renal-relevant trajectory samples. Every 72-hour column refers to the first 72 hours of the index admission, including in the rows defining earlier landmark subsets. Those columns are descriptive for earlier subsets and must not be used to predict outcomes at 24 or 48 hours.

| Column prefix | Patient-level definition |
| --- | --- |
| rrt_any | Primary evidence at any point during admission |
| rrt72 | Primary evidence through hour 72 with the strict ICD date rule |
| rrt72_possible | Primary evidence including the ICD boundary date |
| rrt72_extended | Strict 72-hour indicator with additional ICU treatment evidence |
| rrt_any_extended | Primary evidence at any point during admission with additional ICU treatment evidence |

The source counts in rrt_sources.csv overlap. The suffix any denotes the whole stay. The prefixes icd and pe identify hospital procedure coding and ICU procedure records. These indicators cannot reconstruct all dialysis sessions in the prior week, quantify complete treatment duration, or establish treatment before each creatinine draw. They support sensitivity analyses and descriptive reporting only. Whole-stay flags include future information and must not be used as landmark predictors.

## Reproduction

Run `python -B rrt.py` after the strict-cohort laboratory step. The script streams nested compressed tables, checks logical CSV counts including multiline records and stores aggregate outputs under `extra/summary/rrt/`. The renal trajectory denominators require survival in hospital through hour 72 and at least two observed windows of the corresponding marker. No class labels are used. The intermediate `rrt_primary.csv` and expanded `rrt.csv` under `extra/private/` contain restricted identifiers for local linkage. Keep these files and the unmasked summaries in the authorized environment.

Source schemas and sizes were checked against [MIMIC-IV v2.2](https://physionet.org/content/mimiciv/2.2/) and the [release validation script](https://github.com/MIT-LCP/mimic-code/blob/5dc6117100ce2a4e42d8a6c9c05ca0a8f295c399/mimic-iv/buildmimic/postgres/validate.sql).
