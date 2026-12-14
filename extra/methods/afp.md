# AFP availability and cohort verification

Run `python -B afp.py` after preparing the rebuilt strict laboratory table. The script reads the original MIMIC-IV source release and caches selected event flags locally in the restricted output directory. The cache name incorporates the laboratory source member CRC and a digest of the small rebuilt cohort file. Use a fresh private directory if the result classification rules change.

## Cohort

The script identifies strict HCC admissions using ICD-9 code 155.0 or ICD-10 code C22.0 in any diagnosis position. It matches admissions on both patient and admission identifiers, orders qualifying admissions by actual admission time and selects the earliest for each patient. It stops if the earliest time is tied or the selected records disagree with the rebuilt cohort on either identifier, admission or discharge time, diagnosis code or coding system. For each landmark, discharge and any documented in-hospital death must occur strictly after that time. The 72-hour risk set must be contained in the 48-hour set, which must be contained in the 24-hour set.

## Assay and timing

The laboratory dictionary check searches for AFP and spelling variants of fetoprotein. The target assay is blood alpha-fetoprotein (item 50864). Maternal screening, AFP MoM, amniotic fluid and other body fluid assays are excluded. When building the cache, the script checks the release total of 118,171,367 laboratory rows, verifies the assay identifier in candidate rows and retains linkage fields, timestamps and result classifications for cohort members. The cache omits concentrations and free text.

The primary link requires both identifiers. The chart time must fall between admission and discharge, inclusive. Early results must also fall within 72 hours of admission. The three windows cover [0,24), [24,48) and [48,72] hours. Distinct patients contribute at most once per window. The repeated-measurement criterion requires at least two distinct windows. The whole-stay column includes results after 72 hours. The separate storage-time check requires that a qualifying early result also have a recorded storage time by the earlier of discharge and hour 72. A sensitivity analysis adds rows without an admission identifier only when the patient matches and the chart time falls within the index stay. Rows linked to other admissions remain excluded.

## Definitions

- **Numeric** requires a nonnegative finite numeric field after excluding indications of cancellation, sample rejection or an invalid result. Placeholder strings alone do not qualify.
- **Numeric or reported limit** adds a numerical result or bounded value in the structured text field or a leading numerical bound in the laboratory comment. A bound contributes only to availability. The script assigns it no concentration.
- **All rows upper bound** includes every record meeting the linkage and timing criteria, including cancellations and unresolved entries. This gives the largest possible coverage under each linkage rule, even if every ambiguous entry were counted.

Coverage denominators remain the full index cohort or the 72-hour inpatient cohort throughout. A patient who has already left the hospital cannot contribute a later inpatient result. An absent observation flag means that no qualifying measurement was recorded during the observable period. No AFP values were imputed, and no missing concentration was set to zero. Private fields `afp0`, `afp1` and `afp2` refer to numeric observations with both keys present. The private `afp_any` flag uses the broader numerical-or-bounded definition with both keys in the first 72 hours.

## Interpretation

Use `afp_coverage.csv` to compare `any_0_72` with `at_least_two_windows` for the 72-hour inpatient population. Only the numeric, two-key definition measures repeat availability under the same window criterion as the other biomarkers. Repeated draws within one window provide a single observation for this purpose. Comparing the broader definitions shows how much linkage choices and ambiguous records could affect apparent eligibility. The audit assesses feasibility and does not fit an AFP trajectory model.
