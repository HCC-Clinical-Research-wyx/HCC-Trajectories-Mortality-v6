# Independent check of the eICU-CRD v2.0 case definition

Run in the local credentialed environment with Python 3.10 or later. The program streams diagnosis and patient data using only the standard library. It writes aggregate checks. No patient records or identifiers should be included in a code distribution. If supplied, the original study ZIP must also remain private.

    python -B verify_cohort.py --raw "LOCAL_EICU_FOLDER" --out "PRIVATE_AUDIT_FOLDER"

To compare the selected cases to the archived diagnoses and patient table, and to audit diagnosis timing within archived complete-window subsets, add the optional argument below.

    --archive "LOCAL_STUDY_ARCHIVE.zip"

The input directory must contain diagnosis.csv.gz and patient.csv.gz. The script validates each against SHA256SUMS.txt when present. Agreement with a local manifest checks the files against the accompanying list, without establishing their provenance. Counts of 2,710,672 diagnosis rows and 200,859 patient-table rows are specific to the v2.0 analysis.

## Cohort selection

The program accepts exact ICD-9 155.0 or ICD-10 C22.0 tokens, including the undotted variants. It checks diagnosis key uniqueness, preserves the multiplicity of repeated diagnosis projections and links distinct qualifying patientunitstayid values to the patient table. Within each patienthealthsystemstayid it selects the lowest qualifying unitvisitnumber, breaking ties by numeric ICU unit key.

The independent_cohort_flow.csv report gives candidate and selected unit counts, repeat admissions by text-valued uniquepid, diagnosis timing and discharge status. It flags missing outcomes, conflicting known status across units and potential corroboration in another unit of the same admission. It also compares the code-based definition against a search for hepatocellular carcinoma, hepatocellular CA, hepatocellular cancer or hepatoma in diagnosis text. This check can miss other descriptions.

With --archive the program compares diagnosis projections as multisets and checks source fields of the retained patient records, preserving identifier strings. The archive is opened after the source cohort has been selected.

## Selection and timing sensitivity

The unit_selection_variants.csv report compares the selected unit with alternatives based on elapsed minutes since hospital admission, the latest qualifying visit and the first ICU stay for any reason. Elapsed time is calculated as minus hospitaladmitoffset. A unitvisitnumber greater than one does not guarantee that an earlier ICU record is present. The program does not infer the order of admissions within a discharge year.

The timing check defines availability as the earliest qualifying diagnosisoffset at or before the ICU landmark. It also evaluates the earliest qualifying diagnosis in any unit of the admission after aligning hospital and ICU offsets. Negative offsets count as already recorded at baseline. The recorded time cannot establish true onset or clinician knowledge.

To generate diagnosis_timing_eligibility.csv with locally rebuilt windows, pass --windows followed by the path to eicu_hcc_window_summaries.csv.gz. The full_source.py workflow supplies this argument. With --archive alone the program uses archived windows after checking cohort identity. That option cannot verify the laboratory source. Without either argument the run ends after the cohort checks.

The summary tables are primarily for local review. They include small counts. Review disclosure restrictions before sharing them outside the authorized environment.
