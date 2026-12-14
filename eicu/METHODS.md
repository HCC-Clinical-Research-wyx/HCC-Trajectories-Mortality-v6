# eICU-CRD source adapter and archive checks

## Scope

The adapter reconstructs the cohort, laboratory windows and landmark feasibility tables from authorized eICU-CRD v2.0 files. The optional archive comparison runs only after extraction from source. The demo and artificial fixtures exercise the software. They cannot establish source completeness.

For an end-to-end local run with compressed release files, start in this directory and put Rscript on PATH or set RSCRIPT.

    python -B ../full_source.py --source "FULL_EICU_DIRECTORY" --work "PRIVATE_WORK_DIRECTORY" --manifest --extra

The workflow checks the local manifest, reconstructs the tables and compares the results of independent Python and R calculations. The manifest covers 31 compressed tables and the license. Agreement checks file integrity relative to that manifest. It does not authenticate the manifest. See [cohort checks](COHORT_CHECKS.md) and [timing and missingness](TIMING_CHECKS.md). Keep the entire working directory private, including logs and aggregate summaries.

## Running the adapter

Use Python 3.10 or later with the standard library. Keep restore_eicu.py and test_fixture.py together. Point HCC_REBUILD_WORK to an authorized private local directory, with sufficient space for restricted derived extracts. For archive comparisons, set HCC_ZIP to the path of the trusted study ZIP. No network access is required by this module.

For end-to-end source verification, supply an authorized **full** release in a directory or ZIP containing one patient, one diagnosis and one lab table. Each may be CSV or CSV.GZ, with nested paths. Filenames and column names are case-insensitive. Do not mix multiple releases in one input directory.

    python -B restore_eicu.py --raw "PATH_TO_COMPLETE_RELEASE" --verify

The command compares the rebuilt extract with HCC_ZIP and returns a nonzero exit status on a substantive mismatch. A successful complete-release comparison is indicated by upstream_verified=1 in eicu_v2/from_source/run_status.csv. Never infer success from older output files after a failed command. Source counts and schema checks identify a plausible release, but cannot authenticate file provenance. Use an authorized release and verify the distributor's checksums before analysis.

Other modes are independent.

    python -B restore_eicu.py --archive-check
    python -B restore_eicu.py --raw "PATH_TO_DEMO" --demo
    python -B restore_eicu.py --test
    python -B restore_eicu.py --raw "PATH_TO_COMPLETE_RELEASE"

The last command extracts the full source without comparing it against the original study. It does not set the verification flag. Each mode writes under HCC_REBUILD_WORK/eicu_v2 in archived, demo or from_source. The synthetic test writes synthetic_checks.csv there and removes its temporary fixtures.

**Restricted outputs.** All files in a private subdirectory contain study-level identifiers or observations. Keep them under the data-use agreement. Exclude private subdirectories from public materials. The archived and from_source modes provide eicu_strict_hcc_cohort.csv.gz, eicu_hcc_core_labs_0_72h.csv.gz and eicu_hcc_window_summaries.csv.gz for downstream scripts. The diagnosis projection, chronological windows and outcome-missingness indicator are separate restricted files. Rerunning replaces these generated extracts. The feature and eligibility summaries are distinct from the downstream fixed-probability reconstruction.

## Source checks and selection algorithm

The [MIT-LCP schema inventory](https://lcp.mit.edu/eicu-schema-spy/) supplies the row counts for the full release. The demo counts were verified against the three supplied public tables. CSV readers count logical records including quoted multiline fields.

| Input | Full v2.0 rows | Demo v2.0.1 rows | Required columns |
| --- | ---: | ---: | ---: |
| patient | 200,859 | 2,520 | 29 |
| diagnosis | 2,710,672 | 24,978 | 7 |
| lab | 39,132,531 | 434,660 | 10 |

1. Parse exact diagnosis tokens 155.0 and C22.0 after normalizing case and removing decimal points. Codes referring to other liver or biliary diagnoses do not qualify. Retain the multiplicity of the archived five-column projection. Original diagnosis IDs and offsets are unavailable in that projection.
2. Link qualifying ICU units to patient records by patientunitstayid. In the reconstructed rule, select the lowest unitvisitnumber among qualifying units in each patienthealthsystemstayid. Missing visit numbers sort last. Break ties deterministically by unit ID and report their count. An ID tie-break has no chronological meaning. The archive contains only selected hospital stays. Full-source mode also accounts for qualifying units excluded during selection.
3. Preserve uniquepid as text, including leading zeroes. The [eICU patient documentation](https://eicu.mit.edu/eicutables/patient/) states that same-year hospital stays cannot reliably be ordered. Eligibility bounds take the minimum and maximum over one admission per patient. The R endpoint audit enumerates the combinations of stays across people. No stay is designated as the first hospitalization from its ID.
4. Match the original eight laboratory names after trimming and lowercasing. Use numeric labresult and labresultoffset in minutes from ICU admission. Keep offsets in [0, 4320]. Deduplicate identical ICU unit, offset, standardized name and numeric result. Preserve distinct results at tied times. Laboratory selection and windowing are historical reconstruction rules. We tested recorded diagnosis and laboratory revision offsets separately. They cannot establish the first time the clinical team knew the diagnosis or had access to the result.
5. Form windows [0, 1440), [1440, 2880) and [2880, 4320] minutes from ICU admission. The archive's first and last values reflect the input sequence within each cell. A second export orders observations by measurement time and keeps source order for exact ties. Eligibility and the reported models use medians. Sorting should preserve medians, minima, maxima and counts.
6. Recompute windows after excluding observations after either ICU or hospital discharge. Report each exclusion count independently because a single record can fall outside both limits. Check whether either the set of eligible stays or the required medians change.
7. Require unitdischargeoffset greater than the landmark in minutes. The current model requires bilirubin, INR, creatinine, sodium and white cell count in the current window. The history model additionally requires these markers in the preceding window. For historical field compatibility, hospital_mortality is an indicator of explicit expiration. A zero alone does not establish survival. The separate missingness file and feasibility summaries distinguish unknown outcomes from documented survival. The 72-hour summaries assess availability only.

## Comparing results

- table_comparisons.csv reports keyed row coverage, field counts, unmatched multiplicities, cell errors and differences in storage order. field_comparisons.csv reports observed errors, missingness mismatches and the largest numeric difference by field. Blank and observed values must agree. Text and identifier comparisons are exact. Finite numbers use an absolute tolerance of 1e-8 and no relative tolerance. Extra or missing keyed records fail the comparison even when all matched cells agree.
- Diagnosis comparisons use the multiset of ICU unit, code string, diagnosis string and priority. Stays use the ICU key. Laboratory rows use ICU unit, normalized name, minute offset and numeric result. The numeric offset and value are exact linkage keys after parsing. Windows use ICU unit, biomarker and window. Coverage and landmark rows use their criterion and marker keys. Record order is reported separately and by itself does not invalidate unordered tables. A different source order that changes archived first or last values is a substantive mismatch.
- Archive-only mode checks consistency of diagnosis, patient and laboratory inputs and recomputes windows, cohort totals, repeat coverage and landmark summaries. This mode cannot verify upstream selection. Full-source mode compares all seven tables against local reconstructions. The chronological comparison is reported separately.
- unit_selection.csv records the qualifying unit count, patient links, available stay records and full-source selection diagnostics where available. In archive mode the fields requiring discarded units are left blank. timing.csv and chronological_vs_archive.csv assess time ordering and truncation. repeated_stays_and_outcomes.csv and feasibility.csv give patient overlap, event counts and unknown outcomes. Transfer uses the ICU time origin and hospital discharge endpoint. It cannot validate the MIMIC-IV 90-day models, which use a different endpoint and time origin.

## Optional verification of a prefiltered extract

A separate mode accepts the cooperating extractor's scoped files. The [PhysioNet eICU-CRD v2.0 release](https://physionet.org/content/eicu-crd/2.0/) defines the dataset. The [MIT-LCP cloud tutorial](https://github.com/MIT-LCP/bidmc-datathon) documents a BigQuery dataset identifier. Access and current availability depend on authorization and cannot be determined by this local program. The adapter makes no network requests. It does not authenticate the files or independently verify the upstream SQL execution.

    python -B restore_eicu.py --prefiltered "PATH_TO_SUBSET" --verify

The path can be a ZIP or a folder such as HCC_REBUILD_WORK/cloud/private/eicu_subset. Include the following files as CSV or CSV.GZ. The first three retain original table columns.

| File | Contents |
| --- | --- |
| diagnosis | All qualifying diagnosis entries, including distinct raw diagnosis IDs before projection |
| patient | All qualifying ICU units before selection of one unit per hospital stay |
| lab | All laboratory records for these qualifying ICU units before local name, time and value filtering |
| source_counts | One row with patient_rows, diagnosis_rows, lab_rows, strict_diagnoses, strict_units, matched_patients and matched_labs |

The three asserted full counts must agree with the published release sizes. The four subset counts must agree with the local files. Diagnosis, ICU and laboratory row keys must be present and unique. The program checks candidate ICU linkage, reapplies stay selection and derives the laboratory and window tables locally. The archived diagnosis projection alone is insufficient for this mode. The reported source counts are external assertions. An omitted source record cannot be ruled out by matching those assertions.

Results are separate under eicu_v2/prefiltered. The upstream_verified field is always 0, even for an exact subset match. A full-source run rejects subset row counts and does not accept the supplied source_counts file in place of its own scan. If a cloud export uses a different row order, all_keyed_comparisons_passed can be 0 even when all measurements and window medians agree. In this subset mode only, prefiltered_excluding_order_sensitive_fields=1 allows discrepancies confined to the two order-sensitive window columns, first and last. The program retains the individual error counts in field_comparisons.csv and prints an explicit notice. Other discrepancies fail. Artificial tests cover an exact subset, a reordered export, a false count declaration and rejection of a subset by complete-release mode.
