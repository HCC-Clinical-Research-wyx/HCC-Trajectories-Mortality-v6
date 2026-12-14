# Source reconstruction and archived-fit audit

This is a retrospective reconstruction. It is distributed as code and documentation only. All clinical inputs, fitted objects, caches, classifications and predictions must stay within authorized local storage outside the code folder. There are no cloud operations in the local runner.

## eICU full-source replication in this version

The eICU-CRD v2.0 analysis was repeated from complete source tables. A first pass uses only the release CSVs to construct subjects and windows. When a trusted local study archive is specified, the script opens that archive for keyed comparisons after generating the tables. A separate implementation cross-checks unit selection. All commands must run in an authorized environment with protected local storage. No patient records, identifiers or fitted objects are distributed here.

From the directory containing full_source.py, use Python 3.10+ and Rscript (base R). The eICU-only checks do not need lcmm.

    python -B full_source.py --source "PATH_TO_EICU_FOLDER" --work "PRIVATE_WORK_DIRECTORY"

The full-source entry point expects diagnosis.csv.gz, patient.csv.gz and lab.csv.gz directly in the source directory. The work directory must be separate from the code and source directories. In a new private workspace the default command performs source extraction, eligibility calculations and repeated-stay analyses without the prior study archive. It intentionally does not set the historical-comparison flag when no reference is supplied.

For the complete author-side verification, use

    python -B full_source.py --source "PATH_TO_EICU_FOLDER" --work "NEW_PRIVATE_WORK_DIRECTORY" --manifest --extra --archive "LOCAL_STUDY_ZIP" --mimic-table "PRIVATE_MIMIC_FEATURES"

- --manifest checks all 31 compressed data tables and LICENSE.txt against the included SHA256SUMS.txt. The manifest comparison does not authenticate the origin of the release.
- --extra checks hospital-outcome missingness against other visits and apachePatientResult.csv.gz. It also performs a second laboratory scan and joint checks of diagnosis and laboratory timing. It requires the APACHE file in addition to the three core tables.
- --archive compares the seven study tables to their historical exports. It is optional for source extraction.
- --mimic-table points to lab/analytic_strict_hcc_dynamic_features.csv.gz from the MIMIC-IV extraction stage. Together with --archive it verifies the endpoint underlying the stored eICU predictions. Without these inputs, no historical prediction comparison is attempted.
- --rscript specifies the Rscript executable when it is not on PATH. The RSCRIPT environment variable is also supported.

Read eicu_workflow_status.csv at the end of a successful run. A 1 under completed denotes completion of the requested checks. A 1 under upstream_verified denotes agreement between the full release and the seven study exports. Use the flags for the remaining checks separately. Full-release audit outputs appear under eicu_v2/from_source. Exclude the private directory and all sensitive data when sharing results.

### Endpoint and scope

Choose the first qualifying ICU stay within each hospital admission, then account for repeated admissions per person separately. Preserve hospital discharge status as unknown when missing. The independent implementation checks the observed stays at each landmark, the selected people and the known and missing outcomes. The hospital mortality transfer exercise cannot validate mortality by day 90. Clinical event counts are calculated locally and kept in the restricted work area.

See the [case definition](eicu/COHORT_CHECKS.md), [timing analysis](eicu/TIMING_CHECKS.md), [source adapter](eicu/METHODS.md) and [transfer models](full/eicu_transfer.R). Use [reproduce.py](reproduce.py) for the full paper.

## Run from the extracted code folder

Python 3.10 or later and R with lcmm are required for the full local analysis. The tested R versions were R 4.6.1, lcmm 2.2.2 and marqLevAlg 2.0.8. Set LCMM_R_LIB to a nonstandard package library or set RSCRIPT to the executable as needed. See [core documentation](README_CORE.md) for setup and the separate primary analysis. Use a fresh private workspace for each complete run. Changing the paths below to local paths does not require editing the scripts.

    python -B run.py --work D:/HCC_private --mimic D:/mimic-iv-2.2.zip --stage extract
    python -B run.py --work D:/HCC_private --stage secondary --jobs 2

The first command needs the MIMIC-IV 2.2 release. The second requires the resulting feature and window tables. To run the primary models as well, use --stage core in place of extract. The secondary stage runs the initial 18 fits and 180 additional starts in up to three concurrent jobs. Each step is seeded. No historical class label or outcome informs optimization. The additional search targeted three cases already known to differ from the historical fits. Its search protocol and scripts are copied into the private work area, so worker files and fitted objects are never written into this code tree.

For authors who have the original private archive, use the same work area and add verification to the fitting step. This recomputes the fits.

    python -B run.py --work D:/HCC_private --stage secondary --jobs 2 --verify --archive "D:/private/trusted_study_archive.zip"

Read the tables in evaluation/ in the following order.

1. **baseline_screen** is the first independent reconstruction. It used eight random starts per specification, ranking preliminary likelihoods before final optimization. It recovered 15 of 18 historical solutions.
2. **locked_update** retains the 15 other fits. For INR, platelets and WBC in the ICD-10 subset, it uses the minimum BIC among converged eligible solutions from the [60-start search](multistart/protocol.md). This step reproduces 16 of the 18 historical solutions. The single qualifying WBC solution was not repeated. Its estimates are diagnostic only.
3. **historical_match** in verification mode uses the first matching independent start to reconstruct the old solution after the ranking has been frozen. Reported recovery is 18 of 18 solutions, 14 historically eligible fits and 24 reproduced clinical contrasts. Matching is retrospective. It does not demonstrate independent preference for all those solutions. The assignment count of 7,414 spans repeated patients and scenarios. See the [optimization audit](multistart/README.md). The 18 fits do not include inverse-probability weighting, which reuses primary classes.
4. Without --verify the third label is **posthoc_replay**. Starts 01, 01 and 03 for INR, platelets and WBC were recorded after the historical comparison. This allows replay without the private archive, but cannot verify an archive match. Cross-platform differences in optimization are possible.

sensitivity_fits.csv contains per-marker eligibility and likelihood tests. sensitivity_class_quality.csv contains class diagnostics. sensitivity_effects.csv gives adjusted logistic odds ratios, pointwise 95% intervals and two-sided raw Wald tests for eligible fits. The eight clinical factors are age, sex, cirrhosis, viral hepatitis, alcohol-related liver disease, diabetes, chronic kidney disease and metastatic cancer. Each set of eligible contrasts within each rule is a separate BH family. These contrast-level adjustments differ from the seven global primary tests in the manuscript. Never mix contrasts across selection rules. The 24 matched historical ORs, intervals and raw and BH-adjusted P values agreed within 0.000001. Assertions detect incompatible input. No archived labels initialize the additional search.
