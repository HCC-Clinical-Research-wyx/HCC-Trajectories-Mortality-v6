# Reconstruction of inpatient HCC cohort extraction and latent class models

This code was written retrospectively using the study manuscript and archived results. The original trajectory source scripts, random seeds and optimization sequence were unavailable. The primary derivation and independent fitting workflow can run from an authorized MIMIC-IV v2.2 release without the original study archive.

## Main workflow

Use Python 3.10+ (standard library), R and lcmm with its dependencies. Testing used Python 3.12, R 4.6.1, lcmm 2.2.2 and marqLevAlg 2.0.8 on Windows. Supply --rscript if Rscript is unavailable on PATH. To install the R dependency in R, use install.packages("lcmm", repos="https://cloud.r-project.org"). A separate library can be selected via LCMM_R_LIB. The local runner does not contact external services.

Unzip this code into its own folder. In a terminal opened in the folder containing run.py, run the following, replacing the example paths with local authorized paths. The work area must be outside the code tree.

    python -B run.py --work D:/HCC_private --mimic D:/mimic-iv-2.2.zip --jobs 2

This rebuilds both cohorts, laboratory measurements, features, complete-case flags and primary trajectory fits. It then estimates adjusted associations from reconstructed classes. The input ZIP must preserve the original mimic-iv-2.2/ directory with compressed CSV files under hosp/ and icu/. Different releases may trigger population and schema checks. Use one worker on a low-memory machine.

| Stage | What it does |
| --- | --- |
| core (default) | Run extract followed by models. |
| extract | Rebuild cohorts and laboratory tables. Add --refresh to force a new scan of labevents. |
| models | Use the rebuilt strict table, fit the primary candidates, save private RDS files and estimate class associations. |
| associations | Re-evaluate the clinical models from existing independent RDS objects. |
| secondary | Refit 18 sensitivity models using rebuilt cohort and laboratory summaries. |
| clinical | Scan additional tables for AFP, RRT and liver treatment proxies. Requires a rebuilt strict table. |
| all | Core, secondary and clinical workflows. With --verify also check eICU exports. |
| eicu-check | Check archived eICU exports. This mode requires the private results archive. |

For example, after the default run

    python -B run.py --work D:/HCC_private --stage secondary
    python -B run.py --work D:/HCC_private --mimic D:/mimic-iv-2.2.zip --stage clinical

Authors with a trusted copy of the historical study archive can also run

    python -B run.py --work D:/HCC_check --stage all --mimic D:/mimic-iv-2.2.zip --archive "D:/private/trusted_study_archive.zip" --verify --jobs 2

This checks the rebuilt tables against reference exports and runs a separate replay from stored final optimization starts. Do not redistribute private input files. Only load locally trusted fitted objects. The default independent workflow does not use the historical archive. The top-level runner forces rebuilt model inputs and uses new deterministic seeds for each marker and class count.

## Modules and documentation

- [Cohort](cohort/README.md) documents the strict and broad first qualifying admissions, comorbidity prefixes, dates and endpoints. Different coding rules could agree on this cohort.
- [Laboratory analysis](lab/METHODS.md) documents the laboratory item IDs, eight markers, filters, windows, MELD-Na approximation and feature checks. The top-level runner places summaries in audit/cohort and audit/lab within the work area.
- [Trajectory models](lcmm/README.md) explains hlme, class ordering, fit diagnostics, posterior probabilities and the separate final-step replay. New unselected model diagnostics cannot be attributed to discarded historical fits.
- [Sensitivity models](multistart/README.md) documents alternative cohort and measurement definitions. The ICD-10-only results are sensitive to initialization.
- [Clinical extensions](extra/README.md) describes source linkage for AFP, dialysis and treatment proxies. The distribution omits historical reference CSVs.
- [Exploratory eICU](eicu/METHODS.md) describes the raw extraction adapter, artificial fixture and checks on eICU exports. The full eICU extraction uses the separate full_source.py workflow.

## Scope of the evidence

The independent-start reconstruction agreed with the historical analysis on seven selected class counts and 3,509 patient–marker modal classifications. This is a computational check using the same observations. For each selected solution, rebuild_associations.R uses the ordered modal class, an eight-variable adjusted logistic regression, a joint likelihood-ratio test, and Benjamini–Hochberg adjustment across seven tests. Individual intervals use 1.96 standard errors. They correspond to the original clinical model before first-window adjustment and posterior sampling.

The scope is extraction, feature creation, trajectory fitting and a downstream clinical association check. The full workflow in reproduce.py adds multiple imputation, prediction, survival, and figures. The historical code was not recovered.

## Privacy and data access

Private files include data caches, individual measurements, predictions, fitted objects and posterior matrices. Do not share the generated work area. Review all summaries before release and apply applicable disclosure requirements. Use a new work area per version. Reuse can replace outputs and leave reports from earlier stages in place.

Data access is governed by [MIMIC-IV v2.2](https://physionet.org/content/mimiciv/2.2/) and [eICU-CRD](https://physionet.org/content/eicu-crd/2.0/). See the [hlme reference](https://cecileproust-lima.github.io/lcmm/reference/hlme.html) for the fitting interface.
