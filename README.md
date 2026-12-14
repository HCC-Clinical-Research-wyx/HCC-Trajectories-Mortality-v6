# Early biomarker trajectories and mortality in hospitalized patients with HCC

**Reconstructed analysis code · public edition 6**  
This release implements the cohort, longitudinal measurements, statistical analyses, sensitivity checks, main tables and figures for the revised manuscript. It was reconstructed retrospectively from the manuscript, retained model metadata and study outputs. The original analyst's scripts were unavailable. A historical match on the same observations is a reproducibility check, not an external validation.

## Check the code without health records

From the extracted directory, run the following commands with Python 3.10 or newer. These checks are offline. They do not require R, database credentials or the original study archive.

    python -B reproduce.py --check-release
    python -B check_synthetic.py

The first command verifies the file list and SHA-256 digests. The second uses generated examples to exercise landmark exclusions, date-only death intervals, window boundaries, missing values, the score calculation, repeat admissions and eICU input formats. The tests are a software check. They cannot reproduce estimates from the study population.

## What is included

| Task | Start with |
| --- | --- |
| Locate a paper table, figure or supplementary analysis | [Manuscript map](MANUSCRIPT_MAP.md) |
| Inspect data sources and model selection | [Source modules](SOURCE_MODULES.md) and [optimization protocol](multistart/protocol.md) |
| Check exactly what is generated locally | [Disclosure and verification](RELEASE_NOTES.md) |
| Run all statistical analyses from authorized data | [Workflow](reproduce.py) and [tested environment](ENVIRONMENT.md) |

The clinical calculations have been retained. Small outcome groups, timing exceptions and rare measurements are computed inside the researcher's protected work area. The scripts compare independent derivations rather than publishing those small counts as expected values. Source schemas, full release sizes, large cohort cross-checks, code lists, analysis thresholds, time windows, seeds and model dimensions remain available.

## Full analysis with authorized data

The full workflow needs two locally authorized inputs. No private study archive is needed for the default run.

1. [MIMIC-IV v2.2](https://physionet.org/content/mimiciv/2.2/) in its original ZIP layout, including `mimic-iv-2.2/hosp/` and `mimic-iv-2.2/icu/`.
2. The full [eICU-CRD v2.0](https://physionet.org/content/eicu-crd/2.0/) directory with 31 gzipped CSVs, `LICENSE.txt` and `SHA256SUMS.txt` directly inside it. The full runner checks all manifest entries and reads diagnosis, patient, laboratory and APACHE tables.

Use a protected local machine with independent permission for both data sources. No source data, patient keys, predictions, fitted objects, run logs or private historical files are included. The analysis runs locally and does not require network services. The optional package installer downloads software only. Keep the **entire work directory** private, including caches, tables with small cells, and intermediate files. Do not publish the work directory.

### Environment

Python 3.10+ (standard library). Tested on Windows with Python 3.12.16 and R 4.6.1. R dependencies include **lcmm 2.2.2**, marqLevAlg 2.0.8, **mice 3.15.0**, survival 3.8-6, splines and standard R packages. See [tested package versions](ENVIRONMENT.md). Optimization can vary across platforms. The version of mice is enforced to reproduce the predictive mean matching algorithm. Install these packages once in an isolated library, or use an existing authorized installation.

Optional setup for PowerShell, executed in the unzipped code folder. Package installation contacts the package mirrors and never opens clinical inputs. Other platforms may require a compiler and source installation of the specified releases.

    $env:HCC_R_LIB = "D:/HCC_packages"
    Rscript --vanilla imputation/install_mice.R
    Rscript --vanilla -e "lib <- Sys.getenv('HCC_R_LIB'); .libPaths(c(lib,.libPaths())); install.packages(c('lcmm','survival'),lib=lib,repos='https://cloud.r-project.org')"

The last command uses available repository versions. Check them against the tested versions before comparing estimates. Instructions and checksums for the historical mice package are in [imputation/README.md](imputation/README.md).

### Run all stages

From the extracted folder, replace the example locations below. Choose a new private destination outside the code and source folders. If the R packages are on the default library path, omit `--r-library`. For an R installation outside PATH add `--rscript "FULL_PATH_TO_RSCRIPT"`.

    python -B reproduce.py --check-code
    python -B reproduce.py --work "D:/private/HCC_run_01" --mimic "D:/sources/mimic-iv-2.2.zip" --eicu "D:/sources/eicu-2.0" --r-library "D:/HCC_packages" --jobs 3

The first command checks the listed source hashes. Use `--check-release` for an additional check for unexpected files. The second runs the complete analysis, including the 180 additional starts, 16,000 prediction bootstrap refits, 20 imputations, 20,000 paired within-imputation resamples and 3,000 paired shrinkage resamples. Large compressed clinical tables are scanned locally. The run stops on an error. Inspect `stage_status.csv`, `software_versions.csv` and `results/checks/workflow_checks.csv`. A successful run includes two formats of each of the nine manuscript figures and two additional graphics. No part of this command submits material to a journal.

### Restart one or more stages

`--only` runs exactly the named stages in dependency order. Earlier outputs must already exist and correspond to the same inputs and methods. Rerun all affected later stages after any upstream change. Reuse the same library configuration. For example, after successful source extraction, model fitting and analysis, rebuild the final tables, figures and checks with

    python -B reproduce.py --work "D:/private/HCC_run_01" --only graphics tables validate

The stage order is `extract eicu clinical models secondary imputation prediction pool baseline transfer survival trajectories interventions graphics tables validate`. The extract and clinical stages require `--mimic`. The eicu stage requires `--eicu`. Some modules render their figures during the analysis itself, as detailed in [the manuscript map](MANUSCRIPT_MAP.md).

### Optional author verification

A trusted copy of the historical ZIP may be passed with `--archive "PATH_TO_TRUSTED_STUDY_ZIP"` during a separate full run. This activates private comparisons and an additional historical optimizer replay. Never deserialize an untrusted study archive. The independent estimation path does not initialize from stored estimates. The archive cannot be redistributed. The author comparison and the source-only workflow are distinct. To compare existing results without refitting, use `--only validate --archive "PATH_TO_TRUSTED_STUDY_ZIP"`.

## Interpreting the outputs

- [Manuscript map](MANUSCRIPT_MAP.md) identifies the table, graph and supplement files. Start with `results/manuscript/main_tables.html` locally. CSVs alongside it retain the same displays. Supporting numeric files are kept separately at higher precision.
- [Source checks and optimization history](SOURCE_MODULES.md), [cohort and LCMM](README_CORE.md), [prediction](prediction/README.md), [survival](survival/METHODS.md) and [clinical linkage](extra/README.md) describe the individual steps. `run.py` and `full_source.py` are module entry points. Use `reproduce.py` for the entire paper.
- Review `evaluation/sensitivity_fits.csv` and `evaluation/sensitivity_effects.csv` by rule. The eight-start reconstruction recovered 15 of 18 archived specifications. A locked ranking in three discrepant ICD-10 subsets recovered 16 of 18. A separate **post hoc replay** recovered the historical solutions and 24 eligible contrasts on the reference machine. Two solution preferences still differ. The locked WBC solution was observed in one of 60 attempts. Treat it as unstable. The historical replay is explicitly separated from the outcome-blind ranking. These are different analyses of the same sample.
- The selected primary class counts and all modal labels agreed in the local archive check. Some discarded candidates and posterior probabilities differed. The original bootstrap random stream was unavailable. New deterministic re-estimation produces small differences in optimism-corrected measures. Do not combine results from different runs within a table or interpret agreement as proof of uniqueness.
- The 48-hour models compare current measurements with two-window information. Conditioning on the current level makes signed change a reparameterization of prior values. The complete-case nested comparison uses likelihood ratios. The pooled D1 test addresses the two added coefficients. The paired Rubin interval addresses apparent AUC change. No vote-counting or DeLong comparison of nested models is used.
- The eICU component assesses feasibility for in-hospital mortality. It separates unknown outcomes from observed survival and checks repeat stays. The sparse dynamic subset cannot support external validation of the day-90 outcome. AFP testing frequency and availability across windows are assessed locally. Procedure and medication indicators cannot establish complete tumor stage, intent or treatment history.

**Scope.** This is analysis code. Editorial changes, references and typesetting in the Word files are separate. The release neither recovers the original source files nor promises identical random optimization and bootstrap draws on every system.
