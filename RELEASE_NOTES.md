# Public edition 6 · disclosure and verification

This package contains the analysis implementation for the HCC manuscript. It is a retrospective reconstruction. The primary workflow uses only the source databases available to the researcher. The [manuscript map](MANUSCRIPT_MAP.md) relates analytical files to paper tables, figures and supplementary sections.

## What changed

The public edition removes unnecessary clinical numbers from the text of the repository. It does not pool, round, suppress or alter observations in the analysis. The restricted results still report the original level of detail needed for verification.

| Area | How the result is checked without embedding it in the release |
| --- | --- |
| Landmark attrition | Reconcile admission dispositions with the risk set. Compare the cohort, laboratory, model and flow modules by landmark. |
| Precision of death timing | Separate timestamps from death dates. Check the interval categories against independent landmark classifications, including the midnight convention. |
| Clinical exposures | Validate matched admission keys, mutually consistent treatment flags, laboratory result categories and agreement between Python and R denominators. |
| Unknown outcomes and readmissions | Derive inpatient outcomes and eligibility from local tables, compare separate implementations and enumerate one stay per patient. Keep unknown outcomes separate. |
| Transfer models | Compare scored stays, individuals and observed outcomes against the independently generated feasibility table. Author verification can also compare individual probabilities inside the protected workspace. |
| Multiple imputation | Cross-check the imputation risk set and event count against independently computed landmark flow. Check model convergence, sample alignment and pooled variances. |
| Model selection | Keep the published model specifications, thresholds, optimization seeds, attempted starts, assignment diagnostics and historical replay separate. The sealed search protocol and search script retain their original bytes and checksums. |

The package retains study design constants, database schema and full-table checks, technical dimensions, selected class counts, selected large cohort checks and aggregate diagnostics of computational reproducibility. A number in a formula, a time window, a model dimension or a software test is not a suppressed patient result. The synthetic input in `eicu/test_fixture.py` and the toy examples in `check_synthetic.py` were generated for code testing. Their identifiers, dates and outcomes have no connection to study participants.

## Verification levels

1. **Unpack and inspect.** Run `python -B reproduce.py --check-release`. This verifies the manifest and refuses extra files outside the root `.git` directory. Use `--check-code` if checking only the listed file hashes. These commands test file integrity, not privacy, identity or historical provenance. Obtain the release from a trusted source.
2. **Exercise the implementation without clinical data.** Run `python -B check_synthetic.py` in a clean directory. This tests the Python definitions with artificial inputs and temporary files. Expected negative checks include deliberate disagreements between artificial archives. The tests do not fit the statistical models.
3. **Reproduce the analysis offline.** Use the [full command](README.md#run-all-stages) with locally authorized MIMIC-IV and eICU-CRD releases. Review `results/checks/workflow_checks.csv` locally. These are consistency checks, not a comparison with a private reference run.
4. **Optional author audit.** Supply `--archive` only for a trusted historical study ZIP. Compare the stored classifications, coefficients and tables by key. The private archive, its derived data and the files it produces are excluded. Archive agreement and agreement across optimization choices are distinct.

The paired change-score models, survival and restricted mean survival analyses, posterior class sampling, resampling, shrinkage, imputation, treatment sensitivity analyses and plotting routines remain available. Statistical uncertainty remains. A newly fitted mixture or bootstrap estimate can differ across versions or platforms. Use the same software releases when comparing numerical results.

## Handling data and outputs

Access is governed by the [MIMIC-IV v2.2 agreement](https://physionet.org/content/mimiciv/view-dua/2.2/) and the [eICU-CRD v2.0 agreement](https://physionet.org/content/eicu-crd/view-dua/2.0/). Each researcher must have appropriate access. No clinical downloads, login tokens or remote data transfers are needed to run the local analyses.

- Pass a separate, protected `--work` directory. Use the root runner, which sets the module environment and runs the locked search in the private workspace. The root runner and standalone data-extraction entry points reject destinations inside the source tree. Do not start worker scripts in the code tree.
- Keep all raw and derived tables, clinical counts, fitted objects, subject keys, diagnostic outputs, plots, temporary files and logs outside version control. Review any figures or summaries separately for disclosure risk before distribution.
- The default Git ignore rules allow only named release files. They do not guard against deliberate force-adds, secrets embedded in tracked code, past revisions or public CI logs. Never commit private inputs or outputs, even temporarily.
- The distribution excludes prior Git history. Publish the independent snapshot in a new repository. Changing the visibility of a pre-existing private repository would also expose that repository's earlier revisions.

