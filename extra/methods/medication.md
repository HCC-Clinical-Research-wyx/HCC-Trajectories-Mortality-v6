# Exploratory medication screening

Run `python -B medication.py` after the strict-cohort laboratory step. The source tables are eMAR and prescriptions in [MIMIC-IV v2.2](https://physionet.org/content/mimiciv/2.2/). The script verifies 26,850,359 eMAR and 15,416,708 prescription rows. We matched both patient and admission identifiers, kept the index admission only and checked eMAR chart time or prescription start time against the inpatient interval. Early records occur no later than 72 hours after admission. The exploratory panel covers generic names and selected brand names informed by the [ASCO guideline update](https://pubmed.ncbi.nlm.nih.gov/38502889/). It cannot establish treatment history or historical guideline adherence.

The panel comprises sorafenib, lenvatinib, regorafenib, cabozantinib, ramucirumab, nivolumab, pembrolizumab, ipilimumab, atezolizumab, bevacizumab, durvalumab and tremelimumab. Some agents have uses unrelated to HCC or may have been unavailable during parts of the study. The case-insensitive name patterns in `medication.py` require a match bounded by nonletters or the start or end of the field. We did not classify treatment indications or routes. Incomplete eMAR capture, selection of agents and undocumented outpatient therapy prevent estimation of true systemic treatment prevalence.

## Patient indicators

| Flag | Evidence in the index stay |
|---|---|
| `emar_observed`, `emar72_observed` | Any eMAR record, regardless of drug or status |
| `drug_mention` | Listed agent in the eMAR medication field, regardless of status |
| `drug_admin`, `drug_admin72` | Listed agent in eMAR with a qualifying administration status |
| `drug_rx`, `drug_rx72` | Prescription for a listed agent |

Flags containing `72` use the early window. A qualifying eMAR status, after trimming whitespace and converting to lowercase, is one of `administered`, `administered in other location`, `started`, `infusion start` or `infusion started`. An order alone never qualifies as administration. Only `drug_admin72` enters the combined broad exclusion. It leaves the primary local-procedure indicator unchanged and cannot confirm systemic HCC therapy.

## Denominators and output

The medication-only summary uses all index admissions and a length-of-stay subset with discharge strictly after hour 72. The combined runner also checks recorded inpatient death when constructing its landmark population. `screening_summary.csv` counts patients once per indicator and masks nonzero counts below ten. `source_checks.csv` counts rows at source and after inpatient linkage. Keep these summaries and the linked flags in `extra/private/med.csv` within the authorized workspace.
