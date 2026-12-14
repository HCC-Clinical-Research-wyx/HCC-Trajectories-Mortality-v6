# Liver procedure proxies in MIMIC-IV v2.2

## Scope and reproducibility

Run `python -B liver.py` after rebuilding the strict cohort. The script streams the credentialed [MIMIC-IV v2.2 archive](https://physionet.org/content/mimiciv/2.2/). The standard Python library is sufficient. The script verifies [release-specific table sizes](https://github.com/MIT-LCP/mimic-code/blob/5dc6117100ce2a4e42d8a6c9c05ca0a8f295c399/mimic-iv/buildmimic/postgres/validate.sql), ICD code titles, HCPCS code availability, uniqueness of the index admission per patient and agreement of admission and discharge times. No drug administration data enter this module.

Each flag denotes at least one qualifying code or code pair in a patient's index admission. We linked both patient and hospitalization keys. We retained procedure dates from admission through discharge, inclusive. The 72-hour risk set requires patients to be alive and in hospital at that time.

| Field suffix | Timing rule |
|---|---|
| `72` | Procedure date strictly before the calendar date containing admission plus 72 hours |
| `72_possible` | Same rule, also counting procedures on the landmark date |
| `_any` | Entire admission, for descriptive use only |

Hospital billing dates have day precision. The strict rule can miss procedures early on the landmark day. The inclusive rule can include procedures performed after 72 hours. Admission and discharge dates cannot resolve time within a day. These retrospective timing rules do not establish when an ICD code became available for bedside prediction.

## Primary and separate procedure indicators

We matched the ICD version and code with punctuation removed. Ranges below represent exact code families in the local procedure dictionary. Square brackets denote one character from the enclosed alternatives.

| Flag prefix | ICD-9-CM | ICD-10-PCS |
|---|---|---|
| `resection` | 50.22 or 50.3 | `0FB[012][034]ZZ` or `0FT[12][04]ZZ` |
| `ablation` | 50.23 to 50.26 | `0F5[012][034]ZZ` |
| `transplant` | 50.51 or 50.59 | `0FY00Z[012]` |

The primary flag `liver` combines non-diagnostic liver excision or lobar resection with ablation or coded tissue destruction. The latter cannot distinguish all techniques or indications. We excluded diagnostic biopsy, total hepatectomy, transplantation and nonspecific ICD-9-CM 50.29 from this definition. [CMS distinguishes ablation from other destruction](https://www.cms.gov/Regulations-and-Guidance/Guidance/Transmittals/downloads/R990CP.pdf#page=96). The procedure audit screens separately for 50.29 and liver electroporation procedures with PCS qualifier F (`0F5[012][034]ZF`). Transplantation has a separate indicator.

## Exploratory arterial procedure screens

The `tace` flag requires **both** occlusion or embolization and chemotherapy codes on the same calendar day in the same admission. ICD-9-CM 38.80 or 38.86 must accompany 99.25. ICD-10-PCS percutaneous hepatic artery occlusion `04L33[CDZ]Z` must accompany arterial antineoplastic administration `3E05305`. HCPCS 37204, 37243 or 75894 can supply the embolization component and 96420, 96422, 96423 or 96425 the arterial chemotherapy component. The same-day constraint tightens the pairing window compared with an [earlier claims-based HCC study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4046942/).

The `arterial_chemo` flag includes the above pairs and a broader, less specific screen. Following the [inpatient analysis by Nathan et al.](https://doi.org/10.1002/cncr.26501), the additional ICD-9-CM screen pairs 99.25 with 38.91, 88.40 or 88.47. Our exploratory PCS analogue pairs 3E05305 with contrast fluoroscopy of the hepatic artery or abdominal arteries, using `B412` or `B41B` followed by a contrast character of 0, 1 or Y and a suffix of 10 or ZZ. The broader screen does not require embolization.

Neither screen confirms TACE. Codes may cover different anatomical sites, non-tumor procedures, or unrelated care on the same day. Incomplete billing data may also omit one component of a qualifying pair, so the screens cannot establish TACE prevalence. These proxies do not identify BCLC or TNM stage, treatment intent, prior therapy, or supportive care. An absent code only indicates absent qualifying documentation. Early procedures may themselves reflect illness severity or treatment selection. Analyses using these flags remain exploratory sensitivity checks.

## Outputs

- `procedure_summary.csv` reports patients with qualifying records in each population and time window. Categories can overlap.
- `procedure_audit.csv` reports coverage and exclusions. Both tables display nonzero counts below 10 as `<10`.
- `extra/private/liver.csv` contains restricted linkage keys and binary indicators. Keep this file in the authorized local environment and exclude it from any distributable package.
