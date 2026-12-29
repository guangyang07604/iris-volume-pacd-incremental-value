# Data dictionary: pacd_iv_analysis_dataset.csv

One row per participant (one study eye per participant: the eye with the more advanced diagnosis, or the right eye when both eyes had the same grade; pseudophakic eyes and eyes with prior intraocular surgery or laser peripheral iridotomy were not eligible as study eyes). Row order was randomised; no direct identifiers, dates, or fellow-eye measurements are included.

| Variable | Description | Unit / coding | Source (to be confirmed by clinical team) |
|---|---|---|---|
| subject_id | Random sequential identifier (no link to clinical records) | integer | — |
| eye | Study eye laterality | OD / OS | clinical record |
| sex | Sex | male / female | clinical record |
| age_years | Age at examination | years | clinical record |
| group3 | Three-level angle-closure category | 1 = non-PACS (open angle), 2 = PACS, 3 = PAC or PACG | gonioscopy (two ophthalmologists, Scheie grading) + ISGEO criteria |
| diagnosis4 | Four-level category | 1 = non-PACS, 2 = PACS, 3 = PAC, 4 = PACG | as above |
| PACD | Primary binary outcome | 0 = non-PACS, 1 = PACS/PAC/PACG | derived |
| IV_mm3 | Iris volume of the study eye | mm^3 | CASIA2 SS-ASOCT (built-in software, with manual correction of the automated segmentation) |
| ACV_mm3 | Anterior chamber volume | mm^3 | CASIA2 |
| PD_mm | Pupil diameter used in the analysis | mm | CASIA2 SS-ASOCT |
| AOD750_mm | Angle opening distance at 750 µm (mean of 4 quadrants) | mm | CASIA2 |
| TISA750_mm2 | Trabecular-iris space area at 750 µm (mean of 4 quadrants) | mm^2 | CASIA2 |
| TIA750_deg | Trabecular-iris angle at 750 µm (mean of 4 quadrants) | degrees | CASIA2 |
| AD_mm | Anterior chamber depth (aqueous depth: corneal endothelium to anterior lens surface) | mm | Lenstar LS 900 |
| LT_mm | Lens thickness | mm | Lenstar LS 900 |
| AL_mm | Axial length | mm | Lenstar LS 900 |
| PD_biometer_mm | Pupil diameter recorded by the optical biometer (not used in the primary analysis) | mm | Lenstar LS 900 |
| CCT_um | Central corneal thickness | µm | Clinical examination (device not specified) |
| IOP_mmHg | Intraocular pressure | mmHg | Non-contact tonometry |
| SE_D | Spherical equivalent refraction | dioptres | Clinical refraction (method not specified) |
| cataract_flag | Cataract recorded at slit lamp | 1 = yes, 2 = no, 0 = unknown | clinical record |
| fellow_eye_pseudophakic | Fellow (non-study) eye pseudophakic | 0 / 1 | clinical record |
| data_quality_exclusion | Pre-analysis data-quality exclusion reason(s), semicolon-separated; blank = eligible | ambiguous_diagnosis (diagnosis recorded with a question mark); inconsistent_pseudophakia_coding (contradictory pseudophakia fields); implausible_lens_thickness (< 3.0 mm in a nominally phakic eye); implausible_IOP (recorded as 0 mmHg) | derived during de-identification |

Missing values are blank. Rows with a non-blank `data_quality_exclusion` are removed before analysis; among the remaining rows, participants lacking IV, AD, LT and/or AL are excluded from the primary analysis. The pipeline (`Code/pipeline/run_all.py`) reports the resulting flow.
