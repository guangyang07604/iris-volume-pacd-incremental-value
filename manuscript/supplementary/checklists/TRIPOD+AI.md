# TRIPOD+AI checklist: where each item is reported

Manuscript: *Limited Incremental Value of Iris Volume for Discriminating Primary Angle Closure Disease Beyond Standard Ocular Biometry: A Community-Based Cross-Sectional Study*

The study evaluates the incremental value of one predictor in a diagnostic logistic regression model, with internal validation only. Item wording is abbreviated; the locations should be transferred to the official TRIPOD+AI form (Collins et al., BMJ 2024;385:e078378) before submission. "Pending" marks information still to be supplied by the clinical team.

| Item | Topic | Reported in | Note |
|---|---|---|---|
| 1 | Title identifies the model study, target population and outcome | Title | |
| 2 | Abstract | Abstract | |
| 3a | Healthcare context and rationale | Introduction, paragraphs 1–4 | Diagnostic setting |
| 3b | Target population, intended purpose and users | Introduction, paragraph 4; Sections 2.4, 4.5 | |
| 3c | Known health inequalities | Introduction, paragraph 1 | Differences between populations only |
| 4 | Objectives | Introduction, paragraph 4 | |
| 5a | Data sources | Section 2.1 | |
| 5b | Dates of data collection | Section 2.1 | Pending |
| 6a | Setting, number and location of centres | Section 2.1 | Pending: district |
| 6b | Eligibility criteria | Section 2.1 | |
| 6c | Treatments received | Section 2.1 | Eyes with prior iridotomy or intraocular surgery were ineligible |
| 7 | Data pre-processing and quality checking | Sections 2.1 (data-quality exclusions), 2.3, 2.4 | No predefined image-quality exclusion criteria were applied (Section 2.3) |
| 8a | Outcome definition and assessment | Sections 2.2, 2.4 | |
| 8b | Outcome assessors | Section 2.2 | Two experienced ophthalmologists; disagreements resolved by consensus |
| 8c | Blinding of outcome assessment | Section 2.2 | Not reported |
| 9a | Choice of predictors | Section 2.4 | |
| 9b | Predictor definitions and measurement | Section 2.3 | |
| 9c | Predictor assessors | Section 2.3 | Built-in device software with manual correction of the automated segmentation |
| 10 | Sample size | Section 2.4, last paragraph | |
| 11 | Missing data | Sections 2.1, 3.1, 4.6 | |
| 12a | How the data were used | Section 2.5 | All data used for model fitting; bootstrap and cross-validation for internal validation |
| 12b | Handling of predictors | Sections 2.4, 2.5; Table S1 | |
| 12c | Model type, building steps, internal validation | Sections 2.4, 2.5 | |
| 12d | Heterogeneity across clusters | Not applicable | Single cohort |
| 12e | Performance measures and plots | Section 2.5 | |
| 12f | Model updating | Not applicable | |
| 12g | How predictions were calculated | Section 2.5; Table S3; analysis code | |
| 13 | Class imbalance methods | Not applicable | None used |
| 14 | Fairness | Not assessed | Sex and age are model covariates; no subgroup performance analysis |
| 15 | Model output and thresholds | Sections 2.5, 3.6 | Predicted probability; decision thresholds 1–50% |
| 16 | Differences between development and evaluation data | Not applicable | Internal validation only |
| 17 | Ethical approval and consent | Section 2.1; Institutional Review Board and Informed Consent Statements | Protocol code TREC2022-KY022, approved 21 April 2022; written informed consent obtained from all participants |
| 18a | Funding | Funding statement | Pending |
| 18b | Conflicts of interest | Conflicts of Interest statement | |
| 18c | Protocol | Section 2.1 | No protocol published |
| 18d | Registration | Section 2.1 | Not registered |
| 18e | Data sharing | Data Availability Statement | Deposit after ethics approval |
| 18f | Code sharing | Section 2.6; Data Availability Statement | |
| 19 | Patient and public involvement | Section 2.1 | None |
| 20a | Participant flow | Section 3.1; Figure 1 | |
| 20b | Participant characteristics | Section 3.1; Table 1 | |
| 20c | Comparison of development and evaluation data | Not applicable | |
| 21 | Participants and events in each analysis | Section 3.1; Tables 3, 4 | |
| 22 | Full model specification | Table 2; Tables S1, S3; analysis code | |
| 23a | Performance estimates with confidence intervals | Sections 3.3–3.6; Table 3; Figures 2–4 | |
| 23b | Heterogeneity in performance | Not applicable | |
| 24 | Model updating results | Not applicable | |
| 25 | Overall interpretation | Sections 4.1–4.4 | |
| 26 | Limitations | Section 4.6 | |
| 27a | Handling of poor-quality or unavailable input data | Section 4.6 | The study does not propose a model for implementation |
| 27b | User interaction and expertise required | Section 4.5 | Iris volume requires SS-ASOCT imaging and segmentation |
| 27c | Next steps | Sections 4.4, 4.6, 5 | External validation |
