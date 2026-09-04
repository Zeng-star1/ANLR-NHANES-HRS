# Variable dictionary and cross-cohort mapping

## Exposure and outcome

| Concept | NHANES | HRS | Rule |
|---|---|---|---|
| ANLR | serum albumin × absolute lymphocyte count / absolute neutrophil count | same components from 2016 VBS | g/dL and matched absolute-count units; frozen NHANES P1/P99 transformation for primary analyses |
| Follow-up time | `PERMTH_EXM` | Tracker-derived month interval from 2016 baseline | administratively censored at 60 months |
| Death | `MORTSTAT` | Tracker vital status/date fields | event within 60 months |

## Twelve prediction variables

| Analysis name | Meaning | NHANES source | HRS mapping |
|---|---|---|---|
| `ANLR` | Albumin-to-neutrophil-lymphocyte ratio | albumin, absolute neutrophils, absolute lymphocytes | VBS counterparts |
| `AGE` | Age at baseline, years | `RIDAGEYR` | 2016 age |
| `MARITAL.STATUS` | never married / formerly married / married-partnered | `DMDMARTL` | RAND marital status recode |
| `PIR` | Family income-to-poverty ratio | `INDFMPIR` | RAND income-to-poverty construction |
| `DIABETES` | Self-reported diabetes category | `DIQ010` | RAND diabetes indicator |
| `TOTAL.CANCER` | Baseline self-reported cancer history | `MCQ220` with explicit missing codes | RAND cancer history indicator |
| `TC_mg` | Total cholesterol, mg/dL | `LBXTC` | VBS total cholesterol |
| `SBU` | Blood urea nitrogen, mg/dL | `LBXSBU` | VBS blood urea nitrogen |
| `NE_P` | Neutrophil percentage | CBC differential field | VBS neutrophil percentage |
| `WBC` | White blood cell count | `LBXWBCSI` | VBS white blood cell count |
| `MONO` | Absolute monocyte count | CBC differential field | VBS absolute monocyte count |
| `CVD_problem` | Baseline cardiovascular history composite | `MCQ160B`–`MCQ160F` | RAND cardiovascular history composite |

Unknown, refused, and inapplicable codes are missing, never zero. `CVD_problem = 0` requires all component items to be explicit no responses.

## Association covariates

NHANES models adjust for age, race/ethnicity, education, marital status, PIR, body mass index, drinking, smoking, hypertension, and diabetes, using the NHANES complex survey design. HRS models use the mapped covariate set available in the approved HRS products; the primary specification and the sensitivity excluding hematologic covariates are retained in the locked code. The two covariate sets are not claimed to produce directly comparable effect magnitudes.

## Cancer definitions

NHANES cancer history is based on `MCQ220`. Prostate cancer site is identified from the `MCQ230A`–`MCQ230D` site fields using code 30. Strict nonmelanoma-skin-cancer-only history uses site code 32 and is treated separately where the analysis specification calls for it. HRS public products do not provide an equivalent cancer-site variable; the public HRS analysis therefore uses any-cancer history and does not infer prostate-cancer history.

## RCS constants

| Item | Value |
|---|---|
| Knots | 0.996226415, 1.867924528, 2.578571429, 4.400000000 |
| Reference | 2.20 |
| External segmentation position | 2.19 |
| Primary ANLR bounds | 0.606382979, 6.75 |
