# Data access

## NHANES

NHANES examination, questionnaire, and laboratory files used here are public-use files distributed by the US Centers for Disease Control and Prevention, National Center for Health Statistics. The repository does not redistribute XPT files. Run `R/00_download_nhanes.R` to retrieve the required 2007–2018 cycles from the official [NHANES data portal](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx).

Mortality follow-up uses the NCHS 2019 public-use linked mortality files. These are downloaded from the official [NCHS linked mortality directory](https://ftp.cdc.gov/pub/health_statistics/NCHS/datalinkage/linked_mortality/). Users remain responsible for following the CDC/NCHS data-use terms.

The locally assembled NHANES analysis file contains participant rows and is intentionally ignored by Git. It must not be added to a release archive.

## HRS

The Health and Retirement Study is sponsored by the National Institute on Aging and conducted by the University of Michigan. HRS products have product-specific access conditions. The 2016 Venous Blood Study and the RAND/Tracker files must be obtained by the analyst through the official [HRS data portal](https://hrsdata.isr.umich.edu/).

This repository contains code only. It contains no HRS participant-level data, derived row-level file, fitted HRS model object, or participant-level log. Configure HRS paths outside the repository and run the external-evaluation entry point only in an environment that meets the applicable HRS agreement and institutional requirements. The public release must never include HRS source data or outputs that disclose participant rows.

Cancer-site restricted data were not used in the reported analysis.
