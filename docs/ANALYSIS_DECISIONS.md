# Analysis decisions and specifications

## Fixed study framework

- Development/association source: NHANES 2007–2018 men.
- Independent external evaluation: HRS 2016 Venous Blood Study men.
- Prediction horizon: 60 months.
- Primary outcome: five-year all-cause mortality.
- Predictor name: albumin-to-neutrophil-lymphocyte ratio (ANLR).
- HRS is an external-evaluation dataset and supplies no scaling, imputation, feature selection, tuning, or model redevelopment.

## Model lock

The NHANES prediction pipeline, random seeds, feature set, preprocessing, and model parameters are retained from the locked analysis. Primary internal resampling used five folds repeated five times and 500 paired bootstrap replicates. The RSF specification used 300 trees, `mtry = 3`, and minimum node size 15. The external model was applied without HRS recalibration or retuning.

Before reduced or representation models were evaluated, the re-executed complete model was required to reproduce the archived external metrics within fixed numerical tolerances. HRS-derived model selection, parameter tuning, scaling, and imputation were not permitted.

## Tail handling decision

**Decision date: 2026-09-03 07:34:47 -04:00.** The decision was recorded before viewing or computing any winsorized association result.

All primary association analyses use ANLR winsorized to the frozen NHANES prediction-pipeline limits: P1 = 0.606382979 and P99 = 6.75 (R type-7, unweighted). The transformation is `pmin(pmax(ANLR, 0.606382979), 6.75)`. HRS uses the identical NHANES limits. No participant is excluded by the primary transformation. Raw ANLR and cohort-specific P99 trimming are sensitivity specifications.

The limits were taken unchanged from the prediction pipeline, which was fitted without survey weights, so association and prediction analyses use an identical ANLR transformation. Survey-weighted descriptive percentiles differ slightly and do not define the transformation.

## Association specification

- Administrative censoring at 60 months in both cohorts.
- NHANES-fixed RCS knots: 0.996226415, 1.867924528, 2.578571429, and 4.400000000.
- RCS reference: 2.20.
- Segmented-model position: 2.19.
- Cox ties method: Breslow.

The value 2.19 was taken from prior published work and used only as an external, prespecified segmentation position. It was not estimated or optimized in either study cohort. Data-derived breakpoints were retained as supporting sensitivity analyses and were not used to redefine the primary model. The cross-cohort claim concerns the low-range gradient, not replication of an exact cut-point or a stable high-range shape.

Sensitivity specifications were assessed against three prespecified stability criteria: retention of nonlinear evidence, and preservation of the direction of the Q4-versus-Q1 and below-2.19 estimates. Estimates at or above 2.19 were treated as descriptive because tail specifications have materially different support.

## Data handling and governance

Participant identifiers are retained as character values during joins (`SEQN` for NHANES; `HHID` and `PN` for HRS). Unknown, refused, and inapplicable values remain missing unless an official codebook explicitly defines another mapping. The analysis does not apply whole-table `na.omit()`. HRS assembly starts from the VBS cohort with left joins and produces aggregate outputs only.
