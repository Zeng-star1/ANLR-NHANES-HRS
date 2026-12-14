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

## Major-revision sensitivity and component analyses

The major revision retained the locked 12-variable NHANES random survival forest (including blood urea nitrogen [BUN] among the 11 shared background predictors alongside ANLR) without refitting, HRS-derived imputation/scaling, tuning, recalibration, or cut-point search, and added four targeted analyses under `R/major_revision/`:

1. **Follow-up and early-censoring audit:** Cycle-specific 60-month follow-up partitions in NHANES 2007–2018 and HRS prediction (`n = 3,842`) and association (`n = 3,699`) samples, plus HRS interview-to-VBS interval and 2022 Tracker endpoint-source distributions.
2. **Harmonized common-core adjustment and fixed-sample HRS sensitivity:** Strict overlap of four covariates (`AGE`, marital status, family income-to-poverty ratio, and diabetes) fitted in NHANES (`n = 6,434`), the expanded HRS complete-case sample (`n = 3,711`; `634` deaths), and the exact fixed original HRS cohort-specific complete-case mask (`n = 3,699`; `631` deaths).
3. **Mutually exclusive age-group association models:** Disjoint `50–59` year and `≥60` year strata fitted under the common-core specification in both cohorts.
4. **Post-review component-representation comparison:** Four otherwise identical NHANES-trained random survival forests (`ANLR`, `albumin` alone, `NLR` alone, and `albumin + NLR` as separate predictors) sharing the same 11 background predictors (including BUN) and NHANES-derived preprocessing (`seed = 20260815`), evaluated externally in HRS (`n = 3,842`; `643` deaths) with `500` shared paired participant-level bootstrap resamples (`seed = 20260915`; intervals unadjusted for multiple comparisons).
