# What the published work already covers

[Project overview](../README.md) · [Simulation methods](methods.md) · [Planned studies](study-plan.md)

**The strongest reason to compare τ against HRR60 is that the simpler measure has a better track record for reproducibility.** Any proposed advantage of τ needs to survive a comparison on the same recordings and an independent performance outcome.

This is a targeted narrative review of selected articles and indexed abstracts. It covers early recovery, timing, repeated measures, reference devices and exercise monitoring. Searches used combinations of *heart rate recovery*, *time constant*, *T30*, *reproducibility*, *wrist photoplethysmography*, *ECG*, *delay* and *exercise intensity*. The search was selective, with no formal risk-of-bias scoring or pooled reanalysis. It cannot establish that a method is novel.

## Decisions supported by prior work

| Question | What was studied | Implication here |
|---|---|---|
| What does the first 30 s capture? | [Imai et al., 1994](https://pubmed.ncbi.nlm.nih.gov/7930286/) examined early beat-by-beat decay under several exercise and pharmacological conditions. | Report an explicitly defined T30 adaptation separately. A log slope calculated from sampled bpm has different measurement properties. |
| Why use one minute? | [Cole et al., 1999](https://pubmed.ncbi.nlm.nih.gov/10536127/) evaluated the one-minute drop in a clinical exercise-testing cohort. | Retain a transparent fixed-time comparator. Clinical thresholds from that cohort do not carry over to this simulation. |
| Does the analysis window matter? | [Pierpont et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10785283/) studied nine volunteers. In that protocol, estimates stabilized only after three minutes, and maximal exercise produced structured residuals. | Preserve a 300 s reference and evaluate shorter windows. Inspect residuals separately for each protocol. |
| Can recovery measures inform training? | [Buchheit, 2014](https://pubmed.ncbi.nlm.nih.gov/24578692/) discusses the context and measurement noise involved in athlete monitoring. [Peçanha et al., 2017](https://pubmed.ncbi.nlm.nih.gov/27836300/) review assessment methods. | Standardize the exercise, recovery and recording procedures before investigating change. |
| How reproducible are the measures? | [Fecchio et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31493664/) reviewed 15 studies with 24 conditions. Fixed-time indices generally showed more favorable reliability and agreement than T30 or whole-curve time constants. Most evidence concerned healthy men. | Compare relative reliability and within-person error. Report the sample characteristics and uncertainty. |
| Does a wrist device preserve timing? | [Bretonneau et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37917971/) compared one wrist device with ECG in 30 participants. The recorded fall began later at the wrist in 97% of cases. | Test timing offsets explicitly. This finding is specific to the tested device and conditions. The 5 s delay in this project is a scenario choice. |
| Does fitted decay indicate fitness? | [Mongin et al., 2023](https://pubmed.ncbi.nlm.nih.gov/34308736/) found no significant association between their exponential measure and fitness in 980 maximal tests, while other calculations showed associations. | Predefine a competing baseline and independent outcome. A null or unfavorable comparison is informative. |
| Are other time constants comparable? | A [2026 study of range-scaled recovery](https://doi.org/10.1016/j.bspc.2025.108690) describes a first-order model using a two-minute scaled signal. | Scaling, window and parameter definitions matter. A future comparison should implement the original estimator separately. |

## What this repository contributes

The contribution is a reproducible comparison where the true curve, processing choices and random draws are known. The user can distinguish a curve that fits the reported bpm closely from an estimator that recovers the actual generating parameter. The data include failed-fit counts, flags for constrained solutions and the same observations for competing fits.

Neither a time-delay term nor exponential fitting is new. A wider, protocol-driven search of the simulation literature would be needed before claiming a methodological gap.

## Statistical references

- [Spiess & Neumeyer, 2010](https://pubmed.ncbi.nlm.nih.gov/20529254/), limitations of relying on R² in nonlinear model selection.
- [Hopkins, 2000](https://pubmed.ncbi.nlm.nih.gov/10907753/), within-subject error and reliability in sport.
- [Koo & Li, 2016](https://pubmed.ncbi.nlm.nih.gov/27330520/), selection and reporting of ICC form, agreement and measurement unit.
- [Bland & Altman, 2007](https://pubmed.ncbi.nlm.nih.gov/17613642/), agreement with multiple measurements from the same individual.
- [Borrelli et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11878581/), an example of the negative reciprocal log-slope convention for T30.
