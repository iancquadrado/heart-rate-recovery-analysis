# From a simulation to a measurement study

[Overview](../README.md) · [Evidence](evidence.md) · [Methods](methods.md)

**Primary question.** Under a standardized submaximal cycling protocol, how much does each metric vary when a participant repeats the same test? The primary pair is HRR60 in bpm and delayed-model τ in seconds. Measurement error determines what kind of longitudinal claim is defensible.

This is a proposed analysis plan. Recruitment, data collection and device testing have not started. It has no trial registration or ethics approval.

## 1. Parameter recovery under controlled distortion

The first experiment holds the underlying trajectory fixed and varies observation conditions. It measures absolute and signed error, the fraction of estimates near the true τ and the number of failed or constrained fits. The [methods](methods.md) give the full design. Simulated error reflects the generator and algorithm. It excludes between-session biology.

## 2. Compare the shapes of recovery curves

Four [worked examples](../results/comparison.csv) show how different model forms behave on identical observations. The [two-rate experiment](../results/two_rate_summary.csv) now quantifies window dependence under one specified mixture. A broader follow-up should vary the component weights and time constants and include transient rises, irregular sampling, correlated noise and missing blocks. Evaluate curve reconstruction and held-out prediction in those cases. Treat T30 as a separate outcome.

Freeze the primary estimator, fallback criteria and analysis window before examining human outcomes. The proposed primary window is 0–300 s with a 180 s sensitivity analysis. For a failed fit, flag the failure and retain available fixed-time measurements. Replacing failed estimates with another model changes the estimand.

## 3. Test–retest reliability

**Candidate protocol.** A familiarization session establishes an individually appropriate submaximal cycling workload under the approved study protocol. Repeat the same workload, exercise duration and cadence on two test days at a matched time of day. Record five minutes of standardized recovery. Specify a safe transition to the recovery condition with the clinical or exercise-testing team before recruitment. Use a common end-of-effort event marker across signals.

Record test spacing, exercise-end HR, posture, recovery activity, prior training, illness, medication, sleep, caffeine, hydration and room conditions. Log deviations and define handling rules in advance. Predefine eligibility, the safety plan, sensor placement, protocol deviations and the minimum required signal coverage. Pair observations by participant and visit. Keep all measurements from a participant together during resampling.

**Primary analysis.** Estimate agreement separately for each metric. For the proposed two fixed visits use a two-way mixed-effects, single-measure, absolute-agreement ICC, explicitly reporting the model and its 95% interval. If the design targets random occasions, update the model before collection. A high ICC can coexist with large within-person errors.

For paired visits let $D_i=X_{i,2}-X_{i,1}$. With comparable independent within-person errors and roughly constant difference variance, report

$$
\mathrm{TE}=\frac{\mathrm{SD}(D)}{\sqrt{2}},\qquad
\mathrm{MDC}_{95}=1.96\sqrt{2}\,\mathrm{TE}.
$$

Report mean change, limits of agreement and confidence intervals alongside the typical error (TE) and minimum detectable change (MDC). Distinguish systematic visit bias from random variation. If error increases with magnitude, consider a prespecified log-scale analysis on strictly positive measures, with ratio limits. Report unavailable and nonpositive measurements. Never discard them silently.

**Decision rule.** Compare each MDC with a separately justified smallest relevant change in its own units. Comparing a value in seconds with one in bpm is meaningless. For a formal comparison of repeatability, prespecify a dimensionless error scale and a noninferiority margin before collection. Until those are justified, report estimates and uncertainty without declaring equivalence. A detectable change need not be a meaningful one.

## 4. Instrument agreement and timing

Record wrist photoplethysmography and ECG concurrently. A separately validated chest strap can provide a practical secondary comparator. Document the reference processing, beat rejection, HR conversion, clock drift, actual timestamps, firmware, wear location, quality flags, dropouts and exported sampling intervals. Exported cadence alone cannot identify the internal optical sampling rate.

1. Time-align devices with an independent event marker. Derive HRR and fitted parameters on the same windows.
2. Compare the native time-aligned outputs first. Apply an independently estimated lag adjustment in a secondary analysis. Fitting the correction on the evaluated session can inflate agreement.
3. Report device minus reference bias, absolute error, and repeated-measures Bland–Altman limits with participant-level uncertainty. Inspect proportional bias, failure rates and disagreement by workload, activity and recording quality. Report transmission delay separately from fitted onset delay.

**Precision planning.** Plan the sample size around the desired width of agreement limits and ICC confidence intervals using pilot variance estimates. Account for repeated sessions, expected loss and unusable signals. Single-person recordings can characterize within-person variability but cannot estimate a between-participant ICC.

## 5. Incremental value over HRR60

**Candidate outcome.** Predict within-person change in mean power (watts) in a separate standardized cycling performance test at the next planned assessment. Predefine the assessment interval, test protocol and a smallest worthwhile improvement in prediction accuracy. This outcome requires longitudinal data beyond the two repeatability visits.

| Model | Features available before the outcome |
|---|---|
| Reference | Previous performance, exercise workload, end-exercise HR and HRR60 |
| Extended | Same features plus delayed-model τ |

Use the same eligible observations, algorithm family and tuning budget for both. Fit preprocessing within training folds. For future performance in a known athlete, train only on earlier visits and hold out later ones. Evaluate transfer to new athletes separately using participant-grouped splits. Avoid leakage through overlapping outcome windows.

Report paired change in held-out MAE, defined as reference MAE minus extended MAE, with a participant-clustered bootstrap interval. Positive values favor adding τ. Compare the interval with the prespecified practical margin. Include the proportion of visits with valid τ and a fallback analysis using the reference model whenever τ is unavailable. Report inconclusive and adverse findings.

## Before collecting participant data

Obtain the relevant institutional determination and ethics approval, where applicable, before recruiting or collecting data. In Brazil, consult the [Ministry of Health ethics guidance](https://www.gov.br/saude/pt-br/composicao/orgaos-colegiados/inaep) and [Plataforma Brasil submission guidance](https://www.gov.br/pt-br/servicos/submeter-protocolo-de-pesquisa-na-plataforma-brasil-para-avaliacao-etica-de-pesquisa-com-seres-humanos). Agree on consent, data minimization, retention, access and publication. Keep identifiable recordings, location data, device identifiers and participant keys outside the public repository.
