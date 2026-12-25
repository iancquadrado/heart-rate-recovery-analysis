# Simulation and estimation methods

[Overview](../README.md) · [Study plan](study-plan.md) · [Evidence review](evidence.md)

**The principal outcome is absolute error in the fitted time constant, in seconds.** A low residual error in bpm describes agreement with the observed signal. A model can track those observations closely and still give a biased estimate of τ.

## Signal and observation process

Let $t=0$ mark exercise cessation. Define $B$ as the modeled asymptote and $A$ as the amplitude of the decline. The underlying signal is

$$
H(t)=B+A\exp[-\max(0,t)/\tau].
$$

The simulations set $B=90$ bpm and $A=85$ bpm, giving $H(0)=175$ bpm. These are scenario inputs. The asymptote is an extrapolation of the chosen model and has no assigned resting or autonomic interpretation.

[Signal generator](../recovery/signal.py) runs these steps in order.

1. Impose an integer delay $d$ by evaluating $H(t-d)$ on a 1 Hz grid. Prehistory stays at the initial level.
2. Add independent zero-mean Gaussian noise with standard deviation σ in bpm, including the prehistory needed by the filter.
3. Apply a causal moving average of width $w$ using the current and previous $w-1$ samples. At 1 Hz, a five-point filter is centered two seconds behind the latest sample.
4. Retain timestamps at the requested reporting interval, counting from zero.
5. Remove each retained observation independently with the specified probability, preserving $t=0$. Fit against actual timestamps. There is no gap filling for the fits or fixed-time metrics.

The model operates on reported heart rates. It does not simulate raw optical waveforms, beat detection, motion-dependent dropout, proprietary firmware or physiological variability.

## Paired experiment

Each of three true values of τ (25, 45 and 80 s) has 41 observation conditions. Defaults are 300 s, no added delay, 1 s interval, 2 bpm noise SD, one-point smoothing and no dropout.

| Block | Levels per true τ | Conditions |
|---|---|---:|
| Duration × delay | 30, 60, 90, 120, 180, 300 s × 0, 2, 5, 10, 15 s | 30 |
| Reporting interval | 2, 5 or 10 s | 3 |
| Random dropout | 5%, 10% or 20% | 3 |
| Noise SD | 1 or 4 bpm | 2 |
| Smoothing | 5 or 11 points | 2 |
| Combined | Delay 5 s, 5-point average, 2 s interval, dropout 10% | 1 |

Outside the first block, each row changes only the settings named. The combined case examines one interaction. This design leaves many interactions untested.

The [benchmark](../recovery/benchmark.py) uses 100 repeats per condition. Seeds 2026 through 2125 each generate independent streams for post-exercise noise, prehistory and dropout. Matching seeds reuse random draws across conditions. Short windows are prefixes of longer ones at otherwise identical settings. The 12,300 traces therefore form paired conditions. They cannot be treated as independent participants. Each trace receives both primary fits.

## Model forms and constraints

[Estimation code](../recovery/models.py) minimizes the unweighted sum of squared bpm residuals with bounded nonlinear least squares. Each fit estimates the asymptote and amplitude. Neither fit receives the true τ or delay.

| Model | Fitted curve for t ≥ 0 | Mean parameters |
|---|---|---:|
| Simple | $B+A\exp(-t/\tau)$ | 3 |
| With delay | $B+A\exp[-\max(0,t-d)/\tau]$ | 4 |
| Biexponential | $B+A[f\exp(-t/\tau_f)+(1-f)\exp(-t/\tau_s)]$ | 5 |

Bounds are numerical design choices, in bpm or seconds. $B$ is in [20,160], $A$ in [0.01,220], and τ or $\tau_f$ in [2,300]. The delay is between zero and the smaller of 30 s and 80% of the last observed timestamp. The biexponential has $f$ in [0.001,0.999] and $\tau_s=\tau_f+\Delta$, with $\Delta$ in [1,400]. Ordering avoids label switching. It cannot guarantee two identifiable components.

The simple model starts at 45 s. The delayed model also starts from the nested simple solution with zero delay. The biexponential uses three starting configurations. The converged candidate with smallest sum of squares is retained. A unique global optimum is not guaranteed. Any parameter within 0.0001 of a bound sets a flag. At zero true delay a constrained zero estimate may be appropriate. Fewer than eight observations, constant series and failed optimization are recorded as failures in the main experiment.

**Delay ambiguity.** In a pure exponential observed only after onset, $A\exp[-(t-d)/\tau]$ equals $[A\exp(d/\tau)]\exp(-t/\tau)$. Without information around onset, amplitude and delay can be hard to distinguish. Likewise, for a stationary starting plateau, a physiological delay followed by a pure sensor delay generates the same curve as a single delay equal to their sum. A reference signal is needed to attribute the delay to a device.

## Direct measures and curve diagnostics

| Measure | Operational definition |
|---|---|
| HRR30, HRR60, HRR120, HRR180, HRR300 | Observed HR at 0 minus observed HR at the exact target second, in bpm. Missing target means missing result. |
| Early slope | Ordinary least-squares slope of HR versus time over 0–30 s, in bpm/s. A fall gives a negative slope. |
| T30 adaptation | Negative reciprocal of the fitted slope of natural log HR versus time over 0–30 s, in seconds. Requires a negative slope. This is a sampled-HR adaptation of the early log-linear index, distinct from whole-curve τ. |
| Drop AUC | Trapezoidal integral of observed HR(0) minus observed HR(t) from 0 to 180 s, in bpm·s. Exact endpoints and gaps ≤10 s required. |
| Mean drop | Drop AUC divided by 180 s, in bpm. It is a rescaling of the same quantity. |
| Curve RMSE | Square root of mean squared residuals in bpm. Residuals are observed minus fitted HR. |
| Lag-one residual correlation | Pearson correlation between consecutive residuals in observation order. With gaps, sample lag has varying duration. |

Both early measures require at least four observations including 0 and 30 s. Results remain unavailable when data are insufficient. No AICc comparison is made between T30 and the whole-curve models. T30 uses another response scale and window.

## Fit uncertainty and comparison

The time-constant and asymptote correlation uses the linearized covariance matrix based on the local Jacobian. The condition number uses unit-length Jacobian columns. A large condition number, near-unit absolute correlation, bound estimate or broad interval is a reason to inspect the fit. The explorer flags median absolute correlation above 0.98 as a visual prompt only.

For single-rate fits with adequate numerical conditioning, nonzero residual variance and no bound hit, the code computes approximate 95% Student-t Wald intervals from the residual variance and Jacobian. It leaves intervals blank for condition numbers ≥1,000,000. These local intervals rely on linearization and independent, equal-variance residuals. They may fail under smoothing, a poorly identified asymptote, misspecification or a delay near a boundary. The simulation reports how often available intervals cover the known τ. The empirical 2.5th and 97.5th percentiles describe the spread of estimates across replicates.

For $n$ identical observations, residual sum of squares $RSS$ and $k$ fitted parameters including error variance, the working Gaussian criterion, up to a common constant, is

$$
\mathrm{AICc}=n\log(RSS/n)+2k+\frac{2k(k+1)}{n-k-1}.
$$

The code omits the criterion when $n\leq k+1$ or mean squared error is at most $10^{-16}$. Compare within the same trace, time points and response scale. Examine residual patterns, boundary flags and parameter stability first. Autocorrelation after smoothing undermines the independent-error likelihood. In a future study, fit a suitable correlated-error likelihood or use blocked validation. Ranking by R² alone would ignore complexity and error structure.

## Reading the output

- [Run manifest](../results/run.json) records versions, seed, conditions and the number of primary fits. [Dependencies](../requirements.txt) pin the direct numerical and plotting libraries.
- [Summary](../results/summary.csv) has one row per scenario, true τ and model. Seconds are used for `tau`, `duration`, `step` and `delay`. `smooth` counts 1 Hz points. `missing` is a probability and `noise` is SD in bpm.
- `tau_bias_s` is the mean of estimated minus true τ. `tau_bias_mcse_s` is its Monte Carlo standard error. `tau_mae_s` averages absolute errors and `tau_rmse_s` takes the root mean square of errors in seconds. These use all converged fits, including boundary cases. `within10_pct` uses all attempted fits as denominator, including failures as misses. The ±10% tolerance is exploratory. `iid_coverage_pct` uses only available intervals.
- `hrr60_bias_bpm` compares observed HRR60 with the undistorted noise-free 60 s drop. It uses only available exact pairs and appears in both model rows by design. Read `hrr60_n` before comparing biases across dropout conditions.
- [Compressed trial data](../results/trials.csv.gz) contain one row per model fit, indexed by `scenario`, `tau`, `seed` and `model`. Read with Python's `gzip.open` in text mode. Blank cells indicate unavailable or inapplicable results.
- [Comparison](../results/comparison.csv) and [pointwise values](../results/examples.csv) use the first seed for four 300 s examples. The first two are immediate and 5 s delayed 45 s signals. The two-rate signal uses 55% at 18 s and 45% at 105 s. The last is the combined condition at τ = 45 s. These 12 illustrative fits are outside the primary fit count. A two-rate curve has no single reference τ.
- [Explorer](../results/explorer.html) displays the first seed and the paired summary for each condition. The [figure](../results/recovery.png) is generated from the same inputs. The output folder can be rebuilt with the two commands in the [README](../README.md).

## HRR60 and changes from the baseline condition

The [comparator table](../results/hrr60_comparison.csv) reuses the original trial data, with τ = 45 s and a 300 s window. Count HRR60 once per trace by taking the observed value from the simple-model row. Let $m_c$ be the available mean in condition $c$, $m_0$ the available mean without delay and $q$ the exact undistorted metric. The reported shift is $100(m_c-m_0)/q$. Its denominator is 45 s or $85(1-\exp(-60/45))$ bpm. The column named `mean_error` instead gives $m_c-q$ in the original units. Cancellation can make a signed shift small even with large individual errors.

For a missing 60 s sample, the observed HRR60 is unavailable. In the combined condition the available-case shift compares 84 estimates with 100 at baseline. The paired shift uses the same 84 seeds in both groups. The rounded values agree at one decimal. No onset correction was applied to HRR60.

## Two-rate sensitivity analysis

[Source code](../recovery/sensitivity.py) · [Summary](../results/two_rate_summary.csv) · [All fits](../results/two_rate_trials.csv)

With $u=\max(0,t-d)$, the noise-free generating signal is

$$
H(t)=90+85[0.55\exp(-u/18)+0.45\exp(-u/105)].
$$

The delay $d$ is 0 or 5 s. Record at 1 Hz for 300 s with independent Gaussian noise (SD 2 bpm). Each 120 s prefix includes samples 0 through 120. Use the same 100 seeds as in the main experiment. Each of the 200 full recordings contributes two windows and two single-rate models, giving 800 fits. These are paired analyses. Report mean and sample SD. Neither the fitted single τ nor its nominal interval has a unique true target when the signal has two rates. The 18 s input is the fast component only. The simulation never scores a single τ against it.

A numerical check for the inserted 5 s delay profiles out amplitude and asymptote by linear least squares at each candidate τ and delay. It screens a 0.1 s delay grid from 0 to 30 s and a broad time-constant grid from 2 to 300 s with extra resolution from 26 to 49 s. Infeasible linear solutions are excluded. A bounded Nelder–Mead refinement starts at the best feasible grid point. This check probes sensitivity to initialization and local minima without guaranteeing a global optimum. At 120 s, five trials improved residual sum of squares by more than 0.01 bpm². The mean estimated delay changed from 3.879 to 3.910 s. At 300 s the means were 0.630 s with both methods. The main table preserves the original solver across experiments.

## Bounds and interval denominators

Each main trial records `bound_hits` as parameter and side, separated by a vertical bar for multiple hits. For instance, `delay_lower` records the delay reaching zero and `hr_inf_lower` records the asymptote reaching 20 bpm. The threshold is 0.0001 in the coordinate's units. For the biexponential worked examples the actual optimized coordinates include the fast fraction and difference between slow and fast time constants. `interval_status` distinguishes issued intervals, limits, ill-conditioning, negligible residuals and two-rate fits. Failures are recorded separately.

The summary counts hits per parameter and side. A single trial may contribute to several counts. The field `at_bound_n` counts each affected trial once. `iid_availability_pct` uses all attempted trials, while `iid_coverage_pct` divides `iid_covered_n` by `iid_intervals_n` and stays empty if there were no intervals. Coverage for available intervals can be selective. Keeping an estimate in the error analysis does not imply that its interval is valid.

## Reproduction

The report command reruns the sensitivity analysis using the seed and repeat count in the run manifest. To rebuild the supplemental tables alone after running the benchmark, use `python -m recovery.sensitivity --out run`. The bilingual HTML template ships as `recovery/explorer_template.txt`. The generated HTML embeds the data and runs offline.
