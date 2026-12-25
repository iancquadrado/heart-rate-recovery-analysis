# Heart Rate Recovery Kinetics
### Reliability, validity and wearable signal robustness

**[Open the interactive demo](https://iancquadrado.github.io/heart-rate-recovery-analysis/results/explorer.html#en)** · [Abrir em português](https://iancquadrado.github.io/heart-rate-recovery-analysis/results/explorer.html#pt)

**The same simulated recovery yielded a fitted time constant of 29.9 s over two minutes and 45.7 s over five minutes.** The signal had a fast and a slow component. Fitting just one exponential made the estimate depend on how much of the slow component the model could see.

![Paired fits of two-rate records show a longer fitted time constant and a shorter estimated delay with a longer window](results/two_rate.png)

[Summary data](results/summary.csv) · [Methods](docs/methods.md) · [Study plan](docs/study-plan.md) · [Evidence review](docs/evidence.md)

Explore 123 simulated conditions directly in your browser. Start with a true τ of 45 s and a 5 s delay, then change the recording window from 120 s to 60 s. Compare the mean absolute error for both models and switch to **Residuals** to see where each fit departs from the observations. The two tables below the controls show separate experiments with fixed settings.

> **Scope**  
> All observations are synthetic heart rates in beats per minute. This project has yet to establish test–retest reliability in people, agreement with ECG or predictive value for performance. It makes no clinical or device-specific claims.

## Why start with measurement error?

A systematic review found stronger evidence for the reproducibility of fixed-time recovery indices than for several time-constant measures [1]. In one wrist monitor study, the recorded fall in heart rate often began later than it did on ECG [2]. Exercise intensity and the analysis window can also influence the fitted time constant [3].

This raises two separate questions. Can a model recover a known parameter from an imperfect signal? If so, is the metric repeatable enough to track a person over time? The simulation addresses the first. The [proposed measurement study](docs/study-plan.md) addresses the second, with HRR60 as the benchmark.

## What changes when the shape of the curve changes?

We combined a fast component (55% of the drop, τ = 18 s) and a slow component (45%, τ = 105 s). Each 120 s record is the exact prefix of a 300 s record. Each condition uses 100 trials at 1 Hz with independent noise of SD 2 bpm. Results are means ± sample SD across trials.

| Signal and estimator | First 120 s | Full 300 s |
|---|---:|---:|
| No added delay, simple model, fitted τ | 29.90 ± 0.82 s | 45.69 ± 0.85 s |
| No added delay, simple model, fitted asymptote | 102.89 bpm | 94.73 bpm |
| 5 s added delay, delayed model, fitted delay | 3.88 ± 0.57 s | 0.63 ± 0.58 s |
| 5 s added delay, delayed model, fitted τ | 29.33 ± 0.79 s | 43.73 ± 0.72 s |
| No added delay, observed HRR60 | 61.28 bpm | 61.28 bpm |

The longer window captures more of the slow tail. The single exponential accommodates that information by adjusting both the asymptote and τ. There is **no unique true single τ** for this signal. HRR60 stays identical across the two windows because its two samples are shared. That identity says nothing about repeatability across exercise sessions.

The fitted delay also changes with the model mismatch. A second numerical method estimated 3.91 s and 0.63 s for the same two windows. Treating the fitted delay as a direct measure of sensor latency would therefore be misleading.

[Two-rate summary](results/two_rate_summary.csv) · [Paired fits](results/two_rate_trials.csv) · [Numerical check](docs/methods.md#two-rate-sensitivity-analysis)

## How does HRR60 respond to a delayed signal?

For the one-rate simulation below, the true τ is 45 s, the 300 s recording starts at 175 bpm and the asymptote is 90 bpm. Each percentage is the change in the mean from the no-delay baseline divided by the respective noise-free reference (45 s for τ and 62.59 bpm for HRR60). A positive τ shift and a negative HRR60 shift both suggest slower recovery.

| Observation condition | Simple τ | τ with fitted delay | Observed HRR60 | Mean HRR60 | Available HRR60 |
|---|---:|---:|---:|---:|---:|
| No delay | 0.0% | 0.0% | 0.0% | 62.14 bpm | 100/100 |
| 5 s delay | +3.2% | +0.1% | −4.2% | 59.51 bpm | 100/100 |
| 15 s delay | +19.2% | +0.1% | −14.2% | 53.28 bpm | 100/100 |
| Combined artifacts | +6.7% | +0.3% | −5.8% | 58.51 bpm | 84/100 |

The combined case adds 5 s delay, a five-point trailing mean, reporting every 2 s and 10% random dropout. The table uses all available observations. Restricting the combined HRR60 comparison to 84 matched seeds gives −5.85% before rounding to one decimal. [Values, absolute errors and paired contrasts](results/hrr60_comparison.csv)

The delayed model matches the one-rate generator under pure delay and uses the full 300 s. HRR60 uses two uncorrected observations. These shifts describe sensitivity under the stated conditions. They cannot establish which measure is more useful in people.

## When are the 95% intervals trustworthy?

At τ = 45 s and 300 s, the following rows concern the model with a fitted delay. The intervals assume independent, equal-variance errors. The coverage denominator includes only the intervals the code could generate.

| Condition | Delay at lower bound | Intervals issued | True τ inside interval | Conditional coverage |
|---|---:|---:|---:|---:|
| No added delay | 45/100 | 55/100 | 54/55 | 98.2% |
| 5 s delay | 0/100 | 100/100 | 95/100 | 95% |
| 5-point average, no added delay | 0/100 | 100/100 | 61/100 | 61% |
| 11-point average, no added delay | 0/100 | 100/100 | 40/100 | 40% |

A zero delay is a legitimate boundary when there is no added lag. Those 45 fits remain in the error summaries. The current interval calculation omits them. With an 11-point average, overlapping observations share noise and the nominal 95% interval covered the true τ in only **40 of 100** trials. The intervals serve as diagnostics until a correlated-error method has been evaluated.

## How much data does a matched model need?

![One simulated trace and mean absolute errors for six recording windows, including 30 s](results/recovery.png)

With a 5 s delay and 120 s of data, estimating delay reduced mean absolute error in τ from **3.96 s to 1.00 s**. Without added delay both mean absolute errors rounded to **0.91 s**.


The starting heart rate is 175 bpm and the asymptote is 90 bpm. The table holds τ at 45 s and delay at 5 s, with 1 Hz reporting and independent Gaussian noise (SD 2 bpm). Both fits estimate the starting level and asymptote from the observations.

| Recording window | Simple model, τ MAE | Model with delay, τ MAE | Within ±10% of τ, with delay |
|---:|---:|---:|---:|
| 30 s | 55.81 s | 19.04 s | 12/100 |
| 60 s | 17.65 s | 3.80 s | 67/100 |
| 90 s | 6.81 s | 1.70 s | 97/100 |
| 120 s | 3.96 s | 1.00 s | 100/100 |
| 180 s | 2.20 s | 0.60 s | 100/100 |
| 300 s | 1.48 s | 0.48 s | 100/100 |

**The average can hide large errors.** For a 30 s recording, the model with delay returned a mean τ of 46.95 s, close to the true value. Only 12 of the 100 estimates fell within 4.5 s of that value. A short curve can support several combinations of τ and asymptote.

**An estimated delay has no unique physiological interpretation.** In the combined condition, a 5 s delay, five-point trailing average, 2 s reporting interval and 10% random dropout produced a mean fitted delay of 7.04 s. The fit absorbed part of the smoothing effect. A single heart rate trace cannot identify its source.

The ±10% tolerance is descriptive. The simulator includes a model that matches the generating process, which favors it under pure delay. These results cannot establish a universal minimum recording duration.

## Run the code

The reference run used Python 3.12.16. Start in the project folder. The demo fits one trace and prints HRR, early recovery metrics, model errors and estimated parameters.

**Windows / PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe demo.py
```

**macOS / Linux**

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python demo.py
```

For the default example (seed 2026), the simple fit returns τ ≈ 49.01 s. The delayed fit returns τ ≈ 44.86 s and delay ≈ 5.19 s. These are individual estimates. The table above averages errors over 100 trials.

**Reproduce the analysis**

Run the following in the environment. In PowerShell, use `.\.venv\Scripts\python.exe` in place of `python` if the environment is inactive.

```bash
python -m unittest discover -s tests -v
python demo.py --tau 80 --delay 10 --duration 180 --noise 2 --smooth 5
python -m recovery.benchmark --seed 2026 --repeats 100 --out run
python -m recovery.report --out run
```

The benchmark writes the main results. The report command also runs the sensitivity analysis, generates both plots and writes the interactive explorer. All outputs go to `run/`. The checked-in [reference outputs](results/) stay intact. Try `--repeats 3` for a quick smoke test. [Implementation details and output dictionary](docs/methods.md) explain the diagnostics and missing values.

## Research status

| Question | Approach | Status |
|---|---|---|
| What distorts τ? | Paired simulations across duration, lag, sampling, noise, smoothing and dropout | 12,300 traces, 24,600 fits |
| Which curve fits the observations? | Four worked examples plus two-rate records with two delays and two windows | 800 additional single-rate fits |
| How repeatable are τ and HRR60? | Standardized submaximal sessions, absolute-agreement ICC, typical error and MDC95 | Planned |
| Does a wrist sensor agree with ECG? | Simultaneous recordings, timing checks and repeated-measures limits of agreement | Planned |
| Does τ improve performance estimates? | Compare held-out error with and without τ using an independent cycling outcome | Planned |

## Selected references

1. Fecchio RY et al. (2019). [Reproducibility of post-exercise heart rate recovery indices](https://doi.org/10.1016/j.autneu.2019.102582). *Autonomic Neuroscience*.
2. Bretonneau Q et al. (2024). [Accuracy of heart-rate-recovery parameters assessed from a wrist-worn photoplethysmography monitor](https://doi.org/10.1123/ijspp.2023-0120). *International Journal of Sports Physiology and Performance*.
3. Pierpont GL, Stolpman DR, Gornick CC (2000). [Heart rate recovery post-exercise as an index of parasympathetic activity](https://doi.org/10.1016/S0165-1838(00)00090-4). *Journal of the Autonomic Nervous System*.
4. Imai K et al. (1994). [Early heart rate decay and vagal reactivation](https://pubmed.ncbi.nlm.nih.gov/7930286/). *Journal of the American College of Cardiology*.
5. Cole CR et al. (1999). [Heart-rate recovery immediately after exercise as a predictor of mortality](https://doi.org/10.1056/NEJM199910283411804). *New England Journal of Medicine*.
6. Buchheit M (2014). [Monitoring training status with HR measures](https://doi.org/10.3389/fphys.2014.00073). *Frontiers in Physiology*.

## Project lead and licensing

**Ian Caetano Quadrado, PhD** · Exercise science and applied data analysis · Brasília, Brazil

Independent simulation project. The code and examples were prepared with AI assistance. No institutional source code, doctoral data or personal wearable records are included. No open-source license has been selected for this release.
