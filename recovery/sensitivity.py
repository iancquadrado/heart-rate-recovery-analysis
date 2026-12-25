"""Report the original HRR60 comparator and a paired two-rate sensitivity study."""
import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .benchmark import save_csv
from .models import fit
from .signal import Case, simulate, truth, metrics


def mean(a):
    return float(np.mean(a)) if len(a) else np.nan


def sd(a):
    return float(np.std(a, ddof=1)) if len(a) > 1 else np.nan


def contrasts(out):
    """Compare by available cases and by paired seeds on the same truth scale."""
    labels = ["window-300-lag-0", "window-300-lag-5", "window-300-lag-15", "combined"]
    values = defaultdict(dict)
    with gzip.open(out/"trials.csv.gz", "rt", encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            label, model = r["scenario"], r["model"]
            if label not in labels or float(r["tau"]) != 45:
                continue
            key = int(r["seed"])
            if r["status"] == "ok":
                values[label, model][key] = float(r["tau_hat_s"])
            if model == "mono" and r.get("hrr60_bpm"):
                values[label, "hrr60"][key] = float(r["hrr60_bpm"])
    rows = []
    ref = Case()
    for label in labels:
        for metric in ("mono", "delayed", "hrr60"):
            den = ref.start - truth(60, ref) if metric == "hrr60" else ref.tau
            x, b = values[label, metric], values[labels[0], metric]
            pair = [x[k]-b[k] for k in sorted(x.keys() & b.keys())]
            observed = np.array(list(x.values()))
            delta = mean(observed)-mean(list(b.values()))
            rows.append(dict(scenario=label, metric=metric, unit="bpm" if metric=="hrr60" else "s",
                             truth=den, observed_n=len(x), baseline_n=len(b), mean=mean(observed),
                             mean_error=mean(observed-den), mae=mean(np.abs(observed-den)),
                             shift=delta, shift_pct_truth=100*delta/den,
                             paired_n=len(pair), paired_shift=mean(pair),
                             paired_shift_pct_truth=100*mean(pair)/den))
    save_csv(out/"hrr60_comparison.csv", rows)


def profile_check(t, signals):
    """Search delay and tau with amplitude and asymptote profiled out.

    A grid followed by local refinement provides an independent numerical check.
    It is restricted to the 5 s two-rate conditions used in this experiment.
    """
    centered = signals - signals.mean(axis=1, keepdims=True)
    taus = np.unique(np.r_[np.geomspace(2, 300, 100), np.arange(26, 49, .25)])
    best = np.full(len(signals), -np.inf)
    initial = np.zeros((len(signals), 2))
    for delay in np.arange(301)/10:
        x = np.exp(-np.maximum(t-delay, 0)/taus[:, None])
        z = x-x.mean(axis=1, keepdims=True)
        ss = np.sum(z*z, axis=1)
        proj = centered @ z.T
        amps = proj/ss
        floors = signals.mean(axis=1, keepdims=True) - amps*x.mean(axis=1)
        feasible = (amps >= .01) & (amps <= 220) & (floors >= 20) & (floors <= 160)
        score = np.where(feasible, proj/np.sqrt(ss), -np.inf)
        pick = score.argmax(axis=1)
        value = score.max(axis=1)
        take = value > best
        initial[take, 0] = taus[pick[take]]
        initial[take, 1] = delay
        best[take] = value[take]

    def objective(p, y):
        v = np.exp(-np.maximum(t-p[1], 0)/p[0])
        z = v-v.mean()
        a = z @ y / (z @ z)
        b = y.mean()-a*v.mean()
        if not (20 <= b <= 160 and .01 <= a <= 220):
            return 1e12
        return float(np.sum((y-(a*v+b))**2))

    for x0, y, score in zip(initial, signals, best):
        if not np.isfinite(score):
            raise RuntimeError("No feasible interior grid point")
        r = minimize(objective, x0, args=(y,), method="Nelder-Mead",
                     bounds=[(2, 300), (0, 30)], options=dict(xatol=1e-7, fatol=1e-8))
        if not r.success:
            raise RuntimeError("Profile check did not converge")
        yield r.x[0], r.x[1], r.fun


def two_rate(out, repeats, seed):
    """Use the same 300 s record and its prefix. No true single tau exists."""
    rows, groups = [], []
    for delay in [0, 5]:
        c = Case(tau=18, fast_fraction=.55, slow_tau=105, delay=delay)
        hr_ref = c.start-truth(60, c)
        traces = np.stack([simulate(c, seed+i)[1] for i in range(repeats)])
        for duration in [120, 300]:
            t = np.arange(duration+1, dtype=float)
            signals = traces[:, :duration+1]
            params = dict(delay_s=delay, window_s=duration, fast_tau_s=c.tau,
                          slow_tau_s=c.slow_tau, fast_fraction=c.fast_fraction)
            checks = list(profile_check(t, signals)) if delay else None
            for model in ["mono", "delayed"]:
                block = []
                for i, y in enumerate(signals):
                    _, f = fit(t, y, model)
                    # The local single-rate interval has no single true target here.
                    row = dict(**params, model=model, seed=seed+i,
                               tau_hat_s=f["tau_hat_s"], delay_hat_s=f["delay_hat_s"],
                               hr_inf_bpm=f["hr_inf_bpm"], bound_hits=f["bound_hits"],
                               rmse_bpm=f["rmse_bpm"], hrr60_bpm=metrics(t,y)["hrr60_bpm"])
                    if model == "delayed" and checks is not None:
                        a, b, rss = checks[i]
                        row.update(profile_tau_s=a, profile_delay_s=b,
                                   rss_reduction=f["rmse_bpm"]**2*len(t)-rss)
                    block.append(row)
                rows.extend(block)
                tau = [r["tau_hat_s"] for r in block]
                lag = [r["delay_hat_s"] for r in block]
                hr = [r["hrr60_bpm"] for r in block]
                group = dict(**params, model=model, n=len(block),
                             tau_mean_s=mean(tau), tau_sd_s=sd(tau),
                             delay_mean_s=mean(lag), delay_sd_s=sd(lag),
                             hr_inf_mean_bpm=mean([r["hr_inf_bpm"] for r in block]),
                             delay_lower_n=sum("delay_lower" in r["bound_hits"] for r in block),
                             hrr60_ref_bpm=hr_ref, hrr60_mean_bpm=mean(hr),
                             hrr60_bias_bpm=mean(hr)-hr_ref)
                if model == "delayed" and checks is not None:
                    group.update(profile_tau_mean_s=mean([r["profile_tau_s"] for r in block]),
                                 profile_delay_mean_s=mean([r["profile_delay_s"] for r in block]),
                                 profile_rss_gain_gt_001_n=sum(r["rss_reduction"]>.01 for r in block))
                groups.append(group)
    save_csv(out/"two_rate_trials.csv", rows)
    save_csv(out/"two_rate_summary.csv", groups)


def run(out):
    meta = json.loads((out/"run.json").read_text(encoding="utf-8"))
    contrasts(out)
    two_rate(out, meta["repeats"], meta["seed"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run"))
    run(parser.parse_args().out)
