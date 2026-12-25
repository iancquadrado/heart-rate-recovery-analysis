"""Small, paired Monte Carlo study. Run from the project root as a module."""
import argparse
import csv
import gzip
import json
import platform
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import scipy
import matplotlib

from .signal import Case, truth, simulate, metrics
from .models import fit, curve


def grid():
    for tau in (25, 45, 80):
        ref = Case(tau=tau)
        for duration in (30, 60, 90, 120, 180, 300):
            for delay in (0, 2, 5, 10, 15):
                yield f"window-{duration}-lag-{delay}", replace(ref, duration=duration, delay=delay)
        for param, values in (("step", (2, 5, 10)), ("missing", (.05, .10, .20)),
                              ("noise", (1, 4)), ("smooth", (5, 11))):
            for value in values:
                yield f"{param}-{value}", replace(ref, **{param: value})
        yield "combined", replace(ref, delay=5, smooth=5, step=2, missing=.1)


def tidy(d):
    return {k: (round(float(v), 8) if np.isfinite(v) else "")
            if isinstance(v, (np.floating, float)) else v for k, v in d.items()}


def save_csv(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(map(tidy, rows))


def summarize(rows, case):
    ok = [r for r in rows if r["status"] == "ok"]
    out = dict(trials=len(rows), fitted=len(ok), failed=len(rows) - len(ok))
    if not ok:
        return out
    errors = np.array([r["tau_hat_s"] - case.tau for r in ok])
    hr = [r["hrr60_bpm"] for r in rows if np.isfinite(r["hrr60_bpm"])]
    href = case.start - truth(60, case)
    valid = [r for r in ok if np.isfinite(r["tau_low_iid_s"])]
    corr = [abs(r["corr_floor_tau"]) for r in ok if np.isfinite(r["corr_floor_tau"])]
    delays = [r["delay_hat_s"] for r in ok if np.isfinite(r["delay_hat_s"])]
    hits = [r["bound_hits"].split("|") for r in ok]
    for key in ("hr_inf", "amplitude", "tau", "delay"):
        for side in ("lower", "upper"):
            tag = f"{key}_{side}"
            out[tag + "_n"] = sum(tag in row for row in hits)
    out.update(
        tau_mean_s=case.tau + errors.mean(), tau_bias_s=errors.mean(),
        tau_bias_mcse_s=errors.std(ddof=1) / np.sqrt(len(ok)) if len(ok)>1 else np.nan,
        tau_mae_s=np.abs(errors).mean(), tau_rmse_s=np.sqrt(np.mean(errors**2)),
        tau_p025_s=case.tau + np.quantile(errors, .025),
        tau_median_s=case.tau + np.median(errors),
        tau_p975_s=case.tau + np.quantile(errors, .975),
        within10_pct=100 * np.sum(np.abs(errors) <= .1 * case.tau) / len(rows),
        at_bound_n=sum(r["bound"] for r in ok),
        median_abs_corr=np.median(corr) if corr else np.nan,
        delay_mean_s=np.mean(delays) if delays else np.nan,
        iid_intervals_n=len(valid),
        iid_covered_n=sum(int(r["tau_low_iid_s"] <= case.tau <= r["tau_high_iid_s"]) for r in valid),
        iid_unavailable_n=len(rows) - len(valid),
        iid_availability_pct=100*len(valid)/len(rows),
        iid_coverage_pct=100*np.mean([r['tau_low_iid_s'] <= case.tau <= r['tau_high_iid_s']
                                      for r in valid]) if valid else np.nan,
        hrr60_n=len(hr), hrr60_bias_bpm=np.mean(hr)-href if hr else np.nan,
        hrr60_mae_bpm=np.mean(np.abs(np.asarray(hr)-href)) if hr else np.nan)
    return out


def comparison(out, seed):
    """Same observation indices for all candidate models within each case."""
    cases = {"immediate": Case(), "lagged": Case(delay=5),
             "two_rates": Case(tau=18, fast_fraction=.55, slow_tau=105),
             "mixed": Case(delay=5, smooth=5, step=2, missing=.1)}
    table, samples = [], []
    for name, c in cases.items():
        t, y = simulate(c, seed)
        obs = [dict(example=name, t_s=x, truth_bpm=ref, observed_bpm=h)
               for x, ref, h in zip(t, truth(t, c), y)]
        for model in ("mono", "delayed", "bi"):
            p, d = fit(t, y, model)
            table.append(dict(example=name, seed=seed, **d, **metrics(t, y)))
            for row, pred in zip(obs, curve(t, p, model)):
                row[model+"_bpm"] = pred
                row[model+"_resid_bpm"] = row["observed_bpm"] - pred
        samples.extend(obs)
    save_csv(out/"comparison.csv", table)
    save_csv(out/"examples.csv", samples)


def run(out, repeats, seed):
    out.mkdir(exist_ok=True, parents=True)
    summary, allrows = [], []
    for label, case in grid():
        meta = dict(scenario=label, **asdict(case))
        trials = {"mono": [], "delayed": []}
        for i in range(repeats):
            t, y = simulate(case, seed+i)
            common = dict(**meta, seed=seed+i, **metrics(t, y))
            warm = None
            for model in trials:
                try:
                    params, stats = fit(t, y, model, warm=warm)
                    if model == "mono":
                        warm = params
                    row = dict(**common, status="ok", **stats)
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as error:
                    row = dict(**common, model=model, status=str(error), n=len(t))
                trials[model].append(row)
                allrows.append(row)
        for model, rows in trials.items():
            summary.append(dict(**meta, model=model, **summarize(rows, case)))
    save_csv(out/"summary.csv", summary)
    # Compressed long table for independent reanalysis.
    with gzip.open(out/"trials.csv.gz", "wt", encoding="utf-8", newline="") as f:
        keys = list(dict.fromkeys(k for row in allrows for k in row))
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(map(tidy, allrows))
    comparison(out, seed)
    manifest = dict(seed=seed, repeats=repeats, cases=len(summary)//2, traces=len(allrows)//2,
                    attempted_fits=len(allrows), failures=sum(s["failed"] for s in summary),
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    matplotlib=matplotlib.__version__)
    (out/"run.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run"))
    parser.add_argument("--repeats", type=int, default=100)
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    if args.repeats < 1 or args.seed < 0:
        parser.error("Use positive repeats and a nonnegative seed.")
    print(json.dumps(run(args.out, args.repeats, args.seed), indent=2))
