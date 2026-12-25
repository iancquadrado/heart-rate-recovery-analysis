"""Constrained least squares for HR recovery. Time is in seconds throughout."""
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student

from .signal import check


def curve(t, p, model):
    """Parameterizations: floor, amplitude, tau, [delay] or [weight, slow-fast]."""
    floor, amp, tau = p[:3]
    t = np.asarray(t, dtype=float)
    if model == "delayed":
        t = np.maximum(0, t - p[3])
    decay = np.exp(-t / tau)
    if model == "bi":
        decay = p[3] * decay + (1 - p[3]) * np.exp(-t / (tau + p[4]))
    elif model not in ("mono", "delayed"):
        raise ValueError("Unknown model.")
    return floor + amp * decay


def jac(t, p, model):
    """Right derivative at an exact delay knot. Bi fits use finite differences."""
    _, a, tau = p[:3]
    u = np.maximum(t - p[3], 0) if model == "delayed" else t
    e = np.exp(-u / tau)
    cols = [np.ones_like(t), e, a * e * u / tau**2]
    if model == "delayed":
        cols.append(a * e * (t > p[3]) / tau)
    return np.column_stack(cols)


def aicc(n, rss, p):
    """Gaussian iid working model. Count the fitted error variance as well."""
    k = p + 1
    if n <= k + 1 or rss <= 1e-16 * n:
        return np.nan
    return n * np.log(rss / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1)


def boundary_labels(p, low, high, model):
    """Label the bounded optimization coordinates, including the side."""
    names = ["hr_inf", "amplitude", "tau" if model != "bi" else "tau_fast"]
    if model == "delayed":
        names += ["delay"]
    elif model == "bi":
        names += ["fast_weight", "slow_minus_fast"]
    labels = []
    for name, value, lo, hi in zip(names, p, low, high, strict=True):
        if value - lo < 1e-4:
            labels.append(name + "_lower")
        if hi - value < 1e-4:
            labels.append(name + "_upper")
    return "|".join(labels)


def fit(t, y, model="mono", *, warm=None):
    """Return fitted parameters and diagnostics. Raise on unusable input or failure."""
    t, y = check(t, y)
    if len(t) < 8 or np.ptp(y) < 1e-8:
        raise ValueError("Need eight or more observations and a varying outcome.")
    base = float(np.clip(np.median(y[-5:]), 30., 145.))
    amplitude = float(np.clip(y[0] - base, 5., 170.))
    low, high = [20, .01, 2], [160, 220, 300]
    starts = [[base, amplitude, 45]]
    if model == "delayed":
        cap = min(30., float(t[-1]) * .8)
        low += [0]
        high += [cap]
        # Include the nested, zero-delay solution as a second start.
        ref = fit(t, y)[0] if warm is None else warm
        starts = [[base, amplitude, 45, min(4., cap * .5)], [*ref, 0.]]
    elif model == "bi":
        low += [.001, 1]
        high += [.999, 400]
        starts = [[base, amplitude, tf, w, dt] for tf, w, dt in
                  [(10, .3, 70), (25, .65, 100), (40, .8, 180)]]
    elif model != "mono":
        raise ValueError("Choose mono, delayed or bi.")
    options = []
    for x in starts:
        res = least_squares(lambda v: curve(t, v, model) - y, x, bounds=(low, high),
                            jac="2-point" if model == "bi" else lambda v: jac(t, v, model),
                            x_scale="jac", max_nfev=500)
        if res.success and np.all(np.isfinite(res.x)):
            options.append(res)
    if not options:
        raise RuntimeError("No converged fit.")
    r = min(options, key=lambda v: v.cost)
    p, eps = r.x, -r.fun
    n, k = len(t), len(p)
    rss = float(eps @ eps)
    bound_hits = boundary_labels(p, low, high, model)
    bound = bool(bound_hits)
    norms = np.linalg.norm(r.jac, axis=0)
    cond = np.linalg.cond(r.jac / np.where(norms > 0, norms, 1.))
    lag1 = np.nan
    if rss > n * 1e-16 and min(np.std(eps[:-1]), np.std(eps[1:])) > 0:
        lag1 = np.corrcoef(eps[:-1], eps[1:])[0, 1]
    out = dict(model=model, n=n, hr_inf_bpm=p[0], amplitude_bpm=p[1],
               tau_hat_s=p[2] if model != 'bi' else np.nan,
               delay_hat_s=p[3] if model == "delayed" else np.nan,
               fast_s=p[2] if model == "bi" else np.nan,
               slow_s=p[2] + p[4] if model == "bi" else np.nan,
               fast_weight=p[3] if model == "bi" else np.nan,
               rmse_bpm=np.sqrt(rss / n), aicc_iid=aicc(n, rss, k),
               lag1_resid=lag1, bound=bound, bound_hits=bound_hits, condition=cond,
               corr_floor_tau=np.nan, tau_low_iid_s=np.nan, tau_high_iid_s=np.nan)
    if model != "bi" and cond < 1e6 and rss > n * 1e-16:
        v = np.linalg.pinv(r.jac)
        cov = (v @ v.T) * (rss / (n - k))
        out["corr_floor_tau"] = cov[0, 2] / np.sqrt(cov[0, 0] * cov[2, 2])
        if not bound:
            half = student.ppf(.975, n - k) * np.sqrt(cov[2, 2])
            out.update(tau_low_iid_s=p[2] - half, tau_high_iid_s=p[2] + half)
    if model == "bi":
        reason = "two_time_constants"
    elif bound:
        reason = "at_bound"
    elif not (cond < 1e6):
        reason = "ill_conditioned"
    elif rss <= n * 1e-16:
        reason = "negligible_residuals"
    else:
        reason = "issued"
    out["interval_status"] = reason
    return p, out
