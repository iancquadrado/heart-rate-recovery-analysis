"""A 1 Hz heart-rate generator. This operates on bpm, not raw optical pulses."""
from dataclasses import dataclass, fields

import numpy as np


@dataclass(frozen=True)
class Case:
    tau: float = 45.
    duration: int = 300
    delay: int = 0
    step: int = 1
    smooth: int = 1
    noise: float = 2.
    missing: float = 0.
    start: float = 175.
    floor: float = 90.
    fast_fraction: float = 1.
    slow_tau: float = 105.

    def __post_init__(self):
        if not all(np.isfinite(getattr(self, f.name)) for f in fields(self)):
            raise ValueError("Parameters must be finite.")
        for n in (self.duration, self.delay, self.step, self.smooth):
            if not isinstance(n, (int, np.integer)):
                raise ValueError("Time settings must use whole seconds.")
        if min(self.duration, self.step, self.smooth) < 1 or self.delay < 0:
            raise ValueError("Invalid timing.")
        if not (self.start > self.floor > 0 and self.tau > 0 and self.noise >= 0):
            raise ValueError("Invalid HR, time constant or noise.")
        if not (0 <= self.missing < 1 and 0 < self.fast_fraction <= 1):
            raise ValueError("Invalid proportion.")
        if self.fast_fraction < 1 and self.slow_tau <= self.tau:
            raise ValueError("Require slow_tau > tau for the mixture.")


def truth(t, c):
    """Undistorted curve at times t, with constant pre-exercise-end history."""
    t = np.maximum(0., np.asarray(t, dtype=float))
    decay = np.exp(-t / c.tau)
    if c.fast_fraction < 1:
        decay = c.fast_fraction * decay + (1 - c.fast_fraction) * np.exp(-t / c.slow_tau)
    return c.floor + (c.start - c.floor) * decay


def simulate(c, seed):
    """Apply latency, white noise, a trailing average, decimation and dropout.

    Nonnegative timestamps draw the same innovations across case settings.
    Separate random streams keep smoothing prehistory and dropout independent.
    """
    streams = np.random.SeedSequence(seed).spawn(3)
    noise_rng, past_rng, drop_rng = map(np.random.default_rng, streams)
    t = np.arange(c.duration + 1)
    past = np.arange(1 - c.smooth, 0)
    z = np.r_[past_rng.standard_normal(len(past)), noise_rng.standard_normal(len(t))]
    hr = truth(np.r_[past, t] - c.delay, c) + c.noise * z
    smooth = np.convolve(hr, np.ones(c.smooth) / c.smooth, mode="valid")
    keep = (t % c.step == 0) & (drop_rng.random(len(t)) >= c.missing)
    keep[0] = True  # all trials have an end-of-exercise reference
    return t[keep].astype(float), smooth[keep]


def check(t, y):
    t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    if t.ndim != 1 or t.shape != y.shape or t.size == 0:
        raise ValueError("Expected nonempty one-dimensional series of equal length.")
    if not (np.isfinite(t).all() and np.isfinite(y).all() and (y > 0).all()):
        raise ValueError("HR must be positive and series must be finite.")
    if t[0] != 0 or (np.diff(t) <= 0).any():
        raise ValueError("Use increasing timestamps beginning at exercise cessation (0 s).")
    return t, y


def metrics(t, y):
    """Use exact observed endpoints. A missing endpoint never becomes an estimate."""
    t, y = check(t, y)
    yy = dict(zip(t, y))
    out = {f"hrr{s}_bpm": y[0] - yy.get(s, np.nan) for s in (30, 60, 120, 180, 300)}
    early = t <= 30
    out.update(t30_s=np.nan, slope30_bpm_s=np.nan, auc180_bpm_s=np.nan,
               mean_drop180_bpm=np.nan)
    if 30 in yy and early.sum() >= 4:
        x, z = t[early], y[early]
        u = x - x.mean()
        slope = u @ np.log(z) / (u @ u)
        out["t30_s"] = -1 / slope if slope < -1e-12 else np.nan
        out["slope30_bpm_s"] = u @ z / (u @ u)
    if 180 in yy:
        idx = t <= 180
        if np.diff(t[idx]).max() <= 10:
            area = np.trapezoid(y[0] - y[idx], t[idx])
            out.update(auc180_bpm_s=area, mean_drop180_bpm=area / 180)
    return out
