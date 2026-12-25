"""Deterministic unit and end-to-end tests. No external data required."""
import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from recovery.benchmark import run, grid
from recovery.models import aicc, curve, fit, jac
from recovery.signal import Case, metrics, simulate, truth


class TestSignal(unittest.TestCase):
    def test_bounds(self):
        for args in (dict(tau=0), dict(step=0), dict(delay=-2), dict(missing=1),
                     dict(smooth=1.5), dict(noise=-1), dict(start=50), dict(tau=np.nan)):
            with self.assertRaises(ValueError):
                Case(**args)

    def test_lag(self):
        case = Case(delay=5, noise=0)
        t, y = simulate(case, 0)
        np.testing.assert_allclose(y[:6], 175)
        np.testing.assert_allclose(y[5:], truth(t[:-5], case))

    def test_smoothing_uses_only_the_past(self):
        c = Case(delay=2, noise=0, smooth=3)
        _, y = simulate(c, 9)
        self.assertAlmostEqual(y[2], 175)
        self.assertAlmostEqual(y[3], (350 + truth(1, c))/3)

    def test_paired_short_and_long(self):
        t1, y1 = simulate(Case(duration=60, missing=.2), 2026)
        t2, y2 = simulate(Case(duration=300, missing=.2), 2026)
        np.testing.assert_allclose(y1, y2[t2 <= 60])
        np.testing.assert_array_equal(t1, t2[t2 <= 60])
        self.assertEqual(t1[0], 0)

    def test_exact_time_metrics(self):
        t = np.arange(181.)
        d = metrics(t, 175 - .4*t)
        self.assertAlmostEqual(d["hrr60_bpm"], 24.)
        self.assertAlmostEqual(d["slope30_bpm_s"], -.4)
        self.assertAlmostEqual(d["auc180_bpm_s"], .4*180**2/2)
        self.assertAlmostEqual(d["mean_drop180_bpm"], 36)
        self.assertTrue(np.isnan(d["hrr300_bpm"]))

    def test_t30_is_log_linear(self):
        t = np.arange(31.)
        self.assertAlmostEqual(metrics(t, 175*np.exp(-t/97))["t30_s"], 97)
        self.assertTrue(np.isnan(metrics(t, 160+t)["t30_s"]))

    def test_missing_and_gaps(self):
        t = np.r_[0:53, 67:181]
        d = metrics(t, 175-.3*t)
        self.assertTrue(np.isnan(d["hrr60_bpm"]))
        self.assertTrue(np.isnan(d["auc180_bpm_s"]))

    def test_invalid_inputs(self):
        for t, y in [([0, 0], [150, 140]), ([1], [170]), ([0], [-2]), ([0], [np.nan])]:
            with self.assertRaises(ValueError):
                metrics(t, y)
        with self.assertRaises(ValueError):
            fit(np.arange(60), np.ones(60)*150)
        with self.assertRaises(ValueError):
            fit(np.arange(7), 150 - np.arange(7))


class TestModels(unittest.TestCase):
    def test_known_mono(self):
        t, y = simulate(Case(noise=0, tau=63), 5)
        p, diag = fit(t, y)
        np.testing.assert_allclose(p, [90, 85, 63], atol=1e-5)
        self.assertTrue(np.isnan(diag["aicc_iid"]))

    def test_known_delay(self):
        for delay in (0, 5, 15):
            t, y = simulate(Case(noise=0, delay=delay), 101)
            p, _ = fit(t, y, "delayed")
            np.testing.assert_allclose(p, [90, 85, 45, delay], atol=1e-4)

    def test_known_bi(self):
        t, y = simulate(Case(noise=0, tau=18, fast_fraction=.55, slow_tau=105), 3)
        p, d = fit(t, y, "bi")
        np.testing.assert_allclose(p, [90, 85, 18, .55, 87], atol=1e-4)
        self.assertTrue(np.isnan(d["tau_hat_s"]))
        self.assertAlmostEqual(d["slow_s"], 105, places=4)

    def test_derivative(self):
        t = np.arange(40.)
        p = np.array([84., 65., 31., 5.4])
        delta = np.eye(4) * 1e-5
        numeric = np.column_stack([(curve(t,p+d,'delayed')-curve(t,p-d,'delayed'))/2e-5
                                   for d in delta])
        np.testing.assert_allclose(jac(t, p, "delayed"), numeric, atol=1e-6)

    def test_aicc_includes_variance(self):
        self.assertAlmostEqual(aicc(20, 20, 3), 8 + 40/15)
        self.assertTrue(np.isnan(aicc(7, 2, 5)))

    def test_time_constant_uncertainty(self):
        t, y = simulate(Case(), 2026)
        _, d = fit(t, y)
        self.assertLess(d["tau_low_iid_s"], d["tau_hat_s"])
        self.assertGreater(d["tau_high_iid_s"], d["tau_hat_s"])
        self.assertLess(abs(d["corr_floor_tau"]), 1)

    def test_paired_benchmark(self):
        self.assertEqual(len(set(grid())), 123)
        cases = [("test", Case(delay=5)), ("too_sparse", Case(duration=30, step=10))]
        with tempfile.TemporaryDirectory() as temp, patch("recovery.benchmark.grid", return_value=cases):
            out = Path(temp)
            run(out, 2, 10)
            meta = json.loads((out/"run.json").read_text())
            self.assertEqual(meta["failures"], 4)
            with (out/"summary.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[0]["hrr60_bias_bpm"], rows[1]["hrr60_bias_bpm"])
            self.assertEqual(rows[-1]["fitted"], "0")


if __name__ == "__main__":
    unittest.main()
