"""Audit published comparisons, interval denominators and template resolution."""
import csv
import gzip
from pathlib import Path
import unittest

import numpy as np

from recovery.models import boundary_labels
from recovery.report import readfile
from recovery.sensitivity import profile_check
from recovery.signal import Case, simulate

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT/"results"


class TestPublishedSensitivity(unittest.TestCase):
    def test_sides_and_parameters(self):
        label = boundary_labels([20,220,55,0], [20,.01,2,0], [160,220,300,30], "delayed")
        self.assertEqual(label, "hr_inf_lower|amplitude_upper|delay_lower")

    def test_bounds_and_intervals(self):
        rows = readfile(RESULTS/"summary.csv")
        full = [r for r in rows if r["tau"] == "45" and r["model"] == "delayed"]
        for r in rows:
            self.assertEqual(int(r["iid_intervals_n"]) + int(r["iid_unavailable_n"]),
                             int(r["trials"]))
            self.assertLessEqual(int(r["iid_covered_n"]), int(r["iid_intervals_n"]))
        for name, count, covered in [("window-300-lag-0",55,54),("smooth-11",100,40)]:
            s = next(r for r in full if r["scenario"] == name)
            self.assertEqual(int(s["delay_lower_n"]), 100-count)
            self.assertEqual(int(s["iid_intervals_n"]), count)
            self.assertEqual(int(s["iid_covered_n"]), covered)
        with gzip.open(RESULTS/"trials.csv.gz","rt",encoding="utf-8") as f:
            base = [r for r in csv.DictReader(f) if r["model"]=="delayed" and
                    r["scenario"] == "window-300-lag-0" and r["tau"]=="45"]
        self.assertEqual(sum(r["bound_hits"]=="delay_lower" for r in base),45)
        for r in base:
            self.assertEqual(r["interval_status"]=="issued", bool(r["tau_low_iid_s"]))

    def test_hrr_reference_and_counts(self):
        rows = readfile(RESULTS/"hrr60_comparison.csv")
        h = {r["scenario"]:r for r in rows if r["metric"] == "hrr60"}
        q = 85 * (1-np.exp(-60/45))
        for name, target in [("window-300-lag-5",-4.2),("window-300-lag-15",-14.2),("combined",-5.8)]:
            delta = float(h[name]["mean"])-float(h["window-300-lag-0"]["mean"])
            self.assertAlmostEqual(100*delta/q,float(h[name]["shift_pct_truth"]),places=6)
            self.assertEqual(round(100*delta/q,1), target)
        self.assertEqual(int(h["combined"]["paired_n"]),84)

    def test_same_records_in_both_windows(self):
        rows = readfile(RESULTS/"two_rate_trials.csv")
        self.assertEqual(len(rows),800)
        both = {(r["seed"],r["model"],r["delay_s"],r["window_s"]):r for r in rows}
        for (seed, model, delay, w), row in both.items():
            self.assertEqual(row["hrr60_bpm"],both[seed,model,delay,"300"]["hrr60_bpm"])
        for w, tau, lag in [("120",29.90,3.88),("300",45.69,.63)]:
            a = [float(r["tau_hat_s"]) for r in rows if r["window_s"]==w and
                 r["model"]=="mono" and r["delay_s"]=="0"]
            b = [float(r["delay_hat_s"]) for r in rows if r["window_s"]==w and
                 r["model"]=="delayed" and r["delay_s"]=="5"]
            self.assertEqual((len(a),len(b)), (100,100))
            self.assertAlmostEqual(np.mean(a),tau,places=2)
            self.assertAlmostEqual(np.mean(b),lag,places=2)

    def test_profile_recovers_exact_lag(self):
        t,y = simulate(Case(delay=5,noise=0,duration=120),2026)
        tau,d,rss = next(profile_check(t,y[None,:]))
        self.assertAlmostEqual(tau,45,places=4)
        self.assertAlmostEqual(d,5,places=4)
        self.assertLess(rss,1e-8)

    def test_embedded_report(self):
        template = (ROOT/"recovery"/"explorer_template.txt").read_text(encoding="utf-8")
        page = (RESULTS/"explorer.html").read_text(encoding="utf-8")
        self.assertEqual(template.count("__DATA__"),1)
        self.assertNotIn("__DATA__",page)
        self.assertIn('"two":[',page)
        self.assertIn('"changes":[',page)
