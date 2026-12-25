"""Cross-check the distributed tables against the compressed individual trials."""
import csv
import gzip
import json
import unittest
from collections import defaultdict
from pathlib import Path

import numpy as np


class TestReference(unittest.TestCase):
    def test_reported_errors(self):
        results = Path(__file__).resolve().parents[1] / "results"
        meta = json.loads((results / "run.json").read_text(encoding="utf-8"))
        errors = defaultdict(dict)
        with gzip.open(results / "trials.csv.gz", "rt", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                self.assertEqual(row["status"], "ok")
                key = row["scenario"], row["tau"], row["model"]
                seed = int(row["seed"])
                self.assertNotIn(seed, errors[key])
                errors[key][seed] = float(row["tau_hat_s"]) - float(row["tau"])
        self.assertEqual(len(errors), meta["cases"] * 2)
        self.assertEqual(sum(map(len, errors.values())), meta["attempted_fits"])
        seeds = set(range(meta["seed"], meta["seed"] + meta["repeats"]))
        with (results / "summary.csv").open(encoding="utf-8") as f:
            for row in csv.DictReader(f):
                trials = errors.pop((row["scenario"], row["tau"], row["model"]))
                self.assertEqual(set(trials), seeds)
                e = np.asarray(list(trials.values()))
                self.assertAlmostEqual(np.abs(e).mean(), float(row["tau_mae_s"]), places=6)
                self.assertAlmostEqual(e.mean(), float(row["tau_bias_s"]), places=6)
                self.assertAlmostEqual(np.sqrt((e**2).mean()), float(row["tau_rmse_s"]), places=6)
                pct = 100 * (np.abs(e) <= .1 * float(row["tau"])).mean()
                self.assertAlmostEqual(pct, float(row["within10_pct"]), places=6)
        self.assertFalse(errors)
