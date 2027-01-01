"""Small analytic tests and consistency checks on saved run products. No downloads."""
import csv
import json
from pathlib import Path
import sys
import unittest

import jax
import jax.numpy as j
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
sys.path.insert(0, str(ROOT / "vacuum"))
sys.path.insert(0, str(ROOT / "strain"))
from curvature import exact_curvature, RESOLUTIONS
from pulse import beam, FREQUENCIES, STEPS
from comparator import EVENTS, fit_binary, p


def rows(filename):
    with (OUT / filename).open() as f:
        return list(csv.DictReader(f))


class Analytic(unittest.TestCase):
    def test_constant_rotation(self):
        angle = 0.41
        c, s = np.cos(angle), np.sin(angle)
        rot = np.array([[c, -s], [s, c]])
        original = np.asarray(beam(32., 4096, 0., 0.))
        rotated = np.asarray(beam(32., 4096, angle, 0.))
        self.assertEqual(original.dtype, np.float64)
        np.testing.assert_allclose(rotated, rot @ original @ rot.T, atol=1e-11)

    def test_free_beam(self):
        sol = np.asarray(beam(0., 1024))
        np.testing.assert_allclose(sol[:, 0], np.linspace(0, 8, 1025)[:,None,None]*np.eye(2))
        np.testing.assert_allclose(sol[:, 1], np.broadcast_to(np.eye(2), (1025, 2, 2)))

    def test_kasner(self):
        def metric(x):
            return j.diag(j.array([-1., x[0]**(-2/3), x[0]**(4/3), x[0]**(4/3)]))
        t = np.array([0.25, 0.8, 1.0, 5.0])
        k, ric = exact_curvature(metric, np.c_[t, t*0, t*0, t*0])
        np.testing.assert_allclose(k, 64/(27*t**4), rtol=1e-12)
        np.testing.assert_allclose(ric, 0., atol=1e-12)

    def test_binary_lags_and_coefficients(self):
        # Non-orthogonal, compact basis and a zero-noise pair with a known delay.
        x = p.t-16.
        window = j.exp(-0.5*(x/.012)**2)
        basis = window*j.stack([j.cos(800*x), j.sin(800*x)+.2*j.cos(800*x)])
        amp = j.array([[.25, .6], [-.3, .7]])
        shift = j.array([100, 72])
        data = jax.vmap(j.roll)(amp@basis, shift)
        w = j.broadcast_to((p.f >= 32) & (p.f <= 400), (2, len(p.f))).astype(float)
        fft = j.fft.rfft(data)
        model, positions, coeff = fit_binary(fft, basis, w, 16.02)
        np.testing.assert_array_equal(positions, shift + j.argmax(j.sum(basis**2, axis=0)))
        np.testing.assert_allclose(coeff, amp, atol=1e-10)
        np.testing.assert_allclose(model, fft, atol=1e-10)


class Results(unittest.TestCase):
    def test_originals(self):
        pairs = (("strain_reference.txt", "strain/output.txt"),
                 ("analysis.txt", "bursts/results.txt"),
                 ("gw150914_control.txt", "candidates/result.txt"))
        for output, reference in pairs:
            self.assertEqual((OUT/output).read_bytes(), (ROOT/reference).read_bytes())
        # Allow round-off in the vacuum record on other CPU architectures.
        actual = (OUT / "reproduction.txt").read_text().splitlines()
        expected = (ROOT / "vacuum/run.txt").read_text().splitlines()
        self.assertEqual(len(actual), len(expected))
        for a, b in zip(actual[1:], expected[1:]):
            self.assertEqual(len(a.split()), len(b.split()))
            for x, y in zip(a.split(), b.split()):
                try:
                    val = float(y)
                except ValueError:
                    self.assertEqual(x, y)
                else:
                    np.testing.assert_allclose(float(x), val, atol=1e-8, rtol=1e-6)

    def test_pulse(self):
        records = rows("pulse.csv")
        roots = json.loads((OUT / "roots.json").read_text())
        for n in STEPS:
            block = [r for r in records if int(r["n"]) == n]
            self.assertEqual(tuple(int(r["w"]) for r in block), FREQUENCIES)
            for key in ("max_frobenius", "pre_primitive_error", "post_primitive_error",
                        "local_mean_error"):
                self.assertTrue(np.all(np.diff([float(r[key]) for r in block]) < 0))
            self.assertLess(max(float(r["wronskian"]) for r in block), 1e-8)
            self.assertLess(float(block[-1]["max_frobenius"]), .005)
        fine = block[-1]
        self.assertEqual(int(fine["w"]), roots["w"])
        np.testing.assert_allclose([float(fine[k]) for k in ("focus_1", "focus_2")],
                                   roots["roots"], atol=2e-9, rtol=0)
        np.testing.assert_array_equal(np.sign(roots["determinants"]), [1, -1, 1])

    def test_independent_curvature(self):
        for case in ("KP", "same", "opposite"):
            block = [r for r in rows("curvature.csv") if r["case"] == case]
            self.assertEqual(tuple(int(r["n"]) for r in block), RESOLUTIONS)
            for key in ("scaled_max_diff", "max_abs_Ricci"):
                values = np.array([float(r[key]) for r in block])
                np.testing.assert_allclose(values[:-1]/values[1:], 4, rtol=.2)
            if case == "KP":
                self.assertLess(float(block[-1]["exact_scaled_error"]), 2e-7)
            else:
                full, warp = [[float(r[k]) for r in block] for k in ("K_full", "K_warp")]
                extrapolate = lambda k: (4*k[-1]-k[-2])/3
                self.assertLess(abs(extrapolate(full)-extrapolate(warp)), 1e-4)

    def test_placements(self):
        trials = rows("placements.csv")
        summary = rows("placement_summary.csv")
        initial = {r["signal"]: float(r["injected_high_gain"]) for r in rows("injections.csv")}
        self.assertEqual(len(summary), 6)
        self.assertEqual(len(trials), 480)
        for group in summary:
            block = [r for r in trials if (r["signal"], r["level"]) ==
                     (group["signal"], group["level"])]
            self.assertEqual(len({(r["phase_deg"], r["t"]) for r in block}), 80)
            values = np.array([float(r["gain"]) for r in block])
            self.assertEqual(int(group["positive"]), sum(values > 0))
            np.testing.assert_allclose(np.percentile(values, [10, 50, 90]),
                                       [float(group[k]) for k in ("q10", "median", "q90")])
            if float(group["level"]) == 1.:
                duplicate, = [r for r in block if r["phase_deg"] == "0" and float(r["t"]) == 22.5]
                self.assertAlmostEqual(float(duplicate["gain"]), initial[group["signal"]], places=9)

    def test_detector_controls(self):
        fits = rows("binary.csv")
        self.assertEqual(len(fits), 2*len(EVENTS))
        for event in EVENTS:
            full, held = [r for r in fits if r["event"] == event]
            self.assertEqual((full["case"], held["case"]), ("full", "low_to_high"))
            self.assertAlmostEqual(float(full["power_gain_over_model"]), 1., places=9)
            for r in (full, held):
                self.assertLessEqual(abs(float(r["delay_ms"])), 40000/p.fs)
                self.assertLessEqual(float(r["after_at_original"]), float(r["after"]))
        self.assertAlmostEqual(float(fits[0]["before"]), 12.1052, places=4)
        control = rows("injections.csv")
        self.assertEqual(len(control), len(p.bank)+7)
        self.assertAlmostEqual(float(control[0]["noiseless_power_removed"]), 1., places=10)
        self.assertAlmostEqual(float(control[0]["noiseless_high_gain"]),
                               float(control[0]["high_fraction"]), places=10)
        for r in control:
            self.assertTrue(all(np.isfinite(float(v)) for k, v in r.items() if k != "signal"))
            self.assertTrue(0 <= float(r["noiseless_power_removed"]) <= 1.)


if __name__ == "__main__":
    unittest.main(verbosity=2)
