import unittest
from pathlib import Path
import numpy as np
from scattercone import capture, weights, read_scan


class TestScatter(unittest.TestCase):
    def test_tilted_lambertian(self):
        for c, h in [(0, 90), (27, 11), (60, 30), (0.001, .01), (4, 25)]:
            f = capture([0, 32, 90], np.full(3, .4/np.pi), c, h).fraction
            expected = .4*np.cos(np.radians(c))*np.sin(np.radians(h))**2
            self.assertAlmostEqual(f/expected, 1, places=8)

    def test_grazing_half_disk(self):
        self.assertAlmostEqual(weights([0, 90], 90, 90).sum(), np.pi/2)

    def test_linear_brdf(self):
        # Integral of theta sin(theta) cos(theta) over a hemisphere.
        self.assertAlmostEqual(weights([0, 90], 0, 90) @ np.array([0, np.pi/2]), np.pi**2/4)

    def test_covariance(self):
        t = [0, 30, 50, 90]
        w = weights(t, 30, 17)
        b = np.array([.02, .05, .01, .02])
        s = b/10
        result = capture(t, b, 30, 17, incident_w=4, sigma=s, calibration_rel=.03)
        cov = np.diag(s*s) + .03**2*np.outer(b, b)
        self.assertAlmostEqual(result.sigma_w, 4*np.sqrt(w @ cov @ w))

    def test_invalid_inputs(self):
        for t in ([3, 10], [0, 10, 10], [0, np.nan], [0, 91]):
            with self.assertRaises(ValueError):
                weights(t, 7, 5)
        for b in ([-1, 0], [1, 1], [1], [np.nan, 0]):
            with self.assertRaises(ValueError):
                capture([0, 90], b, 0, 90)

    def test_material_ranking(self):
        scans = [read_scan(Path(__file__).with_name(f"finish_{i}.csv")) for i in "ab"]
        def diff(c):
            a, b = [capture(t, y, c, 3).fraction for t, y, _ in scans]
            return a-b
        self.assertGreater(diff(0), 0)
        self.assertLess(diff(15), 0)
