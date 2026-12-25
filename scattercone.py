"""Finite-aperture scatter at normal incidence. All public angles are in degrees."""
import argparse
import json
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad


def _axis(degrees):
    t = np.radians(np.asarray(degrees, dtype=float))
    if (t.ndim != 1 or t.size < 2 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0) or t[0] < 0 or t[-1] > np.pi/2):
        raise ValueError("Provide strictly increasing finite angles in [0, 90] degrees")
    return t


def weights(theta_deg, centre_deg, half_deg):
    """Projected solid angle weights (sr) for a piecewise-linear BRDF.

    The receiver sees a circular cap on a unit sphere. Clip to the front
    hemisphere. Do not extrapolate beyond the measured polar angles.
    """
    t = _axis(theta_deg)
    c, h = np.radians([centre_deg, half_deg])
    if not (0 <= c <= np.pi/2 and 0 < h <= np.pi/2):
        raise ValueError("Use centre in [0, 90] and half-angle in (0, 90]")
    low, high = max(0., c-h), min(np.pi/2, c+h)
    if low < t[0]-1e-14 or high > t[-1]+1e-14:
        raise ValueError("Scan does not cover the receiver. Extend the angular measurements")

    def kernel(x):
        # Haversine form avoids cancellation for narrow apertures near the pole.
        if x+c <= h:
            arc = 2*np.pi
        elif abs(x-c) >= h:
            return 0.
        else:
            q = (np.sin(h/2)**2 - np.sin((x-c)/2)**2)/(np.sin(x)*np.sin(c))
            arc = 4*np.arcsin(np.sqrt(min(1., max(0., q))))
        return arc*np.cos(x)*np.sin(x)

    w = np.zeros_like(t)
    for i, (left, right) in enumerate(zip(t[:-1], t[1:])):
        start, stop = max(left, low), min(right, high)
        if stop <= start:
            continue
        breaks = [h-c] if start < h-c < stop else []
        for j, anchor in ((i, right), (i+1, left)):
            def integrand(x):
                return kernel(x)*abs(x-anchor)/(right-left)
            w[j] += quad(integrand, start, stop, points=breaks,
                         epsabs=1e-16, epsrel=2e-10)[0]
    return w


@dataclass(frozen=True)
class Capture:
    fraction: float
    watts: float
    sigma_w: float
    projected_sr: float


def capture(theta_deg, brdf, centre_deg, half_deg, *, incident_w=1.,
            sigma=None, calibration_rel=0.):
    """Return power and one-sigma uncertainty. BRDF and sigma are in sr^-1."""
    w = weights(theta_deg, centre_deg, half_deg)
    b = np.asarray(brdf, float)
    s = np.zeros_like(b) if sigma is None else np.asarray(sigma, float)
    for v in (b, s):
        if v.shape != w.shape or not np.isfinite(v).all() or np.any(v < 0):
            raise ValueError("BRDF and uncertainties must be finite nonnegative scan vectors")
    if min(incident_w, calibration_rel) < 0 or not np.isfinite([incident_w, calibration_rel]).all():
        raise ValueError("Invalid incident power or calibration uncertainty")
    f = float(w @ b)
    if f > 1+1e-10:
        raise ValueError("Captured fraction exceeds unity. Check units and interpolation")
    std = np.hypot(np.linalg.norm(w*s), f*calibration_rel)
    return Capture(f, float(incident_w*f), float(incident_w*std), float(w.sum()))


def read_scan(path):
    data = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
    if data.dtype.names not in (("theta_deg", "brdf_sr_inv"),
                                ("theta_deg", "brdf_sr_inv", "sigma_sr_inv")):
        raise ValueError("Expected theta_deg,brdf_sr_inv with optional sigma_sr_inv")
    return (data["theta_deg"], data["brdf_sr_inv"],
            data["sigma_sr_inv"] if "sigma_sr_inv" in data.dtype.names else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", help="CSV scan, see README for units")
    parser.add_argument("--centre", type=float, nargs="+", required=True)
    parser.add_argument("--half", type=float, required=True)
    parser.add_argument("--power", type=float, default=1., help="Incident watts")
    parser.add_argument("--calibration", type=float, default=0., help="Common fractional 1 sigma")
    a = parser.parse_args()
    try:
        t, b, s = read_scan(a.scan)
        out = []
        for c in a.centre:
            result = capture(t, b, c, a.half, incident_w=a.power, sigma=s,
                             calibration_rel=a.calibration)
            out.append(dict(centre_deg=c, half_deg=a.half, **vars(result)))
        print(json.dumps(out, indent=2, allow_nan=False))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
