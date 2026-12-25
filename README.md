# ScatterCone

**Which finish puts less stray light into my detector?** Integrate a measured bidirectional reflectance distribution function (BRDF) over a finite receiver cone, then compare the collected power and uncertainty as the receiver moves.

Created by **Firoz Khan** with development assistance from OpenAI Codex. Python 3.10+ · MIT · Version 0.1.0

![The ranking of two synthetic finishes reverses near 4.4 degrees.](benchmark.png)

## Why the answer can reverse

Finish A reflects only 0.364% into the hemisphere, compared with 1.885% for finish B. But A concentrates light in a narrow lobe. For a 1 W input and a 3° receiver half-angle, the two finishes exchange rank near 4.44°.

| Receiver centre | A, narrow lobe | B, diffuse | Lower collected power |
| --- | ---: | ---: | --- |
| 0° | 483.89 ± 15.74 µW | 51.63 ± 1.69 µW | B |
| 4° | 86.64 ± 2.83 µW | 51.50 ± 1.61 µW | B |
| 15° | 8.31 ± 0.29 µW | 49.87 ± 1.71 µW | A |

At 4°, multiplying A's central BRDF by the projected solid angle gives only 14.56 µW. The inner edge of the aperture sees a much brighter part of the lobe. Both scans are synthetic. Uncertainties are one standard deviation under the model below.

## Reproduce the comparison

Run from the cloned repository in a clean Python environment.

```sh
python -m pip install ".[plot]"
scattercone finish_a.csv --centre 0 4 15 --half 3 --power 1 --calibration 0.03
scattercone finish_b.csv --centre 0 4 15 --half 3 --power 1 --calibration 0.03
python benchmark.py
python -m unittest -v
```

The command prints JSON with captured fraction, watts, standard uncertainty in watts and projected solid angle. The benchmark regenerates the chart and computes both hemispherical integrals.

## Use a scatterometer scan

1. Measure at normal incidence. Confirm that rotational symmetry is justified, for example by repeating the scan along two perpendicular azimuths. Convert the result to BRDF per steradian.
2. Provide ascending polar angles from the surface normal in a CSV with the exact header `theta_deg,brdf_sr_inv,sigma_sr_inv`. The final column is optional. Use linear units. Cover the full receiver span and sample narrow features finely.
3. For a circular aperture of radius R facing a point on the sample at distance L, use a half-angle of arctan(R/L) in degrees. Specify the centre relative to the surface normal. For each wavelength use a separate scan.
4. Repeat with a finer angular scan to check interpolation sensitivity. A missing specular core can dominate the result. Add a separately measured specular component only if it is excluded from the scan.

```python
from scattercone import read_scan, capture, weights

theta, brdf, sigma = read_scan("finish_a.csv")
result = capture(theta, brdf, 4, 3, incident_w=1, sigma=sigma, calibration_rel=.03)
print(result.watts, result.sigma_w)
w = weights(theta, 4, 3)  # reuse for a batch of scans on the same grid
print(w @ brdf)
```

## Model and uncertainty

The captured fraction is the integral of BRDF times cos(θ) over the accepted solid angle. A ring at polar angle θ contributes only the azimuthal arc inside the cone. For centre c and half-angle h, directions satisfy cos(θ)cos(c) + sin(θ)sin(c)cos(φ) ≥ cos(h). The code uses an equivalent haversine expression for small angles, integrates the two linear basis functions on each measured interval, and clips the cone to the front hemisphere.

The resulting weights give fraction **wᵀb**. For independent sample errors s and a shared fractional gain error g the variance is **Σ(wᵢsᵢ)² + (g wᵀb)²**. For a measured covariance C, use `w @ C @ w`. A shared calibration does not average down. Results at different centres reuse the same data and are correlated. Pointing, input power uncertainty and unresolved structure need separate treatment.

The tests cover the analytic Lambertian integral, a grazing receiver, a linear scan, covariance and invalid inputs. A full-cone energy check can be run with centre 0° and half-angle 90° on a complete scan. This model assumes a pointlike illuminated region, a hard aperture, unit throughput and an azimuth-independent BRDF. It cannot infer an unmeasured lobe or model a general oblique anisotropic surface.

For more general detector geometries, see [NIST's pySCATMECH integration examples](https://pages.nist.gov/pySCATMECH/UsingIntegrate.html).
