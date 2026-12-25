"""Reproduce the README figure from synthetic inputs. Run from repository root."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ink, teal, orange, grey = "#122941", "#007669", "#ba4925", "#47617A"
plt.rcParams.update({"font.size":11, "text.color":ink, "axes.labelcolor":grey,
                     "xtick.color":grey, "ytick.color":grey, "axes.spines.top":False,
                     "axes.spines.right":False, "axes.edgecolor":"#bac9d0"})
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5))
fig.subplots_adjust(left=.085, right=.965, bottom=.16, top=.71, wspace=.30)
for ax in (a, b):
    ax.grid(axis="y", color="#E4EAED")
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)


def save(title, caption):
    fig.text(.028, .895, title, weight="bold", fontsize=20)
    fig.text(.03, .817, caption, color=grey, fontsize=12)
    fig.savefig("benchmark.png", dpi=150)


from scattercone import read_scan, capture

for letter, color, label in [('a', teal, "A   narrow lobe"), ('b', orange, "B   diffuse")]:
    t, y, s = read_scan(f"finish_{letter}.csv")
    a.semilogy(t, y, color=color, lw=2.4, label=label)
    c = np.linspace(0, 15, 151)
    samples = [capture(t, y, centre, 3, sigma=s, calibration_rel=.03) for centre in c]
    p = np.array([v.watts for v in samples])*1e6
    sd = np.array([v.sigma_w for v in samples])*1e6
    b.semilogy(c, p, color=color, lw=2.4)
    b.fill_between(c, p-sd, p+sd, color=color, alpha=.22)
    print(letter, p[[0, 40, -1]], sd[[0, 40, -1]], capture(t, y, 0, 90).fraction)
    if letter == "a":
        first = p
    else:
        cut = np.interp(0, (first-p)[::-1], c[::-1])
        b.axvline(cut, ls=":", color=grey)
        b.text(cut+.4, 225, f"Crossover near {cut:.1f}°", color=grey)
        print(cut)
a.set(xlim=(0, 15), ylim=(.00065, .3), xlabel="Scattering polar angle (°)", ylabel="BRDF (sr⁻¹)")
a.legend(frameon=False, loc="upper right")
b.set(xlim=(0, 15), ylim=(5, 720), xlabel="Receiver centre from normal (°)", ylabel="Collected power (µW)")
save("The better finish depends on where light is collected",
     "ScatterCone    /    Synthetic scans   ·   1 W incident   ·   3° half-angle   ·   Shading shows ±1 standard uncertainty")
