"""Plots of the Davis tables: reflectivity against incidence angle, and the
density of exiting directions at a few incidence angles.

    pixi run python plot_tables.py [outdir]      (needs G4REALSURFACEDATA)
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import lut

out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "out/plots")
out.mkdir(parents=True, exist_ok=True)
SHIFT = {f: 1 for f in lut.FINISHES}
SHIFT.update(Rough=0, RoughTeflon=0, Detector=0)
ANGLES = [10, 30, 60]


def valid(az, el):
    keep = ~((az == 0) & (el == 0))
    return np.degrees(az[keep]), np.degrees(el[keep])


data = {f: lut.load(f) for f in lut.FINISHES}

# 1. reflectivity
fig, ax = plt.subplots(figsize=(7, 4.2))
for f in lut.FINISHES:
    R = data[f][2][:90]
    ax.plot(np.arange(90) + (0.13 if SHIFT[f] else 0.0), R, label=f,
            ls="-" if f.startswith("Polished") else "--" if f.startswith("Rough") else ":")
ax.set_xlabel("incidence angle from the normal (deg)")
ax.set_ylabel("reflectivity (table value)")
ax.set_xlim(0, 90); ax.set_ylim(0, 1.02)
ax.set_title("Davis tables, RealSurface 2.2: reflectivity, 90 entries per finish")
ax.legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(out / "davis_reflectivity.png", dpi=150)


def grid(finishes, section, name, title, angles=ANGLES):
    fig, axs = plt.subplots(len(finishes), len(angles), figsize=(10, 2.7 * len(finishes)),
                            sharex=True, sharey=True, squeeze=False)
    lo, hi = (0, 90) if section == 0 else (90, 180)
    for i, f in enumerate(finishes):
        az, el = data[f][0], data[f][1]
        for j, a in enumerate(angles):
            b = a + SHIFT[f] + 91 * section
            x, y = valid(az[b], el[b])
            x = (x + 180) % 360 - 180
            n = len(x)
            nd = len(np.unique(np.stack([x, y]), axis=1).T)
            keep = (y >= lo) & (y <= hi) & ~((x == 0) & (y == 90))
            if not keep.any():
                axs[i, j].set_title(f"{f}, incidence {a} deg: no directions", fontsize=8)
                continue
            h = axs[i, j].hist2d(x[keep], y[keep], bins=[np.arange(-180, 181, 2), np.arange(lo, hi + 1, 1)],
                                 norm=LogNorm(vmin=1), cmap="viridis")
            axs[i, j].set_title(f"{f}, incidence {a + (0.13 if SHIFT[f] else 0):.2f} deg\n"
                                f"{n} directions, {nd} distinct", fontsize=8)
            fig.colorbar(h[3], ax=axs[i, j], pad=0.01)
    for a_ in axs[-1]:
        a_.set_xlabel("exiting azimuth (deg), 0 = forward")
    for a_ in axs[:, 0]:
        a_.set_ylabel("exiting polar angle (deg)")
    fig.suptitle(title + " (count per 2 x 1 deg bin, log colour)", fontsize=10)
    fig.tight_layout(); fig.savefig(out / name, dpi=130)


grid(["Polished", "PolishedTeflon", "Rough", "RoughTeflon"], 0, "davis_reflected.png",
     "Davis tables: reflected directions")
grid(["Polished", "Rough"], 1, "davis_transmitted.png", "Davis tables: transmitted directions", [10, 20, 30])

# zoom on the polished specular peak
fig, axs = plt.subplots(1, 3, figsize=(10, 3))
for j, a in enumerate(ANGLES):
    x, y = valid(data["Polished"][0][a + 1], data["Polished"][1][a + 1])
    x = (x + 180) % 360 - 180
    c = a + 0.13
    h = axs[j].hist2d(x, y, bins=[np.arange(-3, 3.01, 0.1), np.arange(c - 3, c + 3.01, 0.1)],
                      norm=LogNorm(vmin=1), cmap="viridis")
    inside = np.mean((abs(x) < 3) & (abs(y - c) < 3))
    axs[j].set_title(f"Polished, incidence {c:.2f} deg\n{100 * inside:.1f}% of directions in this window", fontsize=8)
    axs[j].set_xlabel("exiting azimuth (deg)")
    fig.colorbar(h[3], ax=axs[j], pad=0.01)
axs[0].set_ylabel("exiting polar angle (deg)")
fig.suptitle("Polished reflection peak (count per 0.1 x 0.1 deg bin, log colour)", fontsize=10)
fig.tight_layout(); fig.savefig(out / "davis_polished_peak.png", dpi=130)

# numbers for the text
print("finish  angle  section  n  distinct  top-40-azimuth-share")
for f in ["Polished", "Rough", "RoughTeflon", "PolishedTeflon"]:
    for sec in (0, 1):
        for a in ANGLES:
            b = a + SHIFT[f] + 91 * sec
            x, y = valid(data[f][0][b], data[f][1][b])
            nd = len(np.unique(np.stack([x, y]), axis=1).T)
            # azimuth concentration: share of directions in the 40 fullest of 3600 0.1-deg bins
            hh = np.histogram(x % 360, bins=3600, range=(0, 360))[0]
            print(f, a, "R" if sec == 0 else "T", len(x), nd, round(np.sort(hh)[-40:].sum() / max(len(x), 1), 3))
