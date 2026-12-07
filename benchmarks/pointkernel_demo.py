"""v0.2: point-kernel dose rate behind a single slab.

1 GBq Cs-137 and Co-60 point sources, detector at 1 m, slab of lead,
iron, concrete or water. H*(10) with and without buildup (LSPBF tables).
Writes results/pointkernel_demo.md and results/pointkernel_demo.png.
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from gshield import materials as M  # noqa: E402
from gshield import pointkernel as pk  # noqa: E402
from gshield.sources import CO60, CS137  # noqa: E402

RES = os.path.join(ROOT, "results")
R = 100.0  # cm
A = 1e9  # Bq
SLABS = {"lead": 15.0, "iron": 30.0, "concrete": 80.0, "water": 90.0}  # plotted max thickness, cm


def curve(nuc, mat, t, buildup):
    return np.array([pk.usv_per_h(pk.dose_rate(nuc.photon_rate(A), [(mat, x)] if x > 0 else [],
                                               R, "h10", buildup)) for x in t])


def main():
    lines = ["# Point kernel, single slab (v0.2)", "",
             f"1 GBq point source, detector at {R / 100:g} m, H*(10) rate in uSv/h.",
             "Buildup: LSPBF v2 H*(10) infinite-medium tables; mfp from EPRDATA14 total mu.", ""]
    for nuc in (CS137, CO60):
        lines.append(f"Unshielded {nuc.name}: "
                     f"{pk.usv_per_h(pk.dose_rate(nuc.photon_rate(A), [], R, 'h10', 'none')):.1f} uSv/h")
    lines += ["", "| source | material | t (cm) | uncollided | with buildup | B |",
              "|---|---|---:|---:|---:|---:|"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, nuc in zip(axes, (CS137, CO60)):
        for name, tmax in SLABS.items():
            mat = M.get(name)
            t = np.linspace(0, tmax, 61)
            u = curve(nuc, mat, t, "none")
            b = curve(nuc, mat, t, "lspbf")
            ln, = ax.semilogy(t, b, lw=1.5, label=name)
            ax.semilogy(t, u, "--", lw=1.0, color=ln.get_color())
            for x in (tmax / 3, 2 * tmax / 3, tmax):
                ui, bi = curve(nuc, mat, [x], "none")[0], curve(nuc, mat, [x], "lspbf")[0]
                lines.append(f"| {nuc.name} | {name} | {x:.0f} | {ui:.3g} | {bi:.3g} | {bi / ui:.2f} |")
        ax.set_title(f"{nuc.name}, 1 GBq at 1 m", fontsize=10)
        ax.set_xlabel("Slab thickness (cm)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(r"$\dot H^*(10)$ ($\mu$Sv/h)")
    axes[0].legend(frameon=False, fontsize=8, title="solid: with buildup\ndashed: uncollided",
                   title_fontsize=7)
    axes[0].set_ylim(1e-3, 1e3)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "pointkernel_demo.png"), dpi=150)
    with open(os.path.join(RES, "pointkernel_demo.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]))


if __name__ == "__main__":
    main()
