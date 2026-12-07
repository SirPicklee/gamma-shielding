"""v0.7: application tables for Cs-137 and Co-60 sources.

Point source, detector at 2 m, slab of lead or ordinary concrete. H*(10).
Point kernel with ANS-6.4.3 buildup (exposure buildup used for H*(10)); the
slab Monte Carlo of v0.6 shows this to be conservative by 0-45 % (median 18 %).

Writes results/scenarios.md and results/scenarios.png.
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
from gshield import multilayer as ml  # noqa: E402
from gshield import pointkernel as pk  # noqa: E402
from gshield.sources import CO60, CS137  # noqa: E402

RES = os.path.join(ROOT, "results")
R = 200.0  # cm: room for up to ~1.5 m of concrete
ACTIVITIES = {"1 GBq": 1e9, "37 GBq (1 Ci)": 3.7e10, "370 GBq (10 Ci)": 3.7e11}
LIMITS = [100.0, 10.0, 1.0]  # uSv/h
BU = "ans643"


def rate(nuc, A, mat, t, r=R):
    lay = [(mat, t)] if t > 0 else []
    return pk.usv_per_h(pk.dose_rate(nuc.photon_rate(A), lay, r, "h10", BU))


def main():
    out = ["# Application tables (v0.7)", "",
           "Point source, detector at 2 m, single slab; H*(10) rate in uSv/h. Point kernel with",
           "ANS-6.4.3 buildup. The v0.6 slab Monte Carlo puts the true slab dose 0-31 % lower",
           "(PK/MC 1.00-1.45 for these materials), so the thicknesses below err on the safe side.", ""]
    out += ["## Unshielded dose rate at 2 m", "", "| source | " + " | ".join(ACTIVITIES) + " |",
            "|---|" + "---:|" * len(ACTIVITIES)]
    for nuc in (CS137, CO60):
        out.append(f"| {nuc.name} | " + " | ".join(f"{rate(nuc, A, M.LEAD, 0):.3g}" for A in ACTIVITIES.values())
                   + " |")
    out += ["", "## Thickness needed to reach a dose-rate limit at 2 m (cm)", "",
            "| source | activity | material | " + " | ".join(f"{L:g} uSv/h" for L in LIMITS) + " |",
            "|---|---|---|" + "---:|" * len(LIMITS)]
    for nuc in (CS137, CO60):
        for aname, A in ACTIVITIES.items():
            for mat in (M.LEAD, M.CONCRETE):
                f = lambda t, nuc=nuc, A=A, mat=mat: rate(nuc, A, mat, t)  # noqa: E731
                cells = [f"{ml.thickness_for_limit(f, L):.1f}" for L in LIMITS]
                out.append(f"| {nuc.name} | {aname} | {mat.name} | " + " | ".join(cells) + " |")
    out += ["", "## Tenth-value layers (cm)", "", "| source | material | TVL1 | TVL2 | TVL3 | TVL4 |",
            "|---|---|---:|---:|---:|---:|"]
    for nuc in (CS137, CO60):
        for mat in (M.LEAD, M.IRON, M.CONCRETE, M.WATER):
            # TVLs do not depend on the distance in the point kernel; 10 m leaves room for water
            f = lambda t, nuc=nuc, mat=mat: rate(nuc, 1.0, mat, t, 1000.0)  # noqa: E731
            out.append(f"| {nuc.name} | {mat.name} | " + " | ".join(f"{v:.2f}" for v in ml.tenth_value_layers(f, 4))
                       + " |")
    with open(os.path.join(RES, "scenarios.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, mat, tmax in zip(axes, (M.LEAD, M.CONCRETE), (20.0, 150.0)):
        t = np.linspace(0, tmax, 121)
        for nuc, c in ((CS137, "C0"), (CO60, "C3")):
            for (aname, A), ls in zip(ACTIVITIES.items(), (":", "--", "-")):
                ax.semilogy(t, [rate(nuc, A, mat, x) for x in t], ls, color=c, lw=1.3, label=f"{nuc.name}, {aname}")
        for L in LIMITS:
            ax.axhline(L, color="0.6", lw=0.7)
            ax.text(tmax, L * 1.1, f"{L:g} µSv/h", ha="right", va="bottom", fontsize=7, color="0.4")
        ax.set_title(f"{mat.name}, detector at 2 m", fontsize=10)
        ax.set_xlabel("Thickness (cm)")
        ax.set_ylim(1e-1, 1e6)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(r"$\dot H^*(10)$ (µSv/h)")
    axes[0].legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "scenarios.png"), dpi=150)
    print("\n".join(out))


if __name__ == "__main__":
    main()
