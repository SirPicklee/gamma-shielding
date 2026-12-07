"""v0.3: half- and tenth-value layers vs published values; layered shields.

Writes results/tvl_check.md and results/multilayer.png.
"""
import csv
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
NUC = {"Cs-137": CS137, "Co-60": CO60}


def published():
    with open(os.path.join(ROOT, "data", "published_tvl.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
    return rows


def dose_fn(nuc, mat, quantity="h10", buildup="lspbf"):
    lines = nuc.photon_rate(1.0)
    return lambda t: pk.dose_rate(lines, [(mat, t)] if t > 0 else [], 1000.0, quantity, buildup)


def hvl_tvl(f):
    h1 = ml.thickness_for_factor(f, 2.0)
    h2 = ml.thickness_for_factor(f, 4.0) - h1
    t1, t2 = ml.tenth_value_layers(f, 2)
    return h1, h2, t1, t2


def main():
    rows = published()
    out = ["# Half- and tenth-value layers (v0.3)", "",
           "Point kernel, point isotropic source, LSPBF infinite-medium buildup, H*(10).",
           "CNSC values: Nucleonica, NIST mu/rho + ANS-6.4.3 buildup (point kernel too).",
           "NCRP 49: broad-beam equilibrium TVL (indicative, secondary source).", "",
           "| nuclide | material | quantity | ours | CNSC | diff % |",
           "|---|---|---|---:|---:|---:|"]
    worst = 0.0
    tvl_e = {}
    for r in rows:
        if r["source"] != "CNSC":
            continue
        nuc, mat = NUC[r["nuclide"]], M.get(r["material"])
        ours = hvl_tvl(dose_fn(nuc, mat))
        tvl_e[(r["nuclide"], r["material"])] = ml.tenth_value_layers(dose_fn(nuc, mat), 5)[-1]
        for name, o, key in zip(("HVL1", "HVL2", "TVL1", "TVL2"), ours, ("HVL1", "HVL2", "TVL1", "TVL2")):
            ref = float(r[key])
            d = 100 * (o / ref - 1)
            worst = max(worst, abs(d)) if name.startswith("TVL") else worst
            out.append(f"| {r['nuclide']} | {r['material']} | {name} | {o:.2f} | {ref:.2f} | {d:+.0f} |")
    out += ["", f"Largest TVL difference vs CNSC: {worst:.0f} % "
            "(the CNSC values are printed to 2-3 digits).", "",
            "Fifth TVL (close to equilibrium) vs NCRP 49 broad-beam TVL:", "",
            "| nuclide | material | ours TVL5 | NCRP 49 |", "|---|---|---:|---:|"]
    for r in rows:
        if r["source"] == "NCRP49":
            out.append(f"| {r['nuclide']} | {r['material']} | "
                       f"{tvl_e[(r['nuclide'], r['material'])]:.2f} | {float(r['TVL2']):.1f} |")

    # dose-rate constants, effective dose (ICRP 116 AP), unshielded
    out += ["", "Unshielded dose-rate constant at 1 m (uSv/h per GBq):", "",
            "| nuclide | ours, effective dose ICRP 116 ISO | CNSC (ICRP 116 AP) | ours, H*(10) |",
            "|---|---:|---:|---:|"]
    cnsc_gamma = {"Cs-137": 77.89, "Co-60": 304.5}
    for name, nuc in NUC.items():
        e = pk.usv_per_h(pk.dose_rate(nuc.photon_rate(1e9), [], 100.0, "effective_iso", "none"))
        h = pk.usv_per_h(pk.dose_rate(nuc.photon_rate(1e9), [], 100.0, "h10", "none"))
        out.append(f"| {name} | {e:.2f} | {cnsc_gamma[name]:.2f} | {h:.1f} |")
    # one AP value is available: E/Phi(AP, 0.662 MeV) = 3.169 pSv cm^2 (piecewise fit to
    # ICRP 116, Radiat. Prot. Dosim. 178 (2018) 310)
    ap = pk.usv_per_h(0.851e9 / (4 * np.pi * 100.0 ** 2) * 3.169)
    out += ["", f"With the ICRP 116 AP coefficient at 0.662 MeV (3.169 pSv cm^2, RPD 178 (2018) 310) "
            f"the Cs-137 constant is {ap:.2f} uSv/h per GBq vs CNSC 77.89 "
            f"({100 * (ap / 77.89 - 1):+.1f} %; CNSC also counts the Ba K x-rays)."]

    # ---- layered shield: lead + water in both orders, Co-60 and Cs-137
    out += ["", "Two-layer shield, 5 cm lead + 30 cm water, buildup factor by rule:", "",
            "| nuclide | order | last | broder | max |", "|---|---|---:|---:|---:|"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, (name, nuc) in zip(axes, NUC.items()):
        E = nuc.lines[-1][0]
        for order, label in (((M.LEAD, M.WATER), "lead → water"), ((M.WATER, M.LEAD), "water → lead")):
            lay = [(order[0], 5.0 if order[0] is M.LEAD else 30.0),
                   (order[1], 5.0 if order[1] is M.LEAD else 30.0)]
            prov = pk.make_buildup("lspbf", "h10")
            _, per = pk.optical_thickness(E, lay)
            vals = [pk.multilayer_B(prov, E, lay, per, rule) for rule in ("last", "broder", "max")]
            out.append(f"| {name} {E:.3f} MeV | {label} | " + " | ".join(f"{v:.2f}" for v in vals) + " |")
            # B vs thickness of the second layer for a 5 cm (lead) or 30 cm (water) first layer
            t2 = np.linspace(0.01, 30.0 if order[1] is M.WATER else 8.0, 60)
            for rule, ls in (("last", "--"), ("broder", "-")):
                Bs = []
                for t in t2:
                    lay2 = [lay[0], (order[1], t)]
                    _, per2 = pk.optical_thickness(E, lay2)
                    Bs.append(pk.multilayer_B(prov, E, lay2, per2, rule))
                x = np.array([pk.optical_thickness(E, [lay[0], (order[1], t)])[0] for t in t2])
                ax.plot(x, Bs, ls, lw=1.3, label=f"{label}, {rule}")
        ax.set_title(f"{name} ({E:.3f} MeV): B of a two-layer shield", fontsize=10)
        ax.set_xlabel("Total depth (mfp)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Buildup factor, H*(10)")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "multilayer.png"), dpi=150)

    with open(os.path.join(RES, "tvl_check.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
