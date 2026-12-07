"""v0.6: slab shields with Monte Carlo vs the point kernel; layered shields; design.

Geometry: point source at z = 0, first slab face at 10 cm, detector on the
axis 10 cm behind the last slab, vacuum elsewhere. Dose quantity H*(10).
MC physics: EPRDATA14 cross sections (bound-electron incoherent cross
section, Klein-Nishina angles), no coherent scattering, Pb K fluorescence.

usage: python benchmarks/slab_check.py [photons_per_case]   (default 1000000)
Writes results/slab_check.md, results/slab_check.csv, results/slab_check.png.
"""
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from gshield import materials as M  # noqa: E402
from gshield import optimize as opt  # noqa: E402
from gshield import pointkernel as pk  # noqa: E402
from gshield.slab import SlabMC  # noqa: E402
from gshield.sources import CO60, CS137  # noqa: E402

RES = os.path.join(ROOT, "results")
FRONT, BEHIND = 10.0, 10.0
MFP = [1, 2, 4, 7, 10]
NUC = {"Cs-137": CS137, "Co-60": CO60}


def mc_dose(nuc, layers, n, seed):
    """MC H*(10) per decay at the detector (sum over lines) and its sigma."""
    z_det = FRONT + sum(t for _, t in layers) + BEHIND
    tot, var, unc = 0.0, 0.0, 0.0
    for j, (E, y) in enumerate(nuc.lines):
        r = SlabMC(E, layers, FRONT, z_det).run(n, seed=seed + j, batches=20)
        tot += y * r.dose
        var += (y * r.sigma_col) ** 2
        unc += y * r.dose_unc
    return tot, np.sqrt(var), unc, z_det


def pk_dose(nuc, layers, z_det, buildup, rule="broder"):
    return pk.dose_rate(nuc.photon_rate(1.0), layers, z_det, "h10", buildup, rule)


def main(n):
    t_all = time.time()
    rows = []
    out = ["# Slab shields: Monte Carlo vs point kernel (v0.6)", "",
           f"Point source, slab face at {FRONT:g} cm, detector {BEHIND:g} cm behind the shield; H*(10).",
           f"{n} source photons per line and case. Ratios are point kernel / MC (1 = agreement, > 1 conservative).",
           "Point-kernel buildup: infinite-medium LSPBF (H*(10)) and ANS-6.4.3 G-P (exposure).", "",
           "## Single slab", "",
           "| source | material | t (mfp at main line) | t (cm) | B_slab (MC) | PK-LSPBF / MC | PK-ANS / MC |",
           "|---|---|---:|---:|---:|---:|---:|"]
    seed = 10
    for nname, nuc in NUC.items():
        Emain = nuc.lines[-1][0]
        for mname in ("water", "concrete", "iron", "lead"):
            mat = M.get(mname)
            for x in MFP:
                t = x / mat.mu(Emain)
                lay = [(mat, t)]
                d, s, u, zd = mc_dose(nuc, lay, n, seed)
                seed += 10
                pl, pa = pk_dose(nuc, lay, zd, "lspbf"), pk_dose(nuc, lay, zd, "ans643")
                rows.append((nname, mname, x, t, d / u, s / u, pl / d, pa / d, s / d))
                out.append(f"| {nname} | {mname} | {x} | {t:.2f} | {d / u:.3f} ± {s / u:.3f} | "
                           f"{pl / d:.3f} | {pa / d:.3f} |")
            print(f"{nname} {mname} done ({time.time() - t_all:.0f} s)", flush=True)
    r = np.array([(x[6], x[7]) for x in rows])
    out += ["", f"PK-LSPBF / MC: median {np.median(r[:, 0]):.3f}, range {r[:, 0].min():.3f}-{r[:, 0].max():.3f}; "
            f"PK-ANS / MC: median {np.median(r[:, 1]):.3f}, range {r[:, 1].min():.3f}-{r[:, 1].max():.3f}.", ""]

    # ---- layered shields
    out += ["## Lead + water", "",
            "| source | order | lead (cm) | water (cm) | MC dose / uncollided | PK last / MC | PK broder / MC | PK max / MC |",
            "|---|---|---:|---:|---:|---:|---:|---:|"]
    ml_rows = []
    for nname, nuc in NUC.items():
        for tl, tw in ((2.0, 20.0), (5.0, 20.0), (2.0, 50.0)):
            for order in ("Pb-water", "water-Pb"):
                lay = [(M.LEAD, tl), (M.WATER, tw)] if order == "Pb-water" else [(M.WATER, tw), (M.LEAD, tl)]
                d, s, u, zd = mc_dose(nuc, lay, n, seed)
                seed += 10
                ratios = [pk_dose(nuc, lay, zd, "lspbf", rule) / d for rule in ("last", "broder", "max")]
                ml_rows.append((nname, order, tl, tw, ratios))
                out.append(f"| {nname} | {order} | {tl:g} | {tw:g} | {d / u:.2f} ± {s / u:.2f} | "
                           + " | ".join(f"{q:.2f}" for q in ratios) + " |")
    print(f"multilayer done ({time.time() - t_all:.0f} s)", flush=True)
    q = np.array([x[4] for x in ml_rows])
    out += ["", f"Median PK/MC: last {np.median(q[:, 0]):.2f}, broder {np.median(q[:, 1]):.2f}, "
            f"max {np.median(q[:, 2]):.2f}; non-conservative cases (< 0.95): last {np.sum(q[:, 0] < 0.95)}, "
            f"broder {np.sum(q[:, 1] < 0.95)}, max {np.sum(q[:, 2] < 0.95)} of {len(q)}.", ""]

    # ---- design: Co-60 behind lead + concrete
    A, dist, limit_usvh = 3.7e11, 300.0, 10.0  # 10 Ci Co-60, 3 m, 10 uSv/h
    lines = CO60.photon_rate(A)
    limit = limit_usvh / 3600.0 * 1e6  # pSv/s
    t1 = np.linspace(0.0, 20.0, 81)
    designs = opt.scan(lines, M.LEAD, M.CONCRETE, dist, limit, t1)
    thin, light = opt.best(designs, "total"), opt.best(designs, "areal_mass")
    out += ["## Design: lead + concrete", "",
            f"Co-60, {A / 3.7e10:g} Ci, detector at {dist / 100:g} m, limit {limit_usvh:g} uSv/h (H*(10)); "
            "lead on the source side, then concrete; point kernel with LSPBF buildup and the Broder rule.", "",
            "| design | lead (cm) | concrete (cm) | total (cm) | mass (g/cm^2) | PK (uSv/h) | MC (uSv/h) |",
            "|---|---:|---:|---:|---:|---:|---:|"]
    t_pb = opt.solve_second(lines, M.CONCRETE, 0.0, M.LEAD, dist, limit)
    t_c = opt.solve_second(lines, M.LEAD, 0.0, M.CONCRETE, dist, limit)
    cases = [("lead only", opt.Design(t_pb, 0.0, t_pb, M.LEAD.density * t_pb, 0.0)),
             ("concrete only", opt.Design(0.0, t_c, t_c, M.CONCRETE.density * t_c, 0.0))]
    mixed = [d for d in designs if d.t1 > 0 and d.t2 > 0]
    if mixed:
        cases.append(("best mix by mass", opt.best(mixed, "areal_mass")))
    out.insert(len(out) - 2, f"Scan over lead 0-20 cm: thinnest {thin.t1:.2f} cm Pb + {thin.t2:.2f} cm concrete, "
               f"lightest {light.t1:.2f} cm Pb + {light.t2:.2f} cm concrete.")
    out.insert(len(out) - 2, "")
    for name, dsg in cases:
        lay = [(m, t) for m, t in ((M.LEAD, dsg.t1), (M.CONCRETE, dsg.t2)) if t > 1e-9]
        z_shield = sum(t for _, t in lay)
        # MC with the same geometry: shield face at FRONT, detector at dist
        tot, var = 0.0, 0.0
        for j, (E, y) in enumerate(CO60.lines):
            res = SlabMC(E, lay, FRONT, dist).run(n, seed=seed + j, batches=20)
            tot += y * res.dose
            var += (y * res.sigma_col) ** 2
        seed += 10
        mc_usvh = pk.usv_per_h(tot * A)
        pk_usvh = pk.usv_per_h(pk.dose_rate(lines, lay, dist, "h10", "lspbf", "broder"))
        out.append(f"| {name} | {dsg.t1:.2f} | {dsg.t2:.2f} | {z_shield:.2f} | "
                   f"{M.LEAD.density * dsg.t1 + M.CONCRETE.density * dsg.t2:.0f} | {pk_usvh:.2f} | "
                   f"{mc_usvh:.2f} ± {pk.usv_per_h(np.sqrt(var) * A):.2f} |")
    out += ["", f"Total run time {time.time() - t_all:.0f} s."]

    with open(os.path.join(RES, "slab_check.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    with open(os.path.join(RES, "slab_check.csv"), "w", encoding="utf-8") as fh:
        fh.write("source,material,mfp,t_cm,B_slab_mc,sigma,pk_lspbf_over_mc,pk_ans_over_mc,rel_sigma_mc\n")
        for x in rows:
            fh.write(",".join([x[0], x[1], str(x[2])] + [f"{v:.5g}" for v in x[3:]]) + "\n")

    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for ax, nname in zip(axes[:2], NUC):
        for mname, c in zip(("water", "concrete", "iron", "lead"), ("C0", "C1", "C2", "C3")):
            sel = [x for x in rows if x[0] == nname and x[1] == mname]
            ax.errorbar([x[2] for x in sel], [x[6] for x in sel], yerr=[2 * x[8] * x[6] for x in sel],
                        fmt="o-", ms=4, lw=1, color=c, label=f"{mname}, LSPBF")
            ax.plot([x[2] for x in sel], [x[7] for x in sel], "s--", ms=3, lw=0.8, color=c, mfc="none",
                    label=f"{mname}, ANS-6.4.3")
        ax.axhline(1, color="0.5", lw=0.8)
        ax.set_title(f"{nname}: single slab, point kernel / MC", fontsize=10)
        ax.set_xlabel("Slab thickness (mfp)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Dose ratio, point kernel / Monte Carlo")
    axes[0].legend(frameon=False, fontsize=6.5, ncol=2)
    ax = axes[2]
    ax.plot([d.t1 for d in designs], [d.t2 for d in designs], "-", color="C0", label="concrete needed")
    ax2 = ax.twinx()
    ax2.plot([d.t1 for d in designs], [d.areal_mass for d in designs], "-", color="C3", label="areal mass")
    ax.axvline(thin.t1, color="C0", ls=":", lw=1)
    ax2.axvline(light.t1, color="C3", ls=":", lw=1)
    ax.set_xlabel("Lead thickness (cm)")
    ax.set_ylabel("Concrete thickness (cm)", color="C0")
    ax2.set_ylabel("Mass per area (g/cm²)", color="C3")
    ax.set_title("Co-60 10 Ci, 3 m, 10 µSv/h: lead + concrete", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "slab_check.png"), dpi=150)
    print("\n".join(out))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000)
