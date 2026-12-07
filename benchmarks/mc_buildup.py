"""v0.5: exposure buildup factors from our Monte Carlo vs ANS-6.4.3 and LSPBF v2.

Point isotropic source in an infinite medium of water, concrete, iron or lead.
MC physics chosen to match ANS-6.4.3: free-electron (Klein-Nishina) Compton,
no coherent scattering, K fluorescence of lead; no bremsstrahlung.
Depths 1-20 mfp; energies on the ANS grid.

usage: python benchmarks/mc_buildup.py [photons_per_case]   (default 200000)
Writes results/mc_buildup.md, results/mc_buildup.csv and results/mc_buildup.png.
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

from gshield import ans643 as A  # noqa: E402
from gshield import materials as M  # noqa: E402
from gshield import mc  # noqa: E402
from gshield.buildup import TableBuildup  # noqa: E402

RES = os.path.join(ROOT, "results")
MATS = ["water", "concrete", "iron", "lead"]
# ANS-6.4.3 concrete is "NBS concrete" (NUREG/CR-5740 Table 6), so the MC uses that
# composition; LSPBF's concrete is NIST ordinary concrete (different composition).
MC_MATERIAL = {"concrete": "concrete_nbs"}
ENERGIES = [0.2, 0.6, 1.0, 2.0, 6.0]
DEPTHS = [1, 2, 4, 7, 10, 15, 20]


def main(n):
    rows = []
    t_all = time.time()
    for mi, m in enumerate(MATS):
        mat = M.get(MC_MATERIAL.get(m, m))
        for ei, E in enumerate(ENERGIES):
            t0 = time.time()
            fl = mc.k_fluorescence(mat)
            sim = mc.InfiniteMedium(mat, E, DEPTHS, quantity="exposure", xs_mode="kn", fluorescence=fl)
            res = sim.run(n, seed=1000 + 10 * mi + ei, batches=20)
            B, sB = res.buildup()
            ans = A.buildup_table(m, "exposure")[E]
            lsp = TableBuildup(m, "exposure")(E, DEPTHS)
            for j, x in enumerate(DEPTHS):
                rows.append((m, E, x, B[j], sB[j], ans[float(x)], lsp[j]))
            print(f"{m:9s} {E:4.1f} MeV  {time.time() - t0:6.1f} s  "
                  + " ".join(f"{b:.3g}" for b in B), flush=True)
    rows = np.array(rows, dtype=object)

    with open(os.path.join(RES, "mc_buildup.csv"), "w", encoding="utf-8") as fh:
        fh.write(f"# photons per case: {n}; MC physics: KN Compton, no coherent, Pb K fluorescence\n")
        fh.write("material,E_MeV,depth_mfp,B_mc,sigma_mc,B_ans643,B_lspbf\n")
        for r in rows:
            fh.write(f"{r[0]},{r[1]:g},{r[2]},{r[3]:.5g},{r[4]:.3g},{r[5]:.4g},{r[6]:.4g}\n")

    out = ["# Monte Carlo buildup factors vs ANS-6.4.3 (v0.5)", "",
           f"Exposure buildup, point isotropic source, infinite medium; {n} photons per case.",
           "MC physics as assumed by ANS-6.4.3: free-electron Compton, no coherent scattering,",
           "K fluorescence (lead); bremsstrahlung NOT included. Concrete: MC with the NBS",
           "composition of ANS-6.4.3; the LSPBF column is NIST ordinary concrete.", "",
           "MC/ANS - 1 in % (MC 1-sigma statistical error in brackets):", ""]
    for m in MATS:
        out += [f"**{m}**", "", "| E (MeV) | " + " | ".join(f"{x} mfp" for x in DEPTHS) + " |",
                "|---:|" + "---:|" * len(DEPTHS)]
        for E in ENERGIES:
            sel = [r for r in rows if r[0] == m and r[1] == E]
            cells = [f"{100 * (r[3] / r[5] - 1):+.1f} ({100 * r[4] / r[5]:.1f})" for r in sel]
            out.append(f"| {E:g} | " + " | ".join(cells) + " |")
        out.append("")
    # summary statistics
    dev = np.array([100 * (r[3] / r[5] - 1) for r in rows], float)
    sig = np.array([100 * r[4] / r[5] for r in rows], float)
    z = dev / np.maximum(sig, 1e-9)
    no6 = np.array([r[1] != 6.0 for r in rows])
    out += [f"All cases: median |MC/ANS - 1| = {np.median(np.abs(dev)):.1f} %, "
            f"{np.mean(np.abs(dev) < 5):.0%} within 5 %.",
            f"Without 6 MeV: median {np.median(np.abs(dev[no6])):.1f} %, "
            f"{np.mean(np.abs(dev[no6]) < 5):.0%} within 5 %, "
            f"{np.mean(np.abs(dev[no6]) < np.maximum(5, 2 * sig[no6])):.0%} within max(5 %, 2 sigma).",
            "", f"LSPBF v2 vs ANS-6.4.3 on the same points: median "
            f"{np.median(np.abs([100 * (r[6] / r[5] - 1) for r in rows])):.1f} %.", "",
            f"Total run time {time.time() - t_all:.0f} s."]
    with open(os.path.join(RES, "mc_buildup.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out[-6:]))

    fig, axes = plt.subplots(1, 4, figsize=(15, 4.0), sharey=False)
    colors = dict(zip(ENERGIES, ["C0", "C1", "C2", "C3", "C4"]))
    for ax, m in zip(axes, MATS):
        for E in ENERGIES:
            sel = [r for r in rows if r[0] == m and r[1] == E]
            x = np.array([r[2] for r in sel], float)
            ax.errorbar(x, [r[3] for r in sel], yerr=[2 * r[4] for r in sel], fmt="o", ms=3.5,
                        color=colors[E], capsize=0, lw=1)
            xx = np.linspace(0.5, 20, 100)
            ax.plot(xx, A.gp_buildup(m, E, xx), "-", lw=1.1, color=colors[E], label=f"{E:g} MeV")
            ax.plot(x, [r[6] for r in sel], "x", ms=4, color=colors[E])
        ax.set_yscale("log")
        ax.set_title(m, fontsize=10)
        ax.set_xlabel("Depth (mfp)")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Exposure buildup factor")
    axes[0].legend(frameon=False, fontsize=7, title="lines: ANS-6.4.3 G-P\ndots: our MC (±2σ)\n×: LSPBF v2",
                   title_fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "mc_buildup.png"), dpi=150)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200_000)
