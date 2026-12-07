"""v0.1 check: EPRDATA14 attenuation data and ICRP 74 coefficients vs NIST SRD 126.

Writes results/data_check.md and results/data_check.png.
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

from gshield import dose  # noqa: E402
from gshield import materials as M  # noqa: E402

RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)


def nist():
    with open(os.path.join(ROOT, "data", "nist_srd126_check.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))
    out = {}
    for r in rows:
        out.setdefault(r["material"], []).append(
            (float(r["energy_MeV"]), float(r["mu_rho"]), float(r["mu_en_rho"])))
    return {k: np.array(v) for k, v in out.items()}


def main():
    ref = nist()
    mats = ["water", "concrete", "iron", "lead", "air"]
    lines = ["# Data check (v0.1)", "",
             "mu/rho from EPRDATA14 (via LSPBF v2) vs NIST SRD 126, difference in %.", ""]
    E = ref["water"][:, 0]
    lines.append("| E (MeV) | " + " | ".join(mats) + " |")
    lines.append("|---:|" + "---:|" * len(mats))
    diffs = {m: 100 * (M.get(m).mu_rho(ref[m][:, 0]) / ref[m][:, 1] - 1) for m in mats}
    for i, e in enumerate(E):
        lines.append(f"| {e:g} | " + " | ".join(f"{diffs[m][i]:+.2f}" for m in mats) + " |")
    worst = max(np.max(np.abs(d)) for d in diffs.values())
    lines += ["", f"Largest difference: {worst:.2f} %.", ""]

    air = ref["air"]
    k_nist = dose.kerma_from_mu_en(air[:, 0], air[:, 2])
    k_icrp = dose.coefficient(air[:, 0], "air_kerma")
    lines += ["ICRP 74 air kerma per fluence vs E*(mu_en/rho)_air (NIST SRD 126), pGy cm^2:", "",
              "| E (MeV) | ICRP 74 | NIST | diff % |", "|---:|---:|---:|---:|"]
    for e, a, b in zip(air[:, 0], k_icrp, k_nist):
        lines.append(f"| {e:g} | {a:.4g} | {b:.4g} | {100 * (a / b - 1):+.2f} |")
    lines.append("")

    # mean free paths at the two reference sources
    lines += ["Mean free path (cm), total mu with coherent / without coherent:", "",
              "| material | 0.662 MeV | 1.25 MeV |", "|---|---:|---:|"]
    for m in mats[:4]:
        mat = M.get(m)
        cells = [f"{mat.mfp(e):.3f} / {mat.mfp(e, coherent=False):.3f}" for e in (0.6617, 1.25)]
        lines.append(f"| {m} | " + " | ".join(cells) + " |")

    with open(os.path.join(RES, "data_check.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    Eg = np.geomspace(0.015, 15, 600)
    for m in mats[:4]:
        line, = ax[0].loglog(Eg, M.get(m).mu_rho(Eg), lw=1.2, label=m)
        ax[0].loglog(ref[m][:, 0], ref[m][:, 1], "o", ms=3.5, mfc="none", color=line.get_color())
        ax[1].semilogx(ref[m][:, 0], diffs[m], "o-", ms=3, lw=1, color=line.get_color(), label=m)
    ax[0].set_xlabel("Photon energy (MeV)")
    ax[0].set_ylabel(r"$\mu/\rho$ (cm$^2$/g)")
    ax[0].set_title("EPRDATA14 (lines) vs NIST SRD 126 (circles)", fontsize=10)
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].axhline(0, color="0.6", lw=0.8)
    ax[1].set_xlabel("Photon energy (MeV)")
    ax[1].set_ylabel("EPRDATA14 / NIST − 1 (%)")
    ax[1].set_title("Difference", fontsize=10)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "data_check.png"), dpi=150)
    print(f"largest mu/rho difference {worst:.2f} %; "
          f"largest kerma difference {np.max(np.abs(k_icrp / k_nist - 1)) * 100:.2f} %")


if __name__ == "__main__":
    main()
