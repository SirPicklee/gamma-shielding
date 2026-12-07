"""v0.4: Monte Carlo verification against analytic results.

1. Klein-Nishina sampling vs the analytic angular distribution (0.662 and 1.25 MeV).
2. Uncollided fluence (scattering switched off) vs exp(-mu r)/(4 pi r^2), and
   the 1/sqrt(N) convergence of its error.
3. Energy conservation of the Compton kinematics (checked in tests).

Writes results/mc_verification.md and results/mc_verification.png.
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
from gshield import mc  # noqa: E402

RES = os.path.join(ROOT, "results")


def main():
    out = ["# Monte Carlo verification (v0.4)", ""]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))

    # ---- 1. Klein-Nishina sampling
    rng = np.random.default_rng(2026)
    edges = np.linspace(-1, 1, 51)
    centres = 0.5 * (edges[1:] + edges[:-1])
    out += ["Klein-Nishina sampling, 10^6 samples, 50 bins in cos(theta):", "",
            "| E (MeV) | chi^2 / dof | mean E'/E sampled | mean E'/E exact |", "|---:|---:|---:|---:|"]
    for E, c in ((0.6617, "C0"), (1.25, "C1")):
        n = 1_000_000
        E2, mu = mc.sample_kn(np.full(n, E), rng)
        h, _ = np.histogram(mu, edges)
        fine = np.linspace(-1, 1, 20001)
        pdf = mc.kn_dsigma_dmu(E, fine)
        cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(fine))])
        cdf /= cdf[-1]
        expect = n * np.diff(np.interp(edges, fine, cdf))
        chi2 = np.sum((h - expect) ** 2 / expect) / (len(h) - 1)
        exact_mean = np.trapezoid(pdf / (1 + E / mc.ME * (1 - fine)), fine) / np.trapezoid(pdf, fine)
        out.append(f"| {E:g} | {chi2:.2f} | {np.mean(E2) / E:.5f} | {exact_mean:.5f} |")
        ax[0].plot(centres, h / n / np.diff(edges), "o", ms=3, color=c, mfc="none", label=f"{E:g} MeV sampled")
        ax[0].plot(fine, pdf / mc.kn_sigma(E), "-", lw=1, color=c, label=f"{E:g} MeV Klein-Nishina")
    ax[0].set_xlabel(r"cos $\theta$")
    ax[0].set_ylabel(r"p(cos $\theta$)")
    ax[0].set_title("Compton scattering angle", fontsize=10)
    ax[0].legend(frameon=False, fontsize=8)

    # ---- 2. uncollided fluence convergence
    out += ["", "Uncollided fluence in water at 1 MeV, scattering off, vs exp(-mu r)/(4 pi r^2):", "",
            "| N | rel. error at 1 mfp | at 3 mfp | at 5 mfp | time (s) |", "|---:|---:|---:|---:|---:|"]
    Ns = [10_000, 40_000, 160_000, 640_000, 2_560_000]
    rms = []
    for N in Ns:
        errs = []
        t0 = time.time()
        for seed in range(16):
            sim = mc.InfiniteMedium(M.WATER, 1.0, [1.0, 3.0, 5.0], quantity="air_kerma",
                                    scatter=False, ww=False)
            res = sim.run(N, seed=100 + seed, batches=10)
            errs.append(res.fluence_unc / res.analytic_unc(1.0) - 1)
        errs = np.array(errs)
        rms.append(np.sqrt(np.mean(errs ** 2, axis=0)))
        out.append(f"| {N} | " + " | ".join(f"{e:+.4f}" for e in errs[0]) + f" | {(time.time() - t0) / 16:.1f} |")
    rms = np.array(rms)
    for j, (x, c) in enumerate(((1, "C0"), (3, "C1"), (5, "C2"))):
        ax[1].loglog(Ns, rms[:, j], "o-", ms=4, color=c, label=f"{x} mfp")
        ref = rms[0, j] * np.sqrt(Ns[0] / np.array(Ns, float))
        ax[1].loglog(Ns, ref, ":", color=c, lw=1)
    slope = np.polyfit(np.log(Ns), np.log(rms.mean(axis=1)), 1)[0]
    out += ["", f"RMS error over 16 seeds falls as N^{slope:.2f} (expected N^-0.5)."]
    ax[1].set_xlabel("Source photons N")
    ax[1].set_ylabel("RMS relative error")
    ax[1].set_title("Uncollided fluence: error ~ 1/√N (dotted)", fontsize=10)
    ax[1].legend(frameon=False, fontsize=8)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "mc_verification.png"), dpi=150)
    with open(os.path.join(RES, "mc_verification.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
