# gamma-shielding

Gamma-ray shielding and dose-rate calculations with two independent methods,
the **buildup-factor point kernel** and a **Monte Carlo photon transport code**,
checked against the ANSI/ANS-6.4.3 standard reference data, an independent
Monte Carlo database (LSPBF v2) and OpenMC.

![Exposure buildup factors: our Monte Carlo (dots) vs ANS-6.4.3 G-P fits (lines) and LSPBF v2 (crosses)](results/mc_buildup.png)

*Exposure buildup factors of a point isotropic source in an infinite medium.
Lines: ANS-6.4.3 G-P fits; dots: this code's Monte Carlo (±2σ); crosses: LSPBF v2.*

## Main results

| Check | Result |
|---|---|
| Attenuation data (EPRDATA14) vs NIST SRD 126, 5 materials, 30 keV-10 MeV | ≤ 0.7 % |
| ICRP 74 air kerma vs E·(μ_en/ρ)_air from NIST | ≤ 0.5 % |
| MC uncollided fluence vs exp(−μr)/(4πr²); error ∝ N^−0.52 | unbiased |
| **MC buildup vs ANS-6.4.3**, water/concrete/iron/lead, 0.2-6 MeV, 1-20 mfp (140 points) | median 1.1 %; 92 % within 5 % (without 6 MeV) |
| **OpenMC 0.16 vs this MC**, slab shields, 16 cases | ratio 0.970-1.004, median 0.989 |
| Point kernel TVL1/TVL2 vs CNSC booklet (Cs-137, Co-60; Pb, steel, concrete) | within 7 % |
| Point kernel (infinite-medium buildup) vs slab MC, 40 cases | PK/MC 1.00-1.45 (ANS), 1.03-1.71 (LSPBF) |

## Physics

**Point kernel.** For an isotropic point source emitting S photons/s of energy E,
behind slabs of thickness t_i on the ray to a detector at distance r,

$$\dot D = S\,k(E)\;B\!\left(E,\textstyle\sum_i\mu_i t_i\right)\frac{e^{-\sum_i \mu_i t_i}}{4\pi r^2},$$

with μ the linear attenuation coefficient, k(E) a fluence-to-dose coefficient
(ICRP 74 H\*(10) or air kerma) and B the buildup factor.

**Geometric-progression (G-P) buildup** (ANS-6.4.3), x in mean free paths:

$$B(x)=1+(b-1)\frac{K^x-1}{K-1},\qquad K(x)=c\,x^a+d\,\frac{\tanh(x/X_k-2)-\tanh(-2)}{1-\tanh(-2)} .$$

**Layered shields.** The buildup of the last layer at the total depth ("last",
Blizard), the largest single-material buildup ("max"), or the Broder formula

$$B=B_1(X_1)+\sum_{n=2}^{N}\big[B_n(X_n)-B_n(X_{n-1})\big],\qquad X_n=\sum_{i\le n}\mu_i t_i .$$

**Monte Carlo.** Photoelectric absorption (implicit capture), incoherent
scattering (Klein-Nishina angles sampled with Kahn's method), pair production
(two 511 keV photons, local annihilation), K fluorescence of lead; 10 keV cut-off.
* Infinite medium: surface-crossing estimator on spheres around the source,
  weight window following the expected flux (LSPBF fluence buildup times e^−x,
  or (1 + x) e^−x for materials without a table), flights capped at 0.5 mfp so the
  window also acts along long flights. Reaches 20 mfp with a few % error.
  For NBS concrete the simple (1 + x) window was slower per photon but about twice
  as efficient at 20 mfp as the buildup-shaped one, which was tried and dropped.
* Slabs: next-event (point detector) estimator behind the shield, checked against
  the fluence through a disk on the detector plane.

## Validation

### Monte Carlo buildup factors vs ANS-6.4.3

Physics chosen as in ANS-6.4.3 (free-electron Compton, no coherent scattering).
MC/ANS − 1 in %, 400 000 photons per case (`results/mc_buildup.md`):

| material | 0.6 MeV, 1 / 7 / 20 mfp | 1 MeV, 1 / 7 / 20 mfp | 2 MeV, 1 / 7 / 20 mfp |
|---|---|---|---|
| water | +0.5 / +1.5 / −5.6 (σ 2.7) | +0.3 / +0.5 / −3.7 (σ 4.0) | +0.4 / +1.7 / +4.8 (σ 3.3) |
| concrete (NBS) | +0.4 / +1.0 / +0.3 | +0.4 / +0.7 / +0.6 | +0.7 / 0.0 / −0.8 |
| iron | +0.4 / +1.1 / +1.7 | +0.2 / +0.9 / +2.5 | +0.8 / +0.6 / +3.9 |
| lead | −0.4 / +2.4 / +2.4 | −0.6 / +1.6 / +2.8 | +2.8 / +3.9 / +4.1 |

Understood deviations:
* **Lead at 6 MeV: MC 10-20 % low.** Bremsstrahlung of the secondary electrons,
  included in ANS-6.4.3, is not modelled here.
* **Concrete**: ANS-6.4.3 uses "NBS concrete" (twice the Ca, a quarter of the H of
  NIST ordinary concrete). With NIST concrete the MC was up to 34 % above ANS at
  0.2 MeV; with the NBS composition (NUREG/CR-5740 Table 6) the difference is ≤ 5.4 %.
* Iron at 0.2 MeV drifts to +14 % at 20 mfp (low-energy photoabsorption data
  differ between EPRDATA14 and the data behind ANS-6.4.3; not resolved).

### OpenMC

The slab problem solved with OpenMC 0.16 (ENDF/B-VIII.0 photon data, coherent
scattering, Doppler broadening, thick-target bremsstrahlung), dose in a 3 cm void
sphere at the detector point (`results/openmc_slab.md`):

| E | water 2 / 4 mfp | concrete 2 / 4 | iron 2 / 4 | lead 2 / 4 |
|---|---|---|---|---|
| 0.662 MeV | 0.990 / 0.976 | 0.995 / 0.984 | 0.995 / 0.972 | 0.992 / 0.970 |
| 1.25 MeV | 0.992 / 0.970 | 0.992 / 0.975 | 1.002 / 0.986 | 1.004 / 0.987 |

OpenMC / this MC. Averaging over the sphere accounts for 0.1-0.9 %; the remaining
1-2 % at 4 mfp is consistent with the physics left out here (coherent scattering,
Doppler broadening) and is on the conservative side.

### Point kernel vs Monte Carlo behind slabs

![Point kernel / MC behind single slabs, and a lead + concrete design scan](results/slab_check.png)

Infinite-medium buildup factors include photons scattered back from the medium
behind the detector, which a slab does not have, so the point kernel
overestimates the dose behind a slab (`results/slab_check.md`, 10⁶ photons per case):
PK/MC with ANS-6.4.3 (LSPBF) buildup: water 1.16-1.45 (1.23-1.71), concrete 1.11-1.30
(1.18-1.54), iron 1.07-1.33 (1.12-1.43), lead 1.00-1.07 (1.03-1.08).

Lead + water, 12 cases: the "last layer" rule is **non-conservative** for water
followed by lead (dose underestimated by up to 16 %); Broder is always
conservative (×1.35-3.8); "max" by ×1.6-10.5.

### Data and published shielding values

* `results/data_check.md`: EPRDATA14 μ/ρ vs NIST SRD 126 (max 0.69 %, lead near 0.5 MeV).
* `results/tvl_check.md`: TVL1 and TVL2 vs the CNSC Radionuclide Information Booklet
  (2017; Nucleonica with ANS-6.4.3 buildup) within 7 %. Our HVL1 for lead and steel
  is 13-20 % smaller than the booklet's; LSPBF and ANS-6.4.3 buildup give the same
  HVL1, so the difference is not in the buildup data.
* Cs-137 dose-rate constant with the ICRP 116 AP coefficient: 77.3 vs 77.9 µSv h⁻¹ GBq⁻¹ (CNSC).

## Application

`results/scenarios.md`: dose rate at 2 m and the lead or concrete thickness for
100, 10 and 1 µSv/h, for 1 GBq, 1 Ci and 10 Ci of Cs-137 and Co-60, plus TVL1-TVL4.
For example 1 Ci Cs-137: 6.4 cm lead or 56 cm concrete for 1 µSv/h at 2 m;
10 Ci Co-60: 18.7 cm lead or 103 cm concrete.

For a 10 Ci Co-60 source at 3 m and 10 µSv/h, lead alone is both the thinnest
(13.4 cm) and the lightest (152 g/cm²) design; concrete alone needs 77.5 cm
(178 g/cm²). The slab MC gives 7.6 and 4.5 µSv/h for these designs.

![Dose rate vs thickness at 2 m](results/scenarios.png)

## Using it

```python
from gshield import materials as M, pointkernel as pk
from gshield.sources import CS137

lines = CS137.photon_rate(3.7e10)                  # 1 Ci
rate = pk.dose_rate(lines, [(M.LEAD, 5.0)], 200.0, quantity="h10", buildup="ans643")
print(pk.usv_per_h(rate), "uSv/h")                  # H*(10) at 2 m behind 5 cm of lead
```

Buildup sources: `"ans643"` (G-P), `"lspbf"` (LSPBF tables), `"none"`.
Layered shields: `rule="broder"`, `"last"` or `"max"`.
Monte Carlo: `gshield.mc.InfiniteMedium`, `gshield.slab.SlabMC`.

### Running

Python 3.10+ with numpy, scipy, matplotlib, pytest (OpenMC only for the optional comparison).

```
python -m pytest -q                      # 69 tests, ~10 s
python benchmarks/data_check.py
python benchmarks/pointkernel_demo.py
python benchmarks/tvl_check.py
python benchmarks/mc_verification.py
python benchmarks/mc_buildup.py 400000   # ~20 min
python benchmarks/slab_check.py          # 10^6 photons per case, ~10 min
python benchmarks/scenarios.py
python benchmarks/openmc_slab.py         # optional, needs OpenMC + photon data
```

Monte Carlo runs use fixed seeds; the same numbers were obtained on two machines.

## Layout

```
gshield/        xsdata (EPRDATA14, log-log interpolation), materials, dose (ICRP 74/116),
                buildup (G-P, Taylor, LSPBF tables), ans643, pointkernel, multilayer,
                mc (infinite medium), slab (layered slabs), optimize, sources
data/           lspbf/ (CC BY-SA 4.0), ans643/, nist_srd126_check.csv, published_tvl.csv
benchmarks/     scripts that write results/
scripts/        extract_ans643.py (tables from the NUREG/CR-5740 scan)
tests/          pytest
```

## Assumptions and limitations

* No coherent scattering and no bremsstrahlung in the Monte Carlo; Klein-Nishina
  angles (free electron) even when the bound-electron cross section is used.
* Pb K x-ray relative intensities are approximate (Kaye & Laby generic values).
* LSPBF does not state whether its mean free paths include coherent scattering;
  total μ (with coherent) is assumed for its tables.
* ANS-6.4.3 exposure buildup is used for H\*(10) (no H\*(10)-specific data in the standard).
* Kalos's two-layer formula was not implemented: its exact form could not be
  confirmed from an accessible source.
* NBS concrete density (2.3 g/cm³) is assumed; it does not affect buildup in mfp.
* In NUREG/CR-5740 the energy-absorption G-P rows for water at 0.06 MeV and iron
  at 0.15 MeV do not reproduce the report's own Table 4 beyond 25 mfp (26 % and
  11 % at 40 mfp), although the coefficients and table cells were read correctly.
  Two Table 4 cells for lead are unreadable on the scan and left out.
* The slab Monte Carlo has no air, floor or walls (no room scatter).

Possible extensions: bremsstrahlung (thick-target approximation), coherent
scattering with form factors, volume sources, Kalos / Harima multilayer formulas.

## Data sources

* EPRDATA14 photon cross sections and LSPBF v2 buildup factors and response functions:
  P. Sun et al., Radiat. Phys. Chem. 245 (2026) 113827, doi:10.1016/j.radphyschem.2026.113827;
  P. Sun et al., Radiat. Phys. Chem. 233 (2025) 112696, doi:10.1016/j.radphyschem.2025.112696;
  https://github.com/Pei-Sun-RSPC/LSPBF_v2 (CC BY-SA 4.0, licence in `data/lspbf/`).
* ANS-6.4.3: D.K. Trubey, NUREG/CR-5740 (ORNL/RSIC-49/R1), 1991, OSTI 5441669.
  G-P form: Y. Harima et al., Nucl. Sci. Eng. 94 (1986) 24, doi:10.13182/NSE86-A17113.
* NIST SRD 126 (Hubbell & Seltzer), doi:10.18434/T4D01F.
* ICRP Publication 74 (1996), Ann. ICRP 26(3-4); ICRP Publication 116, Ann. ICRP 40 (2010),
  doi:10.1016/j.icrp.2011.10.001; corrigenda doi:10.1177/0146645315577925.
  ICRP 116 AP value at 0.662 MeV: Radiat. Prot. Dosim. 178 (2018) 310, doi:10.1093/rpd/ncx112.
* Decay data (ENSDF): Nucl. Data Sheets 108 (2007) 2173, doi:10.1016/j.nds.2007.09.002 (A = 137);
  Nucl. Data Sheets 114 (2013) 1849, doi:10.1016/j.nds.2013.11.002 (A = 60).
* K-shell fluorescence yield: M.O. Krause, J. Phys. Chem. Ref. Data 8 (1979) 307,
  doi:10.1063/1.555594.
* Broder formula as given in: POKER, Nucl. Eng. Technol. 57 (2025) 103410,
  doi:10.1016/j.net.2024.103410.
* CNSC, Radionuclide Information Booklet, v4.0 (2017).
