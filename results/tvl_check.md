# Half- and tenth-value layers (v0.3)

Point kernel, point isotropic source, LSPBF infinite-medium buildup, H*(10).
CNSC values: Nucleonica, NIST mu/rho + ANS-6.4.3 buildup (point kernel too).
NCRP 49: broad-beam equilibrium TVL (indicative, secondary source).

| nuclide | material | quantity | ours | CNSC | diff % |
|---|---|---|---:|---:|---:|
| Cs-137 | lead | HVL1 | 0.80 | 0.94 | -14 |
| Cs-137 | lead | HVL2 | 0.70 | 0.67 | +4 |
| Cs-137 | lead | TVL1 | 2.39 | 2.40 | -0 |
| Cs-137 | lead | TVL2 | 2.13 | 2.00 | +7 |
| Cs-137 | iron | HVL1 | 3.06 | 3.80 | -20 |
| Cs-137 | iron | HVL2 | 1.98 | 1.90 | +4 |
| Cs-137 | iron | TVL1 | 7.33 | 7.90 | -7 |
| Cs-137 | iron | TVL2 | 5.19 | 5.10 | +2 |
| Cs-137 | concrete | HVL1 | 12.27 | 12.10 | +1 |
| Cs-137 | concrete | HVL2 | 6.54 | 6.20 | +6 |
| Cs-137 | concrete | TVL1 | 26.32 | 25.50 | +3 |
| Cs-137 | concrete | TVL2 | 16.75 | 16.00 | +5 |
| Co-60 | lead | HVL1 | 1.64 | 2.00 | -18 |
| Co-60 | lead | HVL2 | 1.39 | 1.40 | -1 |
| Co-60 | lead | TVL1 | 4.75 | 5.00 | -5 |
| Co-60 | lead | TVL2 | 4.10 | 4.00 | +2 |
| Co-60 | iron | HVL1 | 3.76 | 4.30 | -13 |
| Co-60 | iron | HVL2 | 2.65 | 2.60 | +2 |
| Co-60 | iron | TVL1 | 9.49 | 9.90 | -4 |
| Co-60 | iron | TVL2 | 6.96 | 6.90 | +1 |
| Co-60 | concrete | HVL1 | 13.58 | 13.10 | +4 |
| Co-60 | concrete | HVL2 | 8.56 | 8.10 | +6 |
| Co-60 | concrete | TVL1 | 31.90 | 30.50 | +5 |
| Co-60 | concrete | TVL2 | 22.02 | 21.10 | +4 |

Largest TVL difference vs CNSC: 7 % (the CNSC values are printed to 2-3 digits).

Fifth TVL (close to equilibrium) vs NCRP 49 broad-beam TVL:

| nuclide | material | ours TVL5 | NCRP 49 |
|---|---|---:|---:|
| Cs-137 | lead | 2.02 | 2.1 |
| Cs-137 | iron | 4.57 | 5.3 |
| Cs-137 | concrete | 14.57 | 15.7 |
| Co-60 | lead | 3.86 | 4.0 |
| Co-60 | iron | 6.20 | 6.9 |
| Co-60 | concrete | 19.56 | 20.6 |

Unshielded dose-rate constant at 1 m (uSv/h per GBq):

| nuclide | ours, effective dose ICRP 116 ISO | CNSC (ICRP 116 AP) | ours, H*(10) |
|---|---:|---:|---:|
| Cs-137 | 52.88 | 77.89 | 91.0 |
| Co-60 | 228.40 | 304.50 | 348.2 |

With the ICRP 116 AP coefficient at 0.662 MeV (3.169 pSv cm^2, RPD 178 (2018) 310) the Cs-137 constant is 77.26 uSv/h per GBq vs CNSC 77.89 (-0.8 %; CNSC also counts the Ba K x-rays).

Two-layer shield, 5 cm lead + 30 cm water, buildup factor by rule:

| nuclide | order | last | broder | max |
|---|---|---:|---:|---:|
| Cs-137 0.662 MeV | lead → water | 41.58 | 20.83 | 41.58 |
| Cs-137 0.662 MeV | water → lead | 3.81 | 8.52 | 41.58 |
| Co-60 1.332 MeV | lead → water | 9.37 | 6.08 | 9.37 |
| Co-60 1.332 MeV | water → lead | 3.12 | 4.63 | 9.37 |
