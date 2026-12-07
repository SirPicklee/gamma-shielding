# Slab shields: Monte Carlo vs point kernel (v0.6)

Point source, slab face at 10 cm, detector 10 cm behind the shield; H*(10).
1000000 source photons per line and case. Ratios are point kernel / MC (1 = agreement, > 1 conservative).
Point-kernel buildup: infinite-medium LSPBF (H*(10)) and ANS-6.4.3 G-P (exposure).

## Single slab

| source | material | t (mfp at main line) | t (cm) | B_slab (MC) | PK-LSPBF / MC | PK-ANS / MC |
|---|---|---:|---:|---:|---:|---:|
| Cs-137 | water | 1 | 11.67 | 1.850 ± 0.004 | 1.338 | 1.253 |
| Cs-137 | water | 2 | 23.34 | 3.150 ± 0.009 | 1.548 | 1.365 |
| Cs-137 | water | 4 | 46.68 | 7.178 ± 0.029 | 1.683 | 1.420 |
| Cs-137 | water | 7 | 81.69 | 16.650 ± 0.192 | 1.711 | 1.449 |
| Cs-137 | water | 10 | 116.71 | 30.732 ± 0.523 | 1.679 | 1.439 |
| Cs-137 | concrete | 1 | 5.52 | 1.824 ± 0.003 | 1.264 | 1.175 |
| Cs-137 | concrete | 2 | 11.04 | 2.923 ± 0.008 | 1.421 | 1.259 |
| Cs-137 | concrete | 4 | 22.08 | 6.033 ± 0.027 | 1.527 | 1.298 |
| Cs-137 | concrete | 7 | 38.64 | 13.263 ± 0.145 | 1.525 | 1.268 |
| Cs-137 | concrete | 10 | 55.20 | 22.991 ± 0.405 | 1.541 | 1.271 |
| Cs-137 | iron | 1 | 1.73 | 1.712 ± 0.003 | 1.166 | 1.121 |
| Cs-137 | iron | 2 | 3.46 | 2.544 ± 0.007 | 1.252 | 1.190 |
| Cs-137 | iron | 4 | 6.92 | 4.556 ± 0.021 | 1.347 | 1.263 |
| Cs-137 | iron | 7 | 12.12 | 8.546 ± 0.103 | 1.407 | 1.302 |
| Cs-137 | iron | 10 | 17.31 | 13.645 ± 0.259 | 1.431 | 1.326 |
| Cs-137 | lead | 1 | 0.80 | 1.250 ± 0.001 | 1.029 | 1.020 |
| Cs-137 | lead | 2 | 1.61 | 1.434 ± 0.002 | 1.040 | 1.035 |
| Cs-137 | lead | 4 | 3.22 | 1.728 ± 0.006 | 1.051 | 1.049 |
| Cs-137 | lead | 7 | 5.63 | 2.096 ± 0.017 | 1.043 | 1.047 |
| Cs-137 | lead | 10 | 8.05 | 2.356 ± 0.040 | 1.049 | 1.066 |
| Co-60 | water | 1 | 16.37 | 1.771 ± 0.003 | 1.233 | 1.156 |
| Co-60 | water | 2 | 32.74 | 2.819 ± 0.009 | 1.348 | 1.201 |
| Co-60 | water | 4 | 65.49 | 5.592 ± 0.037 | 1.390 | 1.205 |
| Co-60 | water | 7 | 114.60 | 11.056 ± 0.143 | 1.369 | 1.189 |
| Co-60 | water | 10 | 163.72 | 16.898 ± 0.406 | 1.404 | 1.230 |
| Co-60 | concrete | 1 | 7.75 | 1.749 ± 0.002 | 1.182 | 1.107 |
| Co-60 | concrete | 2 | 15.50 | 2.682 ± 0.007 | 1.275 | 1.150 |
| Co-60 | concrete | 4 | 31.00 | 4.999 ± 0.023 | 1.338 | 1.174 |
| Co-60 | concrete | 7 | 54.25 | 9.479 ± 0.087 | 1.346 | 1.169 |
| Co-60 | concrete | 10 | 77.51 | 14.656 ± 0.365 | 1.353 | 1.180 |
| Co-60 | iron | 1 | 2.46 | 1.690 ± 0.002 | 1.121 | 1.072 |
| Co-60 | iron | 2 | 4.91 | 2.466 ± 0.005 | 1.194 | 1.124 |
| Co-60 | iron | 4 | 9.83 | 4.274 ± 0.021 | 1.268 | 1.179 |
| Co-60 | iron | 7 | 17.20 | 7.632 ± 0.075 | 1.304 | 1.200 |
| Co-60 | iron | 10 | 24.57 | 11.613 ± 0.232 | 1.310 | 1.206 |
| Co-60 | lead | 1 | 1.58 | 1.376 ± 0.002 | 1.037 | 0.998 |
| Co-60 | lead | 2 | 3.15 | 1.691 ± 0.003 | 1.055 | 1.011 |
| Co-60 | lead | 4 | 6.31 | 2.258 ± 0.007 | 1.073 | 1.032 |
| Co-60 | lead | 7 | 11.04 | 3.061 ± 0.032 | 1.080 | 1.046 |
| Co-60 | lead | 10 | 15.77 | 3.818 ± 0.082 | 1.080 | 1.061 |

PK-LSPBF / MC: median 1.307, range 1.029-1.711; PK-ANS / MC: median 1.179, range 0.998-1.449.

## Lead + water

| source | order | lead (cm) | water (cm) | MC dose / uncollided | PK last / MC | PK broder / MC | PK max / MC |
|---|---|---:|---:|---:|---:|---:|---:|
| Cs-137 | Pb-water | 2 | 20 | 3.33 ± 0.02 | 3.40 | 2.23 | 3.40 |
| Cs-137 | water-Pb | 2 | 20 | 2.11 ± 0.01 | 0.96 | 1.97 | 5.36 |
| Cs-137 | Pb-water | 5 | 20 | 3.83 ± 0.06 | 6.54 | 2.69 | 6.54 |
| Cs-137 | water-Pb | 5 | 20 | 2.38 ± 0.05 | 1.05 | 1.78 | 10.51 |
| Cs-137 | Pb-water | 2 | 50 | 8.72 ± 0.07 | 2.70 | 2.26 | 2.70 |
| Cs-137 | water-Pb | 2 | 50 | 3.22 ± 0.05 | 0.84 | 3.81 | 7.33 |
| Co-60 | Pb-water | 2 | 20 | 2.62 ± 0.01 | 1.72 | 1.35 | 1.72 |
| Co-60 | water-Pb | 2 | 20 | 2.04 ± 0.01 | 0.98 | 1.41 | 2.20 |
| Co-60 | Pb-water | 5 | 20 | 3.36 ± 0.01 | 2.35 | 1.36 | 2.35 |
| Co-60 | water-Pb | 5 | 20 | 2.57 ± 0.02 | 1.02 | 1.35 | 3.08 |
| Co-60 | Pb-water | 2 | 50 | 5.09 ± 0.03 | 1.61 | 1.42 | 1.61 |
| Co-60 | water-Pb | 2 | 50 | 3.14 ± 0.03 | 0.87 | 1.93 | 2.60 |

Median PK/MC: last 1.33, broder 1.85, max 2.89; non-conservative cases (< 0.95): last 2, broder 0, max 0 of 12.

## Design: lead + concrete

Co-60, 10 Ci, detector at 3 m, limit 10 uSv/h (H*(10)); lead on the source side, then concrete; point kernel with LSPBF buildup and the Broder rule.

Scan over lead 0-20 cm: thinnest 13.50 cm Pb + 0.00 cm concrete, lightest 13.50 cm Pb + 0.00 cm concrete.

| design | lead (cm) | concrete (cm) | total (cm) | mass (g/cm^2) | PK (uSv/h) | MC (uSv/h) |
|---|---:|---:|---:|---:|---:|---:|
| lead only | 13.42 | 0.00 | 13.42 | 152 | 10.00 | 7.61 ± 0.06 |
| concrete only | 0.00 | 77.51 | 77.51 | 178 | 10.00 | 4.53 ± 0.05 |
| best mix by mass | 13.25 | 1.48 | 14.73 | 154 | 10.00 | 7.21 ± 0.06 |

Total run time 605 s.
