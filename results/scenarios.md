# Application tables (v0.7)

Point source, detector at 2 m, single slab; H*(10) rate in uSv/h. Point kernel with
ANS-6.4.3 buildup. The v0.6 slab Monte Carlo puts the true slab dose 0-31 % lower
(PK/MC 1.00-1.45 for these materials), so the thicknesses below err on the safe side.

## Unshielded dose rate at 2 m

| source | 1 GBq | 37 GBq (1 Ci) | 370 GBq (10 Ci) |
|---|---:|---:|---:|
| Cs-137 | 22.8 | 842 | 8.42e+03 |
| Co-60 | 87.1 | 3.22e+03 | 3.22e+04 |

## Thickness needed to reach a dose-rate limit at 2 m (cm)

| source | activity | material | 100 uSv/h | 10 uSv/h | 1 uSv/h |
|---|---|---|---:|---:|---:|
| Cs-137 | 1 GBq | lead | 0.0 | 0.9 | 3.2 |
| Cs-137 | 1 GBq | concrete | 0.0 | 12.4 | 31.2 |
| Cs-137 | 37 GBq (1 Ci) | lead | 2.2 | 4.4 | 6.4 |
| Cs-137 | 37 GBq (1 Ci) | concrete | 23.7 | 40.6 | 56.1 |
| Cs-137 | 370 GBq (10 Ci) | lead | 4.4 | 6.4 | 8.5 |
| Cs-137 | 370 GBq (10 Ci) | concrete | 40.6 | 56.1 | 71.1 |
| Co-60 | 1 GBq | lead | 0.0 | 4.4 | 8.5 |
| Co-60 | 1 GBq | concrete | 0.0 | 29.2 | 51.4 |
| Co-60 | 37 GBq (1 Ci) | lead | 6.8 | 10.8 | 14.8 |
| Co-60 | 37 GBq (1 Ci) | concrete | 42.1 | 63.2 | 83.3 |
| Co-60 | 370 GBq (10 Ci) | lead | 10.8 | 14.8 | 18.7 |
| Co-60 | 370 GBq (10 Ci) | concrete | 63.2 | 83.3 | 103.0 |

## Tenth-value layers (cm)

| source | material | TVL1 | TVL2 | TVL3 | TVL4 |
|---|---|---:|---:|---:|---:|
| Cs-137 | lead | 2.39 | 2.13 | 2.08 | 2.05 |
| Cs-137 | iron | 7.18 | 5.17 | 4.83 | 4.66 |
| Cs-137 | concrete | 25.03 | 16.75 | 15.49 | 14.87 |
| Cs-137 | water | 57.67 | 36.04 | 32.99 | 31.47 |
| Co-60 | lead | 4.67 | 4.11 | 3.98 | 3.93 |
| Co-60 | iron | 9.26 | 6.96 | 6.51 | 6.30 |
| Co-60 | concrete | 30.58 | 22.05 | 20.56 | 19.85 |
| Co-60 | water | 67.52 | 46.84 | 43.48 | 41.88 |
