# Monte Carlo verification (v0.4)

Klein-Nishina sampling, 10^6 samples, 50 bins in cos(theta):

| E (MeV) | chi^2 / dof | mean E'/E sampled | mean E'/E exact |
|---:|---:|---:|---:|
| 0.6617 | 0.93 | 0.61850 | 0.61844 |
| 1.25 | 1.15 | 0.52906 | 0.52942 |

Uncollided fluence in water at 1 MeV, scattering off, vs exp(-mu r)/(4 pi r^2):

| N | rel. error at 1 mfp | at 3 mfp | at 5 mfp | time (s) |
|---:|---:|---:|---:|---:|
| 10000 | -0.0048 | -0.0841 | -0.1095 | 0.0 |
| 40000 | -0.0102 | +0.0008 | -0.0427 | 0.0 |
| 160000 | +0.0049 | -0.0079 | +0.0491 | 0.1 |
| 640000 | -0.0002 | +0.0037 | -0.0033 | 0.3 |
| 2560000 | +0.0006 | +0.0011 | -0.0059 | 1.2 |

RMS error over 16 seeds falls as N^-0.52 (expected N^-0.5).
