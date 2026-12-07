"""v0.7 (optional): the slab problem with OpenMC photon transport vs our Monte Carlo.

Same geometry as benchmarks/slab_check.py: isotropic point source at z = 0,
slab from z = 10 cm, detector 10 cm behind the slab. OpenMC has no point
detector, so its dose is the track-length fluence in a small void sphere
(radius 3 cm) around the detector point, folded with the ICRP 74 H*(10)
coefficients through an EnergyFunctionFilter (log-log). The source emits into
the forward hemisphere only (backward photons never reach the slab) and the
result is halved to give "per source photon".

OpenMC physics (ENDF/B-VIII.0 photoatomic data): coherent scattering, bound
Compton with Doppler broadening, fluorescence, thick-target bremsstrahlung.
Our MC: no coherent scattering, Klein-Nishina angles, bound incoherent cross
section, Pb K fluorescence, no bremsstrahlung. Photon cut-off 10 keV in both.
The slab is laterally finite in OpenMC (inside a 300 cm vacuum sphere).

Needs OpenMC (openmc-env) and OPENMC_CROSS_SECTIONS pointing at a library with
photon data. usage:
    python benchmarks/openmc_slab.py            # check data, then run
    python benchmarks/openmc_slab.py --check    # only check the photon data
    python benchmarks/openmc_slab.py 2000000 20 # particles per batch, batches
Writes results/openmc_slab.md. Run directories go to openmc_runs/ (git-ignored).
"""
import os
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from gshield import dose as gdose  # noqa: E402
from gshield import materials as M  # noqa: E402
from gshield.slab import SlabMC  # noqa: E402
from gshield.xsdata import element  # noqa: E402

FRONT, BEHIND, R_DET, R_WORLD = 10.0, 10.0, 3.0, 300.0
CASES = [(E, m, x) for E in (0.6617, 1.25) for m in ("water", "concrete", "iron", "lead") for x in (2, 4)]
RUN_DIR = os.path.join(ROOT, "openmc_runs")


def photon_elements():
    """Element symbols with photon data in the library named by OPENMC_CROSS_SECTIONS."""
    path = os.environ.get("OPENMC_CROSS_SECTIONS")
    if not path or not os.path.exists(path):
        return None, path
    root = ET.parse(path).getroot()
    have = set()
    for lib in root.iter("library"):
        if lib.get("type") == "photon":
            have.update(lib.get("materials", "").split())
    return have, path


def check():
    have, path = photon_elements()
    if have is None:
        print(f"OPENMC_CROSS_SECTIONS not set or missing: {path!r}")
        return False
    need = set()
    for m in ("water", "concrete", "iron", "lead"):
        need.update(element(Z).symbol for Z in M.get(m)._w)
    missing = sorted(need - have)
    print(f"cross_sections.xml: {path}")
    print(f"photon libraries: {len(have)} elements; needed: {' '.join(sorted(need))}")
    if missing:
        print(f"MISSING photon data for: {' '.join(missing)}")
        return False
    print("all photon data present")
    return True


def openmc_case(E, mname, x, particles, batches, threads):
    import openmc

    mat = M.get(mname)
    t = x / mat.mu(E)
    z_det = FRONT + t + BEHIND
    om = openmc.Material(name=mname)
    for Z, w in mat._w.items():
        om.add_element(element(Z).symbol, w, "wo")
    om.set_density("g/cm3", mat.density)

    zf, zb = openmc.ZPlane(z0=FRONT), openmc.ZPlane(z0=FRONT + t)
    world = openmc.Sphere(r=R_WORLD, boundary_type="vacuum")
    det = openmc.Sphere(x0=0.0, y0=0.0, z0=z_det, r=R_DET)
    slab_region = +zf & -zb & -world
    c_slab = openmc.Cell(fill=om, region=slab_region)
    c_det = openmc.Cell(region=-det)
    c_void = openmc.Cell(region=-world & ~slab_region & +det)
    geom = openmc.Geometry([c_slab, c_det, c_void])

    e_tab, k_tab = gdose.table("h10")  # MeV, pSv cm^2
    tally = openmc.Tally(name="dose")
    tally.filters = [openmc.CellFilter([c_det]), openmc.ParticleFilter(["photon"]),
                     openmc.EnergyFunctionFilter(e_tab * 1e6, k_tab, interpolation="log-log")]
    tally.scores = ["flux"]

    s = openmc.Settings()
    s.run_mode = "fixed source"
    s.particles = particles
    s.batches = batches
    s.photon_transport = True
    s.electron_treatment = "ttb"
    s.cutoff = {"energy_photon": 1.0e4}
    s.source = openmc.IndependentSource(
        space=openmc.stats.Point((0.0, 0.0, 0.0)),
        angle=openmc.stats.PolarAzimuthal(mu=openmc.stats.Uniform(0.0, 1.0),
                                          phi=openmc.stats.Uniform(0.0, 2 * np.pi)),
        energy=openmc.stats.Discrete([E * 1e6], [1.0]), particle="photon")
    model = openmc.Model(geometry=geom, materials=openmc.Materials([om]), settings=s,
                         tallies=openmc.Tallies([tally]))
    cwd = os.path.join(RUN_DIR, f"{mname}_{E:g}_{x}")
    os.makedirs(cwd, exist_ok=True)
    sp = model.run(cwd=cwd, threads=threads, output=False)
    with openmc.StatePoint(sp) as f:
        tl = f.get_tally(name="dose")
        mean, sd = float(tl.mean.ravel()[0]), float(tl.std_dev.ravel()[0])
    vol = 4.0 / 3.0 * np.pi * R_DET ** 3
    # forward hemisphere only -> x 0.5 per source photon
    return 0.5 * mean / vol, 0.5 * sd / vol, t, z_det


def sphere_average_factor(E, mat, t, z_det, n=200_000, seed=0):
    """<uncollided kernel over the detector sphere> / value at its centre."""
    rng = np.random.default_rng(seed)
    p = rng.normal(size=(n, 3))
    p *= (R_DET * rng.random(n) ** (1 / 3) / np.linalg.norm(p, axis=1))[:, None]
    p[:, 2] += z_det
    d = np.linalg.norm(p, axis=1)
    tau = mat.mu(E, coherent=False) * t * d / p[:, 2]
    k = np.exp(-tau) / d ** 2
    return k.mean() / (np.exp(-mat.mu(E, coherent=False) * t) / z_det ** 2)


def main(particles, batches):
    if not check():
        print("OpenMC comparison skipped.")
        return
    threads = os.cpu_count()
    out = ["# OpenMC photon transport vs our Monte Carlo, slab shields (v0.7)", "",
           f"Point source; slab face {FRONT:g} cm; detector {BEHIND:g} cm behind the slab; H*(10).",
           f"OpenMC: {particles} x {batches} forward photons, dose in a {R_DET:g} cm void sphere.",
           "Ours: point-detector estimator, 1,000,000 photons. 'sphere avg' is the analytic",
           "ratio of the uncollided dose averaged over the sphere to its value at the centre.", "",
           "| E (MeV) | material | mfp | t (cm) | OpenMC (pSv/photon) | ours | OpenMC / ours | sphere avg |",
           "|---:|---|---:|---:|---:|---:|---:|---:|"]
    ratios = []
    for E, m, x in CASES:
        t0 = time.time()
        d_om, s_om, t, z_det = openmc_case(E, m, x, particles, batches, threads)
        r = SlabMC(E, [(M.get(m), t)], FRONT, z_det).run(1_000_000, seed=7, batches=20)
        d_us, s_us = r.dose, r.sigma_col
        q = d_om / d_us
        sq = q * np.hypot(s_om / d_om, s_us / d_us)
        f = sphere_average_factor(E, M.get(m), t, z_det)
        ratios.append(q)
        out.append(f"| {E:g} | {m} | {x} | {t:.2f} | {d_om:.4g} ± {s_om:.2g} | {d_us:.4g} ± {s_us:.2g} | "
                   f"{q:.3f} ± {sq:.3f} | {f:.3f} |")
        print(out[-1], f"({time.time() - t0:.0f} s)", flush=True)
    ratios = np.array(ratios)
    out += ["", f"OpenMC / ours: median {np.median(ratios):.3f}, range {ratios.min():.3f}-{ratios.max():.3f}."]
    with open(os.path.join(ROOT, "results", "openmc_slab.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out[-2:]))


if __name__ == "__main__":
    if "--check" in sys.argv:
        check()
    else:
        args = [a for a in sys.argv[1:] if not a.startswith("-")]
        main(int(args[0]) if args else 1_000_000, int(args[1]) if len(args) > 1 else 20)
