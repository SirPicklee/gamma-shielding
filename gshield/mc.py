"""Monte Carlo photon transport (vectorised numpy, event-based).

Physics
-------
* photoelectric absorption: implicit capture (the weight is multiplied by the
  scattering probability at every collision); optional K-shell fluorescence;
* incoherent scattering: Klein-Nishina angular distribution (free electron),
  sampled with Kahn's rejection method;
* pair production: the photon is replaced by two 0.511 MeV photons emitted
  back to back, isotropically, at the interaction point (positron annihilates
  at rest, locally);
* coherent scattering is left out of the transport and of mu (the
  ANS-6.4.3 convention); without atomic form factors it cannot be sampled
  properly, and it changes the direction of a high-energy photon very little;
* bremsstrahlung of secondary electrons is neglected (ANS-6.4.3 includes it
  for heavy elements; it matters mainly above a few MeV);
* photons below ``e_cut`` (default 10 keV) are terminated.

``xs_mode``
  'eprdata'  incoherent cross section from EPRDATA14 (bound electrons);
  'kn'       free-electron Klein-Nishina cross section, Z/A * N_A * sigma_KN,
             the physics assumed by ANS-6.4.3.

Geometry and tallies
--------------------
``InfiniteMedium``: point isotropic source at the origin of an infinite
homogeneous medium. Fluence and dose at radius R are scored with the surface
crossing estimator, w / (4 pi R^2 |cos theta|), with |cos theta| < 0.1 replaced
by 0.05 (the MCNP convention). Uncollided and collided parts are scored
separately. Variance reduction: implicit capture, Russian roulette and
splitting against a weight window proportional to the expected weight
flux through the sphere of radius r, ~ B_guess(x) exp(-x) with x = mu0 r, so
that every tally sphere sees roughly the same number of crossings. B_guess is
the LSPBF fluence buildup when the material is tabulated, else 1 + x. The
window only steers the sampling; it does not change the expected scores.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import dose as _dose
from .materials import Material

ME = 0.51099895  # electron rest energy, MeV
RE = 2.8179403262e-13  # classical electron radius, cm
NA = 6.02214076e23


# --------------------------------------------------------------- sampling

def sample_kn(E, rng):
    """Sample scattered energy and cos(theta) from Klein-Nishina (Kahn 1954).

    Returns (E', mu). Vectorised; rejection loop over the not-yet-accepted.
    """
    E = np.asarray(E, dtype=float)
    a = E / ME
    x = np.empty_like(a)  # x = E / E'  in [1, 1 + 2a]
    todo = np.arange(a.size)
    while todo.size:
        aa = a[todo]
        r1, r2, r3 = rng.random((3, todo.size))
        branch1 = r1 <= (1.0 + 2.0 * aa) / (9.0 + 2.0 * aa)
        xx = np.where(branch1, 1.0 + 2.0 * aa * r2, (1.0 + 2.0 * aa) / (1.0 + 2.0 * aa * r2))
        mu = 1.0 - (xx - 1.0) / aa
        acc = np.where(branch1, r3 <= 4.0 * (1.0 / xx - 1.0 / xx ** 2), r3 <= 0.5 * (mu ** 2 + 1.0 / xx))
        x[todo[acc]] = xx[acc]
        todo = todo[~acc]
    mu = 1.0 - (x - 1.0) / a
    return E / x, np.clip(mu, -1.0, 1.0)


def kn_dsigma_dmu(E, mu):
    """Klein-Nishina d sigma / d mu per electron (cm^2)."""
    a = E / ME
    r = 1.0 / (1.0 + a * (1.0 - mu))  # E'/E
    return np.pi * RE ** 2 * r ** 2 * (r + 1.0 / r - (1.0 - mu ** 2))


def kn_sigma(E):
    """Total Klein-Nishina cross section per electron (cm^2)."""
    a = np.asarray(E, dtype=float) / ME
    t1 = (1 + a) / a ** 2 * (2 * (1 + a) / (1 + 2 * a) - np.log(1 + 2 * a) / a)
    t2 = np.log(1 + 2 * a) / (2 * a) - (1 + 3 * a) / (1 + 2 * a) ** 2
    return 2 * np.pi * RE ** 2 * (t1 + t2)


def isotropic(n, rng):
    mu = 2.0 * rng.random(n) - 1.0
    phi = 2.0 * np.pi * rng.random(n)
    s = np.sqrt(1.0 - mu ** 2)
    return np.stack([s * np.cos(phi), s * np.sin(phi), mu], axis=1)


def rotate(u, mu, rng):
    """New direction at polar cosine mu to u, uniform azimuth."""
    phi = 2.0 * np.pi * rng.random(len(mu))
    s = np.sqrt(np.maximum(0.0, 1.0 - mu ** 2))
    cphi, sphi = np.cos(phi), np.sin(phi)
    ux, uy, uz = u[:, 0], u[:, 1], u[:, 2]
    a = np.sqrt(np.maximum(1e-300, 1.0 - uz ** 2))
    near_pole = a < 1e-6
    a_safe = np.where(near_pole, 1.0, a)
    nx = mu * ux + s * (ux * uz * cphi - uy * sphi) / a_safe
    ny = mu * uy + s * (uy * uz * cphi + ux * sphi) / a_safe
    nz = mu * uz - s * a * cphi
    sign = np.sign(uz)
    nx = np.where(near_pole, s * cphi, nx)
    ny = np.where(near_pole, s * sphi, ny)
    nz = np.where(near_pole, sign * mu, nz)
    v = np.stack([nx, ny, nz], axis=1)
    return v / np.linalg.norm(v, axis=1, keepdims=True)


# --------------------------------------------------------------- fluorescence

# K x-ray lines (keV) and K-shell fluorescence yields.
# Energies: Kaye & Laby, Tables of Physical & Chemical Constants, 16th ed.,
# section 4.2.1. Relative intensities: the generic values printed there
# (Ka1 100, Ka2 ~50-53, Kb1 ~20, Kb3 ~10) -> approximate.
# omega_K: M.O. Krause, J. Phys. Chem. Ref. Data 8 (1979) 307 (as tabulated in
# the Table of Isotopes, 8th ed., Table 3).
K_LINES = {
    82: {"omega_k": 0.963,
         "lines": ((74.969, 100.0), (72.804, 52.0), (84.936, 20.0), (84.450, 10.0))},
}


def k_fluorescence(material: Material):
    """Fluorescence parameters of the heaviest tabulated element of a material.

    The probability that a photoabsorption above the K edge emits a K x-ray is
    w_Z * P_K * omega_K, with w_Z the element's share of the photoelectric
    cross section at the edge and P_K = 1 - 1/J (J: K-edge jump ratio of the
    EPRDATA14 photoelectric cross section). Returns None if no element of the
    material is in K_LINES.
    """
    from .xsdata import element
    Zs = [Z for Z in material._w if Z in K_LINES]
    if not Zs:
        return None
    Z = max(Zs)
    el = element(Z)
    edge = el.edges()[-1]
    below = el.mu_rho(edge * (1 - 1e-6), "photo")
    above = el.mu_rho(edge * (1 + 1e-6), "photo")
    p_k = 1.0 - below / above
    share = material._w[Z] * above / material.mu_rho(edge * (1 + 1e-6), "photo")
    e = np.array([x for x, _ in K_LINES[Z]["lines"]]) * 1e-3
    p = np.array([y for _, y in K_LINES[Z]["lines"]])
    return {"edge": float(edge), "yield": float(share * p_k * K_LINES[Z]["omega_k"]),
            "energies": e, "cdf": np.cumsum(p) / p.sum(), "Z": Z, "p_k": float(p_k)}


# --------------------------------------------------------------- material tables

@dataclass
class XSTable:
    """Macroscopic cross sections (1/cm) of one material on a fine energy grid."""

    material: Material
    xs_mode: str = "eprdata"
    e_min: float = 0.001
    e_max: float = 20.0
    n: int = 3000
    fluorescence: dict | None = None  # see k_fluorescence()
    grid: np.ndarray = field(init=False)

    def __post_init__(self):
        m = self.material
        g = np.geomspace(self.e_min, self.e_max, self.n)
        edges = m.edges()
        edges = edges[(edges > self.e_min) & (edges < self.e_max)]
        g = np.sort(np.concatenate([g, edges * (1 - 1e-7), edges * (1 + 1e-7)]))
        self.grid = g
        self.lng = np.log(g)
        rho = m.density
        self.photo = rho * m.mu_rho(g, "photo")
        self.pair = rho * m.mu_rho(g, "pair")
        if self.xs_mode == "kn":
            # electrons per gram from the composition
            from .xsdata import element
            z_over_a = sum(w * Z / element(Z).atomic_mass for Z, w in m._w.items())
            self.incoh = rho * z_over_a * NA * kn_sigma(g)
        elif self.xs_mode == "eprdata":
            self.incoh = rho * m.mu_rho(g, "incoherent")
        else:
            raise ValueError("xs_mode must be 'eprdata' or 'kn'")
        self.total = self.photo + self.incoh + self.pair
        self._ln = {k: np.log(np.maximum(getattr(self, k), 1e-300))
                    for k in ("photo", "incoh", "pair", "total")}

    def __call__(self, E, which="total"):
        E = np.asarray(E, dtype=float)
        v = np.exp(np.interp(np.log(E), self.lng, self._ln[which]))
        if which == "pair":  # exactly zero below threshold
            v = np.where(E <= 2 * ME, 0.0, v)
        return v


# --------------------------------------------------------------- transport

@dataclass
class MCResult:
    radii: np.ndarray  # cm
    E0: float
    mu0: float  # 1/cm at E0 (as used in transport)
    n_source: int
    dose_unc: np.ndarray  # per source photon, coefficient unit / cm^2 ... (dose per photon)
    dose_col: np.ndarray
    var_col: np.ndarray  # variance of the mean of dose_col (batch statistics)
    fluence_unc: np.ndarray
    fluence_col: np.ndarray
    var_fl_col: np.ndarray
    quantity: str
    spectrum: np.ndarray | None = None
    spectrum_edges: np.ndarray | None = None

    @property
    def mfp(self):
        return self.mu0 * self.radii

    def analytic_unc(self, quantity_coef):
        return np.exp(-self.mu0 * self.radii) / (4 * np.pi * self.radii ** 2) * quantity_coef

    def buildup(self, which="dose"):
        """B(r) = total / analytic uncollided, and its 1-sigma uncertainty."""
        if which == "dose":
            k0 = _dose.coefficient(self.E0, self.quantity)
            unc = self.analytic_unc(k0)
            col, var = self.dose_col, self.var_col
        else:
            unc = self.analytic_unc(1.0)
            col, var = self.fluence_col, self.var_fl_col
        return 1.0 + col / unc, np.sqrt(var) / unc


class InfiniteMedium:
    def __init__(self, material: Material, E0: float, radii_mfp, quantity="h10",
                 xs_mode="eprdata", e_cut=0.01, fluorescence=None, scatter=True,
                 spectrum_bins=None, ww=True, max_step=0.5):
        self.mat = material
        self.E0 = float(E0)
        self.quantity = quantity
        self.xs = XSTable(material, xs_mode, fluorescence=fluorescence)
        self.mu0 = float(self.xs(np.array([self.E0]))[0])
        self.radii = np.asarray(radii_mfp, dtype=float) / self.mu0
        self.e_cut = e_cut
        self.scatter = scatter
        self.ww = ww
        self.max_step = max_step  # longest flight between window checks, in mfp at E0
        self.fluor = fluorescence
        self._ww_x, self._ww_lnw = self._window()
        # fluence-to-dose on a fine grid for speed
        eg = np.geomspace(max(e_cut, 0.01), max(self.E0, 0.511) * 1.0001, 800)
        self._kg_lnE = np.log(eg)
        self._kg = _dose.coefficient(np.clip(eg, 0.01, 10.0), quantity)
        self.spectrum_bins = spectrum_bins

    def k(self, E):
        return np.interp(np.log(E), self._kg_lnE, self._kg)

    def _window(self):
        x = np.linspace(0.0, 1.2 * self.mu0 * self.radii.max() + 1.0, 200)
        try:
            from .buildup import TableBuildup
            tb = TableBuildup(self.mat.name, "fluence")
            Bg = tb(self.E0, np.minimum(x, tb.depths[-1]))
        except (KeyError, ValueError):
            Bg = 1.0 + x
        lnw = np.log(Bg) - x
        return x, lnw - lnw[0]

    def w_target(self, r):
        if not self.ww:
            return np.ones_like(r)
        return np.exp(np.interp(self.mu0 * r, self._ww_x, self._ww_lnw))

    def _tally(self, p0, u, s, w, E, collided, acc):
        """Surface-crossing tallies for segments p0 + t u, t in [0, s].

        Crossings are counted from the end points: a point with r < R is
        inside, r >= R outside (a consistent half-open rule, so a flight that
        stops exactly on a sphere is counted once, in one of its segments).
        One crossing if the end points are on different sides; two if both
        are outside and the closest approach lies inside. At either crossing
        |cos theta| = sqrt(b^2 - c0 + R^2) / R, with b = p0.u, c0 = |p0|^2.
        """
        R = self.radii
        b = np.einsum("ij,ij->i", p0, u)
        c0 = np.einsum("ij,ij->i", p0, p0)
        p1 = p0 + s[:, None] * u  # the same arithmetic as the position update,
        c1 = np.einsum("ij,ij->i", p1, p1)  # so in/out of a segment end agrees with the next start
        R2 = R[None, :] ** 2
        in0 = c0[:, None] < R2
        in1 = c1[:, None] < R2
        dmin2 = c0 - b * b  # squared distance of closest approach of the line
        tmin_in = (-b > 0) & (-b < s)
        two = (~in0) & (~in1) & tmin_in[:, None] & (dmin2[:, None] < R2)
        n = (in0 != in1).astype(float) + 2.0 * two
        if not n.any():
            return
        disc = np.maximum(b[:, None] ** 2 - c0[:, None] + R2, 0.0)
        cos = np.sqrt(disc) / R[None, :]
        cos = np.where(cos < 0.1, 0.05, cos)
        contrib = n * w[:, None] / cos
        key = "col" if collided else "unc"
        acc["fl_" + key] += contrib.sum(axis=0)
        acc["d_" + key] += (contrib * self.k(E)[:, None]).sum(axis=0)
        if self.spectrum_bins is not None and collided:
            ri, si = np.nonzero(n)
            ib = np.clip(np.searchsorted(self.spectrum_bins, E[ri]) - 1, 0, len(self.spectrum_bins) - 2)
            np.add.at(acc["spec"], (si, ib), contrib[ri, si])

    def run(self, n_photons, seed=12345, batches=20, max_pop=400_000):
        rng = np.random.default_rng(seed)
        nb = n_photons // batches
        R = self.radii
        area = 4 * np.pi * R ** 2
        batch_d, batch_f = [], []
        tot = {k: np.zeros(R.size) for k in ("fl_unc", "fl_col", "d_unc", "d_col")}
        spec = None
        if self.spectrum_bins is not None:
            spec = np.zeros((R.size, len(self.spectrum_bins) - 1))
        for _ in range(batches):
            acc = {k: np.zeros(R.size) for k in tot}
            if spec is not None:
                acc["spec"] = np.zeros_like(spec)
            self._run_batch(nb, rng, acc, max_pop)
            for k in tot:
                tot[k] += acc[k]
            if spec is not None:
                spec += acc["spec"]
            batch_d.append(acc["d_col"] / nb / area)
            batch_f.append(acc["fl_col"] / nb / area)
        n = nb * batches
        bd, bf = np.array(batch_d), np.array(batch_f)
        return MCResult(
            radii=R, E0=self.E0, mu0=self.mu0, n_source=n,
            dose_unc=tot["d_unc"] / n / area, dose_col=tot["d_col"] / n / area,
            var_col=bd.var(axis=0, ddof=1) / batches,
            fluence_unc=tot["fl_unc"] / n / area, fluence_col=tot["fl_col"] / n / area,
            var_fl_col=bf.var(axis=0, ddof=1) / batches, quantity=self.quantity,
            spectrum=None if spec is None else spec / n / area[:, None],
            spectrum_edges=self.spectrum_bins)

    def _run_batch(self, n, rng, acc, max_pop):
        pos = np.zeros((n, 3))
        u = isotropic(n, rng)
        E = np.full(n, self.E0)
        w = np.ones(n)
        collided = np.zeros(n, bool)
        xs = self.xs
        rmax = self.radii.max()
        smax = self.max_step / self.mu0
        while E.size:
            mt = xs(E)
            s = -np.log(rng.random(E.size)) / mt
            # flights longer than smax stop at a virtual point without a
            # collision (the exponential law is memoryless), so that the
            # weight window also acts along long flights
            real = s <= smax
            s = np.minimum(s, smax)
            for flag in (False, True):
                sel = np.nonzero(collided == flag)[0]
                for c in range(0, sel.size, 100_000):
                    j = sel[c:c + 100_000]
                    self._tally(pos[j], u[j], s[j], w[j], E[j], flag, acc)
            pos = pos + s[:, None] * u
            if not self.scatter:
                keep = ~real  # every real collision ends the history
                pos, u, E, w, collided = pos[keep], u[keep], E[keep], w[keep], collided[keep]
                continue
            free = ~real
            parts = [(pos[free], u[free], E[free], w[free], collided[free])]
            # ---- real collisions
            cp, cu, cE, cw = pos[real], u[real], E[real], w[real]
            cmt = mt[real]
            p_photo = xs(cE, "photo") / cmt
            p_pair = xs(cE, "pair") / cmt
            w_new = cw * (1.0 - p_photo)  # implicit capture
            if self.fluor is not None:
                fl = self.fluor
                emit = (cE > fl["edge"]) & (rng.random(cE.size) < p_photo * fl["yield"])
                if emit.any():
                    k = int(emit.sum())
                    line = np.searchsorted(fl["cdf"], rng.random(k))
                    parts.append((cp[emit], isotropic(k, rng), fl["energies"][line], cw[emit],
                                  np.ones(k, bool)))
            # incoherent or pair, in proportion to their cross sections
            is_pair = rng.random(cE.size) * (1.0 - p_photo) < p_pair
            if is_pair.any():
                k = int(is_pair.sum())
                d = isotropic(k, rng)
                pp, ww = cp[is_pair], w_new[is_pair]
                parts.append((pp, d, np.full(k, ME), ww, np.ones(k, bool)))
                parts.append((pp, -d, np.full(k, ME), ww, np.ones(k, bool)))
            inc = ~is_pair
            E2, mu = sample_kn(cE[inc], rng)
            parts.append((cp[inc], rotate(cu[inc], mu, rng), E2, w_new[inc], np.ones(int(inc.sum()), bool)))
            pos = np.concatenate([q[0] for q in parts])
            u = np.concatenate([q[1] for q in parts])
            E = np.concatenate([q[2] for q in parts])
            w = np.concatenate([q[3] for q in parts])
            collided = np.concatenate([q[4] for q in parts])
            # ---- energy cut-off
            keep = E > self.e_cut
            pos, u, E, w, collided = pos[keep], u[keep], E[keep], w[keep], collided[keep]
            if not self.ww:
                continue
            # ---- weight window on radius (frozen beyond 1.5 x the last sphere,
            # so photons that wander away are rouletted as their weight drops)
            r = np.linalg.norm(pos, axis=1)
            wt = self.w_target(np.minimum(r, rmax * 1.5))
            low = w < 0.5 * wt
            if low.any():
                idx = np.nonzero(low)[0]
                surv = rng.random(idx.size) < w[idx] / wt[idx]
                w[idx[surv]] = wt[idx[surv]]
                keep = np.ones(E.size, bool)
                keep[idx[~surv]] = False
                pos, u, E, w, collided, wt = pos[keep], u[keep], E[keep], w[keep], collided[keep], wt[keep]
            high = w > 2.0 * wt
            if high.any() and E.size < max_pop:
                nsplit = np.where(high, np.minimum(np.floor(w / wt), 20).astype(int), 1)
                pos = np.repeat(pos, nsplit, axis=0)
                u = np.repeat(u, nsplit, axis=0)
                E = np.repeat(E, nsplit)
                w = np.repeat(w / nsplit, nsplit)
                collided = np.repeat(collided, nsplit)
