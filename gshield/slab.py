"""Monte Carlo for a point source in front of layered slab shields.

Geometry (z axis): isotropic point source at z = 0 in vacuum; contiguous slabs
of infinite lateral extent between z_front and z_back (layers in order away
from the source); point detector on the axis at z = z_det > z_back, in vacuum.
Photons that leave the slab stack are lost (no air, no room scatter).

Estimators
----------
* point detector (next-event) estimator: at every collision the expected
  contribution of the outgoing photon(s) reaching the detector without a
  further collision is scored,
      w * P_i * p_i(mu_d) / (2 pi) * exp(-tau) / d^2 * k(E')
  for incoherent scattering (Klein-Nishina angular pdf in mu), and with
  p = 1/2 (isotropic, per 2 pi) for annihilation and fluorescence photons.
  The detector is outside the slabs, so d >= z_det - z_back and the variance
  stays bounded.
* disk check: fluence through a small disk of radius rho on the detector plane,
  scored by surface crossings, as an independent check of the estimator.

Physics as in gshield.mc (implicit capture, Klein-Nishina, pair -> 2 x 511 keV,
optional K fluorescence, no coherent scattering, no bremsstrahlung).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import dose as _dose
from .mc import ME, XSTable, isotropic, k_fluorescence, kn_dsigma_dmu, kn_sigma, rotate, sample_kn


@dataclass
class SlabResult:
    dose_unc: float  # per source photon at the detector
    dose_col: float
    sigma_col: float
    disk_col: float | None
    disk_sigma: float | None
    n: int

    @property
    def buildup(self):
        return 1.0 + self.dose_col / self.dose_unc

    @property
    def buildup_sigma(self):
        return self.sigma_col / self.dose_unc

    @property
    def dose(self):
        return self.dose_unc + self.dose_col


class SlabMC:
    def __init__(self, E0, layers, z_front, z_det, quantity="h10", xs_mode="eprdata",
                 e_cut=0.01, fluorescence=True, disk_radius=None):
        self.E0 = float(E0)
        self.layers = layers
        bounds = np.cumsum([z_front] + [t for _, t in layers])
        self.z = bounds  # layer i spans z[i]..z[i+1]
        if z_det <= self.z[-1]:
            raise ValueError("detector must be behind the last slab")
        self.z_det = float(z_det)
        self.quantity = quantity
        self.e_cut = e_cut
        self.xs = [XSTable(m, xs_mode) for m, _ in layers]
        self.fl = [k_fluorescence(m) if fluorescence else None for m, _ in layers]
        eg = np.geomspace(e_cut, max(self.E0, 0.6), 800)
        self._lnE, self._k = np.log(eg), _dose.coefficient(np.clip(eg, 0.01, 10.0), quantity)
        self.disk = disk_radius
        # optical depth of each layer along z at E0 (for the weight window)
        mu0 = np.array([x(np.array([self.E0]))[0] for x in self.xs])
        self._mu0 = mu0
        self._tau_bounds = np.concatenate([[0.0], np.cumsum(mu0 * np.diff(self.z))])

    def k(self, E):
        return np.interp(np.log(E), self._lnE, self._k)

    # ---------------------------------------------------------------- helpers
    def layer_of(self, z):
        return np.clip(np.searchsorted(self.z, z, side="right") - 1, 0, len(self.layers) - 1)

    def tau_to_detector(self, pos, E):
        """Optical depth from points inside the stack to the detector, at energies E."""
        dz = self.z_det - pos[:, 2]
        d = np.sqrt(pos[:, 0] ** 2 + pos[:, 1] ** 2 + dz ** 2)
        inv_cos = d / dz
        tau = np.zeros(len(E))
        for i, xs in enumerate(self.xs):
            lo = np.maximum(pos[:, 2], self.z[i])
            seg = np.maximum(self.z[i + 1] - lo, 0.0)
            if np.any(seg > 0):
                tau += xs(E) * seg * inv_cos
        return tau, d, dz / d

    def uncollided(self):
        tau = sum(xs(np.array([self.E0]))[0] * t for xs, (_, t) in zip(self.xs, self.layers))
        return np.exp(-tau) / (4 * np.pi * self.z_det ** 2) * float(self.k(np.array([self.E0]))[0])

    def w_target(self, z):
        """Weight window exp(-0.6 tau), tau = normal optical depth at E0 from the front
        face. The exponent was chosen by comparing figures of merit for water, concrete,
        iron and lead at 10 mfp (0.5-0.7 all work; buildup-shaped windows did worse).
        It only steers the sampling."""
        return np.exp(-0.6 * np.interp(z, self.z, self._tau_bounds))

    # ---------------------------------------------------------------- transport
    def run(self, n, seed=1, batches=20, max_pop=400_000):
        rng = np.random.default_rng(seed)
        nb = n // batches
        scores, disks = [], []
        for _ in range(batches):
            s, dsk = self._batch(nb, rng, max_pop)
            scores.append(s / nb)
            disks.append(dsk / nb / (np.pi * self.disk ** 2) if self.disk else 0.0)
        scores, disks = np.array(scores), np.array(disks)
        disk_ok = self.disk is not None
        return SlabResult(self.uncollided(), scores.mean(), scores.std(ddof=1) / np.sqrt(batches),
                          disks.mean() if disk_ok else None,
                          disks.std(ddof=1) / np.sqrt(batches) if disk_ok else None, nb * batches)

    def _batch(self, n, rng, max_pop):
        # source photons: only those heading into the stack matter
        u = isotropic(n, rng)
        fwd = u[:, 2] > 0
        u = u[fwd]
        w = np.ones(len(u))
        t = self.z[0] / u[:, 2]
        pos = t[:, None] * u  # on the front face
        E = np.full(len(u), self.E0)
        collided = np.zeros(len(u), bool)
        score = 0.0
        disk = 0.0  # sum of w k / cos over crossings of the disk (divided by its area in run)
        rho2 = None if self.disk is None else self.disk ** 2
        while E.size:
            lay = self.layer_of(pos[:, 2])
            mt = np.empty(E.size)
            for i, xs in enumerate(self.xs):
                sel = lay == i
                if sel.any():
                    mt[sel] = xs(E[sel])
            s = -np.log(rng.random(E.size)) / mt
            # flights longer than half a mean free path (at E0, local layer) stop at a
            # virtual point without collision, so the weight window acts along them
            smax = 0.5 / self._mu0[lay]
            virt = s > smax
            s = np.minimum(s, smax)
            # distance to the layer boundary along u
            uz = u[:, 2]
            zb = np.where(uz > 0, self.z[lay + 1], self.z[lay])
            with np.errstate(divide="ignore"):
                sb = np.where(uz != 0, (zb - pos[:, 2]) / uz, np.inf)
            sb = np.maximum(sb, 0.0)
            hit = s >= sb
            s = np.minimum(s, sb)
            pos = pos + s[:, None] * u
            # boundary crossings: move to the next layer or leave the stack
            if hit.any():
                pos[hit, 2] = zb[hit]
                out = hit & (((uz > 0) & (lay == len(self.layers) - 1)) | ((uz < 0) & (lay == 0)))
                if rho2 is not None:
                    # leaving through the back face: score the disk on the detector plane
                    back = out & (uz > 0) & collided
                    if back.any():
                        tt = (self.z_det - pos[back, 2]) / uz[back]
                        x = pos[back, 0] + tt * u[back, 0]
                        y = pos[back, 1] + tt * u[back, 1]
                        on = x * x + y * y < rho2
                        if on.any():
                            disk += np.sum(w[back][on] / uz[back][on] * self.k(E[back][on]))
                # nudge across the boundary
                pos[hit & ~out, 2] += np.sign(uz[hit & ~out]) * 1e-9
                keep = ~out
                stay = keep & hit
                pos, u, E, w, collided = pos[keep], u[keep], E[keep], w[keep], collided[keep]
                col = (~hit & ~virt)[keep]
                lay = self.layer_of(pos[:, 2])
            else:
                col = ~virt
                stay = None
            del stay
            if not col.any():
                continue
            # ---- collisions (in place for the colliding subset)
            ci = np.nonzero(col)[0]
            cp, cu, cE, cw, cl = pos[ci], u[ci], E[ci], w[ci], lay[ci]
            p_ph = np.empty(ci.size)
            p_pa = np.empty(ci.size)
            fl_y = np.zeros(ci.size)
            for i, xs in enumerate(self.xs):
                sel = cl == i
                if sel.any():
                    tot = xs(cE[sel])
                    p_ph[sel] = xs(cE[sel], "photo") / tot
                    p_pa[sel] = xs(cE[sel], "pair") / tot
                    if self.fl[i] is not None:
                        f = self.fl[i]
                        fl_y[sel] = np.where(cE[sel] > f["edge"], p_ph[sel] * f["yield"], 0.0)
            p_inc = 1.0 - p_ph - p_pa
            # ---- next-event scores
            tau, d, mu_det_z = self.tau_to_detector(cp, cE)
            ud = np.stack([-cp[:, 0], -cp[:, 1], self.z_det - cp[:, 2]], axis=1) / d[:, None]
            mu_d = np.clip(np.einsum("ij,ij->i", cu, ud), -1.0, 1.0)
            E_sc = cE / (1.0 + cE / ME * (1.0 - mu_d))
            pdf = kn_dsigma_dmu(cE, mu_d) / kn_sigma(cE)
            tau_sc = self.tau_to_detector(cp, E_sc)[0]
            score += np.sum(cw * p_inc * pdf / (2 * np.pi) * np.exp(-tau_sc) / d ** 2 * self.k(E_sc))
            if np.any(p_pa > 0):
                ea = np.full(ci.size, ME)
                tau_a = self.tau_to_detector(cp, ea)[0]
                score += np.sum(cw * p_pa * 2.0 / (4 * np.pi) * np.exp(-tau_a) / d ** 2 * self.k(ea))
            if np.any(fl_y > 0):
                for i, f in enumerate(self.fl):
                    if f is None:
                        continue
                    for e_l, p_l in zip(f["energies"], np.diff(np.concatenate([[0], f["cdf"]]))):
                        el = np.full(ci.size, e_l)
                        tau_f = self.tau_to_detector(cp, el)[0]
                        score += np.sum(cw * fl_y * p_l / (4 * np.pi) * np.exp(-tau_f) / d ** 2
                                        * self.k(el) * (cl == i))
            # ---- analog continuation (implicit capture)
            w_new = cw * (1.0 - p_ph)
            parts = []
            nc = ~col
            parts.append((pos[nc], u[nc], E[nc], w[nc], collided[nc]))
            emit = rng.random(ci.size) < fl_y
            if emit.any():
                for i, f in enumerate(self.fl):
                    sel = emit & (cl == i)
                    if f is None or not sel.any():
                        continue
                    k = int(sel.sum())
                    line = np.searchsorted(f["cdf"], rng.random(k))
                    parts.append((cp[sel], isotropic(k, rng), f["energies"][line], cw[sel], np.ones(k, bool)))
            is_pair = rng.random(ci.size) * (1.0 - p_ph) < p_pa
            if is_pair.any():
                k = int(is_pair.sum())
                dd = isotropic(k, rng)
                parts.append((cp[is_pair], dd, np.full(k, ME), w_new[is_pair], np.ones(k, bool)))
                parts.append((cp[is_pair], -dd, np.full(k, ME), w_new[is_pair], np.ones(k, bool)))
            inc = ~is_pair
            E2, mu = sample_kn(cE[inc], rng)
            parts.append((cp[inc], rotate(cu[inc], mu, rng), E2, w_new[inc], np.ones(int(inc.sum()), bool)))
            pos = np.concatenate([q[0] for q in parts])
            u = np.concatenate([q[1] for q in parts])
            E = np.concatenate([q[2] for q in parts])
            w = np.concatenate([q[3] for q in parts])
            collided = np.concatenate([q[4] for q in parts])  # photons that only crossed a
            keep = E > self.e_cut  # boundary or stopped virtually keep their flag
            pos, u, E, w, collided = pos[keep], u[keep], E[keep], w[keep], collided[keep]
            # ---- weight window on depth
            wt = self.w_target(pos[:, 2])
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
                ns = np.where(high, np.minimum(np.floor(w / wt), 20).astype(int), 1)
                pos, u, E = np.repeat(pos, ns, axis=0), np.repeat(u, ns, axis=0), np.repeat(E, ns)
                w, collided = np.repeat(w / ns, ns), np.repeat(collided, ns)
        return score, disk
