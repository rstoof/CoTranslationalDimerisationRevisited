"""Effective concentration of the N-terminal end of a nascent chain at a binding site on the DNA of its own
gene (cis), from the expressome geometry of ctd/gene3d.py.

The transcript is attached to the DNA through the RNA polymerase; the ribosome that carries the chain is
either coupled to the polymerase (the expressome of PDB 6ZTJ) or tethered to it by the free RNA, as in
gene3d.py. The DNA leaves the polymerase upstream (towards the promoter) or downstream (towards the end of
the gene and beyond) as a worm-like chain with the persistence length of gene3d.py, and carries a site at
d base pairs from the active site. The N-terminal cloud of a chain of n exposed residues (mean and
covariance of compute_kernel.py) is evaluated at the site, which gives the molar concentration of the
N-terminus at the site, averaged over the arrangements that are free of clashes with the bodies. A DNA-binding
domain at the N-terminus therefore meets its site at this effective concentration.

Written with Claude Sonnet 5.5 on the basis of ctd/gene3d.py (Claude Opus 5.5).
"""
from __future__ import annotations

import numpy as np

from . import gene3d as g3

NEAR = 300          # DNA points (half-segments) closest to the polymerase that are tested at full resolution
STRIDE = 4          # beyond them every STRIDE-th point is tested


def cis_site(G, d_bp, n_res, r_nt, n_samples, seed, direction="up", pool=None, P=g3.P_DNA, batch=2000):
    """Mean effective concentration (M) of the N-terminus of a chain of n_res exposed residues at a DNA site
    d_bp from the active site of its polymerase, 'up' (towards the promoter) or 'down' (downstream).
    r_nt: nucleotides between the RNA 3' end and the P site of the ribosome (<= COUPLED_NT: coupled).
    pool: tethered placements (R, t) of the ribosome relative to the polymerase, for r_nt beyond coupling."""
    rng = np.random.default_rng(seed)
    coupled = r_nt <= g3.COUPLED_NT
    if isinstance(pool, dict):                  # as returned by gene3d.make_pools
        pool = pool.get(r_nt)
    body = G.expressome if coupled else G.polymerase
    end, u, inside = (G.end_up, G.u_up, G.bp_behind) if direction == "up" else (G.end_down, G.u_down, G.bp_ahead)
    free_bp = d_bp - inside
    if free_bp <= 0:
        raise ValueError("site inside the polymerase")
    nseg = max(int(round(free_bp / g3.SEG_BP)), 1)
    b = free_bp * g3.BP / nseg
    kap = g3.kappa_for(b, P)
    mu0, S0 = G.mom[int(n_res)]
    npts = 2 * nseg + 1
    idx = np.r_[0:min(NEAR, npts - 2), NEAR:npts - 2:STRIDE] if npts - 2 > NEAR else np.arange(npts - 2)
    idx = np.unique(np.r_[idx, npts - 3])                      # always test the site itself
    sums, sums2, acc, tot, batches = 0.0, 0.0, 0, 0, []
    while tot < n_samples:
        m = min(batch, n_samples - tot)
        pos = np.repeat(end[None], m, 0)
        uu = np.repeat(u[None], m, 0)
        pts = np.empty((m, npts, 3))
        pts[:, 0] = pos
        for s in range(nseg):
            uu = g3.bend(uu, kap, rng)
            pts[:, 2 * s + 1] = pos + 0.5 * b * uu
            pos = pos + b * uu
            pts[:, 2 * s + 2] = pos
        I, z = np.repeat(np.eye(3)[None], m, 0), np.zeros((m, 3))
        if coupled:
            Rot, tr = np.repeat(G.Rs[None], m, 0), np.repeat(G.ts[None], m, 0)
        else:
            k = rng.integers(0, len(pool[0]), m)
            Rot, tr = pool[0][k], pool[1][k]
        chk = pts[:, 2:][:, idx]
        ok = (body.clearance_lab(chk, I, z) >= g3.DNA_CLEAR).all(1)
        if not coupled:
            ok &= (G.ribosome.clearance_lab(pts[:, 1:][:, np.unique(np.r_[idx, 0])], Rot, tr) >= g3.DNA_CLEAR).all(1)
        site = pts[:, -1]
        mu = np.einsum("nij,j->ni", Rot, mu0) + tr
        S = np.einsum("nij,jk,nlk->nil", Rot, S0, Rot)
        dl = site - mu
        q = np.einsum("ni,nij,nj->n", dl, np.linalg.inv(S), dl)
        c = np.exp(-0.5 * q) / np.sqrt((2 * np.pi) ** 3 * np.linalg.det(S)) / g3.NA_A3
        c = np.where(ok, c, 0.0)
        sums += c.sum(); sums2 += (c * c).sum(); acc += int(ok.sum()); tot += m
        batches.append((c.sum(), int(ok.sum())))
    mean = sums / max(acc, 1)
    bm = np.array([s / max(a, 1) for s, a in batches])
    return dict(c=float(mean), acceptance=acc / tot, n=tot, se_batches=float(bm.std(ddof=1) / np.sqrt(len(bm))) if len(bm) > 1 else float("nan"),
                rse=float(np.sqrt(max(sums2 - sums * sums / max(acc, 1), 0)) / max(sums, 1e-300)), nseg=nseg)
