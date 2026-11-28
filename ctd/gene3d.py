"""Nascent chains on two transcripts of one gene, both still attached to the DNA through their RNA
polymerases: the effective concentration between the two chains, from atomic structures.

Bodies
  expressome  RNA polymerase, NusG, the DNA scaffold and a coupled 70S ribosome (PDB 6ZTJ,
              NusG-coupled state); used when the ribosome is at most COUPLED_NT nucleotides behind
              the 3' end of the RNA.
  polymerase  the same without the ribosome; the ribosome carrying the chain is then a separate
              body, tethered to the RNA exit of the polymerase by the free RNA between them.
  ribosome    ribosome 1 of PDB 9GFT, with the tunnel exit and the nascent-chain clouds of
              compute_kernel.py (mean and covariance of the N-terminus for each chain length).
DNA
  A worm-like chain (persistence length 50 nm, 10-bp segments) that leaves the upstream end of the
  polymerase ahead and enters the downstream end of the polymerase behind, continuing the axes of
  the upstream and downstream duplexes of the structure. Twist is free, so the two polymerases take
  every relative rotation about the DNA, which is the average over the helical phase of their spacing.
Effective concentration
  The overlap of the two Gaussian N-terminal clouds, set to zero when the point of largest overlap
  lies inside a body (as in compute_kernel.py), averaged over arrangements without steric clashes.
"""
from __future__ import annotations

import pickle
from pathlib import Path

import numpy as np

from . import pairgeom as pg
from .structure import Grid, chain_table, kabsch, read_cif

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
NA_A3 = 6.02214e-4          # molecules per A^3 at 1 mol/l
BP = 3.4                    # A per base pair
P_DNA = 500.0               # A, persistence length of DNA
SEG_BP = 10                 # base pairs per DNA segment
DNA_CLEAR = 8.0             # A, minimum distance of the DNA axis from any atom of a body
COUPLED_NT = 60             # nt between RNA 3' end and P site up to which the lead ribosome is coupled
CLASH = 3.0                 # A, clash criterion for backbone points (as in pairgeom.tethered_placements)
MAX_CLASH = 0.004           # tolerated fraction of clashing backbone points


def kappa_for(b, P=P_DNA):
    """Bending stiffness (kT) of a discrete chain E = -kappa cos(theta) with <cos theta> = exp(-b/P)."""
    target = np.exp(-b / P)
    lo, hi = 1e-3, 1e4
    for _ in range(200):
        k = np.sqrt(lo * hi)
        val = 1 / np.tanh(k) - 1 / k
        lo, hi = (k, hi) if val < target else (lo, k)
    return float(np.sqrt(lo * hi))


def bend(u, kappa, rng):
    """Rotate unit vectors u (n, 3) by angles drawn from exp(kappa cos theta), uniform azimuth."""
    n = len(u)
    x = rng.random(n)
    c = 1 + np.log1p(-x * (1 - np.exp(-2 * kappa))) / kappa
    s = np.sqrt(np.clip(1 - c * c, 0, None))
    phi = rng.random(n) * 2 * np.pi
    a = np.where(np.abs(u[:, 0:1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(u, a); e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u, e1)
    return c[:, None] * u + s[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)


def align(a, b):
    """Rotation matrices (n, 3, 3) taking unit vector a (3,) onto unit vectors b (n, 3)."""
    v = np.cross(a[None], b)
    c = b @ a
    s2 = (v * v).sum(1)
    K = np.zeros((len(b), 3, 3))
    K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -v[:, 2], v[:, 1], -v[:, 0]
    K[:, 1, 0], K[:, 2, 0], K[:, 2, 1] = v[:, 2], -v[:, 1], v[:, 0]
    f = np.where(s2 > 1e-12, (1 - c) / np.maximum(s2, 1e-12), 0.5)
    R = np.eye(3)[None] + K + f[:, None, None] * K @ K
    flip = c < -0.999999            # antiparallel: rotate by pi about any perpendicular axis
    if flip.any():
        p = np.cross(a, [1.0, 0, 0] if abs(a[0]) < 0.9 else [0, 1.0, 0]); p /= np.linalg.norm(p)
        R[flip] = 2 * np.outer(p, p) - np.eye(3)
    return R


def axis_rotation(axis, ang):
    """Rotations by angles ang (n,) about unit axes (n, 3)."""
    x, y, z = axis.T
    c, s = np.cos(ang), np.sin(ang)
    C = 1 - c
    return np.stack([np.stack([c + x * x * C, x * y * C - z * s, x * z * C + y * s], -1),
                     np.stack([y * x * C + z * s, c + y * y * C, y * z * C - x * s], -1),
                     np.stack([z * x * C - y * s, z * y * C + x * s, c + z * z * C], -1)], 1)


class Body:
    """A rigid body: clearance grid and backbone points in its own frame."""

    def __init__(self, xyz_all, xyz_backbone, every=3):
        self.grid = Grid(xyz_all, 3.0, 36.0)
        self.pts = xyz_backbone[::every].astype(np.float64)

    def clearance_lab(self, p, R, t):
        """Clearance of lab-frame points p (n, m, 3) from the body placed at (R (n,3,3), t (n,3))."""
        local = np.einsum("nji,nmj->nmi", R, p - t[:, None, :])
        return self.grid.clearance(local)


class Gene3D:
    """Geometry of two transcribing complexes on one DNA, with the nascent-chain clouds."""

    def __init__(self, pdb="6ZTJ"):
        tb, at = read_cif(DATA / "pdb" / f"{pdb}.cif.gz")
        ch = chain_table(tb, at)
        xyz = at["xyz"].astype(np.float64)
        low = {c["asym"]: c["desc"].lower() for c in ch}
        find = lambda f: [a for a in low if f(low[a])]
        rnap = find(lambda d: "rna polymerase" in d)
        nus = find(lambda d: "nusg" in d or "nusa" in d or "antitermination" in d)
        dna_t = find(lambda d: d in ("template dna strand", "t dna") or (("template" in d) and "non" not in d))
        dna_nt = find(lambda d: d in ("non-template dna strand", "nt dna") or "non-template" in d)
        mrna = find(lambda d: d.startswith("mrna") or "messenger" in d)
        s23 = find(lambda d: "23s" in d)
        trna_p = find(lambda d: "trna" in d and "p-site" in d) or find(lambda d: "trna" in d)
        sel = lambda chains: np.isin(at["asym"], chains)
        self.pdb = pdb

        # mRNA path: 3' end in the active site, exit from the polymerase, P site of the ribosome
        mm = sel(mrna) & (at["atom"] == "P")
        o = np.argsort(at["seq"][mm])
        mseq, mp = at["seq"][mm][o], xyz[mm][o]
        g_rnap = Grid(xyz[sel(rnap + nus)], 3.0, 36.0)
        cl = g_rnap.clearance(mp)
        self.active = mp[-1]
        k_exit = int(np.max(np.where(cl > 10.0)[0]))          # last residue (from the 3' end) clear of the polymerase
        self.rna_exit = mp[k_exit]
        self.nt_in_rnap = int(mseq[-1] - mseq[k_exit])
        m = sel(trna_p[:1]) & np.isin(at["seq"], [34, 35, 36]) & (at["atom"] == "P")
        self.psite_nt = int(mseq[np.argmin(np.linalg.norm(mp - xyz[m].mean(0), axis=1))])
        self.r_struct = int(mseq[-1] - self.psite_nt)          # nt between RNA 3' end and P site

        # bodies: whole expressome, and the polymerase alone (with NusG, DNA and the RNA inside it)
        mres = at["seq"]
        in_rnap_rna = sel(mrna) & (mres >= mseq[k_exit])
        rnap_body = sel(rnap + nus + dna_t + dna_nt) | in_rnap_rna
        back = np.isin(at["atom"], ["P", "CA"])
        self.expressome = Body(xyz, xyz[back])
        self.polymerase = Body(xyz[rnap_body], xyz[rnap_body & back])

        # superpose ribosome 1 of 9GFT onto the coupled ribosome (23S phosphates)
        self.ds = ds = pg.Disome()
        a23 = [c for c in chain_table(*read_cif(pg.DATA / "pdb" / "9GFT.cif.gz"))
               if c["desc"] == "23S RNA" and np.linalg.norm(c["centroid"] - ds.centre[1]) < 120][0]["asym"]
        m9 = (ds.at["asym"] == a23) & (ds.at["atom"] == "P")
        P9 = dict(zip(ds.at["seq"][m9], ds.xyz[m9]))
        mx = sel(s23) & (at["atom"] == "P")
        PX = dict(zip(at["seq"][mx], xyz[mx]))
        common = sorted(set(P9) & set(PX))
        A, B = np.array([P9[k] for k in common]), np.array([PX[k] for k in common])
        self.Rs, self.ts = kabsch(A, B)
        self.rmsd_sup = float(np.sqrt((((A @ self.Rs.T + self.ts) - B) ** 2).sum(1).mean()))
        self.exit_coupled = self.Rs @ ds.exit1 + self.ts

        # the ribosome as a separate body (9GFT ribosome 1 frame), with the anchor of its 3' mRNA side
        r1 = (ds.rib == 1)
        self.ribosome = Body(ds.xyz[r1], ds.xyz[r1 & np.isin(ds.at["atom"], ["P", "CA"])])
        self.rib_entry = ds.R12.T @ (ds.q2 - ds.t12)          # where the mRNA leaves towards the 3' end
        link = np.where(np.all(np.isclose(ds.mrna, ds.q2), axis=1))[0][0]
        self.nt_psite_to_entry = int(ds.mrna_seq[link] - ds.psite_nt[1])

        # DNA: base pairs, the two duplex axes and their ends
        def atoms(chs, name):
            mk = sel(chs) & (at["atom"] == name)
            return {int(s): p for s, p in zip(at["seq"][mk], xyz[mk])}
        def wc(chs):
            out = {}
            for nm in ("N1", "N3"):
                mk = sel(chs) & (at["atom"] == nm)
                for s, comp, p in zip(at["seq"][mk], at["comp"][mk], xyz[mk]):
                    pur = comp.strip() in ("DA", "DG", "A", "G")
                    if (pur and nm == "N1") or (not pur and nm == "N3"):
                        out[int(s)] = p
            return out
        bt, bn = wc(dna_t), wc(dna_nt)
        c1t, c1n = atoms(dna_t, "C1'"), atoms(dna_nt, "C1'")
        pairs = []
        for s, p in bt.items():
            j = min(bn, key=lambda q: np.linalg.norm(bn[q] - p))
            if np.linalg.norm(bn[j] - p) < 3.6 and s in c1t and j in c1n:
                pairs.append((s, j))
        pairs.sort()
        # active site: the template nucleotide paired with the RNA 3' end. The RNA-DNA hybrid extends from
        # there upstream; the polymerase moves the other way, so the duplex beyond the active site is downstream.
        bm = wc(mrna)
        hyb = {}
        for s, p in bm.items():
            j = min(bt, key=lambda q: np.linalg.norm(bt[q] - p))
            if np.linalg.norm(bt[j] - p) < 3.6:
                hyb[s] = j
        self.hybrid_template = [hyb[s] for s in sorted(hyb)]
        t_act = hyb[max(hyb)]
        upstream_higher = np.mean(self.hybrid_template) > t_act
        assert len(hyb) >= 6, "no RNA-DNA hybrid found"
        self.t_active = t_act
        mid = {s: 0.5 * (c1t[s] + c1n[j]) for s, j in pairs}
        down = [s for s, _ in pairs if (s < t_act) == upstream_higher]
        up = [s for s, _ in pairs if (s > t_act) == upstream_higher and s not in hyb.values()]

        def axis(res, outward):
            X = np.array([mid[s] for s in res])
            c = X.mean(0)
            u = np.linalg.svd(X - c)[2][0]
            if (mid[outward] - c) @ u < 0:
                u = -u
            end = c + ((mid[outward] - c) @ u + 0.5 * BP) * u     # half a base-pair step beyond the last pair
            return u, end
        far_down = min(down) if upstream_higher else max(down)
        far_up = max(up) if upstream_higher else min(up)
        self.u_down, self.end_down = axis(down, far_down)       # pointing downstream, away from the polymerase
        self.u_up, self.end_up = axis(up, far_up)               # pointing upstream, away from the polymerase
        self.bp_down, self.bp_up = len(down), len(up)
        self.dna_angle = float(np.degrees(np.arccos(np.clip(-self.u_down @ self.u_up, -1, 1))))  # 0 = straight DNA
        # base pairs between the active site and each end of the structure's DNA
        self.bp_ahead = abs(t_act - far_down) + 1
        self.bp_behind = abs(far_up - t_act) + 1

        # nascent-chain clouds of compute_kernel.py (9GFT ribosome-1 frame)
        kern = pickle.load(open(ROOT / "results" / "kernel.pkl", "rb"))
        self.n_grid = np.array(kern["n_grid"])
        self.mom = {int(n): (np.asarray(mu, float), np.asarray(S, float)) for n, (mu, S) in kern["moments"].items()}

    # ------------------------------------------------------------------ summary
    def summary(self):
        return dict(pdb=self.pdb, rmsd_superposition=self.rmsd_sup, r_struct=self.r_struct, nt_in_rnap=self.nt_in_rnap,
                    nt_psite_to_entry=self.nt_psite_to_entry, dna_angle=self.dna_angle, bp_down=self.bp_down, bp_up=self.bp_up,
                    bp_ahead=self.bp_ahead, bp_behind=self.bp_behind,
                    exit_to_rna_exit=float(np.linalg.norm(self.exit_coupled - self.rna_exit)),
                    exit_to_dna=float(min(np.linalg.norm(self.exit_coupled - self.end_up), np.linalg.norm(self.exit_coupled - self.end_down))))

    def free_rna_nt(self, r):
        """Free RNA between the polymerase exit and the ribosome for a P site r nt behind the 3' end."""
        return max(r - self.nt_in_rnap - self.nt_psite_to_entry, 1)

    # ------------------------------------------------------------------ sampling
    def tethered(self, r, n, rng, max_trials=4_000_000):
        """Placements (R, t) of a ribosome relative to its polymerase, tethered by the free RNA of a P site
        r nt behind the 3' end; random orientation, no clash with the polymerase."""
        contour = self.free_rna_nt(r) * pg.NT_LEN
        sig = np.sqrt(contour * pg.B_RNA / 3)
        Rs, ts, tried = [], [], 0
        while sum(len(x) for x in Rs) < n and tried < max_trials:
            m = 4000
            R = pg.random_rotations(m, rng)
            g = rng.normal(scale=sig, size=(m, 3))
            ok = np.linalg.norm(g, axis=1) <= contour
            R, g = R[ok], g[ok]
            t = self.rna_exit[None] + g - np.einsum("pij,j->pi", R, self.rib_entry)
            p = np.einsum("pij,mj->pmi", R, self.ribosome.pts) + t[:, None, :]
            free = (self.polymerase.grid.clearance(p) < CLASH).mean(1) <= MAX_CLASH
            Rs.append(R[free]); ts.append(t[free]); tried += m
        R, t = np.concatenate(Rs)[:n], np.concatenate(ts)[:n]
        return R, t, len(R) / max(tried, 1)

    def dna(self, d_bp, n, rng):
        """DNA from the upstream end of the polymerase ahead (at the origin of its own frame) to the
        downstream end of the polymerase behind, whose active sites are d_bp apart. Returns the
        placement (R, t) of the rear body, the DNA points (n, m, 3), and the number of segments."""
        free_bp = d_bp - self.bp_behind - self.bp_ahead
        if free_bp <= 0:
            raise ValueError("polymerases overlap")
        nseg = max(int(round(free_bp / SEG_BP)), 1)
        b = free_bp * BP / nseg
        kap = kappa_for(b)
        u = np.repeat(self.u_up[None], n, 0)
        pos = np.repeat(self.end_up[None], n, 0)
        pts = [pos.copy()]
        for _ in range(nseg):
            u = bend(u, kap, rng)
            mid = pos + 0.5 * b * u
            pos = pos + b * u
            pts += [mid, pos.copy()]
        u_in = bend(u, kap, rng)                         # direction of the DNA as it enters the rear polymerase
        R = align(-self.u_down, u_in)                    # rear body: its downstream axis points back along the DNA
        R = np.einsum("nij,njk->nik", axis_rotation(u_in, rng.random(n) * 2 * np.pi), R)
        t = pos - np.einsum("nij,j->ni", R, self.end_down)
        return R, t, np.stack(pts, 1), nseg


def gauss_c(mu_a, S_a, mu_b, S_b):
    """Overlap of Gaussian clouds (M) and the point of largest overlap; arrays over arrangements."""
    S = S_a + S_b
    Si = np.linalg.inv(S)
    dl = mu_b - mu_a
    q = np.einsum("pi,pij,pj->p", dl, Si, dl)
    c = np.exp(-0.5 * q) / np.sqrt((2 * np.pi) ** 3 * np.linalg.det(S)) / NA_A3
    m = mu_a + np.einsum("pij,pjk,pk->pi", S_a, Si, dl)
    return c, m


# ---------------------------------------------------------------------- the effective concentration
class Side:
    """One transcript: its body (expressome or polymerase) and the frame of the ribosome with the chain."""

    def __init__(self, G, r, pool=None):
        self.coupled = r <= COUPLED_NT
        self.body = G.expressome if self.coupled else G.polymerase
        self.pool = pool                                   # (Q, t) placements of a tethered ribosome

    def chain_frames(self, G, R_body, t_body, rng):
        """Rotation and translation taking the 9GFT ribosome-1 frame to the lab, for n bodies; and the
        placement of the tethered ribosome (or None)."""
        n = len(R_body)
        if self.coupled:
            Rot = np.einsum("nij,jk->nik", R_body, G.Rs)
            tr = np.einsum("nij,j->ni", R_body, G.ts) + t_body
            return Rot, tr, None
        k = rng.integers(0, len(self.pool[0]), n)
        Q, tq = self.pool[0][k], self.pool[1][k]
        Rot = np.einsum("nij,njk->nik", R_body, Q)
        tr = np.einsum("nij,nj->ni", R_body, tq) + t_body
        return Rot, tr, (Rot, tr)


def _clash_fraction(body, pts_local_other, R_other, t_other, R_body, t_body):
    """Fraction of the other body's backbone points that clash with `body`; both placed in the lab."""
    p = np.einsum("nij,mj->nmi", R_other, pts_local_other) + t_other[:, None, :]
    return (body.clearance_lab(p, R_body, t_body) < CLASH).mean(1)


def accept(G, sa, sb, RB, tB, dna_pts, ta, tb):
    """Steric test of n arrangements. ta, tb: tethered-ribosome placements (Rot, tr) or None."""
    n = len(RB)
    I = np.repeat(np.eye(3)[None], n, 0); z = np.zeros((n, 3))
    ok = _clash_fraction(sa.body, sb.body.pts, RB, tB, I, z) <= MAX_CLASH
    # DNA against both bodies (not the segment that leaves each polymerase)
    ok &= (sa.body.clearance_lab(dna_pts[:, 2:], I, z) >= DNA_CLEAR).all(1)
    ok &= (sb.body.clearance_lab(dna_pts[:, :-2], RB, tB) >= DNA_CLEAR).all(1)
    for tt, other_body, Ro, to in ((ta, sb.body, RB, tB), (tb, sa.body, I, z)):
        if tt is None:
            continue
        Rr, tr = tt
        ok &= _clash_fraction(other_body, G.ribosome.pts, Rr, tr, Ro, to) <= MAX_CLASH
        ok &= (G.ribosome.clearance_lab(dna_pts, Rr, tr) >= DNA_CLEAR).all(1)
    if ta is not None and tb is not None:
        ok &= _clash_fraction(G.ribosome, G.ribosome.pts, ta[0], ta[1], tb[0], tb[1]) <= MAX_CLASH
    return ok


def overlaps(G, n_grid, Ra, ta_, Rb, tb_, blockers):
    """Mean-field overlap (M) of the two N-terminal clouds for every pair of chain lengths.
    Ra, ta_: frames of the chain-carrying ribosome ahead; Rb, tb_: behind. blockers: list of (body, R, t)."""
    out = np.zeros((len(n_grid), len(n_grid), len(Ra)))
    for i, na in enumerate(n_grid):
        mu_a = np.einsum("nij,j->ni", Ra, G.mom[int(na)][0]) + ta_
        S_a = np.einsum("nij,jk,nlk->nil", Ra, G.mom[int(na)][1], Ra)
        for j, nb in enumerate(n_grid):
            mu_b = np.einsum("nij,j->ni", Rb, G.mom[int(nb)][0]) + tb_
            S_b = np.einsum("nij,jk,nlk->nil", Rb, G.mom[int(nb)][1], Rb)
            c, m = gauss_c(mu_a, S_a, mu_b, S_b)
            inside = np.zeros(len(c), bool)
            for body, R, t in blockers:
                inside |= body.clearance_lab(m[:, None, :], R, t)[:, 0] < pg.BEAD
            out[i, j] = np.where(inside, 0.0, c)
    return out


def trans_kernel(G, d_bp, r_a, r_b, n_samples, rng, pools, n_grid=None, d_cut=1000.0, far_check=0.05,
                 batch=10_000, chunk=500):
    """Mean effective concentration (M) between the chain ahead (P site r_a nt behind the RNA 3' end)
    and the chain behind (r_b), for active sites d_bp apart, over clash-free arrangements.
    Only arrangements whose tunnel exits are closer than d_cut can contribute; all of them are tested
    for clashes, and a random fraction `far_check` of the others to normalise."""
    n_grid = G.n_grid if n_grid is None else np.asarray(n_grid)
    sa, sb = Side(G, r_a, pools.get(r_a)), Side(G, r_b, pools.get(r_b))
    tot = np.zeros((len(n_grid), len(n_grid)))
    batches, acc_near, n_near, far_tested, far_acc, n_far = [], 0, 0, 0, 0, 0
    contrib_far = 0.0                     # summed c(100,100) from exits beyond 0.7 d_cut (cut-off check)
    exit_d = []
    i100 = int(np.argmin(np.abs(n_grid - 100)))
    done = 0
    while done < n_samples:
        m = min(batch, n_samples - done)
        RB, tB, pts, _ = G.dna(d_bp, m, rng)
        I = np.repeat(np.eye(3)[None], m, 0); z = np.zeros((m, 3))
        Ra, ta_, tta = sa.chain_frames(G, I, z, rng)
        Rb, tb_, ttb = sb.chain_frames(G, RB, tB, rng)
        ex_a = np.einsum("nij,j->ni", Ra, G.ds.exit1) + ta_
        ex_b = np.einsum("nij,j->ni", Rb, G.ds.exit1) + tb_
        dist = np.linalg.norm(ex_b - ex_a, axis=1)
        near = dist < d_cut
        far_idx = np.where(~near)[0]
        test_far = far_idx[rng.random(len(far_idx)) < far_check]
        idx = np.concatenate([np.where(near)[0], test_far])
        okall = np.zeros(m, bool)
        for s in range(0, len(idx), chunk):
            k = idx[s:s + chunk]
            tA = None if tta is None else (tta[0][k], tta[1][k])
            tBt = None if ttb is None else (ttb[0][k], ttb[1][k])
            okall[k] = accept(G, sa, sb, RB[k], tB[k], pts[k], tA, tBt)
        good = np.where(near & okall)[0]
        bsum = np.zeros_like(tot)
        for s in range(0, len(good), chunk):
            k = good[s:s + chunk]
            blockers = [(sa.body, I[k], z[k]), (sb.body, RB[k], tB[k])]
            if tta is not None:
                blockers.append((G.ribosome, tta[0][k], tta[1][k]))
            if ttb is not None:
                blockers.append((G.ribosome, ttb[0][k], ttb[1][k]))
            c = overlaps(G, n_grid, Ra[k], ta_[k], Rb[k], tb_[k], blockers)
            bsum += c.sum(2)
            contrib_far += c[i100, i100][dist[k] > 0.7 * d_cut].sum()
        tot += bsum
        acc_near += len(good); n_near += int(near.sum())
        far_tested += len(test_far); far_acc += int(okall[test_far].sum()); n_far += len(far_idx)
        far_rate = far_acc / far_tested if far_tested else 1.0
        batches.append((bsum, len(good) + len(far_idx) * far_rate))
        exit_d.append(dist[okall & near])
        done += m
    far_rate = far_acc / far_tested if far_tested else 1.0
    n_acc = acc_near + n_far * far_rate
    mean = tot / max(n_acc, 1e-300)
    bm = np.array([b[0][i100, i100] / max(b[1], 1e-300) for b in batches])
    return dict(table=mean, n_samples=n_samples, accepted=float(n_acc), acceptance=float(n_acc / n_samples),
                near=n_near / n_samples, near_acceptance=acc_near / max(n_near, 1), far_acceptance=far_rate,
                c100=float(mean[i100, i100]), c100_se=float(bm.std(ddof=1) / np.sqrt(len(bm))) if len(bm) > 1 else np.nan,
                cut_share=float(contrib_far / max(tot[i100, i100], 1e-300)),
                exit_distance=np.concatenate(exit_d) if exit_d else np.zeros(0))


def make_pools(G, r_values, n, seed=7):
    """Tethered-ribosome placements relative to the polymerase, for every RNA length beyond coupling."""
    out = {}
    for r in r_values:
        if r > COUPLED_NT:
            Q, t, acc = G.tethered(r, n, np.random.default_rng(seed + int(r)))
            out[r] = (Q, t)
    return out


# ---------------------------------------------------------------------- fast estimator (gene3d.c)
class _LiteGrid:
    def __init__(self, g):
        self.clear, self.origin, self.h = np.ascontiguousarray(g.clear, dtype=np.float32), g.origin.copy(), g.h


class _LiteBody:
    def __init__(self, b):
        self.grid, self.pts = _LiteGrid(b.grid), np.ascontiguousarray(b.pts, dtype=np.float64)


class Arrays:
    """What the C estimator needs from a Gene3D, without the atomic structures (small enough to send to
    worker processes)."""

    def __init__(self, G):
        self.pdb = G.pdb
        self.expressome, self.polymerase, self.ribosome = (_LiteBody(b) for b in (G.expressome, G.polymerase, G.ribosome))
        self.u_up, self.end_up, self.u_down, self.end_down = G.u_up, G.end_up, G.u_down, G.end_down
        self.exit1, self.Rs, self.ts = G.ds.exit1, G.Rs, G.ts
        self.n_grid, self.mom = G.n_grid, G.mom
        self.bp_behind, self.bp_ahead = G.bp_behind, G.bp_ahead


_CLIB = None


def _clib():
    global _CLIB
    if _CLIB is None:
        import ctypes
        import platform
        import subprocess
        import sys
        here = Path(__file__).resolve().parent
        so, src = here / "libgene3d.so", here / "gene3d.c"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            arch = ["-arch", platform.machine()] if sys.platform == "darwin" else []
            subprocess.run(["cc", "-O2", "-shared", "-fPIC", *arch, "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        D, F, I = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_int)
        body = [F, I, D, D, ctypes.c_int]
        lib.trans_kernel.argtypes = [D, D, *body, *body, *body, D, ctypes.c_int, D, ctypes.c_int, D, D, D, D, D]
        lib.trans_kernel.restype = ctypes.c_int
        _CLIB = lib
    return _CLIB


def _body_args(body):
    import ctypes
    g = body.grid
    c = np.ascontiguousarray(g.clear, dtype=np.float32)
    dims = np.array(c.shape, dtype=np.int32)
    o = np.array([*g.origin, g.h], dtype=np.float64)
    p = np.ascontiguousarray(body.pts, dtype=np.float64)
    keep = (c, dims, o, p)
    D, F, I = ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_float), ctypes.POINTER(ctypes.c_int)
    return keep, [c.ctypes.data_as(F), dims.ctypes.data_as(I), o.ctypes.data_as(D), p.ctypes.data_as(D), len(p)]


def trans_kernel_c(G, d_bp, r_a, r_b, n_samples, seed, pools, n_grid=None, d_cut=1000.0, n_batches=32, P=P_DNA):
    """Same estimator as trans_kernel, in C, with every arrangement tested for clashes."""
    import ctypes
    n_grid = G.n_grid if n_grid is None else np.asarray(n_grid)
    free_bp = d_bp - G.bp_behind - G.bp_ahead
    if free_bp <= 0:
        raise ValueError("polymerases overlap")
    nseg = max(int(round(free_bp / SEG_BP)), 1)
    b = free_bp * BP / nseg
    cA, cB = r_a <= COUPLED_NT, r_b <= COUPLED_NT
    i100 = int(np.argmin(np.abs(n_grid - 100)))
    par = np.array([d_bp, n_samples, seed, cA, cB, d_cut, nseg, b, kappa_for(b, P), CLASH, MAX_CLASH, DNA_CLEAR,
                    pg.BEAD, len(n_grid), i100, n_batches], dtype=np.float64)
    exit1 = G.exit1 if hasattr(G, "exit1") else G.ds.exit1
    geom = np.concatenate([G.u_up, G.end_up, G.u_down, G.end_down, exit1, G.Rs.ravel(), G.ts]).astype(np.float64)
    mom = np.array([np.concatenate([G.mom[int(n)][0], G.mom[int(n)][1].ravel()]) for n in n_grid], dtype=np.float64)
    pool = lambda r: (np.ascontiguousarray(np.concatenate([pools[r][0].reshape(-1, 9), pools[r][1]], 1), dtype=np.float64)
                      if r > COUPLED_NT else np.zeros((1, 12)))
    pa, pb = pool(r_a), pool(r_b)
    kE, aE = _body_args(G.expressome); kP, aP = _body_args(G.polymerase); kR, aR = _body_args(G.ribosome)
    sums = np.zeros(len(n_grid) ** 2); sums2 = np.zeros_like(sums); stats = np.zeros(8); batches = np.zeros(2 * n_batches)
    D = ctypes.POINTER(ctypes.c_double)
    rc = _clib().trans_kernel(par.ctypes.data_as(D), geom.ctypes.data_as(D), *aE, *aP, *aR,
                              pa.ctypes.data_as(D), len(pa), pb.ctypes.data_as(D), len(pb), mom.ctypes.data_as(D),
                              sums.ctypes.data_as(D), sums2.ctypes.data_as(D), stats.ctypes.data_as(D), batches.ctypes.data_as(D))
    if rc != 0:
        raise RuntimeError(f"trans_kernel failed ({rc})")
    acc = stats[0]
    table = sums.reshape(len(n_grid), len(n_grid)) / max(acc, 1.0)
    bm = batches[0::2] / np.maximum(batches[1::2], 1.0)
    k = len(n_grid)
    return dict(table=table, sums=sums.reshape(k, k), sums2=sums2.reshape(k, k),
                n_samples=int(n_samples), accepted=float(acc), acceptance=float(acc / n_samples),
                near=float(stats[1] / n_samples), near_accepted=float(stats[2]), c100=float(table[i100, i100]),
                c100_se=float(bm.std(ddof=1) / np.sqrt(n_batches)),
                cut_share=float(stats[3] / max(sums[i100 * len(n_grid) + i100], 1e-300)),
                rejected=dict(bodies=float(stats[4]), dna=float(stats[5]), ribosomes=float(stats[6])),
                mean_exit_distance=float(stats[7] / max(stats[2], 1.0)))
