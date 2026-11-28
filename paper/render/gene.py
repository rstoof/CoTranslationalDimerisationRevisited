"""Render two transcribing complexes on one gene with their nascent chains (Figure 7A): two copies of the
NusG-coupled expressome (PDB 6ZTJ) whose polymerases are 200 bp apart on a worm-like DNA. Of 40,000
sampled, clash-free arrangements, the one shown has the largest overlap of the two N-terminal clouds
(160 exposed residues each) among those whose tunnel exits are 15-25 nm apart, a typical distance for
the arrangements that carry the effective concentration. The chains are drawn as smoothed random paths
from the tunnel exits to the point of largest overlap: an illustration, not a sample of chain shapes.

    python3 paper/render/gene.py      # paper/figures/render_gene.png (+ .json); needs Chrome and internet
"""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np

from render import ROOT, run_page, stop, wait_for     # importing render also puts the repository on sys.path

from ctd import gene3d as g3            # noqa: E402
from ctd import pairgeom as pg          # noqa: E402
from ctd.structure import chain_table, read_cif  # noqa: E402

D_BP, N_RES, SEED, N_SAMPLE = 200, 160, 21, 40_000
EXIT_RANGE = (150.0, 250.0)     # A; the arrangement shown has its tunnel exits this far apart
COLORS = [dict(rrna="#2a78d6", rprot="#9ec5f4", rnap="#7d7d7d", nusg="#d9a21b", dna="#333333", mrna="#0b0b0b"),
          dict(rrna="#eb6834", rprot="#f6b08c", rnap="#7d7d7d", nusg="#d9a21b", dna="#333333", mrna="#0b0b0b")]
CHAIN, IFACE, DNA = ["#0d366b", "#8a3008"], "#5a45d6", "#333333"
W, H = 1500, 1000


def groups(pdb="6ZTJ"):
    """Chains of the structure by kind, under both naming conventions of the mmCIF file."""
    tb, at = read_cif(ROOT / "data" / "pdb" / f"{pdb}.cif.gz")
    g = {k: dict(auth=[], label=[]) for k in ("rrna", "rprot", "rnap", "nusg", "dna", "mrna")}
    for c in chain_table(tb, at):
        d = c["desc"].lower()
        k = ("rnap" if "polymerase" in d else "nusg" if ("nusg" in d or "antitermination" in d) else "dna" if "dna" in d
             else "mrna" if d.startswith("mrna") else "rrna" if ("rrna" in d or "ribosomal rna" in d or "trna" in d) else "rprot")
        g[k]["auth"].append(str(c["auth"])); g[k]["label"].append(str(c["asym"]))
    return g


def pick(G):
    """The clash-free arrangement with the largest overlap of two chains of N_RES exposed residues."""
    rng = np.random.default_rng(SEED)
    RB, tB, pts, nseg = G.dna(D_BP, N_SAMPLE, rng)
    side = g3.Side(G, 40)
    ok = np.zeros(len(RB), bool)
    for s in range(0, len(RB), 500):
        k = slice(s, s + 500)
        ok[k] = g3.accept(G, side, side, RB[k], tB[k], pts[k], None, None)
    n = len(RB)
    I, z = np.repeat(np.eye(3)[None], n, 0), np.zeros((n, 3))
    Ra, ta = np.repeat(G.Rs[None], n, 0), np.repeat(G.ts[None], n, 0)
    Rb, tb = np.einsum("nij,jk->nik", RB, G.Rs), np.einsum("nij,j->ni", RB, G.ts) + tB
    mu, S = G.mom[N_RES]
    c, m = g3.gauss_c(np.einsum("nij,j->ni", Ra, mu) + ta, np.einsum("nij,jk,nlk->nil", Ra, S, Ra),
                      np.einsum("nij,j->ni", Rb, mu) + tb, np.einsum("nij,jk,nlk->nil", Rb, S, Rb))
    inside = (G.expressome.clearance_lab(m[:, None], I, z)[:, 0] < pg.BEAD) | (G.expressome.clearance_lab(m[:, None], RB, tB)[:, 0] < pg.BEAD)
    c = np.where(ok & ~inside, c, 0.0)
    dist = np.linalg.norm((np.einsum("nij,j->ni", Rb, G.ds.exit1) + tb) - (np.einsum("nij,j->ni", Ra, G.ds.exit1) + ta), axis=1)
    show = np.where((dist >= EXIT_RANGE[0]) & (dist <= EXIT_RANGE[1]), c, 0.0)   # a typical contributing distance
    i = int(np.argmax(show))
    w = c / c.sum()
    return dict(RB=RB[i], tB=tB[i], dna=pts[i], m=m[i], c=float(c[i]), mean_c=float(c[ok].mean()), accepted=int(ok.sum()),
                Rb=Rb[i], tb=tb[i], weighted_exit_quartiles=np.interp([0.25, 0.5, 0.75], np.cumsum(w[np.argsort(dist)]), np.sort(dist)).tolist())


def chain_path(G, R, t, target, bodies, rng, tries=400):
    """Smoothed random path of N_RES/4 beads from the tunnel exit of the ribosome placed at (R, t) to
    `target`, the one that keeps farthest from the bodies."""
    nb = N_RES // 4
    ex, u = R @ G.ds.exit1 + t, R @ G.ds.u1
    start = ex + 15.2 * u
    best, best_clear = None, -1.0
    for _ in range(tries):
        walk = np.vstack([np.zeros(3), np.cumsum(rng.normal(size=(nb - 1, 3)) * 15.2 / np.sqrt(3), 0)])
        s = np.linspace(0, 1, nb)[:, None]
        path = start + walk - s * walk[-1] + s * (target - start)
        for _ in range(3):
            path[1:-1] = 0.25 * path[:-2] + 0.5 * path[1:-1] + 0.25 * path[2:]
        path = np.vstack([ex, path])
        clear = min(float(b.clearance_lab(path[None], Rb[None], tb[None]).min()) for b, Rb, tb in bodies)
        if clear > best_clear:
            best, best_clear = path, clear
        if clear >= 7.0:
            break
    return best, best_clear


def extend(start, u, n, rng, bodies, skip=2):
    """A short worm-like continuation of the DNA beyond a polymerase (half-segment steps), grown step by
    step clear of the bodies (as in the sampling, the first steps out of the polymerase are not tested)."""
    step = 0.5 * g3.SEG_BP * g3.BP
    kap, out, d = g3.kappa_for(step), [start], u.copy()
    for k in range(n):
        for _ in range(500):
            dn = g3.bend(d[None], kap, rng)[0]
            p = out[-1] + step * dn
            if k < skip or min(float(b.clearance_lab(p[None, None], R[None], t[None])[0, 0]) for b, R, t in bodies) >= g3.DNA_CLEAR + 4:
                break
        d = dn
        out.append(p)
    return np.array(out)


def main():
    G = g3.Gene3D("6ZTJ")
    P = pick(G)
    RB, tB = P["RB"], P["tB"]
    rng = np.random.default_rng(SEED + 1)
    bodies = [(G.expressome, np.eye(3), np.zeros(3)), (G.expressome, RB, tB)]
    off = np.cross(G.Rs @ G.ds.u1, P["Rb"] @ G.ds.u1); off = 5.0 * off / max(np.linalg.norm(off), 1e-9)
    pa, ca = chain_path(G, G.Rs, G.ts, P["m"] - off, bodies, rng)
    pb, cb = chain_path(G, P["Rb"], P["tb"], P["m"] + off, bodies, rng)
    down = extend(G.end_down, G.u_down, 16, rng, bodies)
    up_b = extend(RB @ G.end_up + tB, RB @ G.u_up, 16, rng, bodies)
    dna = np.vstack([down[::-1], P["dna"], up_b[1:]])
    tubes = [dict(xyz=dna.tolist(), colors=[DNA] * len(dna), radii=[10.0] * len(dna))]
    for path, col in ((pa, CHAIN[0]), (pb, CHAIN[1])):
        cols = [col] * len(path)
        for k in range(len(path) - 25, len(path)):          # the N-terminal 100 residues: the interface
            cols[k] = IFACE
        tubes.append(dict(xyz=path.tolist(), colors=cols, radii=[4.5] * len(path)))
    # camera: transcript ahead (A) on the right, as the leading ribosome in Figure 2A (the viewer maps e1 to
    # the left and looks along +e3); the vertical axis follows the spread of everything else (the DNA
    # beyond the polymerases weighted so that it lies in the picture); the meeting point towards the viewer
    bodyA = G.expressome.pts[::4]
    bodyB = bodyA @ RB.T + tB
    allp = np.vstack([bodyA, bodyB, dna, pa, pb])
    c0 = allp.mean(0)
    e1 = bodyB.mean(0) - bodyA.mean(0); e1 /= np.linalg.norm(e1)
    q = np.vstack([allp, np.repeat(down, 20, 0), np.repeat(up_b, 20, 0)]) - c0
    q -= np.outer(q @ e1, e1)
    e2 = np.linalg.svd(q, full_matrices=False)[2][0]
    e2 -= (e2 @ e1) * e1; e2 /= np.linalg.norm(e2)
    e3 = np.cross(e1, e2)
    if (P["m"] - c0) @ e3 > 0:
        e2, e3 = -e2, -e3
    x, y = (allp - c0) @ e1, (allp - c0) @ e2
    centre = c0 + 0.5 * (x.max() + x.min()) * e1 + 0.5 * (y.max() + y.min()) * e2
    view_h = 1.06 * max(y.max() - y.min(), (x.max() - x.min()) * H / W)
    rnap_c = G.polymerase.pts.mean(0)
    rib_c = G.Rs @ G.ds.centre[1] + G.ts
    marks = dict(rnapA=rnap_c, ribA=rib_c, rnapB=RB @ rnap_c + tB, ribB=RB @ rib_c + tB, meet=P["m"],
                 dna_mid=P["dna"][len(P["dna"]) // 2], exitA=G.Rs @ G.ds.exit1 + G.ts, exitB=P["Rb"] @ G.ds.exit1 + P["tb"],
                 down_end=down[-1], up_end=up_b[-1])
    pose = np.concatenate([RB.ravel(), tB]).tolist()
    scene = dict(structure="6ZTJ.cif.gz", groups=groups(), width=W, height=H, factor=1, view_height=view_h,
                 e1=e1.tolist(), e2=e2.tolist(), e3=e3.tolist(), centre=centre.tolist(), settle=3500,
                 copies=[dict(pose=None, colors=COLORS[0]), dict(pose=pose, colors=COLORS[1])],
                 tubes=tubes, points=[np.asarray(v).tolist() for v in marks.values()])
    out = ROOT / "paper" / "figures" / "render_gene.png"
    with tempfile.TemporaryDirectory(prefix="ctd-gene-") as tmp:
        work = Path(tmp)
        (work / "gene_scene.json").write_text(json.dumps(scene))
        procs = run_page(work, "gene.html", "gene", scene)
        try:
            wait_for(work, "gene", 300)
            out.write_bytes((work / "gene_image.png").read_bytes())
            res = json.loads((work / "gene_points.json").read_text())
        finally:
            stop(procs)
    Wc, Hc = res["canvas"]
    proj = {k: [p[0] / Wc, p[1] / Hc] for k, p in zip(marks, res["points"])}
    meta = dict(points=proj, view_height_A=view_h, aspect=Wc / Hc, d_bp=D_BP, n_res=N_RES, seed=SEED, n_sample=N_SAMPLE,
                accepted=P["accepted"], c_shown_M=P["c"], c_mean_M=P["mean_c"], chain_clearance_A=[ca, cb],
                exit_distance_A=float(np.linalg.norm(marks["exitB"] - marks["exitA"])), exit_range_A=EXIT_RANGE,
                c_weighted_exit_distance_quartiles_A=P["weighted_exit_quartiles"])
    out.with_suffix(".json").write_text(json.dumps(meta, indent=1))
    print("wrote", out, json.dumps({k: v for k, v in meta.items() if k != "points"}))


if __name__ == "__main__":
    main()
