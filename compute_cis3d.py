"""Effective concentration of the N-terminal end of a nascent chain at a binding site on the DNA of its own gene
(cis), against the distance between the polymerase and the site (Supplementary note 1 of paper/manuscript.md).
Chains of 160 exposed residues (and 100 and 250 at one distance); the ribosome is either coupled to the
polymerase (expressome of PDB 6ZTJ) or 360 nt behind it; the site is upstream or downstream of the polymerase.
Beyond 3.2 kb the values follow d^-3/2 (Gaussian DNA), as in the table of compute_gene3d.py.

Writes results/cis3d.pkl. About 40 minutes on one core. With the argument 6X7K, a check of the coupled cells with the
second expressome structure (results/cis3d_6X7K.pkl, about 10 minutes).

Written with Claude Sonnet 5.5, on the basis of ctd/gene3d.py (Claude Opus 5.5).
"""
from __future__ import annotations

import pickle
import time
from pathlib import Path

from ctd import cis3d
from ctd import gene3d as g3

OUT = Path(__file__).parent / "results"
D = [100, 200, 400, 800, 1600, 3200]
N_SAMPLES = 400_000
T0 = time.time()


def main(pdb="6ZTJ"):
    G = g3.Gene3D(pdb)
    pools = g3.make_pools(G, [360], 20_000)
    if pdb == "6ZTJ":
        jobs = [(d, r, dirn, 160) for r in (40, 360) for dirn in ("down", "up") for d in D] + [(800, 40, "down", n) for n in (100, 250)]
    else:
        jobs = [(d, 40, dirn, 160) for dirn in ("down", "up") for d in (200, 400, 800, 1600)]
    out_name = "cis3d.pkl" if pdb == "6ZTJ" else f"cis3d_{pdb}.pkl"
    res = {}
    for k, (d, r, dirn, n) in enumerate(jobs, 1):
        out = cis3d.cis_site(G, d, n, r, N_SAMPLES, seed=17 + k, direction=dirn, pool=pools)
        res[(d, r, dirn, n)] = out
        print(f"[{time.time() - T0:6.0f}s] {k:2d}/{len(jobs)} d {d:5d} bp, r {r:3d} nt, {dirn:4s}, n {n:3d}: c = {out['c'] * 1e9:8.2f} nM "
              f"(batch se {out['se_batches'] * 1e9:6.2f}), acceptance {out['acceptance']:.3f}", flush=True)
        pickle.dump(dict(cells=res, d_grid=D, n_samples=N_SAMPLES, pdb=pdb), open(OUT / out_name, "wb"))
    print("saved results/" + out_name)


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else "6ZTJ")
