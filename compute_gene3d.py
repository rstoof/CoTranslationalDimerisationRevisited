"""Effective concentration between nascent chains on two transcripts of one gene that are both still
attached to the DNA through their RNA polymerases (section 2.7, Methods 4.8): structure of a NusG-coupled
expressome (PDB 6ZTJ), worm-like DNA, ribosomes that are coupled or tethered by RNA (ctd/gene3d.py).
Checks: a second expressome structure (PDB 6X7K) for the coupled cells, and persistence lengths of 40
and 60 nm.

Writes data/trans_kernel_table.npz (used by the gene-locus simulation) and results/gene3d.pkl.
About 3 hours on 8 cores. Partial results are kept in results/gene3d_partial.pkl, so an interrupted run
continues where it stopped.
"""
from __future__ import annotations

import pickle
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from ctd import gene3d as g3

ROOT = Path(__file__).parent
OUT = ROOT / "results"
PARTIAL = OUT / "gene3d_partial.pkl"
D_GRID = np.array([36, 45, 60, 80, 110, 150, 200, 270, 360, 480, 640, 850, 1130, 1500, 2000, 2700])
R_GRID = np.array([40, 90, 180, 360, 720, 1440])   # nt between the RNA 3' end and the P site; 40 stands for coupled
P_MAIN = g3.P_DNA
CHUNK, MAX_CHUNKS, TARGET = 1_000_000, 4, 0.06    # stop when c(n, n) is known to 6% for every n in CHECK_N
CHECK_N = (100, 130, 160, 200, 250, 300, 400)
POOL = 20_000
WORKERS = 8
T0 = time.time()
_A, _POOLS = {}, {}


def log(*a):
    print(f"[{time.time() - T0:7.0f}s]", *a, flush=True)


def _init(arrays, pools):
    global _A, _POOLS
    _A, _POOLS = arrays, pools


def rse(s, s2, n):
    """Relative standard error of a mean from the sum and the sum of squares of n samples."""
    return np.sqrt(np.maximum(s2 - s * s / max(n, 1.0), 0.0)) / np.maximum(s, 1e-300)


def _cell(job):
    pdb, d, ra, rb, P = job
    A, pools = _A[pdb], _POOLS[pdb]
    ng = list(A.n_grid)
    idx = [ng.index(n) for n in CHECK_N]
    tot = None
    for c in range(MAX_CHUNKS):
        seed = 1_000_003 * (c + 1) + 7_919 * int(d) + 131 * int(ra) + 17 * int(rb) + int(P) + (0 if pdb == "6ZTJ" else 99_991)
        r = g3.trans_kernel_c(A, int(d), int(ra), int(rb), CHUNK, seed, pools, P=P)
        if tot is None:
            tot = dict(sums=r["sums"].copy(), sums2=r["sums2"].copy(), accepted=r["accepted"], n=r["n_samples"],
                       near=r["near"] * r["n_samples"], near_accepted=r["near_accepted"],
                       exit_sum=r["mean_exit_distance"] * r["near_accepted"], rejected=dict(r["rejected"]))
        else:
            for k in ("sums", "sums2"):
                tot[k] += r[k]
            tot["accepted"] += r["accepted"]; tot["n"] += r["n_samples"]
            tot["near"] += r["near"] * r["n_samples"]; tot["near_accepted"] += r["near_accepted"]
            tot["exit_sum"] += r["mean_exit_distance"] * r["near_accepted"]
            for k, v in r["rejected"].items():
                tot["rejected"][k] += v
        e = rse(tot["sums"], tot["sums2"], tot["accepted"])
        if max(e[i, i] for i in idx) < TARGET:
            break
    table = tot["sums"] / max(tot["accepted"], 1.0)
    return job, dict(table=table, rse=e, accepted=tot["accepted"], n=tot["n"], acceptance=tot["accepted"] / tot["n"],
                     near=tot["near"] / tot["n"], mean_exit_distance=tot["exit_sum"] / max(tot["near_accepted"], 1.0),
                     rejected={k: v / tot["n"] for k, v in tot["rejected"].items()}, chunks=c + 1)


def jobs():
    out = [("6ZTJ", int(d), int(a), int(b), P_MAIN) for d in D_GRID for a in R_GRID for b in R_GRID]
    out += [("6X7K", int(d), int(a), int(b), P_MAIN) for d in D_GRID for a in R_GRID for b in R_GRID
            if a <= g3.COUPLED_NT or b <= g3.COUPLED_NT]
    out += [("6ZTJ", int(d), a, b, P) for P in (400.0, 600.0) for d in D_GRID for a, b in ((40, 40), (360, 360))]
    cost = lambda j: (1 + 2 * (j[2] > g3.COUPLED_NT) + 2 * (j[3] > g3.COUPLED_NT)) * (4.0 if j[1] >= 850 else 1.5)
    return sorted(out, key=cost, reverse=True)


def main():
    t0 = time.time()
    G = {p: g3.Gene3D(p) for p in ("6ZTJ", "6X7K")}
    arrays = {p: g3.Arrays(G[p]) for p in G}
    pools = {p: g3.make_pools(G[p], [int(r) for r in R_GRID], POOL) for p in G}
    summary = {p: G[p].summary() for p in G}
    for p in G:
        log(p, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in summary[p].items()})
    del G
    log(f"structures and tether pools ready in {time.time() - t0:.0f}s")

    done = pickle.load(open(PARTIAL, "rb")) if PARTIAL.exists() else {}
    todo = [j for j in jobs() if j not in done]
    log(f"{len(done)} cells done before, {len(todo)} to compute")
    with ProcessPoolExecutor(max_workers=WORKERS, initializer=_init, initargs=(arrays, pools)) as ex:
        futs = [ex.submit(_cell, j) for j in todo]
        for k, f in enumerate(as_completed(futs), 1):
            job, res = f.result()
            done[job] = res
            ng = list(arrays[job[0]].n_grid)
            i, j = ng.index(100), ng.index(250)
            log(f"{k:4d}/{len(todo)} {job[0]} d {job[1]:5d} r {job[2]:4d}/{job[3]:4d} P {job[4]:.0f}: "
                f"c(100,100) {res['table'][i, i] * 1e9:8.2f} nM ({res['rse'][i, i] * 100:4.1f}%), "
                f"c(250,250) {res['table'][j, j] * 1e9:8.2f} nM; accept {res['acceptance']:.3f}; {res['chunks']} x 1e6")
            if k % 25 == 0 or k == len(todo):
                with open(PARTIAL, "wb") as fh:
                    pickle.dump(done, fh)

    ng = arrays["6ZTJ"].n_grid
    shape = (len(ng), len(ng), len(D_GRID), len(R_GRID), len(R_GRID))
    def table(pdb, P, fill=None):
        t = np.full(shape, np.nan)
        for a, d in enumerate(D_GRID):
            for b, ra in enumerate(R_GRID):
                for c, rb in enumerate(R_GRID):
                    key = (pdb, int(d), int(ra), int(rb), P)
                    if key in done:
                        t[:, :, a, b, c] = done[key]["table"]
                    elif fill is not None:
                        t[:, :, a, b, c] = fill[:, :, a, b, c]
        return t
    main_t = table("6ZTJ", P_MAIN)
    res = dict(summary=summary, n_grid=ng, d_grid=D_GRID, r_grid=R_GRID, coupled_nt=g3.COUPLED_NT, P=P_MAIN,
               cells=done, table=main_t, table_6X7K=table("6X7K", P_MAIN, fill=main_t),
               chunk=CHUNK, max_chunks=MAX_CHUNKS, target=TARGET, check_n=CHECK_N, pool=POOL,
               seg_bp=g3.SEG_BP, dna_clear=g3.DNA_CLEAR, clash=g3.CLASH, max_clash=g3.MAX_CLASH)
    with open(OUT / "gene3d.pkl", "wb") as fh:
        pickle.dump(res, fh)
    write_tables(res)
    log("saved results/gene3d.pkl")


def write_tables(res):
    """Tables for the gene-locus simulation: 6ZTJ (data/, used by default) and the 6X7K check (results/)."""
    kw = dict(n=np.asarray(res["n_grid"], float), d=np.asarray(res["d_grid"], float), r=np.asarray(res["r_grid"], float),
              coupled_nt=float(res["coupled_nt"]))
    np.savez(ROOT / "data" / "trans_kernel_table.npz", log10c=np.log10(np.maximum(res["table"], 1e-16)), **kw)
    np.savez(OUT / "trans_kernel_table_6X7K.npz", log10c=np.log10(np.maximum(res["table_6X7K"], 1e-16)), **kw)
    log("saved data/trans_kernel_table.npz and results/trans_kernel_table_6X7K.npz")


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["tables"]:          # rewrite the tables from results/gene3d.pkl
        write_tables(pickle.load(open(OUT / "gene3d.pkl", "rb")))
    else:
        main()
