"""Does the position of its DNA-binding domain predict how close the gene of an E. coli transcription factor
lies to the factor's binding sites?

If a transcription factor can bind DNA while it is still being translated, the polysome of its own gene is
tethered to the operator, which would favour placing the gene near the operator, and more so when the
DNA-binding domain leaves the ribosome early (a long window between the emergence of the domain and the
release of the chain, as for the interface in the competence-window model). A factor whose domain is at the
C-terminus has no such window. This script tests that prediction on RegulonDB and UniProt data. The
confounders (families, gene regulation by neighbours, co-transfer of regulons) are discussed in
Supplementary note 1 of paper/manuscript.md.

Data: python3 fetch_data.py tf   (RegulonDB 14.5.1 tables, not redistributed; UniProt, CC BY 4.0; PaxDb 5.0 abundances, not redistributed)
Writes results/tf_genome.pkl (aggregate results) and results/tf_genome_table.pkl (per-TF table, not tracked by git,
because it is derived from RegulonDB).

Written with Claude Sonnet 5.5.
"""
from __future__ import annotations

import pickle
import re
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).parent
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results"
G = 4_641_652                      # E. coli K-12 MG1655 (NC_000913.3)
V, TUNNEL = 15.0, 30               # residues per second; residues inside the tunnel
XS = (1_000, 3_000, 10_000, 30_000)
PROTEINS_PER_CELL = 3.0e6          # 2-4 million proteins per fL (Milo 2013); an E. coli cell is about 1 fL
LOW_COPIES = 35                    # copies per cell: 58 nM, the cis effective concentration at about 0.8 kb (compute_cis3d.py)
DBD_NOTE = re.compile(r"HTH|H-T-H|OmpR/PhoB|DNA-bind|Fis-type", re.I)
NOT_DBD = re.compile(r"Response regulatory|Sigma-54|PAS|GAF|Cupin|SIS|IclR-ED|effector|ligand", re.I)
FEATURE = re.compile(r'(DNA_BIND|DOMAIN)\s+[<>?]*(\d+)(?:\.\.[<>?]*(\d+))?;\s*(?:/note="([^"]*)")?')


def read_table(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path, encoding="utf-8") if not l.startswith("#") and l.strip()]
    head = [h.split(")", 1)[1] if ")" in h else h for h in rows[0]]
    return head, rows[1:]


def load(conf=None):
    """conf: keep only regulatory interactions of these RegulonDB confidence levels (e.g. 'CS'); None keeps all."""
    for f in ("regulondb/TFSet.txt", "regulondb/RISet.txt", "regulondb/GeneProductSet.txt", "regulondb/TUSet.txt",
              "uniprot/ecoli_k12_reviewed.tsv"):
        if not (RAW / f).exists():
            raise SystemExit(f"missing data/raw/{f}: run  python3 fetch_data.py tf")
    h, g = read_table(RAW / "regulondb" / "GeneProductSet.txt")
    gi = {k: i for i, k in enumerate(h)}
    genes = {r[gi["bnumber"]]: (int(r[gi["leftEndPos"]]), int(r[gi["rightEndPos"]]), r[gi["geneName"]])
             for r in g if r[gi["leftEndPos"]].isdigit()}
    h, tu = read_table(RAW / "regulondb" / "TUSet.txt")
    ti = {k: i for i, k in enumerate(h)}
    tu_genes = {r[ti["id"]]: set(x for x in r[ti["tuGenes"]].split(";") if x) for r in tu}
    h, ri = read_table(RAW / "regulondb" / "RISet.txt")
    ii = {k: i for i, k in enumerate(h)}
    sites = {}
    for r in ri:
        if not r[ii["type"]].startswith("TF-") or not (r[ii["tfrsLeft"]] and r[ii["tfrsRight"]]):
            continue
        if conf and r[ii["confidenceLevel"]] not in conf:
            continue
        target = r[ii["targetTuOrGene"]]
        tid, _, tname = target.partition(":")
        tgenes = tu_genes.get(tid, {tname}) if tid.startswith("RDBECOLITUC") else {tname}
        sites.setdefault(r[ii["regulatorId"]], set()).add((int(r[ii["tfrsLeft"]]), int(r[ii["tfrsRight"]]), tid, frozenset(tgenes)))
    # UniProt: length and DNA-binding region
    uni = {}
    for r in (l.rstrip("\n").split("\t") for l in open(RAW / "uniprot" / "ecoli_k12_reviewed.tsv", encoding="utf-8")):
        for b in re.findall(r"\bb\d{4}\b", r[2] if len(r) > 2 else ""):
            uni[b] = r
    h, tf = read_table(RAW / "regulondb" / "TFSet.txt")
    fi = {k: i for i, k in enumerate(h)}
    tfs = []
    for r in tf:
        b = r[fi["geneBnumberCodingForTF"]].strip()
        if not re.fullmatch(r"b\d{4}", b) or b not in genes or b not in uni:
            continue
        u = uni[b]
        L = int(u[3])
        feats = [(m.group(1), int(m.group(2)), int(m.group(3) or m.group(2)), m.group(4) or "")
                 for m in FEATURE.finditer(" ".join(u[4:8]))]
        dbd = [f for f in feats if f[0] == "DNA_BIND" or (f[0] == "DOMAIN" and DBD_NOTE.search(f[3]) and not NOT_DBD.search(f[3]))]
        fam = next((re.sub(r"\s*\d*$", "", f[3]) for f in dbd if f[0] == "DOMAIN"), "H-T-H motif only" if dbd else "none")
        a, c = genes[b][0], genes[b][1]
        tfs.append(dict(id=r[fi["id"]], name=r[fi["name"]], gene=r[fi["geneCodingForTF"]], bnumber=b, left=a, right=c, L=L,
                        dbd_start=min(f[1] for f in dbd) if dbd else None, dbd_end=max(f[2] for f in dbd) if dbd else None,
                        family=fam, sites=sorted(sites.get(r[fi["id"]], []))))
    return tfs, genes


def circ(x, y):
    d = abs(x - y) % G
    return min(d, G - d)


def gene_site_distance(a, b, c):
    """Distance (bp) from the gene [a, b] to a site at c on the circular genome; 0 if the site lies inside the gene."""
    if a <= c <= b:
        return 0
    return min(circ(a, c), circ(b, c))


def null_probability(a, b, centres, X):
    """Probability that a gene of this length, placed uniformly on the circle, lies within X of at least one site."""
    n = b - a
    iv = []
    for c in centres:
        lo = (c - b - X) % G
        hi = lo + n + 2 * X
        if hi > G:
            iv += [(lo, G), (0, hi - G)]
        else:
            iv.append((lo, hi))
    iv.sort()
    tot, cur_lo, cur_hi = 0, iv[0][0], iv[0][1]
    for lo, hi in iv[1:]:
        if lo > cur_hi:
            tot += cur_hi - cur_lo
            cur_lo, cur_hi = lo, hi
        else:
            cur_hi = max(cur_hi, hi)
    return min((tot + cur_hi - cur_lo) / G, 1.0)


def poisson_binomial_sf(k, p):
    """P(sum of independent Bernoulli(p_i) >= k), exact."""
    pmf = np.array([1.0])
    for q in p:
        pmf = np.convolve(pmf, [1 - q, q])
    return float(pmf[k:].sum())


def strata(n):
    return 0 if n == 1 else 1 if n == 2 else 2 if n <= 5 else 3 if n <= 10 else 4


def group_test(rows, flag, X, n_perm=20000, seed=1):
    """Excess proximity (observed minus expected fraction within X) in group A (flag True) against group B,
    with a permutation test in which the group labels are shuffled within strata of the number of target operons."""
    rng = np.random.default_rng(seed)
    I = np.array([r["d_min"] <= X for r in rows], float)
    P = np.array([r["p_null"][X] for r in rows])
    f = np.array([flag(r) for r in rows])
    s = np.array([strata(r["n_targets"]) for r in rows])
    def stat(lab):
        return (I[lab] - P[lab]).mean() - (I[~lab] - P[~lab]).mean()
    obs = stat(f)
    cnt = 0
    for _ in range(n_perm):
        lab = f.copy()
        for k in np.unique(s):
            ix = np.where(s == k)[0]
            lab[ix] = rng.permutation(lab[ix])
        cnt += stat(lab) >= obs
    return dict(n_a=int(f.sum()), n_b=int((~f).sum()), obs_a=float(I[f].mean()), exp_a=float(P[f].mean()),
                obs_b=float(I[~f].mean()), exp_b=float(P[~f].mean()), diff=float(obs), p=float((cnt + 1) / (n_perm + 1)))


def main(conf=None):
    tfs, genes = load(conf)
    pool = np.array([[v[0], v[1]] for v in genes.values()])
    rows = []
    for t in tfs:
        own = {t["gene"], t["name"]}
        auto = [s for s in t["sites"] if own & set(s[3])]
        other = [s for s in t["sites"] if not (own & set(s[3]))]
        t["n_auto"], t["n_sites_all"] = len(auto), len(t["sites"])
        t["n_sites"], t["n_targets"] = len(other), len({s[2] for s in other})
        t["has_dbd"] = t["dbd_end"] is not None
        t["window_s"] = max(0.0, (t["L"] - TUNNEL - t["dbd_end"]) / V) if t["has_dbd"] else None
        t["f_dbd_end"] = t["dbd_end"] / t["L"] if t["has_dbd"] else None
        for tag, ss in (("", other), ("_all", t["sites"])):
            if ss:
                cs = [(s[0] + s[1]) / 2 for s in ss]
                t["d_min" + tag] = min(gene_site_distance(t["left"], t["right"], c) for c in cs)
        if other:
            t["p_null"] = {X: null_probability(t["left"], t["right"], [(s[0] + s[1]) / 2 for s in other], X) for X in XS}
            # second null: the position of a random gene of the genome instead of a uniform position
            cs = np.array([(s[0] + s[1]) / 2 for s in other])
            dd = np.array([min(gene_site_distance(int(a), int(b), c) for c in cs) for a, b in pool])
            t["p_pool"] = {X: float((dd <= X).mean()) for X in XS}
            rows.append(t)
    res = dict(n_tf_single=len(tfs), n_with_sites=len(rows), n_with_dbd=sum(r["has_dbd"] for r in rows),
               n_auto=sum(1 for t in tfs if t["n_auto"] > 0), genome=G)
    print(f"{len(tfs)} single-gene TFs; {len(rows)} with binding sites other than their own promoter; "
          f"{res['n_with_dbd']} of those with an annotated DNA-binding region; {res['n_auto']} regulate themselves")

    # 1. Are TF genes close to their sites at all?
    res["overall"] = {}
    for label, sel in (("all TFs", lambda r: True), ("<= 10 target operons", lambda r: r["n_targets"] <= 10),
                       ("<= 3 target operons", lambda r: r["n_targets"] <= 3), ("1 target operon", lambda r: r["n_targets"] == 1)):
        sub = [r for r in rows if sel(r)]
        for X in XS:
            O = sum(r["d_min"] <= X for r in sub)
            E = sum(r["p_null"][X] for r in sub)
            Ep = sum(r["p_pool"][X] for r in sub)
            pv = poisson_binomial_sf(O, [r["p_null"][X] for r in sub])
            res["overall"][(label, X)] = dict(n=len(sub), observed=O, expected=E, expected_pool=Ep, p=pv)
            print(f"  {label:22s} n={len(sub):3d} within {X / 1000:4.0f} kb: observed {O:3d}, expected {E:6.2f} (gene pool {Ep:6.2f}), "
                  f"ratio {O / max(E, 1e-9):5.1f}, p = {pv:.1e}")

    # distances of the nearest site, TFs with at most three target operons
    sub = [r for r in rows if r["n_targets"] <= 3]
    dmin = np.array([r["d_min"] for r in sub], float)
    edges = [(0, 0, "site inside the gene"), (1, 200, "1-200 bp"), (201, 1000, "0.2-1 kb"), (1001, 3000, "1-3 kb"),
             (3001, 10000, "3-10 kb"), (10001, 30000, "10-30 kb"), (30001, G, "more than 30 kb")]
    res["bins"] = {lab: int(((dmin >= lo) & (dmin <= hi)).sum()) for lo, hi, lab in edges}
    res["bins_n"] = len(sub)
    print("\n  nearest site, TFs with <= 3 target operons (n = %d):" % len(sub), {k: v for k, v in res["bins"].items()})

    # 2. Does the exposure window of the DNA-binding domain matter?
    print("\nDNA-binding domain: window after its emergence = (L - 30 - end)/15 s")
    d = [r for r in rows if r["has_dbd"]]
    W = np.array([r["window_s"] for r in d])
    print("  TFs:", len(d), "| window quartiles (s):", np.round(np.percentile(W, [25, 50, 75]), 1), "| window 0:", int((W == 0).sum()))
    res["groups"] = {}
    defs = {"window >= 8 s vs < 3 s": (lambda r: r["window_s"] >= 8.0, lambda r: r["window_s"] < 3.0),
            "domain in first 40% vs last half": (lambda r: r["f_dbd_end"] <= 0.4, lambda r: r["dbd_start"] / r["L"] >= 0.5)}
    for tfsel_label, tsel in (("<= 10 target operons", lambda r: r["n_targets"] <= 10), ("<= 3 target operons", lambda r: r["n_targets"] <= 3),
                              ("all TFs", lambda r: True)):
        sub = [r for r in d if tsel(r)]
        for gl, (fa, fb) in defs.items():
            ss = [r for r in sub if fa(r) or fb(r)]
            for X in XS:
                out = group_test(ss, fa, X)
                res["groups"][(tfsel_label, gl, X)] = out
                print(f"  {tfsel_label:21s} | {gl:32s} | within {X / 1000:3.0f} kb: A n={out['n_a']:3d} obs {out['obs_a']:.2f} exp {out['exp_a']:.3f}; "
                      f"B n={out['n_b']:3d} obs {out['obs_b']:.2f} exp {out['exp_b']:.3f}; excess diff {out['diff']:+.2f}, p = {out['p']:.3f}")
    # 3. continuous: closeness against window, controlling for the number of sites (Spearman on residual ranks)
    res["spearman"] = {}
    for label, tsel in (("<= 10 target operons", lambda r: r["n_targets"] <= 10), ("all TFs", lambda r: True)):
        sub = [r for r in d if tsel(r)]
        w = np.array([r["window_s"] for r in sub]); ld = np.log10([r["d_min"] + 500 for r in sub]); ns = np.log10([r["n_sites"] for r in sub])
        rw, rd, rn = (stats.rankdata(x) for x in (w, ld, ns))
        def resid(y):
            A = np.vstack([rn, np.ones_like(rn)]).T
            return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
        rho, p = stats.spearmanr(w, ld)
        prho, pp = stats.pearsonr(resid(rw), resid(rd))
        res["spearman"][label] = dict(n=len(sub), rho=float(rho), p=float(p), partial_rho=float(prho), partial_p=float(pp))
        print(f"  {label:21s} n={len(sub)}: Spearman(window, log10 d_min) = {rho:+.2f} (p = {p:.3f}); controlling for the number of sites {prho:+.2f} (p = {pp:.3f})")
    # 4. autoregulation: the own promoter is a site in cis within about a kilobase of the polymerase
    allt = [t for t in tfs if t["has_dbd"]]
    for t in allt:
        t["auto"] = t["n_auto"] > 0
    print("\nAutoregulation (binding site in the TF's own transcription unit), all TFs with an annotated DNA-binding region:", len(allt),
          "| autoregulated:", sum(t["auto"] for t in allt))
    res["auto"] = {}
    rng = np.random.default_rng(3)
    for gl, fa, fb in (("window >= 8 s vs < 3 s", lambda r: r["window_s"] >= 8.0, lambda r: r["window_s"] < 3.0),
                       ("domain in first 40% vs last half", lambda r: r["f_dbd_end"] <= 0.4, lambda r: r["dbd_start"] / r["L"] >= 0.5)):
        ss = [t for t in allt if fa(t) or fb(t)]
        f = np.array([bool(fa(t)) for t in ss]); y = np.array([t["auto"] for t in ss], float)
        s = np.array([strata(max(t["n_sites_all"], 1)) for t in ss])
        obs = y[f].mean() - y[~f].mean(); cnt = 0
        for _ in range(20000):
            lab = f.copy()
            for k in np.unique(s):
                ix = np.where(s == k)[0]
                lab[ix] = rng.permutation(lab[ix])
            cnt += (y[lab].mean() - y[~lab].mean()) >= obs
        odds, pf = stats.fisher_exact([[int(y[f].sum()), int((~(y[f] > 0)).sum())], [int(y[~f].sum()), int((y[~f] == 0).sum())]])
        res["auto"][gl] = dict(n_a=int(f.sum()), n_b=int((~f).sum()), frac_a=float(y[f].mean()), frac_b=float(y[~f].mean()), diff=float(obs),
                               p_strat=float((cnt + 1) / 20001), p_fisher=float(pf), odds=float(odds))
        print(f"  {gl:32s} A n={int(f.sum()):3d} autoregulated {y[f].mean():.2f}; B n={int((~f).sum()):3d} {y[~f].mean():.2f}; "
              f"difference {obs:+.2f}, stratified permutation p = {(cnt + 1) / 20001:.3f}, Fisher p = {pf:.3f}")
    wa = np.array([t["window_s"] for t in allt]); ya = np.array([t["auto"] for t in allt], float)
    rho, pr = stats.spearmanr(wa, ya)
    res["auto"]["spearman"] = dict(rho=float(rho), p=float(pr), n=len(allt))
    print(f"  Spearman(window, autoregulated) = {rho:+.2f} (p = {pr:.3f}, n = {len(allt)})")
    # 6. copy numbers (PaxDb 5.0, integrated whole-organism data set; about 3e6 proteins per cell, Milo 2013).
    # Exploratory: the split by copy number was not planned before the tests above. Kolesov et al. (2007) predict that
    # colocalisation matters most for TFs with few copies; a cis effect of tens of nM is also relevant for those only.
    pax = RAW / "paxdb" / "511145-WHOLE_ORGANISM-integrated.txt"
    if pax.exists():
        ppm = {}
        for line in open(pax):
            if not line.startswith("#") and line.strip():
                k, v = line.split()
                ppm[k.split(".")[1]] = float(v)
        for r in rows:
            r["copies"] = ppm[r["bnumber"]] * PROTEINS_PER_CELL / 1e6 if r["bnumber"] in ppm else None
        have = [r for r in rows if r["copies"] is not None]
        cp = np.array([r["copies"] for r in have])
        res["copies"] = dict(n=len(have), quartiles=np.percentile(cp, [10, 25, 50, 75, 90]).tolist(),
                             below={thr: float((cp < thr).mean()) for thr in (10, 35, 100, 300)}, low=LOW_COPIES, spearman={}, window={})
        print(f"\nCopy numbers (PaxDb, {PROTEINS_PER_CELL:.0e} proteins per cell): {len(have)} of {len(rows)} TFs with sites; median {np.median(cp):.0f}; "
              f"fewer than {LOW_COPIES} copies: {100 * (cp < LOW_COPIES).mean():.0f}%")
        for label, tsel in (("<= 3 target operons", lambda r: r["n_targets"] <= 3), ("<= 10 target operons", lambda r: r["n_targets"] <= 10), ("all TFs", lambda r: True)):
            sub = [r for r in have if tsel(r)]
            c = np.array([r["copies"] for r in sub]); dd = np.array([r["d_min"] for r in sub], float)
            rho, pv = stats.spearmanr(c, np.log10(dd + 500))
            lo = c < LOW_COPIES
            res["copies"]["spearman"][label] = dict(n=len(sub), rho=float(rho), p=float(pv), n_low=int(lo.sum()), f10_low=float((dd[lo] <= 1e4).mean()),
                                                    f10_high=float((dd[~lo] <= 1e4).mean()))
            print(f"  {label:21s} n={len(sub):3d}: Spearman(copies, log distance) = {rho:+.2f} (p = {pv:.3f}); within 10 kb: "
                  f"{(dd[lo] <= 1e4).mean():.2f} with fewer than {LOW_COPIES} copies (n={lo.sum()}), {(dd[~lo] <= 1e4).mean():.2f} with more (n={(~lo).sum()})")
        early = lambda r: r["window_s"] >= 8.0
        late = lambda r: r["window_s"] < 3.0
        dd_ = [r for r in have if r["has_dbd"]]
        for cl, csel in (("low copy", lambda r: r["copies"] < LOW_COPIES), ("high copy", lambda r: r["copies"] >= LOW_COPIES)):
            for tl, tsel in (("<= 10 target operons", lambda r: r["n_targets"] <= 10), ("all TFs", lambda r: True)):
                ss = [r for r in dd_ if csel(r) and tsel(r) and (early(r) or late(r))]
                line = f"  {cl:9s} {tl:21s}"
                for X in XS[:3]:
                    o = group_test(ss, early, X, n_perm=5000)
                    res["copies"]["window"][(cl, tl, X)] = o
                    line += f" | {X // 1000:2d} kb: early n={o['n_a']:2d} {o['obs_a']:.2f}, late n={o['n_b']:2d} {o['obs_b']:.2f} (p={o['p']:.2f})"
                print(line)
        print("  (p-values are for the early group being closer than the late group; exploratory, not corrected for the many splits)")
    # 5. by family
    fam = {}
    for r in d:
        fam.setdefault(r["family"], []).append(r)
    res["families"] = {}
    print("\n  family                       n   median window (s)   within 10 kb: observed/expected   (TFs with <= 10 target operons)")
    for k, v in sorted(fam.items(), key=lambda kv: -len(kv[1])):
        vv = [r for r in v if r["n_targets"] <= 10]
        if len(vv) < 5:
            continue
        o = sum(r["d_min"] <= 10_000 for r in vv); e = sum(r["p_null"][10_000] for r in vv)
        res["families"][k] = dict(n=len(vv), median_window=float(np.median([r["window_s"] for r in vv])), obs10=o, exp10=e)
        print(f"  {k[:26]:26s} {len(vv):4d}   {np.median([r['window_s'] for r in vv]):8.1f}            {o:3d} / {e:5.2f}")
    OUT.mkdir(exist_ok=True)
    tag = "_" + conf if conf else ""
    pickle.dump(res, open(OUT / f"tf_genome{tag}.pkl", "wb"))
    pickle.dump(rows, open(OUT / f"tf_genome_table{tag}.pkl", "wb"))
    print(f"\nsaved results/tf_genome{tag}.pkl")


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else None)     # e.g.  python3 compute_tf_genome.py CS   (confirmed and strong evidence only)
