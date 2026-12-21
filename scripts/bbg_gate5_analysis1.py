#!/usr/bin/env python3
"""Gate 5, analysis 1 (needs numpy; scipy optional; run with python3 -I from the folder holding this file).
For one analysis set (e.g. set B from bbg_gate5_sets.py) and a folder of <animal>.gt.tsv genotype files it writes:
  <out>_animals.tsv  per-animal call rate, heterozygous and hom-alt fractions, zone/tier/sex
  <out>_sfs.tsv      alt-allele-frequency spectrum (10 bins) for loci passing the filters, by SV type
  <out>_pca.tsv      first principal components (Patterson-standardised, mean-imputed)
  <out>_summary.json counts, zone summaries, OLS of heterozygous fraction on call rate + zone, PC checks against call rate/het/zone/tier
Interpretable genotype = GT called with alleles 0/1 and FT == PASS (same rule as Gate 2-4). Call rate is the depth proxy."""
import argparse, csv, json, os, re, sys
import numpy as np

NAME_RE = re.compile(r"^[A-Za-z0-9_]{1,64}$")


def safe_name(n):
    if not NAME_RE.match(n):
        raise SystemExit("unsafe animal name: %r" % n)
    return n


def sv_type(ref, alt):
    return "DEL" if len(ref) > len(alt) else "INS"


def load_gt(path):
    keys, codes = [], []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            keys.append(tuple(f[:4]))
            al = f[4].replace("|", "/").split("/")
            if len(al) == 2 and "." not in al and f[5] == "PASS" and set(al) <= {"0", "1"}:
                codes.append(int(al[0]) + int(al[1]))
            else:
                codes.append(-1)
    return keys, np.array(codes, dtype=np.int8)


def build_matrix(gt_dir, names):
    ref, rows = None, []
    for n in names:
        p = os.path.join(gt_dir, safe_name(n) + ".gt.tsv")
        if not os.path.isfile(p):
            raise SystemExit("missing genotype file for %s" % n)
        keys, codes = load_gt(p)
        if ref is None:
            ref = keys
        elif keys != ref:
            raise SystemExit("locus order/content differs between animals (%s); refusing to compare" % n)
        rows.append(codes)
    return ref, np.vstack(rows)


def locus_stats(G):
    V = G >= 0
    nv = V.sum(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.where(nv > 0, np.where(V, G, 0).sum(0) / (2.0 * nv), np.nan)
    return p, nv / float(G.shape[0])


def animal_metrics(G):
    V = G >= 0
    nv = V.sum(1).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        het = np.where(nv > 0, (G == 1).sum(1) / nv, np.nan)
        hom = np.where(nv > 0, (G == 2).sum(1) / nv, np.nan)
    return {"callrate": nv / G.shape[1], "het": het, "homalt": hom}


def filter_loci(G, min_callrate, min_maf):
    p, cr = locus_stats(G)
    with np.errstate(invalid="ignore"):
        maf = np.minimum(p, 1 - p)
        return (cr >= min_callrate) & (maf >= min_maf)


def pca(G, k):
    p, _ = locus_stats(G)
    ok = np.isfinite(p) & (p > 0) & (p < 1)
    X = G[:, ok].astype(np.float64); pp = p[ok]
    X[X < 0] = np.nan
    X = np.where(np.isnan(X), 2 * pp, X)                   # mean imputation -> zero after centring
    X = (X - 2 * pp) / np.sqrt(2 * pp * (1 - pp))
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    k = min(k, len(S))
    ev = (S ** 2) / (S ** 2).sum()
    return U[:, :k] * S[:k], ev[:k]


def pc_correlations(scores, covars):
    out = {}
    for name, v in covars.items():
        v = np.asarray(v, dtype=float)
        out[name] = [float(np.corrcoef(scores[:, j], v)[0, 1]) if np.std(v) > 0 and np.std(scores[:, j]) > 0 else 0.0 for j in range(scores.shape[1])]
    return out


def eta2(values, labels):
    values = np.asarray(values, dtype=float); labels = np.asarray(labels)
    tot = ((values - values.mean()) ** 2).sum()
    if tot == 0:
        return 0.0
    between = sum(((labels == l).sum()) * (values[labels == l].mean() - values.mean()) ** 2 for l in np.unique(labels))
    return float(between / tot)


def ols_zone(y, callrate, zone):
    y = np.asarray(y, dtype=float); cr = np.asarray(callrate, dtype=float); zone = np.asarray(zone)
    zs = sorted(set(zone.tolist())); ref = zs[0]
    cols = [np.ones(len(y)), cr] + [(zone == z).astype(float) for z in zs[1:]]
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    dof = max(len(y) - X.shape[1], 1)
    s2 = (res ** 2).sum() / dof
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    r2 = 1 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum() if ((y - y.mean()) ** 2).sum() > 0 else 0.0
    return {"reference_zone": ref, "n": int(len(y)), "r2": float(r2), "intercept": float(beta[0]),
            "callrate_slope": float(beta[1]), "callrate_slope_se": float(se[1]),
            "zone_effects": {z: {"coef": float(beta[2 + i]), "se": float(se[2 + i]), "t": float(beta[2 + i] / se[2 + i]) if se[2 + i] > 0 else 0.0} for i, z in enumerate(zs[1:])}}


def _write(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "w") as fh:
        fh.write(text)


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", required=True, help="TSV with animal, tier, zone, sex_final (e.g. setsFD_B.tsv)")
    ap.add_argument("--gt-dir", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--min-callrate", type=float, default=0.5, help="per-locus call rate across animals (default 0.5; 5x data are ~54%% interpretable)")
    ap.add_argument("--min-maf", type=float, default=0.05)
    ap.add_argument("--k", type=int, default=10)
    a = ap.parse_args(argv)
    if not (0 < a.min_callrate <= 1) or not (0 <= a.min_maf < 0.5) or not (1 <= a.k <= 50):
        raise SystemExit("bad numeric option")
    outs = {s: "%s_%s" % (a.out, s) for s in ("animals.tsv", "sfs.tsv", "pca.tsv", "summary.json")}
    for p in outs.values():
        if os.path.exists(p):
            raise SystemExit("refusing to overwrite %s" % p)
    with open(a.set) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    names = [safe_name(r["animal"]) for r in rows]
    if len(set(names)) != len(names):
        raise SystemExit("duplicate animal in set file")
    zone = np.array([r["zone"] for r in rows]); tier = np.array([r["tier"] for r in rows])
    keys, G = build_matrix(a.gt_dir, names)
    types = np.array([sv_type(k[2], k[3]) for k in keys])
    met = animal_metrics(G)
    keep = filter_loci(G, a.min_callrate, a.min_maf)
    p, cr = locus_stats(G)
    # SFS on kept loci
    edges = np.linspace(0, 1, 11)
    sfs_lines = ["type\tbin_lo\tbin_hi\tloci\n"]
    for t in ("DEL", "INS", "ALL"):
        sel = keep & ((types == t) if t != "ALL" else True)
        h, _ = np.histogram(p[sel], bins=edges)
        sfs_lines += ["%s\t%.1f\t%.1f\t%d\n" % (t, edges[i], edges[i + 1], h[i]) for i in range(10)]
    # PCA on kept loci
    k = min(a.k, len(names) - 1)
    sc, ev = pca(G[:, keep], k)
    pcs = {"callrate": met["callrate"], "het": met["het"]}
    corr = pc_correlations(sc[:, :5], pcs)
    eta = {"zone": [eta2(sc[:, j], zone) for j in range(min(5, sc.shape[1]))], "tier": [eta2(sc[:, j], tier) for j in range(min(5, sc.shape[1]))]}
    zsum = {z: {"n": int((zone == z).sum()), "mean_het": float(np.nanmean(met["het"][zone == z])), "mean_callrate": float(met["callrate"][zone == z].mean())} for z in sorted(set(zone.tolist()))}
    summ = {"n_animals": len(names), "n_loci_total": int(G.shape[1]), "n_loci_kept": int(keep.sum()), "min_callrate": a.min_callrate, "min_maf": a.min_maf,
            "type_counts_all_loci": {t: int((types == t).sum()) for t in ("DEL", "INS")},
            "type_counts_kept": {t: int(((types == t) & keep).sum()) for t in ("DEL", "INS")},
            "callrate_range": [float(met["callrate"].min()), float(met["callrate"].max())],
            "het_mean": float(np.nanmean(met["het"])), "zone_summary": zsum,
            "zone_ols": ols_zone(met["het"], met["callrate"], zone),
            "pca_explained_variance": [float(x) for x in ev[:5]], "pc_correlations": corr, "pc_eta2": eta,
            "note": "Alt-allele frequencies and heterozygous fractions are depth-dependent at 5x (heterozygotes are under-called); compare animals at matched depth only."}
    try:
        from scipy import stats
        grp = [met["het"][zone == z] for z in sorted(set(zone.tolist())) if (zone == z).sum() > 1]
        if len(grp) > 1:
            h, pv = stats.kruskal(*grp); summ["zone_kruskal_het"] = {"H": float(h), "p": float(pv)}
    except Exception:
        pass
    _write(outs["animals.tsv"], "animal\tzone\ttier\tsex_final\tcallrate\thet\thomalt\n" + "".join(
        "%s\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\n" % (r["animal"], r["zone"], r["tier"], r["sex_final"], met["callrate"][i], met["het"][i], met["homalt"][i]) for i, r in enumerate(rows)))
    _write(outs["sfs.tsv"], "".join(sfs_lines))
    _write(outs["pca.tsv"], "animal\tzone\ttier\t" + "\t".join("PC%d" % (j + 1) for j in range(sc.shape[1])) + "\n" + "".join(
        "%s\t%s\t%s\t%s\n" % (r["animal"], r["zone"], r["tier"], "\t".join("%.4f" % x for x in sc[i])) for i, r in enumerate(rows)))
    _write(outs["summary.json"], json.dumps(summ, indent=1))
    print(json.dumps({k: summ[k] for k in ("n_animals", "n_loci_total", "n_loci_kept", "type_counts_kept", "callrate_range", "het_mean", "zone_summary", "zone_ols", "pca_explained_variance", "pc_correlations", "pc_eta2")}, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
