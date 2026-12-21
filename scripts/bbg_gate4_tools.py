#!/usr/bin/env python3
"""Gate 4 tools (self-contained; needs numpy; run with python3 -I from the folder holding this file).
  kinship  SV-genotype KING-robust kinship for all animals vs the SNP-based KING table, by tier class
  po       opposite-homozygote spot check for one parent-offspring pair
Interpretable genotype = GT called and FT == PASS (same rule as Gate 2/3). Codes: 0 = 0/0, 1 = het, 2 = 1/1, -1 = not interpretable."""
import argparse, csv, json, os, re, sys
import numpy as np

NAME_RE = re.compile(r"^[A-Za-z0-9_]{1,64}$")


def safe_name(n):
    if not NAME_RE.match(n):
        raise SystemExit("unsafe animal name: %r" % n)
    return n


def load_gt(path):
    keys, codes = [], []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            keys.append(tuple(f[:4]))
            a = f[4].replace("|", "/").split("/")
            if len(a) == 2 and "." not in a and f[5] == "PASS" and set(a) <= {"0", "1"}:
                codes.append(int(a[0]) + int(a[1]))
            else:
                codes.append(-1)
    return keys, np.array(codes, dtype=np.int8)


def build_matrix(gt_dir, names):
    ref, rows = None, []
    for n in names:
        keys, codes = load_gt(os.path.join(gt_dir, safe_name(n) + ".gt.tsv"))
        if ref is None:
            ref = keys
        elif keys != ref:
            raise SystemExit("locus order/content differs between animals (%s); refusing to compare" % n)
        rows.append(codes)
    return ref, np.vstack(rows)


def king_robust(G):
    """KING-robust kinship (Manichaikul 2010): (N_AaAa - 2 N_AAaa) / (N_Aa(i) + N_Aa(j)), over loci interpretable in both."""
    V = (G >= 0).astype(np.float32); H = (G == 1).astype(np.float32)
    A0 = (G == 0).astype(np.float32); A2 = (G == 2).astype(np.float32)
    hh = H @ H.T; oh = A0 @ A2.T; oh = oh + oh.T
    hi = H @ V.T                                  # hets of i among loci where j is interpretable
    den = hi + hi.T
    with np.errstate(divide="ignore", invalid="ignore"):
        K = np.where(den > 0, (hh - 2 * oh) / den, np.nan)
    return K.astype(np.float64), (V @ V.T).astype(np.int64)


def opposite_hom(x, y):
    ok = (x >= 0) & (y >= 0)
    return int((((x == 0) & (y == 2)) | ((x == 2) & (y == 0)))[ok].sum()), int(ok.sum())


def read_king(path):
    out = {}
    with open(path) as fh:
        hdr = fh.readline().lstrip("#").split()
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.split()
            if f:
                out[frozenset((f[ix["IID1"]], f[ix["IID2"]]))] = (float(f[ix["KINSHIP"]]), float(f[ix["IBS0"]]))
    return out


def _cls(a, b):
    return "-".join(sorted((a, b), key=lambda t: (t != "deep", t)))


def _summ(v):
    v = np.array(v, dtype=float)
    return {"n": int(len(v)), "mean": float(np.nanmean(v)) if len(v) else None}


def compare(names, K, tier, king):
    idx = {n: i for i, n in enumerate(names)}
    rows, missing = [], 0
    for pair, (kk, ibs0) in king.items():
        a, b = sorted(pair)
        if a not in idx or b not in idx:
            missing += 1
            continue
        sv = float(K[idx[a], idx[b]])
        rows.append({"pair": "%s|%s" % (a, b), "class": _cls(tier[a], tier[b]), "snp_king": kk, "ibs0": ibs0, "sv_king": sv, "diff": sv - kk})
    summ = {"king_pairs_missing_animal": missing, "related": {}, "background": {}}
    for c in ["all"] + sorted({r["class"] for r in rows}):
        sel = [r for r in rows if c == "all" or r["class"] == c]
        d = [r["diff"] for r in sel]; s = [r["sv_king"] for r in sel]; k = [r["snp_king"] for r in sel]
        corr = float(np.corrcoef(s, k)[0, 1]) if len(sel) > 2 and np.std(s) > 0 and np.std(k) > 0 else None
        summ["related"][c] = {"n": len(sel), "mean_diff": float(np.mean(d)) if d else None, "pearson": corr}
    bg = {}
    related = {frozenset(r["pair"].split("|")) for r in rows}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            if frozenset((names[i], names[j])) in related or frozenset((names[i], names[j])) in king:
                continue
            if not np.isnan(K[i, j]):
                bg.setdefault(_cls(tier[names[i]], tier[names[j]]), []).append(K[i, j])
    summ["background"] = {c: _summ(v) for c, v in bg.items()}
    return rows, summ


def main(argv=None):
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("kinship"); k.add_argument("--gt-dir", required=True); k.add_argument("--table", required=True)
    k.add_argument("--king", required=True); k.add_argument("--out", required=True)
    p = sub.add_parser("po"); p.add_argument("--gt-dir", required=True); p.add_argument("--a", required=True); p.add_argument("--b", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "po":
        _, x = load_gt(os.path.join(a.gt_dir, safe_name(a.a) + ".gt.tsv")); _, y = load_gt(os.path.join(a.gt_dir, safe_name(a.b) + ".gt.tsv"))
        oh, n = opposite_hom(x, y)
        print("pair %s|%s interpretable_both %d opposite_hom %d rate %.5f" % (a.a, a.b, n, oh, oh / max(n, 1)))
        return 0
    tab = list(csv.DictReader(open(a.table), delimiter="\t"))
    tier = {r["animal"]: r["cohort"] for r in tab}
    names = [safe_name(n) for n in sorted(tier)]
    names = [n for n in names if os.path.exists(os.path.join(a.gt_dir, n + ".gt.tsv"))]
    if len(names) < 3:
        raise SystemExit("fewer than 3 genotyped animals found")
    _, G = build_matrix(a.gt_dir, names)
    K, N = king_robust(G)
    king = read_king(a.king)
    rows, summ = compare(names, K, tier, king)
    summ["animals"] = len(names)
    with open(a.out + "_pairs.tsv", "w") as fh:
        fh.write("pair\tclass\tsnp_king\tibs0\tsv_king\tdiff\n")
        for r in sorted(rows, key=lambda r: -r["snp_king"]):
            fh.write("%s\t%s\t%.4f\t%.5f\t%.4f\t%.4f\n" % (r["pair"], r["class"], r["snp_king"], r["ibs0"], r["sv_king"], r["diff"]))
    json.dump(summ, open(a.out + "_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
