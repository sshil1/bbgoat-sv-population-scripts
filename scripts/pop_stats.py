#!/usr/bin/env python3
"""Small-cohort stats from a PLINK2 --export A .raw file; no allele-frequency reference needed.
PCA (standardised genotypes, complete-case SNPs), KING-robust kinship, per-sample het rate."""
import argparse, os, re, sys
import numpy as np

SAFE = re.compile(r"^[A-Za-z0-9_.-]{1,80}$")

def load_raw(path):
    if not os.path.isfile(path) or os.path.islink(path):
        sys.exit("ERROR: --raw must be a regular file")
    names, rows = [], []
    with open(path) as f:
        header = f.readline().split()
        if header[:6] != ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"]:
            sys.exit("ERROR: not a PLINK --export A file")
        for line in f:
            t = line.split()
            if len(t) != len(header):
                sys.exit("ERROR: ragged row")
            if not SAFE.match(t[1]):
                sys.exit("ERROR: unsafe sample name %r" % t[1])
            names.append(t[1])
            rows.append([np.nan if x == "NA" else float(x) for x in t[6:]])
    G = np.array(rows)
    if len(set(names)) != len(names):
        sys.exit("ERROR: duplicate sample names")
    if not np.isin(G[~np.isnan(G)], [0.0, 1.0, 2.0]).all():
        sys.exit("ERROR: genotypes are not 0/1/2")
    return names, G

def king_robust(G):
    out = []
    n = G.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            ok = ~np.isnan(G[i]) & ~np.isnan(G[j])
            a, b = G[i][ok], G[j][ok]
            hi, hj = a == 1, b == 1
            n_hh = int(np.sum(hi & hj))
            n_opp = int(np.sum(((a == 0) & (b == 2)) | ((a == 2) & (b == 0))))
            den = int(hi.sum() + hj.sum())
            phi = (n_hh - 2 * n_opp) / den if den else float("nan")
            out.append((i, j, phi, n_opp / max(int(ok.sum()), 1), int(ok.sum())))
    return out

def pca(G, k=10):
    X = G[:, ~np.isnan(G).any(axis=0)]
    p = X.mean(axis=0) / 2
    keep = (p > 0) & (p < 1)
    X, p = X[:, keep], p[keep]
    Z = (X - 2 * p) / np.sqrt(2 * p * (1 - p))
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    k = min(k, len(S))
    return (U * S)[:, :k], (S ** 2 / np.sum(S ** 2))[:k], int(keep.sum())

def het_rate(G):
    called = (~np.isnan(G)).sum(axis=1)
    return (G == 1).sum(axis=1) / called, called

def selftest():
    rng = np.random.default_rng(1)
    m = 3000
    p = rng.uniform(0.1, 0.9, m)
    d = rng.uniform(-0.25, 0.25, m)
    pa, pb = np.clip(p + d, 0.02, 0.98), np.clip(p - d, 0.02, 0.98)
    a1 = rng.binomial(2, pa).astype(float)
    G = np.vstack([a1, a1.copy(), rng.binomial(2, pa), rng.binomial(2, pb),
                   rng.binomial(2, pb), rng.binomial(2, pb)]).astype(float)
    G[3, :50] = np.nan
    k = {(i, j): phi for i, j, phi, _, _ in king_robust(G)}
    assert abs(k[(0, 1)] - 0.5) < 1e-9, "identical pair must have kinship 0.5, got %s" % k[(0, 1)]
    assert abs(k[(4, 5)]) < 0.1, "unrelated same-group pair should be ~0, got %s" % k[(4, 5)]
    sc, ev, nsnp = pca(G)
    s = sc[:, 0]
    assert (s[:3].max() < s[3:].min()) or (s[:3].min() > s[3:].max()), "PC1 must separate the two groups"
    assert nsnp <= m - 50, "SNPs with missing calls must be excluded from PCA"
    h, c = het_rate(np.array([[1, 1, 0, 2], [0, 0, 2, np.nan]], dtype=float))
    assert abs(h[0] - 0.5) < 1e-9 and c[1] == 3 and h[1] == 0.0
    print("SELFTEST OK")

def write_new(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o640)
    with os.fdopen(fd, "w") as f:
        f.write(text)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--raw")
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.raw and a.out):
        sys.exit("ERROR: need --raw and --out")
    if not re.match(r"^[A-Za-z0-9_./-]{1,200}$", a.out):
        sys.exit("ERROR: unsafe --out prefix")
    names, G = load_raw(a.raw)
    sc, ev, nsnp = pca(G)
    h, c = het_rate(G)
    kin = king_robust(G)
    print("CHECK samples: %d  SNPs: %d  complete-case SNPs used for PCA: %d" % (len(names), G.shape[1], nsnp))
    pcs = "\t".join("PC%d" % (i + 1) for i in range(sc.shape[1]))
    t = "sample\t%s\n" % pcs + "".join("%s\t%s\n" % (n, "\t".join("%.4f" % x for x in sc[i])) for i, n in enumerate(names))
    write_new(a.out + ".pca.tsv", t)
    write_new(a.out + ".pcvar.tsv", "PC\tvariance_fraction\n" + "".join("PC%d\t%.4f\n" % (i + 1, v) for i, v in enumerate(ev)))
    write_new(a.out + ".het.tsv", "sample\thet_rate\tn_called\n" + "".join("%s\t%.4f\t%d\n" % (n, h[i], c[i]) for i, n in enumerate(names)))
    kin.sort(key=lambda r: -r[2])
    write_new(a.out + ".king.tsv", "id1\tid2\tkinship\tibs0\tn_sites\n" + "".join("%s\t%s\t%.4f\t%.4f\t%d\n" % (names[i], names[j], p_, z, n) for i, j, p_, z, n in kin))
    print("PC variance (first 4):", " ".join("%.3f" % v for v in ev[:4]))
    print("sample\tPC1\tPC2\tPC3\thet_rate")
    for i, n in enumerate(names):
        print("%s\t%.3f\t%.3f\t%.3f\t%.4f" % (n, sc[i, 0], sc[i, 1], sc[i, 2], h[i]))
    print("top kinship pairs:")
    for i, j, p_, z, n in kin[:12]:
        print("  %s %s kinship=%.3f ibs0=%.4f" % (names[i], names[j], p_, z))

if __name__ == "__main__":
    main()
