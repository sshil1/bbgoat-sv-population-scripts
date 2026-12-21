#!/usr/bin/env python3
"""Population-structure figure for the Sundarbani SET-II cohort (4 panels).
A/B PCA (PC1-PC2, PC1-PC3), C KING-robust kinship heatmap, D F_ROH per animal.
Inputs are the TSVs written by pop_stats.py and run_roh.sh. Never overwrites outputs."""
import argparse, csv, os, re, sys, tempfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

SAFE = re.compile(r"^[A-Za-z0-9_.-]{1,80}$")
OUT_OK = re.compile(r"^[A-Za-z0-9_./-]{1,200}$")

# mitogenome haplogroups from the SUN mitogenome phylogeny (Tpm-3 not typed)
HAPLO = {"Jg_3": "I1", "Jm_6": "I1", "Mm_2": "I1", "Spm_2": "I1",
         "Prb_1": "I2", "Tg_1": "I2", "Sm_2": "I2", "Sm_3": "I2",
         "Ph_2": "T2", "Bm_3": "Q", "Tpm3": "not typed"}
# Okabe-Ito (colour-blind safe)
COLOR = {"I1": "#0072B2", "I2": "#E69F00", "T2": "#009E73", "Q": "#CC79A7", "not typed": "#7f7f7f"}
MARK = {"I1": "o", "I2": "s", "T2": "^", "Q": "D", "not typed": "P"}
ORDER = ["Sm_2", "Sm_3", "Prb_1", "Tg_1", "Jg_3", "Jm_6", "Mm_2", "Spm_2", "Ph_2", "Bm_3", "Tpm3"]


def disp(n):
    return n.replace("Tpm3", "Tpm-3")


def read_table(path, need):
    if not os.path.isfile(path) or os.path.islink(path):
        sys.exit("ERROR: %s must be a regular file" % path)
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows:
        sys.exit("ERROR: %s is empty" % path)
    for c in need:
        if c not in rows[0]:
            sys.exit("ERROR: %s lacks column %s" % (path, c))
    return rows


def check_names(label, names):
    for n in names:
        if not SAFE.match(n):
            sys.exit("ERROR: unsafe sample name in %s: %r" % (label, n))
        if n not in HAPLO:
            sys.exit("ERROR: sample %s in %s has no haplogroup entry" % (n, label))
    if len(set(names)) != len(names):
        sys.exit("ERROR: duplicate sample in %s" % label)


def label_groups(xs, ys, names, frac=0.12):
    """Group points closer than frac of the axis range, so labels do not overlap."""
    n = len(names)
    rx = (max(xs) - min(xs)) or 1.0
    ry = (max(ys) - min(ys)) or 1.0
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if abs(xs[i] - xs[j]) / rx < frac and abs(ys[i] - ys[j]) / ry < frac:
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def pca_panel(ax, scores, names, kx, ky, var, tag):
    xs = [scores[n][kx] for n in names]
    ys = [scores[n][ky] for n in names]
    for n, x, y in zip(names, xs, ys):
        h = HAPLO[n]
        ax.scatter(x, y, s=34, c=COLOR[h], marker=MARK[h], edgecolor="black", linewidth=0.5, zorder=3)
    padx = 0.12 * ((max(xs) - min(xs)) or 1)
    pady = 0.12 * ((max(ys) - min(ys)) or 1)
    ax.set_xlim(min(xs) - padx, max(xs) + padx)
    ax.set_ylim(min(ys) - pady, max(ys) + pady)
    cx = (min(xs) + max(xs)) / 2
    for g in label_groups(xs, ys, names):
        gx = float(np.mean([xs[i] for i in g]))
        gy = float(np.mean([ys[i] for i in g]))
        lab = ", ".join(disp(names[i]) for i in sorted(g, key=lambda i: names[i]))
        if len(g) > 3:
            parts = lab.split(", ")
            lab = ", ".join(parts[:3]) + ",\n" + ", ".join(parts[3:])
        right = gx < cx
        ax.annotate(lab, (gx, gy), xytext=(7 if right else -7, 7), textcoords="offset points",
                    ha="left" if right else "right", va="bottom", fontsize=6)
    ax.set_xlabel("PC%d (%.1f%%)" % (kx + 1, 100 * var[kx]))
    ax.set_ylabel("PC%d (%.1f%%)" % (ky + 1, 100 * var[ky]))
    ax.text(-0.17, 1.04, tag, transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.grid(color="#dddddd", linewidth=0.4, zorder=0)


def build(pca_rows, var_rows, king_rows, roh_rows, prefix):
    if not OUT_OK.match(prefix) or ".." in prefix.split("/"):
        sys.exit("ERROR: unsafe --out-prefix")
    d = os.path.dirname(prefix) or "."
    if not os.path.isdir(d):
        sys.exit("ERROR: output directory %s does not exist" % d)
    outs = [prefix + ".pdf", prefix + ".png"]
    for p in outs:
        if os.path.lexists(p):
            sys.exit("ERROR: %s exists, not overwriting" % p)

    names = [r["sample"] for r in pca_rows]
    check_names("pca", names)
    if sorted(names) != sorted(ORDER):
        sys.exit("ERROR: expected the 11 cohort samples, got %s" % sorted(names))
    scores = {r["sample"]: [float(r["PC%d" % k]) for k in (1, 2, 3)] for r in pca_rows}
    var = [float(r["variance_fraction"]) for r in sorted(var_rows, key=lambda r: int(r["PC"][2:]))]
    roh = {}
    for r in roh_rows:
        if r["sample"] not in HAPLO:
            sys.exit("ERROR: unknown sample %r in roh table" % r["sample"])
        roh[r["sample"]] = float(r["F_ROH"])
    if sorted(roh) != sorted(ORDER):
        sys.exit("ERROR: roh table must have all 11 samples")
    K = np.full((11, 11), np.nan)
    idx = {n: i for i, n in enumerate(ORDER)}
    for r in king_rows:
        a, b = r["id1"], r["id2"]
        if a not in idx or b not in idx:
            sys.exit("ERROR: unknown sample in king table: %s %s" % (a, b))
        K[idx[a], idx[b]] = K[idx[b], idx[a]] = float(r["kinship"])
    off = ~np.eye(11, dtype=bool)
    if np.isnan(K[off]).any():
        sys.exit("ERROR: king table is missing pairs")

    plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(7.2, 6.9))
    gs = fig.add_gridspec(2, 2, left=0.09, right=0.97, top=0.97, bottom=0.12, wspace=0.34, hspace=0.34)
    axA, axB, axC, axD = (fig.add_subplot(gs[i, j]) for i in (0, 1) for j in (0, 1))
    pca_panel(axA, scores, names, 0, 1, var, "A")
    pca_panel(axB, scores, names, 0, 2, var, "B")

    # C: kinship heatmap
    cm = plt.get_cmap("Blues").copy()
    cm.set_bad("#eeeeee")
    Km = np.ma.masked_invalid(np.where(np.eye(11, dtype=bool), np.nan, K))
    im = axC.imshow(Km, cmap=cm, vmin=0, vmax=0.5)
    axC.set_xticks(range(11))
    axC.set_yticks(range(11))
    axC.set_xticklabels([disp(n) for n in ORDER], rotation=90)
    axC.set_yticklabels([disp(n) for n in ORDER])
    for i in range(11):
        for j in range(11):
            if i != j and K[i, j] >= 0.1:
                axC.text(j, i, "%.2f" % K[i, j], ha="center", va="center", fontsize=6,
                         color="white" if K[i, j] > 0.25 else "black")
    cb = fig.colorbar(im, ax=axC, fraction=0.046, pad=0.03)
    cb.set_label("KING-robust kinship", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    axC.text(-0.2, 1.04, "C", transform=axC.transAxes, fontsize=10, fontweight="bold")

    # D: F_ROH dot plot (log axis)
    order = sorted(ORDER, key=lambda n: roh[n])
    for y, n in enumerate(order):
        h = HAPLO[n]
        axD.plot([0.001, roh[n]], [y, y], color="#cccccc", linewidth=0.8, zorder=1)
        axD.scatter(roh[n], y, s=34, c=COLOR[h], marker=MARK[h], edgecolor="black", linewidth=0.5, zorder=3)
        axD.text(roh[n] * 1.25, y, "%.3f" % roh[n], va="center", fontsize=6)
    axD.set_yticks(range(11))
    axD.set_yticklabels([disp(n) for n in order])
    axD.set_xscale("log")
    axD.set_xlim(0.001, 1.2)
    axD.set_xlabel("F$_{\\mathrm{ROH}}$ (ROH \u2265 1 Mb / autosomal length)")
    axD.grid(axis="x", color="#dddddd", linewidth=0.4, zorder=0)
    axD.text(-0.30, 1.04, "D", transform=axD.transAxes, fontsize=10, fontweight="bold")

    handles = [Line2D([0], [0], marker=MARK[h], color="none", markerfacecolor=COLOR[h], markeredgecolor="black",
                      markersize=6, label=h) for h in ("I1", "I2", "T2", "Q", "not typed")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=7,
               title="Mitogenome haplogroup", title_fontsize=7, bbox_to_anchor=(0.5, 0.0))
    for p in outs:
        fmt = p.rsplit(".", 1)[1]
        fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o640)
        with os.fdopen(fd, "wb") as f:
            fig.savefig(f, format=fmt, dpi=300)
    plt.close(fig)
    return outs


def synthetic(dirpath):
    rng = np.random.default_rng(3)
    def w(name, header, rows):
        p = os.path.join(dirpath, name)
        with open(p, "w") as f:
            f.write("\t".join(header) + "\n")
            for r in rows:
                f.write("\t".join(str(x) for x in r) + "\n")
        return p
    pca = [[n] + list(rng.normal(0, 50, 10)) for n in ORDER]
    pcav = [["PC%d" % (i + 1), 0.1] for i in range(10)]
    king = [[a, b, 0.26 if {a, b} == {"Sm_2", "Sm_3"} else 0.01, 0.06, 1000]
            for i, a in enumerate(ORDER) for b in ORDER[i + 1:]]
    roh = [[n, 3, 10.0, 0.004, 0, 1.0, 98.0] for n in ORDER]
    return (w("pca.tsv", ["sample"] + ["PC%d" % i for i in range(1, 11)], pca),
            w("pcv.tsv", ["PC", "variance_fraction"], pcav),
            w("king.tsv", ["id1", "id2", "kinship", "ibs0", "n_sites"], king),
            w("roh.tsv", ["sample", "n_roh_ge1Mb", "total_Mb", "F_ROH", "n_ge5Mb", "longest_Mb", "mean_quality"], roh))


def run(pca, pcvar, king, roh, prefix):
    return build(read_table(pca, ["sample", "PC1", "PC2", "PC3"]),
                 read_table(pcvar, ["PC", "variance_fraction"]),
                 read_table(king, ["id1", "id2", "kinship"]),
                 read_table(roh, ["sample", "F_ROH"]), prefix)


def selftest():
    def expect_exit(fn):
        try:
            fn()
        except SystemExit as e:
            assert str(e.code).startswith("ERROR"), e.code
            return
        raise AssertionError("expected a refusal")
    with tempfile.TemporaryDirectory() as d:
        pca, pcv, king, roh = synthetic(d)
        pre = os.path.join(d, "fig")
        outs = run(pca, pcv, king, roh, pre)
        assert all(os.path.getsize(p) > 5000 for p in outs), "figure files too small"
        expect_exit(lambda: run(pca, pcv, king, roh, pre))                 # no overwrite
        expect_exit(lambda: run(pca, pcv, king, roh, d + "/../x"))        # path traversal
        expect_exit(lambda: run(pca, pcv, king, roh, d + "/a b"))         # unsafe characters
        expect_exit(lambda: run(pca, pcv, king, roh, d + "/nodir/fig"))   # missing directory
        bad = os.path.join(d, "bad.tsv")
        with open(bad, "w") as f:
            f.write("sample\tPC1\tPC2\tPC3\nEvil;rm\t1\t2\t3\n")
        expect_exit(lambda: run(bad, pcv, king, roh, d + "/f2"))          # unsafe sample name
        link = os.path.join(d, "link.tsv")
        os.symlink(pca, link)
        expect_exit(lambda: run(link, pcv, king, roh, d + "/f3"))         # symlink input
    print("SELFTEST OK")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    for k in ("pca", "pcvar", "king", "roh", "out-prefix"):
        ap.add_argument("--" + k)
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not all([a.pca, a.pcvar, a.king, a.roh, a.out_prefix]):
        sys.exit("ERROR: need --pca --pcvar --king --roh --out-prefix")
    for p in run(a.pca, a.pcvar, a.king, a.roh, a.out_prefix):
        print("WROTE", p)


if __name__ == "__main__":
    main()
