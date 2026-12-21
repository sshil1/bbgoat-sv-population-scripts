#!/usr/bin/env python3
"""Aggregate per-animal Paragraph genotypes over the frozen pilot loci and apply the PRE-SET go rule.
usage: SCRIPT PILOT_TSV HELDOUT_TXT GT_DIR OUT_DIR   (GT_DIR/<animal>.gt.tsv = CHROM POS REF ALT GT FT)
Rules fixed before any genotype existed (report section G): interpretable = called GT with FT==PASS;
stratum GO if >=50% of its non-anchor loci are interpretable in >=18/22 animals AND <10% of loci are excess-het
(>95% heterozygous among >=10 interpretable animals); stratum DROP if <20%; otherwise REVIEW. No threshold tuning."""
import csv, os, sys
from collections import defaultdict

MIN_ANIMALS, MIN_LOCUS_FRAC, DROP_FRAC, HET_FRAC_FLAG, HET_MIN_N, EXCESS_HET_STRATUM = 18, 0.5, 0.2, 0.95, 10, 0.10


def is_interp(gt, ft):
    return not gt.startswith(".") and ft == "PASS"


def is_het(gt):
    a = gt.replace("|", "/").split("/")
    return len(set(a)) > 1


def locus_table(pilot_rows, calls, heldout):
    """calls: {animal: {key: (gt, ft)}}. Returns list of per-locus dicts."""
    out = []
    animals = sorted(calls)
    for r in pilot_rows:
        n = nt = nh = het = 0
        for a in animals:
            gt_ft = calls[a].get(r["key"])
            if gt_ft and is_interp(*gt_ft):
                n += 1
                nt += a not in heldout
                nh += a in heldout
                het += is_het(gt_ft[0])
        frac = (het / n) if n else 0.0
        out.append({"key": r["key"], "stratum": r["stratum"], "anchor": r["anchor"], "n_interp": n,
                    "n_interp_tuning": nt, "n_interp_heldout": nh, "n_het": het, "het_frac": round(frac, 3),
                    "excess_het": int(n >= HET_MIN_N and frac > HET_FRAC_FLAG)})
    return out


def stratum_table(loci, n_animals, n_tuning):
    st = defaultdict(lambda: {"n": 0, "ok22": 0, "ok_tuning": 0, "excess": 0})
    need_t = -(-MIN_ANIMALS * n_tuning // n_animals)  # ceil(18/22 * n_tuning)
    for L in loci:
        if str(L["anchor"]) == "1":
            continue
        s = st[L["stratum"]]
        s["n"] += 1
        s["ok22"] += L["n_interp"] >= MIN_ANIMALS
        s["ok_tuning"] += L["n_interp_tuning"] >= need_t
        s["excess"] += L["excess_het"]
    res = []
    for k in sorted(st):
        s = st[k]
        f, ex = s["ok22"] / s["n"], s["excess"] / s["n"]
        verdict = "DROP" if f < DROP_FRAC else ("GO" if (f >= MIN_LOCUS_FRAC and ex < EXCESS_HET_STRATUM) else "REVIEW")
        res.append({"stratum": k, "n_loci": s["n"], "frac_ok_22": round(f, 3),
                    "frac_ok_tuning_only": round(s["ok_tuning"] / s["n"], 3), "excess_het_frac": round(ex, 3), "verdict": verdict})
    return res, need_t


def read_calls(gt_dir):
    calls = {}
    for fn in sorted(os.listdir(gt_dir)):
        if not fn.endswith(".gt.tsv"):
            continue
        d = {}
        for l in open(os.path.join(gt_dir, fn)):
            f = l.rstrip("\n").split("\t")
            if len(f) >= 6:
                d["%s:%s:%s:%s" % (f[0], f[1], f[2], f[3])] = (f[4], f[5])
        calls[fn[:-len(".gt.tsv")]] = d
    return calls


def write_tsv(path, rows):
    with open(path, "w") as fh:
        if rows:
            cols = list(rows[0])
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def main(pilot, heldout_txt, gt_dir, out):
    rows = list(csv.DictReader(open(pilot), delimiter="\t"))
    heldout = {l.strip() for l in open(heldout_txt) if l.strip()}
    calls = read_calls(gt_dir)
    os.makedirs(out, exist_ok=True)
    if len(calls) != 22:
        print("WARNING: %d animals found (expected 22) - results provisional" % len(calls))
    matched = {a: sum(1 for r in rows if r["key"] in calls[a]) for a in calls}
    loci = locus_table(rows, calls, heldout)
    strata, need_t = stratum_table(loci, max(len(calls), 1), len([a for a in calls if a not in heldout]))
    write_tsv(os.path.join(out, "locus_summary.tsv"), loci)
    write_tsv(os.path.join(out, "stratum_verdicts.tsv"), strata)
    per_animal = []
    for a in sorted(calls):
        n_i = sum(1 for r in rows if r["key"] in calls[a] and is_interp(*calls[a][r["key"]]))
        per_animal.append({"animal": a, "heldout": int(a in heldout), "loci_returned": matched[a], "interpretable": n_i,
                           "interp_frac": round(n_i / len(rows), 3)})
    write_tsv(os.path.join(out, "per_animal.tsv"), per_animal)
    anch = [L for L in loci if str(L["anchor"]) == "1"]
    print("animals:", len(calls), "| held-out:", sorted(heldout & set(calls)), "| tuning needs >=%d interpretable of tuning animals" % need_t)
    print("loci returned per animal (min/max): %d/%d of %d" % (min(matched.values()), max(matched.values()), len(rows)))
    print("anchors (96): interpretable in >=18/22 in %d loci" % sum(L["n_interp"] >= MIN_ANIMALS for L in anch))
    print("\nstratum\tn\tfrac_ok_22\tfrac_ok_tuning\texcess_het\tverdict")
    for s in strata:
        print("%s\t%d\t%.3f\t%.3f\t%.3f\t%s" % (s["stratum"], s["n_loci"], s["frac_ok_22"], s["frac_ok_tuning_only"], s["excess_het_frac"], s["verdict"]))
    from collections import Counter
    print("\nverdicts:", dict(Counter(s["verdict"] for s in strata)))


if __name__ == "__main__":
    main(*sys.argv[1:5])
