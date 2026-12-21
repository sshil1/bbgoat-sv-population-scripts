#!/usr/bin/env python3
"""Summarise a Paragraph trial genotype table per stratum. usage: SCRIPT TRIAL_LOCI_TSV GENOTYPES_TSV ANIMAL
GENOTYPES_TSV = bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%FT]\n' (FT optional)."""
import sys
from collections import defaultdict

NOCALL = {"./.", ".|.", ".", "./", ""}


def load_trial(path):
    m, dup = {}, set()
    with open(path) as fh:
        next(fh)
        for l in fh:
            key, stratum = l.rstrip("\n").split("\t")[:2]
            c, p = key.split(":")[:2]
            k = (c, p)
            if k in m:
                dup.add(k)
            m[k] = stratum
    return m, dup


def interpretable(gt, ft):
    if gt in NOCALL or gt.startswith("."):
        return False
    return ft in (None, "PASS", ".")  # FT absent -> GT alone decides


def summarize(trial_map, dup, rows):
    st = defaultdict(lambda: [0, 0, 0, 0])  # n_expected, n_returned, n_called_PASS, n_het
    for s in trial_map.values():
        st[s][0] += 1
    seen = set()
    for f in rows:
        k = (f[0], f[1])
        if k not in trial_map or k in dup or k in seen:
            continue
        seen.add(k)
        gt = f[4] if len(f) > 4 else "."
        ft = f[5] if len(f) > 5 else None
        s = trial_map[k]
        st[s][1] += 1
        if interpretable(gt, ft):
            st[s][2] += 1
            a = gt.replace("|", "/").split("/")
            st[s][3] += int(len(set(a)) > 1)
    return dict(st)


def main(trial, gt_tsv, animal):
    tm, dup = load_trial(trial)
    rows = [l.rstrip("\n").split("\t") for l in open(gt_tsv) if l.strip()]
    st = summarize(tm, dup, rows)
    tot = [sum(v[i] for v in st.values()) for i in range(4)]
    print("animal\tstratum\texpected\treturned\tinterpretable\the")
    for s in sorted(st):
        print("%s\t%s\t%d\t%d\t%d\t%d" % ((animal, s) + tuple(st[s])))
    print("%s\tTOTAL\t%d\t%d\t%d\t%d" % ((animal,) + tuple(tot)))


if __name__ == "__main__":
    main(*sys.argv[1:4])
