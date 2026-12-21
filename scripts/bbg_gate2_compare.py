#!/usr/bin/env python3
"""Gate 2: compare 5x genotypes with the full-depth Step 6 genotypes of the SAME animals over the frozen pilot loci.
Rules fixed BEFORE any 5x genotype exists (report section I), not tuned afterwards:
  * a pair = (locus, animal) interpretable (called GT, FT==PASS) at BOTH depths; genotypes compared as unordered alleles
  * stratum verdict uses the 8 HELD-OUT animals only: PASS if >=100 pairs and concordance >=95%; FAIL if >=100 pairs and <95%;
    INSUFFICIENT if <100 pairs.  The 14 tuning animals are DESCRIPTIVE only.  Non-anchor loci only; anchors reported separately.
  * full-depth genotypes are a reference, NOT truth: this measures stability of the call when depth falls to 5x.
usage:
  SCRIPT bench  PILOT_TSV HELDOUT_TXT FULL_GT_DIR DOWN_GT_DIR GATE1_STRATUM_VERDICTS_TSV OUT_DIR [TRUTH_TSV TRUTH_ANIMAL] [--label 10x]
  SCRIPT control FULL_GT_TSV CONTROL_GT_TSV         (region-extraction identity control; prints n, identical, fraction)
GT tsv columns: CHROM POS REF ALT GT FT.   TRUTH_TSV columns: CHROM POS REF ALT GT (catalogue D01 = HiFi 803M)."""
import csv, math, os, sys
from collections import Counter, defaultdict

CONC_MIN_PCT, MIN_PAIRS = 95, 100


def norm_gt(gt):
    return tuple(sorted(gt.replace("|", "/").split("/")))


def is_interp(gt, ft):
    return not gt.startswith(".") and ft == "PASS"


def gt_class(n):
    return {("0", "0"): "0/0", ("0", "1"): "0/1", ("1", "1"): "1/1"}.get(n, "other")


def wilson_lower(k, n, z=1.96):
    if n == 0:
        return 0.0
    p = k / n
    d = 1 + z * z / n
    return (p + z * z / (2 * n) - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d


def verdict(n_pairs, n_match):
    if n_pairs < MIN_PAIRS:
        return "INSUFFICIENT"
    return "PASS" if n_match * 100 >= CONC_MIN_PCT * n_pairs else "FAIL"


def pair_stats(full, down, keys):
    s = {"n_full": 0, "n_down": 0, "n_pairs": 0, "n_match": 0, "n_nonref_pairs": 0, "n_nonref_match": 0, "confusion": Counter()}
    for k in keys:
        f, d = full.get(k), down.get(k)
        fi = bool(f) and is_interp(*f)
        di = bool(d) and is_interp(*d)
        s["n_full"] += fi
        s["n_down"] += di
        if fi and di:
            nf, nd = norm_gt(f[0]), norm_gt(d[0])
            s["n_pairs"] += 1
            s["n_match"] += nf == nd
            s["confusion"][(gt_class(nf), gt_class(nd))] += 1
            if nf != ("0", "0"):
                s["n_nonref_pairs"] += 1
                s["n_nonref_match"] += nf == nd
    return s


def _add(a, b):
    for k in ("n_full", "n_down", "n_pairs", "n_match", "n_nonref_pairs", "n_nonref_match"):
        a[k] += b[k]
    a["confusion"].update(b["confusion"])


def _empty():
    return {"n_full": 0, "n_down": 0, "n_pairs": 0, "n_match": 0, "n_nonref_pairs": 0, "n_nonref_match": 0, "confusion": Counter()}


def _row(name, cohort, s, gate1="NA", gated=True):
    n, m = s["n_pairs"], s["n_match"]
    nn, nm = s["n_nonref_pairs"], s["n_nonref_match"]
    return {"stratum": name, "gate1_verdict": gate1, "cohort": cohort, "n_full_interp": s["n_full"], "n_down_interp": s["n_down"],
            "n_pairs": n, "n_match": m, "concordance": round(m / n, 4) if n else "NA", "wilson_lower": round(wilson_lower(m, n), 4),
            "retention": round(n / s["n_full"], 3) if s["n_full"] else "NA", "n_nonref_pairs": nn,
            "nonref_concordance": round(nm / nn, 4) if nn else "NA", "verdict": verdict(n, m) if gated else "DESCRIPTIVE"}


def stratum_report(pilot_rows, full, down, heldout, gate1):
    by = defaultdict(list)
    for r in pilot_rows:
        if str(r["anchor"]) != "1":
            by[r["stratum"]].append(r["key"])
    animals = sorted(set(full) & set(down))
    out = []
    for st in sorted(by):
        for cohort, sel in (("heldout", [a for a in animals if a in heldout]), ("tuning", [a for a in animals if a not in heldout])):
            tot = _empty()
            for a in sel:
                _add(tot, pair_stats(full[a], down[a], by[st]))
            out.append(_row(st, cohort, tot, gate1.get(st, "NA"), gated=(cohort == "heldout")))
    return out


def anchor_report(pilot_rows, full, down, heldout):
    keys = [r["key"] for r in pilot_rows if str(r["anchor"]) == "1"]
    tot = _empty()
    for a in sorted(set(full) & set(down)):
        if a in heldout:
            _add(tot, pair_stats(full[a], down[a], keys))
    return _row("ANCHORS(96)", "heldout", tot, "NA", gated=False)


def norm_ft(ft):
    """Paragraph writes the same filters in varying order ('A,B' vs 'B,A'): compare as a set."""
    return tuple(sorted(set(ft.split(","))))


def control_identity(full, ctrl):
    n = same = 0
    for k, (g, f) in ctrl.items():
        if k in full:
            n += 1
            same += (norm_gt(g), norm_ft(f)) == (norm_gt(full[k][0]), norm_ft(full[k][1]))
    return (n, same, same / n if n else 0.0) if n else (0, 0, 0.0)


def vs_truth(calls, truth, keys):
    r = {"n_truth": 0, "n_called": 0, "n_match": 0}
    for k in keys:
        t = truth.get(k)
        if not t or t.startswith("."):
            continue
        r["n_truth"] += 1
        c = calls.get(k)
        if c and is_interp(*c):
            r["n_called"] += 1
            r["n_match"] += norm_gt(c[0]) == norm_gt(t)
    return r


def read_gt(path):
    d = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 6:
            d["%s:%s:%s:%s" % (f[0], f[1], f[2], f[3])] = (f[4], f[5])
    return d


def read_gt_dir(path):
    return {fn[:-7]: read_gt(os.path.join(path, fn)) for fn in sorted(os.listdir(path)) if fn.endswith(".gt.tsv")}


def read_truth(path):
    d = {}
    for l in open(path):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5:
            d["%s:%s:%s:%s" % (f[0], f[1], f[2], f[3])] = f[4]
    return d


def write_tsv(path, rows):
    with open(path, "w") as fh:
        if rows:
            cols = list(rows[0])
            fh.write("\t".join(cols) + "\n")
            for r in rows:
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def bench(pilot, heldout_txt, full_dir, down_dir, g1_tsv, out, truth_tsv=None, truth_animal=None, label="5x"):
    rows = list(csv.DictReader(open(pilot), delimiter="\t"))
    heldout = {l.strip() for l in open(heldout_txt) if l.strip()}
    full, down = read_gt_dir(full_dir), read_gt_dir(down_dir)
    g1 = {r["stratum"]: r["verdict"] for r in csv.DictReader(open(g1_tsv), delimiter="\t")}
    os.makedirs(out, exist_ok=True)
    common = sorted(set(full) & set(down))
    prov = len(common) != 22 or not heldout <= set(common)
    rep = stratum_report(rows, full, down, heldout, g1)
    anch = anchor_report(rows, full, down, heldout)
    write_tsv(os.path.join(out, "gate2_strata.tsv"), rep + [anch])
    keys_all = [r["key"] for r in rows if str(r["anchor"]) != "1"]
    per = []
    conf = Counter()
    for a in common:
        s = pair_stats(full[a], down[a], keys_all)
        conf.update(s["confusion"] if a in heldout else {})
        per.append(dict(_row(a, "heldout" if a in heldout else "tuning", s, gated=False), animal=a))
    write_tsv(os.path.join(out, "gate2_per_animal.tsv"), [{k: v for k, v in r.items() if k not in ("stratum", "gate1_verdict", "verdict")} for r in per])
    print("animals compared: %d (held-out present: %d/8)%s" % (len(common), len(heldout & set(common)), "  ** PROVISIONAL **" if prov else ""))
    print("\nHELD-OUT (gated): stratum | gate1 | n_pairs | concordance | wilson_lower | nonref_conc | retention | verdict")
    for r in rep:
        if r["cohort"] == "heldout":
            print("%s | %s | %d | %s | %s | %s | %s | %s" % (r["stratum"], r["gate1_verdict"], r["n_pairs"], r["concordance"], r["wilson_lower"], r["nonref_concordance"], r["retention"], r["verdict"]))
    print("anchors (held-out, descriptive): pairs=%d concordance=%s" % (anch["n_pairs"], anch["concordance"]))
    print("verdicts:", dict(Counter(r["verdict"] for r in rep if r["cohort"] == "heldout")))
    print("held-out confusion (full -> %s):" % label, dict(conf))
    if truth_tsv and truth_animal in full and truth_animal in down:
        t = read_truth(truth_tsv)
        for lab, calls in (("full-depth", full[truth_animal]), (label, down[truth_animal])):
            r = vs_truth(calls, t, keys_all)
            print("%s vs HiFi truth (%s, descriptive): truth_interpretable=%d called=%d match=%d" % (lab, truth_animal, r["n_truth"], r["n_called"], r["n_match"]))


if __name__ == "__main__":
    a = sys.argv[1:]
    label = "5x"
    if "--label" in a:
        i = a.index("--label"); label = a[i + 1]; a = a[:i] + a[i + 2:]
        if not label.replace("x", "").isdigit() or not label.endswith("x"):
            sys.exit("label must look like 10x")
    if a and a[0] == "bench" and len(a) in (7, 9):
        bench(*a[1:], label=label)
    elif a and a[0] == "control" and len(a) == 3:
        n, same, frac = control_identity(read_gt(a[1]), read_gt(a[2]))
        print("control: n=%d identical=%d fraction=%.4f" % (n, same, frac))
    else:
        sys.exit(__doc__)
