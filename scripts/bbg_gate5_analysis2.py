#!/usr/bin/env python3
"""Gate 5, analysis 2: diversity and differentiation BY SAMPLING SITE (needs numpy; run with python3 -I; needs bbg_gate5_analysis1.py in the same folder).
Why by site: in analysis 1 the PCA separated herds/sites (NDRI Kalyani, Khanakul-II, Rupamari), not the four zones, so zone is not a valid unit.
Inputs: --set (animal, tier, zone, sex_final), --meta (animal, site; e.g. BBG_metadata_115_v3.tsv), --gt-dir (<animal>.gt.tsv), --out.
Outputs (never overwritten, mode 0600):
  <out>_sites.tsv    per group: n, tier counts, mean call rate, mean per-animal het, mean Ho and unbiased Hs on loci with >= --min-calls called animals, fraction polymorphic
  <out>_fst.tsv      pairwise Hudson FST (ratio of averages) between eligible sites with a block-jackknife SE over loci
  <out>_summary.json parameters, groups, caveats
Animals named in --flag are put in their own group 'flagged_<site>' and never enter FST.
Only sites with >= --min-site-n animals are eligible for FST.  Interpretable genotype = GT 0/1 alleles with FT == PASS."""
import argparse, csv, importlib.util, itertools, json, math, os, re, sys
import numpy as np

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bbg_gate5_analysis1.py")
if not os.path.isfile(_p):
    raise SystemExit("bbg_gate5_analysis1.py must be in the same folder as this script")
_spec = importlib.util.spec_from_file_location("bbg_gate5_analysis1", _p)
a1 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(a1)

SITE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 _().,'-]{0,63}$")


def safe_site(s):
    if not SITE_RE.match(s):
        raise SystemExit("unsafe site label: %r" % s)
    return s


def make_groups(names, sites, flagged):
    """group label -> list of row indices. Flagged animals form 'flagged_<site>'."""
    flagged = set(flagged)
    missing = flagged - set(names)
    if missing:
        raise SystemExit("--flag animal(s) not in the set: %s" % ",".join(sorted(missing)))
    groups = {}
    for i, (n, s) in enumerate(zip(names, sites)):
        groups.setdefault(("flagged_" + s) if n in flagged else s, []).append(i)
    return groups


def hudson_terms(p1, n1, p2, n2):
    """Per-locus numerator and denominator of Hudson FST (Bhatia et al. 2013); n are haploid sample sizes (> 1)."""
    N = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    D = p1 * (1 - p2) + p2 * (1 - p1)
    return N, D


def _freq_n(G):
    V = G >= 0
    n = V.sum(0).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.where(n > 0, np.where(V, G, 0).sum(0) / (2.0 * n), np.nan)
    return p, n


def fst_pair(G1, G2, min_calls, nblocks):
    """Hudson FST between two sites (animals x loci, int8, -1 missing). Returns (estimate, jackknife SE over locus blocks, loci used).
    The SE reflects locus sampling only; relatedness among animals is not captured."""
    p1, c1 = _freq_n(G1); p2, c2 = _freq_n(G2)
    ok = (c1 >= min_calls) & (c2 >= min_calls)
    if not ok.any():
        return float("nan"), float("nan"), 0
    N, D = hudson_terms(p1[ok], 2 * c1[ok], p2[ok], 2 * c2[ok])
    sN, sD = N.sum(), D.sum()
    est = sN / sD if sD > 0 else float("nan")
    B = max(2, min(nblocks, len(N)))
    parts = np.array_split(np.arange(len(N)), B)
    jk = []
    for idx in parts:
        dN, dD = sN - N[idx].sum(), sD - D[idx].sum()
        if dD > 0:
            jk.append(dN / dD)
    if len(jk) < 2 or not np.isfinite(est):
        return est, float("nan"), int(ok.sum())
    jk = np.array(jk); se = math.sqrt((len(jk) - 1) / len(jk) * ((jk - jk.mean()) ** 2).sum())
    return float(est), se, int(ok.sum())


def site_diversity(G, min_calls):
    """Observed (Ho) and unbiased expected (Hs) heterozygosity of one site over loci with >= min_calls called animals."""
    p, n = _freq_n(G)
    use = n >= min_calls
    if not use.any():
        return {"n_loci_used": 0, "mean_Ho": float("nan"), "mean_Hs": float("nan"), "frac_polymorphic": float("nan")}
    pu, nu = p[use], n[use]
    Hs = 2 * pu * (1 - pu) * (2 * nu / (2 * nu - 1))
    Ho = (G[:, use] == 1).sum(0) / nu
    return {"n_loci_used": int(use.sum()), "mean_Ho": float(Ho.mean()), "mean_Hs": float(Hs.mean()), "frac_polymorphic": float(((pu > 0) & (pu < 1)).mean())}


def _write(path, text):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0), 0o600)
    with os.fdopen(fd, "w") as fh:
        fh.write(text)


def _f(x):
    return "NA" if x is None or (isinstance(x, float) and not np.isfinite(x)) else "%.4f" % x


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", required=True); ap.add_argument("--meta", required=True)
    ap.add_argument("--gt-dir", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--min-callrate", type=float, default=0.5); ap.add_argument("--min-maf", type=float, default=0.05)
    ap.add_argument("--min-site-n", type=int, default=8, help="animals needed for a site to enter FST (default 8)")
    ap.add_argument("--min-calls", type=int, default=4, help="called animals per site and locus (default 4; 5x data are ~54%% interpretable)")
    ap.add_argument("--nblocks", type=int, default=20, help="jackknife blocks over loci")
    ap.add_argument("--flag", default="", help="comma-separated animals to analyse as their own group, e.g. 246f,623,625")
    a = ap.parse_args(argv)
    if not (0 < a.min_callrate <= 1) or not (0 <= a.min_maf < 0.5) or not (2 <= a.min_site_n <= 1000) or not (1 <= a.min_calls <= 1000) or not (2 <= a.nblocks <= 1000):
        raise SystemExit("bad numeric option")
    flagged = [a1.safe_name(x) for x in a.flag.split(",") if x]
    outs = {s: "%s_%s" % (a.out, s) for s in ("sites.tsv", "fst.tsv", "summary.json")}
    for p in outs.values():
        if os.path.lexists(p):
            raise SystemExit("refusing to overwrite %s" % p)
    with open(a.set) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    names = [a1.safe_name(r["animal"]) for r in rows]
    if len(set(names)) != len(names):
        raise SystemExit("duplicate animal in set file")
    with open(a.meta) as fh:
        meta = {r["animal"]: r["site"] for r in csv.DictReader(fh, delimiter="\t")}
    miss = [n for n in names if n not in meta]
    if miss:
        raise SystemExit("animal(s) missing from --meta: %s" % ",".join(miss[:10]))
    sites = [safe_site(meta[n]) for n in names]
    tier = [r["tier"] for r in rows]
    groups = make_groups(names, sites, flagged)
    keys, G = a1.build_matrix(a.gt_dir, names)
    met = a1.animal_metrics(G)
    keep = a1.filter_loci(G, a.min_callrate, a.min_maf)
    Gk = G[:, keep]
    eligible = sorted(g for g, idx in groups.items() if not g.startswith("flagged_") and len(idx) >= a.min_site_n)
    lines = ["group\tn\tn_deep\tn_setII\tmean_callrate\tmean_het_animal\tsd_het_animal\tn_loci_used\tmean_Ho\tmean_Hs\tfrac_polymorphic\teligible_for_fst\n"]
    for g in sorted(groups):
        idx = groups[g]; d = site_diversity(Gk[idx], a.min_calls); h = met["het"][idx]
        lines.append("%s\t%d\t%d\t%d\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%s\n" % (
            g, len(idx), sum(tier[i] == "deep_30x" for i in idx), sum(tier[i] == "setII_5x" for i in idx),
            _f(float(met["callrate"][idx].mean())), _f(float(np.nanmean(h))), _f(float(np.nanstd(h, ddof=1)) if len(idx) > 1 else float("nan")),
            d["n_loci_used"], _f(d["mean_Ho"]), _f(d["mean_Hs"]), _f(d["frac_polymorphic"]), "yes" if g in eligible else "no"))
    fl = ["site_a\tsite_b\tn_a\tn_b\tfst\tjackknife_se\tn_loci\n"]
    for x, y in itertools.combinations(eligible, 2):
        est, se, n = fst_pair(Gk[groups[x]], Gk[groups[y]], a.min_calls, a.nblocks)
        fl.append("%s\t%s\t%d\t%d\t%s\t%s\t%d\n" % (x, y, len(groups[x]), len(groups[y]), _f(est), _f(se), n))
    summ = {"n_animals": len(names), "n_loci_total": int(G.shape[1]), "n_loci_kept": int(keep.sum()),
            "groups": {g: len(i) for g, i in sorted(groups.items())}, "eligible_for_fst": eligible, "flagged_animals": flagged,
            "min_site_n": a.min_site_n, "min_calls": a.min_calls, "min_callrate": a.min_callrate, "min_maf": a.min_maf, "jackknife_blocks": a.nblocks,
            "note": "Sites, not zones, are the unit; zones are nested labels and have too few independent sites for zone-level inference. "
                    "Hudson FST is inflated when a site is a family or herd of related animals, and its jackknife SE counts locus sampling only. "
                    "Ho and allele frequencies are depth-dependent at 5x (heterozygotes are under-called); sites are compared at matched depth. "
                    "Loci were chosen as common (MAF >= min_maf) in the pooled set, so Hs is ascertainment-biased upward for all sites alike."}
    _write(outs["sites.tsv"], "".join(lines)); _write(outs["fst.tsv"], "".join(fl)); _write(outs["summary.json"], json.dumps(summ, indent=1))
    print("".join(lines)); print("".join(fl))


if __name__ == "__main__":
    main(sys.argv[1:])
