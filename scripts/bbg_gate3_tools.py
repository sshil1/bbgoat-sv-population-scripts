#!/usr/bin/env python3
"""Gate 3 tools (self-contained; run with python3 -I).
  table     build the animal table (animal, cohort, bam, depth, template) from the SET-II status table + Gate 2 manifests
  shardall  split the catalogue DEL/INS records into contiguous fixed-size shards (deterministic, file order)
  pilot     print the 3 pilot animals (lowest / median / highest depth SET-II)
  callstats per-animal call summary over a set of gt tsv files"""
import argparse, csv, math, os, re, sys

NAME_RE = re.compile(r"^[A-Za-z0-9_]{1,64}$")
TYPE_RE = re.compile(r"(?:^|;)SVTYPE=(DEL|INS)(?:;|$)")
OK_STATUS = ("ALIGNMENT_PASS", "EXISTING_ALIGNMENT_PASS")


def vcf_keys(path):
    out = set()
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        out.add(":".join((f[0], f[1], f[3], f[4])))
    return out


SEQ_RE = re.compile(r"(?:^|;)SEQ=[ACGTNacgtn]+(?:;|$)")


def unprocessable(f):
    """Paragraph needs the inserted sequence: a symbolic <INS> ALT with no SEQ= INFO crashes the whole shard."""
    return f[4].startswith("<") and "INS" in f[4].upper() and not SEQ_RE.search(f[7])


def shardall(catalogue, size, outdir):
    """Shard membership is fixed by position in the ORIGINAL DEL/INS list (so stored results stay valid);
    unprocessable loci are dropped from their shard and logged to excluded_loci.tsv."""
    if size < 1:
        raise SystemExit("shard size must be >= 1")
    hdr, recs = [], []
    for line in open(catalogue):
        if line.startswith("#"):
            hdr.append(line)
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 8 and TYPE_RE.search(f[7]):
            recs.append((line if line.endswith("\n") else line + "\n", f))
    os.makedirs(outdir, exist_ok=True)
    files, excluded, kept = [], [], 0
    for i in range(0, len(recs), size):
        sid = "s%04d" % (i // size + 1)
        keep = []
        for line, f in recs[i:i + size]:
            if unprocessable(f):
                excluded.append((sid, f[0], f[1], f[2], f[4], "symbolic_INS_without_SEQ"))
            else:
                keep.append(line)
        p = os.path.join(outdir, sid + ".vcf")
        with open(p, "w") as fh:
            fh.writelines(hdr)
            fh.writelines(keep)
        kept += len(keep)
        files.append(p)
    with open(os.path.join(outdir, "excluded_loci.tsv"), "w") as fh:
        fh.write("shard\tchrom\tpos\tid\talt\treason\n")
        for e in excluded:
            fh.write("\t".join(e) + "\n")
    return kept, files


def _manifest_row(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    f = lines[1].split("\t")
    return f[1], f[2]


def build_table(status, set2, deep, manifests, extra, exclude, overrides, template, fs_check=True):
    problems, rows = [], []
    st = {}
    with open(status) as fh:
        rd = csv.reader(fh, delimiter="\t"); next(rd)
        for r in rd:
            if r:
                st[r[0]] = r
    excl = set(exclude)
    for a in [x.strip() for x in open(set2) if x.strip()]:
        if not NAME_RE.match(a):
            problems.append("bad animal name %r" % a); continue
        if a in excl:
            continue
        r = st.get(a)
        if r is None or len(r) < 3 or r[1] not in OK_STATUS:
            problems.append("%s: status %s is not a PASS" % (a, r[1] if r and len(r) > 1 else "missing")); continue
        d = r[6].strip() if len(r) > 6 and r[6].strip() else ""
        if a in overrides:
            d = str(overrides[a])
        if not d:
            problems.append("%s: depth missing (BAM %s); supply --depth %s=<mean autosomal depth>" % (a, r[2], a)); continue
        rows.append({"animal": a, "cohort": "setII", "bam": r[2], "depth": d, "template": template})
    for a in [x.strip() for x in open(deep) if x.strip()]:
        if not NAME_RE.match(a):
            problems.append("bad animal name %r" % a); continue
        mp = extra.get(a, os.path.join(manifests, a + ".tsv"))
        if not os.path.isfile(mp):
            problems.append("%s: manifest missing %s" % (a, mp)); continue
        bam, d = _manifest_row(mp)
        rows.append({"animal": a, "cohort": "deep", "bam": bam, "depth": d, "template": mp})
    seen = set()
    for r in rows:
        if r["animal"] in seen:
            problems.append("%s: duplicated" % r["animal"])
        seen.add(r["animal"])
        try:
            dv = float(r["depth"])
            if not (2.0 <= dv <= 80.0):
                problems.append("%s: implausible depth %s" % (r["animal"], r["depth"]))
        except ValueError:
            problems.append("%s: depth not numeric: %r" % (r["animal"], r["depth"]))
        if fs_check:
            if not os.path.isfile(r["bam"]):
                problems.append("%s: BAM not found %s" % (r["animal"], r["bam"]))
            elif not any(os.path.isfile(x) for x in (r["bam"] + ".bai", r["bam"][:-4] + ".bai", r["bam"] + ".csi")):
                problems.append("%s: BAM index not found" % r["animal"])
    return rows, problems


def pick_pilot(rows):
    s = sorted((r for r in rows if r["cohort"] == "setII"), key=lambda r: float(r["depth"]))
    if len(s) < 3:
        raise SystemExit("need at least 3 SET-II animals for the pilot")
    return [s[0]["animal"], s[len(s) // 2]["animal"], s[-1]["animal"]]


def call_stats(path):
    n = interp = het = hom = 0
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6:
            continue
        n += 1
        a = f[4].replace("|", "/").split("/")
        if len(a) == 2 and "." not in a and f[5] == "PASS":
            interp += 1
            if a[0] != a[1]:
                het += 1
            elif a[0] != "0":
                hom += 1
    return {"n": n, "interp": interp, "het": het, "homalt": hom}


def main(argv=None):
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table")
    t.add_argument("--status", required=True); t.add_argument("--set2", required=True); t.add_argument("--deep", required=True)
    t.add_argument("--manifests", required=True); t.add_argument("--template", required=True); t.add_argument("--out", required=True)
    t.add_argument("--extra", action="append", default=[], help="animal=manifest_path"); t.add_argument("--exclude", default="")
    t.add_argument("--depth", action="append", default=[], help="animal=depth override"); t.add_argument("--expect", type=int, default=115)
    s = sub.add_parser("shardall"); s.add_argument("--catalogue", required=True); s.add_argument("--size", type=int, default=500); s.add_argument("--out", required=True)
    p = sub.add_parser("pilot"); p.add_argument("--table", required=True)
    c = sub.add_parser("callstats"); c.add_argument("--gt-dir", required=True); c.add_argument("--table", required=True); c.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "table":
        ex = dict(x.split("=", 1) for x in a.extra); ov = dict(x.split("=", 1) for x in a.depth)
        rows, problems = build_table(a.status, a.set2, a.deep, a.manifests, ex, [x for x in a.exclude.split(",") if x], ov, a.template)
        if len(rows) != a.expect and not problems:
            problems.append("expected %d animals, built %d" % (a.expect, len(rows)))
        for pr in problems:
            print("PROBLEM:", pr)
        if problems:
            return 1
        with open(a.out, "w") as fh:
            fh.write("animal\tcohort\tbam\tdepth\ttemplate\n")
            for r in rows:
                fh.write("\t".join(r[k] for k in ("animal", "cohort", "bam", "depth", "template")) + "\n")
        print("table OK: %d animals (%d deep, %d SET-II)" % (len(rows), sum(r["cohort"] == "deep" for r in rows), sum(r["cohort"] == "setII" for r in rows)))
    elif a.cmd == "shardall":
        n, files = shardall(a.catalogue, a.size, a.out)
        print("loci %d shards %d" % (n, len(files)))
    elif a.cmd == "pilot":
        rows = list(csv.DictReader(open(a.table), delimiter="\t"))
        print(" ".join(pick_pilot(rows)))
    else:
        rows = list(csv.DictReader(open(a.table), delimiter="\t"))
        with open(a.out, "w") as fh:
            fh.write("animal\tcohort\tdepth\tn_loci\tinterpretable\tinterp_pct\thet\thomalt\thet_frac_of_interp\n")
            for r in rows:
                p = os.path.join(a.gt_dir, r["animal"] + ".gt.tsv")
                if not os.path.isfile(p):
                    continue
                s = call_stats(p)
                fh.write("%s\t%s\t%s\t%d\t%d\t%.2f\t%d\t%d\t%.3f\n" % (r["animal"], r["cohort"], r["depth"], s["n"], s["interp"],
                         100.0 * s["interp"] / max(s["n"], 1), s["het"], s["homalt"], s["het"] / max(s["interp"], 1)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
