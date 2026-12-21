#!/usr/bin/env python3
"""Read-only NCBI Gene + UniProt annotation of the 19 BBG SV-overlapping genes.
stdlib only. Network: eutils.ncbi.nlm.nih.gov and rest.uniprot.org (HTTPS) only.
Writes ONLY inside --out (new directory). Never touches input or frozen panel files."""
import argparse, csv, hashlib, json, os, re, sys, time, urllib.parse, urllib.request, urllib.error, datetime

ALLOWED = {"eutils.ncbi.nlm.nih.gov", "rest.uniprot.org"}
GOAT_TAXID = "9925"
UA = "bbg-gene-annotate/1.0 (contact: sharadindu; read-only)"

def check_url(u):
    p = urllib.parse.urlparse(u)
    if p.scheme != "https" or p.hostname not in ALLOWED:
        raise ValueError("blocked URL: " + u)
    return u

def get_json(url, tries=4, pause=0.4):
    check_url(url)
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=40) as r:
                data = json.loads(r.read().decode("utf-8"))
            time.sleep(pause)
            return data
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            last = e; time.sleep(1.5 * (i + 1))
    raise RuntimeError("failed after retries: %s (%s)" % (url, last))

def valid_geneid(x):
    if not re.fullmatch(r"\d{3,10}", x): raise ValueError("bad GeneID: %r" % x)
    return x

def valid_symbol(x):
    if not re.fullmatch(r"[A-Za-z0-9\-\.]{1,20}", x): raise ValueError("bad symbol: %r" % x)
    return x

def parse_ncbi_summary(doc, gid):
    r = doc["result"][gid]
    gi = (r.get("genomicinfo") or [{}])[0]
    cs, ce = gi.get("chrstart"), gi.get("chrstop")
    strand = None
    if cs is not None and ce is not None:
        strand = "+" if int(cs) <= int(ce) else "-"
    lo, hi = (min(cs, ce) + 1, max(cs, ce) + 1) if cs is not None else (None, None)  # 0-based -> 1-based
    return {"GeneID": gid, "ncbi_symbol": r.get("name"), "description": r.get("description"),
            "otheraliases": r.get("otheraliases"), "maplocation": r.get("maplocation"),
            "chraccver": gi.get("chraccver"), "gene_start_1based": lo, "gene_end_1based": hi,
            "strand": strand, "exoncount": gi.get("exoncount"),
            "ncbi_summary": (r.get("summary") or "").replace("\n", " "),
            "nomenclature_status": r.get("nomenclaturename")}

def pick(res, key):
    return ";".join(x.get("value", "") for x in res.get(key, []) if isinstance(x, dict))

def parse_uniprot(entry):
    comments = {}
    for c in entry.get("comments", []):
        t = c.get("commentType")
        if t == "FUNCTION":
            comments["function"] = " ".join(x.get("value", "") for x in c.get("texts", []))
        elif t == "TISSUE SPECIFICITY":
            comments["tissue"] = " ".join(x.get("value", "") for x in c.get("texts", []))
        elif t == "SUBCELLULAR LOCATION":
            comments["location"] = ";".join(l["location"]["value"] for l in c.get("subcellularLocations", []) if "location" in l)
    go = {"P": [], "F": [], "C": []}
    domains = []
    for x in entry.get("uniProtKBCrossReferences", []):
        if x.get("database") == "GO":
            term = next((p["value"] for p in x.get("properties", []) if p["key"] == "GoTerm"), "")
            if term[:1] in go: go[term[0]].append(x["id"] + ":" + term[2:])
    for f in entry.get("features", []):
        if f.get("type") in ("Domain", "Repeat", "Zinc finger", "Transmembrane"):
            domains.append("%s:%s" % (f["type"], f.get("description", "")))
    return {"accession": entry.get("primaryAccession"), "entry": entry.get("uniProtkbId"),
            "reviewed": entry.get("entryType"), "protein": (entry.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}) or {}).get("value", ""),
            "length": entry.get("sequence", {}).get("length"),
            "function": comments.get("function", ""), "tissue": comments.get("tissue", ""), "location": comments.get("location", ""),
            "GO_BP": " | ".join(go["P"]), "GO_MF": " | ".join(go["F"]), "GO_CC": " | ".join(go["C"]),
            "domains": " | ".join(sorted(set(domains)))}

def uniprot_query(q):
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode({"query": q, "format": "json", "size": "5"})
    return get_json(url).get("results", [])

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True, help="TSV with columns pilot_id,Name,Dbxref,gene_feature_start,gene_feature_end (the READONLY GFF3 extract)")
    ap.add_argument("--out", required=True, help="NEW output directory")
    a = ap.parse_args(argv)
    if os.path.exists(a.out): sys.exit("refusing to write into existing directory: " + a.out)
    os.makedirs(a.out)
    rows = list(csv.DictReader(open(a.genes), delimiter="\t"))
    ncbi_rows, up_rows, raw = [], [], {}
    for r in rows:
        gid = valid_geneid(r["Dbxref"].split("GeneID:")[1].split(",")[0])
        doc = get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db": "gene", "id": gid, "retmode": "json"}))
        raw["ncbi_" + gid] = doc
        n = parse_ncbi_summary(doc, gid)
        n["pilot_id"] = r["pilot_id"]
        n["gff3_start"], n["gff3_end"] = int(r["gene_feature_start"]), int(r["gene_feature_end"])
        n["span_matches_gff3"] = (n["gene_start_1based"] == n["gff3_start"] and n["gene_end_1based"] == n["gff3_end"])
        ncbi_rows.append(n)
        # goat UniProt by GeneID cross-reference
        for label, q in (("goat_xref", "(xref:geneid-%s) AND (organism_id:%s)" % (gid, GOAT_TAXID)),):
            for e in uniprot_query(q)[:3]:
                p = parse_uniprot(e); p.update(pilot_id=r["pilot_id"], gene=n["ncbi_symbol"], source=label, species="Capra hircus"); up_rows.append(p)
        # human reviewed ortholog by symbol (named genes only; symbol must not be LOC*)
        sym = r["Name"]
        if not sym.startswith("LOC"):
            valid_symbol(sym)
            for e in uniprot_query("(gene_exact:%s) AND (organism_id:9606) AND (reviewed:true)" % sym)[:1]:
                p = parse_uniprot(e); p.update(pilot_id=r["pilot_id"], gene=sym, source="human_swissprot_by_symbol", species="Homo sapiens"); up_rows.append(p)
    def dump(name, rows_):
        keys = list(dict.fromkeys(k for r_ in rows_ for k in r_))
        p = os.path.join(a.out, name)
        with open(p, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows_)
        return p
    files = [dump("ncbi_gene_summary.tsv", ncbi_rows), dump("uniprot_annotation.tsv", up_rows)]
    rp = os.path.join(a.out, "raw_ncbi_esummary.json"); json.dump(raw, open(rp, "w")); files.append(rp)
    meta = {"run_utc": datetime.datetime.utcnow().isoformat() + "Z", "input": os.path.abspath(a.genes), "input_sha256": sha256(a.genes),
            "note": "NCBI/UniProt are live databases; record this date. Strand inferred from chrstart>chrstop in esummary genomicinfo."}
    mp = os.path.join(a.out, "run_metadata.json"); json.dump(meta, open(mp, "w"), indent=2); files.append(mp)
    with open(os.path.join(a.out, "SHA256_MANIFEST.tsv"), "w") as f:
        for p in files: f.write("%s\t%s\n" % (sha256(p), os.path.basename(p)))
    print("done:", a.out, "| genes:", len(ncbi_rows), "| uniprot rows:", len(up_rows))

if __name__ == "__main__":
    main()
