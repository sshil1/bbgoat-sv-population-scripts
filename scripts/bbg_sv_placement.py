#!/usr/bin/env python3
"""Place each SV interval within NCBI transcript models (exon/intron, in transcript orientation).
Read-only; HTTPS to eutils only; writes into a NEW --out directory."""
import argparse, csv, os, re, sys, time, urllib.parse, urllib.request
sys.path.insert(0, os.path.dirname(__file__))
import bbg_gene_annotate as b

TX = re.compile(r"Exon table for\s+(?:mRNA|ncRNA|misc_RNA|transcript)?\s*(\S+?)(?:\s+and protein|\s*$)", re.I)
ROW = re.compile(r"^(\d+)-(\d+)\t")

def parse_gene_table(text):
    strand = "-" if "(minus strand)" in text else "+"
    tx, cur = {}, None
    for line in text.splitlines():
        m = TX.match(line.strip())
        if m: cur = m.group(1).rstrip(","); tx[cur] = []; continue
        r = ROW.match(line)
        if r and cur:
            a, c = int(r.group(1)), int(r.group(2)); tx[cur].append((min(a, c), max(a, c)))
    return strand, {k: sorted(v) for k, v in tx.items() if v}

def place(exons, lo, hi, strand):
    """exons sorted ascending genomic. Returns label in transcript orientation."""
    for s, e in exons:
        if lo <= e and hi >= s: return "EXON_OVERLAP"
    if lo < exons[0][0] or hi > exons[-1][1]: return "OUTSIDE_TRANSCRIPT"
    for i in range(len(exons) - 1):
        if exons[i][1] < lo and hi < exons[i + 1][0]:
            n = len(exons) - 1
            k = i + 1 if strand == "+" else n - i
            return "intron_%d_of_%d" % (k, n)
    return "UNRESOLVED"

def main(argv=None):
    ap = argparse.ArgumentParser(); ap.add_argument("--genes", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if os.path.exists(a.out): sys.exit("refusing to write into existing directory: " + a.out)
    os.makedirs(a.out); rows = list(csv.DictReader(open(a.genes), delimiter="\t")); out = []
    for r in rows:
        gid = b.valid_geneid(r["Dbxref"].split("GeneID:")[1].split(",")[0])
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode({"db": "gene", "id": gid, "rettype": "gene_table", "retmode": "text"})
        b.check_url(url)
        req = urllib.request.Request(url, headers={"User-Agent": b.UA})
        text = urllib.request.urlopen(req, timeout=40).read().decode(); time.sleep(0.4)
        open(os.path.join(a.out, "gene_table_%s.txt" % gid), "w").write(text)
        strand, tx = parse_gene_table(text)
        lo, hi = map(int, r["primary_interval_1based"].split("-"))
        labs = {k: place(v, lo, hi, strand) for k, v in tx.items()}
        vals = list(labs.values())
        out.append({"pilot_id": r["pilot_id"], "gene": r["Name"], "GeneID": gid, "strand": strand, "n_transcripts": len(tx),
                    "sv_interval": r["primary_interval_1based"], "svtype": r["svtype"], "svlen": r["svlen_bp"],
                    "n_exon_overlap": vals.count("EXON_OVERLAP"), "n_intronic": sum(v.startswith("intron") for v in vals),
                    "n_outside_tx": vals.count("OUTSIDE_TRANSCRIPT"),
                    "placements": ";".join("%s=%s" % kv for kv in labs.items())})
    with open(os.path.join(a.out, "sv_transcript_placement.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
    print("done", a.out, len(out))
if __name__ == "__main__": main()
