#!/usr/bin/env python3
"""Gate 2 preparation helpers (pure functions + tiny CLI).
  bed   PILOT_TSV PAD OUT.bed        padded, merged 0-based BED of the pilot loci (for samtools view -L)
  sarg  DEPTH TARGET SEED            prints the `samtools view -s` argument (SEED.FRACTION) that downsamples DEPTH -> TARGET
  m     DEPTH                        prints Paragraph -M = ceil(20 x depth)  (same recipe as Step 6)"""
import csv, math, sys

MAX_SEED = 2 ** 31 - 1


def make_bed(rows, pad):
    """rows: dicts with chrom,pos(1-based),ref_len. 0-based half-open intervals padded by `pad`, merged per contig."""
    by = {}
    for r in rows:
        pos, rl = int(r["pos"]), int(r["ref_len"])
        by.setdefault(r["chrom"], []).append((max(0, pos - 1 - pad), pos - 1 + rl + pad))
    out = []
    for chrom in by:  # first-seen contig order, deterministic
        cur = None
        for s, e in sorted(by[chrom]):
            if cur and s <= cur[1]:
                cur[1] = max(cur[1], e)
            else:
                if cur:
                    out.append((chrom, cur[0], cur[1]))
                cur = [s, e]
        out.append((chrom, cur[0], cur[1]))
    return out


def samtools_s_arg(depth, target, seed):
    depth, target, seed = float(depth), float(target), int(seed)
    if not (0 <= seed <= MAX_SEED):
        raise ValueError("seed out of range")
    if depth <= target:
        raise ValueError("depth %.2f is not above target %.2f: nothing to downsample" % (depth, target))
    micro = int(round(target / depth * 1e6))
    if not (0 < micro < 1000000):
        raise ValueError("fraction out of range")
    return "%d.%06d" % (seed, micro)


def m_for_depth(depth):
    return int(math.ceil(20 * float(depth)))


def main(argv):
    if len(argv) >= 4 and argv[0] == "bed":
        rows = list(csv.DictReader(open(argv[1]), delimiter="\t"))
        bed = make_bed(rows, int(argv[2]))
        with open(argv[3], "w") as fh:
            for c, s, e in bed:
                fh.write("%s\t%d\t%d\n" % (c, s, e))
        print("loci=%d merged_intervals=%d bases=%d" % (len(rows), len(bed), sum(e - s for _, s, e in bed)))
    elif len(argv) == 4 and argv[0] == "sarg":
        print(samtools_s_arg(argv[1], argv[2], argv[3]))
    elif len(argv) == 2 and argv[0] == "m":
        print(m_for_depth(argv[1]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
