"""Infer strand-specific MS-DArT tags from contiguous bedtools cluster -s output."""

from collections import Counter
from itertools import groupby
from operator import itemgetter
import sys


def orient(start, end, strand):
    """Put the PstI end on the left. The same transformation restores BED."""
    if strand == "+":
        return start, end
    if strand == "-":
        return -end, -start
    raise ValueError(f"Invalid strand {strand!r}")


def infer_intervals(reads, psti, mspi):
    """Return real intervals followed by their adjacent counting intervals."""
    if not reads or (not psti and len(reads) < 10):
        return []
    if psti:
        anchor = max(start for start, end in psti)
    else:
        anchor = Counter(start for start, end in reads).most_common(1)[0][0]

    candidates = [(a, b) for a, b in reads if a >= anchor]
    if not candidates:
        return []
    longest = max(candidates, key=lambda span: span[1] - span[0])
    # An MspI motif at an inferred anchor cannot also be the distal site.
    ends = {end for start, end in mspi if start > anchor}
    read_ends = {b for a, b in candidates if a <= anchor + 4}
    supported = sorted(end for end in ends if any(end - i in read_ends for i in range(4)))
    if not supported:
        return [(*longest, False)]

    tags = [(anchor, end, False) for end in supported]
    if longest[1] > max(ends):
        tags.append((*longest, False))
    # Each helper covers just the extension beyond the preceding tag.
    helpers = [(a[1], b[1], True) for a, b in zip(tags, tags[1:])]
    return tags + helpers


def write_cluster(rows, with_psti, without_psti):
    chrom, _, _, _, _, strand, cluster = rows[0]
    reads, psti, mspi = [], [], []
    for row in rows:
        if (row[0], row[5], row[6]) != (chrom, strand, cluster):
            raise ValueError(f"Inconsistent chromosome or strand in cluster {cluster}")
        start, end = int(row[1]), int(row[2])
        if not 0 <= start < end:
            raise ValueError(f"Invalid BED interval in cluster {cluster}")
        kind = row[3]
        target = psti if kind == "PstI" else mspi if kind == "MspI" else reads
        target.append(orient(start, end, strand))

    out = with_psti if psti else without_psti
    for left, right, helper in infer_intervals(reads, psti, mspi):
        start, end = orient(left, right, strand)
        label = cluster + "_diff_frag" if helper else cluster
        print(chrom, start, end, cluster, label, strand, cluster, sep="\t", file=out)


def process(source, with_psti, without_psti):
    # bedtools emits each cluster consecutively. Keep only one in memory.
    records = (tuple(line.rstrip("\n").split("\t")) for line in source)
    for _, group in groupby(records, key=itemgetter(6)):
        rows = list(group)
        if len(rows) > 1:
            write_cluster(rows, with_psti, without_psti)


if __name__ == "__main__":
    with open(sys.argv[1]) as source, open(sys.argv[2], "w") as good, open(sys.argv[3], "w") as inferred:
        process(source, good, inferred)
