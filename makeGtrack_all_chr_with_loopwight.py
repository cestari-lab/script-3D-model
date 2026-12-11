#!/usr/bin/env python3
"""
Build a Chrom3D gtrack from significant contacts plus known loops (loops weighted by pixel count).

Usage
-----
python3 makeGtrack_all_chr_with_loopwight.py D0_bead_interactions.fdr.all.sig Known_loop.bed pixels_extended.tsv LmxM379c_all_chr.gtrack
"""
import sys
import re
from collections import defaultdict

# Weight assigned to sig-only edges (significant but NOT a known loop).
# Loop edges get their real weight from the pixels file; everything else
# gets this fixed placeholder instead of a pixel count. "." is the
# gtrack/Chrom3D convention for "no distance constraint" -- i.e. the
# two beads are linked but free to move relative to one another, rather
# than being pulled to a specific target distance.
DEFAULT_WEIGHT = "."


def bead_id(seqid, start, end):
    return f"{seqid}:{start}-{end}"


def pair_key(s1, st1, en1, s2, st2, en2):
    return frozenset([(s1, st1, en1), (s2, st2, en2)])


def chrom_sort_key(seqid):
    """Natural sort: LmxM379c_chr.01, chr.02, ... chr.34 in numeric order."""
    m = re.search(r'(\d+)$', seqid)
    return (int(m.group(1)) if m else 0, seqid)


def read_pixels(pixels_file):
    """Return weight_lookup dict and per-chromosome set of observed bead
    (start, end) coordinates. We use the ACTUAL coordinates seen in the
    pixels file to build beads, rather than re-tiling by floor-dividing
    max_coord / bin_size -- floor division silently drops the final
    partial/telomere-extended bin of every chromosome, which then causes
    Chrom3D to choke on an edge pointing at a bead that was never written.
    """
    weight_lookup = {}
    bead_coords = defaultdict(set)  # seqid -> set of (start, end)

    with open(pixels_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            s1, st1, en1, s2, st2, en2, count = line.split()
            st1, en1, st2, en2 = int(st1), int(en1), int(st2), int(en2)
            count = float(count)

            bead_coords[s1].add((st1, en1))
            bead_coords[s2].add((st2, en2))

            key = pair_key(s1, st1, en1, s2, st2, en2)
            weight_lookup[key] = count

    return weight_lookup, bead_coords


def read_pair_file(path, has_value):
    """Return a set of pair keys from a sig-file or loop-file."""
    pairs = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            if has_value:
                s1, st1, en1, s2, st2, en2, _val = fields
            else:
                s1, st1, en1, s2, st2, en2 = fields
            st1, en1, st2, en2 = int(st1), int(en1), int(st2), int(en2)
            pairs.add(pair_key(s1, st1, en1, s2, st2, en2))
    return pairs


def unpack_pair(key):
    """frozenset of two (seqid, start, end) tuples -> sorted list of 2 tuples."""
    return sorted(key)


def main():
    if len(sys.argv) != 5:
        print("Usage: python3 makeGtrack_all_chr_with_loopwight.py <sig_file> <loop_file> <pixels_file> <out_file>",
              file=sys.stderr)
        sys.exit(1)

    sig_file, loop_file, pixels_file, out_file = sys.argv[1:5]

    print(f"Reading pixel weights from {pixels_file} ...", file=sys.stderr)
    weight_lookup, bead_coords = read_pixels(pixels_file)

    print(f"Reading significant pairs from {sig_file} ...", file=sys.stderr)
    sig_pairs = read_pair_file(sig_file, has_value=True)

    print(f"Reading known loop pairs from {loop_file} ...", file=sys.stderr)
    loop_pairs = read_pair_file(loop_file, has_value=False)

    merged_pairs = sig_pairs | loop_pairs
    overlap = sig_pairs & loop_pairs

    print(f"  sig pairs:    {len(sig_pairs)}", file=sys.stderr)
    print(f"  loop pairs:   {len(loop_pairs)}", file=sys.stderr)
    print(f"  overlap:      {len(overlap)}  (already in sig file)", file=sys.stderr)
    print(f"  merged total: {len(merged_pairs)}", file=sys.stderr)

    # ---- attach weight: loop pairs get the real pixel-count weight,
    # sig-only pairs (significant but not a known loop) get a fixed
    # DEFAULT_WEIGHT instead of their pixel count, but are still written
    # as edges. ----
    edges = defaultdict(list)  # bead_id -> list of (target_id, weight)
    missing_weight = []
    n_loop_edges = 0
    n_sig_only_edges = 0

    for key in merged_pairs:
        is_loop = key in loop_pairs
        if is_loop:
            w = weight_lookup.get(key)
            if w is None:
                missing_weight.append(key)
                continue
            n_loop_edges += 1
        else:
            w = DEFAULT_WEIGHT
            n_sig_only_edges += 1

        (s1, st1, en1), (s2, st2, en2) = unpack_pair(key)
        id1 = bead_id(s1, st1, en1)
        id2 = bead_id(s2, st2, en2)
        edges[id1].append((id2, w))
        edges[id2].append((id1, w))

    if missing_weight:
        print(f"WARNING: {len(missing_weight)} loop pair(s) had no matching "
              f"entry in {pixels_file} and were skipped:", file=sys.stderr)
        for key in missing_weight:
            (s1, st1, en1), (s2, st2, en2) = unpack_pair(key)
            print(f"  {s1}:{st1}-{en1}  {s2}:{st2}-{en2}", file=sys.stderr)

    # ---- build beads from the ACTUAL coordinates observed in the pixels
    # file (per chromosome, sorted by start position). This guarantees
    # every bead any edge could reference actually gets written -- unlike
    # floor-division tiling, which drops partial/telomere-extended end bins. ----
    chroms = sorted(bead_coords.keys(), key=chrom_sort_key)
    beads = []
    for seqid in chroms:
        for start, end in sorted(bead_coords[seqid]):
            beads.append((seqid, start, end))

    # ---- write gtrack ----
    with open(out_file, "w") as f:
        f.write("##gtrack version: 1.0\n")
        f.write("##track type: linked segments\n")
        f.write("###seqid\tstart\tend\tid\tedges\n")
        for s, st, en in beads:
            bid = bead_id(s, st, en)
            if bid in edges:
                seen = {}
                for tgt, w in edges[bid]:
                    seen[tgt] = w  # de-dup, last write wins if duplicated
                edges_field = ";".join(
                    f"{tgt}={w}" if isinstance(w, str) else f"{tgt}={w:g}"
                    for tgt, w in seen.items()
                )
            else:
                edges_field = "."
            f.write(f"{s}\t{st}\t{en}\t{bid}\t{edges_field}\n")

    n_edges_written = sum(len(v) for v in edges.values()) // 2
    print(f"\nWrote {out_file}", file=sys.stderr)
    print(f"Chromosomes: {len(chroms)}", file=sys.stderr)
    print(f"Beads total: {len(beads)}", file=sys.stderr)
    print(f"Edges written: {n_edges_written} total "
          f"({n_loop_edges} loop edges w/ pixel weight, "
          f"{n_sig_only_edges} sig-only edges w/ default weight={DEFAULT_WEIGHT}, "
          f"{len(missing_weight)} loop pairs skipped for missing pixel weight)", file=sys.stderr)


if __name__ == "__main__":
    main()
