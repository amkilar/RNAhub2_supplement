#!/usr/bin/env python3
"""Cut a one-sequence Stockholm file with individual SS down to a region.

usage: restrict_region.py <in.sto> <start> <end> > out.sto

start and end are 1-based positions in the full sequence, both included.
A pair is kept only if both residues are in the region. Pairs with one residue
outside are removed, so the structure stays balanced after the cut.
"""
import collections
import sys

OPEN, CLOSE = "<([{", {">": "<", ")": "(", "]": "[", "}": "{"}


def read_one(path):
    name, seq, ss = None, "", ""
    for line in open(path):
        fields = line.split()
        if line.startswith("#=GR") and fields[2] == "SS":
            ss += fields[3]
        elif line.startswith("#") or line.startswith("//") or not line.strip():
            continue
        else:
            name = fields[0]
            seq += fields[1]
    return name, seq, ss


def pairs_from_wuss(ss):
    stacks, pairs = collections.defaultdict(list), []
    for i, c in enumerate(ss):
        if c in OPEN or (c.isalpha() and c.isupper()):
            stacks[c].append(i)
        elif c in CLOSE:
            pairs.append((stacks[CLOSE[c]].pop(), i))
        elif c.isalpha() and c.islower():
            pairs.append((stacks[c.upper()].pop(), i))
    return pairs


def main(path, start, end):
    name, seq, ss = read_one(path)
    lo, hi = start - 1, end  # 0-based, half open
    out = ["."] * len(ss)
    pairs = pairs_from_wuss(ss)
    kept = 0
    for i, j in pairs:
        if lo <= i and j < hi:
            out[i], out[j] = ss[i], ss[j]
            kept += 1
    print(f"{path}: kept {kept}/{len(pairs)} pairs in {start}-{end}", file=sys.stderr)
    base = name.split("/")[0]
    new = f"{base}/{start}-{end}"
    print(f"# STOCKHOLM 1.0\n\n{new} {seq[lo:hi]}\n#=GR {new} SS {''.join(out[lo:hi])}\n//")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
