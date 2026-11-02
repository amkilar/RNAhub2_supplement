#!/usr/bin/env python3
"""Project a consensus structure onto a query that was aligned with cmalign --noss --mapali.

usage: project_ss.py <structure.sto> <query_alignment.sto> <query_name> > test.sto

structure.sto        alignment holding #=GC SS_cons (e.g. infernal.sto, or the CaCoFold .sto)
query_alignment.sto  cmalign --noss --mapali output: the same hits plus the query
"""
import collections
import sys

GAP = set(".-~_")
OPEN, CLOSE = "<([{", {">": "<", ")": "(", "]": "[", "}": "{"}


def read_sto(path):
    seqs, gc = collections.OrderedDict(), collections.OrderedDict()
    for line in open(path):
        if line.startswith("#=GC"):
            _, tag, val = line.split()
            gc[tag] = gc.get(tag, "") + val
        elif line.startswith("#") or line.startswith("//") or not line.strip():
            continue
        else:
            name, val = line.split()
            seqs[name] = seqs.get(name, "") + val
    return seqs, gc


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


def norm(name):
    # R-scape rewrites "." and "/" in sequence names as "_"
    return name.replace(".", "_").replace("/", "_")


def residue_cols(aligned):
    return [i for i, c in enumerate(aligned) if c not in GAP]


def main(struct_path, query_path, qname):
    orig, gc = read_sto(struct_path)
    new, _ = read_sto(query_path)
    query = new[qname]

    # alignment column -> 0-based query position
    q_at, pos = {}, 0
    for c, ch in enumerate(query):
        if ch not in GAP:
            q_at[c] = pos
            pos += 1

    # original column -> new column, with the shared hits as anchors
    by_norm = {norm(k): v for k, v in new.items()}
    votes = collections.defaultdict(collections.Counter)
    for name, seq in orig.items():
        other = by_norm[norm(name)]
        a, b = residue_cols(seq), residue_cols(other)
        if [seq[i].upper() for i in a] != [other[i].upper() for i in b]:
            sys.exit(f"residues differ between alignments for {name}")
        for ca, cb in zip(a, b):
            votes[ca][cb] += 1
    cmap = {c: q_at[v.most_common(1)[0][0]] for c, v in votes.items()
            if v.most_common(1)[0][0] in q_at}

    ss = ["."] * pos
    all_pairs = pairs_from_wuss(gc["SS_cons"])
    kept = 0
    for i, j in all_pairs:
        if i in cmap and j in cmap and ss[cmap[i]] == "." and ss[cmap[j]] == ".":
            lo, hi = sorted((cmap[i], cmap[j]))
            ss[lo], ss[hi] = "<", ">"
            kept += 1
    print(f"projected {kept}/{len(all_pairs)} pairs onto {pos} nt", file=sys.stderr)

    seq = "".join(ch for ch in query if ch not in GAP)
    print(f"# STOCKHOLM 1.0\n\n{qname} {seq}\n#=GR {qname} SS {''.join(ss)}\n//")


if __name__ == "__main__":
    main(*sys.argv[1:4])
