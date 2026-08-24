import sys, re

def parse_stockholm(path, seqname_prefix, extra_tracks=()):
    """Concatenate a target sequence's rows and the SS_cons (+ extra track) rows across all blocks."""
    seq_parts = []
    ss_parts = []
    extra_parts = {t: [] for t in extra_tracks}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(seqname_prefix) and not line.startswith("#"):
                parts = line.split(None, 1)
                if len(parts) == 2:
                    seq_parts.append(parts[1])
            elif line.startswith("#=GC "):
                parts = line.split(None, 2)
                if len(parts) == 3:
                    if parts[1] == "SS_cons":
                        ss_parts.append(parts[2])
                    elif parts[1] in extra_parts:
                        extra_parts[parts[1]].append(parts[2])
    seq = "".join(seq_parts)
    ss = "".join(ss_parts)
    extras = {t: "".join(v) for t, v in extra_parts.items()}
    if len(seq) != len(ss):
        raise ValueError(f"length mismatch in {path}: seq={len(seq)} ss={len(ss)}")
    for t, v in extras.items():
        if v and len(v) != len(seq):
            raise ValueError(f"length mismatch in {path} track {t}: seq={len(seq)} ss={len(v)}")
    return seq, ss, extras

OPEN2CLOSE = {
    '<': '>', '(': ')', '[': ']', '{': '}',
}
# pseudoknot letters: uppercase open, lowercase close
for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ":
    OPEN2CLOSE[c] = c.lower()

CLOSE2OPEN = {v: k for k, v in OPEN2CLOSE.items()}

GAP_CHARS = set(".-~")

def extract_pairs(ss):
    """Return list of (i,j) 0-based column index pairs using WUSS-style bracket matching."""
    stacks = {}
    pairs = []
    for idx, c in enumerate(ss):
        if c in OPEN2CLOSE:
            stacks.setdefault(c, []).append(idx)
        elif c in CLOSE2OPEN:
            opench = CLOSE2OPEN[c]
            if stacks.get(opench):
                i = stacks[opench].pop()
                pairs.append((i, idx))
    return pairs

def project_individual(seq, ss):
    """Given full alignment row (seq) and consensus/annotated ss string of same length,
    zero out pairs where either partner column is a gap in seq, then strip gap columns."""
    pairs = extract_pairs(ss)
    ss_list = list(ss)
    for i, j in pairs:
        if seq[i] in GAP_CHARS or seq[j] in GAP_CHARS:
            ss_list[i] = '.'
            ss_list[j] = '.'
    # strip columns where seq has a gap
    new_seq = []
    new_ss = []
    for c, s in zip(seq, ss_list):
        if c in GAP_CHARS:
            continue
        new_seq.append(c.upper())
        new_ss.append(s)
    return "".join(new_seq), "".join(new_ss)

def write_single_seq_stockholm(path, name, seq, ss):
    with open(path, "w") as fh:
        fh.write("# STOCKHOLM 1.0\n\n")
        fh.write(f"{name}    {seq}\n")
        fh.write(f"#=GR {name} SS    {ss}\n")
        fh.write("//\n")

if __name__ == "__main__":
    trusted_in, trusted_prefix, test_in, test_prefix, out_trusted, out_test = sys.argv[1:7]

    tseq, tss, _ = parse_stockholm(trusted_in, trusted_prefix)
    tseq_i, tss_i = project_individual(tseq, tss)
    write_single_seq_stockholm(out_trusted, "elegans_RNaseP", tseq_i, tss_i)

    xseq, xss, _ = parse_stockholm(test_in, test_prefix)
    xseq_i, xss_i = project_individual(xseq, xss)
    write_single_seq_stockholm(out_test, "elegans_RNaseP", xseq_i, xss_i)

    print("trusted: len=%d npairs=%d" % (len(tseq_i), sum(1 for c in tss_i if c in OPEN2CLOSE)))
    print("test:    len=%d npairs=%d" % (len(xseq_i), sum(1 for c in xss_i if c in OPEN2CLOSE)))
    if tseq_i != xseq_i:
        print("WARNING: underlying nucleotide sequences differ between trusted and test!")
        print("trusted seq:", tseq_i)
        print("test    seq:", xseq_i)
