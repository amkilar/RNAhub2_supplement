#!/usr/bin/env python3

from __future__ import annotations

import argparse
from collections import OrderedDict
from pathlib import Path


GAP_CHARS = "-."
UNSTRUCTURED = ".-_:,~"
OPEN_TO_CLOSE = {"<": ">", "(": ")", "[": "]", "{": "}"}
CLOSE_TO_OPEN = {v: k for k, v in OPEN_TO_CLOSE.items()}


def parse_stockholm(path: Path):
    lines = path.read_text().splitlines()
    seq_chunks: dict[str, list[str]] = {}
    gc_chunks: OrderedDict[str, list[str]] = OrderedDict()

    for line in lines:
        if not line or line == "//" or line.startswith("# STOCKHOLM"):
            continue
        if line.startswith("#=GC "):
            parts = line.split()
            if len(parts) >= 3:
                gc_chunks.setdefault(parts[1], []).append(parts[2])
            continue
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) >= 2:
            seq_chunks.setdefault(parts[0], []).append(parts[1])

    seqs = {name: "".join(chunks) for name, chunks in seq_chunks.items()}
    gcs = OrderedDict((tag, "".join(chunks)) for tag, chunks in gc_chunks.items())
    return lines, seqs, gcs


def normalize_seq(seq: str) -> str:
    return "".join(ch.upper().replace("T", "U") for ch in seq if ch not in GAP_CHARS)


def wuss_pairs(ss: str) -> list[tuple[int, int, str, str]]:
    stacks = {k: [] for k in OPEN_TO_CLOSE}
    pairs: list[tuple[int, int, str, str]] = []

    for idx, ch in enumerate(ss, start=1):
        if ch in OPEN_TO_CLOSE:
            stacks[ch].append(idx)
        elif ch in CLOSE_TO_OPEN:
            opener = CLOSE_TO_OPEN[ch]
            if not stacks[opener]:
                raise ValueError(f"Unmatched closing {ch} at source column {idx}")
            left = stacks[opener].pop()
            pairs.append((left, idx, opener, ch))

    leftovers = [(ch, cols) for ch, cols in stacks.items() if cols]
    if leftovers:
        ch, cols = leftovers[0]
        raise ValueError(f"Unmatched opening {ch} at source columns {cols[:10]}")

    return pairs


def transferable_source_structure(source_seq: str, source_ss: str) -> list[str]:
    if len(source_seq) != len(source_ss):
        raise ValueError("Source sequence and source SS_cons have different lengths.")

    keep = [False] * len(source_ss)
    for left, right, _, _ in wuss_pairs(source_ss):
        if source_seq[left - 1] not in GAP_CHARS and source_seq[right - 1] not in GAP_CHARS:
            keep[left - 1] = True
            keep[right - 1] = True

    filtered = ["."] * len(source_ss)
    for i, ch in enumerate(source_ss):
        if ch in UNSTRUCTURED:
            filtered[i] = "."
        elif keep[i]:
            filtered[i] = ch
        else:
            filtered[i] = "."

    return filtered


def source_residue_structure(source_seq: str, source_ss: str) -> list[str]:
    filtered = transferable_source_structure(source_seq, source_ss)
    out: list[str] = []
    for base, struct in zip(source_seq, filtered):
        if base not in GAP_CHARS:
            out.append(struct)
    return out


def project_to_target(target_seq: str, residue_struct: list[str]) -> str:
    out: list[str] = []
    i = 0
    for base in target_seq:
        if base in GAP_CHARS:
            out.append(".")
        else:
            if i >= len(residue_struct):
                raise ValueError("Target anchor has more residues than source anchor.")
            out.append(residue_struct[i])
            i += 1
    if i != len(residue_struct):
        raise ValueError("Target anchor has fewer residues than source anchor.")
    return "".join(out)


def inject_ss_cons(lines: list[str], projected_ss: str) -> list[str]:
    block_width = None
    seq_start_col = None
    for line in lines:
        if line and not line.startswith("#"):
            parts = line.split()
            if len(parts) >= 2:
                block_width = len(parts[1])
                seq_start_col = line.index(parts[1])
                break
    if block_width is None:
        block_width = len(projected_ss)
    if seq_start_col is None:
        seq_start_col = 44

    prefix = "#=GC SS_cons".ljust(seq_start_col)
    out_lines: list[str] = []
    pos = 0
    in_block = False
    saw_sequence = False

    for line in lines:
        if line.startswith("#=GC SS_cons"):
            continue

        if line and not line.startswith("#"):
            in_block = True
            saw_sequence = True

        if line == "" and in_block and saw_sequence:
            chunk = projected_ss[pos : pos + block_width]
            out_lines.append(f"{prefix}{chunk}")
            pos += len(chunk)
            in_block = False
            saw_sequence = False

        if line == "//" and in_block and saw_sequence:
            chunk = projected_ss[pos : pos + block_width]
            out_lines.append(f"{prefix}{chunk}")
            pos += len(chunk)
            in_block = False
            saw_sequence = False

        out_lines.append(line)

    if pos != len(projected_ss):
        raise ValueError("Did not write the full projected SS_cons across the Stockholm blocks.")

    return out_lines


def main():
    parser = argparse.ArgumentParser(
        description="Map SS_cons onto an unchanged Stockholm alignment using one shared anchor sequence only."
    )
    parser.add_argument("target_sto", type=Path)
    parser.add_argument("source_sto", type=Path)
    parser.add_argument("anchor_id")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()

    target_lines, target_seqs, _ = parse_stockholm(args.target_sto)
    _, source_seqs, source_gcs = parse_stockholm(args.source_sto)

    if args.anchor_id not in target_seqs:
        raise SystemExit(f"Anchor ID not found in target alignment: {args.anchor_id}")
    if args.anchor_id not in source_seqs:
        raise SystemExit(f"Anchor ID not found in source alignment: {args.anchor_id}")
    if "SS_cons" not in source_gcs:
        raise SystemExit("Source alignment does not contain #=GC SS_cons.")

    target_anchor = target_seqs[args.anchor_id]
    source_anchor = source_seqs[args.anchor_id]
    source_ss = source_gcs["SS_cons"]

    if normalize_seq(target_anchor) != normalize_seq(source_anchor):
        raise SystemExit("Shared anchor sequences differ after removing gaps.")

    residue_struct = source_residue_structure(source_anchor, source_ss)
    projected_ss = project_to_target(target_anchor, residue_struct)

    # Validate the projected SS_cons is balanced.
    wuss_pairs(projected_ss)

    output_lines = inject_ss_cons(target_lines, projected_ss)
    args.output.write_text("\n".join(output_lines) + "\n")


if __name__ == "__main__":
    main()