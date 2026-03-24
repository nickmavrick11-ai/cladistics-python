#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Convert an ordered-state PHYLIP matrix into one Newick tree per character.

This follows the literal logic described in Zach's PDF note:
- state 0 stays at the outer/root level
- positive observed states are nested in ascending order
- taxa sharing a state form a clade `(A,B,...)`
- a singleton positive state is inserted as just `A`
- missing values `?` (and `-`) are omitted
- one tree is written per character, in input taxon order

Example:
    A 3
    B 3
    C 2
    D 2
    E 1
    F 1
    G 0
    O 0
becomes
    (O,G,((E,F),((C,D),((A,B)))));
"""

# Python 2.7 compatibility
from __future__ import print_function, unicode_literals, division, absolute_import

import argparse
import os
import re


MISSING = {"?", "-"}


# Replaces @dataclass PhylipMatrix
class PhylipMatrix(object):
    def __init__(self, taxa, sequences):
        self.taxa = taxa
        self.sequences = sequences

    @property
    def ntax(self):
        return len(self.taxa)

    @property
    def nchar(self):
        return len(self.sequences[0]) if self.sequences else 0


def _read_file(path):
    """Read a file and return its text content. Replaces Path.read_text()."""
    with open(str(path), 'r') as f:
        return f.read()


def _write_file(path, text):
    """Write text to a file. Replaces Path.write_text()."""
    with open(str(path), 'w') as f:
        f.write(text)


def _path_with_suffix(path, suffix):
    """Return path with a new extension. Replaces Path.with_suffix()."""
    base = os.path.splitext(str(path))[0]
    return base + suffix


def _clean_seq_chunk(text):
    """Remove all internal whitespace from a PHYLIP sequence chunk."""
    return re.sub(r"\s+", "", text)


def read_phylip(path):
    """Read a sequential or lightly interleaved PHYLIP file.

    Assumptions:
    - first non-empty line is `ntax nchar`
    - first block contains one line per taxon with: name + sequence chunk
    - later blocks may contain either just sequence chunks in taxon order,
      or repeated `name + chunk` lines
    - taxon names contain no spaces
    """
    lines = [line.rstrip("\n") for line in _read_file(path).splitlines()]
    lines = [line for line in lines if line.strip()]
    if not lines:
        raise ValueError("Empty PHYLIP file")

    header = lines[0].split()
    if len(header) < 2:
        raise ValueError("First PHYLIP line must contain: ntax nchar")
    ntax = int(header[0])
    nchar = int(header[1])

    taxa = []
    chunks = []

    idx = 1
    for _ in range(ntax):
        if idx >= len(lines):
            raise ValueError("PHYLIP ended before all taxa were read")
        # maxsplit=1 as positional arg for Python 2.7 compatibility
        parts = lines[idx].strip().split(None, 1)
        if len(parts) < 2:
            raise ValueError(
                "Taxon line is missing sequence data: {0!r}".format(lines[idx])
            )
        name, seq_part = parts[0], _clean_seq_chunk(parts[1])
        taxa.append(name)
        chunks.append([seq_part])
        idx += 1

    known = set(taxa)
    row = 0
    while any(len("".join(piece_list)) < nchar for piece_list in chunks):
        if idx >= len(lines):
            break
        raw = lines[idx].strip()
        idx += 1
        if not raw:
            continue

        parts = raw.split(None, 1)
        if parts[0] in known and len(parts) > 1:
            name = parts[0]
            seq_part = _clean_seq_chunk(parts[1])
            row = taxa.index(name)
            chunks[row].append(seq_part)
            row = (row + 1) % ntax
        else:
            seq_part = _clean_seq_chunk(raw)
            chunks[row].append(seq_part)
            row = (row + 1) % ntax

    sequences = ["".join(piece_list) for piece_list in chunks]
    for name, seq in zip(taxa, sequences):
        if len(seq) != nchar:
            raise ValueError(
                "Taxon {0!r} has sequence length {1}, expected {2}".format(
                    name, len(seq), nchar)
            )

    return PhylipMatrix(taxa=taxa, sequences=sequences)


def _format_bucket(taxa, state):
    """Format taxa occupying one state bucket.

    State 0 is *not* parenthesized.
    Positive states are parenthesized only when they contain >1 taxa.
    """
    if not taxa:
        raise ValueError("Cannot format empty state bucket {0!r}".format(state))
    if state == "0":
        return ",".join(taxa)
    if len(taxa) == 1:
        return taxa[0]
    return "({0})".format(",".join(taxa))


def _positive_chain(state_order, buckets):
    """Build the nested positive-state part.

    Example:
        states ["1","2","3"] -> ((E,F),((C,D),((A,B))))
        states ["3"] -> ((A,B))
    """
    head = state_order[0]
    head_repr = _format_bucket(buckets[head], head)
    if len(state_order) == 1:
        return "({0})".format(head_repr)
    return "({0},{1})".format(head_repr, _positive_chain(state_order[1:], buckets))


def character_to_newick(taxa, states, outgroup_name="O"):
    """Convert one character column into a Newick string."""
    if len(taxa) != len(states):
        raise ValueError("taxa/states length mismatch")

    buckets = {}
    for taxon, state in zip(taxa, states):
        if state in MISSING:
            continue
        if state not in buckets:
            buckets[state] = []
        buckets[state].append(taxon)

    if not buckets:
        raise ValueError("Character is all missing values; no tree can be built")

    def state_key(s):
        return (0, int(s)) if s.isdigit() else (1, s)

    positive_states = sorted((s for s in buckets if s != "0"), key=state_key)

    zero_bucket = list(buckets.get("0", []))
    if outgroup_name is not None and outgroup_name in zero_bucket:
        zero_bucket = [outgroup_name] + [t for t in zero_bucket if t != outgroup_name]
    zero_repr = ",".join(zero_bucket)

    if positive_states:
        pos_expr = _positive_chain(positive_states, buckets)
        if zero_repr:
            return "({0},{1});".format(zero_repr, pos_expr)
        return "{0};".format(pos_expr)

    if zero_repr:
        return "({0});".format(zero_repr)

    # logically unreachable because buckets is non-empty and positive_states is empty
    raise RuntimeError("Unexpected empty tree")


def matrix_to_trees(matrix, outgroup_name="O"):
    columns = zip(*matrix.sequences)
    return [
        character_to_newick(matrix.taxa, list(col), outgroup_name=outgroup_name)
        for col in columns
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Input PHYLIP file")
    parser.add_argument(
        "output",
        nargs="?",
        help="Output .tre file (default: input stem + .tre)",
    )
    parser.add_argument(
        "--outgroup",
        default="O",
        help="Taxon name to print first inside the state-0 bucket (default: O)",
    )
    parser.add_argument(
        "--no-outgroup-priority",
        action="store_true",
        help="Keep state-0 taxa in plain input order",
    )
    args = parser.parse_args()

    input_path = args.input
    output_path = args.output if args.output else _path_with_suffix(input_path, ".tre")

    matrix = read_phylip(input_path)
    outgroup_name = None if args.no_outgroup_priority else args.outgroup
    trees = matrix_to_trees(matrix, outgroup_name=outgroup_name)
    _write_file(output_path, "\n".join(trees) + "\n")

    print("Read {0} taxa x {1} characters".format(matrix.ntax, matrix.nchar))
    print("Wrote {0} trees to {1}".format(len(trees), output_path))


if __name__ == "__main__":
    main()
