#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Convert an aligned DNA subsequence into one outgroup-anchored Newick tree per site.

The input can be PHYLIP or FASTA. For each sequence position:
- the outgroup's base is treated as the root/state-0 base
- taxa sharing that base stay at the outer/root level
- each distinct non-outgroup base is assigned a derived state number in
  first-appearance order and nested by the same ordered-state logic as the
  original cladistics script
- missing or ambiguous DNA symbols are omitted from that site's tree
- if the outgroup base is missing, the site is skipped by default
- use `--fallback-root-if-outgroup-missing` to reuse the first observed base

A `.tre` file is written with one Newick tree per valid position, and a TSV
sidecar report is written by default so each site is auditable, including skips.
"""

# Python 2.7 compatibility
from __future__ import print_function, unicode_literals, division, absolute_import

import argparse
import re
import sys
import os

MISSING = {"?", "-"}
DNA_BASES = {"A", "C", "G", "T", "U"}
DNA_AMBIGUOUS = {"N", "X", "R", "Y", "S", "W", "K", "M", "B", "D", "H", "V"}


# Replaces @dataclass SequenceMatrix
class SequenceMatrix(object):
    def __init__(self, taxa, sequences):
        self.taxa = taxa
        self.sequences = sequences

    @property
    def ntax(self):
        return len(self.taxa)

    @property
    def nchar(self):
        return len(self.sequences[0]) if self.sequences else 0


# Replaces @dataclass SiteResult
class SiteResult(object):
    def __init__(self, position, status, reason="", newick="",
                 root_base=None, root_base_inferred=False,
                 state_labels=None, base_groups=None):
        self.position = position
        self.status = status
        self.reason = reason
        self.newick = newick
        self.root_base = root_base
        self.root_base_inferred = root_base_inferred
        self.state_labels = state_labels if state_labels is not None else {}
        self.base_groups = base_groups if base_groups is not None else {}


def _read_file(path):
    """Read a file and return its text content. Replaces Path.read_text()."""
    with open(str(path), 'r') as f:
        return f.read()


def _write_file(path, text):
    """Write text to a file. Replaces Path.write_text()."""
    with open(str(path), 'w') as f:
        f.write(text)


def _path_stem(path):
    """Return filename without extension. Replaces Path.stem."""
    return os.path.splitext(os.path.basename(str(path)))[0]


def _path_with_suffix(path, suffix):
    """Return path with a new extension. Replaces Path.with_suffix()."""
    base = os.path.splitext(str(path))[0]
    return base + suffix


def _path_with_name(path, name):
    """Return path with a new filename. Replaces Path.with_name()."""
    return os.path.join(os.path.dirname(str(path)), name)


def _clean_seq_chunk(text):
    return re.sub(r"\s+", "", text)


def detect_input_format(path):
    for raw in _read_file(path).splitlines():
        stripped = raw.strip()
        if not stripped:
            continue
        return "fasta" if stripped.startswith(">") else "phylip"
    raise ValueError("Empty input file")


def read_phylip(path):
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
        # maxsplit=1 is supported in Python 2.7 as a positional arg
        parts = lines[idx].strip().split(None, 1)
        if len(parts) < 2:
            raise ValueError("Taxon line is missing sequence data: {0!r}".format(lines[idx]))
        taxa.append(parts[0])
        chunks.append([_clean_seq_chunk(parts[1])])
        idx += 1

    name_to_index = {name: i for i, name in enumerate(taxa)}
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
            row = name_to_index[parts[0]]
            chunks[row].append(_clean_seq_chunk(parts[1]))
            row = (row + 1) % ntax
        else:
            chunks[row].append(_clean_seq_chunk(raw))
            row = (row + 1) % ntax

    sequences = ["".join(piece_list) for piece_list in chunks]
    for name, seq in zip(taxa, sequences):
        if len(seq) != nchar:
            raise ValueError(
                "Taxon {0!r} has sequence length {1}, expected {2}".format(name, len(seq), nchar)
            )

    return SequenceMatrix(taxa=taxa, sequences=sequences)


def read_fasta(path):
    taxa = []
    sequences = []
    current_name = None
    current_chunks = []

    for raw in _read_file(path).splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_name is not None:
                taxa.append(current_name)
                sequences.append("".join(current_chunks))
            current_name = line[1:].strip()
            if not current_name:
                raise ValueError("FASTA header is missing a sample name")
            current_chunks = []
            continue
        if current_name is None:
            raise ValueError("FASTA sequence data appeared before the first header")
        current_chunks.append(_clean_seq_chunk(line))

    if current_name is not None:
        taxa.append(current_name)
        sequences.append("".join(current_chunks))

    if not taxa:
        raise ValueError("Empty FASTA file")

    nchar = len(sequences[0])
    for name, seq in zip(taxa, sequences):
        if len(seq) != nchar:
            raise ValueError(
                "Taxon {0!r} has sequence length {1}, expected {2}".format(name, len(seq), nchar)
            )

    return SequenceMatrix(taxa=taxa, sequences=sequences)


def read_alignment(path, input_format="auto"):
    resolved = detect_input_format(path) if input_format == "auto" else input_format
    if resolved == "phylip":
        return read_phylip(path)
    if resolved == "fasta":
        return read_fasta(path)
    raise ValueError("Unsupported input format: {0}".format(resolved))


def slice_matrix(matrix, start, end):
    if matrix.nchar == 0:
        return matrix

    stop = matrix.nchar if end is None else end
    if start < 1 or stop < start or stop > matrix.nchar:
        raise ValueError(
            "Invalid subsequence bounds: start={0}, end={1}, length={2}".format(
                start, stop, matrix.nchar)
        )

    lo = start - 1
    hi = stop
    return SequenceMatrix(
        taxa=list(matrix.taxa),
        sequences=[seq[lo:hi] for seq in matrix.sequences],
    )


def normalize_dna_base(base):
    upper = base.upper()
    if upper == "U":
        return "T"
    if upper in DNA_BASES:
        return upper
    if upper in DNA_AMBIGUOUS or upper in MISSING:
        return "?"
    return "?"


def quote_newick_label(label):
    if re.search(r"[\s\(\)\[\]:;,\x27\"]", label):
        return "'" + label.replace("'", "''") + "'"
    return label


def _format_bucket(taxa, state):
    if not taxa:
        raise ValueError("Cannot format empty state bucket {0!r}".format(state))
    safe = [quote_newick_label(taxon) for taxon in taxa]
    if state == "0":
        return ",".join(safe)
    if len(safe) == 1:
        return safe[0]
    return "({0})".format(",".join(safe))


def _positive_chain(state_order, buckets):
    head = state_order[0]
    head_repr = _format_bucket(buckets[head], head)
    if len(state_order) == 1:
        return head_repr if head_repr.startswith("(") else "({0})".format(head_repr)
    return "({0},{1})".format(head_repr, _positive_chain(state_order[1:], buckets))


def character_to_newick(taxa, states, outgroup_name):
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

    positive_states = sorted((s for s in buckets if s != "0"), key=int)
    zero_bucket = list(buckets.get("0", []))
    if outgroup_name is not None and outgroup_name in zero_bucket:
        zero_bucket = [outgroup_name] + [t for t in zero_bucket if t != outgroup_name]
    zero_repr = _format_bucket(zero_bucket, "0") if zero_bucket else ""

    if positive_states:
        pos_expr = _positive_chain(positive_states, buckets)
        if zero_repr:
            return "({0},{1});".format(zero_repr, pos_expr)
        return "{0};".format(pos_expr)

    if zero_repr:
        return "({0});".format(zero_repr)

    raise RuntimeError("Unexpected empty tree")


def _first_observed_base(bases):
    for base in bases:
        if base not in MISSING:
            return base
    return None


def dna_column_to_site_result(taxa, bases, outgroup_name, position,
                               fallback_root_if_outgroup_missing):
    normalized = [normalize_dna_base(base) for base in bases]

    if outgroup_name not in taxa:
        raise ValueError("Outgroup taxon {0!r} was not found in the input".format(outgroup_name))

    out_idx = taxa.index(outgroup_name)
    outgroup_base = normalized[out_idx]
    observed_base = _first_observed_base(normalized)
    root_base_inferred = False

    if observed_base is None:
        return SiteResult(
            position=position,
            status="skipped",
            reason="all_missing",
        )

    if outgroup_base in MISSING:
        if not fallback_root_if_outgroup_missing:
            return SiteResult(
                position=position,
                status="skipped",
                reason="outgroup_missing",
            )
        root_base = observed_base
        root_base_inferred = True
    else:
        root_base = outgroup_base

    base_to_state = {root_base: "0"}
    state_labels = {"0": root_base}
    base_groups = {}
    next_state = 1

    for taxon, base in zip(taxa, normalized):
        if base in MISSING:
            continue
        if base not in base_to_state:
            state = str(next_state)
            base_to_state[base] = state
            state_labels[state] = base
            next_state += 1
        if base not in base_groups:
            base_groups[base] = []
        base_groups[base].append(taxon)

    ordered_states = [
        "?" if base in MISSING else base_to_state[base]
        for base in normalized
    ]
    newick = character_to_newick(taxa, ordered_states, outgroup_name=outgroup_name)
    return SiteResult(
        position=position,
        status="ok",
        newick=newick,
        root_base=root_base,
        root_base_inferred=root_base_inferred,
        state_labels=state_labels,
        base_groups=base_groups,
    )


def matrix_to_site_results(matrix, outgroup_name, start_position,
                            fallback_root_if_outgroup_missing, strict):
    results = []
    for offset, column in enumerate(zip(*matrix.sequences)):
        position = start_position + offset
        result = dna_column_to_site_result(
            matrix.taxa,
            list(column),
            outgroup_name=outgroup_name,
            position=position,
            fallback_root_if_outgroup_missing=fallback_root_if_outgroup_missing,
        )
        if strict and result.status != "ok":
            raise ValueError("Position {0} skipped: {1}".format(position, result.reason))
        results.append(result)
    return results


def default_report_path(output_path):
    stem = _path_stem(output_path)
    return _path_with_name(output_path, "{0}.groups.tsv".format(stem))


def write_report(path, results):
    rows = ["position\tstatus\treason\troot_base\troot_base_inferred\tstate_map\tgroups\tnewick"]
    for result in results:
        state_map = ", ".join(
            "{0}={1}".format(state, base)
            for state, base in sorted(result.state_labels.items(), key=lambda item: int(item[0]))
        )
        groups = " | ".join(
            "{0}={1}".format(base, ",".join(quote_newick_label(taxon) for taxon in taxa))
            for base, taxa in result.base_groups.items()
        )
        rows.append(
            "\t".join(
                [
                    str(result.position),
                    result.status,
                    result.reason,
                    result.root_base or "",
                    "yes" if result.root_base_inferred else "no",
                    state_map,
                    groups,
                    result.newick,
                ]
            )
        )
    _write_file(path, "\n".join(rows) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Input PHYLIP or FASTA alignment")
    parser.add_argument(
        "output",
        nargs="?",
        help="Output .tre file (default: input stem + .tre)",
    )
    parser.add_argument(
        "--input-format",
        choices=["auto", "phylip", "fasta"],
        default="auto",
        help="Input format (default: auto-detect)",
    )
    parser.add_argument(
        "--outgroup",
        default="O",
        help="Outgroup taxon name (default: O)",
    )
    parser.add_argument(
        "--start",
        type=int,
        default=1,
        help="1-based inclusive subsequence start (default: 1)",
    )
    parser.add_argument(
        "--end",
        type=int,
        help="1-based inclusive subsequence end (default: full length)",
    )
    parser.add_argument(
        "--report",
        help="Optional TSV report path (default: output stem + .groups.tsv)",
    )
    parser.add_argument(
        "--no-report",
        action="store_true",
        help="Skip writing the TSV grouping report",
    )
    parser.add_argument(
        "--fallback-root-if-outgroup-missing",
        action="store_true",
        help="Use the first observed base when the outgroup is missing at a site",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Abort if any site is skipped",
    )
    args = parser.parse_args()

    input_path = args.input
    output_path = args.output if args.output else _path_with_suffix(input_path, ".tre")

    matrix = read_alignment(input_path, input_format=args.input_format)
    sliced = slice_matrix(matrix, args.start, args.end)
    results = matrix_to_site_results(
        sliced,
        outgroup_name=args.outgroup,
        start_position=args.start,
        fallback_root_if_outgroup_missing=args.fallback_root_if_outgroup_missing,
        strict=args.strict,
    )

    valid_results = [result for result in results if result.status == "ok"]
    tree_text = "\n".join(result.newick for result in valid_results)
    _write_file(output_path, "{0}\n".format(tree_text) if tree_text else "")

    report_path = None
    if args.report:
        report_path = args.report
    elif not args.no_report:
        report_path = default_report_path(output_path)

    if report_path is not None:
        write_report(report_path, results)

    skipped = [result for result in results if result.status != "ok"]
    end_position = args.start + sliced.nchar - 1 if sliced.nchar else args.start - 1
    print("Read {0} taxa x {1} sites".format(matrix.ntax, matrix.nchar))
    print("Processed positions {0}-{1}".format(args.start, end_position))
    print("Wrote {0} trees to {1}".format(len(valid_results), output_path))
    if report_path is not None:
        print("Wrote grouping report to {0}".format(report_path))
    if skipped:
        summary = ", ".join("{0}:{1}".format(result.position, result.reason) for result in skipped)
        print("Skipped {0} site(s): {1}".format(len(skipped), summary), file=sys.stderr)


if __name__ == "__main__":
    main()
