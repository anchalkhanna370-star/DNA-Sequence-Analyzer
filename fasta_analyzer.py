#!/usr/bin/env python3
"""Analyze DNA records in a FASTA file using only Python's standard library."""

import argparse
from collections import Counter
from pathlib import Path

DNA_SYMBOLS = set("ACGTNRYKMSWBDHV")


def parse_fasta(file_path):
    """Read all FASTA records and return (header, sequence) pairs."""
    records = []
    header = None
    parts = []

    with open(file_path, "r", encoding="utf-8") as fasta:
        for line_no, line in enumerate(fasta, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts)))
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header at line {line_no}")
                parts = []
            else:
                if header is None:
                    raise ValueError(
                        f"Sequence text before first FASTA header at line {line_no}"
                    )
                parts.append("".join(line.split()).upper())

    if header is not None:
        records.append((header, "".join(parts)))
    return records


def analyze_sequence(header, sequence):
    if not sequence:
        raise ValueError(f"Sequence '{header}' is empty.")

    invalid = sorted(set(sequence) - DNA_SYMBOLS)
    if invalid:
        raise ValueError(
            f"Sequence '{header}' contains invalid DNA symbols: {', '.join(invalid)}"
        )

    counts = Counter(sequence)
    canonical_count = sum(counts[base] for base in "ATGC")
    gc_count = counts["G"] + counts["C"]
    gc_percent = gc_count / canonical_count * 100 if canonical_count else 0.0

    return {
        "header": header,
        "length": len(sequence),
        "counts": counts,
        "gc_count": gc_count,
        "gc_percent": gc_percent,
        "canonical_count": canonical_count,
    }


def create_report(input_file, results):
    lines = [
        "DNA FASTA SEQUENCE ANALYSIS",
        f"Input file: {input_file}",
        f"Number of sequences: {len(results)}",
        "-" * 64,
    ]

    for number, item in enumerate(results, start=1):
        c = item["counts"]
        lines.extend([
            f"\nSequence {number}: {item['header']}",
            f"Sequence length: {item['length']} bases",
            f"GC content: {item['gc_percent']:.2f}%",
            f"Nucleotide counts: A={c['A']}, T={c['T']}, G={c['G']}, C={c['C']}, N={c['N']}",
            f"GC bases: {item['gc_count']}",
            f"Canonical bases used for GC calculation: {item['canonical_count']}",
        ])
        ambiguous = {key: c[key] for key in sorted(DNA_SYMBOLS - set("ATGCN")) if c[key]}
        lines.append(f"Other IUPAC ambiguous bases: {ambiguous if ambiguous else 'None'}")

        if item["canonical_count"]:
            percentages = [
                f"{base}={c[base] / item['canonical_count'] * 100:.2f}%"
                for base in "ATGC"
            ]
            lines.append("A/T/G/C composition: " + ", ".join(percentages))
        else:
            lines.append("A/T/G/C composition: unavailable")

    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(
        description="Calculate length, GC content and nucleotide composition from FASTA."
    )
    parser.add_argument("fasta_file", help="Path to a DNA FASTA file")
    parser.add_argument(
        "-o", "--output", default="analysis_output.txt",
        help="Report filename (default: analysis_output.txt)"
    )
    args = parser.parse_args()

    path = Path(args.fasta_file)
    if not path.is_file():
        parser.error(f"Input file does not exist: {path}")

    records = parse_fasta(path)
    if not records:
        parser.error("No FASTA records found.")

    results = [analyze_sequence(header, seq) for header, seq in records]
    report = create_report(path.name, results)
    print(report, end="")
    Path(args.output).write_text(report, encoding="utf-8")
    print(f"Report saved to: {args.output}")


if __name__ == "__main__":
    main()
