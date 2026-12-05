#!/usr/bin/env python3
"""Keep only the 16 nuclear chromosomes from the NCBI S288C assembly."""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from pathlib import Path
from typing import TextIO

ROMAN_CHROMOSOMES = (
    "I", "II", "III", "IV", "V", "VI", "VII", "VIII",
    "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI",
)
CHROMOSOME_PATTERN = re.compile(
    r"\bchromosome\s+(XVI|XV|XIV|XIII|XII|XI|IX|VIII|VII|VI|V|IV|III|II|X|I)\b",
    flags=re.IGNORECASE,
)


def open_text(path: str) -> TextIO:
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def filter_reference(fasta_path: str, gff_path: str, out_fasta: str, out_gff: str) -> int:
    id_to_chromosome: dict[str, int] = {}
    selected_records: list[tuple[int, list[str]]] = []
    current_id: str | None = None
    current_header = ""
    current_sequence: list[str] = []

    def save_record() -> None:
        if current_id is None:
            return
        match = CHROMOSOME_PATTERN.search(current_header)
        if match:
            roman = match.group(1).upper()
            chromosome = ROMAN_CHROMOSOMES.index(roman) + 1
            id_to_chromosome[current_id] = chromosome
            selected_records.append((chromosome, current_sequence.copy()))

    with open_text(fasta_path) as source:
        for line in source:
            if line.startswith(">"):
                save_record()
                current_header = line.rstrip("\n")
                current_id = current_header[1:].split()[0]
                current_sequence = []
            elif current_id is not None:
                current_sequence.append(line.rstrip("\n"))
        save_record()

    if len(selected_records) != 16 or set(id_to_chromosome.values()) != set(range(1, 17)):
        raise ValueError(
            f"Expected 16 nuclear chromosome records in {fasta_path}; "
            f"found {len(selected_records)} unique chromosome records"
        )

    Path(out_fasta).parent.mkdir(parents=True, exist_ok=True)
    with open(out_fasta, "w", encoding="utf-8") as target:
        for chromosome, sequence in selected_records:
            target.write(f">{chromosome}\n")
            target.write("".join(sequence) + "\n")

    Path(out_gff).parent.mkdir(parents=True, exist_ok=True)
    with open_text(gff_path) as source, open(out_gff, "w", encoding="utf-8") as target:
        for line in source:
            if line.startswith("##sequence-region "):
                fields = line.rstrip("\n").split()
                if fields[1] in id_to_chromosome:
                    fields[1] = str(id_to_chromosome[fields[1]])
                    target.write(" ".join(fields) + "\n")
                continue
            if line.startswith("#"):
                target.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] in id_to_chromosome:
                fields[0] = str(id_to_chromosome[fields[0]])
                target.write("\t".join(fields) + "\n")
    return len(selected_records)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--out-fasta", required=True)
    parser.add_argument("--out-gff", required=True)
    args = parser.parse_args()
    try:
        count = filter_reference(args.fasta, args.gff, args.out_fasta, args.out_gff)
    except (OSError, ValueError) as error:
        print(f"Error preparing reference: {error}", file=sys.stderr)
        return 1
    print(f"Prepared {count} nuclear chromosomes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
