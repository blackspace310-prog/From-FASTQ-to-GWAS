#!/usr/bin/env python3
"""Validate long-format phenotypes and write a PLINK 2 phenotype table."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path


def convert_phenotypes(
    input_path: str, output_path: str, manifest_path: str, traits_path: str
) -> tuple[int, list[str]]:
    with open(manifest_path, encoding="utf-8", newline="") as handle:
        manifest_reader = csv.DictReader(handle, delimiter="\t")
        if not manifest_reader.fieldnames or "sample_id" not in manifest_reader.fieldnames:
            raise ValueError("Manifest must contain a sample_id column")
        sample_ids = {row["sample_id"] for row in manifest_reader if row.get("sample_id")}

    values: dict[str, dict[str, float]] = defaultdict(dict)
    traits: set[str] = set()
    with open(input_path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample_id", "trait", "value"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("Phenotype table must have sample_id, trait, value columns")
        for line_number, row in enumerate(reader, start=2):
            sample_id = (row.get("sample_id") or "").strip()
            trait = (row.get("trait") or "").strip()
            raw_value = (row.get("value") or "").strip()
            if not sample_id or not trait or not raw_value:
                raise ValueError(f"Missing field in phenotype row {line_number}")
            if sample_id not in sample_ids:
                raise ValueError(f"Unknown sample_id {sample_id!r} in row {line_number}")
            if any(character.isspace() for character in trait):
                raise ValueError(f"Trait names cannot contain whitespace: {trait!r}")
            try:
                value = float(raw_value)
            except ValueError as error:
                raise ValueError(f"Non-numeric value in phenotype row {line_number}") from error
            if not math.isfinite(value):
                raise ValueError(f"Non-finite value in phenotype row {line_number}")
            if trait in values[sample_id]:
                raise ValueError(
                    f"Duplicate sample/trait pair: {sample_id!r}, {trait!r}"
                )
            values[sample_id][trait] = value
            traits.add(trait)

    sorted_traits = sorted(traits)
    if not sorted_traits:
        raise ValueError("No phenotype observations found; fill metadata/phenotypes.tsv")

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["#FID", "IID", *sorted_traits])
        for sample_id in sorted(sample_ids & values.keys()):
            writer.writerow(
                ["0", sample_id]
                + [
                    values[sample_id].get(trait, "NA")
                    for trait in sorted_traits
                ]
            )
    with open(traits_path, "w", encoding="utf-8") as handle:
        handle.write("\n".join(sorted_traits) + "\n")
    return len(values), sorted_traits


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--traits", required=True)
    args = parser.parse_args()
    try:
        count, traits = convert_phenotypes(
            args.input, args.output, args.manifest, args.traits
        )
    except (OSError, ValueError) as error:
        print(f"Invalid phenotype data: {error}", file=sys.stderr)
        return 1
    print(f"Validated {count} samples and {len(traits)} traits")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
