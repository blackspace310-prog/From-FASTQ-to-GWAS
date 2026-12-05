#!/usr/bin/env python3
"""Validate a curated ENA-to-phenotype crosswalk for exploratory FASTQ GWAS."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

try:
    from .prepare_published_data import read_fam, read_trait_matrix
except ImportError:
    from prepare_published_data import read_fam, read_trait_matrix

MAPPING_COLUMNS = (
    "canonical_id",
    "phenotype_id",
    "run_accession",
    "published_vcf_id",
)


def read_tsv(path: str) -> list[dict[str, str]]:
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"{path} has no header")
        return list(reader)


def prepare_fastq_phenotypes(
    mapping_path: str,
    vcf_samples_path: str,
    manifest_path: str,
    published_fam_path: str,
    phenotype_matrix_path: str,
    trait: str,
    phenotype_output: str,
    audit_output: str,
) -> int:
    mappings = read_tsv(mapping_path)
    if not mappings:
        raise ValueError(
            f"{mapping_path} is empty; provide a curated crosswalk before exploratory GWAS"
        )
    if not set(MAPPING_COLUMNS).issubset(mappings[0]):
        raise ValueError(f"Mapping must contain columns {MAPPING_COLUMNS}")
    for row_number, row in enumerate(mappings, start=2):
        if any(not (row.get(column) or "").strip() for column in MAPPING_COLUMNS):
            raise ValueError(f"Missing mapping value on row {row_number}")
    for column in MAPPING_COLUMNS:
        values = [row[column].strip() for row in mappings]
        if len(values) != len(set(values)):
            raise ValueError(f"Mapping column {column} contains duplicate IDs")

    manifest = read_tsv(manifest_path)
    run_to_sample = {
        row["run_accession"]: row["sample_id"]
        for row in manifest
        if row.get("run_accession") and row.get("sample_id")
    }
    for row in mappings:
        run = row["run_accession"].strip()
        if run not in run_to_sample:
            raise ValueError(f"Unknown ENA run accession: {run}")
        if run_to_sample[run] != row["canonical_id"].strip():
            raise ValueError(
                f"Run {run} belongs to {run_to_sample[run]}, not "
                f"{row['canonical_id'].strip()}"
            )

    with open(vcf_samples_path, encoding="utf-8") as handle:
        vcf_samples = {line.strip() for line in handle if line.strip()}
    canonical_ids = {row["canonical_id"].strip() for row in mappings}
    if canonical_ids != vcf_samples:
        raise ValueError(
            "Crosswalk and VCF sample IDs differ; "
            f"unmapped VCF={sorted(vcf_samples - canonical_ids)}, "
            f"unused mapping={sorted(canonical_ids - vcf_samples)}"
        )

    published_ids = {iid for _, iid in read_fam(published_fam_path)}
    for row in mappings:
        if row["published_vcf_id"].strip() not in published_ids:
            raise ValueError(
                f"Published genotype ID not found in FAM: {row['published_vcf_id']}"
            )
    phenotypes = read_trait_matrix(phenotype_matrix_path, trait)
    matched = []
    for row in mappings:
        phenotype_id = row["phenotype_id"].strip()
        value = phenotypes.get(phenotype_id)
        if not value:
            raise ValueError(f"No {trait} phenotype for ID {phenotype_id}")
        matched.append((row["canonical_id"].strip(), phenotype_id, value))
    if len(matched) < 3:
        raise ValueError("Exploratory GWAS requires at least three matched samples")

    Path(phenotype_output).parent.mkdir(parents=True, exist_ok=True)
    Path(audit_output).parent.mkdir(parents=True, exist_ok=True)
    with open(phenotype_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["#FID", "IID", trait])
        writer.writerows((canonical, canonical, value) for canonical, _, value in matched)
    with open(audit_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(MAPPING_COLUMNS)
        writer.writerows(
            (row[column].strip() for column in MAPPING_COLUMNS) for row in mappings
        )
    return len(matched)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--vcf-samples", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--published-fam", required=True)
    parser.add_argument("--phenotypes", required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--audit", required=True)
    args = parser.parse_args()
    try:
        count = prepare_fastq_phenotypes(
            args.mapping, args.vcf_samples, args.manifest, args.published_fam,
            args.phenotypes, args.trait, args.output, args.audit,
        )
    except (OSError, EOFError, ValueError, KeyError) as error:
        print(f"Exploratory FASTQ GWAS inputs are invalid: {error}", file=sys.stderr)
        return 1
    print(f"Validated {count} matched FASTQ samples for exploratory GWAS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
