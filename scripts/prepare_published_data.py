#!/usr/bin/env python3
"""Prepare the published 1,011-genome PLINK data and phenotype matrix."""

from __future__ import annotations

import argparse
import csv
import gzip
import shutil
import sys
import tarfile
from pathlib import Path


GENOTYPE_FILES = {
    "1011GWAS_matrix.bed": "1011GWAS_matrix.bed",
    "1011GWAS_matrix.bim": "1011GWAS_matrix.bim",
    "1011GWAS_matrix.fam": "1011GWAS_matrix.fam",
}


def extract_genotypes(archive_path: str, output_dir: str) -> Path:
    """Extract only the expected PLINK files, without trusting archive paths."""
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive_path, "r:gz") as archive:
        members = {
            Path(member.name).name: member
            for member in archive.getmembers()
            if member.isfile() and Path(member.name).name in GENOTYPE_FILES
        }
        missing = set(GENOTYPE_FILES) - members.keys()
        if missing:
            raise ValueError(f"PLINK archive is missing files: {sorted(missing)}")
        for name, output_name in GENOTYPE_FILES.items():
            source = archive.extractfile(members[name])
            if source is None:
                raise ValueError(f"Could not read {name} from the PLINK archive")
            with source, (destination / output_name).open("wb") as target:
                shutil.copyfileobj(source, target)
    return destination / "1011GWAS_matrix.fam"


def read_fam(path: str) -> list[tuple[str, str]]:
    samples = []
    seen = set()
    seen_iids = set()
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.split()
            if len(fields) != 6:
                raise ValueError(f"Expected six FAM columns at line {line_number}")
            fid, iid = fields[:2]
            if (fid, iid) in seen:
                raise ValueError(f"Duplicate FID/IID in FAM: {fid}/{iid}")
            if iid in seen_iids:
                raise ValueError(f"Ambiguous IID in FAM: {iid}")
            seen.add((fid, iid))
            seen_iids.add(iid)
            samples.append((fid, iid))
    if not samples:
        raise ValueError("PLINK FAM file contains no samples")
    return samples


def read_trait_matrix(path: str, trait: str) -> dict[str, str]:
    values = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or trait not in header:
            raise ValueError(f"Trait {trait!r} is not present in the phenotype matrix")
        trait_index = header.index(trait)
        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(header):
                raise ValueError(f"Malformed phenotype row {line_number}")
            sample_id = row[0].strip()
            if not sample_id:
                raise ValueError(f"Missing sample ID in phenotype row {line_number}")
            if sample_id in values:
                raise ValueError(f"Duplicate phenotype sample ID: {sample_id}")
            value = row[trait_index].strip()
            values[sample_id] = (
                "" if value.upper() in {"NA", "NAN"} else value
            )
    return values


def prepare_inputs(
    fam_path: str,
    phenotype_gz: str,
    trait: str,
    phenotype_output: str,
    mapping_output: str,
    matched_output: str,
    excluded_output: str,
) -> tuple[int, int]:
    """Join phenotypes to PLINK samples by identifier, never by row order."""
    samples = read_fam(fam_path)
    phenotype_values = read_trait_matrix(phenotype_gz, trait)
    matched: list[tuple[str, str, str]] = []
    excluded: list[tuple[str, str]] = []
    genotype_iids = {iid for _, iid in samples}
    for fid, iid in samples:
        value = phenotype_values.get(iid)
        if not value:
            excluded.append((iid, "phenotype_missing_or_unmatched"))
            continue
        try:
            numeric_value = float(value)
        except ValueError as error:
            raise ValueError(f"Non-numeric phenotype for {iid}: {value!r}") from error
        if not (numeric_value == numeric_value and abs(numeric_value) != float("inf")):
            raise ValueError(f"Non-finite phenotype for {iid}: {value!r}")
        matched.append((fid, iid, value))
    excluded.extend(
        (sample_id, "genotype_missing")
        for sample_id, value in phenotype_values.items()
        if value and sample_id not in genotype_iids
    )

    if not matched:
        raise ValueError(f"No samples matched between FAM and phenotype trait {trait}")

    outputs = [Path(path) for path in
               (phenotype_output, mapping_output, matched_output, excluded_output)]
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)

    with open(phenotype_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["#FID", "IID", trait])
        writer.writerows(matched)
    with open(mapping_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["canonical_id", "phenotype_id", "run_accession", "published_vcf_id"])
        writer.writerows((iid, iid, "", iid) for _, iid, _ in matched)
    with open(matched_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["FID", "IID", "trait", "value"])
        writer.writerows((fid, iid, trait, value) for fid, iid, value in matched)
    with open(excluded_output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "reason"])
        writer.writerows(excluded)
    return len(matched), len(excluded)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive")
    parser.add_argument("--fam")
    parser.add_argument("--phenotypes", required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    try:
        if bool(args.archive) == bool(args.fam):
            raise ValueError("Provide exactly one of --archive or --fam")
        fam_path = (
            extract_genotypes(args.archive, args.out_dir)
            if args.archive
            else Path(args.fam)
        )
        matched, excluded = prepare_inputs(
            str(fam_path),
            args.phenotypes,
            args.trait,
            f"{args.out_dir}/phenotypes.tsv",
            f"{args.out_dir}/sample_id_mapping.tsv",
            f"{args.out_dir}/matched_samples.tsv",
            f"{args.out_dir}/excluded_samples.tsv",
        )
    except (OSError, EOFError, tarfile.TarError, ValueError, StopIteration) as error:
        print(f"Could not prepare published data: {error}", file=sys.stderr)
        return 1
    print(f"Prepared {matched} matched samples; excluded {excluded}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
