#!/usr/bin/env python3
"""Run one quantitative PLINK 2 GWAS and normalize its output filename."""

from __future__ import annotations

import argparse
import glob
import csv
import os
import shutil
import subprocess
import sys


COLUMN_RENAMES = {
    "#CHROM": "CHROM",
    "ID": "PLINK_ID",
    "A1": "Effect_allele",
    "OBS_CT": "N",
}


def normalize_results(path: str) -> None:
    temporary_path = path + ".tmp"
    with open(path, encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("PLINK 2 result has no header")
        fieldnames = [COLUMN_RENAMES.get(name, name) for name in reader.fieldnames]
        ref_column = "PLINK_REF" if "PLINK_REF" in fieldnames else "REF"
        alt_column = "PLINK_ALT" if "PLINK_ALT" in fieldnames else "ALT"
        required = {
            "CHROM", "POS", "PLINK_ID", ref_column, alt_column, "Effect_allele",
            "N", "BETA", "SE", "P",
        }
        if not required.issubset(fieldnames):
            raise ValueError(f"PLINK 2 result is missing columns: {sorted(required - set(fieldnames))}")
        derived_columns = {
            "SNP_ID", "ID_TYPE", "REF", "ALT", "PLINK_REF", "PLINK_ALT",
        }
        output_fieldnames = [
            name for name in fieldnames if name not in derived_columns
        ] + [
            "SNP_ID", "ID_TYPE", "REF", "ALT", "PLINK_REF", "PLINK_ALT",
        ]
        with open(temporary_path, "w", encoding="utf-8", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=output_fieldnames, delimiter="\t")
            writer.writeheader()
            for row in reader:
                normalized = {
                    COLUMN_RENAMES.get(key, key): value
                    for key, value in row.items()
                }
                plink_ref = normalized.pop(ref_column)
                plink_alt = normalized.pop(alt_column)
                normalized.pop("SNP_ID", None)
                normalized.pop("ID_TYPE", None)
                normalized.pop("REF", None)
                normalized.pop("ALT", None)
                nucleotide_alleles = all(
                    allele.upper() in {"A", "C", "G", "T"}
                    for allele in (plink_ref, plink_alt)
                )
                normalized["PLINK_REF"] = plink_ref
                normalized["PLINK_ALT"] = plink_alt
                normalized["REF"] = plink_ref.upper() if nucleotide_alleles else ""
                normalized["ALT"] = plink_alt.upper() if nucleotide_alleles else ""
                if nucleotide_alleles:
                    normalized["SNP_ID"] = ":".join(
                        normalized[column] for column in ("CHROM", "POS", "REF", "ALT")
                    )
                    normalized["ID_TYPE"] = "coordinate_ref_alt"
                else:
                    normalized["SNP_ID"] = ":".join(
                        normalized[column] for column in ("CHROM", "POS", "PLINK_ID")
                    )
                    normalized["ID_TYPE"] = "coordinate_plink_id"
                writer.writerow(normalized)
    os.replace(temporary_path, path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plink2", default="plink2")
    parser.add_argument("--bfile", required=True)
    parser.add_argument("--phenotypes", required=True)
    parser.add_argument("--covariates", required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--pcs", type=int, default=5)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    prefix = args.output + ".plink2"
    command = [
        args.plink2, "--bfile", args.bfile,
        "--pheno", args.phenotypes, "--pheno-name", args.trait,
        "--covar", args.covariates,
        "--covar-name", ",".join(f"PC{pc}" for pc in range(1, args.pcs + 1)),
        "--glm", "hide-covar", "--out", prefix,
    ]
    try:
        subprocess.run(command, check=True)
        candidates = sorted(glob.glob(prefix + "*.glm.linear"))
        if len(candidates) != 1:
            raise RuntimeError(
                f"Expected one quantitative GWAS result for {args.trait}; "
                f"found {len(candidates)}"
            )
        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        shutil.move(candidates[0], args.output)
        normalize_results(args.output)
        return 0
    except (OSError, subprocess.CalledProcessError, RuntimeError, ValueError) as error:
        print(f"GWAS failed for {args.trait}: {error}", file=sys.stderr)
        return 1
    finally:
        for path in glob.glob(prefix + "*"):
            if os.path.isfile(path):
                os.remove(path)


if __name__ == "__main__":
    raise SystemExit(main())
