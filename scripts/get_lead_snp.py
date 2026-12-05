#!/usr/bin/env python3
"""Select the uniquely identified SNP with the smallest valid GWAS p-value."""

from __future__ import annotations

import argparse
import os
import sys

import pandas as pd


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gwas", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    try:
        table = pd.read_csv(args.gwas, sep="\t")
        id_column = "PLINK_ID" if "PLINK_ID" in table else "ID"
        if id_column not in table or "P" not in table:
            raise ValueError("GWAS results must contain ID/SNP_ID and P columns")
        table["P"] = pd.to_numeric(table["P"], errors="coerce")
        table = table.dropna(subset=[id_column, "P"])
        table = table[
            table["P"].between(0, 1)
            & table[id_column].astype(str).ne(".")
            & table[id_column].astype(str).ne("")
        ]
        if table.empty:
            raise ValueError("No valid, uniquely named SNPs are available")
        lead_id = str(table.loc[table["P"].idxmin(), id_column])
        if (table[id_column].astype(str) == lead_id).sum() != 1:
            raise ValueError(f"Lead SNP ID is not unique: {lead_id}")
        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(lead_id + "\n")
        return 0
    except (OSError, ValueError, KeyError) as error:
        print(f"Could not select lead SNP: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
