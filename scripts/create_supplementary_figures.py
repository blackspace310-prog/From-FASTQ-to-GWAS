#!/usr/bin/env python3
"""Create variant-filter, SnpEff consequence, and lead-SNP phenotype plots."""

from __future__ import annotations

import argparse
import gzip
import os
import sys
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def count_nuclear_variants(path: str) -> int:
    count = 0
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 1 and fields[0].isdigit() and 1 <= int(fields[0]) <= 16:
                count += 1
    return count


def read_consequences(
    path: str,
) -> tuple[list[dict[str, str]], Counter[tuple[str, str]]]:
    annotations = []
    seen = set()
    counts: Counter[tuple[str, str]] = Counter()
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, position, _, ref, alt = fields[:5]
            variant_id = f"{chrom}:{position}:{ref}:{alt}"
            info = fields[7]
            annotation = next(
                (field[4:] for field in info.split(";") if field.startswith("ANN=")),
                "",
            )
            for entry in annotation.split(","):
                details = entry.split("|")
                if len(details) > 4 and details[1] and details[2]:
                    row = {
                        "variant_id": variant_id,
                        "chrom": chrom,
                        "position": position,
                        "ref": ref,
                        "alt": alt,
                        "gene": details[3],
                        "gene_id": details[4],
                        "consequence": details[1],
                        "impact": details[2],
                    }
                    key = tuple(row.values())
                    if key not in seen:
                        annotations.append(row)
                        seen.add(key)
                    counts[(details[1], details[2])] += 1
    if not annotations:
        raise ValueError("Annotated VCF contains no SnpEff ANN consequences")
    return annotations, counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-bim", required=True)
    parser.add_argument("--filtered-bim", required=True)
    parser.add_argument("--annotated-vcf", required=True)
    parser.add_argument("--dosage", required=True)
    parser.add_argument("--phenotypes", required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--annotation-table", required=True)
    parser.add_argument("--annotation-summary", required=True)
    parser.add_argument("--filter-plot", required=True)
    parser.add_argument("--consequence-plot", required=True)
    parser.add_argument("--genotype-plot", required=True)
    args = parser.parse_args()
    try:
        for path in (
            args.filter_plot,
            args.consequence_plot,
            args.genotype_plot,
            args.annotation_table,
            args.annotation_summary,
        ):
            os.makedirs(os.path.dirname(path), exist_ok=True)
        before = count_nuclear_variants(args.raw_bim)
        after = count_nuclear_variants(args.filtered_bim)
        if before == 0 or after == 0:
            raise ValueError("No nuclear SNPs available for the filter-count plot")
        plt.figure(figsize=(6, 5))
        sns.barplot(x=["Antes", "Después"], y=[before, after], color="#4472C4")
        plt.ylabel("SNPs nucleares (cromosomas I-XVI)")
        plt.title("Variantes antes y después del control de calidad")
        for index, value in enumerate((before, after)):
            plt.text(index, value, f"{value:,}", ha="center", va="bottom")
        plt.tight_layout()
        plt.savefig(args.filter_plot, dpi=160)
        plt.close()

        annotations, counts = read_consequences(args.annotated_vcf)
        annotation_table = pd.DataFrame(annotations)
        annotation_table.to_csv(args.annotation_table, sep="\t", index=False)
        consequence_summary = pd.DataFrame(
            [
                {"Consequence": term, "Impact": impact, "Count": count}
                for (term, impact), count in counts.items()
            ]
        ).sort_values("Count", ascending=False)
        with open(args.annotation_summary, "w", encoding="utf-8") as handle:
            handle.write(
                "<!doctype html><html><head><meta charset=\"utf-8\">"
                "<title>SnpEff annotation summary</title></head><body>"
                "<h1>SnpEff annotation summary</h1>"
                f"<p>Transcripts annotated: {len(annotation_table)}</p>"
                f"{consequence_summary.to_html(index=False)}"
                "</body></html>"
            )
        consequence_table = pd.DataFrame(
            [
                {"Consequence": term, "Impact": impact, "Count": count}
                for (term, impact), count in counts.items()
            ]
        ).sort_values("Count", ascending=False).head(15)
        plt.figure(figsize=(10, 6))
        sns.barplot(data=consequence_table, x="Count", y="Consequence", hue="Impact")
        plt.xlabel("Anotaciones por transcrito")
        plt.ylabel("Consecuencia")
        plt.title("Consecuencias funcionales predichas por SnpEff")
        plt.tight_layout()
        plt.savefig(args.consequence_plot, dpi=160)
        plt.close()

        dosage = pd.read_csv(args.dosage, sep=r"\s+")
        phenotype = pd.read_csv(args.phenotypes, sep="\t")
        if "IID" not in dosage or "IID" not in phenotype or args.trait not in phenotype:
            raise ValueError("Dosage/phenotype files do not contain the required IID/trait")
        dosage_columns = [
            column for column in dosage.columns
            if column not in {"#FID", "FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"}
        ]
        if len(dosage_columns) != 1:
            raise ValueError("Expected exactly one exported lead-SNP dosage column")
        if dosage["IID"].duplicated().any() or phenotype["IID"].duplicated().any():
            raise ValueError("Duplicate IID in dosage or phenotype input")
        merged = dosage[["IID", dosage_columns[0]]].merge(
            phenotype[["IID", args.trait]], on="IID", how="inner", validate="one_to_one"
        )
        merged["Dosage"] = pd.to_numeric(merged[dosage_columns[0]], errors="coerce")
        merged["Phenotype"] = pd.to_numeric(merged[args.trait], errors="coerce")
        merged = merged.dropna(subset=["Dosage", "Phenotype"])
        if merged["Dosage"].nunique() < 2:
            raise ValueError("Lead SNP has fewer than two observed genotype dosage groups")
        merged["Dosage group"] = merged["Dosage"].round().astype(int).astype(str)
        plt.figure(figsize=(7, 5))
        sns.boxplot(data=merged, x="Dosage group", y="Phenotype", color="#A5C8E1")
        sns.stripplot(
            data=merged, x="Dosage group", y="Phenotype", color="#243746",
            alpha=0.35, size=2.5,
        )
        plt.xlabel("Dosis del alelo exportado (0, 1 o 2)")
        plt.ylabel(args.trait)
        plt.title("Fenotipo por genotipo de la variante líder")
        plt.tight_layout()
        plt.savefig(args.genotype_plot, dpi=160)
        plt.close()
        return 0
    except (OSError, ValueError, KeyError, IndexError) as error:
        print(f"Could not create supplementary figures: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
