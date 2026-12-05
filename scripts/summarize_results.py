#!/usr/bin/env python3
"""Create PCA/Manhattan plots and a cautious, data-derived summary."""

from __future__ import annotations

import argparse
import glob
import math
import os
from statistics import NormalDist
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--eigenvec", required=True)
    parser.add_argument("--eigenval", required=True)
    parser.add_argument("--gwas-dir", required=True)
    parser.add_argument("--pca-plot", required=True)
    parser.add_argument("--manhattan-plot", required=True)
    parser.add_argument("--qq-plot", required=True)
    parser.add_argument("--top-variants", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--threshold", type=float, default=0.05)
    args = parser.parse_args()

    try:
        eigenvec = pd.read_csv(args.eigenvec, sep=r"\s+")
        eigenval = pd.read_csv(args.eigenval, header=None)[0].astype(float)
        pc_columns = [column for column in eigenvec.columns if str(column).startswith("PC")]
        if len(pc_columns) < 2:
            raise ValueError("PCA output must contain at least PC1 and PC2")
        total_variance = float(eigenval.sum())
        pc1_pct = float(eigenval.iloc[0] / total_variance * 100)
        pc2_pct = float(eigenval.iloc[1] / total_variance * 100)

        os.makedirs(os.path.dirname(args.pca_plot), exist_ok=True)
        os.makedirs(os.path.dirname(args.manhattan_plot), exist_ok=True)
        os.makedirs(os.path.dirname(args.qq_plot), exist_ok=True)
        os.makedirs(os.path.dirname(args.top_variants), exist_ok=True)
        os.makedirs(os.path.dirname(args.report), exist_ok=True)

        plt.figure(figsize=(8, 6))
        plt.scatter(eigenvec[pc_columns[0]], eigenvec[pc_columns[1]], s=12, alpha=0.7)
        plt.xlabel(f"{pc_columns[0]} ({pc1_pct:.2f}% varianza)")
        plt.ylabel(f"{pc_columns[1]} ({pc2_pct:.2f}% varianza)")
        plt.title("PCA de genotipos")
        plt.tight_layout()
        plt.savefig(args.pca_plot, dpi=160)
        plt.close()

        gwas_files = sorted(glob.glob(os.path.join(args.gwas_dir, "*.glm.tsv")))
        if not gwas_files:
            raise ValueError("No GWAS result tables found")
        plotted = []
        top_hits = []
        top_variant_tables = []
        all_pvalues = []
        tested_variants = 0
        chromosome_offsets = {}
        chromosome_ticks = {}
        for path in gwas_files:
            table = pd.read_csv(path, sep="\t")
            chromosome = "#CHROM" if "#CHROM" in table else "CHROM"
            if not {chromosome, "POS", "P"}.issubset(table.columns):
                raise ValueError(f"Missing chromosome/POS/P columns in {path}")
            table["P"] = pd.to_numeric(table["P"], errors="coerce")
            table["_chromosome_number"] = pd.to_numeric(table[chromosome], errors="coerce")
            table["POS"] = pd.to_numeric(table["POS"], errors="coerce")
            valid_p = table["P"].notna() & table["P"].between(0, 1)
            tested_variants += int(valid_p.sum())
            all_pvalues.extend(table.loc[valid_p, "P"].tolist())
            table = table.dropna(subset=["P", "POS", "_chromosome_number"])
            table = table[(table["P"] >= 0) & (table["P"] <= 1)]
            if table.empty:
                continue
            required_result_columns = {
                "CHROM", "POS", "SNP_ID", "REF", "ALT", "Effect_allele",
                "N", "BETA", "SE", "P",
            }
            if not required_result_columns.issubset(table.columns):
                raise ValueError(
                    f"Missing required GWAS columns in {path}: "
                    f"{sorted(required_result_columns - set(table.columns))}"
                )
            top_variant_tables.append(table)
            table = table.sort_values(["_chromosome_number", "POS"]).reset_index(drop=True)
            chromosome_maxima = table.groupby("_chromosome_number")["POS"].max()
            if not chromosome_offsets:
                offset = 0.0
                for number, maximum in chromosome_maxima.items():
                    chromosome_offsets[int(number)] = offset
                    chromosome_ticks[int(number)] = offset + float(maximum) / 2
                    offset += float(maximum) + 1
            table["index"] = table.apply(
                lambda row: chromosome_offsets[int(row["_chromosome_number"])] + row["POS"],
                axis=1,
            )
            table["minus_log10_p"] = -table["P"].clip(lower=1e-300).map(math.log10)
            table["trait"] = os.path.basename(path).removesuffix(".glm.tsv")
            plotted.append(table)
            top = table.loc[table["P"].idxmin()]
            top_hits.append(
                (
                    table["trait"].iloc[0],
                    str(int(top["_chromosome_number"])),
                    int(top["POS"]),
                    float(top["P"]),
                )
            )

        if tested_variants == 0:
            raise ValueError("GWAS tables contain no valid p-values")
        bonferroni_threshold = args.threshold / tested_variants
        significant_variant_count = sum(
            p_value < bonferroni_threshold for p_value in all_pvalues
        )
        median_p_value = float(pd.Series(all_pvalues).median())
        lambda_gc = None
        if 0 < median_p_value < 1:
            median_chi_square = NormalDist().inv_cdf(1 - median_p_value / 2) ** 2
            lambda_gc = median_chi_square / 0.45493642311957275
        top_variants = (
            pd.concat(top_variant_tables, ignore_index=True)
            .sort_values("P")
            .head(10)
        )
        top_variants[
            [
                "CHROM", "POS", "SNP_ID", "ID_TYPE", "PLINK_ID", "REF", "ALT",
                "PLINK_REF", "PLINK_ALT", "Effect_allele", "N", "BETA", "SE", "P",
            ]
        ].to_csv(args.top_variants, sep="\t", index=False)

        plt.figure(figsize=(12, 5))
        for index, table in enumerate(plotted):
            plt.scatter(
                table["index"], table["minus_log10_p"],
                s=4, alpha=0.55,
                label=table["trait"].iloc[0] if len(plotted) <= 8 else None,
            )
        plt.axhline(-math.log10(bonferroni_threshold), color="red", linestyle="--",
                    linewidth=1, label=f"Bonferroni p = {bonferroni_threshold:.2g}")
        plt.xticks(
            list(chromosome_ticks.values()),
            [str(number) for number in chromosome_ticks],
        )
        plt.xlabel("Cromosoma")
        plt.ylabel("-log10(p)")
        plt.title("GWAS cuantitativo")
        if len(plotted) <= 8:
            plt.legend(fontsize="small")
        plt.tight_layout()
        plt.savefig(args.manhattan_plot, dpi=160)
        plt.close()

        observed = sorted(all_pvalues)
        expected = [(index + 0.5) / len(observed) for index in range(len(observed))]
        plt.figure(figsize=(6, 6))
        plt.scatter(
            [-math.log10(value) for value in expected],
            [-math.log10(max(value, 1e-300)) for value in observed],
            s=8,
            alpha=0.6,
        )
        limit = max(
            -math.log10(expected[0]),
            -math.log10(max(observed[0], 1e-300)),
        )
        plt.plot([0, limit], [0, limit], color="red", linestyle="--", linewidth=1)
        plt.xlabel("Esperado -log10(p)")
        plt.ylabel("Observado -log10(p)")
        plt.title("QQ plot del GWAS")
        plt.tight_layout()
        plt.savefig(args.qq_plot, dpi=160)
        plt.close()

        significant = [hit for hit in top_hits if hit[3] < bonferroni_threshold]
        lines = [
            "# Resumen automatizado de resultados",
            "",
            f"- Muestras con coordenadas PCA: **{len(eigenvec)}**.",
            f"- Varianza explicada por PC1: **{pc1_pct:.2f}%**.",
            f"- Varianza explicada por PC2: **{pc2_pct:.2f}%**.",
            f"- Rasgos con resultado GWAS: **{len(gwas_files)}**.",
            f"- Variantes evaluadas (M): **{tested_variants}**.",
            f"- Umbral Bonferroni (0.05/M): **p < {bonferroni_threshold:.4g}**.",
            f"- Marcadores con p por debajo del umbral: **{significant_variant_count}** "
            f"({100 * significant_variant_count / tested_variants:.2f}%).",
            (
                f"- Inflacion genomica aproximada (lambda GC, 1 gl): **{lambda_gc:.2f}**."
                if lambda_gc is not None
                else "- Inflacion genomica aproximada (lambda GC): no calculable."
            ),
            "",
            "## Asociaciones principales",
            "",
        ]
        if not top_hits:
            lines.append("No se pudieron calcular valores p validos para los rasgos.")
        else:
            for trait, chromosome, position, p_value in top_hits:
                lines.append(
                    f"- `{trait}`: cromosoma `{chromosome}`, posicion {position}, "
                    f"p = {p_value:.4g}."
                )
            lines.extend(
                ["", f"Rasgos con al menos un hit Bonferroni-significativo: **{len(significant)}**."]
            )
            if not significant:
                lines.extend(
                    [
                        "",
                        "No se detectaron asociaciones confirmadas tras Bonferroni; "
                        "los resultados se consideran exploratorios.",
                    ]
                )
        lines.extend(
            [
                "",
                "Este resumen es descriptivo, no una interpretacion causal. Revisar "
                "estructura poblacional, parentesco, calidad/cobertura, multiples "
                "pruebas y anotacion funcional antes de concluir asociacion biologica.",
                "",
            ]
        )
        with open(args.report, "w", encoding="utf-8") as report:
            report.write("\n".join(lines))
        return 0
    except (OSError, ValueError, IndexError, KeyError) as error:
        print(f"Could not summarize results: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
