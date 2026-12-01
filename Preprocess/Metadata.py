#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy import stats


def metadata_check(DATA_DIR):

    INPUT = Path(DATA_DIR) / "Metadata_for_M2_Biomede.txt"
    COUNTS = Path(DATA_DIR) / "merged_samples_SYMBOL_raw_count.tsv"
    OUT = Path("metadata_qc")
    FIG = OUT / "figures"

    for folder in ["clinical", "experimental", "molecular", "groups"]:
        (FIG / folder).mkdir(parents=True, exist_ok=True)

    ID = ["files", "sample", "num"]
    GROUP = "DMG_subgroup"
    NUMERIC = ["age", "vaf_h3_K27M"]

    CLINICAL = [
        "Sexe", "Country", "survival_cat",
        "Metastases_at_diagnosis",
        "Metastases_at_progression",
        "Localisation", "treat", "death"
    ]

    EXPERIMENTAL = [
        "data_omics", "kit",
        "ihc_loss_H3_K27me3", "ihc_mut_K27M_H33"
    ]

    STATUS = ["H3", "TP53_status", "ACVR1_status", "PPM1D_status"]

    metadata = pd.read_csv(INPUT, sep="\t", dtype=str)
    metadata.columns = metadata.columns.str.strip()

    if metadata.empty or metadata.columns.duplicated().any():
        raise ValueError("Empty metadata or duplicated column names.")

    # 1. GENERAL OVERVIEW

    overview = pd.DataFrame({
        "column": metadata.columns,
        "missing_count": metadata.isna().sum().values,
        "missing_percentage": (metadata.isna().mean().values * 100).round(2),
        "unique_values": metadata.nunique().values,
        "constant": metadata.nunique().values <= 1
    })

    overview.to_csv(OUT / "metadata_overview.tsv", sep="\t", index=False)

    # 2. MISSING VALUES

    missing = overview[[
        "column", "missing_count", "missing_percentage"
    ]].sort_values("missing_percentage", ascending=False)

    missing.to_csv(OUT / "missing_values.tsv", sep="\t", index=False)

    # 3. VARIABLE CLASSIFICATION

    numeric_cols = [c for c in NUMERIC if c in metadata.columns]

    for col in numeric_cols:
        metadata[col] = pd.to_numeric(metadata[col], errors="coerce")

    categorical_cols = [
        c for c in metadata.columns
        if c not in ID + numeric_cols
    ]

    categorical_summary = []
    categorical_frequencies = []

    for col in categorical_cols:
        values = metadata[col].dropna()
        frequencies = values.value_counts()

        categorical_summary.append({
            "variable": col,
            "categories": values.nunique(),
            "missing": metadata[col].isna().sum()
        })

        for category, count in frequencies.items():
            categorical_frequencies.append({
                "variable": col,
                "category": category,
                "count": count,
                "percentage": count / len(values) * 100
            })

    pd.DataFrame(categorical_summary).to_csv(
        OUT / "categorical_variables.tsv", sep="\t", index=False
    )

    pd.DataFrame(categorical_frequencies).to_csv(
        OUT / "categorical_frequencies.tsv", sep="\t", index=False
    )

    # 4. NUMERICAL STATISTICS

    numerical_stats = []

    for col in numeric_cols:
        x = metadata[col]

        numerical_stats.append({
            "variable": col,
            "n": x.count(),
            "mean": x.mean(),
            "median": x.median(),
            "std": x.std(),
            "min": x.min(),
            "q1": x.quantile(0.25),
            "q3": x.quantile(0.75),
            "max": x.max()
        })

    pd.DataFrame(numerical_stats).to_csv(
        OUT / "numerical_variables.tsv", sep="\t", index=False
    )

    # 5. CONSTANT VARIABLES

    constants = metadata.columns[
        metadata.nunique(dropna=True) <= 1
    ].tolist()

    pd.DataFrame({"constant_variable": constants}).to_csv(
        OUT / "constant_variables.tsv", sep="\t", index=False
    )

    # 6. DUPLICATED IDENTIFIERS

    duplicates = []

    for col in ID:
        if col in metadata.columns:
            duplicates.append({
                "identifier": col,
                "duplicated_rows": metadata[col].duplicated(keep=False).sum(),
                "unique_values": metadata[col].nunique(),
                "missing": metadata[col].isna().sum()
            })

    pd.DataFrame(duplicates).to_csv(
        OUT / "duplicated_identifiers.tsv", sep="\t", index=False
    )

    # 7. SAMPLE CONSISTENCY

    expression_samples = pd.read_csv(
        COUNTS, sep="\t", nrows=0
    ).columns[1:].tolist()

    consistency = []

    if "sample" in metadata.columns:
        sample_ids = set(metadata["sample"].dropna())
        expression_ids = set(expression_samples)

        consistency.append({
            "metadata_samples": len(sample_ids),
            "expression_samples": len(expression_ids),
            "missing_in_expression": len(sample_ids - expression_ids),
            "missing_in_metadata": len(expression_ids - sample_ids),
            "match": sample_ids == expression_ids
        })

    pd.DataFrame(consistency).to_csv(
        OUT / "sample_consistency.tsv", sep="\t", index=False
    )

    # 8. GROUP COMPOSITION

    if GROUP in metadata.columns:
        group_counts = metadata[GROUP].value_counts(dropna=False)

        group_counts.rename_axis("group").reset_index(
            name="sample_count"
        ).to_csv(OUT / "group_composition.tsv", sep="\t", index=False)

    # 9. MUTATION ANALYSIS

    excluded = ID + numeric_cols + [GROUP] + STATUS + CLINICAL + EXPERIMENTAL

    mutation_cols = [
        c for c in metadata.columns
        if c not in excluded
        and set(metadata[c].dropna().str.upper().unique()) <= {"MUT", "WT"}
        and metadata[c].notna().any()
    ]

    for col in mutation_cols:
        metadata[col] = metadata[col].str.strip().str.upper()

    mutation_stats = []

    for col in mutation_cols:
        x = metadata[col]
        observed = x.isin(["MUT", "WT"]).sum()
        mut = (x == "MUT").sum()
        wt = (x == "WT").sum()

        mutation_stats.append({
            "gene": col,
            "MUT": mut,
            "WT": wt,
            "NA": x.isna().sum(),
            "observed": observed,
            "MUT_percentage": mut / observed * 100 if observed else np.nan
        })

    mutation_df = pd.DataFrame(mutation_stats)

    mutation_df.to_csv(
        OUT / "mutation_summary.tsv", sep="\t", index=False
    )

    if GROUP in metadata.columns:
        mutation_group = []

        for group, subset in metadata.groupby(GROUP, dropna=True):
            for col in mutation_cols:
                x = subset[col]
                observed = x.isin(["MUT", "WT"]).sum()
                mut = (x == "MUT").sum()

                mutation_group.append({
                    "group": group,
                    "gene": col,
                    "MUT": mut,
                    "WT": (x == "WT").sum(),
                    "NA": x.isna().sum(),
                    "MUT_percentage": mut / observed * 100 if observed else np.nan
                })

        pd.DataFrame(mutation_group).to_csv(
            OUT / "mutation_by_group.tsv", sep="\t", index=False
        )

    # 10. STATISTICAL TESTS: TP53wt vs TP53mut

    # Only the two H3.3 K27M TP53 groups are compared.
    # Missing observations are excluded from each individual test.
    GROUP_ORDER = [
        "DMG_H3.3_K27M_TP53wt",
        "DMG_H3.3_K27M_TP53mut"
    ]
    N_PERMUTATIONS = 20000
    RNG = np.random.default_rng(42)

    def bh_adjust(pvalues):
        """Benjamini-Hochberg FDR correction; preserves NaN values."""
        pvalues = np.asarray(pvalues, dtype=float)
        adjusted = np.full(pvalues.shape, np.nan)
        valid = np.isfinite(pvalues)

        if not valid.any():
            return adjusted

        p = pvalues[valid]
        order = np.argsort(p)
        ranked = p[order]
        m = len(ranked)

        q = ranked * m / np.arange(1, m + 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        q = np.clip(q, 0, 1)

        restored = np.empty(m)
        restored[order] = q
        adjusted[valid] = restored
        return adjusted

    def significance_label(p):
        if not np.isfinite(p):
            return "not tested"
        if p < 0.001:
            return "***"
        if p < 0.01:
            return "**"
        if p < 0.05:
            return "*"
        return "ns"

    def format_pvalue(p):
        if not np.isfinite(p):
            return "p = NA"
        if p < 0.001:
            return f"p = {p:.2e}"
        return f"p = {p:.4f}"

    def categorical_test(table):
        """
        Test association in a 2 x K contingency table.
        Fisher exact is used for 2 x 2 tables with small expected counts.
        Sparse 2 x K tables use a fixed-margin Monte Carlo chi-square test.
        """
        table = np.asarray(table, dtype=int)

        if table.shape[0] != 2 or table.shape[1] < 2:
            return np.nan, "not_testable"

        if np.any(table.sum(axis=0) == 0) or np.any(table.sum(axis=1) == 0):
            return np.nan, "not_testable"

        try:
            chi2, asymptotic_p, dof, expected = stats.chi2_contingency(
                table, correction=False
            )
        except ValueError:
            return np.nan, "not_testable"

        if table.shape == (2, 2) and np.any(expected < 5):
            _, p = stats.fisher_exact(table)
            return float(p), "Fisher_exact"

        if np.any(expected < 5):
            # Monte Carlo sampling of tables with the observed fixed margins.
            observed_stat = chi2
            row_totals = table.sum(axis=1)
            col_totals = table.sum(axis=0)
            simulated = stats.random_table.rvs(
                row_totals, col_totals,
                size=N_PERMUTATIONS,
                random_state=RNG
            )
            simulated = np.asarray(simulated)
            expected_array = (
                row_totals[:, None] * col_totals[None, :]
                / table.sum()
            )
            simulated_stats = np.sum(
                (simulated - expected_array) ** 2 / expected_array,
                axis=(1, 2)
            )
            p = (np.count_nonzero(simulated_stats >= observed_stat) + 1) / (
                N_PERMUTATIONS + 1
            )
            return float(p), "Monte_Carlo_chi_square"

        return float(asymptotic_p), "Chi_square"

    statistical_results = []

    def add_numeric_test(data, variable):
        if GROUP not in data.columns or variable not in data.columns:
            return

        subset = data[[GROUP, variable]].dropna()
        subset = subset[subset[GROUP].isin(GROUP_ORDER)]

        if subset[GROUP].nunique() != 2:
            return

        wt = subset.loc[subset[GROUP] == GROUP_ORDER[0], variable].astype(float)
        mut = subset.loc[subset[GROUP] == GROUP_ORDER[1], variable].astype(float)

        if len(wt) < 2 or len(mut) < 2:
            p = np.nan
            test = "not_testable"
        else:
            result = stats.mannwhitneyu(
                wt, mut, alternative="two-sided", method="auto"
            )
            p = float(result.pvalue)
            test = "Mann_Whitney_U"

        statistical_results.append({
            "variable": variable,
            "variable_type": "numeric",
            "test": test,
            "n_TP53wt": len(wt),
            "n_TP53mut": len(mut),
            "p_value": p
        })

    def add_categorical_test(data, variable):
        if GROUP not in data.columns or variable not in data.columns:
            return

        subset = data[[GROUP, variable]].dropna()
        subset = subset[subset[GROUP].isin(GROUP_ORDER)]

        if subset[GROUP].nunique() != 2:
            return

        # Do not include unobserved categories; preserve observed category labels.
        categories = sorted(subset[variable].astype(str).unique())
        if len(categories) < 2:
            return

        table = pd.crosstab(
            pd.Categorical(subset[GROUP], categories=GROUP_ORDER),
            subset[variable].astype(str)
        ).reindex(index=GROUP_ORDER, columns=categories, fill_value=0)

        p, test = categorical_test(table.to_numpy())

        statistical_results.append({
            "variable": variable,
            "variable_type": "categorical",
            "test": test,
            "n_TP53wt": int(table.loc[GROUP_ORDER[0]].sum()),
            "n_TP53mut": int(table.loc[GROUP_ORDER[1]].sum()),
            "categories": ";".join(categories),
            "p_value": p
        })

    if GROUP in metadata.columns:
        for col in numeric_cols:
            add_numeric_test(metadata, col)

        categorical_test_cols = list(dict.fromkeys(
            CLINICAL + EXPERIMENTAL + STATUS + mutation_cols
        ))
        for col in categorical_test_cols:
            if col in metadata.columns:
                add_categorical_test(metadata, col)

    stats_df = pd.DataFrame(statistical_results)

    if not stats_df.empty:
        stats_df["p_adjusted"] = bh_adjust(stats_df["p_value"])
        stats_df["significance"] = stats_df["p_adjusted"].apply(
            significance_label
        )
        stats_df.to_csv(
            OUT / "statistical_tests_TP53_groups.tsv",
            sep="\t", index=False
        )
    else:
        stats_df = pd.DataFrame(columns=[
            "variable", "variable_type", "test",
            "n_TP53wt", "n_TP53mut", "p_value",
            "p_adjusted", "significance"
        ])
        stats_df.to_csv(
            OUT / "statistical_tests_TP53_groups.tsv",
            sep="\t", index=False
        )

    def get_test_result(variable):
        if stats_df.empty:
            return None
        result = stats_df.loc[stats_df["variable"] == variable]
        if result.empty:
            return None
        return result.iloc[0]

    # 11. GENERIC FIGURE FUNCTIONS

    def bar_plot(data, columns, folder):
        for col in columns:
            if col not in data.columns:
                continue

            values = data[col].fillna("Missing").astype(str).value_counts()

            if values.empty:
                continue

            ax = values.plot.barh(figsize=(7, max(3, len(values) * 0.35)))
            ax.set_title(col)
            ax.set_xlabel("Number of samples")
            plt.tight_layout()
            plt.savefig(folder / f"{col}.png", dpi=300)
            plt.close()

    def numeric_plot(data, columns, folder):
        for col in columns:
            if col not in data.columns:
                continue

            x = data[col].dropna()
            if x.empty:
                continue

            # Keep the overall distribution histogram.
            plt.figure(figsize=(7, 4))
            plt.hist(x, bins="auto", edgecolor="black")
            plt.title(f"Distribution of {col}")
            plt.xlabel(col)
            plt.ylabel("Number of samples")
            plt.tight_layout()
            plt.savefig(folder / f"{col}.png", dpi=300)
            plt.close()

            # Add a group-wise boxplot with the adjusted p-value.
            if GROUP in data.columns:
                plot_data = data[[GROUP, col]].dropna()
                plot_data = plot_data[plot_data[GROUP].isin(GROUP_ORDER)]

                if (
                    len(plot_data) > 0
                    and plot_data[GROUP].nunique() == 2
                ):
                    values = [
                        plot_data.loc[plot_data[GROUP] == group, col].astype(float)
                        for group in GROUP_ORDER
                    ]

                    fig, ax = plt.subplots(figsize=(7, 5))
                    ax.boxplot(
                        values,
                        tick_labels=["TP53wt", "TP53mut"],
                        showfliers=True
                    )
                    # Overlay individual observations to show the small sample size.
                    for i, group_values in enumerate(values, start=1):
                        jitter = RNG.normal(0, 0.045, len(group_values))
                        ax.scatter(
                            np.full(len(group_values), i) + jitter,
                            group_values,
                            alpha=0.75,
                            s=28
                        )

                    result = get_test_result(col)
                    if result is not None:
                        p = result.get("p_adjusted", np.nan)
                        label = (
                            f"{significance_label(p)}  "
                            f"{format_pvalue(p)} (FDR)"
                        )
                        ax.set_title(f"{col} by TP53 group\n{label}")
                    else:
                        ax.set_title(f"{col} by TP53 group")

                    ax.set_ylabel(col)
                    ax.set_xlabel("TP53 group")
                    plt.tight_layout()
                    plt.savefig(
                        folder / f"{col}_by_TP53_group.png", dpi=300
                    )
                    plt.close()

    def grouped_plot(data, columns, folder):
        if GROUP not in data.columns:
            return

        for col in columns:
            if col not in data.columns:
                continue

            plot_data = data[[GROUP, col]].copy()
            plot_data = plot_data[plot_data[GROUP].isin(GROUP_ORDER)]
            plot_data[col] = plot_data[col].fillna("Missing").astype(str)

            if plot_data.empty or plot_data[GROUP].nunique() != 2:
                continue

            table = pd.crosstab(
                plot_data[GROUP], plot_data[col], normalize="index"
            ) * 100
            table = table.reindex(GROUP_ORDER)

            if table.empty:
                continue

            ax = table.plot.bar(stacked=True, figsize=(8, 5))
            result = get_test_result(col)

            if result is not None:
                p = result.get("p_adjusted", np.nan)
                label = (
                    f"{significance_label(p)}  "
                    f"{format_pvalue(p)} (FDR)"
                )
                ax.set_title(f"{col} by TP53 group\n{label}")
            else:
                ax.set_title(f"{col} by TP53 group")

            ax.set_ylabel("Percentage of samples")
            ax.set_xlabel("")
            ax.set_xticklabels(["TP53wt", "TP53mut"], rotation=0)
            ax.legend(title=col, bbox_to_anchor=(1.02, 1))
            plt.tight_layout()
            plt.savefig(folder / f"{col}_by_group.png", dpi=300)
            plt.close()

    def mutation_heatmap(data, columns, folder):
        if not columns:
            return

        matrix = data[columns].replace({
            "WT": 0, "MUT": 1
        }).fillna(2).astype(int)

        genes = matrix.columns[(matrix == 1).any()].tolist()

        if not genes:
            return

        genes = sorted(
            genes,
            key=lambda g: (matrix[g] == 1).sum(),
            reverse=True
        )[:40]

        matrix = matrix[genes]

        plt.figure(figsize=(max(9, len(genes) * 0.3), 6))
        plt.imshow(matrix, aspect="auto", interpolation="nearest",
                   vmin=0, vmax=2, cmap="viridis")
        plt.xticks(range(len(genes)), genes, rotation=90, fontsize=7)
        plt.yticks(range(len(data)), [f"Sample {i+1}" for i in range(len(data))])
        plt.xlabel("Genes")
        plt.ylabel("Samples")
        plt.title("Mutation status (WT / MUT / Missing)")
        colorbar = plt.colorbar(ticks=[0, 1, 2])
        colorbar.ax.set_yticklabels(["WT", "MUT", "Missing"])
        plt.tight_layout()
        plt.savefig(folder / "mutation_heatmap.png", dpi=300)
        plt.close()

    # 12. FIGURES

    bar_plot(metadata, CLINICAL, FIG / "clinical")
    numeric_plot(metadata, ["age"], FIG / "clinical")

    bar_plot(metadata, EXPERIMENTAL, FIG / "experimental")

    bar_plot(metadata, STATUS, FIG / "molecular")
    numeric_plot(metadata, ["vaf_h3_K27M"], FIG / "molecular")
    mutation_heatmap(metadata, mutation_cols, FIG / "molecular")

    grouped_plot(metadata, CLINICAL, FIG / "groups")
    grouped_plot(metadata, EXPERIMENTAL, FIG / "groups")
    grouped_plot(metadata, STATUS, FIG / "groups")

    # Mutation-frequency plot with adjusted p-values for each gene.
    if not mutation_df.empty:
        plot_data = mutation_df[mutation_df["MUT"] > 0].sort_values(
            "MUT_percentage"
        )

        if not plot_data.empty:
            fig, ax = plt.subplots(
                figsize=(9, max(4, len(plot_data) * 0.3))
            )
            ax.barh(plot_data["gene"], plot_data["MUT_percentage"])
            ax.set_xlabel("MUT among non-missing annotations (%)")
            ax.set_ylabel("Gene")
            ax.set_title("Mutation frequency")

            # Add FDR annotations to the right of each gene's frequency bar.
            max_value = max(100, plot_data["MUT_percentage"].max())
            ax.set_xlim(0, max_value * 1.35)

            for y, gene in enumerate(plot_data["gene"]):
                result = get_test_result(gene)
                if result is not None:
                    p = result.get("p_adjusted", np.nan)
                    ax.text(
                        plot_data.iloc[y]["MUT_percentage"] + 1,
                        y,
                        f"{significance_label(p)}  {format_pvalue(p)} FDR",
                        va="center",
                        fontsize=7
                    )

            plt.tight_layout()
            plt.savefig(
                FIG / "molecular" / "mutation_frequency.png", dpi=300
            )
            plt.close()

    # 13. SUMMARY REPORT

    with open(OUT / "metadata_qc_report.txt", "w") as report:
        report.write("METADATA QC REPORT\n")
        report.write(f"Samples: {metadata.shape[0]}\n")
        report.write(f"Columns: {metadata.shape[1]}\n")
        report.write(f"Missing values: {metadata.isna().sum().sum()}\n")
        report.write(f"Constant variables: {len(constants)}\n")
        report.write(f"Mutation columns: {len(mutation_cols)}\n")
        report.write(f"Numerical variables: {len(numeric_cols)}\n")
        report.write(f"Categorical variables: {len(categorical_cols)}\n")
        report.write("\nSTATISTICAL TESTS\n")
        report.write("Groups: TP53wt vs TP53mut\n")
        report.write("Numeric variables: two-sided Mann-Whitney U test\n")
        report.write(
            "Categorical variables: Fisher exact (2x2 sparse), "
            "Monte Carlo chi-square (sparse 2xK), or chi-square\n"
        )
        report.write(
            "Multiple testing correction: Benjamini-Hochberg FDR\n"
        )
        report.write(
            f"Number of tests: {len(stats_df)}\n"
        )
        if not stats_df.empty:
            report.write(
                "Significant after FDR (adjusted p < 0.05): "
                f"{(stats_df['p_adjusted'] < 0.05).sum()}\n"
            )

    print("Metadata QC completed.")
    print(f"Results: {OUT.resolve()}")


if __name__ == "__main__":
    metadata_check("Data_master")
