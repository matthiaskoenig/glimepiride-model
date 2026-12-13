"""Pharmacokinetics of glimepiride, M1 and M2 by CYP2C9 genotype and by population.

The pharmacokinetic parameters of the individuals of the CYP2C9 population scan
(`GlimepirideCYP2C9Scan`, the tables in this folder) are compared by genotype
with the study data (`pk_params_studies` of `cyp2c9_data.xlsx`) and between the
populations by ethnicity (Kolmogorov-Smirnov tests with Benjamini-Hochberg
adjusted p-values). The analysis writes its figures, charts of sbmlsim drawn by
the renderer of sbmlsim-core, into `_figures` of the output directory:

    python -m pkdb_models.models.glimepiride.experiments.cyp2c9.plot_cyp2c9_pk [output_dir]
"""

import argparse
import itertools
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlutils.console import console
from scipy.stats import false_discovery_control, gaussian_kde, ks_2samp

from pkdb_models.models.glimepiride import (
    DATA_PATH_GLIMEPIRIDE,
    RESULTS_PATH_ANALYSES,
)
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)
from pkdb_models.models.glimepiride.experiments.cyp2c9.charts import (
    horizontal_box,
    range_error_bar,
)

#: the tables of the CYP2C9 population scan
CYP2C9_PATH = Path(__file__).parent

# Configuration
parameter_labels = {"cmax": "Cmax [µM]", "tmax": "Tmax [hr]", "auc": "AUC [ng*hr/ml]"}

axis_limits = {
    "auc": {"glimepiride": (0, 5000), "M1": (0, 700), "M2": (0, 450)},
    "cmax": {"glimepiride": (0.2, 1.0), "M1": (0, 0.3), "M2": (0, 0.15)},
    "tmax": {"glimepiride": (1.25, 3.5), "M1": (2.2, 5.2), "M2": (3.1, 7.5)},
}

genotypes_of_interest = ["*1/*1", "*1/*2", "*1/*3", "*3/*3"]

biogeographical_groups_order = [
    "African American/Afro-Caribbean",
    "American",
    "Central/South Asian",
    "East Asian",
    "European",
    "Latino",
    "Near Eastern",
    "Oceanian",
    "Sub-Saharan African",
]

# Colors for biogeographical groups
biogeographical_colors = [
    "#d73027",
    "#f46d43",
    "#fdae61",
    "#fee090",
    "#ffffbf",
    "#e0f3f8",
    "#abd9e9",
    "#74add1",
    "#4575b4",
]

# Figure sizes [in]
figure_size_boxplot = (14, 6)
figure_size_ridgeline = (16, 8)
figure_size_volcano = (11, 7)

#: pixels of a chart per inch of a figure of matplotlib
PX = 72.0

# Plot styling
boxplot_alpha = 0.9
boxplot_linewidth = 1.5
scatter_alpha = 0.3
scatter_size_small = 3
scatter_size_large = 7
ridgeline_overlap = 0.3
ridgeline_alpha = 0.5

# Statistical thresholds
min_samples_per_group = 5
volcano_p_threshold = 0.01
volcano_percentile_threshold = 75

# Font sizes
font_size_title = 22
font_size_axis_label = 18
font_size_tick_label = 16
font_size_genotype = 15
font_size_legend = 14

# molecular weights
Mr = GlimepirideSimulationExperiment.Mr

# Unit conversion: the units of a parameter in the tables and in the plots, and
# the fixed conversion factors (the AUC needs the molecular weight)
conversion_units: dict[str, tuple[str, str]] = {
    "tmax": ("minute", "hour"),
    "cmax": ("millimole/liter", "µM"),
    "auc": ("millimole*minute/liter", "ng*hr/ml"),
}
conversion_factors: dict[str, float] = {"tmax": 1 / 60, "cmax": 1000}

# Random state of the jitter of the study data, reproducible in the process of
# the analysis
rng = np.random.RandomState(42)


def get_conversion_info(param: str, compound: str) -> tuple[float | None, str, str]:
    """Get conversion factor and unit info for PK parameter."""
    if param == "auc":
        # Get molecular weight
        if compound == "glimepiride":
            mw = Mr["gli"].magnitude
        elif compound == "M1":
            mw = Mr["gli_m1"].magnitude
        elif compound == "M2":
            mw = Mr["gli_m2"].magnitude
        else:
            mw = None

        # AUC conversion needs molecular weight
        factor = mw * 1000 / 60 if mw else None
        return factor, *conversion_units[param]
    # Fixed conversion factors
    return conversion_factors[param], *conversion_units[param]


def convert_pk_dataframe(
    df: pd.DataFrame, params: list[str], compounds: list[str]
) -> pd.DataFrame:
    """Convert PK parameters in dataframe to appropriate units."""
    df_converted = df.copy()

    for param in params:
        converted_col = f"{param}_converted"
        df_converted[converted_col] = np.nan

        for compound in compounds:
            mask = df_converted["compound"] == compound
            if mask.any():
                factor, _, _ = get_conversion_info(param, compound)
                if factor is not None:
                    df_converted.loc[mask, converted_col] = (
                        df_converted.loc[mask, param] * factor
                    )

    return df_converted


def calculate_summary_statistics(
    df: pd.DataFrame, value_column: str, group_column: str
) -> pd.DataFrame:
    """Calculate summary statistics by group."""
    stats = df.groupby(group_column)[value_column].agg(
        mean="mean",
        median="median",
        min="min",
        Q1=lambda x: x.quantile(0.25),
        Q3=lambda x: x.quantile(0.75),
        max="max",
    )
    # the named aggregation of a column is a frame, pandas 3.1 annotates the
    # aggregation of a column as a frame or a series
    assert isinstance(stats, pd.DataFrame)
    return stats


def plot_study_data(
    plot: ChartPlot,
    row: pd.Series,
    y_pos: float,
    compound: str,
    param: str,
    alpha: float = 0.6,
    marker_size: int = 3,
) -> None:
    """Plot study data with error bars or single points.

    A value, a mean with its standard deviation or its range, or the middle
    of a range with the range, as black squares with error bars (caps of 3
    pixels), jittered on the y axis.
    """
    # Add reproducible jitter
    y_jitter = 0.6 * (rng.random() - 0.5)
    y_pos_jittered = y_pos + y_jitter

    # Get values from study row
    val_single = row.get("value_adjusted_converted", np.nan)
    val_mean = row.get("mean_adjusted_converted", np.nan)
    val_sd = row.get("sd_adjusted_converted", np.nan)
    val_min = row.get("min_adjusted_converted", np.nan)
    val_max = row.get("max_adjusted_converted", np.nan)

    # Get conversion factor
    conv_factor, _, _ = get_conversion_info(param, compound)

    if pd.isna(conv_factor):
        return

    # the marker of the value and the ends of its error bar
    value: float | None = None
    error_range: tuple[float, float] | None = None
    if not pd.isna(val_single):
        value = val_single
    elif not pd.isna(val_mean):
        value = val_mean
        if not pd.isna(val_sd):
            # Mean ± SD
            error_range = (val_mean - val_sd, val_mean + val_sd)
        elif not pd.isna(val_min) and not pd.isna(val_max):
            # Mean with min/max
            error_range = (val_min, val_max)
        else:
            return
    elif not pd.isna(val_min) and not pd.isna(val_max):
        # Only min/max - plot midpoint
        value = (val_min + val_max) / 2.0
        error_range = (val_min, val_max)
    if value is None:
        return

    if error_range is not None:
        range_error_bar(
            plot,
            error_range[0] * conv_factor,
            error_range[1] * conv_factor,
            y_pos_jittered,
            color="black",
            error_cap=3,
            width=1.0,
            opacity=alpha,
        )
    plot.curve(
        [value * conv_factor],
        [y_pos_jittered],
        line="none",
        marker="square",
        size=marker_size,
        color="black",
        opacity=alpha,
    )


def genotype_boxplots(
    df: pd.DataFrame, pk_params: list[str], compounds: list[str], output_dir: Path
) -> None:
    """Create boxplots by genotype with overlaid study data.

    A figure per parameter, a panel per compound: the horizontal box plots of
    seaborn of the simulations without outliers (the first genotype at the
    top), the study data jittered around their genotype and the mean of the
    study data (with their standard deviation) below it.
    """
    # Set up genotype positions and colors
    genotype_positions = {g: idx for idx, g in enumerate(genotypes_of_interest)}
    cyp2c9_colors = GlimepirideSimulationExperiment.cyp2c9_colors_analyses

    # Load experimental study data
    df_studies = pd.read_excel(
        DATA_PATH_GLIMEPIRIDE / "cyp2c9_data.xlsx",
        sheet_name="pk_params_studies",
        comment="#",
        engine="openpyxl",
    )

    # Filter simulation data
    df_filtered = df[df["genotype"].isin(genotypes_of_interest)].copy()

    # Print summary statistics
    for compound in compounds:
        for param in pk_params:
            df_comp = df_filtered[df_filtered["compound"] == compound].copy()
            if not df_comp.empty:
                factor, _, _ = get_conversion_info(param, compound)
                if factor is not None:
                    df_comp[param] = df_comp[param] * factor
                summary = calculate_summary_statistics(df_comp, param, "genotype")
                console.print(
                    f"\n{compound} - {param} summary by genotype:\n{summary}\n"
                )

    # Create figure for each parameter
    for param in pk_params:
        chart = Chart(
            figure_size_boxplot[0] * PX,
            figure_size_boxplot[1] * PX,
            title="Simulated vs. Observed CYP2C9 pharmacokinetic parameter - Glimepiride",
            columns=len(compounds),
            wspace=0.08,
            fonts={
                "title": font_size_title,
                "plot_title": font_size_title,
                "label": font_size_tick_label,
                "label_weight": "bold",
                "tick": 11,
                "tick_y": font_size_genotype,
            },
        )

        # Process each compound
        for ax_idx, compound in enumerate(compounds):
            plot = chart.plot(
                0,
                ax_idx,
                title=compound.title(),
                x=ChartAxis(label=parameter_labels[param], grid=True, tick_rotation=45),
                y=ChartAxis(
                    label="Genotype",
                    scale="category",
                    categories=genotypes_of_interest,
                    # the first genotype at the top
                    reverse=True,
                    min=-0.5,
                    max=len(genotypes_of_interest) - 0.5,
                    label_visible=ax_idx == 0,
                    ticks_visible=ax_idx == 0,
                    tick_marks_visible=False,
                ),
                legend=False,
            )

            # Filter and convert data
            df_comp = df_filtered[df_filtered["compound"] == compound].copy()
            if df_comp.empty:
                continue

            factor, _, _ = get_conversion_info(param, compound)
            if factor is not None:
                df_comp[param] = df_comp[param] * factor

            # Plot boxplots, colored by genotype
            for genotype, y_pos in genotype_positions.items():
                values = df_comp.loc[df_comp["genotype"] == genotype, param]
                values = values.dropna().to_numpy(dtype=float)
                if values.size:
                    horizontal_box(
                        plot,
                        y_pos,
                        values,
                        color=cyp2c9_colors[genotype],
                        opacity=boxplot_alpha,
                        width=boxplot_linewidth,
                        median_color="black",
                    )

            # Add study data points
            df_studies_comp = df_studies[
                (df_studies["measurement_type"] == param)
                & (df_studies["Substance"] == compound)
                & (df_studies["Genotype"].isin(genotypes_of_interest))
            ]

            # Track values by genotype for aggregation
            genotype_study_values: dict[str, list[float]] = {}

            for _, row_study in df_studies_comp.iterrows():
                genotype = row_study["Genotype"]
                y_pos = genotype_positions[genotype]

                # Plot individual points
                plot_study_data(
                    plot,
                    row_study,
                    y_pos,
                    compound,
                    param,
                    alpha=scatter_alpha,
                    marker_size=scatter_size_small,
                )

                # Collect values for aggregation
                val = None
                if pd.notna(row_study.get("value_adjusted_converted")):
                    val = row_study.get("value_adjusted_converted")
                elif pd.notna(row_study.get("mean_adjusted_converted")):
                    val = row_study.get("mean_adjusted_converted")
                elif pd.notna(row_study.get("min_adjusted_converted")) and pd.notna(
                    row_study.get("max_adjusted_converted")
                ):
                    val = (
                        row_study.get("min_adjusted_converted")
                        + row_study.get("max_adjusted_converted")
                    ) / 2.0

                if val is not None:
                    genotype_study_values.setdefault(genotype, []).append(val)

            # Plot aggregated study points, below their genotype
            conv_factor, _, _ = get_conversion_info(param, compound)
            if conv_factor is None:
                continue
            for genotype, values in genotype_study_values.items():
                if len(values) > 0:
                    y_pos = genotype_positions[genotype] + 0.1
                    mean_val = np.mean(values)
                    sd_val = np.std(values, ddof=1) if len(values) > 1 else None
                    plot.curve(
                        [mean_val * conv_factor],
                        [y_pos],
                        xerr=None if sd_val is None else [sd_val * conv_factor],
                        error_cap=5,
                        error_width=1.5,
                        line="none",
                        marker="square",
                        size=scatter_size_large,
                        width=1.5,
                        color="black",
                    )

        chart.save(output_dir / f"simulated_{param}_by_genotype_boxplots.svg")


def ridgeline(
    plot: ChartPlot,
    data: pd.DataFrame,
    value_col: str,
    categories: list[str],
    group_col: str = "biogeographical_group",
    color_map: dict[str, str] | None = None,
    overlap: float = 0.6,
) -> None:
    """Draw KDE ridgelines on a plot.

    The ridge of every category, its KDE scaled to a height of 0.8 above its
    baseline, the baselines `overlap` apart, the first category at the top;
    a lower ridge is drawn over the ridges above it. The y axis of the plot is
    the category axis of `ridge_axis`: a ridge of baseline `b` in units of the
    ridges is at `ridge_position(b)`, so its category labels the middle
    between its baseline and the next one.

    Args:
        plot: the plot, with the y axis of `ridge_axis`.
        data: the values by category.
        value_col: the column of the values.
        categories: the categories from the top.
        group_col: the column of the categories.
        color_map: the color of a category, blue without.
        overlap: the distance of the baselines in units of the ridges.
    """
    n = len(categories)

    def position(y: np.ndarray | float) -> np.ndarray:
        """The position of a height in units of the ridges on the category axis."""
        return n - 0.5 - np.asarray(y, dtype=float) / overlap

    # from the top, so that a lower ridge is drawn over the ridges above it
    for j, cat in enumerate(categories):
        subset = data.loc[data[group_col] == cat, value_col].dropna()
        if subset.empty:
            continue

        y_offset = (n - 1 - j) * overlap

        # Calculate kernel density estimation
        subset_min, subset_max = subset.min(), subset.max()
        range_width = subset_max - subset_min
        grid_min = max(0, subset_min - 0.5 * range_width)
        grid_max = subset_max + 0.5 * range_width
        x_grid = np.linspace(grid_min, grid_max, 300)
        kde_vals = gaussian_kde(subset)(x_grid)
        kde_vals = (kde_vals / kde_vals.max()) * 0.8  # Normalize height

        # Plot filled area under KDE curve
        face_color = color_map[cat] if (color_map and cat in color_map) else "blue"
        plot.area(
            x_grid,
            position(np.full_like(x_grid, y_offset)),
            position(y_offset + kde_vals),
            color=face_color,
            fill_opacity=ridgeline_alpha,
        )
        plot.curve(x_grid, position(y_offset + kde_vals), color="black", width=1)


def ridge_axis(categories: list[str], overlap: float, labels: bool) -> ChartAxis:
    """Get the y axis of the ridgelines of categories, see `ridgeline`.

    The category axis of the categories from the top, from the lowest baseline
    to 1 above the highest one (in units of the ridges), the categories at the
    middle between their baseline and the next one.

    Args:
        categories: the categories from the top.
        overlap: the distance of the baselines in units of the ridges.
        labels: whether the categories are shown.
    """
    n = len(categories)
    return ChartAxis(
        label_visible=False,
        scale="category",
        categories=categories,
        reverse=True,
        min=n - 0.5 - ((n - 1) * overlap + 1.0) / overlap,
        max=n - 0.5,
        ticks_visible=labels,
        tick_marks_visible=False,
    )


def pk_ridgelines_biogeographical_groups(
    df: pd.DataFrame, pk_params: list[str], compounds: list[str], output_dir: Path
) -> None:
    """Generate ridgeline plots by biogeographical groups."""
    # Create color mapping
    group_to_color = dict(
        zip(biogeographical_groups_order, biogeographical_colors, strict=True)
    )

    # Convert data to appropriate units
    df_converted = convert_pk_dataframe(df, pk_params, compounds)

    # Rename column for display
    df_converted["biogeographical_group"] = df_converted["ethnicity"]

    # Create plots for each parameter
    for param in pk_params:
        chart = Chart(
            figure_size_ridgeline[0] * PX,
            figure_size_ridgeline[1] * PX,
            columns=len(compounds),
            wspace=0.1,
            fonts={
                "title": font_size_title,
                "plot_title": font_size_title,
                "label": font_size_axis_label,
                "label_weight": "bold",
                "tick": font_size_tick_label,
                "tick_y": font_size_genotype,
            },
        )

        for ax_idx, compound in enumerate(compounds):
            # Set axis limits and labels
            x_min, x_max = axis_limits[param][compound]
            plot = chart.plot(
                0,
                ax_idx,
                title=compound.title(),
                x=ChartAxis(
                    label=parameter_labels[param], min=x_min, max=x_max, grid=True
                ),
                y=ridge_axis(
                    biogeographical_groups_order, ridgeline_overlap, ax_idx == 0
                ),
                legend=False,
            )

            # Filter data for current compound
            df_comp = df_converted[df_converted["compound"] == compound].copy()
            if df_comp.empty:
                continue

            value_col = f"{param}_converted"

            # Log KDE statistics
            for group in biogeographical_groups_order:
                subset = df_comp[df_comp["biogeographical_group"] == group][
                    value_col
                ].dropna()
                if len(subset) > 1:
                    kde = gaussian_kde(subset)
                    x_grid = np.linspace(subset.min(), subset.max(), 200)
                    y_grid = kde(x_grid)
                    mode_val = x_grid[np.argmax(y_grid)]

                    console.print(f"{compound} - {param} - {group}:", style="bold cyan")
                    console.print(
                        f"  Mode: {mode_val:.4f} | Mean: {np.mean(subset):.4f} | "
                        f"Median: {np.median(subset):.4f} | SD: {np.std(subset):.4f}"
                    )

            # Create ridgeline plot
            ridgeline(
                plot,
                data=df_comp,
                value_col=value_col,
                categories=biogeographical_groups_order,
                group_col="biogeographical_group",
                color_map=group_to_color,
                overlap=ridgeline_overlap,
            )

        chart.save(output_dir / f"ridgeline_{param}_by_biogeographical_groups.svg")


def calculate_biogeographical_pk_differences(
    df_data: pd.DataFrame,
    pk_parameters_to_test: list[str],
    compounds_to_test: list[str],
    groups_to_test: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Calculate differences in PK parameters between biogeographical groups."""
    console.print("Calculating biogeographical differences in PK parameters...")

    # Convert data
    df_converted = convert_pk_dataframe(
        df_data, pk_parameters_to_test, compounds_to_test
    )

    all_comparisons = []

    # Perform all pairwise comparisons
    for compound in compounds_to_test:
        for param in pk_parameters_to_test:
            value_col = f"{param}_converted"
            for group1, group2 in itertools.combinations(groups_to_test, 2):
                # Extract data for each group
                data1 = df_converted[
                    (df_converted["compound"].str.lower() == compound.lower())
                    & (df_converted["ethnicity"] == group1)
                ][value_col].dropna()

                data2 = df_converted[
                    (df_converted["compound"].str.lower() == compound.lower())
                    & (df_converted["ethnicity"] == group2)
                ][value_col].dropna()

                # Only compare if both groups have minimum sample size
                if (
                    len(data1) >= min_samples_per_group
                    and len(data2) >= min_samples_per_group
                ):
                    # Kolmogorov-Smirnov test
                    ks_stat, p_value = ks_2samp(data1, data2)
                    median1 = data1.median()
                    median2 = data2.median()

                    # Calculate effect sizes
                    perc_diff = np.nan
                    log2_fc = np.nan

                    if pd.notna(median1) and pd.notna(median2) and median1 != 0:
                        perc_diff = ((median2 - median1) / median1) * 100
                        if median2 > 0 and median1 > 0:
                            log2_fc = np.log2(median2 / median1)

                    # Simplify group names for display
                    group1_display = group1.split("/")[0] if "/" in group1 else group1
                    group2_display = group2.split("/")[0] if "/" in group2 else group2

                    all_comparisons.append(
                        {
                            "Compound": compound.title(),
                            "Parameter": param.upper(),
                            "Group 1": group1_display,
                            "Group 2": group2_display,
                            "KS Stat": ks_stat,
                            "Raw P-value": p_value,
                            "% Diff": perc_diff,
                            "Log2FC": log2_fc,
                            "_group1_full": group1,
                            "_group2_full": group2,
                            "_median1": median1,
                            "_median2": median2,
                        }
                    )

    stats_df_all_pairs = pd.DataFrame(all_comparisons)

    # Apply multiple testing correction
    if stats_df_all_pairs.empty or stats_df_all_pairs["Raw P-value"].isna().all():
        console.print("No valid raw p-values to adjust. Skipping FDR.")
        stats_df_all_pairs["Adj. p-value"] = np.nan
        stats_df_all_pairs["-log10 Adj. p-value"] = np.nan
        stats_df_all_pairs["Sig."] = ""
    else:
        # Benjamini-Hochberg adjusted p-values
        pvals_corrected = false_discovery_control(
            stats_df_all_pairs["Raw P-value"].fillna(1.0), method="bh"
        )
        stats_df_all_pairs["Adj. p-value"] = pvals_corrected

        # Calculate -log10 p-values
        epsilon = 1e-300
        stats_df_all_pairs["-log10 Adj. p-value"] = -np.log10(
            stats_df_all_pairs["Adj. p-value"].replace(0, epsilon).astype(float)
        )

        # Mark significance levels
        stats_df_all_pairs["Sig."] = ""
        stats_df_all_pairs.loc[stats_df_all_pairs["Adj. p-value"] < 0.001, "Sig."] = (
            "***"
        )
        stats_df_all_pairs.loc[
            (stats_df_all_pairs["Adj. p-value"] >= 0.001)
            & (stats_df_all_pairs["Adj. p-value"] < 0.01),
            "Sig.",
        ] = "**"
        stats_df_all_pairs.loc[
            (stats_df_all_pairs["Adj. p-value"] >= 0.01)
            & (stats_df_all_pairs["Adj. p-value"] < 0.05),
            "Sig.",
        ] = "*"

    # Extract highly significant results
    if "Sig." not in stats_df_all_pairs.columns:
        significant_results_table_df = pd.DataFrame()
    else:
        significant_results_table_df = stats_df_all_pairs[
            stats_df_all_pairs["Sig."].isin(["***", "**"])
        ].copy()

    final_columns_table = [
        "Compound",
        "Parameter",
        "Group 1",
        "Group 2",
        "KS Stat",
        "Adj. p-value",
        "Sig.",
        "% Diff",
    ]

    if not significant_results_table_df.empty:
        # Format table for display
        significant_results_table_df = significant_results_table_df.sort_values(
            by=["Compound", "Parameter", "Adj. p-value"]
        )

        # Format numeric columns
        table_format_cols = {
            "KS Stat": "{:.2f}",
            "Adj. p-value": "{:.2e}",
            "% Diff": "{:.1f}%",
        }
        for col, fmt_str in table_format_cols.items():
            if col in significant_results_table_df:
                significant_results_table_df[col] = significant_results_table_df[
                    col
                ].map(
                    lambda x, fmt_str=fmt_str: fmt_str.format(x) if pd.notna(x) else ""
                )

        significant_results_table_df = significant_results_table_df[final_columns_table]

        console.print("Most Significant Biogeographical Differences:")
        console.print(significant_results_table_df.to_string(index=False))
    else:
        console.print("No significant differences found (Adj. p < 0.01).")
        significant_results_table_df = pd.DataFrame(columns=final_columns_table)

    return stats_df_all_pairs, significant_results_table_df


def volcano_labels(
    labels: list[tuple[float, float, str, Literal["start", "end"]]],
    x_range: tuple[float, float],
    y_range: tuple[float, float],
    size: tuple[float, float],
    fontsize: float,
) -> list[tuple[float, float, str, Literal["start", "end"]]]:
    """Place the labels of the points of a volcano plot without overlaps.

    A label stands above its point (matplotlib's `va="bottom"`, the renderer
    centers a text at its position), on the side of its anchor half a marker
    away from its point; a label which
    does not fit into the panel on that side goes to the other side, and a
    label which overlaps a label above it moves down until it does not. The
    extents of the texts and of the panel (about 0.85 of the chart) are
    estimates in pixels.

    Args:
        labels: the x and the p-value of every point, its text and the anchor
            of the text.
        x_range: the ends of the x axis.
        y_range: the ends of the reversed log axis of the p-values, the lower
            at the top.
        size: the width and the height of the chart in pixels.
        fontsize: the font size of the labels.

    Returns:
        The position of every label, its text and its anchor.
    """
    panel_width, panel_height = 0.85 * size[0], 0.85 * size[1]
    x_low, x_high = x_range
    decades = np.log10(y_range[1] / y_range[0])

    def px_x(x: float) -> float:
        return (x - x_low) / (x_high - x_low) * panel_width

    def px_y(p: float) -> float:
        """The pixels of a p-value below the top of the panel."""
        return float(np.log10(p / y_range[0]) / decades * panel_height)

    height = 1.2 * fontsize
    boxes: list[tuple[float, float, float, float]] = []
    placed: list[tuple[float, float, str, Literal["start", "end"]]] = []
    for x, p, text, anchor in sorted(labels, key=lambda label: px_y(label[1])):
        text_width = 0.55 * fontsize * len(text)
        left = px_x(x) - text_width if anchor == "end" else px_x(x)
        if anchor == "end" and left < 0:
            anchor, left = "start", px_x(x)
        elif anchor == "start" and left + text_width > panel_width:
            anchor, left = "end", px_x(x) - text_width
        right = left + text_width
        center = px_y(p) - 0.6 * fontsize
        moved = True
        while moved:
            moved = False
            for b_left, b_right, b_top, b_bottom in boxes:
                if (
                    left < b_right
                    and b_left < right
                    and center - height / 2 < b_bottom
                    and b_top < center + height / 2
                ):
                    center = b_bottom + height / 2 + 1.0
                    moved = True
        boxes.append((left, right, center - height / 2, center + height / 2))
        # a gap of half a marker between a label and its point
        gap = (4.0 if anchor == "start" else -4.0) / panel_width * (x_high - x_low)
        placed.append(
            (
                x + gap,
                float(y_range[0] * 10 ** (center / panel_height * decades)),
                text,
                anchor,
            )
        )
    return placed


def generate_volcano_plot(
    all_pairs_df: pd.DataFrame, compound: str, param: str, output_dir: Path
) -> None:
    """Generate volcano plot for specific compound and parameter."""
    if all_pairs_df.empty:
        console.print("[Warning] No data available for volcano plot generation.")
        return

    # Filter data
    volcano_data = all_pairs_df[
        (all_pairs_df["Compound"] == compound.title())
        & (all_pairs_df["Parameter"] == param.upper())
    ].copy()

    if volcano_data.empty:
        console.print(f"No data found for {compound} {param} to generate volcano plot.")
        return

    # Prepare data for plotting
    plot_data = volcano_data.copy()
    cols_to_check = ["Adj. p-value", "% Diff", "_group1_full", "_group2_full"]

    for col in cols_to_check:
        if col in plot_data.columns:
            if col not in ["_group1_full", "_group2_full"]:
                plot_data[col] = pd.to_numeric(plot_data[col], errors="coerce")
        else:
            console.print(
                f"[Warning] Required column '{col}' missing for volcano plot."
            )
            plot_data[col] = np.nan

    # Remove invalid data
    plot_data = plot_data.dropna(
        subset=["Adj. p-value", "% Diff", "_group1_full", "_group2_full"]
    )
    plot_data = plot_data[plot_data["Adj. p-value"] > 0]

    if plot_data.empty:
        console.print(f"Not enough valid data for volcano plot ({compound} {param}).")
        return

    plot_data["Abs % Diff"] = abs(plot_data["% Diff"])

    # Quantile-based threshold
    abs_perc_diff_thresh = plot_data["Abs % Diff"].quantile(
        volcano_percentile_threshold / 100
    )
    console.print(
        f"Using {volcano_percentile_threshold}th percentile as threshold: {abs_perc_diff_thresh:.2f}%"
    )
    p_value_thresh = volcano_p_threshold

    # the p-values on a reversed log axis, the margins of matplotlib (5 % of
    # the decades)
    log_p = np.log10(plot_data["Adj. p-value"].to_numpy(dtype=float))
    margin = 0.05 * (log_p.max() - log_p.min())
    y_low, y_high = 10 ** (log_p.min() - margin), 10 ** (log_p.max() + margin)
    width, height = figure_size_volcano[0] * PX, figure_size_volcano[1] * PX
    chart = Chart(
        width,
        height,
        fonts={
            "label": font_size_axis_label,
            "label_weight": "bold",
            "tick": 11,
        },
    )
    plot = chart.plot(
        x=ChartAxis(
            label=f"Absolute Difference {compound} {param} [%]",
            min=-0.5,
            max=13,
            grid=True,
        ),
        y=ChartAxis(
            label="p-value",
            scale="log",
            min=y_low,
            max=y_high,
            reverse=True,
            grid=True,
        ),
        legend=False,
    )

    # Plot non-significant points
    non_sig_points = plot_data[
        (plot_data["Abs % Diff"] < abs_perc_diff_thresh)
        | (plot_data["Adj. p-value"] > p_value_thresh)
    ]
    plot.curve(
        non_sig_points["Abs % Diff"].to_numpy(dtype=float),
        non_sig_points["Adj. p-value"].to_numpy(dtype=float),
        line="none",
        marker="circle",
        size=np.sqrt(30),
        color="black",
        opacity=0.9,
    )

    # Plot and label significant points
    sig_points = plot_data[
        (plot_data["Abs % Diff"] >= abs_perc_diff_thresh)
        & (plot_data["Adj. p-value"] <= p_value_thresh)
    ]

    if not sig_points.empty:
        # Use square markers with tab:blue fill
        plot.curve(
            sig_points["Abs % Diff"].to_numpy(dtype=float),
            sig_points["Adj. p-value"].to_numpy(dtype=float),
            line="none",
            marker="square",
            size=np.sqrt(50),
            marker_fill="tab:blue",
            marker_edge="black",
            marker_edge_width=1,
            color="tab:blue",
        )

        # Add labels for significant points
        labels: list[tuple[float, float, str, Literal["start", "end"]]] = []
        for _, row in sig_points.iterrows():
            group1_full = str(row["_group1_full"])
            group2_full = str(row["_group2_full"])
            label_text = f"{group1_full} & {group2_full}"

            # Default label positioning
            anchor: Literal["start", "end"] = "start"

            # Custom positioning for specific pairs
            if (
                (group1_full == "Latino" and group2_full == "Oceanian")
                or (group1_full == "Oceanian" and group2_full == "Latino")
                or (group1_full == "Central/South Asian" and group2_full == "Oceanian")
                or group1_full == "African American/Afro-Caribbean"
            ):
                anchor = "end"
            labels.append((row["Abs % Diff"], row["Adj. p-value"], label_text, anchor))

        fontsize = 14
        for x_val, y_val, label_text, anchor in volcano_labels(
            labels, (-0.5, 13.0), (y_low, y_high), (width, height), fontsize
        ):
            plot.text(
                x_val,
                y_val,
                label_text,
                anchor=anchor,
                size=fontsize,
                color="black",
            )

    # Add threshold lines
    plot.rule(
        abs_perc_diff_thresh,
        orientation="vertical",
        color="black",
        line="dashed",
        width=0.7,
    )
    plot.rule(p_value_thresh, color="black", line="dashed", width=0.7)

    # Save plot
    chart.save(output_dir / f"volcano_plot_{compound}_{param}.svg")


def run(output_dir: Path) -> None:
    """Run the analysis of the pharmacokinetics by CYP2C9 genotype and population.

    The jitter of the study data is a random state of the module,
    `run_cyp2c9_analyses` runs the analysis in a process of its own.

    Args:
        output_dir: directory of the results, the figures are written into its
            `_figures` folder.
    """
    # Define parameters and compounds to analyze
    pk_params = ["auc", "tmax", "cmax"]
    compounds = ["glimepiride", "M1", "M2"]

    # Set up output directory
    output_figure_dir = output_dir / "_figures"
    output_figure_dir.mkdir(parents=True, exist_ok=True)

    # Load data, the AUC until the end of the simulation (`auc_last`) is the
    # `auc` of the analysis and of the study data
    auc_columns = {"auc_last": "auc", "auc_last_unit": "auc_unit"}
    tsv_path_all = CYP2C9_PATH / "GlimepirideCYP2C9Scan_cyp2c9_pharmacokinetics.tsv"
    df_all = pd.read_csv(tsv_path_all, sep="\t").rename(columns=auc_columns)

    tsv_path_bio = (
        CYP2C9_PATH / "GlimepirideCYP2C9Scan_ethnicities_pharmacokinetics.tsv"
    )
    df_bio = pd.read_csv(tsv_path_bio, sep="\t").rename(columns=auc_columns)

    # ===== GENOTYPE-BASED ANALYSIS =====
    genotype_boxplots(df_all, pk_params, compounds, output_dir=output_figure_dir)

    # ===== BIOGEOGRAPHICAL GROUP-BASED ANALYSIS =====
    pk_ridgelines_biogeographical_groups(
        df_bio, pk_params, compounds, output_dir=output_figure_dir
    )

    # ===== STATISTICAL COMPARISONS =====
    all_pairs_df, _ = calculate_biogeographical_pk_differences(
        df_data=df_bio,
        pk_parameters_to_test=pk_params,
        compounds_to_test=compounds,
        groups_to_test=biogeographical_groups_order,
    )

    # ===== VOLCANO PLOT =====
    generate_volcano_plot(all_pairs_df, "Glimepiride", "AUC", output_figure_dir)


def main() -> None:
    """Run the analysis into the given directory."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "output_dir",
        nargs="?",
        type=Path,
        default=RESULTS_PATH_ANALYSES,
        help="directory of the results (default: the CYP2C9 analyses of the model)",
    )
    run(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()
