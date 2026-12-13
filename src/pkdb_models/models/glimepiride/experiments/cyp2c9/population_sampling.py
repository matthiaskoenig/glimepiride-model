"""Sampling of the CYP2C9 activities of the alleles, genotypes and populations.

The activity of an allele is lognormal with the shape of the intrinsic
clearances of Yang2012 (`analyze_cyp2c9_activity`), the activity of a genotype
the mean of its two alleles, and the activities of a population are sampled
with the frequencies of the genotypes by ethnicity (`cyp2c9_data.xlsx`). The
analysis writes its tables and figures, charts of sbmlsim drawn by the
renderer of sbmlsim-core, into the output directory:

    python -m pkdb_models.models.glimepiride.experiments.cyp2c9.population_sampling [output_dir]

`stacked_hist_ethnicities_individual` and `create_genotype_legend_svg` create
the single histograms and the legend of the world map of the populations; the
run of the analysis does not call them.
"""

import argparse
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlutils.console import console
from scipy import stats
from scipy.stats import gaussian_kde

from pkdb_models.models.glimepiride import (
    DATA_PATH_GLIMEPIRIDE,
    RESULTS_PATH_ANALYSES,
)
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)
from pkdb_models.models.glimepiride.experiments.cyp2c9.analyze_cyp2c9_activity import (
    get_lognorm_pars,
)
from pkdb_models.models.glimepiride.experiments.cyp2c9.charts import (
    desaturate,
    horizontal_box,
    kde_curve,
    legend_entry,
    legend_patch,
    stacked_histogram,
)

#: seed of the random samples of the analysis
SEED = 111

#: a function which samples the activities of a genotype
DiplotypeSampler = Callable[..., np.ndarray]

cyp2c9_allele_activity = GlimepirideSimulationExperiment.cyp2c9_allele_activity
cyp2c9_colors = GlimepirideSimulationExperiment.cyp2c9_colors_analyses
populations: list[str] = [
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
genotypes_of_interest = ["*1/*1", "*1/*2", "*1/*3", "*3/*3"]

#: the groups of the stacked histograms from the bottom, the key genotypes and
#: the other genotypes on top (the hue order of seaborn, which stacks its last
#: hue at the bottom)
stack_order = ["*1/*1", "*1/*2", "*1/*3", "*3/*3", "other"]

#: the bins of the histograms of the activities
activity_bins = np.linspace(0, 4, 31)

#: the colors of the populations of the box plots
population_colors = [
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


def calculate_kde_mode(
    data: np.ndarray, grid_min: float = 0, grid_max: float = 4, num_points: int = 200
) -> tuple[float, gaussian_kde, np.ndarray, np.ndarray] | tuple[None, None, None, None]:
    """Calculate distribution mode using KDE."""
    if len(data) <= 1:
        return None, None, None, None
    x_grid = np.linspace(grid_min, grid_max, num_points)
    kde = gaussian_kde(data)
    y_grid = kde(x_grid)
    mode_idx = np.argmax(y_grid)
    return x_grid[mode_idx], kde, x_grid, y_grid


def population_top(pop_df: pd.DataFrame) -> float:
    """Get the largest value of the stacked histogram and the KDE of a population."""
    activity = pop_df["activity"].to_numpy(dtype=float)
    counts, _ = np.histogram(activity, bins=activity_bins)
    _, density = kde_curve(activity)
    stack = counts / (len(activity) * np.diff(activity_bins))
    return max(float(stack.max()), float(density.max()))


def population_histogram(
    plot: ChartPlot,
    pop_df: pd.DataFrame,
    color_dict: dict[str, str],
    fill_opacity: float,
) -> None:
    """Draw the stacked histogram of the activities of a population and its KDE.

    The histogram of the key genotypes and the other genotypes stacked by
    `stack_order` (the stacked density histogram of seaborn, 30 bins from 0 to
    4) and the kernel density estimate of all activities as a black line.

    Args:
        plot: the plot.
        pop_df: the activities (`activity`) and the genotypes
            (`genotype_interest`) of the samples.
        color_dict: the colors of the groups of the stack.
        fill_opacity: the opacity of the bars.
    """
    groups = [
        (
            pop_df.loc[pop_df["genotype_interest"] == group, "activity"].to_numpy(),
            color_dict[group],
        )
        for group in stack_order
    ]
    stacked_histogram(
        plot, groups, activity_bins, total=len(pop_df), fill_opacity=fill_opacity
    )
    grid, density = kde_curve(pop_df["activity"].to_numpy(dtype=float))
    plot.curve(grid, density, color="black", width=2)


def filter_diplotypes(
    df_diplotype: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Filter diplotypes based on available allele activities."""

    def filter_diplotype(diplotype_str: str) -> bool:
        a1, a2 = diplotype_str.split("/")
        return (a1 in cyp2c9_allele_activity) and (a2 in cyp2c9_allele_activity)

    mask_removed = ~df_diplotype["CYP2C9_allele"].apply(filter_diplotype)
    return df_diplotype[~mask_removed].copy(), df_diplotype[mask_removed].copy()


def format_scientific(value: float | str | None, precision: int = 4) -> str:
    """Format numbers based on magnitude."""
    if value is None or value == "" or pd.isna(value):
        return "0"

    value = float(value)

    if value == 0:
        return "0"

    if abs(value) < 10 ** (-precision):
        return f"{value:.2e}"

    return f"{value:.{precision}f}".rstrip("0").rstrip(".")


def save_excluded_genotypes(
    df_diplotype_excluded: pd.DataFrame, populations: list[str], output_dir: Path
) -> None:
    """Save summary of excluded genotypes."""
    excluded_df = df_diplotype_excluded.sort_values(by="mean_freq", ascending=False)

    # Calculate totals
    population_totals = {pop: excluded_df[pop].sum() for pop in populations}
    total_excluded_freq = excluded_df["mean_freq"].sum()

    # Create summary row
    summary_data = {"CYP2C9_allele": "TOTAL", "mean_freq": total_excluded_freq}
    summary_data.update({pop: population_totals[pop] for pop in populations})

    # Add summary row
    summary_df = pd.DataFrame([summary_data])
    excluded_df_with_summary = pd.concat([excluded_df, summary_df], ignore_index=True)

    # Format values
    for col in [*populations, "mean_freq"]:
        excluded_df_with_summary[col] = excluded_df_with_summary[col].apply(
            format_scientific
        )

    # Save to CSV
    excluded_output_path = output_dir / "excluded_genotypes_summary.csv"
    excluded_df_with_summary.to_csv(excluded_output_path, index=False)

    # Log summary
    console.print(f"Total excluded frequency: {total_excluded_freq:.4f}")
    console.print("Top excluded diplotypes:")
    for _, row in excluded_df.head(5).iterrows():
        console.print(f"  • {row['CYP2C9_allele']}: {row['mean_freq']:.4f}")

    console.rule(style="red")


def read_and_filter_excel(
    excel_path: Path, output_dir: Path, export_csv: bool = True
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Read the frequencies of the alleles and genotypes, without unknown alleles.

    Args:
        excel_path: path of `cyp2c9_data.xlsx`.
        output_dir: directory of the tables of the excluded and the non-empty
            diplotypes.
        export_csv: write the non-empty diplotypes.

    Returns:
        The activities of the studies, the frequencies of the alleles and of the
        diplotypes whose alleles have an activity.
    """
    df_activity = pd.read_excel(excel_path, sheet_name="activity_studies", comment="#")
    df_allele = pd.read_excel(excel_path, sheet_name="allele_frequencies", comment="#")
    df_diplotype_original = pd.read_excel(
        excel_path, sheet_name="diplotype_frequencies", comment="#"
    )

    df_filled = df_diplotype_original[populations].fillna(0.0)
    row_sums = df_filled.sum(axis=1)
    df_diplotype_nonempty = df_diplotype_original[row_sums != 0].copy()
    df_diplotype_nonempty["mean_freq"] = (
        df_diplotype_nonempty[populations].fillna(0).mean(axis=1)
    )
    df_diplotype_nonempty = df_diplotype_nonempty.sort_values(
        by="mean_freq", ascending=False
    )

    # optionally export a reproducible snapshot to results
    output_dir.mkdir(parents=True, exist_ok=True)
    if export_csv:
        df_diplotype_nonempty.to_csv(output_dir / "diplotype_nonempty.csv", index=False)

    df_allele_filtered = df_allele[
        df_allele["CYP2C9_allele"].isin(cyp2c9_allele_activity.keys())
    ].copy()
    df_diplotype_filtered, df_diplotype_excluded = filter_diplotypes(
        df_diplotype_nonempty
    )

    console.rule("[bold red]EXCLUDED DIPLOTYPES[/bold red]", style="red")
    console.print(
        f"Original: {df_diplotype_nonempty.shape[0]} | "
        f"Included: {df_diplotype_filtered.shape[0]} | "
        f"Excluded: {df_diplotype_excluded.shape[0]}"
    )

    if not df_diplotype_excluded.empty:
        save_excluded_genotypes(df_diplotype_excluded, populations, output_dir)

    return df_activity, df_allele_filtered, df_diplotype_filtered


def sample_allele(allele: str, shape: float, n: int = 100000) -> np.ndarray:
    """Sample from allele distribution with mean-based scaling."""
    mean_val = cyp2c9_allele_activity[allele]
    scale = mean_val / np.exp(shape**2 / 2)
    return stats.lognorm.rvs(s=shape, scale=scale, size=n)


def sample_diplotype(
    allele1: str, allele2: str, shape: float, n: int = 100000
) -> np.ndarray:
    """Sample genotype activity by averaging allele samples."""
    s1 = sample_allele(allele1, shape, n=n)
    s2 = sample_allele(allele2, shape, n=n)
    return (s1 + s2) / 2


def collect_population_samples(
    df_dipl_f: pd.DataFrame,
    shape: float,
    sample_diplotype_func: DiplotypeSampler,
    total_samples: int,
    ethnicity: str,
) -> pd.DataFrame:
    """Collect activity samples based on genotype frequencies."""
    population_data = []
    for _, row in df_dipl_f.iterrows():
        genotype = row["CYP2C9_allele"]
        freq = row.get(ethnicity, 0.0)
        if pd.isna(freq) or freq == 0 or total_samples * freq < 1:
            continue

        count = int(total_samples * freq)
        a1, a2 = genotype.split("/")
        genotype_samples = sample_diplotype_func(a1, a2, shape, n=count)

        for val in genotype_samples:
            population_data.append({"activity": val, "genotype": genotype})

    return pd.DataFrame(population_data)


def analyze_sampled_genotypes(
    df_dipl_f: pd.DataFrame,
    shape: float,
    sample_diplotype_func: DiplotypeSampler,
    total_samples: int,
    output_dir: Path,
) -> None:
    """Analyze actual genotypes sampled during simulation by ethnicity.

    The sampled frequencies may differ from the theoretical frequencies due to
    random sampling and rounding effects, especially for rare genotypes.
    """
    console.rule(
        "[bold yellow]SAMPLED GENOTYPES BY ETHNICITY[/bold yellow]", style="yellow"
    )
    sampling_counts = []

    for ethnicity in populations:
        # Get population samples
        pop_df = collect_population_samples(
            df_dipl_f, shape, sample_diplotype_func, total_samples, ethnicity
        )
        if pop_df.empty:
            continue

        # Count genotypes
        genotype_counts = pop_df["genotype"].value_counts().reset_index()
        genotype_counts.columns = ["genotype", "count"]
        genotype_counts["frequency"] = genotype_counts["count"] / total_samples
        genotype_counts["ethnicity"] = ethnicity
        sampling_counts.append(genotype_counts)

        # Print summary
        console.print(f"{ethnicity}: {len(genotype_counts)} genotypes sampled")

    # Create summary table
    if sampling_counts:
        sampled_df = pd.concat(sampling_counts, ignore_index=True)
        pivot_df = sampled_df.pivot_table(
            index="genotype", columns="ethnicity", values="frequency", fill_value=0
        ).reset_index()

        # Add mean frequency
        pivot_df["mean_freq"] = pivot_df.drop("genotype", axis=1).mean(axis=1)
        pivot_df = pivot_df.sort_values("mean_freq", ascending=False)

        # Calculate totals for each ethnicity
        population_totals = {
            pop: pivot_df[pop].sum() for pop in populations if pop in pivot_df.columns
        }
        total_mean_freq = pivot_df["mean_freq"].mean()

        # Create summary row
        summary_data = {"genotype": "TOTAL", "mean_freq": total_mean_freq}
        summary_data.update({pop: population_totals.get(pop, 0) for pop in populations})

        # Add summary row to pivot_df
        summary_df = pd.DataFrame([summary_data])
        pivot_df_with_summary = pd.concat([pivot_df, summary_df], ignore_index=True)

        # Apply format_scientific to all numeric columns
        formatted_df = pivot_df_with_summary.copy()
        for col in [*populations, "mean_freq"]:
            if col in formatted_df.columns:
                formatted_df[col] = formatted_df[col].apply(format_scientific)

        # Save to CSV
        pivot_path = output_dir / "sampled_genotypes_by_ethnicity.csv"
        formatted_df.to_csv(pivot_path, index=False)


def stacked_hist_ethnicites(
    df_dipl_f: pd.DataFrame,
    shape: float,
    sample_diplotype_func: DiplotypeSampler,
    total_samples: int,
    genotypes_of_interest: list[str],
    fig_path: Path | None = None,
) -> None:
    """Plot stacked histograms highlighting key genotypes."""
    color_dict = cyp2c9_colors.copy()
    color_dict["other"] = "darkgrey"

    console.rule("[bold blue]ETHNICITY ACTIVITY STATISTICS[/bold blue]", style="blue")
    console.print(
        f"{'Ethnicity':<30} {'Mode':<10} {'Mean':<10} {'Median':<10} {'SD':<10}"
    )
    console.rule(style="blue")

    # the samples of the populations and the modes of their KDEs
    samples: dict[str, tuple[pd.DataFrame, float | None]] = {}
    for ethnicity in populations:
        pop_df = collect_population_samples(
            df_dipl_f, shape, sample_diplotype_func, total_samples, ethnicity
        )
        if pop_df.empty:
            continue

        pop_df["genotype_interest"] = pop_df["genotype"].apply(
            lambda g: g if g in genotypes_of_interest else "other"
        )

        # Calculate statistics
        x_data = pop_df["activity"].dropna().values
        mode_val, _, _, _ = calculate_kde_mode(x_data)
        mean_val = np.mean(x_data)
        median_val = np.median(x_data)
        sd_val = np.std(x_data)

        if mode_val is not None:
            console.print(
                f"{ethnicity:<30} {mode_val:.3f}     {mean_val:.3f}     "
                f"{median_val:.3f}     {sd_val:.3f}"
            )
        samples[ethnicity] = (pop_df, mode_val)

    # the panels share their axes, with the ticks at the outer panels only
    top = 1.05 * max([population_top(pop_df) for pop_df, _ in samples.values()] + [0.0])
    chart = Chart(
        16 * 72.0,
        12 * 72.0,
        title="CYP2C9 Key Genotypes - Activity Distribution by Ethnicity",
        rows=3,
        columns=3,
        hspace=0.25,
        wspace=0.12,
        fonts={
            "title": 22,
            "plot_title": 14,
            "label": 16,
            "label_weight": "bold",
            "tick": 11,
            "legend": 12,
        },
        # the legend of the figure below the panels, in one row
        legend_position="bottom",
        legend_columns=6,
    )
    for k, ethnicity in enumerate(populations):
        row, column = k // 3, k % 3
        plot = chart.plot(
            row,
            column,
            title=ethnicity,
            x=ChartAxis(
                label="Activity",
                min=0,
                max=3.0,
                grid=True,
                label_visible=row == 2,
                ticks_visible=row == 2,
            ),
            y=ChartAxis(
                label="Density",
                min=0,
                max=top if top > 0 else None,
                grid=True,
                label_visible=column == 0,
                ticks_visible=column == 0,
            ),
            # the entries of the legend of the figure below the panels
            legend=(row, column) == (1, 2),
        )
        if (row, column) == (1, 2):
            for group, label in [
                ("*1/*1", "*1/*1"),
                ("*1/*2", "*1/*2"),
                ("*1/*3", "*1/*3"),
                ("*3/*3", "*3/*3"),
                ("other", "Other genotypes"),
            ]:
                legend_patch(
                    plot, label, color="black", fill=color_dict[group], fill_opacity=1.0
                )
            legend_entry(plot, "KDE mode", line="dashed", color="black", width=1.5)
        if ethnicity not in samples:
            continue
        pop_df, mode_val = samples[ethnicity]

        # Plot histogram and KDE
        population_histogram(plot, pop_df, color_dict, fill_opacity=0.7)

        if mode_val is not None:
            plot.rule(
                mode_val,
                orientation="vertical",
                color="black",
                line="dashed",
                width=1.5,
            )

    if fig_path is not None:
        chart.save(fig_path)


def boxplots_ethnicities(
    df_dipl_f: pd.DataFrame,
    shape: float,
    sample_diplotype_func: DiplotypeSampler,
    total_samples: int,
    fig_path: Path | None = None,
) -> None:
    """Create boxplots of CYP2C9 activity by ethnicity.

    The horizontal box plots of seaborn without outliers, the first population
    at the top, the boxes at an opacity of 0.8.
    """
    # Collect samples
    boxplot_data = []
    for ethnicity in populations:
        pop_df = collect_population_samples(
            df_dipl_f, shape, sample_diplotype_func, total_samples, ethnicity
        )
        if not pop_df.empty:
            for _, row in pop_df.iterrows():
                boxplot_data.append(
                    {"activity": row["activity"], "ethnicity": ethnicity}
                )

    df_box = pd.DataFrame(boxplot_data)

    # Log statistics
    console.rule("[bold green]ETHNICITY BOXPLOT STATISTICS[/bold green]", style="green")
    console.print(
        f"{'Ethnicity':<30} {'Mean':<10} {'Median':<10} {'Q1':<10} {'Q3':<10}"
    )
    console.rule(style="green")

    for ethnicity, group in df_box.groupby("ethnicity"):
        mean = group["activity"].mean()
        median = group["activity"].median()
        q1 = group["activity"].quantile(0.25)
        q3 = group["activity"].quantile(0.75)

        console.print(
            f"{ethnicity:<30} {mean:.3f}     {median:.3f}     {q1:.3f}     {q3:.3f}"
        )

    # Create boxplot
    chart = Chart(
        10 * 72.0,
        6 * 72.0,
        title="CYP2C9 Activity by Ethnicity",
        fonts={
            "title": 22,
            "label": 16,
            "label_weight": "bold",
            "tick": 11,
            "tick_y": 16,
        },
    )
    plot = chart.plot(
        x=ChartAxis(label="Activity", grid=True),
        y=ChartAxis(
            label="",
            label_visible=False,
            scale="category",
            categories=populations,
            # the first population at the top
            reverse=True,
            min=-0.5,
            max=len(populations) - 0.5,
            grid=True,
            tick_marks_visible=False,
        ),
        legend=False,
    )
    for k, (ethnicity, color) in enumerate(
        zip(populations, population_colors, strict=True)
    ):
        values = df_box.loc[df_box["ethnicity"] == ethnicity, "activity"].to_numpy()
        if values.size:
            # the palette desaturated as seaborn draws it
            horizontal_box(
                plot, k, values, color=desaturate(color, 0.75), opacity=0.8, width=1.25
            )

    if fig_path is not None:
        chart.save(fig_path)


def stacked_hist_ethnicities_individual(
    df_dipl_f: pd.DataFrame,
    shape: float,
    sample_diplotype_func: DiplotypeSampler,
    total_samples: int,
    genotypes_of_interest: list[str],
    output_dir: Path | None = None,
) -> None:
    """Plot stacked histograms separately for world map."""
    color_dict = cyp2c9_colors.copy()
    color_dict["other"] = "darkgrey"

    if output_dir is not None:
        output_dir.mkdir(parents=True, exist_ok=True)

    for ethnicity in populations:
        pop_df = collect_population_samples(
            df_dipl_f, shape, sample_diplotype_func, total_samples, ethnicity
        )
        if pop_df.empty:
            continue

        pop_df["genotype_interest"] = pop_df["genotype"].apply(
            lambda g: g if g in genotypes_of_interest else "other"
        )

        x_data = pop_df["activity"].dropna().values
        mean_val = np.mean(x_data)  # Calculate mean instead of mode

        # the axes without lines, grid and labels
        top = 1.05 * population_top(pop_df)
        chart = Chart(
            8 * 72.0,
            6 * 72.0,
            fonts={"tick": 25},
        )
        plot = chart.plot(
            x=ChartAxis(label_visible=False, min=0, max=2.5, line_visible=False),
            y=ChartAxis(label_visible=False, min=0, max=top, line_visible=False),
            legend=False,
        )
        population_histogram(plot, pop_df, color_dict, fill_opacity=1.0)

        # Draw mean line
        plot.rule(
            mean_val, orientation="vertical", color="black", line="dashed", width=2
        )

        # Add mean annotation at the top of the plot, the text below the height
        plot.text(
            mean_val,
            top * 0.84,
            f"Mean: {mean_val:.2f}",
            size=30,
            weight="bold",
            color="black",
        )

        if output_dir is not None:
            fig_path = (
                output_dir
                / f"ethnicity_activity_{ethnicity.replace('/', '_').replace(' ', '_')}.svg"
            )
            chart.save(fig_path)


def create_genotype_legend_svg(output_path: Path | None = None) -> None:
    """Create a standalone SVG legend for CYP2C9 genotypes.

    A chart of a plot without axes, which shows the legend of the genotypes in
    its center under the title.
    """
    # Set up colors
    color_dict = cyp2c9_colors.copy()
    color_dict["other"] = "darkgrey"

    chart = Chart(
        2.5 * 72.0,
        3 * 72.0,
        title="Genotypes",
        fonts={"title": 14, "legend": 12},
    )
    hidden = ChartAxis(
        label_visible=False, ticks_visible=False, line_visible=False, min=0, max=1
    )
    plot = chart.plot(x=hidden, y=hidden, legend_loc="center")
    for group, label in [
        ("*1/*1", "*1/*1"),
        ("*1/*2", "*1/*2"),
        ("*1/*3", "*1/*3"),
        ("*3/*3", "*3/*3"),
        ("other", "Other"),
    ]:
        legend_patch(
            plot, label, color="black", fill=color_dict[group], fill_opacity=1.0
        )

    # Save the figure
    if output_path is not None:
        chart.save(output_path)


def run(output_dir: Path) -> None:
    """Run the sampling of the CYP2C9 activities of the populations.

    The analysis sets the seed of the random numbers globally,
    `run_cyp2c9_analyses` runs it in a process of its own.

    Args:
        output_dir: directory of the results, the tables are written into it,
            the figures into its `_figures` folder.
    """
    np.random.seed(SEED)

    # Load parameters and data
    lognorm_pars = get_lognorm_pars()
    shape_all = lognorm_pars["All"]["shape"]

    excel_path = DATA_PATH_GLIMEPIRIDE / "cyp2c9_data.xlsx"
    _, _, df_dipl_f = read_and_filter_excel(excel_path, output_dir)
    df_dipl_f = df_dipl_f.sort_values(by="mean_freq", ascending=False)

    output_figure_dir = output_dir / "_figures"
    output_figure_dir.mkdir(parents=True, exist_ok=True)

    analyze_sampled_genotypes(
        df_dipl_f,
        shape_all,
        sample_diplotype,
        total_samples=100000,
        output_dir=output_dir,
    )

    stacked_hist_ethnicites(
        df_dipl_f=df_dipl_f,
        shape=shape_all,
        sample_diplotype_func=sample_diplotype,
        total_samples=100000,
        genotypes_of_interest=genotypes_of_interest,
        fig_path=output_figure_dir / "ethnicity_activity_distribution.svg",
    )

    boxplots_ethnicities(
        df_dipl_f=df_dipl_f,
        shape=shape_all,
        sample_diplotype_func=sample_diplotype,
        total_samples=100000,
        fig_path=output_figure_dir / "ethnicity_activity_boxplots.svg",
    )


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
