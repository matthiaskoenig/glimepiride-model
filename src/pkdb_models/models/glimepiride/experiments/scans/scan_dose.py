"""Dose scan of the glimepiride pharmacokinetics.

The oral dose of glimepiride is scanned from 0.25 to 9 mg. The figure shows the pharmacokinetic parameters of glimepiride and its metabolites M1 and
M2 over the dose together with the data of the studies
(`dose_dependency_data.xlsx`).
"""

from typing import ClassVar, TypedDict, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import Data
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.glimepiride import DATA_PATH_GLIMEPIRIDE, MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class PlotConfig(TypedDict):
    """Configuration of the figure."""

    #: width and height in inches
    figure_size: tuple[float, float]
    #: compounds of the rows
    compounds: list[str]
    #: PK parameters of the columns and their labels
    pk_params: list[str]
    param_labels: list[str]


class GlimepirideDoseScan(GlimepirideSimulationExperiment):
    """Scans dose dependency in glimepiride pharmacokinetics.

    In a run over the draws of the fitted parameters (`run_simulation
    pkdb_models.models.glimepiride --uncertainty`) every dose is simulated for
    every draw; the figure draws the median of the draws with the band of
    their quantiles.
    """

    # Configuration: every 0.25 mg
    dose_range = np.linspace(0.25, 9.0, num=36)

    # Plotting configuration
    plot_config: ClassVar[PlotConfig] = {
        "figure_size": (16, 12),
        "compounds": ["glimepiride", "M1", "M2"],
        "pk_params": ["cmax", "tmax", "auc_last", "thalf"],
        "param_labels": ["Cmax", "Tmax", "AUC", "Half-life"],
    }

    @override
    def simulations(self) -> dict[str, Scan]:
        return {
            "dose_scan": Scan(
                simulation=Simulation(
                    time_unit="hr",
                    end=24,
                    # the simulation does not set what the dimension scans,
                    # the dimension would replace it
                    preinit_changes={
                        **self.default_changes(),
                        "f_renal_function": Q(1.0, "dimensionless"),
                        "CP_severity": Q(0.0, "dimensionless"),
                    },
                ),
                dimensions=[
                    Dimension(
                        "dim_scan",
                        values={"PODOSE_gli": Q(self.dose_range, "mg")},
                    )
                ],
            )
        }

    @override
    def data(self) -> dict[str, Data]:
        self.add_selections_data(
            selections=[
                "time",
                "PODOSE_gli",
                "Carm_gli",
                "Carm_gli_m1",
                "Carm_gli_m2",
                "Aurine_gli_m1",
                "Aurine_gli_m2",
                "Afeces_gli",
                "Afeces_gli_m1",
                "Afeces_gli_m2",
            ]
        )
        return {}

    @override
    def charts(self) -> dict[str, Chart]:
        # Calculate PK parameters
        pk_df = self._calculate_pk_data()

        # Load study data
        df_study = self._load_study_data()

        # Create figure
        fig = self._create_dose_dependency_figure(pk_df, df_study)

        return {"pk_parameters_dose": fig}

    def _calculate_pk_data(self) -> pd.DataFrame:
        """Calculate the PK parameters of the scan, the median and band of the draws."""
        res = self.results["task_dose_scan"]
        pk_df = self.scan_pk(res, "dose", self.dose_range)

        # Convert units for all compounds
        compound_mr = {
            "glimepiride": self.Mr["gli"].m,
            "M1": self.Mr["gli_m1"].m,
            "M2": self.Mr["gli_m2"].m,
        }
        for compound, mr in compound_mr.items():
            self._convert_units(pk_df, compound, mr)

        return self.pk_band(pk_df)

    def _convert_units(self, pk_df: pd.DataFrame, compound: str, mr: float) -> None:
        """Convert units for a compound."""
        mask = pk_df["compound"] == compound
        if not mask.any():
            return

        # factor and new unit by parameter
        conversions: dict[str, tuple[float, str]] = {
            "tmax": (1 / 60, "hr"),
            "thalf": (1 / 60, "hr"),
            "cmax": (mr * 1000, "ng/ml"),
            "auc_last": ((mr * 1000) / 60, "ng*hr/ml"),
        }

        for column, (factor, new_unit) in conversions.items():
            if column in pk_df.columns:
                pk_df.loc[mask, column] = pk_df.loc[mask, column] * factor
                pk_df.loc[mask, f"{column}_unit"] = new_unit

    def _load_study_data(self) -> pd.DataFrame:
        """Load and prepare study data."""
        study_data_path = DATA_PATH_GLIMEPIRIDE / "dose_dependency_data.xlsx"
        df_study = pd.read_excel(study_data_path, sheet_name="Tab1", comment="#")

        # Convert numeric columns
        numeric_columns = [
            c for c in df_study.columns if c.endswith(("_mean", "_sd")) or c == "Dose"
        ]
        for col in numeric_columns:
            if col in df_study.columns:
                df_study[col] = pd.to_numeric(df_study[col], errors="coerce")

        return df_study

    def _create_dose_dependency_figure(
        self, pk_df: pd.DataFrame, df_study: pd.DataFrame
    ) -> Chart:
        """Create the dose dependency figure.

        The legend of the simulation and the study data is below the panels,
        in two columns, as matplotlib's legend of the figure.
        """
        config = self.plot_config
        width, height = config["figure_size"]
        chart = Chart(
            width * 72.0,
            height * 72.0,
            title="Glimepiride Pharmacokinetics - Dose Dependency",
            rows=len(config["compounds"]),
            columns=len(config["pk_params"]),
            # the fonts of the matplotlib figure
            fonts={
                "title": 20,
                "title_weight": "bold",
                "plot_title": 16,
                "label": 14,
                "label_weight": "bold",
                "tick": 10,
                "legend": 15,
            },
            # the legend of the figure below the panels
            legend_position="bottom",
            legend_columns=2,
        )

        # Data by compound
        df_by_compound = {c: pk_df[pk_df["compound"] == c] for c in config["compounds"]}

        # Plot each compound and parameter
        for row, compound in enumerate(config["compounds"]):
            df_compound = df_by_compound.get(compound, pd.DataFrame())

            for col, param in enumerate(config["pk_params"]):
                plot = chart.plot(
                    row,
                    col,
                    # column titles
                    title=config["param_labels"][col] if row == 0 else None,
                    x=self._x_axis(row),
                    y=self._y_axis(col, compound, param, df_compound),
                    legend=row == 0 and col == 0,
                )
                # Plot data
                if not df_compound.empty:
                    self._plot_simulation_line(plot, df_compound, param)
                self._plot_study_data(plot, df_study, compound, param)

        return chart

    def _x_axis(self, row: int) -> ChartAxis:
        """Get the dose axis of a panel, labeled in the last row."""
        return ChartAxis(
            label="Glimepiride Dose [mg]",
            min=0.0,
            max=float(self.dose_range.max()) * 1.05,
            grid=True,
            label_visible=row == len(self.plot_config["compounds"]) - 1,
        )

    def _y_axis(
        self, col: int, compound: str, param: str, df_compound: pd.DataFrame
    ) -> ChartAxis:
        """Get the axis of the PK parameter of a panel.

        Args:
            col: column of the subplot, the index of the PK parameter.
            compound: compound of the subplot.
            param: PK parameter of the subplot.
            df_compound: PK parameters of the compound.
        """
        # Get unit
        unit = ""
        if not df_compound.empty and f"{param}_unit" in df_compound.columns:
            valid_units = df_compound[f"{param}_unit"].dropna()
            if not valid_units.empty:
                unit = valid_units.iloc[0]

        param_label = self.plot_config["param_labels"][col]
        y_label = f"{compound} {param_label}"
        if unit:
            y_label += f" [{unit}]"
        return ChartAxis(label=y_label, min=0.0, grid=True)

    def _plot_simulation_line(
        self, plot: ChartPlot, df_compound: pd.DataFrame, param: str
    ) -> None:
        """Plot simulation line."""
        if "dose" in df_compound.columns and param in df_compound.columns:
            df_sorted = df_compound.sort_values(by="dose")
            self.fill_band(plot, df_sorted["dose"], df_sorted, param, "black")
            plot.curve(
                df_sorted["dose"].to_numpy(dtype=float),
                df_sorted[param].to_numpy(dtype=float),
                color="black",
                width=2.0,
                label="Simulation",
                legend="Simulation",
            )

    def _plot_study_data(
        self, plot: ChartPlot, df_study: pd.DataFrame, compound: str, param: str
    ) -> None:
        """Plot study data points, colored by dose.

        The legend shows the study data as an open square.
        """
        compound_prefixes = {"glimepiride": "gli", "M1": "m1", "M2": "m2"}
        if compound not in compound_prefixes:
            return

        prefix = compound_prefixes[compound]
        # the study data names the AUC `auc`
        study_param = "auc" if param == "auc_last" else param
        mean_col = f"{prefix}_{study_param}_mean"
        sd_col = f"{prefix}_{study_param}_sd"

        if mean_col not in df_study.columns or "Dose" not in df_study.columns:
            return

        valid_study_data = df_study.dropna(subset=[mean_col, "Dose"])

        for _, row in valid_study_data.iterrows():
            color = self.dose_colors.get(row["Dose"], "gray")
            yerr = row[sd_col] if sd_col in row and pd.notna(row[sd_col]) else None

            plot.curve(
                [row["Dose"]],
                [row[mean_col]],
                yerr=None if yerr is None else [yerr],
                error_cap=3.0,
                error_width=1.5,
                line="none",
                marker="square",
                size=8.0,
                color="black",
                marker_fill=color,
                marker_edge="black",
            )
        # the entry of the study data
        plot.curve(
            [np.nan],
            [np.nan],
            line="none",
            marker="square",
            size=8.0,
            color="black",
            marker_fill="white",
            marker_edge="black",
            label="Study Data",
            legend="Study Data",
        )


if __name__ == "__main__":
    output_dir_name = "GlimepirideDoseScan"
    MODEL.run_experiments(
        experiment_classes=GlimepirideDoseScan,
        output_dir=output_dir_name,
        save_results=True,
    )
