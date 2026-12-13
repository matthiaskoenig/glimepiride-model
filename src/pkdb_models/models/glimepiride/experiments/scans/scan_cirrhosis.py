"""Cirrhosis scan of the glimepiride pharmacokinetics.

The Child-Pugh severity of cirrhosis (`CP_severity`, 0 healthy, 1 to 3 the
classes A to C) is scanned from 0 to 3 after a single oral dose of 1 mg
glimepiride. The figure shows the pharmacokinetic parameters of
glimepiride and its metabolites M1 and M2 and the urinary excretion of the
metabolites over the degree of cirrhosis together with the ranges of patients
with cirrhosis and the data of healthy subjects.
"""

from collections.abc import Mapping
from typing import ClassVar, Literal, TypedDict, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import Data
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)
from pkdb_models.models.glimepiride.experiments.scans.scan_bodyweight import (
    UnitConversion,
)


class ColumnParameter(TypedDict):
    """Parameter shown in a column of the figure."""

    #: `pk` for a PK parameter, `urinary` for the urinary excretion
    type: Literal["pk", "urinary"]
    name: str
    ylim: tuple[float, float] | None


class GlimepirideCirrhosisScan(GlimepirideSimulationExperiment):
    """Scan of cirrhosis effects on glimepiride pharmacokinetics.

    In a run over the draws of the fitted parameters (`run_simulation
    pkdb_models.models.glimepiride --uncertainty`) every degree of cirrhosis is
    simulated for every draw; the figure draws the median of the draws with the
    band of their quantiles.
    """

    # the Child-Pugh severity, every 0.1
    cirrhosis_range = np.linspace(0, 3, 31)

    # Cirrhosis severity regions, the classes around their severity
    cirrhosis_regions: ClassVar[list[tuple[float, float, str, str]]] = [
        (0.5, 1.5, "#74a9cf", "Mild cirrhosis (CTP A)"),
        (1.5, 2.5, "#2b8cbe", "Moderate cirrhosis (CTP B)"),
        (2.5, 3.05, "#045a8d", "Severe cirrhosis (CTP C)"),
    ]

    # PK parameters
    pk_parameters: ClassVar[list[str]] = ["cmax", "tmax", "auc_last", "thalf"]
    pk_labels: ClassVar[Mapping[str, str]] = {
        "cmax": "Cmax [ng/ml]",
        "tmax": "Tmax [hr]",
        "auc_last": "AUC [ng*hr/ml]",
        "thalf": "Half-life [hr]",
    }

    # Unit conversions
    unit_conversions: ClassVar[dict[str, UnitConversion]] = {
        "tmax": {"factor": 1 / 60, "unit": "hr"},
        "thalf": {"factor": 1 / 60, "unit": "hr"},
        "cmax": {"factor_multiplier": 1000, "unit": "ng/ml"},
        "auc_last": {"factor_multiplier": 1000 / 60, "unit": "ng*hr/ml"},
    }

    # Compounds
    compounds: ClassVar[dict[str, str]] = {
        "glimepiride": "gli",
        "M1": "gli_m1",
        "M2": "gli_m2",
    }

    # Clinical reference data
    clinical_data: ClassVar[dict[str, dict[str, float]]] = {
        "cmax": {"min": 72, "max": 187},
        "tmax": {"min": 0.5, "max": 4.0},
        "auc_last": {"min": 213, "max": 529},
        "aurine_m1": {"min": 59, "max": 442},
        "aurine_m2": {"min": 80, "max": 227},
    }

    healthy_data: ClassVar[dict[str, dict[str, float]]] = {
        "cmax": {"mean": 103, "sd": 34},
        "tmax": {"mean": 2.3, "sd": 0.5},
        "auc_last": {"mean": 326, "sd": 97},
        "aurine_m1": {"mean": 320, "sd": 40},
        "aurine_m2": {"mean": 160, "sd": 50},
    }

    # Plot configuration
    #: the size in inches, the sizes of the lines and markers in pixels
    figure_size = (20, 15)
    line_width = 2.0
    marker_size = 8.0
    capsize = 7.0
    #: the width of the error bars and their caps [px]
    capthick = 1.5
    #: the margin of an axis without limits above its largest value
    y_margin = 1.05
    reference_color = "black"
    #: the entry of the study data in the legend
    reference_text = "Study Data (Range/Mean ± SD)"

    # Reference cirrhosis data positioning: the patients of the classes A to C
    cirrhosis_vertical_position = 1.75
    cirrhosis_horizontal_start = 0.5
    cirrhosis_horizontal_end = 3.0

    @override
    def simulations(self) -> dict[str, Scan]:
        return {
            "cirrhosis_scan": Scan(
                simulation=Simulation(
                    time_unit="hr",
                    end=24,
                    # the simulation does not set what the dimension scans,
                    # the dimension would replace it
                    preinit_changes={
                        **self.default_changes(),
                        "f_renal_function": Q(1.0, "dimensionless"),
                        "PODOSE_gli": Q(1, "mg"),
                    },
                ),
                dimensions=[
                    Dimension(
                        "dim_scan",
                        values={
                            "CP_severity": Q(self.cirrhosis_range, "dimensionless")
                        },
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
                "CP_severity",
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
        # Calculate PK parameters and urinary excretion
        pk_df, urinary_df = self._calculate_pk_and_urinary_data()

        # Create figure
        fig = self._create_cirrhosis_figure(pk_df, urinary_df)

        return {"pk_parameters_hepatic": fig}

    def _calculate_pk_and_urinary_data(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Calculate PK parameters and urinary excretion from simulation results.

        Both are the median and the band of the draws in a run over the draws.
        """
        res = self.results["task_cirrhosis_scan"]
        pk_df = self.scan_pk(res, "cirrhosis", self.cirrhosis_range)
        pk_df = self.pk_band(self._convert_units(pk_df))
        return pk_df, self._calculate_urinary_excretion(pk_df)

    def _convert_units(self, pk_df: pd.DataFrame) -> pd.DataFrame:
        """Convert PK parameters to standard units."""
        df = pk_df.copy()

        for compound, substance in self.compounds.items():
            mask = df["compound"] == compound
            if not mask.any():
                continue

            # Get molecular weight
            mr = self.Mr[substance].magnitude

            # Apply conversions
            for param, conversion in self.unit_conversions.items():
                if param not in df.columns:
                    continue

                # Calculate conversion factor
                if "factor_multiplier" in conversion:
                    factor = mr * conversion["factor_multiplier"]
                else:
                    factor = conversion["factor"]

                # Apply conversion
                df.loc[mask, param] = df.loc[mask, param] * factor
                df.loc[mask, f"{param}_unit"] = conversion["unit"]

        return df

    def _calculate_urinary_excretion(self, pk_df: pd.DataFrame) -> pd.DataFrame:
        """Get the urinary excretion of M1 and M2 at the end of the simulations [µg].

        Args:
            pk_df: PK parameters of the scan with the amounts excreted
                (`Aurine_gli_m1` of M1, `Aurine_gli_m2` of M2, in mmole), and their
                bands in a run over the draws.
        """
        urinary: dict[str, np.ndarray] = {}
        for compound, sid in [("M1", "m1"), ("M2", "m2")]:
            df = pk_df[pk_df["compound"] == compound].sort_values("cirrhosis")
            urinary["cirrhosis"] = df["cirrhosis"].to_numpy()
            mr = self.Mr[f"gli_{sid}"].magnitude
            # the median always, the band columns in a run over the draws
            for suffix in ["", "_lower", "_upper"]:
                column = f"Aurine_gli_{sid}{suffix}"
                if suffix and column not in df.columns:
                    continue
                urinary[f"aurine_{sid}{suffix}"] = (
                    df[column].to_numpy(dtype=float) * mr * 1000
                )
        return pd.DataFrame(urinary)

    def _create_cirrhosis_figure(
        self, pk_df: pd.DataFrame, urinary_df: pd.DataFrame
    ) -> Chart:
        """Create main cirrhosis dependency figure.

        The legend of the simulation, the study data and the regions of the
        severity of cirrhosis is below the panels, in one row, as matplotlib's
        legend of the figure.
        """
        width, height = self.figure_size
        chart = Chart(
            width * 72.0,
            height * 72.0,
            title="Glimepiride Pharmacokinetics - Cirrhosis",
            rows=3,
            columns=4,
            # the fonts of the matplotlib figure
            fonts={
                "title": 20,
                "title_weight": "bold",
                "label": 16,
                "label_weight": "bold",
                "tick": 10,
                "legend": 16,
            },
            # the legend of the figure below the panels, in one row
            legend_position="bottom",
            legend_columns=2 + len(self.cirrhosis_regions),
        )

        # Plot each compound
        compounds = ["glimepiride", "M1", "M2"]
        for row_idx, compound in enumerate(compounds):
            self._plot_compound_row(chart, pk_df, urinary_df, compound, row_idx)

        return chart

    def _plot_compound_row(
        self,
        chart: Chart,
        pk_df: pd.DataFrame,
        urinary_df: pd.DataFrame,
        compound: str,
        row_idx: int,
    ) -> None:
        """Plot all parameters for a single compound.

        Args:
            chart: the figure.
            pk_df: PK parameters of all compounds.
            urinary_df: urinary excretion of the metabolites.
            compound: compound of the row.
            row_idx: index of the row in the figure.
        """
        # Filter PK data for this compound
        df_compound = pk_df[pk_df["compound"] == compound].sort_values("cirrhosis")

        # Define which parameters to plot for each column
        col_params = self._get_column_parameters(compound, row_idx)

        for col_idx, param_info in enumerate(col_params):
            keyed = row_idx == 0 and col_idx == 0
            df = df_compound if param_info["type"] == "pk" else urinary_df
            # the study data of the metabolites are their urinary excretion
            references = compound == "glimepiride" or param_info["type"] == "urinary"
            low, high = self._y_limits(df, param_info, references)
            plot = chart.plot(
                row_idx,
                col_idx,
                x=ChartAxis(
                    label="Child-Pugh Severity",
                    min=-0.05,
                    max=3.05,
                    grid=True,
                    label_visible=row_idx == 2,
                ),
                y=ChartAxis(
                    label=self._y_label(compound, param_info),
                    min=low,
                    max=high,
                    grid=True,
                ),
                legend=keyed,
                legend_order=[
                    "Simulation",
                    self.reference_text,
                    *(label for *_, label in self.cirrhosis_regions),
                ],
            )

            # Add cirrhosis regions
            self._add_cirrhosis_regions(plot, low, high, keyed)

            # Plot data
            if param_info["type"] == "pk":
                self._plot_pk_parameter(plot, df_compound, compound, param_info)
            else:  # urinary
                self._plot_urinary_parameter(plot, urinary_df, param_info)

            if keyed:
                self._add_legend_entries(plot)

    def _get_column_parameters(
        self, compound: str, row_idx: int
    ) -> list[ColumnParameter]:
        """Get parameter configuration for each column."""
        # Default parameters for columns 0-3
        params: list[ColumnParameter] = [
            {"type": "pk", "name": "cmax", "ylim": (0, 200) if row_idx == 0 else None},
            {"type": "pk", "name": "tmax", "ylim": (0, 5) if row_idx == 0 else (0, 6)},
            {"type": "pk", "name": "auc_last", "ylim": None},
            {"type": "pk", "name": "thalf", "ylim": None},
        ]

        # M1 and M2 have urinary excretion in column 3
        if compound in ["M1", "M2"]:
            params[3] = {
                "type": "urinary",
                "name": f"aurine_{compound.lower()}",
                "ylim": (0, 500) if compound == "M1" else (0, 250),
            }

        return params

    def _plot_pk_parameter(
        self,
        plot: ChartPlot,
        df_compound: pd.DataFrame,
        compound: str,
        param_info: ColumnParameter,
    ) -> None:
        """Plot PK parameter data."""
        param = param_info["name"]
        if df_compound.empty or param not in df_compound.columns:
            return

        # Plot simulation line
        self._plot_simulation(plot, df_compound, param)

        # Add reference data for glimepiride
        if compound == "glimepiride" and self._reference_data(param):
            self._add_clinical_data_reference(plot, param)

    def _plot_urinary_parameter(
        self,
        plot: ChartPlot,
        urinary_df: pd.DataFrame,
        param_info: ColumnParameter,
    ) -> None:
        """Plot urinary excretion data."""
        param = param_info["name"]
        if urinary_df.empty or param not in urinary_df.columns:
            return

        # Plot simulation line
        self._plot_simulation(plot, urinary_df, param)

        # Add reference data
        if self._reference_data(param):
            self._add_clinical_data_reference(plot, param)

    def _plot_simulation(self, plot: ChartPlot, df: pd.DataFrame, param: str) -> None:
        """Plot the simulation line of a parameter with the band of the draws."""
        self.fill_band(plot, df["cirrhosis"], df, param, self.reference_color)
        plot.curve(
            df["cirrhosis"].to_numpy(dtype=float),
            df[param].to_numpy(dtype=float),
            color=self.reference_color,
            width=self.line_width,
        )

    def _reference_data(self, param: str) -> bool:
        """Check if reference data should be shown for this parameter."""
        return param in self.clinical_data or param in self.healthy_data

    def _add_cirrhosis_regions(
        self, plot: ChartPlot, low: float, high: float, keyed: bool
    ) -> None:
        """Add cirrhosis region markers over the height of the axis."""
        for start, end, color, label in self.cirrhosis_regions:
            plot.area(
                [start, end],
                [low, low],
                [high, high],
                color=color,
                fill_opacity=0.4,
                label=label if keyed else None,
                legend=label if keyed else None,
            )

    def _add_clinical_data_reference(self, plot: ChartPlot, param_name: str) -> None:
        """Add clinical data reference lines/points."""
        clinical_ref = self.clinical_data.get(param_name)
        healthy_ref = self.healthy_data.get(param_name)

        # Add clinical range (cirrhosis patients)
        if clinical_ref:
            min_val, max_val = clinical_ref["min"], clinical_ref["max"]
            mid_val = (min_val + max_val) / 2

            # Vertical error bar of the range
            plot.curve(
                [self.cirrhosis_vertical_position],
                [mid_val],
                yerr=[max_val - mid_val],
                error_cap=self.capsize,
                error_width=self.capthick,
                line="none",
                color=self.reference_color,
            )

            # Horizontal error bar of the classes
            x_mid = (
                self.cirrhosis_horizontal_start + self.cirrhosis_horizontal_end
            ) / 2
            plot.curve(
                [x_mid],
                [mid_val],
                xerr=[self.cirrhosis_horizontal_end - x_mid],
                error_cap=self.capsize,
                error_width=self.capthick,
                line="none",
                color=self.reference_color,
            )

        # Add healthy reference
        if healthy_ref:
            mean_val, sd_val = healthy_ref["mean"], healthy_ref["sd"]
            plot.curve(
                [0.0],
                [mean_val],
                yerr=[sd_val],
                error_cap=self.capsize,
                error_width=self.capthick,
                line="none",
                marker="square",
                size=self.marker_size,
                color=self.reference_color,
            )

    def _add_legend_entries(self, plot: ChartPlot) -> None:
        """Add the entries of the simulation and the study data to the legend."""
        plot.curve(
            [np.nan],
            [np.nan],
            color=self.reference_color,
            width=self.line_width,
            label="Simulation",
            legend="Simulation",
        )
        plot.curve(
            [np.nan],
            [np.nan],
            yerr=[np.nan],
            error_cap=self.capsize,
            error_width=self.capthick,
            line="none",
            marker="square",
            size=self.marker_size,
            color=self.reference_color,
            label=self.reference_text,
            legend=self.reference_text,
        )

    def _y_label(self, compound: str, param_info: ColumnParameter) -> str:
        """Get the label of the y axis of a panel."""
        if param_info["type"] == "pk":
            return f"{compound.capitalize()} {self.pk_labels[param_info['name']]}"
        return f"{compound} Urinary Excretion [µg]"

    def _y_limits(
        self, df: pd.DataFrame, param_info: ColumnParameter, references: bool
    ) -> tuple[float, float]:
        """Get the limits of the y axis of a panel.

        The limits of the parameter or from 0 to above the simulation, its
        band and the reference data (`references`, whether the panel draws
        them); the regions of cirrhosis span them.
        """
        ylim = param_info["ylim"]
        if ylim:
            return float(ylim[0]), float(ylim[1])
        param = param_info["name"]
        values: list[float] = []
        for column in [param, f"{param}_upper"]:
            if column in df.columns:
                values.extend(df[column].dropna().to_numpy(dtype=float).tolist())
        if references and (clinical_ref := self.clinical_data.get(param)):
            values.append(clinical_ref["max"])
        if references and (healthy_ref := self.healthy_data.get(param)):
            values.append(healthy_ref["mean"] + healthy_ref["sd"])
        return 0.0, (max(values) if values else 1.0) * self.y_margin


if __name__ == "__main__":
    output_dir = "GlimepirideCirrhosisScan"
    MODEL.run_experiments(
        experiment_classes=GlimepirideCirrhosisScan,
        output_dir=output_dir,
        save_results=True,
    )
