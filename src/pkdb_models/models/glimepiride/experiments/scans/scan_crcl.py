"""Creatinine clearance (CrCl) scan of the glimepiride pharmacokinetics.

The creatinine clearance is scanned from 0 to 150 ml/min, via the renal
function relative to the healthy GFR of the model (`renal_function`), after a
single oral dose of 3 mg glimepiride. The figures show the
pharmacokinetic parameters of glimepiride and its metabolites M1 and M2 over
the creatinine clearance together with the data of Rosenkranz1996a.
"""

import re
from typing import ClassVar, TypedDict, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.data import Data
from sbmlsim.plot.chart import Chart, ChartAxis, ChartPlot
from sbmlsim.simulation import Dimension, Scan, Simulation
from scipy import stats

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)

#: the suffix of the labels of the scatter data of Rosenkranz1996a over the
#: creatinine clearance, e.g. `glimepiride_clearance_vs_creatinine_multi_y`
CRCL_SUFFIX = re.compile(r"_vs_creatinine(_multi)?_[xy]$")

#: study data as (CrCl mean, CrCl SD, mean, SD) of the groups of a study
ErrorBarData = list[tuple[float, float, float, float]]


class RenalCategory(TypedDict):
    """Category of the renal function by creatinine clearance."""

    name: str
    #: range of the creatinine clearance [ml/min]
    range: tuple[int, int]
    color: str


class FigureConfig(TypedDict):
    """Configuration of a figure."""

    title: str
    n_plots: int


class _Panel(TypedDict):
    """Data of a panel of a figure.

    A panel shows either the scatter data of the single and multiple doses
    (with an optional regression line) or the error bar data of the groups.
    """

    x_label: str
    y_label: str
    single: pd.DataFrame | None
    multi: pd.DataFrame | None
    #: the x and y values of the regression line and its formula
    regression: tuple[np.ndarray, np.ndarray, str] | None
    error_data: ErrorBarData | None


class GlimepirideCrClScan(GlimepirideSimulationExperiment):
    """Scan from CrCl=0 to 150 ml/min by varying f_renal_function.

    In a run over the draws of the fitted parameters (`run_simulation
    pkdb_models.models.glimepiride --uncertainty`) every creatinine clearance
    is simulated for every draw; the figures draw the median of the draws with
    the band of their quantiles.
    """

    # every 5 ml/min
    n_points = 31
    crcl_range = np.linspace(0, 150, n_points)

    # Plotting: the sizes in inches, the sizes of lines and markers in pixels
    figure_size_single = (28, 7)
    figure_size_extended = (32, 7)
    marker_size = 8.5
    line_width = 2.0
    capsize = 3.0
    #: the margin of the y axis around the data as a fraction of their range
    y_margin = 0.05

    # Renal function categories
    renal_categories: ClassVar[list[RenalCategory]] = [
        {"name": "Normal", "range": (90, 200), "color": "white"},
        {"name": "Mild impairment", "range": (60, 90), "color": "#66c2a4"},
        {"name": "Moderate impairment", "range": (30, 60), "color": "#2ca25f"},
        {"name": "Severe impairment", "range": (15, 30), "color": "#006d2c"},
        {"name": "Kidney failure", "range": (0, 15), "color": "#003917"},
    ]

    # Compounds
    compounds: ClassVar[dict[str, dict[str, str]]] = {
        "glimepiride": {"display": "Glimepiride", "substance": "gli"},
        "M1": {"display": "M1", "substance": "gli_m1"},
        "M2": {"display": "M2", "substance": "gli_m2"},
    }

    # Parameter labels, by the parameters of the study data
    parameter_units: ClassVar[dict[str, str]] = {
        "clearance": "Clearance [ml/min]",
        "clearance_renal": "Renal Clearance [ml/min]",
        "vd": "Vd/F [L]",
        "thalf": "Half-life [hr]",
        "auc": "AUC [ng*hr/ml]",
        "tmax": "Tmax [hr]",
        "cmax": "Cmax [ng/ml]",
    }

    # Regression plot indices for each figure
    regression_plots: ClassVar[dict[str, list[int]]] = {
        "Fig2": [0],
        "Fig3": [0, 1],
        "Fig4": [0, 1],
    }

    # Study data
    error_bar_data: ClassVar[dict[str, dict[int, tuple[str, str, ErrorBarData]]]] = {
        "Fig2": {
            3: (
                "creatinine_clearance",
                "glimepiride_cmax",
                [
                    (77.7, 21.9, 359.2, 98.3),
                    (27.4, 8.0, 205.3, 29.0),
                    (9.4, 5.9, 194.0, 42.4),
                ],
            ),
            4: (
                "creatinine_clearance",
                "glimepiride_tmax",
                [(77.7, 21.9, 1.9, 0.2), (27.4, 8.0, 2.7, 1.3), (9.4, 5.9, 2.2, 1.0)],
            ),
            5: (
                "creatinine_clearance",
                "glimepiride_auc",
                [(77.7, 21.9, 1357, 452), (27.4, 8.0, 622, 106), (9.4, 5.9, 622, 226)],
            ),
        },
        "Fig3": {
            3: (
                "creatinine_clearance",
                "glimepiride-M1_cmax",
                [
                    (77.7, 21.9, 70.8, 14),
                    (27.4, 8.0, 93.0, 12.5),
                    (9.4, 5.9, 103.6, 24.1),
                ],
            ),
            4: (
                "creatinine_clearance",
                "glimepiride-M1_tmax",
                [(77.7, 21.9, 3.8, 0.8), (27.4, 8.0, 3.2, 0.8), (9.4, 5.9, 4.1, 2.3)],
            ),
        },
        "Fig4": {
            3: (
                "creatinine_clearance",
                "glimepiride-M2_cmax",
                [
                    (77.7, 21.9, 21.8, 8.5),
                    (27.4, 8.0, 42.0, 2.6),
                    (9.4, 5.9, 61.7, 25.9),
                ],
            ),
            4: (
                "creatinine_clearance",
                "glimepiride-M2_tmax",
                [(77.7, 21.9, 4.8, 1.5), (27.4, 8.0, 5.7, 1.2), (9.4, 5.9, 7.0, 1.2)],
            ),
        },
    }

    # Figure configuration
    figure_config: ClassVar[dict[str, FigureConfig]] = {
        "Fig2": {
            "title": "Impact of Renal Function on Glimepiride Pharmacokinetics",
            "n_plots": 6,
        },
        "Fig3": {
            "title": "Impact of Renal Function on M1 Pharmacokinetics",
            "n_plots": 5,
        },
        "Fig4": {
            "title": "Impact of Renal Function on M2 Pharmacokinetics",
            "n_plots": 5,
        },
    }

    @override
    def simulations(self) -> dict[str, Scan]:
        # the renal function of every creatinine clearance, relative to the
        # healthy GFR of the individual of the model, which the scan simulates
        f_renal_values = np.array(
            [self.renal_function(crcl).magnitude for crcl in self.crcl_range]
        )

        return {
            "scan_crcl": Scan(
                simulation=Simulation(
                    time_unit="hr",
                    end=24,
                    preinit_changes={
                        **self.default_changes(),
                        "PODOSE_gli": Q(3, "mg"),
                        "CP_severity": Q(0.0, "dimensionless"),
                    },
                ),
                dimensions=[
                    Dimension(
                        "dim_crcl_scan",
                        values={"f_renal_function": Q(f_renal_values, "dimensionless")},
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
                "GFR",
            ]
        )
        return {}

    @override
    def charts(self) -> dict[str, Chart]:
        # Calculate PK parameters
        pk_df = self._calculate_pk_parameters()

        # Convert units, then the median and the band of the draws
        pk_df_converted = self.pk_band(self._convert_units(pk_df))

        # Generate plots for each compound
        figures: dict[str, Chart] = {}
        figure_map = {"Fig2": "glimepiride", "Fig3": "M1", "Fig4": "M2"}

        for fig_id, compound in figure_map.items():
            fig = self._create_crcl_figure(fig_id, pk_df_converted)
            figures[f"pk_parameters_crcl_{compound}"] = fig

        return figures

    def _calculate_pk_parameters(self) -> pd.DataFrame:
        """Calculate PK parameters from simulation results."""
        res = self.results["task_scan_crcl"]

        # PK parameters with the CrCl values
        return self.scan_pk(res, "crcl", self.crcl_range)

    def _convert_units(self, pk_df: pd.DataFrame) -> pd.DataFrame:
        """Convert PK parameters to standard units for plotting."""
        df = pk_df.copy()

        # Add converted columns for each compound
        for compound, info in self.compounds.items():
            mask = df["compound"] == compound
            if not mask.any():
                continue

            # Get molecular weight
            mr = self.Mr[info["substance"]].magnitude

            # Clearance conversions
            if "cl_f" in df.columns:
                # l/min to ml/min
                df.loc[mask, "cl_mlmin"] = df.loc[mask, "cl_f"] * 1000

            # Renal clearance (M1/M2 only)
            if "cl_renal" in df.columns and compound in ["M1", "M2"]:
                df.loc[mask, "cl_renal_mlmin"] = df.loc[mask, "cl_renal"] * 1000

            # Volume of distribution
            if "vz_f" in df.columns:
                df.loc[mask, "vd_L"] = df.loc[mask, "vz_f"]

            # Time conversions (minutes to hours)
            for param in ["thalf", "tmax"]:
                if param in df.columns:
                    df.loc[mask, f"{param}_h"] = df.loc[mask, param] / 60

            # Concentration conversions
            if "auc_last" in df.columns:
                df.loc[mask, "auc_ng_h_ml"] = df.loc[mask, "auc_last"] * mr * 1000 / 60

            if "cmax" in df.columns:
                df.loc[mask, "cmax_ng_ml"] = df.loc[mask, "cmax"] * mr * 1000

        return df

    def _create_crcl_figure(self, fig_id: str, pk_df: pd.DataFrame) -> Chart:
        """Create figure for CrCl dependency.

        Every panel has the legend of its curves and data inside; the legend
        of the categories of the renal function is below the panels, in a row.
        """
        # Get configuration
        config = self.figure_config[fig_id]
        n_plots = config["n_plots"]

        # Create figure
        fig_width = (
            self.figure_size_extended[0]
            if fig_id == "Fig2"
            else self.figure_size_single[0]
        )
        chart = Chart(
            fig_width * 72.0,
            self.figure_size_single[1] * 72.0,
            columns=n_plots,
            wspace=0.35,
            # the fonts of the matplotlib figure
            fonts={"label": 20, "label_weight": "bold", "tick": 10, "legend": 14},
            # the categories of the renal function in a row below the panels
            legends=[
                {
                    "groups": [self._renal_text(c) for c in self.renal_categories],
                    "position": "bottom",
                    "columns": len(self.renal_categories),
                }
            ],
        )

        # Load experimental data
        df_exp = self.load_dataframe(fig_id, study="Rosenkranz1996a")
        df_single = df_exp[df_exp["intervention"] == "GLI3"]
        df_multi = df_exp[df_exp["intervention"] == "GLI_multi"]

        # the panels of the scatter data by index
        panels: dict[int, _Panel] = {}
        grouped = df_single.groupby(["x_label", "y_label"])
        for idx, ((x_label, y_label), group_single) in enumerate(grouped):
            if idx >= n_plots:
                break

            # Get multi-dose data
            group_multi = df_multi[
                (df_multi["x_label"].str.replace("_multi", "") == x_label)
                & (df_multi["y_label"].str.replace("_multi", "") == y_label)
            ]
            regression = (
                self._regression(group_single, group_multi, str(y_label))
                if idx in self.regression_plots.get(fig_id, [])
                else None
            )
            panels[idx] = _Panel(
                x_label=str(x_label),
                y_label=str(y_label),
                single=group_single,
                multi=group_multi,
                regression=regression,
                error_data=None,
            )

        # the panels of the error bar data replace the ones at their indices
        error_data = self.error_bar_data.get(fig_id, {})
        for idx, (x_label, y_label, data) in error_data.items():
            if idx < n_plots:
                panels[idx] = _Panel(
                    x_label=x_label,
                    y_label=y_label,
                    single=None,
                    multi=None,
                    regression=None,
                    error_data=data,
                )

        plots = [
            self._plot_panel(chart, idx, panels[idx], pk_df) for idx in sorted(panels)
        ]
        self._add_renal_legend(plots[0])

        return chart

    def _plot_panel(
        self,
        chart: Chart,
        idx: int,
        panel: _Panel,
        pk_df: pd.DataFrame,
    ) -> ChartPlot:
        """Plot a panel of the figure.

        Args:
            chart: the figure.
            idx: the index of the panel.
            panel: the data of the panel.
            pk_df: PK parameters of the scan.

        Returns:
            The panel.
        """
        crcl = self._is_crcl(panel["x_label"])
        simulation = self._simulation(pk_df, panel["x_label"], panel["y_label"])

        # the y values of the panel, which the bands of the renal function span
        y_values: list[np.ndarray] = []
        if simulation is not None:
            y_values.extend(
                simulation[c].to_numpy(dtype=float)
                for c in simulation.columns
                if c != "crcl"
            )
        for group in (panel["single"], panel["multi"]):
            if group is not None:
                y_values.append(group["y"].to_numpy(dtype=float))
        if panel["regression"] is not None:
            y_values.append(panel["regression"][1])
        if panel["error_data"] is not None:
            y_values.extend(
                np.array([y - yerr, y + yerr]) for _, _, y, yerr in panel["error_data"]
            )
        values = np.concatenate(y_values) if y_values else np.array([0.0, 1.0])
        values = values[np.isfinite(values)]
        low, high = float(values.min()), float(values.max())
        margin = self.y_margin * (high - low if high > low else 1.0)
        low, high = low - margin, high + margin
        legend_loc, high = self._legend_place(
            chart, panel, simulation, (0.0, 130.0) if crcl else None, (low, high)
        )

        plot = chart.plot(
            0,
            idx,
            x=ChartAxis(
                label=self._get_axis_label(panel["x_label"]),
                min=0.0 if crcl else None,
                max=130.0 if crcl else None,
                grid=True,
            ),
            y=ChartAxis(
                label=self._get_axis_label(panel["y_label"]),
                min=low,
                max=high,
                grid=True,
            ),
            legend_order=[
                "Single dose",
                "Multiple dose",
                "Simulation",
                "Regression",
                "Study data",
            ],
            legend_loc=legend_loc,
        )
        if crcl:
            self._add_renal_bands(plot, low, high)

        if panel["single"] is not None and panel["multi"] is not None:
            # Plot scatter data
            for group, marker, label in [
                (panel["single"], "diamond", "Single dose"),
                (panel["multi"], "square", "Multiple dose"),
            ]:
                plot.curve(
                    group["x"].to_numpy(dtype=float),
                    group["y"].to_numpy(dtype=float),
                    line="none",
                    marker=marker,
                    size=self.marker_size,
                    color="black",
                    opacity=0.8,
                    label=label,
                    legend=label,
                )

        # Add simulation line
        if simulation is not None:
            column = str(simulation.columns[1])
            self.fill_band(plot, simulation["crcl"], simulation, column, "black")
            plot.curve(
                simulation["crcl"].to_numpy(dtype=float),
                simulation[column].to_numpy(dtype=float),
                color="black",
                width=self.line_width,
                label="Simulation",
                legend="Simulation",
            )

        # Add regression
        if panel["regression"] is not None:
            x_range, y_range, formula = panel["regression"]
            plot.curve(
                x_range,
                y_range,
                color="black",
                line="dashed",
                width=2.0,
                label=f"Regression ({formula})",
                legend="Regression",
            )

        # Add error bar data
        if panel["error_data"] is not None:
            self._add_study_data(plot, panel["error_data"])
        return plot

    #: the places of a legend in their order of preference
    legend_places: ClassVar[list[tuple[str, str]]] = [
        ("upper", "left"),
        ("upper", "right"),
        ("upper", "center"),
        ("lower", "right"),
        ("lower", "left"),
        ("lower", "center"),
        ("center", "left"),
        ("center", "right"),
    ]

    def _legend_place(
        self,
        chart: Chart,
        panel: _Panel,
        simulation: pd.DataFrame | None,
        x_range: tuple[float, float] | None,
        y_range: tuple[float, float],
    ) -> tuple[str, float]:
        """Get the place of the legend of a panel where it covers no data.

        The legend placement of the matplotlib figure: the data are the
        markers and the bars of the error bars, with a margin; a data point
        under the legend counts more than any number of points of the curves,
        so a legend covers a curve rather than data. Of two places which cover
        alike, the first of `legend_places` is taken. If every place covers
        data, the y axis is extended upwards until the upper places are free.
        The size of the legend is estimated from its entries and the fonts.

        Returns:
            The location of the legend and the upper end of the y axis.
        """
        # the entries of the legend and the size of a panel in pixels
        labels: list[str] = []
        if panel["single"] is not None and panel["multi"] is not None:
            labels += ["Single dose", "Multiple dose"]
        if simulation is not None:
            labels.append("Simulation")
        if panel["regression"] is not None:
            labels.append(f"Regression ({panel['regression'][2]})")
        if panel["error_data"] is not None:
            labels.append("Study data")
        font = float(chart.fonts["legend"]) if chart.fonts else 10.0
        width_px = 0.8 * chart.width / (chart.columns + chart.wspace * chart.columns)
        height_px = 0.7 * chart.height
        w = (max(len(label) for label in labels) * 0.55 * font + 3.0 * font) / width_px
        h = (len(labels) * 1.4 * font + font) / height_px
        p, margin = 0.02, 0.03

        # the data and the curves in data coordinates
        data: list[np.ndarray] = []
        curves: list[np.ndarray] = []
        for group in (panel["single"], panel["multi"]):
            if group is not None:
                data.append(group[["x", "y"]].to_numpy(dtype=float))
        if panel["error_data"] is not None:
            t = np.linspace(0, 1, 20)
            for x, xerr, y, yerr in panel["error_data"]:
                data.append(np.array([[x, y]]))
                data.append(np.column_stack([x - xerr + 2 * xerr * t, np.full(20, y)]))
                data.append(np.column_stack([np.full(20, x), y - yerr + 2 * yerr * t]))
        if simulation is not None:
            curves.append(simulation.iloc[:, :2].to_numpy(dtype=float))
        if panel["regression"] is not None:
            curves.append(np.column_stack(panel["regression"][:2]))
        data_xy = np.concatenate(data) if data else np.empty((0, 2))
        curves_xy = np.concatenate(curves) if curves else np.empty((0, 2))
        if x_range is None:
            xs = np.concatenate([data_xy[:, 0], curves_xy[:, 0]])
            xs = xs[np.isfinite(xs)]
            pad = 0.05 * (xs.max() - xs.min()) if xs.size else 1.0
            x_range = (float(xs.min()) - pad, float(xs.max()) + pad)

        def covered(
            points: np.ndarray, y_high: float, x0: float, y0: float, pad: float
        ) -> int:
            fx = (points[:, 0] - x_range[0]) / (x_range[1] - x_range[0])
            fy = (points[:, 1] - y_range[0]) / (y_high - y_range[0])
            inside = (
                (fx >= x0 - pad)
                & (fx <= x0 + w + pad)
                & (fy >= y0 - pad)
                & (fy <= y0 + h + pad)
            )
            return int(inside.sum())

        def best_place(
            places: list[tuple[str, str]], y_high: float
        ) -> tuple[int, int, str]:
            # the lower left corner of a place in axes coordinates
            xs = {"left": p, "center": (1 - w) / 2, "right": 1 - p - w}
            ys = {"lower": p, "center": (1 - h) / 2, "upper": 1 - p - h}
            scores = [
                (
                    covered(data_xy, y_high, xs[horizontal], ys[vertical], margin),
                    covered(curves_xy, y_high, xs[horizontal], ys[vertical], 0.0),
                    f"{vertical} {horizontal}".replace("center center", "center"),
                )
                for vertical, horizontal in places
            ]
            return min(scores, key=lambda score: score[:2])

        high = y_range[1]
        best = best_place(self.legend_places, high)
        if best[0] > 0 and len(data_xy):
            # the data take the lower part of the axis, the legend the top
            low = y_range[0]
            top = max(high, float(np.nanmax(data_xy[:, 1])))
            free = 1 - h - p - 2 * margin
            high = low + (top - low) / free
            best = best_place(
                [pl for pl in self.legend_places if pl[0] == "upper"], high
            )
        return best[2], high

    def _renal_text(self, category: RenalCategory) -> str:
        """Get the entry of a category of the renal function in the legend."""
        lower, upper = category["range"]
        return f"{category['name']} ({lower}-{upper} ml/min)"

    def _add_renal_bands(self, plot: ChartPlot, low: float, high: float) -> None:
        """Add colored bands for renal function categories over the y axis."""
        for category in self.renal_categories:
            lower, upper = category["range"]
            plot.area(
                [lower, upper],
                [low, low],
                [high, high],
                color=category["color"],
                fill_opacity=0.2,
            )

    def _add_renal_legend(self, plot: ChartPlot) -> None:
        """Add the entries of the categories of the renal function to a panel.

        The legend of the figure lists them; an entry is a patch of the
        category with a grey edge, so that the white band of the normal
        function shows.
        """
        for category in self.renal_categories:
            text = self._renal_text(category)
            # a patch outside the panel, only its entry in the legend shows
            plot.polygon(
                [[(2.0, 2.0), (3.0, 2.0), (3.0, 3.0)]],
                color="0.6",
                width=1.0,
                fill=category["color"],
                fill_opacity=0.2,
                label=text,
                legend=text,
                coordinates="axes",
            )

    def _simulation(
        self, pk_df: pd.DataFrame, x_label: str, y_label: str
    ) -> pd.DataFrame | None:
        """Get the simulation of a panel: `crcl`, the parameter and its band.

        `None` for a panel without a simulation.
        """
        if not self._is_crcl(x_label):
            return None

        # Parse y_label to get compound and parameter
        compound, param = self._parse_label(y_label)
        if not compound or not param:
            return None

        # Get column name
        col_name = self._get_column_name(param)
        if col_name not in pk_df.columns:
            return None

        df_filtered = pk_df[pk_df["compound"] == compound].sort_values("crcl")
        if df_filtered.empty:
            return None
        columns = [
            c
            for c in ["crcl", col_name, f"{col_name}_lower", f"{col_name}_upper"]
            if c in df_filtered.columns
        ]
        return df_filtered[columns]

    def _regression(
        self,
        group_single: pd.DataFrame,
        group_multi: pd.DataFrame,
        y_label: str,
    ) -> tuple[np.ndarray, np.ndarray, str] | None:
        """Get the regression line of the data, `None` for less than 2 points.

        Returns:
            The x and y values of the line and its formula.
        """
        # Combine data
        all_x = pd.concat([group_single["x"], group_multi["x"]])
        all_y = pd.concat([group_single["y"], group_multi["y"]])

        if len(all_x) < 2:
            return None

        # Determine if regression should go through origin
        force_origin = not ("clearance" in y_label and "renal" not in y_label)

        # Calculate regression
        if force_origin:
            slope = np.sum(all_x * all_y) / np.sum(all_x**2)
            intercept = 0
            formula = f"y={slope:.2f}x"
        else:
            slope, intercept, _, _, _ = stats.linregress(all_x, all_y)
            formula = f"y={slope:.2f}x+{intercept:.2f}"

        x_range = np.linspace(0, all_x.max(), 100)
        return x_range, slope * x_range + intercept, formula

    def _add_study_data(self, plot: ChartPlot, study_data: ErrorBarData) -> None:
        """Add study data error bars."""
        for idx, (x, xerr, y, yerr) in enumerate(study_data):
            label = "Study data" if idx == 0 else None
            plot.curve(
                [x],
                [y],
                xerr=[xerr],
                yerr=[yerr],
                error_cap=self.capsize,
                error_width=1.5,
                line="none",
                marker="square",
                size=8.0,
                color="black",
                label=label,
                legend=label,
            )

    @staticmethod
    def _is_crcl(label: str) -> bool:
        """Check whether a label of the study data is the creatinine clearance.

        The error bars name it `creatinine_clearance`, the scatter data of the
        figures `<compound>_<parameter>_vs_creatinine[_multi]_x`.
        """
        return "creatinine_clearance" in label or bool(
            CRCL_SUFFIX.search(label) and label.endswith("_x")
        )

    def _parse_label(self, label: str) -> tuple[str, str] | tuple[None, None]:
        """Parse compound and parameter from label, `(None, None)` if no compound.

        A label of the scatter data (`glimepiride_clearance_vs_creatinine_y`)
        is the parameter without its suffix (`glimepiride_clearance`).
        """
        label = CRCL_SUFFIX.sub("", label)
        # Handle special compound names
        if "glimepiride-M1" in label:
            compound = "M1"
            param = label.replace("glimepiride-M1_", "")
        elif "glimepiride-M2" in label:
            compound = "M2"
            param = label.replace("glimepiride-M2_", "")
        elif "glimepiride" in label:
            compound = "glimepiride"
            param = label.replace("glimepiride_", "")
        else:
            return None, None

        return compound, param

    def _get_column_name(self, param: str) -> str:
        """Get the column of the converted PK parameters for a parameter of the study data."""
        # Map parameter names to column suffixes
        param_map = {
            "clearance": "cl_mlmin",
            "clearance_renal": "cl_renal_mlmin",
            "vd": "vd_L",
            "thalf": "thalf_h",
            "auc": "auc_ng_h_ml",
            "tmax": "tmax_h",
            "cmax": "cmax_ng_ml",
        }

        return param_map.get(param, param)

    def _get_axis_label(self, label: str) -> str:
        """Get formatted axis label with units."""
        if self._is_crcl(label):
            return "Creatinine Clearance [ml/min]"

        # Parse compound and parameter
        compound, param = self._parse_label(label)
        if not compound or not param:
            return label

        # Get parameter label
        param_label = self.parameter_units.get(param, param)

        # Format with compound name
        compound_name = self.compounds.get(compound, {}).get("display", compound)
        return f"{compound_name} {param_label}"


if __name__ == "__main__":
    output_dir = "GlimepirideCrClScan"
    MODEL.run_experiments(
        experiment_classes=GlimepirideCrClScan, output_dir=output_dir, save_results=True
    )
