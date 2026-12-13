"""Parameter scans of glimepiride (renal function and cirrhosis).

The renal function and the Child-Pugh severity of cirrhosis are scanned after a single oral
dose of 4 mg glimepiride. The figures show the timecourses of the
scans and the pharmacokinetic parameters of glimepiride over the scanned
parameter.
"""

from typing import ClassVar, Literal, TypedDict, override

import numpy as np
import pandas as pd
from sbmlsim import Q
from sbmlsim.engine import import_core
from sbmlsim.plot.chart import Chart, ChartAxis
from sbmlsim.result.scan import point_band, point_timecourse
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class ScanSpec(TypedDict):
    """Definition of a single parameter scan."""

    parameter: str
    #: value of the reference simulation
    default: float
    range: np.ndarray
    scale: Literal["linear", "log"]
    #: the name of a sequential colormap of matplotlib
    colormap: str
    units: str
    label: str


class GlimepirideParameterScan(GlimepirideSimulationExperiment):
    """Scans the effect of renal function and cirrhosis on glimepiride pharmacokinetics.

    In a run over the draws of the fitted parameters (`run_simulation
    pkdb_models.models.glimepiride --uncertainty`) every point of a scan is
    simulated for every draw; the figures draw the median of the draws with
    the band of their quantiles.
    """

    #: PK parameters of the scans by task key, set by `charts()`
    pk_dfs: dict[str, pd.DataFrame]

    # Number of points in each scan
    num_points = 15
    #: the start of the colormaps of the timecourses: the first scanned value
    #: is drawn in a visible shade
    colormap_start = 0.3

    # Defines parameter scans for 'renal_scan' and 'hepatic_scan'
    scan_map: ClassVar[dict[str, ScanSpec]] = {
        "renal_scan": {
            "parameter": "f_renal_function",
            "default": 1.0,
            "range": np.sort(
                np.append(
                    np.linspace(0.1, 1.0, num=num_points - 5),
                    [0.15, 0.25, 0.5, 0.75, 1.0],
                )
            ),  # ESRD to normal renal function
            "scale": "linear",
            "colormap": "Greens",
            "units": "dimensionless",
            "label": "Renal function",
        },
        "hepatic_scan": {
            "parameter": "CP_severity",
            "default": 0.0,
            # healthy (0) to Child-Pugh C (3), every 0.1 as the cirrhosis scan
            "range": np.linspace(0, 3, 31),
            "scale": "linear",
            "colormap": "Blues",
            "units": "dimensionless",
            "label": "Child-Pugh severity",
        },
    }

    @override
    def simulations(self) -> dict[str, Scan]:
        tcscans: dict[str, Scan] = {}

        # Renal scenario
        renal_data = self.scan_map["renal_scan"]
        # the simulation does not set what the dimension scans, the dimension
        # would replace it
        tcscans["scan_po_renal"] = Scan(
            simulation=Simulation(
                time_unit="hr",
                end=24,
                preinit_changes={
                    **self.default_changes(),
                    "PODOSE_gli": Q(4, "mg"),
                    "CP_severity": Q(0.0, "dimensionless"),
                },
            ),
            dimensions=[
                Dimension(
                    "dim_scan",
                    values={
                        renal_data["parameter"]: Q(
                            renal_data["range"], renal_data["units"]
                        )
                    },
                )
            ],
        )

        # Hepatic scenario
        hepatic_data = self.scan_map["hepatic_scan"]
        tcscans["scan_po_hepatic"] = Scan(
            simulation=Simulation(
                time_unit="hr",
                end=24,
                preinit_changes={
                    **self.default_changes(),
                    "PODOSE_gli": Q(4, "mg"),
                    "f_renal_function": Q(1.0, "dimensionless"),
                },
            ),
            dimensions=[
                Dimension(
                    "dim_scan",
                    values={
                        hepatic_data["parameter"]: Q(
                            hepatic_data["range"], hepatic_data["units"]
                        )
                    },
                )
            ],
        )

        return tcscans

    @override
    def charts(self) -> dict[str, Chart]:
        # Calculate PK parameters for each scenario
        self.pk_dfs = self.calculate_glimepiride_pk()

        return {
            **self.charts_timecourses(),
            **self.charts_pharmacokinetics(),
        }

    def charts_timecourses(self) -> dict[str, Chart]:
        """Visualize timecourse data for renal and hepatic scans."""
        sids = [
            "Carm_gli",
            "Carm_gli_m1",
            "Carm_gli_m2",
            "Aurine_gli_m1",
            "Aurine_gli_m2",
            "Afeces_gli_m1",
            "Afeces_gli_m2",
        ]
        figures: dict[str, Chart] = {}

        scenario_keys = {
            "scan_po_renal": self.scan_map["renal_scan"],
            "scan_po_hepatic": self.scan_map["hepatic_scan"],
        }

        for scenario_key, scan_data in scenario_keys.items():
            range_values = scan_data["range"]
            rmin, rmax = range_values[0], range_values[-1]

            res = self.results[f"task_{scenario_key}"]

            # Subplots
            num_rows = int(np.ceil(len(sids) / 2))
            chart = Chart(
                12 * 72.0,
                4 * 72.0 * num_rows,
                rows=num_rows,
                columns=2,
                wspace=0.2,
                hspace=0.3,
                # the fonts of the matplotlib figure
                fonts={
                    "plot_title": 18,
                    "title_weight": "bold",
                    "label": 16,
                    "label_weight": "bold",
                    "tick": 8,
                },
            )
            # the light end of the colormap is invisible on white
            if scan_data["scale"] == "linear":
                positions = (range_values - rmin) / (rmax - rmin)
            else:  # "log"
                positions = (np.log10(range_values) - np.log10(rmin)) / (
                    np.log10(rmax) - np.log10(rmin)
                )
            colors = import_core().color_scale(
                scan_data["colormap"].lower(),
                0.0,
                1.0,
                [float(c) for c in positions],
                start=self.colormap_start,
            )

            for row, sid in enumerate(sids):
                ylabel = (
                    "Concentration [mM]"
                    if sid.startswith("Carm_")
                    else "Amount [mmole]"
                )
                plot = chart.plot(
                    row // 2,
                    row % 2,
                    title=f"{self.labels[sid]} - {scan_data['label']}",
                    x=ChartAxis(label="Time [hr]"),
                    y=ChartAxis(label=ylabel),
                    legend=False,
                )
                for idx, (value, color) in enumerate(
                    zip(range_values, colors, strict=True)
                ):
                    run = self.uncertainty
                    if run is None:
                        time, values = point_timecourse(res, sid, dim_scan=idx)
                    else:
                        time, lower, values, upper = point_band(
                            res,
                            sid,
                            across=run.id,
                            quantiles=run.quantiles,
                            dim_scan=idx,
                        )
                    time_data = Q(time, res.units["time"]).to("hr").magnitude
                    # the band of the draws of the reference only, the bands
                    # of all points would cover each other
                    if run is not None and np.isclose(value, scan_data["default"]):
                        plot.area(
                            time_data,
                            lower,
                            upper,
                            color=color,
                            fill_opacity=self.band_alpha,
                        )
                    plot.curve(time_data, values, color=color, width=1.5)

            figures[f"timecourse_{scenario_key}"] = chart

        return figures

    def charts_pharmacokinetics(self) -> dict[str, Chart]:
        """Plot PK parameters vs scanned values."""
        pk_parameters = {
            "glimepiride": ["auc_last", "tmax", "thalf", "cl_f"],
        }

        figures: dict[str, Chart] = {}

        scenario_keys = {
            "scan_po_renal": self.scan_map["renal_scan"],
            "scan_po_hepatic": self.scan_map["hepatic_scan"],
        }

        for substance, parameters in pk_parameters.items():
            for scenario_key, scan_data in scenario_keys.items():
                df = self.pk_dfs[f"task_{scenario_key}"]
                df_sub = df[df.substance == substance]

                if df_sub.empty:
                    continue

                chart = Chart(
                    6 * 72.0 * len(parameters),
                    6 * 72.0,
                    title=(
                        f"PK Parameters: {substance.capitalize()} "
                        f"({scan_data['label']})"
                    ),
                    columns=len(parameters),
                    # the fonts of the matplotlib figure
                    fonts={
                        "title": 22,
                        "title_weight": "bold",
                        "plot_title": 18,
                        "label": 16,
                        "label_weight": "bold",
                        "tick": 10,
                    },
                )

                for col, pk_param in enumerate(parameters):
                    param_values = df_sub[pk_param].to_numpy(dtype=float)

                    # Get unit label
                    unit_col = f"{pk_param}_unit"
                    unit = (
                        df_sub[unit_col].iloc[0]
                        if unit_col in df_sub.columns and not df_sub[unit_col].empty
                        else ""
                    )

                    # Set y-axis limits, above the band of the draws
                    upper_col = f"{pk_param}_upper"
                    if upper_col in df_sub.columns:
                        param_values = df_sub[upper_col].to_numpy(dtype=float)
                    max_val = param_values.max() if param_values.size > 0 else 1

                    # Format parameter name for title/label
                    formatted_pk = {"auc_last": "AUC", "cl_f": "CL"}.get(
                        pk_param, pk_param.capitalize()
                    )

                    plot = chart.plot(
                        0,
                        col,
                        title=formatted_pk,
                        x=ChartAxis(label=scan_data["label"], grid=True),
                        y=ChartAxis(
                            label=f"{formatted_pk} [{unit}]",
                            min=0.0,
                            max=float(max_val) * 1.5,
                            grid=True,
                        ),
                        legend=len(pk_parameters) > 1,
                    )
                    plot.rule(
                        scan_data["default"],
                        orientation="vertical",
                        color="grey",
                        line="dashed",
                        width=1.5,
                    )

                    # Set color based on scenario
                    color = (
                        "tab:green" if scenario_key == "scan_po_renal" else "tab:blue"
                    )

                    self.fill_band(plot, df_sub["value"], df_sub, pk_param, color)
                    plot.curve(
                        df_sub["value"].to_numpy(dtype=float),
                        df_sub[pk_param].to_numpy(dtype=float),
                        label=substance,
                        color=color,
                        width=2.0,
                    )

                figures[f"{substance}_{scenario_key}"] = chart
        return figures

    def calculate_glimepiride_pk(self) -> dict[str, pd.DataFrame]:
        """Calculate the PK parameters of every scan by task key.

        The scanned value is the column `value`; in a run over the draws the
        median and the band of the draws.
        """
        scans = {
            "scan_po_renal": self.scan_map["renal_scan"],
            "scan_po_hepatic": self.scan_map["hepatic_scan"],
        }
        return {
            f"task_{key}": self.pk_band(
                self.scan_pk(self.results[f"task_{key}"], "value", spec["range"])
            )
            for key, spec in scans.items()
        }


if __name__ == "__main__":
    MODEL.run_experiments(
        GlimepirideParameterScan, output_dir="GlimepirideParameterScan"
    )
