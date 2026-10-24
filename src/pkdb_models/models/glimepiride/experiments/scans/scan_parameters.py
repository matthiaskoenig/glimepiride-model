"""Parameter scans of glimepiride (renal function and cirrhosis).

The renal function and the degree of cirrhosis are scanned after a single oral
dose of 4 mg glimepiride. The matplotlib figures show the timecourses of the
scans and the pharmacokinetic parameters of glimepiride over the scanned
parameter.
"""

from typing import ClassVar, Literal, TypedDict, override

import numpy as np
import pandas as pd
from matplotlib import colormaps
from matplotlib import pyplot as plt
from pkpdsim.scan import point_band, point_timecourse
from sbmlsim import Q
from sbmlsim.plot.serialization_matplotlib import FigureMPL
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
    #: name of a matplotlib colormap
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

    #: PK parameters of the scans by task key, set by `figures_mpl`
    pk_dfs: dict[str, pd.DataFrame]

    # Number of points in each scan
    num_points = 15

    # Defines parameter scans for 'renal_scan' and 'hepatic_scan'
    scan_map: ClassVar[dict[str, ScanSpec]] = {
        "renal_scan": {
            "parameter": "KI__f_renal_function",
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
            "parameter": "f_cirrhosis",
            "default": 0.0,
            "range": np.linspace(
                0, 0.9, num=num_points
            ),  # Normal to severe hepatic impairment
            "scale": "linear",
            "colormap": "Blues",
            "units": "dimensionless",
            "label": "Cirrhosis degree",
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
                    "f_cirrhosis": Q(0.0, "dimensionless"),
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
                    "KI__f_renal_function": Q(1.0, "dimensionless"),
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
    def figures_mpl(self) -> dict[str, FigureMPL]:
        # Calculate PK parameters for each scenario
        self.pk_dfs = self.calculate_glimepiride_pk()

        return {
            **self.figures_mpl_timecourses(),
            **self.figures_mpl_pharmacokinetics(),
        }

    def figures_mpl_timecourses(self) -> dict[str, FigureMPL]:
        """Visualize timecourse data for renal and hepatic scans."""
        sids = [
            "[Cve_gli]",
            "[Cve_m1]",
            "[Cve_m2]",
            "Aurine_m1",
            "Aurine_m2",
            "Afeces_m1",
            "Afeces_m2",
        ]
        figures: dict[str, FigureMPL] = {}

        scenario_keys = {
            "scan_po_renal": self.scan_map["renal_scan"],
            "scan_po_hepatic": self.scan_map["hepatic_scan"],
        }

        for scenario_key, scan_data in scenario_keys.items():
            cmap = colormaps[scan_data["colormap"]]
            range_values = scan_data["range"]
            rmin, rmax = range_values[0], range_values[-1]

            res = self.results[f"task_{scenario_key}"]

            # Subplots
            num_rows = int(np.ceil(len(sids) / 2))
            f, axes = plt.subplots(
                nrows=num_rows,
                ncols=2,
                figsize=(12, 4 * num_rows),
                dpi=150,
            )
            axes = axes.flatten()

            for row, sid in enumerate(sids):
                ax = axes[row]
                for idx, value in enumerate(range_values):
                    # Calculate color based on parameter value
                    if scan_data["scale"] == "linear":
                        c = (value - rmin) / (rmax - rmin)
                    else:  # "log"
                        c = (np.log10(value) - np.log10(rmin)) / (
                            np.log10(rmax) - np.log10(rmin)
                        )

                    color = cmap(c)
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
                        ax.fill_between(
                            time_data,
                            lower,
                            upper,
                            color=color,
                            alpha=self.band_alpha,
                            linewidth=0,
                        )
                    ax.plot(time_data, values, color=color)

                ax.set_title(f"{sid} - {scenario_key}", fontsize=18, fontweight="bold")
                ax.set_xlabel("Time [hr]", fontsize=16, fontweight="bold")
                ylabel = (
                    "Concentration [mM]" if sid.startswith("[") else "Amount [mmole]"
                )
                ax.set_ylabel(ylabel, fontsize=16, fontweight="bold")
                ax.tick_params(axis="both", labelsize=8)

            # Remove unused subplots
            for idx in range(len(sids), len(axes)):
                f.delaxes(axes[idx])

            f.tight_layout()
            f.subplots_adjust(hspace=0.3, wspace=0.2)

            figures[f"timecourse_{scenario_key}"] = f

        return figures

    def figures_mpl_pharmacokinetics(self) -> dict[str, FigureMPL]:
        """Plot PK parameters vs scanned values."""
        pk_parameters = {
            "glimepiride": ["auc_last", "tmax", "thalf", "cl_f"],
        }

        figures: dict[str, FigureMPL] = {}

        scenario_keys = {
            "scan_po_renal": self.scan_map["renal_scan"],
            "scan_po_hepatic": self.scan_map["hepatic_scan"],
        }

        for substance, parameters in pk_parameters.items():
            for scenario_key, scan_data in scenario_keys.items():
                f, axes = plt.subplots(
                    nrows=1,
                    ncols=len(parameters),
                    figsize=(6 * len(parameters), 6),
                    dpi=300,
                )
                f.suptitle(
                    f"PK Parameters: {substance.capitalize()} ({scenario_key.capitalize()})",
                    fontsize=22,
                    fontweight="bold",
                )

                axes = axes.flatten()

                df = self.pk_dfs[f"task_{scenario_key}"]
                df_sub = df[df.substance == substance]

                if df_sub.empty:
                    continue

                for col, pk_param in enumerate(parameters):
                    ax = axes[col]
                    ax.axvline(x=scan_data["default"], color="grey", linestyle="--")

                    param_values = df_sub[pk_param].to_numpy(dtype=float)

                    # Get unit label
                    unit_col = f"{pk_param}_unit"
                    unit = (
                        df_sub[unit_col].iloc[0]
                        if unit_col in df_sub.columns and not df_sub[unit_col].empty
                        else ""
                    )

                    # Set color based on scenario
                    color = (
                        "tab:green" if scenario_key == "scan_po_renal" else "tab:blue"
                    )

                    self.fill_band(ax, df_sub["value"], df_sub, pk_param, color)
                    ax.plot(
                        df_sub["value"],
                        param_values,
                        label=substance,
                        color=color,
                        linewidth=2,
                    )

                    # Disable scientific notation on y-axis
                    ax.ticklabel_format(style="plain", axis="y")

                    # Set y-axis limits, above the band of the draws
                    upper_col = f"{pk_param}_upper"
                    if upper_col in df_sub.columns:
                        param_values = df_sub[upper_col].to_numpy(dtype=float)
                    max_val = param_values.max() if param_values.size > 0 else 1
                    ax.set_ylim(bottom=0, top=max_val * 1.5)

                    # Format parameter name for title/label
                    formatted_pk = {"auc_last": "AUC", "cl_f": "CL"}.get(
                        pk_param, pk_param.capitalize()
                    )

                    # Set subplot title and labels
                    ax.set_title(formatted_pk, fontsize=18, fontweight="bold")
                    ax.set_ylabel(
                        f"{formatted_pk} [{unit}]", fontsize=16, fontweight="bold"
                    )
                    ax.set_xlabel(scan_data["label"], fontsize=16, fontweight="bold")

                    # Add grid
                    ax.grid(True, linestyle="--", alpha=0.6)

                    if len(pk_parameters) > 1:
                        ax.legend()

                figures[f"{substance}_{scenario_key}"] = f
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
