"""Base class of the glimepiride simulation experiments."""

from collections.abc import Mapping, Sequence
from typing import ClassVar

import numpy as np
import pandas as pd
from pkpdsim.pbpk import PBPKSimulationExperiment, molecular_weights
from sbmlsim.plot.chart import ChartPlot
from sbmlsim.plot.colors import normalize_color
from sbmlsim.result import ScanResult
from sbmlsim.units import Quantity

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.glimepiride_pk import (
    band,
    calculate_glimepiride_pk,
)
from pkdb_models.models.glimepiride.models.definition import DEFINITION


def map_color(colors: Sequence[str], fraction: float) -> str:
    """Get the color at a fraction of a color map of its own colors.

    The map runs linearly between its colors, which are equally spaced from 0
    to 1, in the 256 colors of `LinearSegmentedColormap.from_list` of
    matplotlib; the named
    colormaps of matplotlib are `sbmlsim_core.color_scale`.

    Args:
        colors: the colors of the map, from its start to its end.
        fraction: the position in the map from 0 to 1, clipped to it.

    Returns:
        The color as `#rrggbb`.
    """
    rgb = np.array(
        [
            [int(hex_color[k : k + 2], 16) for k in (1, 3, 5)]
            for hex_color in (str(normalize_color(c)) for c in colors)
        ],
        dtype=float,
    )
    # the 256 colors of the lookup table of matplotlib
    n = 256
    index = min(int(float(np.clip(fraction, 0.0, 1.0)) * n), n - 1)
    position = index / (n - 1) * (len(rgb) - 1)
    k = min(int(position), len(rgb) - 2)
    mixed = rgb[k] + (position - k) * (rgb[k + 1] - rgb[k])
    return "#" + "".join(f"{round(v):02x}" for v in mixed)


class GlimepirideSimulationExperiment(PBPKSimulationExperiment):
    """Base class of the glimepiride simulation experiments.

    The food effect is the slower gastric emptying of the fed state of the
    library (`FED`, with a meal the AUC of glimepiride is 9 % and its Cmax
    8 % lower [Amaryl label]), which the fed arms and the glucose loads of
    the studies set; the model has no factors of interacting drugs: the
    coadministered drugs of the studies (gemigliptin, rosuvastatin,
    dapagliflozin) do not change the pharmacokinetics of glimepiride. The
    CYP2C9 genotype is the activity `LI__f_cyp2c9` (`cyp2c9_activity`), the
    renal function `f_renal_function` (a measured creatinine clearance is
    `renal_function`, the classes of renal impairment `renal_map`), cirrhosis
    the Child-Pugh severity `CP_severity` (`cirrhosis_map`).
    """

    pkpd_model = MODEL
    selections = (
        "time",
        # dosing
        "IVDOSE_gli",
        "PODOSE_gli",
        "IVDOSE_gli_m1",
        # arm vein plasma
        "Carm_gli",
        "Carm_gli_m1",
        "Carm_gli_m2",
        "Carm_gli_m1_m2",
        # urine
        "Aurine_gli_m1",
        "Aurine_gli_m2",
        "Aurine_gli_m1_m2",
        # feces
        "Afeces_gli",
        "Afeces_gli_m1",
        "Afeces_gli_m2",
        "Afeces_gli_m1_m2",
        # cases
        "f_renal_function",
        "CP_severity",
        "LI__f_cyp2c9",
        # liver
        "[LI__Cic_gli]",
        "[LI__Cic_gli_m1]",
        "[LI__Cic_gli_m2]",
        # kidney
        "GFR",  # glomerular filtration rate (the creatinine clearance)
    )

    font: ClassVar[dict[str, str | int]] = {"weight": "bold", "size": 22}
    scan_font: ClassVar[dict[str, str | int]] = {"weight": "bold", "size": 15}
    tick_font_size = 12
    suptitle_font_size = 25

    # labels
    label_time = "Time"
    label_gli = "Glimepiride"
    label_m1 = "M1"
    label_m2 = "M2"
    label_m1_m2 = "M1+M2"

    # labels plasma
    label_gli_plasma = label_gli + " Plasma"
    label_m1_plasma = label_m1 + " Plasma"
    label_m2_plasma = label_m2 + " Plasma"
    label_m1_m2_plasma = label_m1_m2 + " Plasma"

    # labels serum
    label_gli_serum = label_gli + " Serum"
    label_m1_serum = label_m1 + " Serum"
    label_m2_serum = label_m2 + " Serum"
    label_m1_m2_serum = label_m1_m2 + " Serum"

    # labels urine
    label_m1_urine = label_m1 + " Urine"
    label_m2_urine = label_m2 + " Urine"
    label_m1_m2_urine = label_m1_m2 + " Urine"

    # labels feces
    label_gli_feces = label_gli + " Feces"
    label_m1_feces = label_m1 + " Feces"
    label_m2_feces = label_m2 + " Feces"
    label_m1_m2_feces = label_m1_m2 + " Feces"

    labels: ClassVar[Mapping[str, str]] = {
        "time": "Time",
        "Carm_gli": label_gli + " Plasma",
        "Carm_gli_m1": label_m1 + " Plasma",
        "Carm_gli_m2": label_m2 + " Plasma",
        "Carm_gli_m1_m2": label_m1_m2 + " Plasma",
        "Aurine_gli_m1": label_m1_urine,
        "Aurine_gli_m2": label_m2_urine,
        "Aurine_gli_m1_m2": label_m1_m2_urine,
        "Afeces_gli": label_gli_feces,
        "Afeces_gli_m1": label_m1_feces,
        "Afeces_gli_m2": label_m2_feces,
        "Afeces_gli_m1_m2": label_m1_m2_feces,
        "[LI__Cic_gli]": label_gli + " Liver",
        "[LI__Cic_gli_m1]": label_m1 + " Liver",
        "[LI__Cic_gli_m2]": label_m2 + " Liver",
        "GFR": "GFR",
    }

    # units
    unit_time = "hr"
    unit_metabolite = "µM"
    unit_metabolite_urine = "µmole"
    unit_metabolite_feces = "µmole"

    unit_gli = unit_metabolite
    unit_m1 = unit_metabolite
    unit_m2 = unit_metabolite
    unit_m1_m2 = unit_metabolite

    unit_m1_urine = unit_metabolite_urine
    unit_m2_urine = unit_metabolite_urine
    unit_m1_m2_urine = unit_metabolite_urine
    unit_gli_feces = unit_metabolite_feces
    unit_m1_feces = unit_metabolite_feces
    unit_m2_feces = unit_metabolite_feces
    unit_m1_m2_feces = unit_metabolite_feces

    units: ClassVar[Mapping[str, str]] = {
        "time": unit_time,
        "Carm_gli": unit_gli,
        "Carm_gli_m1": unit_m1,
        "Carm_gli_m2": unit_m2,
        "Carm_gli_m1_m2": unit_m1_m2,
        "Aurine_gli_m1": unit_m1_urine,
        "Aurine_gli_m2": unit_m2_urine,
        "Aurine_gli_m1_m2": unit_m1_m2_urine,
        "Afeces_gli": unit_gli_feces,
        "Afeces_gli_m1": unit_m1_feces,
        "Afeces_gli_m2": unit_m2_feces,
        "Afeces_gli_m1_m2": unit_m1_m2_feces,
        "[LI__Cic_gli]": unit_gli,
        "[LI__Cic_gli_m1]": unit_m1,
        "[LI__Cic_gli_m2]": unit_m2,
        "GFR": "ml/min",
    }

    #: the substance of the short names of the studies (`gli`, `m1`, `m2`,
    #: `m1_m2`, the keys of their mappings) in the ids of the model
    substance_ids: ClassVar[Mapping[str, str]] = {
        "gli": "gli",
        "m1": "gli_m1",
        "m2": "gli_m2",
        "m1_m2": "gli_m1_m2",
    }

    @classmethod
    def plasma_id(cls, sid: str) -> str:
        """Get the concentration in the plasma of the arm vein of a short name.

        Args:
            sid: the short name of a substance of the studies (`gli`, `m1`,
                `m2`, `m1_m2`).

        Returns:
            The id of the concentration in the plasma of the arm vein, e.g.
            `Carm_gli_m1` of `m1`.
        """
        return f"Carm_{cls.substance_ids[sid]}"

    # ----------- Genotypes --------------
    # see https://www.pharmgkb.org/page/cyp2c9RefMaterials

    cyp2c9_allele_activity: ClassVar[dict[str, float]] = {
        "*1": 1.00,  # [Reference allele]
        "*2": 0.68,  # [Dai2014, Yang2018]
        "*3": 0.23,  # [Dai2014, Maekawa2009, Suzuki2006, Yang2018]
        "*8": 0.09,  # [Dai2014]
        "*11": 0.61,  # [Dai2014]
        "*13": 0.02,  # [Dai2014]
        "*14": 0.06,  # [Dai2014]
        "*16": 0.04,  # [Dai2014]
        "*19": 0.01,  # [Dai2014]
        "*23": 0.07,  # [Dai2014]
        "*26": 0.10,  # [Dai2014]
        "*27": 0.15,  # [Dai2014]
        "*28": 0.44,  # [Dai2014]
        "*29": 0.36,  # [Dai2014]
        "*30": 0.25,  # [Dai2014]
        "*31": 0.14,  # [Dai2014]
        "*33": 0.04,  # [Dai2014]
        "*34": 0.41,  # [Dai2014]
        "*36": 1.46,  # [Dai2014]
        "*37": 0.75,  # [Dai2014]
        "*38": 0.64,  # [Dai2014]
        "*39": 0.10,  # [Dai2014]
        "*40": 1.03,  # [Dai2014]
        "*41": 0.75,  # [Dai2014]
        "*42": 0.03,  # [Dai2014]
        "*43": 0.07,  # [Dai2014]
        "*44": 0.15,  # [Dai2014]
        "*45": 0.08,  # [Dai2014]
        "*46": 0.23,  # [Dai2014]
        "*47": 1.15,  # [Dai2014]
        "*48": 0.67,  # [Dai2014]
        "*49": 0.51,  # [Dai2014]
        "*50": 0.29,  # [Dai2014]
        "*51": 0.91,  # [Dai2014]
        "*52": 0.03,  # [Dai2014]
        "*53": 0.87,  # [Dai2014]
        "*54": 0.95,  # [Dai2014]
        "*55": 0.11,  # [Dai2014]
        "*56": 0.81,  # [Dai2014]
        "no": 0.0,  # [No activity]
    }

    cyp2c9_activity: ClassVar[dict[str, float]] = {
        "*1/*1": (cyp2c9_allele_activity["*1"] + cyp2c9_allele_activity["*1"]) / 2,
        "*1/*2": (cyp2c9_allele_activity["*1"] + cyp2c9_allele_activity["*2"]) / 2,
        "*1/*3": (cyp2c9_allele_activity["*1"] + cyp2c9_allele_activity["*3"]) / 2,
        "*3/*3": (cyp2c9_allele_activity["*3"] + cyp2c9_allele_activity["*3"]) / 2,
    }

    # cyp2c9 colors for time course plots
    cyp2c9_colors: ClassVar[dict[str, str]] = {
        "*1/*1": "black",
        "*1/*2": "#b589d6",
        "*1/*3": "#804fb3",
        "*3/*3": "#552586",
    }

    # cyp2c9 colors for all other analyses
    cyp2c9_colors_analyses: ClassVar[dict[str, str]] = {
        "*1/*1": "lightgrey",
        "*1/*2": "#b589d6",
        "*1/*3": "#804fb3",
        "*3/*3": "#552586",
    }

    dose_values: ClassVar[list[float]] = [
        0.25,
        0.5,
        0.75,
        1,
        1.25,
        1.5,
        2,
        3,
        4,
        5,
        6,
        7,
        8,
    ]
    # the lowest doses are light, but visible on white
    dose_palette: ClassVar[list[str]] = [
        "#FFD27A",
        "#FFC966",
        "#FFC04D",
        "#FFB940",
        "#FFB533",
        "#FFA500",
        "#FF9933",
        "#FF8C00",
        "#FF7F00",
        "#FF6600",
        "#E55100",
        "#CC4400",
        "#B33300",
    ]
    dose_colors: ClassVar[dict[float, str]] = dict(
        zip(dose_values, dose_palette, strict=True)
    )

    bodyweights: ClassVar[list[float]] = [45, 70, 95, 120, 145, 170]
    bodyweight_palette: ClassVar[list[str]] = [
        "#f5c6d0",
        "#de93b0",
        "#c76091",
        "#a93b72",
        "#842655",
        "#601038",
    ]
    bodyweight_colors: ClassVar[dict[float, str]] = dict(
        zip(bodyweights, bodyweight_palette, strict=True)
    )

    #: the molecular weights of the model by the id of the substance (`gli`,
    #: `gli_m1`, `gli_m2` and `gli_m1_m2`, the mean of M1 and M2), for the
    #: conversion of the data
    Mr: ClassVar[Mapping[str, Quantity]] = molecular_weights(DEFINITION)

    # --- Scans over the draws of the fitted parameters ---
    #: the opacity of the bands of the draws of the fitted parameters
    band_alpha = 0.2

    def scan_pk(self, res: ScanResult, column: str, values: np.ndarray) -> pd.DataFrame:
        """Calculate the pharmacokinetic parameters of every simulation of a scan.

        In a run over the draws of the fitted parameters (`run_simulation
        pkdb_models.models.glimepiride --uncertainty`) a row per draw, see
        `calculate_glimepiride_pk`; `pk_band` reduces the draws.

        Args:
            res: result of the scan of one dimension.
            column: the column of the scanned value.
            values: the scanned values in the order of the points of the scan.

        Returns:
            One row per substance, point and draw with the scanned value.
        """
        df = calculate_glimepiride_pk(experiment=self, res=res, across=self.across())
        df[column] = np.asarray(values)[df["point"].to_numpy()]
        return df

    def pk_band(self, df: pd.DataFrame) -> pd.DataFrame:
        """Get the median and the band of the draws of the parameters of a scan.

        Without draws the parameters are returned as they are, with draws the
        median of every numerical column and its quantiles in
        `<column>_lower` and `<column>_upper` (`glimepiride_pk.band`).
        """
        if self.uncertainty is None:
            return df
        return band(df, self.uncertainty.quantiles)

    def fill_band(
        self,
        plot: ChartPlot,
        x: pd.Series | np.ndarray,
        df: pd.DataFrame,
        column: str,
        color: str,
    ) -> None:
        """Draw the band of the draws of a parameter of a scan, if there are draws."""
        if f"{column}_lower" not in df.columns:
            return
        plot.area(
            np.asarray(x, dtype=float),
            df[f"{column}_lower"].to_numpy(dtype=float),
            df[f"{column}_upper"].to_numpy(dtype=float),
            color=color,
            fill_opacity=self.band_alpha,
        )
