"""Base class of the glimepiride simulation experiments."""

from collections.abc import Mapping
from typing import ClassVar, NamedTuple

import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.typing import ColorType
from pkpdsim.experiment import PKPDSimulationExperiment
from pkpdsim.impairment import RENAL_COLORS_END_STAGE, RENAL_FUNCTION_GFR
from sbmlsim import Q
from sbmlsim.result import ScanResult
from sbmlsim.units import Quantity

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.glimepiride_pk import (
    band,
    calculate_glimepiride_pk,
)


class MolecularWeights(NamedTuple):
    """Molecular weights for the conversion of the data."""

    gli: Quantity
    m1: Quantity
    m2: Quantity
    m1_m2: Quantity


class GlimepirideSimulationExperiment(PKPDSimulationExperiment):
    """Base class of the glimepiride simulation experiments.

    The model has no food effect (with a meal the AUC of glimepiride is 9 %
    and its Cmax 8 % lower [Amaryl label]) and no factors of interacting
    drugs: the coadministered drugs of the studies (gemigliptin, rosuvastatin,
    dapagliflozin) do not change the pharmacokinetics of glimepiride. The
    CYP2C9 genotype is the activity `LI__f_cyp2c9` (`cyp2c9_activity`), the
    renal function `KI__f_renal_function` (a measured creatinine clearance of
    X ml/min is X/101, `renal_map`), cirrhosis `f_cirrhosis`.
    """

    pkpd_model = MODEL
    selections = (
        "time",
        # dosing
        "IVDOSE_gli",
        "PODOSE_gli",
        "IVDOSE_m1",
        # venous plasma
        "[Cve_gli]",
        "[Cve_m1]",
        "[Cve_m2]",
        "[Cve_m1_m2]",
        # urine
        "Aurine_m1",
        "Aurine_m2",
        "Aurine_m1_m2",
        # feces
        "Afeces_gli",
        "Afeces_m1",
        "Afeces_m2",
        "Afeces_m1_m2",
        # cases
        "KI__f_renal_function",
        "f_cirrhosis",
        "LI__f_cyp2c9",
        # liver
        "[LI__gli]",
        "[LI__m1]",
        "[LI__m2]",
        # kidney
        "KI__GFR",  # glomerular filtration rate
        "KI__crcl",  # creatinine clearance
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
        "[Cve_gli]": label_gli + " Plasma",
        "[Cve_m1]": label_m1 + " Plasma",
        "[Cve_m2]": label_m2 + " Plasma",
        "[Cve_m1_m2]": label_m1_m2 + " Plasma",
        "Aurine_m1": label_m1_urine,
        "Aurine_m2": label_m2_urine,
        "Aurine_m1_m2": label_m1_m2_urine,
        "Afeces_gli": label_gli_feces,
        "Afeces_m1": label_m1_feces,
        "Afeces_m2": label_m2_feces,
        "Afeces_m1_m2": label_m1_m2_feces,
        "[LI__gli]": label_gli + " Liver",
        "[LI__m1]": label_m1 + " Liver",
        "[LI__m2]": label_m2 + " Liver",
        "KI__GFR": "GFR",
        "KI__crcl": "Creatinine clearance",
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
        "[Cve_gli]": unit_gli,
        "[Cve_m1]": unit_m1,
        "[Cve_m2]": unit_m2,
        "[Cve_m1_m2]": unit_m1_m2,
        "Aurine_m1": unit_m1_urine,
        "Aurine_m2": unit_m2_urine,
        "Aurine_m1_m2": unit_m1_m2_urine,
        "Afeces_gli": unit_gli_feces,
        "Afeces_m1": unit_m1_feces,
        "Afeces_m2": unit_m2_feces,
        "Afeces_m1_m2": unit_m1_m2_feces,
        "[LI__gli]": unit_gli,
        "[LI__m1]": unit_m1,
        "[LI__m2]": unit_m2,
        "KI__GFR": "ml/min",
        "KI__crcl": "ml/min",
    }

    # ----------- Renal map --------------
    # the renal function of the classes of renal impairment relative to the
    # GFR of 101 ml/min of the model (`KI__GFR_base`)
    renal_map = RENAL_FUNCTION_GFR
    renal_colors = RENAL_COLORS_END_STAGE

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

    # molecular weights of glimepiride and its metabolites
    Mr: ClassVar[MolecularWeights] = MolecularWeights(
        gli=Q(490.616, "g/mole"),
        m1=Q(506.62, "g/mole"),
        m2=Q(520.6, "g/mole"),
        m1_m2=Q(513.6, "g/mole"),  # mean metabolites weight
    )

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
        across = None if self.uncertainty is None else self.uncertainty.id
        df = calculate_glimepiride_pk(experiment=self, res=res, across=across)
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
        ax: Axes,
        x: pd.Series | np.ndarray,
        df: pd.DataFrame,
        column: str,
        color: ColorType,
    ) -> None:
        """Draw the band of the draws of a parameter of a scan, if there are draws."""
        if f"{column}_lower" not in df.columns:
            return
        ax.fill_between(
            np.asarray(x, dtype=float),
            df[f"{column}_lower"].to_numpy(dtype=float),
            df[f"{column}_upper"].to_numpy(dtype=float),
            color=color,
            alpha=self.band_alpha,
            linewidth=0,
        )
