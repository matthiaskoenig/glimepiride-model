"""Pharmacokinetic parameters of the glimepiride scans.

The pharmacokinetic parameters are the non-compartmental analysis of
`pkpdutils`, named like the variables of its `NCAResult` (e.g. `auc_last`,
`auc_inf_obs`, `cmax`, `tmax`, `thalf`, `lambda_z`, `cl_f`, `vz_f`), with the
unit of every parameter in `<name>_unit`, for glimepiride and its metabolites
M1 and M2 in plasma. The dose of all three is the oral dose of glimepiride in
mmole, so `cl_f` and `vz_f` of a metabolite are apparent values relative to
the dose of glimepiride. The parameters which the scans use are given in the
units of `UNITS`: times in min, concentrations in mM, clearances in l/min.
The concentrations below `LLOQ_FRACTION` of the maximum are below the limit of
quantification, so that the noise of the integrator is not the terminal phase.

A scan has one dimension, the scanned parameter; a run over the draws of the
fitted parameters (`run_simulation pkdb_models.models.glimepiride
--uncertainty`) adds the dimension of the draws. The parameters are calculated
for every point of every dimension, a row per point with its position along
each dimension (the columns `point` and, with draws, `draw`); `band` reduces the
draws to their median and quantiles.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd
from pkpdsim.pk import nca_frame, scan_nca
from pkpdutils import Route, ureg
from sbmlsim import Q
from sbmlsim.result import ScanResult
from sbmlsim.result.scan import end_values, scan_dimensions, start_values

if TYPE_CHECKING:
    from pkdb_models.models.glimepiride.experiments.base_experiment import (
        GlimepirideSimulationExperiment,
    )

#: oral dose of the scans
DOSE = "PODOSE_gli"
#: the substances by id of the concentration in plasma (`Carm_<id>`, the
#: plasma of the arm vein)
SUBSTANCES: dict[str, str] = {
    "gli": "glimepiride",
    "gli_m1": "M1",
    "gli_m2": "M2",
}
#: the metabolites which are excreted: the clearances by route of excretion ->
#: the cumulative amount excreted
EXCRETIONS: dict[str, dict[str, str]] = {
    sid: {"cl_renal": f"Aurine_{sid}", "cl_fecal": f"Afeces_{sid}"}
    for sid in ["gli_m1", "gli_m2"]
}
#: units of the parameters
UNITS: dict[str, str] = {
    "cmax": "mM",
    "tmax": "min",
    "auc_last": "mM * min",
    "auc_inf_obs": "mM * min",
    "thalf": "min",
    "lambda_z": "1/min",
    "cl_f": "l/min",
    "vz_f": "l",
    "cl_renal": "l/min",
    "cl_fecal": "l/min",
    "cl_total": "l/min",
}
#: the limit of quantification relative to the maximal concentration
LLOQ_FRACTION = 1e-3


def _point_dimension(res: ScanResult, across: str | None) -> str:
    """Get the dimension of the scan besides the draws `across`.

    Raises:
        ValueError: if the scan has not one dimension besides the draws.
    """
    dims = scan_dimensions(res, across)
    if len(dims) != 1:
        raise ValueError(
            f"A scan of one dimension is required, not of {dims} (draws: {across})."
        )
    return dims[0]


def calculate_glimepiride_pk(
    experiment: GlimepirideSimulationExperiment,
    res: ScanResult,
    across: str | None = None,
) -> pd.DataFrame:
    """Calculate the pharmacokinetic parameters of every simulation of a scan.

    The non-compartmental analysis of all simulations at once per substance
    (`pkpdsim.pk.scan_nca`), with the dose of glimepiride in the substance
    unit of the concentration, which `cl_f` and `vz_f` require. The renal and
    fecal clearances of the metabolites are the amounts excreted until the
    end of the simulation over `auc_last`, the total clearance by excretion is
    their sum.

    Args:
        experiment: experiment of the scan, for the molecular weight.
        res: result of the scan.
        across: the dimension of the draws of the fitted parameters, `None`
            for a scan without draws.

    Returns:
        One row per substance and simulation of the scan with its position
        (`point`, and `draw` with draws), the simulations of glimepiride, then
        of M1 and of M2, each in the order of the scan.
    """
    point = _point_dimension(res, across)
    units = res.units
    dose_mass = Q(start_values(res, DOSE).values, units[DOSE])
    frames = []
    for sid, substance in SUBSTANCES.items():
        result = scan_nca(
            res,
            f"Carm_{sid}",
            dose=(dose_mass / experiment.Mr["gli"]).to("mmole"),
            route=Route.ORAL,
            substance=substance,
            lloq_fraction=LLOQ_FRACTION,
        )
        df = nca_frame(result).drop(columns="nca_flags")
        position = tuple(df[dim].to_numpy() for dim in res.dims)
        extra = {"dose": ureg.Quantity(dose_mass.to("mg").magnitude[position], "mg")}
        if sid in EXCRETIONS:
            auc_last = ureg.Quantity(
                df["auc_last"].to_numpy(), df["auc_last_unit"].iloc[0]
            )
            clearances = {}
            for cl_key, amount_sid in EXCRETIONS[sid].items():
                amount = ureg.Quantity(
                    end_values(res, amount_sid).values[position],
                    str(units[amount_sid]),
                )
                extra[amount_sid] = amount
                clearances[cl_key] = amount / auc_last
            clearances["cl_total"] = clearances["cl_renal"] + clearances["cl_fecal"]
            extra.update(clearances)
        for key, value in extra.items():
            df[key] = value.magnitude
            df[f"{key}_unit"] = str(value.units)
        for key, unit in UNITS.items():
            if key in df:
                value = ureg.Quantity(df[key].to_numpy(), df[f"{key}_unit"].iloc[0]).to(
                    unit
                )
                df[key] = value.magnitude
                df[f"{key}_unit"] = str(value.units)
        df.insert(len(res.dims), "compound", substance)
        df.insert(len(res.dims) + 1, "substance", substance)
        frames.append(df)
    names = {point: "point", **({across: "draw"} if across is not None else {})}
    return pd.concat(frames, ignore_index=True).rename(columns=names)


def band(df: pd.DataFrame, quantiles: tuple[float, float]) -> pd.DataFrame:
    """Get the median and the quantiles of the parameters over the draws of every point.

    Args:
        df: the parameters of `calculate_glimepiride_pk` with the columns
            `point` and `draw`, and further columns per row (e.g. the scanned
            value or parameters in other units).
        quantiles: the lower and the upper quantile.

    Returns:
        One row per substance and point, in the order of `df`: the median of
        every numerical column, its quantiles in `<column>_lower` and
        `<column>_upper`, the first value of every other column (the units).
    """
    low, high = quantiles
    keys = ["substance", "point"]
    numeric = [
        c for c in df.select_dtypes("number").columns if c not in {"point", "draw"}
    ]
    other = [c for c in df.columns if c not in {*keys, *numeric, "draw"}]
    grouped = df.groupby(keys, sort=False)
    result = pd.concat(
        [
            grouped[other].first(),
            grouped[numeric].median(),
            grouped[numeric].quantile(low).add_suffix("_lower"),
            grouped[numeric].quantile(high).add_suffix("_upper"),
        ],
        axis=1,
    )
    # the statistics of a fragmented frame come in a block per column, and the
    # index inserted into hundreds of blocks warns: one block per dtype first
    return result.copy().reset_index()
