"""Sensitivity analysis of the glimepiride model.

The outputs are the pharmacokinetic parameters of glimepiride and its
metabolites M1 and M2 in plasma after a single oral dose of 4 mg glimepiride
(the non-compartmental analysis of `pkpdutils`) and the amount of M1 and M2
excreted into the urine. The parameters are the parameters of the model with
bounds of +-15 % around their value. The analyses are run as a script, the
local analysis by default:

    python -m pkdb_models.models.glimepiride.sensitivity.sensitivity_analysis
    python -m pkdb_models.models.glimepiride.sensitivity.sensitivity_analysis local sampling

The analyses run on `pkpdsim.sensitivity.SensitivityRunner`, which writes the
table of the parameters into `results/sensitivity` of the model and the tables
and figures of an analysis into `results/sensitivity/<analysis>`.
An analysis does not vary a parameter which one of its groups sets
(`pkpdsim.sensitivity.free_parameters`): `sampling`, over the groups, leaves out
`KI__f_renal_function`, `f_cirrhosis` and `LI__f_cyp2c9`. The environment
variable `PKPDSIM_SENSITIVITY_N` replaces the numbers of samples of the global
analyses for a quick run, see `pkpdsim.sensitivity.sample_size`.

The model without glimepiride is stationary, so the simulation of a group
starts with the dose. The dose is followed for `END_HR` hours, long enough for
the slow terminal phase of glimepiride and its metabolites (half-lives of 30 to
50 hr beyond 24 hr, longer in severe cirrhosis).
"""

from collections.abc import Callable, Mapping

import numpy as np
from pkpdsim.sensitivity import (
    FastAnalysis,
    LocalAnalysis,
    ParameterType,
    SamplingAnalysis,
    SensitivityGroup,
    SensitivityOutput,
    SensitivityParameter,
    SensitivityRunner,
    SobolAnalysis,
    parameters_from_sbml,
    set_bounds,
    set_relative_bounds,
)
from pkpdutils import NCAOptions
from sbmlsim import Q
from sbmlsim.simulation import PK, Custom, Formula, Simulation

from pkdb_models.models.glimepiride import MODEL, MODEL_PATH
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)
from pkdb_models.models.glimepiride.fitting.parameters import parameters_pk

#: oral dose of glimepiride of the analysis [mg]
DOSE_GLI = 4
#: the hours after the dose
END_HR = 240
#: the limit of quantification of the non-compartmental analysis [mM], about
#: 2e-6 of the maximal concentration of glimepiride (5e-4 mM) and 5e-5 of M2
#: (2e-5 mM) after the dose, so that the noise of the integrator is not the
#: terminal phase
LLOQ = 1e-9
#: fraction of the bounds of a parameter relative to its value
BOUNDS_FRACTION = 0.15

#: outputs of the non-compartmental analysis of glimepiride -> unit of the
#: output
PK_OUTPUTS_GLI: dict[str, str] = {
    "auc_inf_obs": "mM*min",
    "cmax": "mM",
    "tmax": "min",
    "thalf": "min",
    "vz_f": "l",
    "cl_f": "ml/min",
}
#: outputs of the non-compartmental analysis of the metabolites, without a
#: dose: no clearance or volume -> unit of the output
PK_OUTPUTS_METABOLITE: dict[str, str] = {
    "auc_inf_obs": "mM*min",
    "cmax": "mM",
    "tmax": "min",
    "thalf": "min",
}
#: the outputs whose unit has the amount of the dose: the dose is a mass
#: (`PODOSE_gli` in mg), so they are divided by the molecular weight (its value
#: at the start, a value per simulation like the parameter of the analysis)
PK_PER_DOSE_MASS: frozenset[str] = frozenset({"vz_f", "cl_f"})


def at_end(time: np.ndarray, values: dict[str, np.ndarray]) -> float:
    """Get the value of a timecourse at its end, e.g. an amount excreted."""
    (x,) = values.values()
    return float(x[np.argmax(time)])


#: the amounts excreted at the end of the simulation: id -> function,
#: selection, unit
EXCRETION: dict[
    str, tuple[Callable[[np.ndarray, dict[str, np.ndarray]], float], str, str]
] = {
    "aurine_m1_m2": (at_end, "Aurine_m1_m2", "mmole"),
}

#: the names of the analytes
NAMES: dict[str, str] = {
    "gli": "glimepiride",
    "m1": "M1",
    "m2": "M2",
}

#: the outputs with their ids and names
OUTPUTS: list[SensitivityOutput] = [
    SensitivityOutput("gli_auc_inf_obs", "glimepiride AUC∞"),
    SensitivityOutput("gli_cmax", "glimepiride Cmax"),
    SensitivityOutput("gli_tmax", "glimepiride tmax"),
    SensitivityOutput("gli_thalf", "glimepiride Half-life"),
    SensitivityOutput("gli_vz_f", "glimepiride Vz/F"),
    SensitivityOutput("gli_cl_f", "glimepiride CL/F"),
    *(
        SensitivityOutput(f"{sid}_{key}", f"{NAMES[sid]} {label}")
        for sid in ["m1", "m2"]
        for key, label in [
            ("auc_inf_obs", "AUC∞"),
            ("cmax", "Cmax"),
            ("tmax", "tmax"),
            ("thalf", "Half-life"),
        ]
    ),
    SensitivityOutput("aurine_m1_m2", "M1+M2 urine"),
]


def _pk_observables(sid: str, outputs: Mapping[str, str]) -> list:
    """Get the non-compartmental analysis of a substance in plasma and its outputs."""
    pk_id = f"pk_{sid}"
    return [
        PK(
            pk_id,
            f"[Cve_{sid}]",
            dose="PODOSE_gli",
            route="oral",
            options=NCAOptions(lloq=LLOQ),
            parameters=list(outputs),
        ),
        *(
            Formula(
                f"{sid}_{key}",
                f"{pk_id}.{key} / at(Mr_gli, 0)"
                if key in PK_PER_DOSE_MASS
                else f"{pk_id}.{key}",
                unit=unit,
            )
            for key, unit in outputs.items()
        ),
    ]


#: the observables of a simulation, the outputs with their units; the ids of
#: the analyses (`pk_gli`, ...) are no species of the model
OBSERVABLES = [
    *_pk_observables("gli", PK_OUTPUTS_GLI),
    *_pk_observables("m1", PK_OUTPUTS_METABOLITE),
    *_pk_observables("m2", PK_OUTPUTS_METABOLITE),
    *(
        Custom(key, function, unit, symbols=[selection])
        for key, (function, selection, unit) in EXCRETION.items()
    ),
]

#: the output times [hr]: every 0.02 hr in the first day after the dose
#: (absorption and maximum), every 0.5 hr after it
TIMES_HR: tuple[float, ...] = tuple(
    np.unique(
        np.concatenate(
            [
                np.linspace(0, 24, 1201),
                np.linspace(24, END_HR, 2 * (END_HR - 24) + 1),
            ]
        )
    ).tolist()
)


def sensitivity_simulation(changes: Mapping[str, float]) -> Simulation:
    """Get the simulation of a group: a single oral dose of glimepiride at time 0."""
    return Simulation(
        start=0,
        end=END_HR,
        times=TIMES_HR,
        time_unit="hr",
        preinit_changes={**changes, "PODOSE_gli": Q(DOSE_GLI, "mg")},
    )


#: the groups the analyses are run for: the control (CYP2C9 *1/*1), the stages
#: of renal impairment and of cirrhosis and the CYP2C9 genotypes *1/*3 and
#: *3/*3 of the simulation experiments
SENSITIVITY_GROUPS: list[SensitivityGroup] = [
    SensitivityGroup("control", "Control", sensitivity_simulation({}), "dimgrey"),
    *(
        SensitivityGroup(
            uid,
            name,
            sensitivity_simulation(
                {
                    "KI__f_renal_function": GlimepirideSimulationExperiment.renal_map[
                        name
                    ]
                }
            ),
            GlimepirideSimulationExperiment.renal_colors[name],
        )
        for uid, name in [
            ("mildRI", "Mild renal impairment"),
            ("modRI", "Moderate renal impairment"),
            ("sevRI", "Severe renal impairment"),
        ]
    ),
    *(
        SensitivityGroup(
            uid,
            name,
            sensitivity_simulation(
                {"f_cirrhosis": GlimepirideSimulationExperiment.cirrhosis_map[name]}
            ),
            GlimepirideSimulationExperiment.cirrhosis_colors[name],
        )
        for uid, name in [
            ("mildCirrhosis", "Mild cirrhosis"),
            ("moderateCirrhosis", "Moderate cirrhosis"),
            ("severeCirrhosis", "Severe cirrhosis"),
        ]
    ),
    *(
        SensitivityGroup(
            uid,
            f"CYP2C9 {genotype}",
            sensitivity_simulation(
                {
                    "LI__f_cyp2c9": GlimepirideSimulationExperiment.cyp2c9_activity[
                        genotype
                    ]
                }
            ),
            GlimepirideSimulationExperiment.cyp2c9_colors[genotype],
        )
        for uid, genotype in [("cyp2c9_13", "*1/*3"), ("cyp2c9_33", "*3/*3")]
    ),
]


def sensitivity_parameters() -> list[SensitivityParameter]:
    """Get the parameters of the analyses with their bounds and references."""
    parameters = parameters_from_sbml(
        MODEL_PATH,
        exclude_ids={
            # molecular weights
            "Mr_gli",
            "Mr_m1",
            "Mr_m2",
            "GU__Mr_gli",
            # reference values
            "BW_ref",
            # unchangeable values
            "FQlu",
            "FVhv",
            "FVpo",
            # dosing parameters
            "PODOSE_gli",
            "IVDOSE_gli",
            "IVDOSE_m1",
            "ti_gli",
            "ti_m1",
            "ti_m2",
            # the fast equilibria of the liver
            "LI__GLIIM_k",
            "LI__M2EX_k",
        },
        exclude_na=True,
        exclude_zero=True,
    )

    # the fitted parameters, their bounds are set relative to the value below
    set_bounds(
        parameters,
        [(fp.pid, np.nan, np.nan, ParameterType.FIT) for fp in parameters_pk],
    )
    # the scaling factors of the organ functions and of the CYP2C9 activity
    set_bounds(
        parameters,
        [
            (uid, 1 - BOUNDS_FRACTION, 1 + BOUNDS_FRACTION, ParameterType.SCALING)
            for uid in ["KI__f_renal_function", "LI__f_cyp2c9"]
        ],
    )

    # the references of the values from the literature
    references = {
        "BW": r"\cite{Ogden2004, Jones2013, Thompson2009, Brown1997}",
        "FQgu": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FQh": r"\cite{Jones2013, Wynne1989, Thompson2009, Brown1997}",
        "FQki": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FVar": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FVgu": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FVki": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FVli": r"\cite{Jones2013, Wynne1989, Thompson2009, Brown1997}",
        "FVlu": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "FVve": r"\cite{Jones2013, Thompson2009, Brown1997}",
        "COBW": r"\cite{Cattermole2017, Patel2021, Collis2001}",
        "KI__f_renal_function": r"\cite{Stevens2024}",
    }
    by_uid = {p.uid: p for p in parameters}
    for uid, reference in references.items():
        p = by_uid[uid]
        p.reference = reference
        if p.type == ParameterType.NA:
            p.type = ParameterType.DATA

    # every parameter without bounds varies around its value
    set_relative_bounds(parameters, BOUNDS_FRACTION)
    return parameters


#: the analyses of the script, with their groups and numbers of samples
SENSITIVITY = SensitivityRunner(
    model=MODEL,
    parameters=sensitivity_parameters,
    outputs=OUTPUTS,
    observables=OBSERVABLES,
    analyses={
        "local": LocalAnalysis(groups=SENSITIVITY_GROUPS[:1], delta=0.01),
        "sampling": SamplingAnalysis(groups=SENSITIVITY_GROUPS, n=1000),
        "fast": FastAnalysis(groups=SENSITIVITY_GROUPS[:1], n=1000),
        "sobol": SobolAnalysis(groups=SENSITIVITY_GROUPS[:1], n=4096),
    },
    default=("local",),
)


if __name__ == "__main__":
    SENSITIVITY.main()
