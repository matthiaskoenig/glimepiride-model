"""Sensitivity analysis of the glimepiride model.

The outputs are the pharmacokinetic parameters of glimepiride and its
metabolites M1 and M2 in plasma after a single oral dose of 4 mg glimepiride
(the non-compartmental analysis of `pkpdutils`) and the amount of M1 and M2
excreted into the urine. The parameters are a list (`PARAMETER_IDS`): the
covariates and the impairments of the individual, the fitted parameters, the
activity of CYP2C9, the literature values of the chemistry and the reference
physiology of the library, with bounds of +-15 % around their value (a
severity, 0 in the healthy individual, from 0 to 15 % of its scale). A model
of the library has hundreds of parameters, most of them initial assignments
of the covariates, which an analysis of all constant parameters would vary as
well. The values which initial assignments read (the covariates, `Kp_gli`,
`ftissue_gli` and the fractions unbound, to which the distribution of the
metabolites is tied) change before the simulation, as every scan of
sbmlsim does. The analyses are run with run_sensitivity, the local analysis by
default:

    run_sensitivity pkdb_models.models.glimepiride
    run_sensitivity pkdb_models.models.glimepiride local sampling

The analyses run on `sbmlsim.sensitivity.runner.SensitivityRunner`, which writes the
table of the parameters into `results/sensitivity` of the model and the tables and
figures of an analysis into `results/sensitivity/<analysis>`. An analysis does not vary
a parameter which one of its groups sets
(`sbmlsim.sensitivity.parameters.free_parameters`): `sampling`, over the groups, leaves
out `f_renal_function`, `CP_severity` and `LI__f_cyp2c9`. The environment variable
`SBMLSIM_SENSITIVITY_N` replaces the numbers of samples of the global analyses for a
quick run, see `sbmlsim.sensitivity.runner.sample_size`.

The model without glimepiride is stationary, so the simulation of a group
starts with the dose. The dose is followed for `END_HR` hours, long enough for
the slow terminal phase of glimepiride and its metabolites (half-lives of 30 to
50 hr beyond 24 hr, longer in severe cirrhosis).
"""

from collections.abc import Callable, Mapping

import numpy as np
from pkpdsim.sensitivity import NonzeroLocalAnalysis, library_parameters, pk_observables
from pkpdutils import NCAOptions
from sbmlsim import Q
from sbmlsim.sensitivity.parameters import SensitivityParameter
from sbmlsim.sensitivity.runner import (
    FastAnalysis,
    SamplingAnalysis,
    SensitivityGroup,
    SensitivityOutput,
    SensitivityRunner,
    SobolAnalysis,
)
from sbmlsim.simulation import Custom, Simulation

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
#: the outputs of the non-compartmental analysis by analyte, in plasma of the
#: arm vein after the oral dose of glimepiride
PK_OUTPUTS: dict[str, dict[str, str]] = {
    "gli": PK_OUTPUTS_GLI,
    "m1": PK_OUTPUTS_METABOLITE,
    "m2": PK_OUTPUTS_METABOLITE,
}


def at_end(time: np.ndarray, values: dict[str, np.ndarray]) -> float:
    """Get the value of a timecourse at its end, e.g. an amount excreted."""
    (x,) = values.values()
    return float(x[np.argmax(time)])


#: the amounts excreted at the end of the simulation: id -> function,
#: selection, unit
EXCRETION: dict[
    str, tuple[Callable[[np.ndarray, dict[str, np.ndarray]], float], str, str]
] = {
    "aurine_m1_m2": (at_end, "Aurine_gli_m1_m2", "mmole"),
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


#: the observables of a simulation, the outputs with their units; the ids of
#: the analyses (`pk_gli`, ...) are no species of the model
OBSERVABLES = [
    *(
        observable
        for sid, outputs in PK_OUTPUTS.items()
        for observable in pk_observables(
            sid,
            GlimepirideSimulationExperiment.plasma_id(sid),
            outputs,
            dose="PODOSE_gli",
            route="oral",
            options=NCAOptions(lloq=LLOQ),
            per_dose_mass=PK_PER_DOSE_MASS,
            mr="Mr_gli",
        )
    ),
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
                {"f_renal_function": GlimepirideSimulationExperiment.renal_map[name]}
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
                {"CP_severity": GlimepirideSimulationExperiment.cirrhosis_map[name]}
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


#: the parameters of the analyses: the covariates and the impairments of the
#: individual, the fitted parameters, the activity of CYP2C9, the literature
#: values of the chemistry (the fraction unbound of glimepiride, the Km of
#: CYP2C9) and the reference physiology of the library
PARAMETER_IDS: tuple[str, ...] = (
    "BW",
    "HEIGHT",
    "f_renal_function",
    "CP_severity",
    "HF_severity",
    "f_cardiac_function",
    *(fp.pid for fp in parameters_pk),
    "LI__f_cyp2c9",
    "fu_ref_gli",
    "LI__GLI2M1_Km",
    "HCT_ref",
    "CO_ref",
    "GFR_ref",
)

#: the source of the classes of the renal function (the stages of chronic
#: kidney disease by the GFR), in the form of the sources of the library
STEVENS2024 = (
    "Stevens PE, Ahmed SB, Carrero JJ, et al. (KDIGO CKD Work Group). KDIGO "
    "2024 Clinical Practice Guideline for the Evaluation and Management of "
    "Chronic Kidney Disease. Kidney Int 105(4S), S117-S314, 2024. "
    "doi:10.1016/j.kint.2023.10.018"
)

#: the factors of the organ functions and of the activity of a protein, 1 in
#: the healthy individual
SCALING_IDS: tuple[str, ...] = (
    "f_cardiac_function",
    "f_renal_function",
    "LI__f_cyp2c9",
)


def sensitivity_parameters() -> list[SensitivityParameter]:
    """Get the parameters of the analyses with their bounds and references.

    The parameters of `PARAMETER_IDS` (`pkpdsim.sensitivity.library_parameters`):
    the fitted parameters, the scaling factors (`SCALING_IDS`) and the
    severities with their bounds, the references of their notes and the
    guideline of the classes of the renal function, whose notes give no source.
    """
    return library_parameters(
        MODEL_PATH,
        PARAMETER_IDS,
        fit_ids=[fp.pid for fp in parameters_pk],
        scaling_ids=SCALING_IDS,
        references={"f_renal_function": STEVENS2024},
        relative=BOUNDS_FRACTION,
    )


#: the analyses of the model, with their groups and numbers of samples
SENSITIVITY = SensitivityRunner(
    project=MODEL,
    out=MODEL.results_dir / "sensitivity",
    parameters=sensitivity_parameters,
    outputs=OUTPUTS,
    observables=OBSERVABLES,
    analyses={
        "local": NonzeroLocalAnalysis(groups=SENSITIVITY_GROUPS[:1], delta=0.01),
        "sampling": SamplingAnalysis(groups=SENSITIVITY_GROUPS, n=1000),
        "fast": FastAnalysis(groups=SENSITIVITY_GROUPS[:1], n=1000),
        "sobol": SobolAnalysis(groups=SENSITIVITY_GROUPS[:1], n=4096),
    },
    default=("local",),
)
