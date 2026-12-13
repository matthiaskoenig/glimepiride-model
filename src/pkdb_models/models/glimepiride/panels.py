"""The interactive panels of the glimepiride model, the page of the glimepiride app.

The panels are the port of the glimepiride web app (glimepiride.de,
`glimepiride-app`, `src/app.py`, a marimo page with roadrunner in its server)
onto the panels of sbmlsim: its four plots are the four panels of one page, its
six controls are their knobs, which every panel declares and the page so shows
once above them, and its twelve example patients are the scenarios of the page.
They are declared as data, which the factory writes into the SBML of the male
build (`sbmlsim.panel_sbml.write_panels`, `models/factory.py`), the build the
app simulates; the female build carries no panels, since the app has none of
it. The module imports only `sbmlsim.panel`, no model and no simulator, so the
package imports it at once.

The panels are a declaration of this model and take their values from this
package wherever the app and the package differ: the curves are the ones of
the current model, so the quantities, the classes and the reference individual
are the ones its experiments and fits use. The page so differs from
glimepiride.de, deliberately:

- **The model.** The app simulates the model as it was before it moved onto the
  PBPK library of pkpdsim and was fitted again (its own copy,
  `glimepiride-app/model/glimepiride_body_flat.xml`); the panels simulate the
  male build of this package. At the same patient the peaks differ from the
  app's by up to -49 % (glimepiride) and +114 % (M2), both at CPT C, and
  cirrhosis and renal impairment now lower the peak of glimepiride, which the
  model of the app raised or left as it was.
- **The plasma is the one of an arm vein**, `Carm_gli`, `Carm_gli_m1` and
  `Carm_gli_m2` (in `mM`, drawn in `μM`), the plasma the studies sample and the
  fits and the experiments of the package compare with; the app draws the
  venous plasma of its model, `[Cve_gli]`, `[Cve_m1]` and `[Cve_m2]` (the peaks
  in the arm vein are about 1 % lower). The urine is `Aurine_gli_m1_m2`, the
  app's `Aurine_m1_m2` of the renamed ids.
- **The body weight starts at 73 kg**, the reference individual of the model
  (`BW`), and every example patient weighs it; the app starts at and gives
  every patient 75 kg.
- **The creatinine clearance is the renal function of the model**: the
  clearance over the healthy GFR of the patient, `GFR_base`, which scales with
  the body surface area and falls with cirrhosis, as the experiments convert a
  measured clearance (`PBPKSimulationExperiment.renal_function`); see
  `renal_function_formula`. The app divides by 110 ml/min whatever the body
  and the liver are and caps the renal function at 1. The model caps nothing:
  its renal function is valid up to the GFR at which the kidney filters its
  whole plasma flow, above 290 ml/min for every patient of the knobs, so a
  clearance above the healthy GFR is a kidney which filters more. A measured
  clearance is absolute: moving the cirrhosis with the clearance held moves
  the healthy GFR under it, so 125 ml/min at CPT C is 2.78 times the 45 ml/min
  of that class, and the example patients of a Child-Pugh class carry the
  healthy GFR of their class (125, 87.5 and 45 ml/min for A, B and C, where
  the app keeps 110 ml/min for all of them). The knob
  goes from 0 (anuria, which the model supports) to 150 ml/min, above the 125
  ml/min of the reference individual, where it starts; the app's slider goes
  from 1 to 110 ml/min.
- **The classes of renal impairment are the ones of the model**, the GFR of the
  classes of `pkpdsim.impairment.RENAL_FUNCTION_GFR` which `renal_map` of the
  experiments scales (normal 101, mild 50, moderate 35, severe 20 and end
  stage 10.5 ml/min), each labelled with its class and its clearance, and the
  reference individual; the app's classes are 110 ml/min times 1, 0.69, 0.32
  and 0.19 (75.9, 35.2 and 20.9 ml/min, its renal patients), and it has no end
  stage. Its renal patients are at the mild, moderate and severe class of the
  model.
- **CYP2C9*2 has 68 % of the activity of *1**, `cyp2c9_allele_activity` of the
  experiments [Dai2014, Yang2018]; the app gives it 63 %. *3 has 23 % in both.
  The activity of CYP2C9 is the mean of the activities of the two alleles,
  `(a1 + a2) / 2 / 100`, as in the app and as `cyp2c9_activity` of the
  experiments computes a genotype.
- **Cirrhosis is the Child-Pugh severity of the model**, `CP_severity` (0
  healthy, 1, 2 and 3 the classes A, B and C, linear in between), which sets
  the shunt, the functional liver, the flows, the GFR, the proteins of the
  plasma and the CYP2C9 of the liver together; the app's model had one degree,
  `f_cirrhosis` (the shunt and the loss of liver tissue, 0 to 0.95). The
  degrees the app gives the classes are the shunts of the model at the classes
  (`fcp_shunt` at 1, 2 and 3), so the stops are the classes of the app and its
  patients of a class are at its severity; a degree of the app between two
  classes or above the class C has no severity of its own.
- **The labels are the ones of the panels of the other models**: the controls
  in lower case (`dose`, `body weight`), the titles in sentence case
  (`Glimepiride plasma`), the value axes `plasma conc.` and
  `urinary amount` and the time axis the renderer names with its unit, where
  the app writes `Glimepiride dose`, `Bodyweight`, `Glimepiride Plasma` and
  `Time [hr]`.
- **The resolution and the integrator.** The panels serve 500 times of the 50
  hr, every 6 minutes, where the app takes 2500 steps (`MAX_POINTS` bounds a
  panel at 2000), and integrate with the tolerances of the project, where the
  app runs roadrunner's defaults; the curves agree with the app's simulation
  of the same model to 1.5e-5 of the peak.
- **What the app shows besides its plots** is no panel: the table of the
  pharmacokinetic parameters of the three curves (Cmax, tmax, AUC and
  half-life) is a component of its own, and the figure of the model, the
  reference and the disclaimer are content of the page which hosts the panels.
- **Every curve carries the band of the fit**, which the app has not: the ten
  parameters the fit of the model estimated carry their distributions in the
  SBML (`sbmlsim.simulation.sampling.model_distributions`), and the panels
  declare a sample of them (`PanelUncertainty`), so a reader sees the 90 %
  band of the draws around every curve and may ask for more draws of it. It is
  the uncertainty of the fit and no variability of a population: the knobs of
  the patient stay where the reader put them, every draw is the same patient
  with the parameters of one draw of the fit.
- **The panels of the page are small** (`AppPage.size`), the four plots of a
  patient and the table and the figures of its parameters on one page, and
  their subtitles name the site of the sample alone: the dose, the patient and
  the substance are the knobs, the scenario and the title of every panel, and
  a page which repeats them in four subtitles says nothing four times.

What stays the app's: the four plots and their fixed axes (the plasma of
glimepiride to 1 μM, of M1 and M2 to 0.2 μM, each over the first 25 hr, the
urine to 10 μmol over the 50 hr, `Panel.y_min`, `y_max`, `x_max`), the 50 hr of
a single oral dose, the controls, their order and the range of the dose, the
body weight and the alleles, the labels of the classes of cirrhosis and the
alleles, and the twelve patients with their names. The app draws no study
data, so the panels draw none either.
"""

from pathlib import Path

from pkpdsim.webapp import body_figure
from sbmlsim.panel import (
    AppPage,
    Choice,
    Knob,
    Panel,
    PanelCurve,
    PanelSimulation,
    PanelUncertainty,
    Scenario,
)

#: the ids of the panels, the four plots of the app in its order
GLIMEPIRIDE = "glimepiride"
M1 = "m1"
M2 = "m2"
URINE = "urine"

#: the variant of the project the app simulates, the male build
VARIANT = "male"

#: the end of the simulation in the time unit of the model, minutes: the 50 hr
#: of the app (`r.simulate(start=0, end=60*50, steps=2500)`)
END = 50 * 60.0
#: the output steps of the simulation, one every 6 minutes, every fifth time of
#: the 2500 steps of the app; the 2500 steps of the app are above the 2000 of
#: `sbmlsim.panel.MAX_POINTS`, and a time every 6 minutes draws the peak of
#: glimepiride at 2 to 3 hr as the app does
POINTS = 500
#: the end of the time axis of the plasma panels, the 25 hr of the app
#: (`range_x=[0, 25]`); the urine panel shows the 50 hr
PLASMA_X_MAX = 25.0

#: the no-break space which joins a number and its unit in a label, so that a
#: line never breaks between them
NBSP = "\u00a0"

#: the activity of the CYP2C9 alleles in percent, `cyp2c9_allele_activity` of
#: the experiments: *1 the reference, *2 68 % [Dai2014, Yang2018], *3 23 %
#: [Dai2014, Maekawa2009, Suzuki2006, Yang2018]
ALLELES = {"*1": 100.0, "*2": 68.0, "*3": 23.0}

#: the Child-Pugh severity of the classes of cirrhosis, with the labels of the
#: app, whose degrees (`cirrhosis_map`, 0.399, 0.698 and 0.813) are the shunts
#: of the model at them; `cirrhosis_map` of the experiments
CIRRHOSIS = {
    "Healthy": 0.0,
    "Mild (CPT A)": 1.0,
    "Moderate (CPT B)": 2.0,
    "Severe (CPT C)": 3.0,
}

#: the body weight of the reference individual of the model [kg], `BW`
REFERENCE_BW = 73.0
#: the height of the reference individual of the model [cm], `HEIGHT`, which no
#: knob sets
REFERENCE_HEIGHT = 176.0
#: the healthy GFR of the reference individual [ml/min], `GFR_ref`
REFERENCE_GFR = 125.0
#: the body surface area of the reference individual [m2], the denominator of
#: `GFR_base` of the model as its SBML writes it
REFERENCE_BSA = "1.88918819606715"

#: the creatinine clearance of the classes of renal impairment [ml/min], the
#: GFR of the classes of `pkpdsim.impairment.RENAL_FUNCTION_GFR` (relative to
#: the normal 101 ml/min), which `renal_map` of the experiments scales by the
#: healthy GFR of the model, and the reference individual, where the knob starts
RENAL = {
    "reference": REFERENCE_GFR,
    "normal": 101.0,
    "mild": 50.0,
    "moderate": 35.0,
    "severe": 20.0,
    "end stage": 10.5,
}


def gfr_text(gfr: float) -> str:
    """Get the text of a clearance in ml/min: whole, but below 15 to a tenth."""
    return f"{gfr:.0f}" if gfr >= 15.0 else f"{gfr:.1f}"


def renal_function_formula() -> str:
    """Get the formula of the renal function of a creatinine clearance.

    The renal function of the model, `f_renal_function`, is the GFR relative to
    the healthy GFR of the individual, `GFR = GFR_base * f_renal_function`, and

        GFR_base = GFR_ref * BSA / 1.88918819606715 m2 * fage_GFR * fcp_gfr * fhf_kidney_flow
        BSA = 0.007184 m2 * BW^0.425 * HEIGHT^0.725

    (Du Bois), with the factor of cirrhosis `fcp_gfr`, linear between the
    classes of the Child-Pugh severity (1 up to the class A, 0.7 at B and 0.36
    at C and above). The age (`fage_GFR`) and the heart failure
    (`fhf_kidney_flow`) are 1, since no knob sets them, and the height is the
    one of the reference individual. The renal function of a measured clearance
    is the clearance over this healthy GFR of the individual
    (`PBPKSimulationExperiment.renal_function(clearance, bw=, cp_severity=)`),
    which the formula writes over the knobs `crcl`, `bw` and `cirrhosis` with
    the numbers of the SBML, without a cap: the model refuses a renal function
    beyond the plasma flow of the kidney, which no state of the knobs reaches.

    Returns:
        The formula of `f_renal_function`, a formula of the math of PEtab.
    """
    bsa = f"0.007184 * bw^0.425 * {REFERENCE_HEIGHT:g}^0.725"
    fcp_gfr = (
        "piecewise(1, cirrhosis < 1, 1 - 0.3 * (cirrhosis - 1), cirrhosis < 2, "
        "0.7 - 0.34 * (cirrhosis - 2), cirrhosis < 3, 0.36)"
    )
    return f"crcl / ({REFERENCE_GFR:g} * {bsa} / {REFERENCE_BSA} * {fcp_gfr})"


#: the oral dose of glimepiride, the slider of the app from 0 to 8 mg; its grid
#: is the whole milligrams the slider of the app stops at
DOSE = Knob(
    id="dose",
    label="dose",
    icon="pill",
    target="PODOSE_gli",
    unit="mg",
    kind="range",
    min=0.0,
    max=8.0,
    steps=9,
    default=4.0,
)

#: the body weight, the slider of the app from 40 to 170 kg, starting at the
#: reference individual of the model; its grid is every 5 kg
BODYWEIGHT = Knob(
    id="bw",
    label="body weight",
    icon="body-weight",
    target="BW",
    unit="kg",
    kind="range",
    min=40.0,
    max=170.0,
    steps=27,
    default=REFERENCE_BW,
)

#: the creatinine clearance, from anuria to above the healthy GFR of the
#: reference individual, with the classes of renal impairment of the model as
#: its stops, each labelled with its class and its clearance; a knob without a
#: target, the input of the renal function. Its grid is every 5 ml/min, the
#: reference and the mild, moderate and severe classes on it, the normal 101
#: and the end stage 10.5 ml/min between two of its points
CRCL = Knob(
    id="crcl",
    label="creatinine clearance",
    icon="kidney",
    unit="ml/min",
    kind="range",
    min=0.0,
    max=150.0,
    steps=31,
    choices=tuple(
        Choice(label=f"{label}, {gfr_text(value)}{NBSP}ml/min", value=value)
        for label, value in RENAL.items()
    ),
    default=REFERENCE_GFR,
)

#: the cirrhosis, the Child-Pugh severity of the model from healthy to the class
#: C, with the select of the classes of the app; its grid is every half class
CIRRHOSIS_KNOB = Knob(
    id="cirrhosis",
    label="cirrhosis (Child-Pugh class)",
    icon="liver",
    target="CP_severity",
    unit="dimensionless",
    kind="range",
    min=0.0,
    max=3.0,
    steps=7,
    choices=tuple(
        Choice(label=label, value=value) for label, value in CIRRHOSIS.items()
    ),
    default=0.0,
)


def allele(number: int) -> Knob:
    """Get the knob of the activity of a CYP2C9 allele.

    Args:
        number: the number of the allele, 1 or 2.

    Returns:
        The knob, the slider of the app from 0 to 100 % with the select of the
        alleles `*1`, `*2` and `*3`; a knob without a target, an input of the
        activity of CYP2C9.
    """
    return Knob(
        id=f"allele{number}",
        label=f"CYP2C9 allele {number} activity",
        icon="gene",
        unit="%",
        kind="range",
        min=0.0,
        max=100.0,
        steps=11,
        choices=tuple(
            Choice(label=label, value=value) for label, value in ALLELES.items()
        ),
        default=ALLELES["*1"],
    )


#: the knobs of every panel, the controls of the app in its order
KNOBS = (DOSE, BODYWEIGHT, CRCL, CIRRHOSIS_KNOB, allele(1), allele(2))

#: the band of every curve: the draws of the ten parameters the fit of the
#: model estimated, 16 of them by default and 64 at most, which a reader of the
#: page moves. A draw is one run of the model, so the page runs 16 or 64 times
#: the work of its curves and shows the band of a patient it just moved within
#: a second; the sample is the same on every machine (`seed`).
UNCERTAINTY = PanelUncertainty(draws=16, max_draws=64, level=0.9, seed=0)

#: the simulation of every panel: the male build for the 50 hr of the app, the
#: time delivered in hours, the renal function of the creatinine clearance and
#: the activity of CYP2C9 of the alleles derived from the knobs, with the band
#: of the fit around every curve
SIMULATION = PanelSimulation(
    variant=VARIANT,
    end=END,
    points=POINTS,
    x_unit="hr",
    derived={
        "f_renal_function": renal_function_formula(),
        "LI__f_cyp2c9": "(allele1 + allele2) / 2 / 100",
    },
    uncertainty=UNCERTAINTY,
)

#: the subtitle of the plasma panels, the site of the sample; the dose, the
#: patient and the substance are the knobs, the scenario and the title
SUBTITLE = "arm vein"


def plasma_panel(
    panel_id: str, title: str, curve: str, label: str, y_max: float
) -> Panel:
    """Get a panel of a concentration in the plasma of an arm vein.

    Args:
        panel_id: the id of the panel.
        title: the title of the panel: the axis label of the plot of the app,
            in the sentence case of the other models.
        curve: the selection of the concentration, a parameter in `mM`.
        label: the label of the curve, the substance.
        y_max: the end of the value axis [μM], the one of the app.

    Returns:
        The panel, over the 25 hr of the app.
    """
    return Panel(
        id=panel_id,
        title=title,
        subtitle=SUBTITLE,
        y_label="plasma conc.",
        y_min=0.0,
        y_max=y_max,
        x_max=PLASMA_X_MAX,
        knobs=KNOBS,
        curves=(PanelCurve(id=curve, label=label, unit="μM"),),
        simulation=SIMULATION,
    )


#: the panels of the male build by their ids, the plots of the app in its order
PANELS: dict[str, Panel] = {
    panel.id: panel
    for panel in (
        plasma_panel(GLIMEPIRIDE, "Glimepiride plasma", "Carm_gli", "glimepiride", 1.0),
        plasma_panel(M1, "M1 plasma", "Carm_gli_m1", "M1", 0.2),
        plasma_panel(M2, "M2 plasma", "Carm_gli_m2", "M2", 0.2),
        Panel(
            id=URINE,
            title="M1 + M2 urine",
            subtitle="cumulative",
            y_label="urinary amount",
            y_min=0.0,
            y_max=10.0,
            knobs=KNOBS,
            curves=(PanelCurve(id="Aurine_gli_m1_m2", label="M1 + M2", unit="μmol"),),
            simulation=SIMULATION,
        ),
    )
}

#: the committed outputs of the factory, which hold the drawing of the body,
#: the readouts of its keys and the flat build the app simulates
FIGURE_DIR = Path(__file__).parent / "models" / "output" / "models"

#: the panels of the body figure of the model, one per place of the drawing
#: which the build carries, with the controls of the app and short labels
#: (`pkpdsim.webapp.body_figure`); `FIGURE` is the drawing itself and
#: `FIGURE_DROPPED` the ids of the sidecar which the build has not, none: the
#: factory writes the sidecar with the readouts of the builds only, so a place
#: of the drawing which this model has not (the large intestine, which the gut
#: `GU` replaces) reads nothing, and the faeces place reports its amounts, not
#: the faecal rates, which the build does not request
FIGURE_PANELS, FIGURE, FIGURE_DROPPED = body_figure(
    FIGURE_DIR / "glimepiride_body_body.svg",
    FIGURE_DIR / "glimepiride_body_flat.xml",
    simulation=SIMULATION,
    title="Glimepiride PBPK model",
    credit="pkpdsim, the whole-body model of the release",
    substances={"hydroxy-glimepiride (M1)": "M1", "carboxy-glimepiride (M2)": "M2"},
    knobs=KNOBS,
)

#: the plots of the app and the panels of its figure
PANELS_WITH_FIGURE: dict[str, Panel] = {**PANELS, **FIGURE_PANELS}

#: the panels of every build which carries them, by the variant of the project:
#: the male build, the one the app simulates
BUILD_PANELS: dict[str, dict[str, Panel]] = {VARIANT: PANELS_WITH_FIGURE}


def patient(
    scenario_id: str,
    label: str,
    *,
    crcl: float = REFERENCE_GFR,
    cirrhosis: float = 0.0,
    allele1: float = ALLELES["*1"],
    allele2: float = ALLELES["*1"],
) -> Scenario:
    """Get an example patient of the app, 4 mg to the reference body weight.

    Every patient of the app takes 4 mg; the body weight is the one of the
    reference individual of the model.

    Args:
        scenario_id: the id of the scenario.
        label: the name of the patient in the app.
        crcl: the creatinine clearance [ml/min], the healthy GFR of the
            reference individual without.
        cirrhosis: the Child-Pugh severity.
        allele1: the activity of the first CYP2C9 allele [%].
        allele2: the activity of the second CYP2C9 allele [%].

    Returns:
        The scenario, which sets every knob of the page, as the app sets every
        control when a patient is loaded.
    """
    return Scenario(
        id=scenario_id,
        label=label,
        values={
            "dose": 4.0,
            "bw": REFERENCE_BW,
            "crcl": crcl,
            "cirrhosis": cirrhosis,
            "allele1": allele1,
            "allele2": allele2,
        },
    )


def genotype(first: str, second: str) -> Scenario:
    """Get the example patient of a CYP2C9 genotype, e.g. `*1/*2`."""
    return patient(
        f"cyp2c9_{first[1:]}_{second[1:]}",
        f"CYP2C9 {first}/{second}",
        allele1=ALLELES[first],
        allele2=ALLELES[second],
    )


#: the creatinine clearance of the patients of the classes of cirrhosis
#: [ml/min]: the healthy GFR of the reference individual at the class, so their
#: renal function is the healthy one, 1, as in the app; cirrhosis lowers the
#: GFR of the model (`fcp_gfr`, 0.7 at the class B and 0.36 at C)
CIRRHOSIS_CRCL = {"cpt_a": 125.0, "cpt_b": 87.5, "cpt_c": 45.0}

#: the example patients of the app, in its order and with its names
PATIENTS = (
    *(
        patient(
            scenario_id,
            label,
            crcl=CIRRHOSIS_CRCL[scenario_id],
            cirrhosis=CIRRHOSIS[severity],
        )
        for scenario_id, label, severity in (
            ("cpt_a", "CPT A", "Mild (CPT A)"),
            ("cpt_b", "CPT B", "Moderate (CPT B)"),
            ("cpt_c", "CPT C", "Severe (CPT C)"),
        )
    ),
    # the renal patients of the app at the classes of the model
    patient("renal_mild", "Mild Renal Impairment", crcl=RENAL["mild"]),
    patient("renal_moderate", "Moderate Renal Impairment", crcl=RENAL["moderate"]),
    patient("renal_severe", "Severe Renal Impairment", crcl=RENAL["severe"]),
    genotype("*1", "*1"),
    genotype("*1", "*2"),
    genotype("*1", "*3"),
    genotype("*2", "*2"),
    genotype("*2", "*3"),
    genotype("*3", "*3"),
)

#: the page of the app: the four plots of a patient and its example patients
PAGES: tuple[AppPage, ...] = (
    AppPage(
        id="patient",
        title="Patient",
        panels=(GLIMEPIRIDE, M1, M2, URINE, *FIGURE_PANELS),
        shown=(GLIMEPIRIDE, M1, M2, URINE),
        figure=True,
        scenarios=PATIENTS,
        size="small",
    ),
)
