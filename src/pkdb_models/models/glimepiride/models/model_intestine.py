"""Glimepiride intestine model."""

from sbmlutils.factory import (
    AssignmentRule,
    Compartment,
    FactoryResult,
    Model,
    Parameter,
    RateRule,
    Reaction,
    Species,
    UnitDefinition,
    create_model,
)
from sbmlutils.metadata import (
    BQB,
    SBO,
)

from pkdb_models.models.glimepiride.models import annotations, templates
from pkdb_models.models.glimepiride.models.fits import FITS


class U(templates.U):
    """Units of the intestine model."""

    per_hr = UnitDefinition("per_hr", "1/hr")
    mg_per_min = UnitDefinition("mg_per_min", "mg/min")


_m = Model(
    "glimepiride_intestine",
    name="Model for glimepiride absorption in the small intestine",
    notes="""
    # Model for glimepiride absorption
    - dissolution of the tablet and absorption of glimepiride, nearly complete (`F_gli_abs`, bioavailability
      ~100 % [Badian1994]); the unabsorbed glimepiride is excreted in feces (1-2 % of the dose [FDA1995])
    - fecal excretion of the metabolites M1 and M2, which reach the lumen with the bile (liver model)
    """
    + templates.terms_of_use,
    creators=templates.creators,
    units=U,
    model_units=templates.model_units,
    annotations=[
        *annotations.model,
        # tissue
        (BQB.OCCURS_IN, "bto/BTO:0000545"),  # gut
        (BQB.OCCURS_IN, "ncit/C12736"),  # intestine
        (BQB.OCCURS_IN, "fma/FMA:7199"),  # intestine
        (BQB.OCCURS_IN, "bto/BTO:0000648"),  # intestine
        (BQB.HAS_PROPERTY, "ncit/C79369"),  # Pharmacokinetics: Absorption
        (BQB.HAS_PROPERTY, "ncit/C79372"),  # Pharmacokinetics: Excretion
    ],
)

_m.compartments = [
    Compartment(
        "Vext",
        1.0,
        name="plasma",
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        unit=U.liter,
        port=True,
        annotations=annotations.compartments["plasma"],
    ),
    Compartment(
        "Vlumen",
        value=1.0,
        name="intestinal lumen (inner part of intestine)",
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        unit=U.liter,
        constant=False,
        port=True,
        annotations=annotations.compartments["gu_lumen"],
    ),
    Compartment(
        "Vfeces",
        metaId="meta_Vfeces",
        value=1.0,
        unit=U.liter,
        constant=True,
        name="feces",
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        port=True,
        annotations=annotations.compartments["feces"],
    ),
    Compartment(
        "Vstomach",
        metaId="meta_Vstomach",
        value=1,
        unit=U.liter,
        constant=True,
        name="stomach",
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        port=True,
        annotations=annotations.compartments["stomach"],
    ),
]

_m.species = [
    Species(
        "gli_stomach",
        metaId="meta_gli_stomach",
        initialConcentration=0.0,
        compartment="Vstomach",
        substanceUnit=U.mmole,
        name="glimepiride (stomach)",
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        boundaryCondition=True,
    ),
    Species(
        "gli_lumen",
        initialConcentration=0.0,
        name="glimepiride (intestines)",
        compartment="Vlumen",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        port=True,
    ),
    Species(
        "gli_ext",
        initialConcentration=0.0,
        name="glimepiride (plasma)",
        compartment="Vext",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        port=True,
    ),
    Species(
        "m1_lumen",
        initialConcentration=0.0,
        name="M1 (intestines)",
        compartment="Vlumen",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m1"],
        port=True,
    ),
    Species(
        "m2_lumen",
        initialConcentration=0.0,
        name="M2 (intestines)",
        compartment="Vlumen",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
    Species(
        "gli_feces",
        initialConcentration=0.0,
        name="glimepiride (feces)",
        compartment="Vfeces",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        port=True,
    ),
    Species(
        "m1_feces",
        initialConcentration=0.0,
        name="M1 (feces)",
        compartment="Vfeces",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m1"],
        port=True,
    ),
    Species(
        "m2_feces",
        initialConcentration=0.0,
        name="M2 (feces)",
        compartment="Vfeces",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
]

_m.parameters = [
    Parameter(
        "F_gli_abs",
        # unchanged glimepiride in feces 1-2 % of the dose after 14C-glimepiride
        # [FDA1995]; absolute bioavailability 1.07 (AUC), 0.97 (urine) [Badian1994]
        0.985,
        U.dimensionless,
        constant=True,
        sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
        name="fraction absorbed glimepiride",
        notes="""
        Fraction absorbed: `F_gli_abs` of the glimepiride in the intestinal lumen is absorbed,
        `(1 - F_gli_abs)` is excreted in feces. Not fitted.
        """,
    ),
    Parameter(
        "GLIABS_k",
        # fitted: tmax 2-3 hr of 1-8 mg tablets [Badian1994, Malerczyk1994,
        # Helmy2013] with the fixed dissolution `Ka_dis_gli`
        **FITS.parameter("GU__GLIABS_k", unit=U.per_min),
        name="rate of glimepiride absorption",
        sboTerm=SBO.KINETIC_CONSTANT,
    ),
    Parameter(
        "MEXC_k",
        0.0007,
        unit=U.per_min,
        name="rate of the fecal excretion of M1 and M2",
        sboTerm=SBO.KINETIC_CONSTANT,
        notes="""
        Transit of the metabolites from the intestinal lumen into the feces, a half-life of about
        16 hr, so that 95 % of the fecal excretion is reached by 72 hr (32.8 of 34.5 % of the dose
        in 168 hr [FDA1995]). Assumption: same rate for M1 and M2. Not fitted.
        """,
    ),
]

_m.rules.append(
    AssignmentRule(
        "absorption",
        value="GLIABS_k * Vlumen * gli_lumen",
        unit=U.mmole_per_min,
        name="absorption glimepiride",
    ),
)

_m.reactions = [
    Reaction(
        "GLIABS",
        name="absorption glimepiride",
        equation="gli_lumen -> gli_ext",
        sboTerm=SBO.TRANSPORT_REACTION,
        compartment="Vlumen",
        formula=("F_gli_abs * absorption", U.mmole_per_min),
    ),
    Reaction(
        sid="GLIEXC",
        name="excretion glimepiride (feces)",
        compartment="Vlumen",
        equation="gli_lumen -> gli_feces",
        sboTerm=SBO.TRANSPORT_REACTION,
        formula=("(1 dimensionless - F_gli_abs) * absorption", U.mmole_per_min),
    ),
    Reaction(
        sid="M1EXC",
        name="excretion M1 (feces)",
        compartment="Vlumen",
        equation="m1_lumen -> m1_feces",
        sboTerm=SBO.TRANSPORT_REACTION,
        formula=("MEXC_k * Vlumen * m1_lumen", U.mmole_per_min),
    ),
    Reaction(
        sid="M2EXC",
        name="excretion M2 (feces)",
        compartment="Vlumen",
        equation="m2_lumen -> m2_feces",
        sboTerm=SBO.TRANSPORT_REACTION,
        formula=("MEXC_k * Vlumen * m2_lumen", U.mmole_per_min),
    ),
]


_m.parameters.extend(
    [
        Parameter(
            "PODOSE_gli",
            0,
            unit=U.mg,
            constant=False,
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            name="oral dose glimepiride [mg]",
            port=True,
        ),
        Parameter(
            "Ka_dis_gli",
            2.0,
            unit=U.per_hr,
            constant=True,
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            name="Ka_dis [1/hr] dissolution glimepiride",
            port=True,
        ),
        Parameter(
            "Mr_gli",
            490.616,
            unit=U.g_per_mole,
            constant=True,
            name="Molecular weight glimepiride [g/mole]",
            sboTerm=SBO.MOLECULAR_MASS,
            port=True,
        ),
    ]
)

# -------------------------------------------------------------------------------------------------
# Dissolution of tablet/dose in stomach
# -------------------------------------------------------------------------------------------------
_m.reactions.extend(
    [
        # fraction dose available for absorption from stomach
        Reaction(
            sid="dissolution_gli",
            name="dissolution glimepiride",
            formula=("Ka_dis_gli/60 min_per_hr * PODOSE_gli/Mr_gli", U.mmole_per_min),
            equation="gli_stomach -> gli_lumen",
            compartment="Vlumen",
            sboTerm=SBO.BIOCHEMICAL_REACTION,
            notes="""Swallowing, dissolution of tablet, and transport into intestine.
            Overall process describing the rates of this processes.
            """,
        ),
    ]
)
_m.rate_rules.append(
    RateRule(
        "PODOSE_gli",
        "-dissolution_gli * Mr_gli",
        unit=U.mg_per_min,
        name="rate of dose dissolution",
    ),
)
model_intestine = _m


if __name__ == "__main__":
    from sbmlode import OdeSystem

    from pkdb_models.models.glimepiride import MODEL_BASE_PATH

    results: FactoryResult = create_model(
        model=model_intestine,
        filepath=MODEL_BASE_PATH / f"{model_intestine.sid}.xml",
        sbml_level=3,
        sbml_version=2,
    )

    # ODE equations
    ode_system = OdeSystem.from_sbml(results.sbml_path)
    ode_system.write(results.sbml_path.parent / f"{results.sbml_path.stem}.md")
