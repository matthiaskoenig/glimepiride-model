"""Kidney model for glimepiride."""

import numpy as np
from sbmlutils.factory import (
    AssignmentRule,
    Compartment,
    FactoryResult,
    Model,
    Parameter,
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
    """Units of the kidney model."""

    l_per_ml = UnitDefinition("l_per_ml", "l/ml")
    ml_per_min = UnitDefinition("ml_per_min", "ml/min")


_m = Model(
    sid="glimepiride_kidney",
    name="Model for renal M1 and M2 excretion.",
    notes="""
    Model for renal M1 and M2 excretion.

    - Glimepiride is fully metabolized in the liver, and no unchanged drug is excreted [FDA label].
    - ~60 % of the total radioactivity is excreted in urine (M1: predominant), and ~40% is
      excreted in feces (M2: predominant) [FDA label].
    - The renal clearances of M1 and M2 are proportional to the glomerular filtration rate
      (GFR = f_renal_function * GFR_base), 0.57 and 0.73 times the creatinine clearance
      [Rosenkranz1996a].

    """
    + templates.terms_of_use,
    creators=templates.creators,
    units=U,
    model_units=templates.model_units,
    annotations=[
        *annotations.model,
        # tissue
        (BQB.OCCURS_IN, "fma/FMA:7203"),  # kidney
        (BQB.OCCURS_IN, "bto/BTO:0000671"),
        (BQB.OCCURS_IN, "ncit/C12415"),
        (BQB.HAS_PROPERTY, "ncit/C79372"),  # Pharmacokinetics: Excretion
    ],
)

_m.compartments = [
    Compartment(
        "Vext",
        value=1.5,
        unit=U.liter,
        name="plasma",
        constant=True,
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        annotations=annotations.compartments["plasma"],
        port=True,
    ),
    Compartment(
        "Vki",
        value=0.3,
        unit=U.liter,
        name="kidney",
        constant=True,
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        annotations=annotations.compartments["ki"],
        port=True,
    ),
    Compartment(
        "Vurine",
        1.0,
        name="urine",
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        unit=U.liter,
        port=True,
        annotations=annotations.compartments["urine"],
    ),
]

_m.species = [
    Species(
        "m1_ext",
        name="M1 (plasma)",
        initialConcentration=0.0,
        compartment="Vext",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m1"],
        port=True,
    ),
    Species(
        "m1_urine",
        name="M1 (urine)",
        initialConcentration=0.0,
        compartment="Vurine",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m1"],
        port=True,
    ),
    Species(
        "m2_ext",
        name="M2 (plasma)",
        initialConcentration=0.0,
        compartment="Vext",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
    Species(
        "m2_urine",
        name="M2 (urine)",
        initialConcentration=0.0,
        compartment="Vurine",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=True,
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
]


# glomerular filtration rate, creatinine clearance & kidney function
_m.parameters.extend(
    [
        Parameter(
            "f_renal_function",
            name="renal function",
            value=1.0,
            unit=U.dimensionless,
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            notes="""
            >1.0: increased kidney function
            1.0: normal kidney function (healthy control)
            <1.0: decreased kidney function

            Renal function relative to the healthy glomerular filtration rate
            GFR_base, which is 101 ml/min; a measured creatinine clearance of
            X ml/min is the renal function X/101.
            """,
        ),
        Parameter(
            "GFR_base",
            101,
            U.ml_per_min,
            name="glomerular filtration rate (healthy)",
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            notes="""
            The normal GFR of the classes of renal impairment
            (`pkpdsim.impairment.RENAL_FUNCTION_GFR`).
            """,
        ),
        Parameter(
            "GFR",
            np.nan,
            U.ml_per_min,
            constant=False,
            name="glomerular filtration rate",
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
        ),
        Parameter(
            "crcl",
            np.nan,
            U.ml_per_min,
            constant=False,
            name="creatinine clearance",
            sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            annotations=[
                (BQB.IS, "cmo/CMO:0000765"),
            ],
            notes="""
            The creatinine clearance, which the model takes as the GFR: the
            renal function of a study is its measured creatinine clearance
            over GFR_base.
            """,
        ),
        Parameter(
            "M1EX_f",
            # fitted: renal clearance of M1 43.8 ml/min after M1 IV
            # [Badian1996, FDA1995], 0.57 * CLcr [Rosenkranz1996a]
            **FITS.parameter("KI__M1EX_f", unit=U.dimensionless),
            name="renal clearance of M1 relative to the GFR",
            sboTerm=SBO.KINETIC_CONSTANT,
            notes="""
            The renal clearance of M1 is M1EX_f times the GFR (filtration of
            the unbound M1 and secretion).
            """,
        ),
        Parameter(
            "M2EX_f",
            # fitted: renal clearance of M2 41.8 ml/min [FDA1995], 0.73 *
            # CLcr [Rosenkranz1996a]
            **FITS.parameter("KI__M2EX_f", unit=U.dimensionless),
            name="renal clearance of M2 relative to the GFR",
            sboTerm=SBO.KINETIC_CONSTANT,
            notes="""
            The renal clearance of M2 is M2EX_f times the GFR (filtration of
            the unbound M2 and secretion).
            """,
        ),
    ]
)
_m.rules.extend(
    [
        AssignmentRule(
            "GFR",
            "f_renal_function * GFR_base",
            unit=U.ml_per_min,
            name="glomerular filtration rate",
        ),
        AssignmentRule(
            "crcl",
            "GFR",
            unit=U.ml_per_min,
            name="creatinine clearance",
        ),
    ]
)

_m.reactions = [
    Reaction(
        sid="M1EX",
        name="M1 excretion (M1EX)",
        equation="m1_ext -> m1_urine",
        compartment="Vki",
        sboTerm=SBO.TRANSPORT_REACTION,
        # [ml/min] * [l/ml] * [-] * [mmole/l]
        formula=("GFR * 0.001 l_per_ml * M1EX_f * m1_ext", U.mmole_per_min),
    ),
    Reaction(
        sid="M2EX",
        name="M2 excretion (M2EX)",
        equation="m2_ext -> m2_urine",
        compartment="Vki",
        sboTerm=SBO.TRANSPORT_REACTION,
        formula=("GFR * 0.001 l_per_ml * M2EX_f * m2_ext", U.mmole_per_min),
    ),
]

model_kidney = _m


if __name__ == "__main__":
    from sbmlode import OdeSystem

    from pkdb_models.models.glimepiride import MODEL_BASE_PATH

    results: FactoryResult = create_model(
        model=model_kidney,
        filepath=MODEL_BASE_PATH / f"{model_kidney.sid}.xml",
        sbml_level=3,
        sbml_version=2,
    )

    # ODE equations
    ode_system = OdeSystem.from_sbml(results.sbml_path)
    ode_system.write(results.sbml_path.parent / f"{results.sbml_path.stem}.md")
