"""Liver model for glimepiride."""

from sbmlutils.factory import (
    Compartment,
    FactoryResult,
    Model,
    Parameter,
    Reaction,
    Species,
    create_model,
)
from sbmlutils.metadata import (
    BQB,
    SBO,
)

from pkdb_models.models.glimepiride.models import annotations, templates
from pkdb_models.models.glimepiride.models.fits import FITS


class U(templates.U):
    """Units of the liver model."""


_m = Model(
    sid="glimepiride_liver",
    name="Model for hepatic glimepiride metabolism.",
    notes="""
    Model for hepatic glimepiride metabolism.
    Glimepiride is completely biotransformed by hepatic oxidative metabolism. The CYP2C9 enzyme transforms glimepiride
    to the cyclohexylhydroxymethyl derivative (M1), which is further metabolized to form the carboxy derivative (M2)
    by cytosolic enzymes. [FDA label]

    - CYP2C9 acts on the unbound glimepiride (`fu_gli`, >99.5 % bound to plasma proteins), with the in vitro Km of
      the unbound drug, so that the metabolism is linear at clinical doses.
    - M1 and M2 are exported into the plasma and excreted into the bile (`M1BIL`, `M2BIL`), from where they reach
      the lumen of the intestine and the feces (M2 > M1 in feces [FDA1995]).
    """
    + templates.terms_of_use,
    creators=templates.creators,
    units=U,
    model_units=templates.model_units,
    annotations=[
        *annotations.model,
        # tissue
        (BQB.OCCURS_IN, "fma/FMA:7197"),
        (BQB.OCCURS_IN, "bto/BTO:0000759"),
        (BQB.OCCURS_IN, "ncit/C12392"),
        (BQB.HAS_PROPERTY, "ncit/C79371"),  # Pharmacokinetics: Metabolism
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
        "Vli",
        value=1.5,
        unit=U.liter,
        name="liver",
        constant=True,
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        annotations=annotations.compartments["li"],
        port=True,
    ),
    Compartment(
        "Vlumen",
        value=1.0,
        unit=U.liter,
        name="intestinal lumen (inner part of intestine)",
        constant=False,
        sboTerm=SBO.PHYSICAL_COMPARTMENT,
        annotations=annotations.compartments["gu_lumen"],
        port=True,
    ),
]

_m.species = [
    Species(
        "gli_ext",
        name="glimepiride (plasma)",
        initialConcentration=0.0,
        compartment="Vext",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        port=True,
    ),
    Species(
        "gli",
        name="glimepiride (liver)",
        initialConcentration=0.0,
        compartment="Vli",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["gli"],
        port=True,
    ),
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
        "m1",
        name="M1 (liver)",
        initialConcentration=0.0,
        compartment="Vli",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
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
        "m2",
        name="M2 (liver)",
        initialConcentration=0.0,
        compartment="Vli",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
    Species(
        "m1_lumen",
        name="M1 (intestinal lumen)",
        initialConcentration=0.0,
        compartment="Vlumen",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m1"],
        port=True,
    ),
    Species(
        "m2_lumen",
        name="M2 (intestinal lumen)",
        initialConcentration=0.0,
        compartment="Vlumen",
        substanceUnit=U.mmole,
        hasOnlySubstanceUnits=False,  # this is a concentration
        sboTerm=SBO.SIMPLE_CHEMICAL,
        annotations=annotations.species["m2"],
        port=True,
    ),
]


_m.reactions = [
    Reaction(
        sid="GLIIM",
        name="glimepiride import",
        equation="gli_ext <-> gli",
        compartment="Vext",
        sboTerm=SBO.TRANSPORT_REACTION,
        pars=[
            Parameter(
                "GLIIM_k",
                100,
                U.per_min,
                name="rate glimepiride import",
                sboTerm=SBO.KINETIC_CONSTANT,
                notes="""
                Fast exchange (not fitted): the liver is in equilibrium with
                its plasma, the uptake does not limit the metabolism.
                """,
            ),
        ],
        formula=("GLIIM_k * Vli * (gli_ext - gli)"),
    ),
    Reaction(
        sid="GLI2M1",
        name="glimepiride → M1 (CYP2C9)",
        equation="gli -> m1",
        compartment="Vli",
        sboTerm=SBO.BIOCHEMICAL_REACTION,
        pars=[
            Parameter(
                "GLI2M1_Vmax",
                # fitted: the clearance of an IV dose is f_cyp2c9 *
                # GLI2M1_Vmax * Vli * fu_gli / GLI2M1_Km_gli in the linear range
                **FITS.parameter("LI__GLI2M1_Vmax", unit=U.mmole_per_min_l),
                name="rate glimepiride conversion",
                sboTerm=SBO.MAXIMAL_VELOCITY,
            ),
            Parameter(
                "fu_gli",
                0.005,
                U.dimensionless,
                name="fraction unbound glimepiride",
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                notes="""
                Glimepiride is >99.5 % bound to plasma proteins (albumin) [FDA label]. CYP2C9 metabolizes the
                unbound glimepiride, the Km of the enzyme is the one of the unbound drug in vitro. Not fitted:
                it is not identifiable against GLI2M1_Vmax at clinical doses.
                """,
            ),
            Parameter(
                "GLI2M1_Km_gli",
                0.00225,
                U.mM,
                name="Km gli",
                sboTerm=SBO.MICHAELIS_CONSTANT,
                notes="""
                0.18 +- 0.03 µM [Maekawa2009]
                2.25 +- 0.80 µM [Zhang2023]
                4.1 +- 0.4 µM [Suzuki2006]
                """,
            ),
            Parameter(
                "f_cyp2c9",
                1,
                U.dimensionless,
                name="scaling factor CYP2C9 activity",
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
                notes="""Scaling factor to vary CYP2C9 activity.
                1.0: unchanged activity; < 1.0 decreased activity; >1.0 increased activity.
                """,
            ),
        ],
        formula=(
            "f_cyp2c9 * GLI2M1_Vmax * Vli * fu_gli * gli/(fu_gli * gli + GLI2M1_Km_gli)"
        ),
        annotations=[
            (BQB.IS, "uniprot/P11712"),
            (BQB.IS, "ec-code/1.14.14.1"),
        ],
    ),
    Reaction(
        sid="M1EX",
        name="M1 export",
        equation="m1 <-> m1_ext",
        compartment="Vli",
        sboTerm=SBO.TRANSPORT_REACTION,
        pars=[
            Parameter(
                "M1EX_k",
                # fitted: the fraction of the M1 formed in the liver which
                # reaches the plasma [Badian1994, Badian1996, Shukla2004]
                **FITS.parameter("LI__M1EX_k", unit=U.per_min),
                name="rate M1 export",
                sboTerm=SBO.KINETIC_CONSTANT,
            ),
        ],
        formula=("M1EX_k * Vli * (m1 - m1_ext)"),
    ),
    Reaction(
        sid="M12M2",
        name="M1 → M2",
        equation="m1 -> m2",
        compartment="Vli",
        sboTerm=SBO.BIOCHEMICAL_REACTION,
        pars=[
            Parameter(
                "M12M2_k",
                # fitted: most of the M1 which is not exported is oxidized to
                # M2, M2 > M1 in feces [FDA1995]
                **FITS.parameter("LI__M12M2_k", unit=U.per_min),
                name="rate m1 -> m2 conversion",
                sboTerm=SBO.KINETIC_CONSTANT,
            ),
        ],
        formula=("M12M2_k * Vli * m1"),
    ),
    Reaction(
        sid="M2EX",
        name="M2 export",
        equation="m2 <-> m2_ext",
        compartment="Vli",
        sboTerm=SBO.TRANSPORT_REACTION,
        pars=[
            Parameter(
                "M2EX_k",
                1.0,
                unit=U.per_min,
                name="rate M2 export",
                sboTerm=SBO.KINETIC_CONSTANT,
                notes="""
                Fast exchange of M2 between the liver and its plasma (not
                fitted): the profile likelihood of the fit has only a lower
                limit (0.012 1/min), the liver is in equilibrium with its
                plasma. The M2 of the liver is excreted into the bile
                (`M2BIL`) and from the plasma by the kidneys.
                """,
            )
        ],
        formula=("M2EX_k * Vli * (m2 - m2_ext)"),
    ),
    Reaction(
        sid="M1BIL",
        name="M1 biliary excretion",
        equation="m1 -> m1_lumen",
        compartment="Vli",
        sboTerm=SBO.TRANSPORT_REACTION,
        pars=[
            Parameter(
                "M1BIL_k",
                # fitted: M1 9 % of the dose in feces [FDA1995]
                **FITS.parameter("LI__M1BIL_k", unit=U.per_min),
                name="rate M1 biliary excretion",
                sboTerm=SBO.KINETIC_CONSTANT,
            )
        ],
        formula=("M1BIL_k * Vli * m1"),
        notes="""Excretion of M1 into the bile, which reaches the intestinal lumen.""",
    ),
    Reaction(
        sid="M2BIL",
        name="M2 biliary excretion",
        equation="m2 -> m2_lumen",
        compartment="Vli",
        sboTerm=SBO.TRANSPORT_REACTION,
        pars=[
            Parameter(
                "M2BIL_k",
                # fitted: M2 16 % of the dose in feces [FDA1995]
                **FITS.parameter("LI__M2BIL_k", unit=U.per_min),
                name="rate M2 biliary excretion",
                sboTerm=SBO.KINETIC_CONSTANT,
            )
        ],
        formula=("M2BIL_k * Vli * m2"),
        notes="""Excretion of M2 into the bile, which reaches the intestinal lumen.""",
    ),
]

model_liver = _m


if __name__ == "__main__":
    from sbmlode import OdeSystem

    from pkdb_models.models.glimepiride import MODEL_BASE_PATH

    results: FactoryResult = create_model(
        model=model_liver,
        filepath=MODEL_BASE_PATH / f"{model_liver.sid}.xml",
        sbml_level=3,
        sbml_version=2,
    )

    # ODE equations
    ode_system = OdeSystem.from_sbml(results.sbml_path)
    ode_system.write(results.sbml_path.parent / f"{results.sbml_path.stem}.md")
