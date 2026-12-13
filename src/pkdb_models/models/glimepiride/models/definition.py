"""The definition of the glimepiride model on the PBPK library `pkpdsim.pbpk`.

Glimepiride is a sulfonylurea which is almost completely bound to albumin and
metabolized by CYP2C9 in the liver into hydroxy-glimepiride (M1), which the
cytosolic dehydrogenases of the liver oxidize further into
carboxy-glimepiride (M2). Both metabolites distribute into the tissues, are
filtered into the urine and excreted into the bile, which reaches the feces;
glimepiride itself is not excreted. The library builds the whole body, the
segmented intestine with the dissolution of the tablet and the absorption,
the liver with the metabolism and the biliary excretion and the kidney with
the filtration.

Glimepiride distributes in the full form of the tissues (`Mode.PERMEABILITY`,
interstitium and cells with an exchange each): the interstitium holds the
albumin of the tissues, which binds glimepiride as the plasma albumin does,
the cells exchange the unbound glimepiride. The values of the fitted
parameters and their uncertainty are taken from the record of the adopted fit
(`models/fits.py`).
"""

from pkpdsim.pbpk import (
    MM,
    NONNEGATIVE,
    Binding,
    Direction,
    Excretion,
    FirstOrder,
    Formula,
    Kp,
    Membrane,
    Metabolism,
    Mode,
    ModelParameter,
    Observer,
    Organ,
    PBPKDefinition,
    Route,
    SegmentedIntestine,
    Sex,
    Substance,
    Transport,
    U,
    Value,
    Variants,
    fitted,
    reference_individual,
)

from pkdb_models.models.glimepiride.models import annotations, templates
from pkdb_models.models.glimepiride.models.fits import FITS

#: the fraction unbound of glimepiride in plasma
FU_GLI = 0.005
#: the liver volume of the reference man [l], to which the exchanges of the
#: whole liver are taken per litre of liver
V_LIVER = reference_individual(Sex.MALE).volumes[Organ.LIVER]

FU_REF_GLI_M1 = fitted(
    FITS.parameter("fu_ref_gli_m1", unit=U.dimensionless),
    notes=(
        "The renal clearance of the library is `fu*GFR`; the fraction unbound of "
        "M1 is not known, the fitted value is the renal clearance of M1 relative "
        "to the GFR. Renal clearance of M1 43.8 ml/min after M1 IV (Badian1996, "
        "FDA1995), 0.57 * CLcr (Rosenkranz1996a). Not a binding measurement, so "
        "the CKD factor of the plasma proteins does not act on it (`ckd=False`): "
        "with the factor the fu of M1 rose from 0.458 to 0.667 between the groups "
        "1 and 3 of Rosenkranz1996a (CLcr 77.7 and 9.4 ml/min) and with it the "
        "renal and biliary clearance; without it the Cmax of M1 in group 3 is "
        "64.5 instead of 48.7 ng/ml."
    ),
)
FU_REF_GLI_M2 = fitted(
    FITS.parameter("fu_ref_gli_m2", unit=U.dimensionless),
    notes=(
        "The renal clearance of the library is `fu*GFR`; the fraction unbound of "
        "M2 is not known, the fitted value is the renal clearance of M2 relative "
        "to the GFR. Renal clearance of M2 41.8 ml/min (FDA1995), 0.73 * CLcr "
        "(Rosenkranz1996a). Not a binding measurement, so the CKD factor of the "
        "plasma proteins does not act on it (`ckd=False`): with the factor the fu "
        "of M2 rose from 0.350 to 0.560 between the groups 1 and 3 of "
        "Rosenkranz1996a (CLcr 77.7 and 9.4 ml/min) and with it the renal and "
        "biliary clearance; without it the Cmax of M2 in group 3 is 38.7 instead "
        "of 28.7 ng/ml (data 61.7 ng/ml)."
    ),
)


def _metabolite_distribution(name: str, sid: str, ps: Value) -> Kp:
    """Get the tissue distribution of a metabolite: that of glimepiride.

    The hand-written model gave M1 and M2 the tissue distribution of
    glimepiride: `ftissue_m1 = ftissue_gli` and `Kp_m1 = Kp_gli` (assignment
    rules) in the tissues of lung and rest, `ftissue*BW/BW_ref*(C*Kp - Ct)` on
    the total concentrations. The metabolite reads the parameters of
    glimepiride (`Formula`), so the fit keeps the parameters of glimepiride:
    the Kp of glimepiride and the same exchange of the unbound
    concentrations, `ftissue_<m>*fu_ref_<m> = ftissue_gli*fu_ref_gli` (the
    library multiplies `fu*(C - Ct/Kp)`, the old model `Kp*(C - Ct/Kp)` with
    one ftissue for all three). The liver has the exchange of its own (`ps`)
    and the Kp 1 of the liver of the old model (the liver cells take up the
    metabolite at its unbound plasma concentration).
    """
    return Kp(
        value=Formula(
            "Kp_gli",
            U.dimensionless,
            notes=(
                f"{name} has the Kp of glimepiride, as in the hand-written model "
                f"(`Kp_{name.lower()} = Kp_gli`)."
            ),
        ),
        ftissue=Formula(
            f"ftissue_gli * fu_ref_gli / fu_ref_{sid}",
            U.l_per_min,
            notes=(
                f"{name} has the exchange of glimepiride, as in the hand-written "
                f"model (`ftissue_{name.lower()} = ftissue_gli`, on `C*Kp - Ct`): "
                "the exchange of the library is `ftissue*fu*(C - Ct/Kp)`, so the "
                "exchange of the unbound concentrations is that of glimepiride."
            ),
        ),
        overrides={
            Organ.LIVER: Value(
                1.0,
                U.dimensionless,
                notes=(
                    f"Kp 1 in the liver: the liver cells take up {name} at its "
                    "unbound plasma concentration, as the export of the old liver "
                    "model on equal concentrations of liver and plasma."
                ),
            )
        },
        ps={Organ.LIVER: ps},
    )


GLIMEPIRIDE = Substance(
    "gli",
    name="glimepiride",
    mr=490.616,
    annotations=annotations.species["gli"],
    binding=Binding(
        fu=Value(
            FU_GLI,
            U.dimensionless,
            notes=(
                "Glimepiride is >99.5 % bound to plasma proteins (albumin) (FDA "
                "label). Not fitted: it is not identifiable against "
                "LI__GLI2M1_Vmax at clinical doses."
            ),
        ),
        protein="albumin",
    ),
    # the full form: the interstitium holds the albumin of the tissues and with
    # it most of the glimepiride of the tissues, the cells exchange slowly
    distribution=Kp(
        mode=Mode.PERMEABILITY,
        value=fitted(
            FITS.parameter("Kp_gli", unit=U.dimensionless),
            notes=(
                "The whole-tissue to plasma coefficient of glimepiride; in the full "
                "form the coefficient of the cells follows from it and the "
                "interstitial coefficient of the albumin of the tissues."
            ),
        ),
        ftissue=fitted(
            FITS.parameter("ftissue_gli", unit=U.l_per_min),
            notes=(
                "The exchange of the library is `ftissue*fu*(C_plasma - C_tissue/Kp)` "
                "on the unbound concentration, not the `ftissue*(C_plasma*Kp - "
                "C_tissue)` of the hand-written model."
            ),
        ),
        ps={
            # per litre of liver (`LI__kps_gli`, the organ has `kps*Vli`)
            Organ.LIVER: Value(
                1000.0 / V_LIVER,
                U.per_min,
                notes=(
                    "Fast exchange (not fitted), the role of the instant import "
                    "`GLIIM_k` of the hand-written model: 1000 l/min of unbound "
                    "glimepiride for the whole liver of the reference man, per "
                    f"litre of liver 1000 l/min / {V_LIVER:g} l. It does not "
                    "limit the hepatic clearance: the IV clearance of the fit "
                    "PK_20261031_024416__3c43d is 21.18 ml/min with it and 21.27 "
                    "ml/min with 100 times the exchange (0.4 %)."
                ),
            )
        },
    ),
)
"""Glimepiride, not excreted itself."""

M1 = Substance(
    "gli_m1",
    name="hydroxy-glimepiride (M1)",
    mr=506.62,
    annotations=annotations.species["m1"],
    # the fu is the renal clearance relative to the GFR, not a binding: no CKD
    # factor of the plasma proteins (see the notes of FU_REF_GLI_M1)
    binding=Binding(fu=FU_REF_GLI_M1, protein="unknown", ckd=False),
    distribution=_metabolite_distribution(
        "M1",
        "gli_m1",
        # per litre of liver (`LI__kps_gli_m1`, the organ has `kps*Vli`)
        fitted(
            FITS.parameter("LI__kps_gli_m1", unit=U.per_min),
            notes=(
                "The exchange of M1 between the interstitium and the cells of the "
                "liver, `kps*Vli*(fu/K_int_pls*Cis - fu/K_cell_pls*Cic)` on the "
                "unbound M1: the fraction of the M1 formed in the liver which "
                "reaches the plasma (Badian1994, Badian1996, Shukla2004)."
            ),
        ),
    ),
    excretion=Excretion(urine=True),
)
"""Hydroxy-glimepiride (M1), filtered into the urine and excreted into the bile."""

M2 = Substance(
    "gli_m2",
    name="carboxy-glimepiride (M2)",
    mr=520.6,
    annotations=annotations.species["m2"],
    # the fu is the renal clearance relative to the GFR, not a binding: no CKD
    # factor of the plasma proteins (see the notes of FU_REF_GLI_M2)
    binding=Binding(fu=FU_REF_GLI_M2, protein="unknown", ckd=False),
    distribution=_metabolite_distribution(
        "M2",
        "gli_m2",
        # per litre of liver (`LI__kps_gli_m2`, the organ has `kps*Vli`)
        Value(
            10.0 / V_LIVER,
            U.per_min,
            notes=(
                "Fast exchange of M2 between the liver and its plasma (not "
                "fitted): the profile likelihood of the export `M2EX_k` of the "
                "hand-written model had only a lower limit (0.012 1/min). "
                "10 l/min for the whole liver of the reference man, per litre "
                f"of liver 10 l/min / {V_LIVER:g} l."
            ),
        ),
    ),
    excretion=Excretion(urine=True),
)
"""Carboxy-glimepiride (M2), filtered into the urine and excreted into the bile."""

CHEMISTRY = [
    Metabolism(
        "GLI2M1",
        Organ.LIVER,
        "gli",
        {"gli_m1": 1.0},
        MM(
            vmax=fitted(
                FITS.parameter("LI__GLI2M1_Vmax", unit=U.mmole_per_min_l),
                notes=(
                    "The maximal rate of CYP2C9 per litre of liver; the clearance "
                    "of an IV dose is f_cyp2c9 * Vmax * Vli * fu / Km in the linear "
                    "range."
                ),
            ),
            km=Value(
                0.00225,
                U.mM,
                notes=(
                    "Km of CYP2C9 for the unbound glimepiride in vitro: 2.25 +- 0.80 "
                    "µM (Zhang2023); 0.18 +- 0.03 µM (Maekawa2009), 4.1 +- 0.4 µM "
                    "(Suzuki2006)."
                ),
            ),
        ),
        protein="CYP2C9",
    ),
    Metabolism(
        "M12M2",
        Organ.LIVER,
        "gli_m1",
        {"gli_m2": 1.0},
        FirstOrder(
            k=fitted(
                FITS.parameter("LI__M12M2_k", unit=U.per_min),
                notes=(
                    "The oxidation of the unbound M1 to M2 by the cytosolic "
                    "dehydrogenases of the liver (no protein of the table), per "
                    "litre of liver; most of the M1 which is not exported is "
                    "oxidized to M2, M2 > M1 in feces (FDA1995)."
                ),
            ),
            per_volume=True,
        ),
    ),
    Transport(
        "M1BIL",
        Organ.LIVER,
        "gli_m1",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(
            k=fitted(
                FITS.parameter("LI__M1BIL_k", unit=U.per_min),
                notes=(
                    "The excretion of the unbound M1 into the bile, which reaches "
                    "the intestinal lumen, per litre of liver."
                ),
            ),
            per_volume=True,
        ),
    ),
    Transport(
        "M2BIL",
        Organ.LIVER,
        "gli_m2",
        Direction.EFFLUX,
        Membrane.APICAL,
        FirstOrder(
            k=fitted(
                FITS.parameter("LI__M2BIL_k", unit=U.per_min),
                notes=(
                    "The excretion of the unbound M2 into the bile, which reaches "
                    "the intestinal lumen, per litre of liver."
                ),
            ),
            per_volume=True,
        ),
    ),
]
"""The metabolism of glimepiride in the liver and the biliary excretion of M1 and M2."""

#: the builds of the model: the male and the female reference individual of
#: the library (the studies and groups of mostly women run on the female build)
SEXES: tuple[Sex, ...] = (Sex.MALE, Sex.FEMALE)

DEFINITION = PBPKDefinition(
    sid="glimepiride_body",
    substances=[GLIMEPIRIDE, M1, M2],
    chemistry=CHEMISTRY,
    variants=Variants(
        organs={
            Organ.SMALL_INTESTINE: SegmentedIntestine(
                ka=fitted(
                    FITS.parameter("ka_gli", unit=U.per_hr),
                    notes=(
                        "tmax 2-3 hr of 1-8 mg tablets (Badian1994, Malerczyk1994, "
                        "Helmy2013) with the dissolution `Ka_dis_gli` of the library "
                        "default."
                    ),
                )
            )
        }
    ),
    routes=[Route.iv("gli"), Route.oral("gli"), Route.iv("gli_m1")],
    observers=[
        Observer(
            "Carm_gli_m1_m2",
            "Carm_gli_m1 + Carm_gli_m2",
            U.mM,
            "M1+M2 arm vein plasma",
        ),
        Observer(
            "Aurine_gli_m1_m2",
            "Aurine_gli_m1 + Aurine_gli_m2",
            U.mmole,
            "M1+M2 urine",
        ),
        Observer(
            "Afeces_gli_m1_m2",
            "Afeces_gli_m1 + Afeces_gli_m2",
            U.mmole,
            "M1+M2 feces",
        ),
    ],
    parameters=[
        ModelParameter(
            "Mr_gli_m1_m2",
            Value(
                513.6,
                U.g_per_mole,
                notes=(
                    "The mean molecular weight of M1 (506.62 g/mole) and M2 "
                    "(520.6 g/mole), the conversion of the M1+M2 data of a mass "
                    "(Malerczyk1994; the value of the hand-written model)."
                ),
            ),
            U.g_per_mole,
            name="molecular weight M1+M2",
            domain=NONNEGATIVE,
        )
    ],
    name="Glimepiride body model",
    notes="""
    # Physiologically based pharmacokinetic (PBPK) model glimepiride (body model)

    Whole-body physiologically based pharmacokinetic (PBPK) model of
    glimepiride, built with the PBPK library `pkpdsim.pbpk`: the absorption of
    glimepiride in the intestine, the distribution of glimepiride and its
    metabolites into the tissues, its metabolism by CYP2C9 in the liver to
    hydroxy-glimepiride (M1) and carboxy-glimepiride (M2), and the renal and
    biliary excretion of the metabolites, with the effects of the CYP2C9
    genotype, of impaired renal and hepatic function and of the body weight.

    ## How to cite
    To cite the model repository

    > Elias, M., & König, M. (2025).
    > *Physiologically based pharmacokinetic (PBPK) model of glimepiride.*
    > Zenodo. [https://doi.org/10.5281/zenodo.14628700](https://doi.org/10.5281/zenodo.14628700)

    To cite the main publication

    > Elias, M., & König, M. (2025).
    > *A Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment.*
    > Front. Pharmacol. 16:1686415. [doi:10.3389/fphar.2025.1686415](https://doi.org/10.3389/fphar.2025.1686415)

    To cite the reproducibility publication

    > Elias, M., & König, M. (2025).
    > *Reproducibility of a Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment.*
    > Physiome. 2025 October (accepted) [doi:10.36903/physiome.28379193](https://doi.org/10.36903/physiome.28379193)
    """
    + templates.terms_of_use,
    creators=templates.creators,
)
"""The glimepiride model."""
