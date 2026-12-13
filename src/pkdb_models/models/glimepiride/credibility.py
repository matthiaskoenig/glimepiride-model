"""The contexts of use of the glimepiride model and the evidence of its credibility.

Every context of use (COU) answers one question with the adopted fit `PK`
(`MODEL.adopted_fits()`, the only fit of the model, so it has no pharmacodynamic COU)
and draws its evidence from the validation data of
`fitting/mapping_collections.py`, which is split by the question it answers:
the doses (`DOSE_VALIDATION`, repeated doses of a steady state), the
interactions (`INTERACTION_VALIDATION`), the populations
(`POPULATION_VALIDATION`, renal impairment of Rosenkranz1996a and obesity of
Shukla2004) and the limitations (`LIMITATION_VALIDATION`, data the model does
not describe, subtracted from every COU). The CYP2C9 genotypes of the studies
are training data (`filter_training` fits every genotype), so the genotypes
with data are part of the description and the genotypes without data are an
extrapolation. See `docs/credibility.md` of pkpdsim for the vocabulary.

The questions, levels and domains follow the data. The influence, the
consequence and the rationale of every COU are a draft for the review of the
modeller.
"""

from pkpdsim.fit import metadata_filter
from pkpdsim.metadata import Coadministration, Dosing, Genotype, Health, Route
from sbmlsim.credibility import (
    ContextOfUse,
    CouLevel,
    Credibility,
    Domain,
    Evidence,
    EvidenceRole,
    Level,
    QuantityOfInterest,
)
from sbmlsim.fit.filters import named_filter
from sbmlsim.fit.variability import Variability
from sbmlsim.simulation.sampling import LogNormal

from pkdb_models.models.glimepiride.fitting.mapping_collections import (
    DOSE_VALIDATION,
    INTERACTION_VALIDATION,
    LIMITATION_VALIDATION,
    POPULATION_VALIDATION,
)

#: the observables of the PK fit: glimepiride, M1 and M2 in serum or plasma
_GLI = QuantityOfInterest("Carm_gli", "the plasma concentration of glimepiride")
_M1 = QuantityOfInterest(
    "Carm_gli_m1", "the plasma concentration of hydroxy-glimepiride (M1)"
)
_M2 = QuantityOfInterest(
    "Carm_gli_m2", "the plasma concentration of carboxy-glimepiride (M2)"
)
#: the urinary excretion of the metabolites
_URINE_M1 = QuantityOfInterest("Aurine_gli_m1", "the cumulative amount of M1 in urine")
_URINE_M2 = QuantityOfInterest("Aurine_gli_m2", "the cumulative amount of M2 in urine")
_URINE_M1_M2 = QuantityOfInterest(
    "Aurine_gli_m1_m2", "the cumulative amount of M1 and M2 in urine"
)
#: the observables of the PK fit
_PK = (
    _GLI,
    _M1,
    _M2,
    _URINE_M1,
    _URINE_M2,
    _URINE_M1_M2,
    QuantityOfInterest("Afeces_gli", "the cumulative amount of glimepiride in feces"),
    QuantityOfInterest("Afeces_gli_m1", "the cumulative amount of M1 in feces"),
    QuantityOfInterest("Afeces_gli_m2", "the cumulative amount of M2 in feces"),
)

#: the renal impairment of `POPULATION_VALIDATION`
_RENAL_IMPAIRMENT = {"Rosenkranz1996a": POPULATION_VALIDATION["Rosenkranz1996a"]}
#: the obesity of `POPULATION_VALIDATION`
_OBESITY = {"Shukla2004": POPULATION_VALIDATION["Shukla2004"]}

#: the CYP2C9 genotypes of the training data
_GENOTYPES_WITH_DATA = (
    Genotype.CYP2C9_1_1,
    Genotype.CYP2C9_1_2,
    Genotype.CYP2C9_1_3,
    Genotype.CYP2C9_3_3,
)

#: the variability between the subjects and between the studies, the input of the
#: visual predictive check (`run_credibility --variability`). The coefficients of
#: variation are a draft for the review of the modeller, typical values of the
#: between-subject variability of population PK analyses, not estimated: the
#: hepatic metabolism by CYP2C9 (the clearance), the absorption and the body
#: weight of a subject, and the metabolism and absorption of a study (its
#: population, formulation and assay)
VARIABILITY = Variability(
    {
        "LI__GLI2M1_Vmax": LogNormal(cv=0.4),
        "ka_gli": LogNormal(cv=0.5),
        "BW": LogNormal(cv=0.15),
    },
    between=Variability(
        {"LI__GLI2M1_Vmax": LogNormal(cv=0.3), "ka_gli": LogNormal(cv=0.3)}
    ),
)

CREDIBILITY = Credibility(
    contexts=(
        ContextOfUse(
            id="describe",
            title="Describe the data of the fit",
            question=(
                "Does the model describe the pharmacokinetic data of glimepiride, "
                "M1 and M2 it was fitted to, in healthy adults and patients with "
                "type 2 diabetes of the CYP2C9 genotypes of the studies?"
            ),
            level=CouLevel.C1,
            influence=Level.LOW,
            consequence=Level.LOW,
            quantities=_PK,
            domain=Domain(
                metadata={
                    "route": (Route.PO, Route.IV),
                    "health": (Health.HEALTHY, Health.T2DM),
                    "dosing": (Dosing.SINGLE, Dosing.CONSTANT_INFUSION),
                    "genotype": _GENOTYPES_WITH_DATA,
                },
                statement=(
                    "the training data of the fit PK: single oral doses of 0.5 to "
                    "8 mg glimepiride (tablet, the capsule of the 14C study), "
                    "intravenous doses of 0.25 to 1.5 mg glimepiride and 1.5 mg "
                    "of M1, in healthy adults and patients with type 2 diabetes "
                    "of normal weight; the genotypes *1/*1, *1/*2, *1/*3 and "
                    "*3/*3 (*3/*3 two single subjects, Lee2012 and Wang2005); "
                    "hypertension is a health of the training selection without "
                    "data"
                ),
            ),
            evidence=(
                Evidence(
                    "pharmacokinetics",
                    EvidenceRole.CALIBRATION,
                    metadata_filter(route={Route.PO, Route.IV}),
                    "the fitted glimepiride, M1 and M2 in plasma, urine and feces",
                    fit="PK",
                ),
            ),
            rationale=(
                "Glimepiride, M1 and M2 are plotted over the studies they were "
                "fitted to, so a figure shows its own misses, the low M1 most "
                "(influence low); the description sets no dose of glimepiride, "
                "which is titrated on the glucose, and the steady state, the "
                "populations and the interactions are judged on studies the fit "
                "did not see (consequence low). The fit "
                "describes 67 % of its training points within 2-fold (GMFE 1.81, "
                "AFE 0.87), below the 70 % of the risk: the plasma M1 is "
                "underpredicted (31 % within 2-fold, AFE 0.42; Badian1994, "
                "Lehr1990 and Shukla2004 most, TODO.md P1, M1 exposure and "
                "distribution), while "
                "glimepiride (73 %, AFE 1.07), M2 (71 %, AFE 0.78) and the urine "
                "(81 to 93 %) meet it. Of the genotypes *3/*3 is described worst "
                "(25 % within 2-fold, AFE 1.55, two single subjects). The studies "
                "without a reported genotype are outside the claimed genotypes "
                "(NR in the coverage), they are populations of unknown genotypes "
                "simulated with the activity of *1/*1. Only glimepiride has "
                "points inside the claimed genotypes: M1, M2 and the amounts in "
                "urine and feces have training data of studies without a "
                "reported genotype only, so they are uncovered quantities, which "
                "would keep the COU from `supported` once its acceptance were "
                "met."
            ),
        ),
        ContextOfUse(
            id="dose",
            title="Repeated oral doses",
            question=(
                "Which plasma concentration of glimepiride follows at the steady "
                "state of repeated oral doses of 1 to 4 mg in healthy adults and "
                "patients with type 2 diabetes?"
            ),
            level=CouLevel.C2,
            influence=Level.MEDIUM,
            consequence=Level.LOW,
            quantities=(_GLI,),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "dosing": (Dosing.MULTIPLE,),
                    "health": (Health.HEALTHY, Health.T2DM),
                    "coadministration": (Coadministration.NONE,),
                },
                statement=(
                    "repeated oral doses of 1 to 4 mg within the single doses of "
                    "the training (0.5 to 8 mg), the plasma over a dosing interval "
                    "at steady state; validated on 4 mg once daily for 7 days in "
                    "healthy men (Kim2017) and on 2 mg once daily and 1 mg twice "
                    "daily for 4 weeks in patients with type 2 diabetes "
                    "(Matsuki2007); single doses have no held-out data and are "
                    "the description (`describe`)"
                ),
            ),
            evidence=(
                Evidence(
                    "steady state",
                    EvidenceRole.VALIDATION,
                    named_filter(DOSE_VALIDATION),
                    "the repeated doses of Kim2017 and Matsuki2007, which the "
                    "single doses of the training predict",
                    fit="PK",
                ),
            ),
            rationale=(
                "C2: 1 to 4 mg lie within the fitted single doses and glimepiride "
                "is linear in the dose, so the steady state is "
                "the superposition of the fitted single doses; the regimen itself "
                "has no training data. The steady state of a regimen which no "
                "study measured, e.g. 3 mg once daily, is the superposition the "
                "model computes, the three studied regimens are the check "
                "(influence medium); a patient's dose of glimepiride follows the "
                "glucose and not the exposure, a simulated steady state serves "
                "the design of a study (consequence low). The verdict rests on "
                "three regimens of two "
                "studies (41 points): the model overpredicts every steady state, "
                "4 mg once daily of Kim2017 (AFE 4.2) and 2 mg once daily (AFE "
                "4.7) and 1 mg twice daily (AFE 2.3) of Matsuki2007, while the "
                "single doses of the training are unbiased (AFE 1.07 of the "
                "plasma glimepiride). It is consistent with the long terminal "
                "phase of the adopted fit (an effective half-life of once daily "
                "dosing of 19 hr against 5 to 8 hr of the label, TODO.md P1), "
                "with which glimepiride accumulates; whether Kim2017 is an "
                "outlier is open (TODO.md P2)."
            ),
        ),
        ContextOfUse(
            id="renal",
            title="Renal impairment",
            question=(
                "Which plasma concentrations of glimepiride, M1 and M2 and which "
                "urinary excretion of M1 and M2 follow from a single oral dose in "
                "patients with type 2 diabetes and impaired renal function?"
            ),
            level=CouLevel.C3,
            influence=Level.MEDIUM,
            consequence=Level.MEDIUM,
            quantities=(
                _GLI,
                _M1,
                _M2,
                _URINE_M1_M2,
                QuantityOfInterest(
                    "m1_m2_auc_ratio",
                    "the AUC of M1 and M2 in renal impairment over the AUC with "
                    "a normal renal function",
                    ratio=True,
                ),
            ),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "dosing": (Dosing.SINGLE,),
                    "health": (Health.T2DM_RENAL_IMPAIRMENT,),
                },
                statement=(
                    "a single oral dose of 3 mg in type 2 diabetes with diabetic "
                    "nephropathy, creatinine clearance 9.4 to 77.7 ml/min (the "
                    "groups of Rosenkranz1996a); validated on the urinary recovery "
                    "of M1+M2 of the three groups (one value each) and the serum "
                    "of two patients, one with a normal creatinine clearance (S2) "
                    "and one below 20 ml/min (S1), whose glimepiride is a "
                    "limitation; renal impairment without diabetes and repeated "
                    "doses are not claimed"
                ),
            ),
            evidence=(
                Evidence(
                    "renal impairment",
                    EvidenceRole.VALIDATION,
                    named_filter(_RENAL_IMPAIRMENT),
                    "the groups and patients of Rosenkranz1996a, simulated with "
                    "their measured creatinine clearance, which no fit sees",
                    fit="PK",
                ),
            ),
            rationale=(
                "C3: the model describes renal impairment by the measured "
                "creatinine clearance, the filtration of M1 and M2 and the chronic "
                "kidney disease profile of the albumin binding of the library, and "
                "the study is the only data of glimepiride in renal impairment. "
                "A creatinine clearance between or beside the groups of "
                "Rosenkranz1996a is simulated by the filtration of the model, the "
                "one study is the check (influence medium); M1 is active and "
                "accumulates in renal impairment, and the label starts such a "
                "patient at 1 mg, so the simulated exposure informs a starting "
                "dose (consequence medium). The ratio of M1 and M2 impaired over "
                "normal (`m1_m2_auc_ratio`) is the number of such a reduction, "
                "assessed in step 3. Rosenkranz1996a is a small basis: the serum "
                "of two patients and three urine "
                "values (51 points). The urinary recovery of M1+M2 of the three "
                "groups is predicted within 1.2-fold, the serum M1 and M2 are "
                "underpredicted (AFE 0.36 to 0.70; M2 accumulates too little in "
                "severe impairment, TODO.md P1, Urine and feces), and with the "
                "general underprediction of M1 the acceptance is not met."
            ),
        ),
        ContextOfUse(
            id="obesity",
            title="Obesity",
            question=(
                "Which plasma concentrations of glimepiride, M1 and M2 and which "
                "urinary excretion of M1 and M2 follow from a single oral dose in "
                "obese patients with type 2 diabetes?"
            ),
            level=CouLevel.C3,
            influence=Level.MEDIUM,
            consequence=Level.LOW,
            quantities=(_GLI, _M1, _M2, _URINE_M1, _URINE_M2),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "dosing": (Dosing.SINGLE,),
                    "health": (Health.OBESE,),
                },
                statement=(
                    "a single oral dose of 8 mg, body weights of 72 to 130 kg "
                    "(the organs of the library scale with the fat-free mass); "
                    "validated on the morbidly obese group of Shukla2004 only "
                    "(n=14, mean 130 kg, patients with type 2 diabetes), the "
                    "normal weight group (72.2 kg) is training data; the body "
                    "weights of the scan beyond 130 kg (to 170 kg) and between "
                    "the groups are not validated"
                ),
            ),
            evidence=(
                Evidence(
                    "obesity",
                    EvidenceRole.VALIDATION,
                    named_filter(_OBESITY),
                    "the morbidly obese group of Shukla2004, simulated with its "
                    "body weight, which no fit sees",
                    fit="PK",
                ),
            ),
            rationale=(
                "C3: the model describes obesity by the body weight, which scales "
                "the organs and the capacity of CYP2C9 of the liver, and Shukla2004 "
                "is the only data of glimepiride in obesity. A body weight between "
                "the two groups of Shukla2004 comes from the scaling of the "
                "model, the obese group is its one check (influence medium); the "
                "label of glimepiride has no adjustment by body weight, a "
                "simulated exposure explains why two patients of different "
                "weight respond differently (consequence low). The verdict rests "
                "on one group at one dose (63 points): glimepiride is within "
                "2-fold at every point but underpredicted (AFE 0.81, the organs "
                "and CYP2C9 scale with the body weight more than the data show, "
                "TODO.md P1, Body weight), the urine of M1 and M2 is unbiased, "
                "and the serum M1 (18 % within 2-fold, AFE 0.35) is the M1 "
                "underprediction of the training, which decides the verdict."
            ),
        ),
        ContextOfUse(
            id="interaction",
            title="Coadministration without an interaction",
            question=(
                "Does the model predict the pharmacokinetics of glimepiride with "
                "coadministered gemigliptin or rosuvastatin without an "
                "interaction?"
            ),
            level=CouLevel.C3,
            influence=Level.MEDIUM,
            consequence=Level.MEDIUM,
            quantities=(
                _GLI,
                _M1,
                QuantityOfInterest(
                    "gli_auc_ratio",
                    "the AUC of glimepiride with the coadministered drug over the "
                    "AUC without it",
                    ratio=True,
                ),
            ),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "health": (Health.HEALTHY,),
                    "coadministration": (
                        Coadministration.GEMIGLIPTIN,
                        Coadministration.ROSUVASTATIN,
                    ),
                },
                statement=(
                    "4 mg glimepiride with drugs which do not act on CYP2C9: a "
                    "single dose on day 7 of gemigliptin 50 mg once daily "
                    "(Choi2014) and 4 mg once daily for 7 days with rosuvastatin "
                    "20 mg once daily (Kim2017), healthy men; inhibitors and "
                    "inducers of CYP2C9 are not claimed, the dapagliflozin arm "
                    "of Kasichayanula2011c is a limitation (glucose load)"
                ),
            ),
            evidence=(
                Evidence(
                    "interactions",
                    EvidenceRole.VALIDATION,
                    named_filter(INTERACTION_VALIDATION),
                    "the coadministration arms of Choi2014 and Kim2017, which no "
                    "fit sees",
                    fit="PK",
                ),
            ),
            rationale=(
                "C3: gemigliptin and rosuvastatin are no part of the model and do "
                "not act on CYP2C9, so their arms are glimepiride as if given "
                "alone, the hypothesis of no interaction. Another drug which "
                "spares CYP2C9 rests on that hypothesis, Choi2014 and Kim2017 are "
                "its check (influence medium); glimepiride is combined with a "
                "DPP-4 inhibitor or a statin in type 2 diabetes, and a prescriber "
                "keeps the titrated dose on this statement (consequence medium). "
                "The AUC ratio of the arms (`gli_auc_ratio`) belongs to step 3. "
                "The verdict rests on "
                "three mappings of two studies (41 points), and each arm repeats "
                "the bias of its control arm, not an interaction: the "
                "rosuvastatin arm of Kim2017 has an AFE of 4.1 against 4.2 "
                "without rosuvastatin (`dose`), the gemigliptin arm of Choi2014 "
                "1.9 against 1.8 of glimepiride alone (training) and M1 1.6 "
                "against 1.6, so the ratios between the arms are close to the "
                "GMR of about 1 of the studies, which the later step assesses."
            ),
        ),
        ContextOfUse(
            id="genotypes",
            title="CYP2C9 genotypes without data",
            question=(
                "Which plasma concentration of glimepiride follows from an oral "
                "dose for the CYP2C9 genotypes which no study of the model "
                "measured?"
            ),
            level=CouLevel.C4,
            influence=Level.HIGH,
            consequence=Level.MEDIUM,
            quantities=(_GLI,),
            domain=Domain(
                metadata={
                    "genotype": (
                        Genotype.CYP2C9_2_2,
                        Genotype.CYP2C9_2_3,
                        Genotype.CYP2C9_1_13,
                    ),
                },
                statement=(
                    "the diplotypes of the CYP2C9 analyses and the population "
                    "scan without data: *2/*2, *2/*3 and the diplotypes of the "
                    "rare alleles (*8, *11, *13 and others, of which only *1/*13 "
                    "is a term of the vocabulary), single oral doses within 0.5 "
                    "to 8 mg"
                ),
            ),
            evidence=(
                Evidence(
                    "genotypes with data",
                    EvidenceRole.CALIBRATION,
                    metadata_filter(genotype=set(_GENOTYPES_WITH_DATA)),
                    "the genotyped training data (*1/*1, *1/*2, *1/*3, *3/*3), "
                    "the basis of the extrapolation, outside the claim by "
                    "definition and reported, not deciding",
                    fit="PK",
                ),
            ),
            extrapolation=(
                "The activity of a diplotype is the mean of the activities of its "
                "alleles (`cyp2c9_allele_activity`, in vitro activities of Dai2014 "
                "and others, not fitted). The model describes the genotypes of the "
                "training with these activities (Lee2012, Niemi2002, Suzuki2006, "
                "Wang2005, Yoo2011), so the allele *2 is calibrated in *1/*2 (one "
                "group of Niemi2002, 0.5 mg) and *3 in *1/*3 (five studies) and "
                "*3/*3 (two single subjects, Lee2012 and Wang2005), and *2/*2 and "
                "*2/*3 follow from the same alleles by the same rule; the group "
                "*1/*3 of Niemi2002 holds one *2/*3 subject. The rare alleles "
                "rest on their in vitro activity alone. No held-out data of a "
                "genotype exists."
            ),
            rationale=(
                "C4: no data of these genotypes. The exposure of a *2/*2 or *2/*3 "
                "carrier comes from the allele activities alone (influence "
                "high); a simulated exposure of a poor metabolizer could make a "
                "prescriber start glimepiride on a lower dose (consequence "
                "medium). The genotypes with "
                "data are described with "
                "63 % of the points within 2-fold and an overprediction (AFE "
                "1.22), *3/*3 worst (25 %, AFE 1.55), so the extrapolation starts "
                "from a biased description of the poor metabolizers."
            ),
        ),
    ),
    limitations=(
        Evidence(
            "limitations",
            EvidenceRole.LIMITATION,
            named_filter(LIMITATION_VALIDATION),
            "glimepiride data outside the processes of the model: the glucose "
            "loads of "
            "Kasichayanula2011c and Liu2010 (240 g glucose over 4 hr, a delayed "
            "gastric emptying with a second peak, which the gastric emptying of "
            "the library does not have; the dapagliflozin arm is an interaction "
            "arm as well) and the glimepiride of severe renal impairment of "
            "Rosenkranz1996a (the doubled apparent clearance, attributed to a "
            "lower protein binding, which the model raises by less)",
        ),
    ),
    notes=(
        "Not claimed: hepatic impairment (the cirrhosis scan has no data), "
        "hypertension (a health of the training selection without data), the food "
        "effect (the fed state slows the gastric emptying of the library, no "
        "study of the model compares the fed and the fasted state), "
        "CYP2C9 inhibitors and inducers, the volume of distribution and the "
        "dominant half-life of the label (strict xfails of the tests), the "
        "transdermal films of Ahmed2016. The outliers are the M2 of Badian1994 "
        "below the detection limit. TODO.md keeps the open points of the "
        "model, P1 and P2."
    ),
    variability=VARIABILITY,
)
