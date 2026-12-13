"""Fit parameters of the glimepiride model.

The parameters of the model on the PBPK library (`models/definition.py`). The
start values are the bootstrap of the adopted fit of the hand-written model
(PK_20261018_052121__96f1e), converted to the physiology and the conventions
of the library so that the systemic clearances of the hand-written model are
kept; the bounds are the bounds of the hand-written model, converted alike:
the per-litre liver constants times the old liver over the liver of the
library (1.575 l / 2.33 l), those of the metabolites over their fraction
unbound (the rates of the library act on the unbound metabolite), the
exchange of glimepiride times `Kp_gli/fu_ref_gli` and the absorption in
1/hr. The renal factors of the metabolites are their fractions unbound
(the renal clearance of the library is `fu*GFR`, 0.596 and 0.400 of the old
GFR of 101 ml/min times 101/125). Not fitted: the exchange of glimepiride
and of M2 between the liver and its plasma (`LI__kps_gli`, `LI__kps_gli_m2`),
the dissolution of the tablet (`Ka_dis_gli`), the fraction unbound of
glimepiride (`fu_ref_gli`) and the Km of CYP2C9 (`LI__GLI2M1_Km`), the
distribution of the metabolites, which is tied to that of glimepiride, and
the factors which the experiments set (`LI__f_cyp2c9`, `f_renal_function`,
`CP_severity`, `FED`).

The first fit on the library (PK_20261026_051825__04156, least squares, 48
starts, seed 1234) started from these values, with glimepiride in the full
form of the tissues (`Mode.PERMEABILITY`); all 48 starts reached its cost.
The adopted fit PK_20261031_024416__3c43d (differential evolution, 3 runs,
seed 1234) is the refit on the model with the female build and the CKD
profile of the binding of the library; its three runs reached one optimum.
"""

from sbmlsim.fit import FitParameter

#: the parameters of the pharmacokinetic fit
parameters_pk: list[FitParameter] = [
    # tissue distribution of glimepiride (and of M1 and M2, which share it)
    FitParameter(
        pid="ftissue_gli",
        lower_bound=1.33303,
        start_value=5.92551888726994,
        upper_bound=1333.03,
        unit="l/min",
    ),
    FitParameter(
        pid="Kp_gli",
        lower_bound=0.01,
        start_value=0.6665151022956629,
        upper_bound=2,
        unit="dimensionless",
    ),
    # absorption from the segmented intestine
    FitParameter(
        pid="ka_gli",
        lower_bound=0.06,
        start_value=0.6767443421943926,
        upper_bound=12,
        unit="1/hr",
    ),
    # hepatic metabolism by CYP2C9 of the unbound glimepiride, the clearance
    # is about 48 ml/min [Badian1994]
    FitParameter(
        pid="LI__GLI2M1_Vmax",
        lower_bound=6.75966e-5,
        start_value=0.004876620887271706,
        upper_bound=0.675966,
        unit="mmole/min/l",
    ),
    # M1 and M2 in the liver: exchange of M1 with the plasma, oxidation of M1
    # to M2, biliary excretion (per litre of liver)
    FitParameter(
        pid="LI__kps_gli_m1",
        lower_bound=0.00140371,
        start_value=0.0756456243717518,
        upper_bound=14.0371,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M12M2_k",
        lower_bound=1.40371e-4,
        start_value=0.029402727013018458,
        upper_bound=1.40371,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M1BIL_k",
        lower_bound=1.40371e-5,
        start_value=0.0069590241147227914,
        upper_bound=1.40371,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M2BIL_k",
        lower_bound=2.08985e-5,
        start_value=0.03291242819374033,
        upper_bound=2.08985,
        unit="1/min",
    ),
    # renal excretion of M1 and M2 by filtration of the unbound metabolite,
    # 0.57 and 0.73 times the creatinine clearance [Rosenkranz1996a], 43.8 and
    # 41.8 ml/min [FDA1995]; an estimate at the bound 1 means secretion
    FitParameter(
        pid="fu_ref_gli_m1",
        lower_bound=0.01,
        start_value=0.4815563721764232,
        upper_bound=1,
        unit="dimensionless",
    ),
    FitParameter(
        pid="fu_ref_gli_m2",
        lower_bound=0.01,
        start_value=0.32345147860654355,
        upper_bound=1,
        unit="dimensionless",
    ),
]
