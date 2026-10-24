"""Fit parameters of the glimepiride model.

The start values were chosen by hand against the literature before the first
fit, the model takes the values of the adopted fit (`models/fits.py`); the
bounds contain the literature values. Not fitted: the fast exchange of glimepiride and of M2
between the liver and its plasma (`LI__GLIIM_k`, `LI__M2EX_k`), the
dissolution of the tablet (`GU__Ka_dis_gli`), the fraction absorbed
(`GU__F_gli_abs`), the fecal transit of the metabolites (`GU__MEXC_k`), the
unbound fraction (`LI__fu_gli`) and the Km of CYP2C9 (`LI__GLI2M1_Km_gli`),
and the factors which the experiments set (`LI__f_cyp2c9`,
`KI__f_renal_function`, `f_cirrhosis`).
"""

from sbmlsim.fit import FitParameter

#: the parameters of the pharmacokinetic fit
parameters_pk: list[FitParameter] = [
    # tissue distribution of glimepiride (and of M1 and M2, which share it)
    FitParameter(
        pid="ftissue_gli",
        lower_bound=0.01,
        start_value=0.3,
        upper_bound=10,
        unit="l/min",
    ),
    FitParameter(
        pid="Kp_gli",
        lower_bound=0.01,
        start_value=0.08,
        upper_bound=2,
        unit="dimensionless",
    ),
    # absorption
    FitParameter(
        pid="GU__GLIABS_k",
        lower_bound=1e-3,
        start_value=0.025,
        upper_bound=0.2,
        unit="1/min",
    ),
    # hepatic metabolism by CYP2C9 of the unbound glimepiride, the clearance
    # is about 48 ml/min [Badian1994]
    FitParameter(
        pid="LI__GLI2M1_Vmax",
        lower_bound=1e-4,
        start_value=0.014,
        upper_bound=1,
        unit="mmole/min/l",
    ),
    # M1 and M2 in the liver: export into the plasma, oxidation of M1 to M2,
    # biliary excretion
    FitParameter(
        pid="LI__M1EX_k",
        lower_bound=1e-3,
        start_value=0.064,
        upper_bound=10,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M12M2_k",
        lower_bound=1e-4,
        start_value=0.028,
        upper_bound=1,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M1BIL_k",
        lower_bound=1e-5,
        start_value=0.006,
        upper_bound=1,
        unit="1/min",
    ),
    FitParameter(
        pid="LI__M2BIL_k",
        lower_bound=1e-5,
        start_value=0.03,
        upper_bound=1,
        unit="1/min",
    ),
    # renal excretion of M1 and M2 relative to the GFR, 0.57 and 0.73 times
    # the creatinine clearance [Rosenkranz1996a], 43.8 and 41.8 ml/min
    # [FDA1995]
    FitParameter(
        pid="KI__M1EX_f",
        lower_bound=0.05,
        start_value=0.45,
        upper_bound=5,
        unit="dimensionless",
    ),
    FitParameter(
        pid="KI__M2EX_f",
        lower_bound=0.05,
        start_value=0.45,
        upper_bound=5,
        unit="dimensionless",
    ),
]
