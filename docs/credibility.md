# Credibility

[Credibility report](https://matthiaskoenig.github.io/glimepiride-model/credibility/index.html)

The assessment of the contexts of use of the model against its adopted fits. A context of use is decided on its validation evidence; a description (C1) is decided on its calibration evidence, the data the model was fitted to.

| Context of use | Title | Level | Risk | Verdict | Decided on |
| --- | --- | --- | --- | --- | --- |
| `describe` | Describe the data of the fit | C1 | low | not supported | calibration |
| `dose` | Repeated oral doses | C2 | low | not supported | validation |
| `renal` | Renal impairment | C3 | medium | not supported | validation |
| `obesity` | Obesity | C3 | low | not supported | validation |
| `interaction` | Coadministration without an interaction | C3 | medium | not supported | validation |
| `genotypes` | CYP2C9 genotypes without data | C4 | high | insufficient evidence | validation |

## describe: Describe the data of the fit

**Question:** Does the model describe the pharmacokinetic data of glimepiride, M1 and M2 it was fitted to, in healthy adults and patients with type 2 diabetes of the CYP2C9 genotypes of the studies?

**Verdict:** not supported, decided on the calibration evidence, level C1, model risk low (influence low, consequence low), 608 of 644 decisive points evaluable (minimum 5).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | covered | 142 |
| `Carm_gli_m1` | the plasma concentration of hydroxy-glimepiride (M1) | absolute | uncovered | 0 |
| `Carm_gli_m2` | the plasma concentration of carboxy-glimepiride (M2) | absolute | uncovered | 0 |
| `Aurine_gli_m1` | the cumulative amount of M1 in urine | absolute | uncovered | 0 |
| `Aurine_gli_m2` | the cumulative amount of M2 in urine | absolute | uncovered | 0 |
| `Aurine_gli_m1_m2` | the cumulative amount of M1 and M2 in urine | absolute | uncovered | 0 |
| `Afeces_gli` | the cumulative amount of glimepiride in feces | absolute | uncovered | 0 |
| `Afeces_gli_m1` | the cumulative amount of M1 in feces | absolute | uncovered | 0 |
| `Afeces_gli_m2` | the cumulative amount of M2 in feces | absolute | uncovered | 0 |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `route` | `PO` | calibrated | 502 |
| `route` | `IV` | calibrated | 106 |
| `health` | `HEALTHY` | calibrated | 530 |
| `health` | `T2DM` | calibrated | 78 |
| `dosing` | `SINGLE` | calibrated | 595 |
| `dosing` | `CONSTANT_INFUSION` | calibrated | 13 |
| `genotype` | `CYP2C9_1_1` | calibrated | 52 |
| `genotype` | `CYP2C9_1_2` | calibrated | 11 |
| `genotype` | `CYP2C9_1_3` | calibrated | 55 |
| `genotype` | `CYP2C9_3_3` | calibrated | 24 |

Beyond the metadata: the training data of the fit PK: single oral doses of 0.5 to 8 mg glimepiride (tablet, the capsule of the 14C study), intravenous doses of 0.25 to 1.5 mg glimepiride and 1.5 mg of M1, in healthy adults and patients with type 2 diabetes of normal weight; the genotypes *1/*1, *1/*2, *1/*3 and *3/*3 (*3/*3 two single subjects, Lee2012 and Wang2005); hypertension is a health of the training selection without data (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | 67.11 | >= 70 | no |

Inputs, the simulated covariates of the subjects and the doses of 62 of the 62 decisive mappings against the ones their studies report:

| Input | Mappings | Simulated | Equivalent | In range | Differ | Not reported |
| --- | --- | --- | --- | --- | --- | --- |
| `BW` | 62 | 60 to 78 kg | 43 | 0 | 0 | 19 |
| `HEIGHT` | 62 | 163 to 176 cm | 27 | 0 | 0 | 35 |
| `PODOSE_gli` (dose) | 46 | 0.5 to 8 mg | 46 | 0 | 0 | 0 |

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 644 | 1.5e-05 | passed |
| second integration method | `numerical_solver_error` | 644 | 1.8e-05 | passed |
| setup of the simulations | `use_error` | 644 |  | passed |

## dose: Repeated oral doses

**Question:** Which plasma concentration of glimepiride follows at the steady state of repeated oral doses of 1 to 4 mg in healthy adults and patients with type 2 diabetes?

**Verdict:** not supported, decided on the validation evidence, level C2, model risk low (influence medium, consequence low), 41 of 43 decisive points evaluable (minimum 5).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | covered | 41 |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `route` | `PO` | validated | 41 |
| `dosing` | `MULTIPLE` | validated | 41 |
| `health` | `HEALTHY` | validated | 15 |
| `health` | `T2DM` | validated | 26 |
| `coadministration` | `NONE` | validated | 41 |

Beyond the metadata: repeated oral doses of 1 to 4 mg within the single doses of the training (0.5 to 8 mg), the plasma over a dosing interval at steady state; validated on 4 mg once daily for 7 days in healthy men (Kim2017) and on 2 mg once daily and 1 mg twice daily for 4 weeks in patients with type 2 diabetes (Matsuki2007); single doses have no held-out data and are the description (`describe`) (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | 39.02 | >= 70 | no |

Temporal validation: no decisive study was collected after its fit (2 collected before).

Inputs, the simulated covariates of the subjects and the doses of 3 of the 3 decisive mappings against the ones their studies report:

| Input | Mappings | Simulated | Equivalent | In range | Differ | Not reported |
| --- | --- | --- | --- | --- | --- | --- |
| `BW` | 3 | 60 to 68.8 kg | 1 | 0 | 0 | 2 |
| `HEIGHT` | 3 | 176 cm | 0 | 0 | 0 | 3 |
| `PODOSE_gli` (dose) | 3 | 1 to 4 mg | 3 | 0 | 0 | 0 |

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 43 | 9.5e-07 | passed |
| second integration method | `numerical_solver_error` | 43 | 1.7e-06 | passed |
| setup of the simulations | `use_error` | 43 |  | passed |

## renal: Renal impairment

**Question:** Which plasma concentrations of glimepiride, M1 and M2 and which urinary excretion of M1 and M2 follow from a single oral dose in patients with type 2 diabetes and impaired renal function?

**Verdict:** not supported, decided on the validation evidence, level C3, model risk medium (influence medium, consequence medium), 51 of 54 decisive points evaluable (minimum 10).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | covered | 10 |
| `Carm_gli_m1` | the plasma concentration of hydroxy-glimepiride (M1) | absolute | covered | 18 |
| `Carm_gli_m2` | the plasma concentration of carboxy-glimepiride (M2) | absolute | covered | 20 |
| `Aurine_gli_m1_m2` | the cumulative amount of M1 and M2 in urine | absolute | covered | 3 |
| `m1_m2_auc_ratio` | the AUC of M1 and M2 in renal impairment over the AUC with a normal renal function | ratio, no pairing declared | n/a | n/a |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `route` | `PO` | validated | 51 |
| `dosing` | `SINGLE` | validated | 51 |
| `health` | `T2DM_RENAL_IMPAIRMENT` | validated | 51 |

Beyond the metadata: a single oral dose of 3 mg in type 2 diabetes with diabetic nephropathy, creatinine clearance 9.4 to 77.7 ml/min (the groups of Rosenkranz1996a); validated on the urinary recovery of M1+M2 of the three groups (one value each) and the serum of two patients, one with a normal creatinine clearance (S2) and one below 20 ml/min (S1), whose glimepiride is a limitation; renal impairment without diabetes and repeated doses are not claimed (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | 54.9 | >= 80 | no |
| `GMFE` | 2.249 | <= 1.5 | no |

Temporal validation: no decisive study was collected after its fit (1 collected before).

Inputs, the simulated covariates of the subjects and the doses of 8 of the 8 decisive mappings against the ones their studies report:

| Input | Mappings | Simulated | Equivalent | In range | Differ | Not reported |
| --- | --- | --- | --- | --- | --- | --- |
| `BW` | 8 | 71.4 kg | 8 | 0 | 0 | 0 |
| `HEIGHT` | 8 | 163 cm | 0 | 0 | 0 | 8 |
| `PODOSE_gli` (dose) | 8 | 3 mg | 8 | 0 | 0 | 0 |

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 54 | 2.1e-06 | passed |
| second integration method | `numerical_solver_error` | 54 | 1.9e-06 | passed |
| setup of the simulations | `use_error` | 54 |  | passed |

## obesity: Obesity

**Question:** Which plasma concentrations of glimepiride, M1 and M2 and which urinary excretion of M1 and M2 follow from a single oral dose in obese patients with type 2 diabetes?

**Verdict:** not supported, decided on the validation evidence, level C3, model risk low (influence medium, consequence low), 63 of 68 decisive points evaluable (minimum 5).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | covered | 17 |
| `Carm_gli_m1` | the plasma concentration of hydroxy-glimepiride (M1) | absolute | covered | 17 |
| `Carm_gli_m2` | the plasma concentration of carboxy-glimepiride (M2) | absolute | covered | 17 |
| `Aurine_gli_m1` | the cumulative amount of M1 in urine | absolute | covered | 6 |
| `Aurine_gli_m2` | the cumulative amount of M2 in urine | absolute | covered | 6 |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `route` | `PO` | validated | 63 |
| `dosing` | `SINGLE` | validated | 63 |
| `health` | `OBESE` | validated | 63 |

Beyond the metadata: a single oral dose of 8 mg, body weights of 72 to 130 kg (the organs of the library scale with the fat-free mass); validated on the morbidly obese group of Shukla2004 only (n=14, mean 130 kg, patients with type 2 diabetes), the normal weight group (72.2 kg) is training data; the body weights of the scan beyond 130 kg (to 170 kg) and between the groups are not validated (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | 65.08 | >= 70 | no |

Temporal validation: no decisive study was collected after its fit (1 collected before).

Inputs, the simulated covariates of the subjects and the doses of 5 of the 5 decisive mappings against the ones their studies report:

| Input | Mappings | Simulated | Equivalent | In range | Differ | Not reported |
| --- | --- | --- | --- | --- | --- | --- |
| `BW` | 5 | 130 kg | 5 | 0 | 0 | 0 |
| `HEIGHT` | 5 | 176 cm | 0 | 0 | 0 | 5 |
| `PODOSE_gli` (dose) | 5 | 8 mg | 5 | 0 | 0 | 0 |

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 68 | 1.1e-06 | passed |
| second integration method | `numerical_solver_error` | 68 | 1.4e-06 | passed |
| setup of the simulations | `use_error` | 68 |  | passed |

## interaction: Coadministration without an interaction

**Question:** Does the model predict the pharmacokinetics of glimepiride with coadministered gemigliptin or rosuvastatin without an interaction?

**Verdict:** not supported, decided on the validation evidence, level C3, model risk medium (influence medium, consequence medium), 41 of 43 decisive points evaluable (minimum 10).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | covered | 28 |
| `Carm_gli_m1` | the plasma concentration of hydroxy-glimepiride (M1) | absolute | covered | 13 |
| `gli_auc_ratio` | the AUC of glimepiride with the coadministered drug over the AUC without it | ratio, no pairing declared | n/a | n/a |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `route` | `PO` | validated | 41 |
| `health` | `HEALTHY` | validated | 41 |
| `coadministration` | `GEMIGLIPTIN` | validated | 26 |
| `coadministration` | `ROSUVASTATIN` | validated | 15 |

Beyond the metadata: 4 mg glimepiride with drugs which do not act on CYP2C9: a single dose on day 7 of gemigliptin 50 mg once daily (Choi2014) and 4 mg once daily for 7 days with rosuvastatin 20 mg once daily (Kim2017), healthy men; inhibitors and inducers of CYP2C9 are not claimed, the dapagliflozin arm of Kasichayanula2011c is a limitation (glucose load) (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | 48.78 | >= 80 | no |
| `GMFE` | 2.406 | <= 1.5 | no |

Temporal validation: no decisive study was collected after its fit (2 collected before).

Inputs, the simulated covariates of the subjects and the doses of 3 of the 3 decisive mappings against the ones their studies report:

| Input | Mappings | Simulated | Equivalent | In range | Differ | Not reported |
| --- | --- | --- | --- | --- | --- | --- |
| `BW` | 3 | 68.8 to 70.8 kg | 3 | 0 | 0 | 0 |
| `HEIGHT` | 3 | 176 cm | 2 | 0 | 0 | 1 |
| `PODOSE_gli` (dose) | 3 | 4 mg | 3 | 0 | 0 | 0 |

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 43 | 1.1e-06 | passed |
| second integration method | `numerical_solver_error` | 43 | 1.7e-06 | passed |
| setup of the simulations | `use_error` | 43 |  | passed |

## genotypes: CYP2C9 genotypes without data

**Question:** Which plasma concentration of glimepiride follows from an oral dose for the CYP2C9 genotypes which no study of the model measured?

**Verdict:** insufficient evidence, decided on the validation evidence, level C4, model risk high (influence high, consequence medium), 0 of 0 decisive points evaluable (minimum 20).

| Quantity of interest | Description | Kind | Coverage | Points |
| --- | --- | --- | --- | --- |
| `Carm_gli` | the plasma concentration of glimepiride | absolute | uncovered | 0 |

**Claimed domain:**

| Field | Value | Coverage | Points |
| --- | --- | --- | --- |
| `genotype` | `CYP2C9_2_2` | uncovered | 0 |
| `genotype` | `CYP2C9_2_3` | uncovered | 0 |
| `genotype` | `CYP2C9_1_13` | uncovered | 0 |

Beyond the metadata: the diplotypes of the CYP2C9 analyses and the population scan without data: *2/*2, *2/*3 and the diplotypes of the rare alleles (*8, *11, *13 and others, of which only *1/*13 is a term of the vocabulary), single oral doses within 0.5 to 8 mg (statement, not assessed)

| Acceptance criterion | Value | Limit | Met |
| --- | --- | --- | --- |
| `within_2fold` | n/a | >= 90 | n/a |
| `within_1.5fold` | n/a | >= 70 | n/a |
| `GMFE` | n/a | <= 1.3 | n/a |

Temporal validation: no decisive study was collected after its fit (0 collected before).

| Verification | Factor | Points | Largest difference | Result |
| --- | --- | --- | --- | --- |
| tolerances | `discretization_error` | 0 |  | passed |
| second integration method | `numerical_solver_error` | 0 |  | passed |
| setup of the simulations | `use_error` | 0 |  | passed |

**Extrapolation:** The activity of a diplotype is the mean of the activities of its alleles (`cyp2c9_allele_activity`, in vitro activities of Dai2014 and others, not fitted). The model describes the genotypes of the training with these activities (Lee2012, Niemi2002, Suzuki2006, Wang2005, Yoo2011), so the allele *2 is calibrated in *1/*2 (one group of Niemi2002, 0.5 mg) and *3 in *1/*3 (five studies) and *3/*3 (two single subjects, Lee2012 and Wang2005), and *2/*2 and *2/*3 follow from the same alleles by the same rule; the group *1/*3 of Niemi2002 holds one *2/*3 subject. The rare alleles rest on their in vitro activity alone. No held-out data of a genotype exists.

## Study data

The data of every study with points in the adopted fits, as the simulations read it, and the record of its collection from pkdb_data.

| Study | Points | First collected | Latest collection | Released | pkdb_data | Tables |
| --- | --- | --- | --- | --- | --- | --- |
| Ahmed2016 | 14 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00904` | unknown | 5 as collected |
| Badian1994 | 126 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00907` | unknown | 9 as collected |
| Badian1996 | 45 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00908` | unknown | 13 as collected |
| Choi2014 | 56 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00903` | unknown | 7 as collected |
| FDA1995 | 6 | 2024-12-05 (git) | 2026-10-25 | 2024-12-06 `PKDB00946` | unknown | 8 as collected |
| Helmy2013 | 75 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00905` | unknown | 7 as collected |
| Kasichayanula2011c | 26 | 2024-11-29 (git) | 2026-10-25 | 2024-11-13 `PKDB00924` | unknown | 7 as collected |
| Kim2017 | 30 | 2024-12-02 (git) | 2026-10-25 | 2024-12-06 `PKDB00947` | unknown | 9 as collected |
| Lee2012 | 36 | 2024-10-18 (git) | 2026-10-25 | 2024-12-06 `PKDB00948` | unknown | 7 as collected |
| Lehr1990 | 38 | 2024-10-18 (git) | 2026-10-25 | 2024-12-06 `PKDB00949` | unknown | 5 as collected |
| Liu2010 | 60 | 2024-11-28 (git) | 2026-10-25 | 2024-12-06 `PKDB00950` | unknown | 6 as collected |
| Malerczyk1994 | 104 | 2024-10-18 (git) | 2026-10-25 | 2024-10-11 `PKDB00906` | unknown | 8 as collected |
| Matsuki2007 | 28 | 2024-11-26 (git) | 2026-10-25 | 2024-12-06 `PKDB00951` | unknown | 9 as collected |
| Niemi2002 | 36 | 2024-11-26 (git) | 2026-10-25 | 2024-12-06 `PKDB00952` | unknown | 7 as collected |
| Ratheiser1993 | 14 | 2025-07-26 (git) | 2026-10-25 | 2025-08-11 `PKDB01022` | unknown | 6 as collected |
| Rosenkranz1996a | 63 | 2024-12-05 (git) | 2026-10-25 | 2024-12-13 `PKDB00954` | unknown | 9 as collected |
| Shukla2004 | 136 | 2024-11-28 (git) | 2026-10-25 | 2024-12-13 `PKDB00955` | unknown | 7 as collected |
| Suzuki2006 | 18 | 2024-12-10 (git) | 2026-10-25 | 2024-12-13 `PKDB00956` | unknown | 6 as collected |
| Wang2005 | 39 | 2024-11-28 (git) | 2026-10-25 | 2024-12-13 `PKDB00957` | unknown | 5 as collected |
| Yoo2011 | 24 | 2024-11-28 (git) | 2026-10-25 | 2024-12-13 `PKDB00958` | unknown | 4 as collected |

## Battery of the variants

The variants of the model are checked without data, the same for every context of use; a failed check makes every context not verified.

| Check | Factor | Cases | Largest deviation | Result |
| --- | --- | --- | --- | --- |
| dose states of the model | `use_error` | 2 |  | passed |
| mass balance | `numerical_code_verification` | 12 | 5.6e-15 | passed |
| non-negativity | `numerical_code_verification` | 330 | 3e-31 | passed |
| zero dose | `numerical_code_verification` | 330 | 0 | passed |
| steady state | `numerical_code_verification` | 326 | 0 | passed |
| superposition | `numerical_code_verification` | 10 | 5.8e-06 | passed |
| plausibility of the values | `use_error` | 1637 |  | passed |
| rebuild | `software_quality_assurance` | 4 |  | passed |
