# Glimepiride body model

Model `glimepiride_body`, SBML Level 3 Version 2, read from glimepiride\_body\_flat.xml, written by sbmlode 0.3.0.

Physiologically based pharmacokinetic (PBPK) model glimepiride (body model)

A digital twin in the form of a whole-body physiologically based pharmacokinetic (PBPK) model of glimepiride was developed to systematically evaluate the influence of patient-specific factors on drug disposition. Based on curated data from 20 clinical studies, the model simulates the absorption, distribution, metabolism and excretion (ADME) of the drug while accounting for variability in renal and hepatic function, CYP2C9 genetic variants and bodyweight. The model is implemented in the Systems Biology Markup Language (SBML) standard and simulations are performed using scripts that utilise the libRoadRunner library to run simulations and generate results. Here, we demonstrate the computational reproducibility of the key findings from the primary publication, thereby verifying the consistency and reproducibility of the model implementation with the published results.

How to cite

To cite the model repository

Elias, M., &amp; König, M. (2025). Physiologically based pharmacokinetic (PBPK) model of glimepiride.

Zenodo. https://doi.org/10.5281/zenodo.14628700

To cite the main publication

Elias, M., &amp; König, M. (2025). A Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment.

Front. Pharmacol. 16:1686415. doi:10.3389/fphar.2025.1686415

To cite the reproducibility publication

Elias, M., &amp; König, M. (2025). Reproducibility of a Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment

Physiome. 2025 October (accepted) doi:10.36903/physiome.28379193

License

Source Code: MIT

Documentation: CC BY-SA 4.0

Models: CC BY-SA 4.0

Comments

gli can be applied po and iv, bioavailability 100% =&gt; fraction absorbed \~100% \[Badian1994\]

gli (glimepiride), m1, m2 are circulating in plasma

m1 and m2 are excreted in urine (m1+m2 \~ 54% \[Badian1994\]; \~50% \[Malerczyk1994\] m1 \~38% \[Badian1994\], m2 \~16% \[Badian1994\]); CL is affected by CLcr \[Rosenkranz1996\]

CYP2C9 has strong effect on gli pharmacokinetics =&gt; likely metabolism gli - cyp2c9 -&gt; m1

m1 -&gt; m2 conversion, after application of m1 \[Badian1996\]

The content of this model has been carefully created in a manual research effort.

Terms of use

Copyright © 2026 Matthias König.

This work is licensed under a Creative Commons Attribution-ShareAlike 4.0 International License.

Redistribution and use of any part of this model, with or without modification, are permitted provided that the following conditions are met:

Redistributions of this SBML file must retain the above copyright notice, this list of conditions and the following disclaimer.

Redistributions in a different form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

This model is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

## Units

| Time | Substance | Extent | Volume | Area | Length |
| --- | --- | --- | --- | --- | --- |
| min | mmol | mmol | l | m<sup>2</sup> | m |

## Compartments

| Symbol | Id | Name | Size | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{Vre}$ | `Vre` | rest of body |  | l |  |
| $\mathrm{Vgu}$ | `Vgu` | gut |  | l |  |
| $\mathrm{Vki}$ | `Vki` | kidney |  | l |  |
| $\mathrm{Vli}$ | `Vli` | liver |  | l |  |
| $\mathrm{Vlu}$ | `Vlu` | lung |  | l |  |
| $\mathrm{Vve}$ | `Vve` | venous blood |  | l |  |
| $\mathrm{Var}$ | `Var` | arterial blood |  | l |  |
| $\mathrm{Vurine}$ | `Vurine` | urine | $1$ | l | ✓ |
| $\mathrm{Vfeces}$ | `Vfeces` | feces | $1$ | l | ✓ |
| $\mathrm{Vstomach}$ | `Vstomach` | stomach | $1$ | l | ✓ |
| $\mathrm{Vpo}$ | `Vpo` | portal plasma |  | l |  |
| $\mathrm{Vhv}$ | `Vhv` | hepatic venous plasma |  | l |  |
| $\mathrm{Vki}_{\mathrm{tissue}}$ | `Vki_tissue` | ki tissue |  | l |  |
| $\mathrm{Vki}_{\mathrm{plasma}}$ | `Vki_plasma` | ki plasma |  | l |  |
| $\mathrm{Vli}_{\mathrm{tissue}}$ | `Vli_tissue` | li tissue |  | l |  |
| $\mathrm{Vli}_{\mathrm{plasma}}$ | `Vli_plasma` | li plasma |  | l |  |
| $\mathrm{Vlu}_{\mathrm{tissue}}$ | `Vlu_tissue` | lu tissue |  | l |  |
| $\mathrm{Vlu}_{\mathrm{plasma}}$ | `Vlu_plasma` | lu plasma |  | l |  |
| $\mathrm{Vgu}_{\mathrm{tissue}}$ | `Vgu_tissue` | gu tissue |  | l |  |
| $\mathrm{Vgu}_{\mathrm{plasma}}$ | `Vgu_plasma` | gu plasma |  | l |  |
| $\mathrm{Vre}_{\mathrm{tissue}}$ | `Vre_tissue` | re tissue |  | l |  |
| $\mathrm{Vre}_{\mathrm{plasma}}$ | `Vre_plasma` | re plasma |  | l |  |
| $\mathrm{GU}_{\mathrm{\_Vstomach}}$ | `GU__Vstomach` | stomach | $1$ | l | ✓ |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{Cki}_{\mathrm{plasma\_gli}}$ | `Cki_plasma_gli` | glimepiride (kidney plasma) | $\mathrm{Vki}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cli}_{\mathrm{plasma\_gli}}$ | `Cli_plasma_gli` | glimepiride (liver plasma) | $\mathrm{Vli}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{plasma\_gli}}$ | `Clu_plasma_gli` | glimepiride (lung plasma) | $\mathrm{Vlu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cgu}_{\mathrm{plasma\_gli}}$ | `Cgu_plasma_gli` | glimepiride (gut plasma) | $\mathrm{Vgu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{plasma\_gli}}$ | `Cre_plasma_gli` | glimepiride (rest plasma) | $\mathrm{Vre}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{gli}}$ | `Car_gli` | glimepiride (arterial blood plasma) | $\mathrm{Var}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{gli}}$ | `Cve_gli` | glimepiride (venous blood plasma) | $\mathrm{Vve}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{gli}}$ | `Cpo_gli` | glimepiride (portal vein plasma) | $\mathrm{Vpo}$ | $0$ | mmol/l | concentration |
| $\mathrm{Chv}_{\mathrm{gli}}$ | `Chv_gli` | glimepiride (hepatic vein plasma) | $\mathrm{Vhv}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{gli}}$ | `Clu_gli` | glimepiride (lung) | $\mathrm{Vlu}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{gli}}$ | `Cre_gli` | glimepiride (rest) | $\mathrm{Vre}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Afeces}_{\mathrm{gli}}$ | `Afeces_gli` | glimepiride (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{Cki}_{\mathrm{plasma\_m1}}$ | `Cki_plasma_m1` | M1 (kidney plasma) | $\mathrm{Vki}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cli}_{\mathrm{plasma\_m1}}$ | `Cli_plasma_m1` | M1 (liver plasma) | $\mathrm{Vli}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{plasma\_m1}}$ | `Clu_plasma_m1` | M1 (lung plasma) | $\mathrm{Vlu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cgu}_{\mathrm{plasma\_m1}}$ | `Cgu_plasma_m1` | M1 (gut plasma) | $\mathrm{Vgu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{plasma\_m1}}$ | `Cre_plasma_m1` | M1 (rest plasma) | $\mathrm{Vre}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{m1}}$ | `Car_m1` | M1 (arterial blood plasma) | $\mathrm{Var}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{m1}}$ | `Cve_m1` | M1 (venous blood plasma) | $\mathrm{Vve}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{m1}}$ | `Cpo_m1` | M1 (portal vein plasma) | $\mathrm{Vpo}$ | $0$ | mmol/l | concentration |
| $\mathrm{Chv}_{\mathrm{m1}}$ | `Chv_m1` | M1 (hepatic vein plasma) | $\mathrm{Vhv}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{m1}}$ | `Clu_m1` | M1 (lung) | $\mathrm{Vlu}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{m1}}$ | `Cre_m1` | M1 (rest) | $\mathrm{Vre}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{m1}}$ | `Aurine_m1` | M1 (urine) | $\mathrm{Vurine}$ |  | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{m1}}$ | `Afeces_m1` | M1 (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{Clumen}_{\mathrm{m1}}$ | `Clumen_m1` | M1 (intestinal lumen) | $\mathrm{Vgu}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cki}_{\mathrm{plasma\_m2}}$ | `Cki_plasma_m2` | M2 (kidney plasma) | $\mathrm{Vki}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cli}_{\mathrm{plasma\_m2}}$ | `Cli_plasma_m2` | M2 (liver plasma) | $\mathrm{Vli}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{plasma\_m2}}$ | `Clu_plasma_m2` | M2 (lung plasma) | $\mathrm{Vlu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cgu}_{\mathrm{plasma\_m2}}$ | `Cgu_plasma_m2` | M2 (gut plasma) | $\mathrm{Vgu}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{plasma\_m2}}$ | `Cre_plasma_m2` | M2 (rest plasma) | $\mathrm{Vre}_{\mathrm{plasma}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{m2}}$ | `Car_m2` | M2 (arterial blood plasma) | $\mathrm{Var}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{m2}}$ | `Cve_m2` | M2 (venous blood plasma) | $\mathrm{Vve}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{m2}}$ | `Cpo_m2` | M2 (portal vein plasma) | $\mathrm{Vpo}$ | $0$ | mmol/l | concentration |
| $\mathrm{Chv}_{\mathrm{m2}}$ | `Chv_m2` | M2 (hepatic vein plasma) | $\mathrm{Vhv}$ | $0$ | mmol/l | concentration |
| $\mathrm{Clu}_{\mathrm{m2}}$ | `Clu_m2` | M2 (lung) | $\mathrm{Vlu}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cre}_{\mathrm{m2}}$ | `Cre_m2` | M2 (rest) | $\mathrm{Vre}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{m2}}$ | `Aurine_m2` | M2 (urine) | $\mathrm{Vurine}$ |  | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{m2}}$ | `Afeces_m2` | M2 (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{Clumen}_{\mathrm{m2}}$ | `Clumen_m2` | M2 (intestinal lumen) | $\mathrm{Vgu}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{m1\_m2}}$ | `Cve_m1_m2` | M1 + M2 (plasma) | $\mathrm{Vve}$ |  | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{m1\_m2}}$ | `Aurine_m1_m2` | M1 + M2 (urine) | $\mathrm{Vurine}$ |  | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{m1\_m2}}$ | `Afeces_m1_m2` | M1 + M2 (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{LI}_{\mathrm{\_gli}}$ | `LI__gli` | glimepiride (liver) | $\mathrm{Vli}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_m1}}$ | `LI__m1` | M1 (liver) | $\mathrm{Vli}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_m2}}$ | `LI__m2` | M2 (liver) | $\mathrm{Vli}_{\mathrm{tissue}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_gli\_stomach}}$ | `GU__gli_stomach` | glimepiride (stomach) | $\mathrm{GU}_{\mathrm{\_Vstomach}}$ |  | mmol | amount, boundary |
| $\mathrm{GU}_{\mathrm{\_gli\_lumen}}$ | `GU__gli_lumen` | glimepiride (intestines) | $\mathrm{Vgu}$ | $0$ | mmol/l | concentration |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{BW}$ | `BW` | body weight \[kg\] | $75$ | kg | ✓ |
| $\mathrm{BW}_{\mathrm{ref}}$ | `BW_ref` | reference body weight \[kg\] | $75$ | kg | ✓ |
| $\mathrm{HEIGHT}$ | `HEIGHT` | height \[cm\] | $170$ | cm | ✓ |
| $\mathrm{HR}$ | `HR` | heart rate \[1/min\] | $70$ | 1/min | ✓ |
| $\mathrm{HRrest}$ | `HRrest` | heart rate \[1/min\] | $70$ | 1/min | ✓ |
| $\mathrm{BSA}$ | `BSA` | body surface area \[m^2\] |  | m<sup>2</sup> |  |
| $\mathrm{COBW}$ | `COBW` | cardiac output per bodyweight \[ml/s/kg\] | $1.548$ | ml/s/kg | ✓ |
| $f_{\mathrm{cardiac\_function}}$ | `f_cardiac_function` | heart function | $1$ | \- |  |
| $\mathrm{CO}$ | `CO` | cardiac output \[ml/s\] |  | ml/s |  |
| $\mathrm{QC}$ | `QC` | cardiac output \[L/hr\] |  | l/min |  |
| $\mathrm{COHRI}$ | `COHRI` | increase of cardiac output per heartbeat \[ml/min\*min\] | $150$ | ml | ✓ |
| $\mathrm{Fblood}$ | `Fblood` | blood fraction of organ volume | $0.02$ | \- |  |
| $\mathrm{HCT}$ | `HCT` | hematocrit | $0.51$ | \- | ✓ |
| $\mathrm{FVgu}$ | `FVgu` | gut fractional tissue volume | $0.0171$ | l/kg | ✓ |
| $\mathrm{FVki}$ | `FVki` | kidney fractional tissue volume | $0.0044$ | l/kg | ✓ |
| $\mathrm{FVli}$ | `FVli` | liver fractional tissue volume | $0.021$ | l/kg | ✓ |
| $\mathrm{FVlu}$ | `FVlu` | lung fractional tissue volume | $0.0076$ | l/kg | ✓ |
| $\mathrm{FVre}$ | `FVre` | rest of body fractional tissue volume |  | l/kg |  |
| $\mathrm{FVve}$ | `FVve` | venous fractional tissue volume | $0.0514$ | l/kg | ✓ |
| $\mathrm{FVar}$ | `FVar` | arterial fractional tissue volume | $0.0257$ | l/kg | ✓ |
| $\mathrm{FVpo}$ | `FVpo` | portal fractional tissue volume | $0.001$ | l/kg | ✓ |
| $\mathrm{FVhv}$ | `FVhv` | hepatic venous fractional tissue volume | $0.001$ | l/kg | ✓ |
| $\mathrm{FQgu}$ | `FQgu` | gut fractional tissue blood flow | $0.18$ | \- | ✓ |
| $\mathrm{FQki}$ | `FQki` | kidney fractional tissue blood flow | $0.19$ | \- | ✓ |
| $\mathrm{FQh}$ | `FQh` | hepatic (venous side) fractional tissue blood flow | $0.215$ | \- | ✓ |
| $\mathrm{FQlu}$ | `FQlu` | lung fractional tissue blood flow | $1$ | \- | ✓ |
| $\mathrm{FQre}$ | `FQre` | rest of body fractional tissue blood flow |  | \- |  |
| $f_{\mathrm{cirrhosis}}$ | `f_cirrhosis` | severity of cirrhosis \[0, 0.95\] | $0$ | \- | ✓ |
| $f_{\mathrm{shunts}}$ | `f_shunts` | fraction of portal venous blood shunted by the liver |  | \- |  |
| $f_{\mathrm{tissue\_loss}}$ | `f_tissue_loss` | fraction of lost parenchymal liver volume |  | \- |  |
| $\mathrm{PODOSE}_{\mathrm{gli}}$ | `PODOSE_gli` | oral dose gli \[mg\] | $0$ | mg |  |
| $\mathrm{Mr}_{\mathrm{gli}}$ | `Mr_gli` | Molecular weight gli \[g/mole\] | $490.616$ | g/mol | ✓ |
| $\mathrm{ftissue}_{\mathrm{gli}}$ | `ftissue_gli` | tissue distribution gli | $0.0444514975494239$ | l/min | ✓ |
| $\mathrm{Kp}_{\mathrm{gli}}$ | `Kp_gli` | tissue/plasma partition coefficient gli | $0.666515102295663$ | \- | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{gli}}$ | `IVDOSE_gli` | IV bolus dose gli \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{gli}}$ | `ti_gli` | injection time gli \[s\] | $10$ | s | ✓ |
| $\mathrm{Ki}_{\mathrm{gli}}$ | `Ki_gli` | Ki \[1/min\] injection gli |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{gli}}$ | `Ri_gli` | Ri \[mg/min\] rate of infusion gli | $0$ | mg/min | ✓ |
| $\mathrm{cum}_{\mathrm{dose\_gli}}$ | `cum_dose_gli` | Cumulative dose due to infusion gli | $0$ | mg |  |
| $\mathrm{Mr}_{\mathrm{m1}}$ | `Mr_m1` | Molecular weight m1 \[g/mole\] | $506.62$ | g/mol | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{m1}}$ | `IVDOSE_m1` | IV bolus dose m1 \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{m1}}$ | `ti_m1` | injection time m1 \[s\] | $10$ | s | ✓ |
| $\mathrm{Ki}_{\mathrm{m1}}$ | `Ki_m1` | Ki \[1/min\] injection m1 |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{m1}}$ | `Ri_m1` | Ri \[mg/min\] rate of infusion m1 | $0$ | mg/min | ✓ |
| $\mathrm{cum}_{\mathrm{dose\_m1}}$ | `cum_dose_m1` | Cumulative dose due to infusion m1 | $0$ | mg |  |
| $\mathrm{Mr}_{\mathrm{m2}}$ | `Mr_m2` | Molecular weight m2 \[g/mole\] | $520.6$ | g/mol | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{m2}}$ | `IVDOSE_m2` | IV bolus dose m2 \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{m2}}$ | `ti_m2` | injection time m2 \[s\] | $10$ | s | ✓ |
| $\mathrm{Ki}_{\mathrm{m2}}$ | `Ki_m2` | Ki \[1/min\] injection m2 |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{m2}}$ | `Ri_m2` | Ri \[mg/min\] rate of infusion m2 | $0$ | mg/min | ✓ |
| $\mathrm{cum}_{\mathrm{dose\_m2}}$ | `cum_dose_m2` | Cumulative dose due to infusion m2 | $0$ | mg |  |
| $\mathrm{Qgu}$ | `Qgu` | gut blood flow |  | l/min |  |
| $\mathrm{Qki}$ | `Qki` | kidney blood flow |  | l/min |  |
| $\mathrm{Qh}$ | `Qh` | hepatic (venous side) blood flow |  | l/min |  |
| $\mathrm{Qha}$ | `Qha` | hepatic artery blood flow |  | l/min |  |
| $\mathrm{Qlu}$ | `Qlu` | lung blood flow |  | l/min |  |
| $\mathrm{Qre}$ | `Qre` | rest of body blood flow |  | l/min |  |
| $\mathrm{Qpo}$ | `Qpo` | portal blood flow |  | l/min |  |
| $\mathrm{ftissue}_{\mathrm{m1}}$ | `ftissue_m1` | Tissue distribution m1 |  | l/min |  |
| $\mathrm{Kp}_{\mathrm{m1}}$ | `Kp_m1` | Tissue/plasma partition coefficient m1 |  | \- |  |
| $\mathrm{ftissue}_{\mathrm{m2}}$ | `ftissue_m2` | Tissue distribution m2 |  | l/min |  |
| $\mathrm{Kp}_{\mathrm{m2}}$ | `Kp_m2` | Tissue/plasma partition coefficient m2 |  | \- |  |
| $\mathrm{KI}_{\mathrm{\_f\_renal\_function}}$ | `KI__f_renal_function` | renal function | $1$ | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_GFR\_base}}$ | `KI__GFR_base` | glomerular filtration rate (healthy) | $101$ | ml/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_GFR}}$ | `KI__GFR` | glomerular filtration rate |  | ml/min |  |
| $\mathrm{KI}_{\mathrm{\_crcl}}$ | `KI__crcl` | creatinine clearance |  | ml/min |  |
| $\mathrm{KI}_{\mathrm{\_M1EX\_f}}$ | `KI__M1EX_f` | renal clearance of M1 relative to the GFR | $0.595985609129237$ | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_M2EX\_f}}$ | `KI__M2EX_f` | renal clearance of M2 relative to the GFR | $0.400311235899188$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_GLIIM\_k}}$ | `LI__GLIIM_k` | rate glimepiride import | $100$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_GLI2M1\_Vmax}}$ | `LI__GLI2M1_Vmax` | rate glimepiride conversion | $0.00721430264593211$ | mmol/min/l | ✓ |
| $\mathrm{LI}_{\mathrm{\_fu\_gli}}$ | `LI__fu_gli` | fraction unbound glimepiride | $0.005$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_GLI2M1\_Km\_gli}}$ | `LI__GLI2M1_Km_gli` | Km gli | $0.00225$ | mmol/l | ✓ |
| $\mathrm{LI}_{\mathrm{\_f\_cyp2c9}}$ | `LI__f_cyp2c9` | scaling factor CYP2C9 activity | $1$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_M1EX\_k}}$ | `LI__M1EX_k` | rate M1 export | $0.0538897673608325$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M12M2\_k}}$ | `LI__M12M2_k` | rate m1 -&gt; m2 conversion | $0.0209464345316096$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M2EX\_k}}$ | `LI__M2EX_k` | rate M2 export | $1$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M1BIL\_k}}$ | `LI__M1BIL_k` | rate M1 biliary excretion | $0.00495759263956684$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M2BIL\_k}}$ | `LI__M2BIL_k` | rate M2 biliary excretion | $0.0157486897800933$ | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_F\_gli\_abs}}$ | `GU__F_gli_abs` | fraction absorbed glimepiride | $0.985$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_GLIABS\_k}}$ | `GU__GLIABS_k` | rate of glimepiride absorption | $0.0112790723699065$ | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_MEXC\_k}}$ | `GU__MEXC_k` | rate of the fecal excretion of M1 and M2 | $0.0007$ | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Ka\_dis\_gli}}$ | `GU__Ka_dis_gli` | Ka\_dis \[1/hr\] dissolution glimepiride | $2$ | 1/hr | ✓ |
| $\mathrm{GU}_{\mathrm{\_Mr\_gli}}$ | `GU__Mr_gli` | Molecular weight glimepiride \[g/mole\] | $490.616$ | g/mol | ✓ |
| $\mathrm{GU}_{\mathrm{\_absorption}}$ | `GU__absorption` | absorption glimepiride |  | mmol/min |  |

## Initial assignments and assignment rules

The initial assignments set the values at $t = 0$:

$$
\begin{aligned}
\mathrm{Afeces}_{\mathrm{gli}} &= 0 \cdot \mathrm{Vfeces} \\[1ex]
\mathrm{Aurine}_{\mathrm{m1}} &= 0 \cdot \mathrm{Vurine} \\[1ex]
\mathrm{Afeces}_{\mathrm{m1}} &= 0 \cdot \mathrm{Vfeces} \\[1ex]
\mathrm{Aurine}_{\mathrm{m2}} &= 0 \cdot \mathrm{Vurine} \\[1ex]
\mathrm{Afeces}_{\mathrm{m2}} &= 0 \cdot \mathrm{Vfeces} \\[1ex]
\mathrm{GU}_{\mathrm{\_gli\_stomach}} &= 0 \cdot \mathrm{GU}_{\mathrm{\_Vstomach}}
\end{aligned}
$$

The assignment rules hold at every time $t$:

$$
\begin{aligned}
f_{\mathrm{shunts}} &= f_{\mathrm{cirrhosis}} \\[1ex]
f_{\mathrm{tissue\_loss}} &= f_{\mathrm{cirrhosis}} \\[1ex]
\mathrm{FVre} &= 1 - \mathrm{FVgu} - \mathrm{FVki} - \mathrm{FVli} \\
&\quad {} - \mathrm{FVlu} - \mathrm{FVve} - \mathrm{FVar} \\[1ex]
\mathrm{FQre} &= 1 - \mathrm{FQki} - \mathrm{FQh} \\[1ex]
\mathrm{BSA} &= 0.024265 \cdot \mathopen{}\left(\frac{\mathrm{BW}}{1}\right)^{0.5378} \cdot \mathopen{}\left(\frac{\mathrm{HEIGHT}}{1}\right)^{0.3964} \\[1ex]
\mathrm{CO} &= f_{\mathrm{cardiac\_function}} \cdot \mathrm{BW} \cdot \mathrm{COBW} + \frac{\mathopen{}\left(\mathrm{HR} - \mathrm{HRrest}\right) \cdot \mathrm{COHRI}}{60} \\[1ex]
\mathrm{QC} &= \frac{\mathrm{CO}}{1000} \cdot 60 \\[1ex]
\mathrm{Vgu} &= \mathrm{BW} \cdot \mathrm{FVgu} \\[1ex]
\mathrm{Vki} &= \mathrm{BW} \cdot \mathrm{FVki} \\[1ex]
\mathrm{Vli} &= \mathrm{BW} \cdot \mathrm{FVli} \\[1ex]
\mathrm{Vlu} &= \mathrm{BW} \cdot \mathrm{FVlu} \\[1ex]
\mathrm{Vre} &= \mathrm{BW} \cdot \mathrm{FVre} \\[1ex]
\mathrm{Vve} &= \mathrm{BW} \cdot \mathrm{FVve} - \frac{\mathrm{FVve}}{\mathrm{FVar} + \mathrm{FVve}} \cdot \mathrm{BW} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{FVve} - \mathrm{FVar}\right) \\[1ex]
\mathrm{Var} &= \mathrm{BW} \cdot \mathrm{FVar} - \frac{\mathrm{FVar}}{\mathrm{FVar} + \mathrm{FVve}} \cdot \mathrm{BW} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{FVve} - \mathrm{FVar}\right) \\[1ex]
\mathrm{Vpo} &= \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathopen{}\left(\mathrm{BW} \cdot \mathrm{FVpo} - \frac{\mathrm{FVpo}}{\mathrm{FVar} + \mathrm{FVve} + \mathrm{FVpo} + \mathrm{FVhv}} \cdot \mathrm{BW} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{FVar} - \mathrm{FVve} - \mathrm{FVpo} - \mathrm{FVhv}\right)\right) \\[1ex]
\mathrm{Vhv} &= \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathopen{}\left(\mathrm{BW} \cdot \mathrm{FVhv} - \frac{\mathrm{FVhv}}{\mathrm{FVar} + \mathrm{FVve} + \mathrm{FVpo} + \mathrm{FVhv}} \cdot \mathrm{BW} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{FVar} - \mathrm{FVve} - \mathrm{FVpo} - \mathrm{FVhv}\right)\right) \\[1ex]
\mathrm{Qgu} &= \mathrm{QC} \cdot \mathrm{FQgu} \\[1ex]
\mathrm{Qki} &= \mathrm{QC} \cdot \mathrm{FQki} \\[1ex]
\mathrm{Qh} &= \mathrm{QC} \cdot \mathrm{FQh} \\[1ex]
\mathrm{Qha} &= \mathrm{Qh} - \mathrm{Qgu} \\[1ex]
\mathrm{Qlu} &= \mathrm{QC} \cdot \mathrm{FQlu} \\[1ex]
\mathrm{Qre} &= \mathrm{QC} \cdot \mathrm{FQre} \\[1ex]
\mathrm{Qpo} &= \mathrm{Qgu} \\[1ex]
\mathrm{Vki}_{\mathrm{plasma}} &= \mathrm{Vki} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vki}_{\mathrm{tissue}} &= \mathrm{Vki} \cdot \mathopen{}\left(1 - \mathrm{Fblood}\right) \\[1ex]
\mathrm{Vli}_{\mathrm{plasma}} &= \mathrm{Vli} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vli}_{\mathrm{tissue}} &= \mathrm{Vli} \cdot \mathopen{}\left(1 - f_{\mathrm{tissue\_loss}}\right) \cdot \mathopen{}\left(1 - \mathrm{Fblood}\right) \\[1ex]
\mathrm{Vlu}_{\mathrm{plasma}} &= \mathrm{Vlu} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vlu}_{\mathrm{tissue}} &= \mathrm{Vlu} \cdot \mathopen{}\left(1 - \mathrm{Fblood}\right) \\[1ex]
\mathrm{Vgu}_{\mathrm{plasma}} &= \mathrm{Vgu} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vgu}_{\mathrm{tissue}} &= \mathrm{Vgu} \cdot \mathopen{}\left(1 - \mathrm{Fblood}\right) \\[1ex]
\mathrm{Vre}_{\mathrm{plasma}} &= \mathrm{Vre} \cdot \mathrm{Fblood} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vre}_{\mathrm{tissue}} &= \mathrm{Vre} \cdot \mathopen{}\left(1 - \mathrm{Fblood}\right) \\[1ex]
\mathrm{Ki}_{\mathrm{gli}} &= \frac{0.693}{\mathrm{ti}_{\mathrm{gli}}} \cdot 60 \\[1ex]
\mathrm{Ki}_{\mathrm{m1}} &= \frac{0.693}{\mathrm{ti}_{\mathrm{m1}}} \cdot 60 \\[1ex]
\mathrm{Ki}_{\mathrm{m2}} &= \frac{0.693}{\mathrm{ti}_{\mathrm{m2}}} \cdot 60 \\[1ex]
\mathrm{Cve}_{\mathrm{m1\_m2}} &= \mathrm{Cve}_{\mathrm{m1}} + \mathrm{Cve}_{\mathrm{m2}} \\[1ex]
\mathrm{Aurine}_{\mathrm{m1\_m2}} &= \mathrm{Aurine}_{\mathrm{m1}} + \mathrm{Aurine}_{\mathrm{m2}} \\[1ex]
\mathrm{Afeces}_{\mathrm{m1\_m2}} &= \mathrm{Afeces}_{\mathrm{m1}} + \mathrm{Afeces}_{\mathrm{m2}} \\[1ex]
\mathrm{ftissue}_{\mathrm{m1}} &= \mathrm{ftissue}_{\mathrm{gli}} \\[1ex]
\mathrm{Kp}_{\mathrm{m1}} &= \mathrm{Kp}_{\mathrm{gli}} \\[1ex]
\mathrm{ftissue}_{\mathrm{m2}} &= \mathrm{ftissue}_{\mathrm{gli}} \\[1ex]
\mathrm{Kp}_{\mathrm{m2}} &= \mathrm{Kp}_{\mathrm{gli}} \\[1ex]
\mathrm{KI}_{\mathrm{\_GFR}} &= \mathrm{KI}_{\mathrm{\_f\_renal\_function}} \cdot \mathrm{KI}_{\mathrm{\_GFR\_base}} \\[1ex]
\mathrm{KI}_{\mathrm{\_crcl}} &= \mathrm{KI}_{\mathrm{\_GFR}} \\[1ex]
\mathrm{GU}_{\mathrm{\_absorption}} &= \mathrm{GU}_{\mathrm{\_GLIABS\_k}} \cdot \mathrm{Vgu} \cdot \mathrm{GU}_{\mathrm{\_gli\_lumen}}
\end{aligned}
$$

## Reactions

| Rate | Id | Name | Equation |
| --- | --- | --- | --- |
| $v_{\mathrm{transport\_lu\_gli}}$ | `transport_lu_gli` | transport glimepiride | $\mathrm{Clu}_{\mathrm{plasma\_gli}} \rightleftharpoons \mathrm{Clu}_{\mathrm{gli}}$ |
| $v_{\mathrm{transport\_re\_gli}}$ | `transport_re_gli` | transport glimepiride | $\mathrm{Cre}_{\mathrm{plasma\_gli}} \rightleftharpoons \mathrm{Cre}_{\mathrm{gli}}$ |
| $v_{\mathrm{iv\_gli}}$ | `iv_gli` | iv glimepiride | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_ar\_ki\_gli}}$ | `Flow_ar_ki_gli` | inflow kidney glimepiride | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Cki}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_ki\_ve\_gli}}$ | `Flow_ki_ve_gli` | outflow kidney glimepiride | $\mathrm{Cki}_{\mathrm{plasma\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_arli\_li\_gli}}$ | `Flow_arli_li_gli` | arterial inflow liver glimepiride | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_arli\_hv\_gli}}$ | `Flow_arli_hv_gli` | flow arterial shunts | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Chv}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_po\_li\_gli}}$ | `Flow_po_li_gli` | outflow po glimepiride | $\mathrm{Cpo}_{\mathrm{gli}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_po\_hv\_gli}}$ | `Flow_po_hv_gli` | flow portal shunts | $\mathrm{Cpo}_{\mathrm{gli}} \longrightarrow \mathrm{Chv}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_li\_hv\_gli}}$ | `Flow_li_hv_gli` | outflow liver glimepiride | $\mathrm{Cli}_{\mathrm{plasma\_gli}} \longrightarrow \mathrm{Chv}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_hv\_ve\_gli}}$ | `Flow_hv_ve_gli` | outflow hepatic vein glimepiride | $\mathrm{Chv}_{\mathrm{gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_ve\_lu\_gli}}$ | `Flow_ve_lu_gli` | inflow lung glimepiride | $\mathrm{Cve}_{\mathrm{gli}} \longrightarrow \mathrm{Clu}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_lu\_ar\_gli}}$ | `Flow_lu_ar_gli` | outflow lung glimepiride | $\mathrm{Clu}_{\mathrm{plasma\_gli}} \longrightarrow \mathrm{Car}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_ar\_gu\_gli}}$ | `Flow_ar_gu_gli` | inflow gut glimepiride | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Cgu}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_gu\_po\_gli}}$ | `Flow_gu_po_gli` | outflow gut glimepiride | $\mathrm{Cgu}_{\mathrm{plasma\_gli}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli}}$ |
| $v_{\mathrm{Flow\_ar\_re\_gli}}$ | `Flow_ar_re_gli` | inflow rest glimepiride | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Cre}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{Flow\_re\_ve\_gli}}$ | `Flow_re_ve_gli` | outflow rest glimepiride | $\mathrm{Cre}_{\mathrm{plasma\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |
| $v_{\mathrm{transport\_lu\_m1}}$ | `transport_lu_m1` | transport M1 | $\mathrm{Clu}_{\mathrm{plasma\_m1}} \rightleftharpoons \mathrm{Clu}_{\mathrm{m1}}$ |
| $v_{\mathrm{transport\_re\_m1}}$ | `transport_re_m1` | transport M1 | $\mathrm{Cre}_{\mathrm{plasma\_m1}} \rightleftharpoons \mathrm{Cre}_{\mathrm{m1}}$ |
| $v_{\mathrm{iv\_m1}}$ | `iv_m1` | iv M1 | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_ar\_ki\_m1}}$ | `Flow_ar_ki_m1` | inflow kidney M1 | $\mathrm{Car}_{\mathrm{m1}} \longrightarrow \mathrm{Cki}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_ki\_ve\_m1}}$ | `Flow_ki_ve_m1` | outflow kidney M1 | $\mathrm{Cki}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_arli\_li\_m1}}$ | `Flow_arli_li_m1` | arterial inflow liver M1 | $\mathrm{Car}_{\mathrm{m1}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_arli\_hv\_m1}}$ | `Flow_arli_hv_m1` | flow arterial shunts | $\mathrm{Car}_{\mathrm{m1}} \longrightarrow \mathrm{Chv}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_po\_li\_m1}}$ | `Flow_po_li_m1` | outflow po M1 | $\mathrm{Cpo}_{\mathrm{m1}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_po\_hv\_m1}}$ | `Flow_po_hv_m1` | flow portal shunts | $\mathrm{Cpo}_{\mathrm{m1}} \longrightarrow \mathrm{Chv}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_li\_hv\_m1}}$ | `Flow_li_hv_m1` | outflow liver M1 | $\mathrm{Cli}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Chv}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_hv\_ve\_m1}}$ | `Flow_hv_ve_m1` | outflow hepatic vein M1 | $\mathrm{Chv}_{\mathrm{m1}} \longrightarrow \mathrm{Cve}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_ve\_lu\_m1}}$ | `Flow_ve_lu_m1` | inflow lung M1 | $\mathrm{Cve}_{\mathrm{m1}} \longrightarrow \mathrm{Clu}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_lu\_ar\_m1}}$ | `Flow_lu_ar_m1` | outflow lung M1 | $\mathrm{Clu}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Car}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_ar\_gu\_m1}}$ | `Flow_ar_gu_m1` | inflow gut M1 | $\mathrm{Car}_{\mathrm{m1}} \longrightarrow \mathrm{Cgu}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_gu\_po\_m1}}$ | `Flow_gu_po_m1` | outflow gut M1 | $\mathrm{Cgu}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Cpo}_{\mathrm{m1}}$ |
| $v_{\mathrm{Flow\_ar\_re\_m1}}$ | `Flow_ar_re_m1` | inflow rest M1 | $\mathrm{Car}_{\mathrm{m1}} \longrightarrow \mathrm{Cre}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{Flow\_re\_ve\_m1}}$ | `Flow_re_ve_m1` | outflow rest M1 | $\mathrm{Cre}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{m1}}$ |
| $v_{\mathrm{transport\_lu\_m2}}$ | `transport_lu_m2` | transport M2 | $\mathrm{Clu}_{\mathrm{plasma\_m2}} \rightleftharpoons \mathrm{Clu}_{\mathrm{m2}}$ |
| $v_{\mathrm{transport\_re\_m2}}$ | `transport_re_m2` | transport M2 | $\mathrm{Cre}_{\mathrm{plasma\_m2}} \rightleftharpoons \mathrm{Cre}_{\mathrm{m2}}$ |
| $v_{\mathrm{iv\_m2}}$ | `iv_m2` | iv M2 | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_ar\_ki\_m2}}$ | `Flow_ar_ki_m2` | inflow kidney M2 | $\mathrm{Car}_{\mathrm{m2}} \longrightarrow \mathrm{Cki}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_ki\_ve\_m2}}$ | `Flow_ki_ve_m2` | outflow kidney M2 | $\mathrm{Cki}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_arli\_li\_m2}}$ | `Flow_arli_li_m2` | arterial inflow liver M2 | $\mathrm{Car}_{\mathrm{m2}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_arli\_hv\_m2}}$ | `Flow_arli_hv_m2` | flow arterial shunts | $\mathrm{Car}_{\mathrm{m2}} \longrightarrow \mathrm{Chv}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_po\_li\_m2}}$ | `Flow_po_li_m2` | outflow po M2 | $\mathrm{Cpo}_{\mathrm{m2}} \longrightarrow \mathrm{Cli}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_po\_hv\_m2}}$ | `Flow_po_hv_m2` | flow portal shunts | $\mathrm{Cpo}_{\mathrm{m2}} \longrightarrow \mathrm{Chv}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_li\_hv\_m2}}$ | `Flow_li_hv_m2` | outflow liver M2 | $\mathrm{Cli}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Chv}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_hv\_ve\_m2}}$ | `Flow_hv_ve_m2` | outflow hepatic vein M2 | $\mathrm{Chv}_{\mathrm{m2}} \longrightarrow \mathrm{Cve}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_ve\_lu\_m2}}$ | `Flow_ve_lu_m2` | inflow lung M2 | $\mathrm{Cve}_{\mathrm{m2}} \longrightarrow \mathrm{Clu}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_lu\_ar\_m2}}$ | `Flow_lu_ar_m2` | outflow lung M2 | $\mathrm{Clu}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Car}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_ar\_gu\_m2}}$ | `Flow_ar_gu_m2` | inflow gut M2 | $\mathrm{Car}_{\mathrm{m2}} \longrightarrow \mathrm{Cgu}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_gu\_po\_m2}}$ | `Flow_gu_po_m2` | outflow gut M2 | $\mathrm{Cgu}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Cpo}_{\mathrm{m2}}$ |
| $v_{\mathrm{Flow\_ar\_re\_m2}}$ | `Flow_ar_re_m2` | inflow rest M2 | $\mathrm{Car}_{\mathrm{m2}} \longrightarrow \mathrm{Cre}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{Flow\_re\_ve\_m2}}$ | `Flow_re_ve_m2` | outflow rest M2 | $\mathrm{Cre}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{m2}}$ |
| $v_{\mathrm{KI\_\_M1EX}}$ | `KI__M1EX` | M1 excretion (M1EX) | $\mathrm{Cki}_{\mathrm{plasma\_m1}} \longrightarrow \mathrm{Aurine}_{\mathrm{m1}}$ |
| $v_{\mathrm{KI\_\_M2EX}}$ | `KI__M2EX` | M2 excretion (M2EX) | $\mathrm{Cki}_{\mathrm{plasma\_m2}} \longrightarrow \mathrm{Aurine}_{\mathrm{m2}}$ |
| $v_{\mathrm{LI\_\_GLIIM}}$ | `LI__GLIIM` | glimepiride import | $\mathrm{Cli}_{\mathrm{plasma\_gli}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_gli}}$ |
| $v_{\mathrm{LI\_\_GLI2M1}}$ | `LI__GLI2M1` | glimepiride → M1 (CYP2C9) | $\mathrm{LI}_{\mathrm{\_gli}} \longrightarrow \mathrm{LI}_{\mathrm{\_m1}}$ |
| $v_{\mathrm{LI\_\_M1EX}}$ | `LI__M1EX` | M1 export | $\mathrm{LI}_{\mathrm{\_m1}} \rightleftharpoons \mathrm{Cli}_{\mathrm{plasma\_m1}}$ |
| $v_{\mathrm{LI\_\_M12M2}}$ | `LI__M12M2` | M1 → M2 | $\mathrm{LI}_{\mathrm{\_m1}} \longrightarrow \mathrm{LI}_{\mathrm{\_m2}}$ |
| $v_{\mathrm{LI\_\_M2EX}}$ | `LI__M2EX` | M2 export | $\mathrm{LI}_{\mathrm{\_m2}} \rightleftharpoons \mathrm{Cli}_{\mathrm{plasma\_m2}}$ |
| $v_{\mathrm{LI\_\_M1BIL}}$ | `LI__M1BIL` | M1 biliary excretion | $\mathrm{LI}_{\mathrm{\_m1}} \longrightarrow \mathrm{Clumen}_{\mathrm{m1}}$ |
| $v_{\mathrm{LI\_\_M2BIL}}$ | `LI__M2BIL` | M2 biliary excretion | $\mathrm{LI}_{\mathrm{\_m2}} \longrightarrow \mathrm{Clumen}_{\mathrm{m2}}$ |
| $v_{\mathrm{GU\_\_GLIABS}}$ | `GU__GLIABS` | absorption glimepiride | $\mathrm{GU}_{\mathrm{\_gli\_lumen}} \longrightarrow \mathrm{Cgu}_{\mathrm{plasma\_gli}}$ |
| $v_{\mathrm{GU\_\_GLIEXC}}$ | `GU__GLIEXC` | excretion glimepiride (feces) | $\mathrm{GU}_{\mathrm{\_gli\_lumen}} \longrightarrow \mathrm{Afeces}_{\mathrm{gli}}$ |
| $v_{\mathrm{GU\_\_M1EXC}}$ | `GU__M1EXC` | excretion M1 (feces) | $\mathrm{Clumen}_{\mathrm{m1}} \longrightarrow \mathrm{Afeces}_{\mathrm{m1}}$ |
| $v_{\mathrm{GU\_\_M2EXC}}$ | `GU__M2EXC` | excretion M2 (feces) | $\mathrm{Clumen}_{\mathrm{m2}} \longrightarrow \mathrm{Afeces}_{\mathrm{m2}}$ |
| $v_{\mathrm{GU\_\_dissolution\_gli}}$ | `GU__dissolution_gli` | dissolution glimepiride | $\mathrm{GU}_{\mathrm{\_gli\_stomach}} \longrightarrow \mathrm{GU}_{\mathrm{\_gli\_lumen}}$ |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{transport\_lu\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Clu}_{\mathrm{plasma\_gli}} \cdot \mathrm{Kp}_{\mathrm{gli}} - \mathrm{Clu}_{\mathrm{gli}}\right) \\[1ex]
v_{\mathrm{transport\_re\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Cre}_{\mathrm{plasma\_gli}} \cdot \mathrm{Kp}_{\mathrm{gli}} - \mathrm{Cre}_{\mathrm{gli}}\right) \\[1ex]
v_{\mathrm{iv\_gli}} &= \frac{\mathrm{Ki}_{\mathrm{gli}} \cdot \mathrm{IVDOSE}_{\mathrm{gli}}}{\mathrm{Mr}_{\mathrm{gli}}} \\[1ex]
v_{\mathrm{Flow\_ar\_ki\_gli}} &= \mathrm{Qki} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_ki\_ve\_gli}} &= \mathrm{Qki} \cdot \mathrm{Cki}_{\mathrm{plasma\_gli}} \\[1ex]
v_{\mathrm{Flow\_arli\_li\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_arli\_hv\_gli}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_po\_li\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_po\_hv\_gli}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_li\_hv\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathopen{}\left(\mathrm{Qpo} + \mathrm{Qha}\right) \cdot \mathrm{Cli}_{\mathrm{plasma\_gli}} \\[1ex]
v_{\mathrm{Flow\_hv\_ve\_gli}} &= \mathrm{Qh} \cdot \mathrm{Chv}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_ve\_lu\_gli}} &= \mathrm{Qlu} \cdot \mathrm{Cve}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_lu\_ar\_gli}} &= \mathrm{Qlu} \cdot \mathrm{Clu}_{\mathrm{plasma\_gli}} \\[1ex]
v_{\mathrm{Flow\_ar\_gu\_gli}} &= \mathrm{Qgu} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_gu\_po\_gli}} &= \mathrm{Qgu} \cdot \mathrm{Cgu}_{\mathrm{plasma\_gli}} \\[1ex]
v_{\mathrm{Flow\_ar\_re\_gli}} &= \mathrm{Qre} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{Flow\_re\_ve\_gli}} &= \mathrm{Qre} \cdot \mathrm{Cre}_{\mathrm{plasma\_gli}} \\[1ex]
v_{\mathrm{transport\_lu\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{m1}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Clu}_{\mathrm{plasma\_m1}} \cdot \mathrm{Kp}_{\mathrm{m1}} - \mathrm{Clu}_{\mathrm{m1}}\right) \\[1ex]
v_{\mathrm{transport\_re\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{m1}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Cre}_{\mathrm{plasma\_m1}} \cdot \mathrm{Kp}_{\mathrm{m1}} - \mathrm{Cre}_{\mathrm{m1}}\right) \\[1ex]
v_{\mathrm{iv\_m1}} &= \frac{\mathrm{Ki}_{\mathrm{m1}} \cdot \mathrm{IVDOSE}_{\mathrm{m1}}}{\mathrm{Mr}_{\mathrm{m1}}} \\[1ex]
v_{\mathrm{Flow\_ar\_ki\_m1}} &= \mathrm{Qki} \cdot \mathrm{Car}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_ki\_ve\_m1}} &= \mathrm{Qki} \cdot \mathrm{Cki}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{Flow\_arli\_li\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_arli\_hv\_m1}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_po\_li\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_po\_hv\_m1}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_li\_hv\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathopen{}\left(\mathrm{Qpo} + \mathrm{Qha}\right) \cdot \mathrm{Cli}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{Flow\_hv\_ve\_m1}} &= \mathrm{Qh} \cdot \mathrm{Chv}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_ve\_lu\_m1}} &= \mathrm{Qlu} \cdot \mathrm{Cve}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_lu\_ar\_m1}} &= \mathrm{Qlu} \cdot \mathrm{Clu}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{Flow\_ar\_gu\_m1}} &= \mathrm{Qgu} \cdot \mathrm{Car}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_gu\_po\_m1}} &= \mathrm{Qgu} \cdot \mathrm{Cgu}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{Flow\_ar\_re\_m1}} &= \mathrm{Qre} \cdot \mathrm{Car}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{Flow\_re\_ve\_m1}} &= \mathrm{Qre} \cdot \mathrm{Cre}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{transport\_lu\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{m2}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Clu}_{\mathrm{plasma\_m2}} \cdot \mathrm{Kp}_{\mathrm{m2}} - \mathrm{Clu}_{\mathrm{m2}}\right) \\[1ex]
v_{\mathrm{transport\_re\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{m2}} \cdot \mathrm{BW}}{\mathrm{BW}_{\mathrm{ref}}} \cdot \mathopen{}\left(\mathrm{Cre}_{\mathrm{plasma\_m2}} \cdot \mathrm{Kp}_{\mathrm{m2}} - \mathrm{Cre}_{\mathrm{m2}}\right) \\[1ex]
v_{\mathrm{iv\_m2}} &= \frac{\mathrm{Ki}_{\mathrm{m2}} \cdot \mathrm{IVDOSE}_{\mathrm{m2}}}{\mathrm{Mr}_{\mathrm{m2}}} \\[1ex]
v_{\mathrm{Flow\_ar\_ki\_m2}} &= \mathrm{Qki} \cdot \mathrm{Car}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_ki\_ve\_m2}} &= \mathrm{Qki} \cdot \mathrm{Cki}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{Flow\_arli\_li\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_arli\_hv\_m2}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_po\_li\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_po\_hv\_m2}} &= f_{\mathrm{shunts}} \cdot \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_li\_hv\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunts}}\right) \cdot \mathopen{}\left(\mathrm{Qpo} + \mathrm{Qha}\right) \cdot \mathrm{Cli}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{Flow\_hv\_ve\_m2}} &= \mathrm{Qh} \cdot \mathrm{Chv}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_ve\_lu\_m2}} &= \mathrm{Qlu} \cdot \mathrm{Cve}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_lu\_ar\_m2}} &= \mathrm{Qlu} \cdot \mathrm{Clu}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{Flow\_ar\_gu\_m2}} &= \mathrm{Qgu} \cdot \mathrm{Car}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_gu\_po\_m2}} &= \mathrm{Qgu} \cdot \mathrm{Cgu}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{Flow\_ar\_re\_m2}} &= \mathrm{Qre} \cdot \mathrm{Car}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{Flow\_re\_ve\_m2}} &= \mathrm{Qre} \cdot \mathrm{Cre}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{KI\_\_M1EX}} &= \mathrm{KI}_{\mathrm{\_GFR}} \cdot 0.001 \cdot \mathrm{KI}_{\mathrm{\_M1EX\_f}} \cdot \mathrm{Cki}_{\mathrm{plasma\_m1}} \\[1ex]
v_{\mathrm{KI\_\_M2EX}} &= \mathrm{KI}_{\mathrm{\_GFR}} \cdot 0.001 \cdot \mathrm{KI}_{\mathrm{\_M2EX\_f}} \cdot \mathrm{Cki}_{\mathrm{plasma\_m2}} \\[1ex]
v_{\mathrm{LI\_\_GLIIM}} &= \mathrm{LI}_{\mathrm{\_GLIIM\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathopen{}\left(\mathrm{Cli}_{\mathrm{plasma\_gli}} - \mathrm{LI}_{\mathrm{\_gli}}\right) \\[1ex]
v_{\mathrm{LI\_\_GLI2M1}} &= \frac{\mathrm{LI}_{\mathrm{\_f\_cyp2c9}} \cdot \mathrm{LI}_{\mathrm{\_GLI2M1\_Vmax}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathrm{LI}_{\mathrm{\_fu\_gli}} \cdot \mathrm{LI}_{\mathrm{\_gli}}}{\mathrm{LI}_{\mathrm{\_fu\_gli}} \cdot \mathrm{LI}_{\mathrm{\_gli}} + \mathrm{LI}_{\mathrm{\_GLI2M1\_Km\_gli}}} \\[1ex]
v_{\mathrm{LI\_\_M1EX}} &= \mathrm{LI}_{\mathrm{\_M1EX\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_m1}} - \mathrm{Cli}_{\mathrm{plasma\_m1}}\right) \\[1ex]
v_{\mathrm{LI\_\_M12M2}} &= \mathrm{LI}_{\mathrm{\_M12M2\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathrm{LI}_{\mathrm{\_m1}} \\[1ex]
v_{\mathrm{LI\_\_M2EX}} &= \mathrm{LI}_{\mathrm{\_M2EX\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_m2}} - \mathrm{Cli}_{\mathrm{plasma\_m2}}\right) \\[1ex]
v_{\mathrm{LI\_\_M1BIL}} &= \mathrm{LI}_{\mathrm{\_M1BIL\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathrm{LI}_{\mathrm{\_m1}} \\[1ex]
v_{\mathrm{LI\_\_M2BIL}} &= \mathrm{LI}_{\mathrm{\_M2BIL\_k}} \cdot \mathrm{Vli}_{\mathrm{tissue}} \cdot \mathrm{LI}_{\mathrm{\_m2}} \\[1ex]
v_{\mathrm{GU\_\_GLIABS}} &= \mathrm{GU}_{\mathrm{\_F\_gli\_abs}} \cdot \mathrm{GU}_{\mathrm{\_absorption}} \\[1ex]
v_{\mathrm{GU\_\_GLIEXC}} &= \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_F\_gli\_abs}}\right) \cdot \mathrm{GU}_{\mathrm{\_absorption}} \\[1ex]
v_{\mathrm{GU\_\_M1EXC}} &= \mathrm{GU}_{\mathrm{\_MEXC\_k}} \cdot \mathrm{Vgu} \cdot \mathrm{Clumen}_{\mathrm{m1}} \\[1ex]
v_{\mathrm{GU\_\_M2EXC}} &= \mathrm{GU}_{\mathrm{\_MEXC\_k}} \cdot \mathrm{Vgu} \cdot \mathrm{Clumen}_{\mathrm{m2}} \\[1ex]
v_{\mathrm{GU\_\_dissolution\_gli}} &= \frac{\frac{\mathrm{GU}_{\mathrm{\_Ka\_dis\_gli}}}{60} \cdot \mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{GU}_{\mathrm{\_Mr\_gli}}}
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions and the rate rules:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{Cki}_{\mathrm{plasma\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_ki\_gli}} - v_{\mathrm{Flow\_ki\_ve\_gli}}}{\mathrm{Vki}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cli}_{\mathrm{plasma\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_li\_gli}} + v_{\mathrm{Flow\_po\_li\_gli}} - v_{\mathrm{Flow\_li\_hv\_gli}} - v_{\mathrm{LI\_\_GLIIM}}}{\mathrm{Vli}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{plasma\_gli}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_lu\_gli}} + v_{\mathrm{Flow\_ve\_lu\_gli}} - v_{\mathrm{Flow\_lu\_ar\_gli}}}{\mathrm{Vlu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cgu}_{\mathrm{plasma\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_gu\_gli}} - v_{\mathrm{Flow\_gu\_po\_gli}} + v_{\mathrm{GU\_\_GLIABS}}}{\mathrm{Vgu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{plasma\_gli}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_re\_gli}} + v_{\mathrm{Flow\_ar\_re\_gli}} - v_{\mathrm{Flow\_re\_ve\_gli}}}{\mathrm{Vre}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}} \Bigl( -v_{\mathrm{Flow\_ar\_ki\_gli}} - v_{\mathrm{Flow\_arli\_li\_gli}} - v_{\mathrm{Flow\_arli\_hv\_gli}} + v_{\mathrm{Flow\_lu\_ar\_gli}} \\
&\quad {} - v_{\mathrm{Flow\_ar\_gu\_gli}} - v_{\mathrm{Flow\_ar\_re\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}} \Bigl( v_{\mathrm{iv\_gli}} + v_{\mathrm{Flow\_ki\_ve\_gli}} + v_{\mathrm{Flow\_hv\_ve\_gli}} - v_{\mathrm{Flow\_ve\_lu\_gli}} \\
&\quad {} + v_{\mathrm{Flow\_re\_ve\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{Flow\_po\_li\_gli}} - v_{\mathrm{Flow\_po\_hv\_gli}} + v_{\mathrm{Flow\_gu\_po\_gli}}}{\mathrm{Vpo}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Chv}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_hv\_gli}} + v_{\mathrm{Flow\_po\_hv\_gli}} + v_{\mathrm{Flow\_li\_hv\_gli}} - v_{\mathrm{Flow\_hv\_ve\_gli}}}{\mathrm{Vhv}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_lu\_gli}}}{\mathrm{Vlu}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_re\_gli}}}{\mathrm{Vre}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_GLIEXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cki}_{\mathrm{plasma\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_ki\_m1}} - v_{\mathrm{Flow\_ki\_ve\_m1}} - v_{\mathrm{KI\_\_M1EX}}}{\mathrm{Vki}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cli}_{\mathrm{plasma\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_li\_m1}} + v_{\mathrm{Flow\_po\_li\_m1}} - v_{\mathrm{Flow\_li\_hv\_m1}} + v_{\mathrm{LI\_\_M1EX}}}{\mathrm{Vli}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{plasma\_m1}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_lu\_m1}} + v_{\mathrm{Flow\_ve\_lu\_m1}} - v_{\mathrm{Flow\_lu\_ar\_m1}}}{\mathrm{Vlu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cgu}_{\mathrm{plasma\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_gu\_m1}} - v_{\mathrm{Flow\_gu\_po\_m1}}}{\mathrm{Vgu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{plasma\_m1}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_re\_m1}} + v_{\mathrm{Flow\_ar\_re\_m1}} - v_{\mathrm{Flow\_re\_ve\_m1}}}{\mathrm{Vre}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}} \Bigl( -v_{\mathrm{Flow\_ar\_ki\_m1}} - v_{\mathrm{Flow\_arli\_li\_m1}} - v_{\mathrm{Flow\_arli\_hv\_m1}} + v_{\mathrm{Flow\_lu\_ar\_m1}} \\
&\quad {} - v_{\mathrm{Flow\_ar\_gu\_m1}} - v_{\mathrm{Flow\_ar\_re\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}} \Bigl( v_{\mathrm{iv\_m1}} + v_{\mathrm{Flow\_ki\_ve\_m1}} + v_{\mathrm{Flow\_hv\_ve\_m1}} - v_{\mathrm{Flow\_ve\_lu\_m1}} \\
&\quad {} + v_{\mathrm{Flow\_re\_ve\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{Flow\_po\_li\_m1}} - v_{\mathrm{Flow\_po\_hv\_m1}} + v_{\mathrm{Flow\_gu\_po\_m1}}}{\mathrm{Vpo}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Chv}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_hv\_m1}} + v_{\mathrm{Flow\_po\_hv\_m1}} + v_{\mathrm{Flow\_li\_hv\_m1}} - v_{\mathrm{Flow\_hv\_ve\_m1}}}{\mathrm{Vhv}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_lu\_m1}}}{\mathrm{Vlu}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_re\_m1}}}{\mathrm{Vre}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Aurine}_{\mathrm{m1}}}{\mathrm{d} t} &= v_{\mathrm{KI\_\_M1EX}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{m1}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_M1EXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clumen}_{\mathrm{m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_M1BIL}} - v_{\mathrm{GU\_\_M1EXC}}}{\mathrm{Vgu}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cki}_{\mathrm{plasma\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_ki\_m2}} - v_{\mathrm{Flow\_ki\_ve\_m2}} - v_{\mathrm{KI\_\_M2EX}}}{\mathrm{Vki}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cli}_{\mathrm{plasma\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_li\_m2}} + v_{\mathrm{Flow\_po\_li\_m2}} - v_{\mathrm{Flow\_li\_hv\_m2}} + v_{\mathrm{LI\_\_M2EX}}}{\mathrm{Vli}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{plasma\_m2}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_lu\_m2}} + v_{\mathrm{Flow\_ve\_lu\_m2}} - v_{\mathrm{Flow\_lu\_ar\_m2}}}{\mathrm{Vlu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cgu}_{\mathrm{plasma\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_ar\_gu\_m2}} - v_{\mathrm{Flow\_gu\_po\_m2}}}{\mathrm{Vgu}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{plasma\_m2}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{transport\_re\_m2}} + v_{\mathrm{Flow\_ar\_re\_m2}} - v_{\mathrm{Flow\_re\_ve\_m2}}}{\mathrm{Vre}_{\mathrm{plasma}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}} \Bigl( -v_{\mathrm{Flow\_ar\_ki\_m2}} - v_{\mathrm{Flow\_arli\_li\_m2}} - v_{\mathrm{Flow\_arli\_hv\_m2}} + v_{\mathrm{Flow\_lu\_ar\_m2}} \\
&\quad {} - v_{\mathrm{Flow\_ar\_gu\_m2}} - v_{\mathrm{Flow\_ar\_re\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}} \Bigl( v_{\mathrm{iv\_m2}} + v_{\mathrm{Flow\_ki\_ve\_m2}} + v_{\mathrm{Flow\_hv\_ve\_m2}} - v_{\mathrm{Flow\_ve\_lu\_m2}} \\
&\quad {} + v_{\mathrm{Flow\_re\_ve\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{Flow\_po\_li\_m2}} - v_{\mathrm{Flow\_po\_hv\_m2}} + v_{\mathrm{Flow\_gu\_po\_m2}}}{\mathrm{Vpo}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Chv}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{Flow\_arli\_hv\_m2}} + v_{\mathrm{Flow\_po\_hv\_m2}} + v_{\mathrm{Flow\_li\_hv\_m2}} - v_{\mathrm{Flow\_hv\_ve\_m2}}}{\mathrm{Vhv}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clu}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_lu\_m2}}}{\mathrm{Vlu}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cre}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{transport\_re\_m2}}}{\mathrm{Vre}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Aurine}_{\mathrm{m2}}}{\mathrm{d} t} &= v_{\mathrm{KI\_\_M2EX}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{m2}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_M2EXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Clumen}_{\mathrm{m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_M2BIL}} - v_{\mathrm{GU\_\_M2EXC}}}{\mathrm{Vgu}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_GLIIM}} - v_{\mathrm{LI\_\_GLI2M1}}}{\mathrm{Vli}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_GLI2M1}} - v_{\mathrm{LI\_\_M1EX}} - v_{\mathrm{LI\_\_M12M2}} - v_{\mathrm{LI\_\_M1BIL}}}{\mathrm{Vli}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_M12M2}} - v_{\mathrm{LI\_\_M2EX}} - v_{\mathrm{LI\_\_M2BIL}}}{\mathrm{Vli}_{\mathrm{tissue}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_gli\_lumen}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_GLIABS}} - v_{\mathrm{GU\_\_GLIEXC}} + v_{\mathrm{GU\_\_dissolution\_gli}}}{\mathrm{Vgu}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{d} t} &= -v_{\mathrm{GU\_\_dissolution\_gli}} \cdot \mathrm{GU}_{\mathrm{\_Mr\_gli}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{gli}}}{\mathrm{d} t} &= -v_{\mathrm{iv\_gli}} \cdot \mathrm{Mr}_{\mathrm{gli}} + \mathrm{Ri}_{\mathrm{gli}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{cum}_{\mathrm{dose\_gli}}}{\mathrm{d} t} &= \mathrm{Ri}_{\mathrm{gli}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{m1}}}{\mathrm{d} t} &= -v_{\mathrm{iv\_m1}} \cdot \mathrm{Mr}_{\mathrm{m1}} + \mathrm{Ri}_{\mathrm{m1}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{cum}_{\mathrm{dose\_m1}}}{\mathrm{d} t} &= \mathrm{Ri}_{\mathrm{m1}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{m2}}}{\mathrm{d} t} &= -v_{\mathrm{iv\_m2}} \cdot \mathrm{Mr}_{\mathrm{m2}} + \mathrm{Ri}_{\mathrm{m2}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{cum}_{\mathrm{dose\_m2}}}{\mathrm{d} t} &= \mathrm{Ri}_{\mathrm{m2}} \qquad \text{(rate rule)}
\end{aligned}
$$
