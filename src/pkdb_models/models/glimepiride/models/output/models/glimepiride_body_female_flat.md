# Glimepiride body model (female)

Model `glimepiride_body_female`, SBML Level 3 Version 2, read from glimepiride\_body\_female\_flat.xml, written by sbmlsim-core 0.87.0.

Physiologically based pharmacokinetic (PBPK) model glimepiride (body model)

Whole-body physiologically based pharmacokinetic (PBPK) model of glimepiride, built with the PBPK library pkpdsim.pbpk: the absorption of glimepiride in the intestine, the distribution of glimepiride and its metabolites into the tissues, its metabolism by CYP2C9 in the liver to hydroxy-glimepiride (M1) and carboxy-glimepiride (M2), and the renal and biliary excretion of the metabolites, with the effects of the CYP2C9 genotype, of impaired renal and hepatic function and of the body weight.

How to cite

To cite the model repository

Elias, M., &amp; König, M. (2025). Physiologically based pharmacokinetic (PBPK) model of glimepiride. Zenodo. https://doi.org/10.5281/zenodo.14628700

To cite the main publication

Elias, M., &amp; König, M. (2025). A Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment. Front. Pharmacol. 16:1686415. doi:10.3389/fphar.2025.1686415

To cite the reproducibility publication

Elias, M., &amp; König, M. (2025). Reproducibility of a Digital Twin of Glimepiride for Personalized and Stratified Diabetes Treatment. Physiome. 2025 October (accepted) doi:10.36903/physiome.28379193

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
| $\mathrm{Var}_{\mathrm{pl}}$ | `Var_pl` | arterial plasma | $1$ | l | ✓ |
| $\mathrm{Var}_{\mathrm{bc}}$ | `Var_bc` | arterial blood cells | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{pl}}$ | `Vve_pl` | venous plasma | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{bc}}$ | `Vve_bc` | venous blood cells | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{pl}}$ | `Vpo_pl` | portal plasma | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{bc}}$ | `Vpo_bc` | portal blood cells | $1$ | l | ✓ |
| $\mathrm{Vurine}$ | `Vurine` | urine | $1$ | l | ✓ |
| $\mathrm{Vfeces}$ | `Vfeces` | feces | $1$ | l | ✓ |
| $\mathrm{Vbile}$ | `Vbile` | bile | $0.058$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vpl}}$ | `LU__Vpl` | plasma lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vis}}$ | `LU__Vis` | interstitium lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vic}}$ | `LU__Vic` | intracellular space lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vti}}$ | `LU__Vti` | tissue lung | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vpl}}$ | `HE__Vpl` | plasma heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vis}}$ | `HE__Vis` | interstitium heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vic}}$ | `HE__Vic` | intracellular space heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vti}}$ | `HE__Vti` | tissue heart | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vpl}}$ | `BR__Vpl` | plasma brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vis}}$ | `BR__Vis` | interstitium brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vic}}$ | `BR__Vic` | intracellular space brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vti}}$ | `BR__Vti` | tissue brain | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vpl}}$ | `LI__Vpl` | plasma liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vis}}$ | `LI__Vis` | interstitium liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vic}}$ | `LI__Vic` | intracellular space liver | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vpl}}$ | `KI__Vpl` | plasma kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vis}}$ | `KI__Vis` | interstitium kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vic}}$ | `KI__Vic` | intracellular space kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vti}}$ | `KI__Vti` | tissue kidney | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vpl}}$ | `ST__Vpl` | plasma stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vis}}$ | `ST__Vis` | interstitium stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vic}}$ | `ST__Vic` | intracellular space stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vti}}$ | `ST__Vti` | tissue stomach | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vpl}}$ | `GU__Vpl` | plasma small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vis}}$ | `GU__Vis` | interstitium small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vic}}$ | `GU__Vic` | intracellular space small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vti}}$ | `GU__Vti` | tissue small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | `GU__Vlumen_st` | lumen stomach | $0.028$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | `GU__Vlumen_du` | lumen duodenum | $0.007819$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | `GU__Vlumen_jej1` | lumen upper jejunum | $0.01955$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | `GU__Vlumen_jej2` | lumen lower jejunum | $0.01955$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | `GU__Vlumen_ile1` | lumen upper ileum | $0.02904$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | `GU__Vlumen_ile2` | lumen lower ileum | $0.02904$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | `GU__Vlumen_cae` | lumen caecum | $0.002093$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | `GU__Vlumen_asc` | lumen colon ascendens | $0.002093$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | `GU__Vlumen_tra` | lumen colon transversum | $0.002111$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | `GU__Vlumen_des` | lumen colon descendens | $0.002111$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | `GU__Vlumen_sig` | lumen colon sigmoid | $0.002296$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | `GU__Vlumen_rec` | lumen rectum | $0.002296$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vpl}}$ | `SP__Vpl` | plasma spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vis}}$ | `SP__Vis` | interstitium spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vic}}$ | `SP__Vic` | intracellular space spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vti}}$ | `SP__Vti` | tissue spleen | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vpl}}$ | `PA__Vpl` | plasma pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vis}}$ | `PA__Vis` | interstitium pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vic}}$ | `PA__Vic` | intracellular space pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vti}}$ | `PA__Vti` | tissue pancreas | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vpl}}$ | `MU__Vpl` | plasma muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vis}}$ | `MU__Vis` | interstitium muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vic}}$ | `MU__Vic` | intracellular space muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vti}}$ | `MU__Vti` | tissue muscle | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vpl}}$ | `SK__Vpl` | plasma skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vis}}$ | `SK__Vis` | interstitium skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vic}}$ | `SK__Vic` | intracellular space skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vti}}$ | `SK__Vti` | tissue skin | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vpl}}$ | `AD__Vpl` | plasma adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vis}}$ | `AD__Vis` | interstitium adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vic}}$ | `AD__Vic` | intracellular space adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vti}}$ | `AD__Vti` | tissue adipose | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vpl}}$ | `BO__Vpl` | plasma bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vis}}$ | `BO__Vis` | interstitium bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vic}}$ | `BO__Vic` | intracellular space bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vti}}$ | `BO__Vti` | tissue bone | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vpl}}$ | `GO__Vpl` | plasma gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vis}}$ | `GO__Vis` | interstitium gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vic}}$ | `GO__Vic` | intracellular space gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vti}}$ | `GO__Vti` | tissue gonads | $1$ | l | ✓ |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{Car}_{\mathrm{gli}}$ | `Car_gli` | glimepiride (arterial plasma) | $\mathrm{Var}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{gli\_m1}}$ | `Car_gli_m1` | hydroxy-glimepiride (M1) (arterial plasma) | $\mathrm{Var}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{gli\_m2}}$ | `Car_gli_m2` | carboxy-glimepiride (M2) (arterial plasma) | $\mathrm{Var}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{gli}}$ | `Cve_gli` | glimepiride (venous plasma) | $\mathrm{Vve}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{gli\_m1}}$ | `Cve_gli_m1` | hydroxy-glimepiride (M1) (venous plasma) | $\mathrm{Vve}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{gli\_m2}}$ | `Cve_gli_m2` | carboxy-glimepiride (M2) (venous plasma) | $\mathrm{Vve}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{gli}}$ | `Cpo_gli` | glimepiride (portal plasma) | $\mathrm{Vpo}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{gli\_m1}}$ | `Cpo_gli_m1` | hydroxy-glimepiride (M1) (portal plasma) | $\mathrm{Vpo}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{gli\_m2}}$ | `Cpo_gli_m2` | carboxy-glimepiride (M2) (portal plasma) | $\mathrm{Vpo}_{\mathrm{pl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{gli}}$ | `Aurine_gli` | glimepiride (urine) | $\mathrm{Vurine}$ | $0$ | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{gli}}$ | `Afeces_gli` | glimepiride (feces) | $\mathrm{Vfeces}$ | $0$ | mmol | amount |
| $\mathrm{Cbile}_{\mathrm{gli}}$ | `Cbile_gli` | glimepiride (bile) | $\mathrm{Vbile}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{gli\_m1}}$ | `Aurine_gli_m1` | hydroxy-glimepiride (M1) (urine) | $\mathrm{Vurine}$ | $0$ | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{gli\_m1}}$ | `Afeces_gli_m1` | hydroxy-glimepiride (M1) (feces) | $\mathrm{Vfeces}$ | $0$ | mmol | amount |
| $\mathrm{Cbile}_{\mathrm{gli\_m1}}$ | `Cbile_gli_m1` | hydroxy-glimepiride (M1) (bile) | $\mathrm{Vbile}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{gli\_m2}}$ | `Aurine_gli_m2` | carboxy-glimepiride (M2) (urine) | $\mathrm{Vurine}$ | $0$ | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{gli\_m2}}$ | `Afeces_gli_m2` | carboxy-glimepiride (M2) (feces) | $\mathrm{Vfeces}$ | $0$ | mmol | amount |
| $\mathrm{Cbile}_{\mathrm{gli\_m2}}$ | `Cbile_gli_m2` | carboxy-glimepiride (M2) (bile) | $\mathrm{Vbile}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cpl\_gli}}$ | `LU__Cpl_gli` | glimepiride (plasma, lung) | $\mathrm{LU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cis\_gli}}$ | `LU__Cis_gli` | glimepiride (interstitial, lung) | $\mathrm{LU}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cic\_gli}}$ | `LU__Cic_gli` | glimepiride (intracellular, lung) | $\mathrm{LU}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}}$ | `LU__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, lung) | $\mathrm{LU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}}$ | `LU__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, lung) | $\mathrm{LU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}}$ | `LU__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, lung) | $\mathrm{LU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}}$ | `LU__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, lung) | $\mathrm{LU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cpl\_gli}}$ | `HE__Cpl_gli` | glimepiride (plasma, heart) | $\mathrm{HE}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cis\_gli}}$ | `HE__Cis_gli` | glimepiride (interstitial, heart) | $\mathrm{HE}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cic\_gli}}$ | `HE__Cic_gli` | glimepiride (intracellular, heart) | $\mathrm{HE}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}}$ | `HE__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, heart) | $\mathrm{HE}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}}$ | `HE__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, heart) | $\mathrm{HE}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}}$ | `HE__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, heart) | $\mathrm{HE}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}}$ | `HE__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, heart) | $\mathrm{HE}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cpl\_gli}}$ | `BR__Cpl_gli` | glimepiride (plasma, brain) | $\mathrm{BR}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cis\_gli}}$ | `BR__Cis_gli` | glimepiride (interstitial, brain) | $\mathrm{BR}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cic\_gli}}$ | `BR__Cic_gli` | glimepiride (intracellular, brain) | $\mathrm{BR}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}}$ | `BR__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, brain) | $\mathrm{BR}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}}$ | `BR__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, brain) | $\mathrm{BR}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}}$ | `BR__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, brain) | $\mathrm{BR}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}}$ | `BR__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, brain) | $\mathrm{BR}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cpl\_gli}}$ | `LI__Cpl_gli` | glimepiride (plasma, liver) | $\mathrm{LI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cis\_gli}}$ | `LI__Cis_gli` | glimepiride (interstitial, liver) | $\mathrm{LI}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cic\_gli}}$ | `LI__Cic_gli` | glimepiride (intracellular, liver) | $\mathrm{LI}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}}$ | `LI__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, liver) | $\mathrm{LI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}}$ | `LI__Cis_gli_m1` | hydroxy-glimepiride (M1) (interstitial, liver) | $\mathrm{LI}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}}$ | `LI__Cic_gli_m1` | hydroxy-glimepiride (M1) (intracellular, liver) | $\mathrm{LI}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}}$ | `LI__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, liver) | $\mathrm{LI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}}$ | `LI__Cis_gli_m2` | carboxy-glimepiride (M2) (interstitial, liver) | $\mathrm{LI}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}}$ | `LI__Cic_gli_m2` | carboxy-glimepiride (M2) (intracellular, liver) | $\mathrm{LI}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cpl\_gli}}$ | `KI__Cpl_gli` | glimepiride (plasma, kidney) | $\mathrm{KI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cis\_gli}}$ | `KI__Cis_gli` | glimepiride (interstitial, kidney) | $\mathrm{KI}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cic\_gli}}$ | `KI__Cic_gli` | glimepiride (intracellular, kidney) | $\mathrm{KI}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}}$ | `KI__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, kidney) | $\mathrm{KI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}}$ | `KI__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, kidney) | $\mathrm{KI}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}}$ | `KI__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, kidney) | $\mathrm{KI}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}}$ | `KI__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, kidney) | $\mathrm{KI}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cpl\_gli}}$ | `ST__Cpl_gli` | glimepiride (plasma, stomach) | $\mathrm{ST}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cis\_gli}}$ | `ST__Cis_gli` | glimepiride (interstitial, stomach) | $\mathrm{ST}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cic\_gli}}$ | `ST__Cic_gli` | glimepiride (intracellular, stomach) | $\mathrm{ST}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}}$ | `ST__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, stomach) | $\mathrm{ST}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}}$ | `ST__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, stomach) | $\mathrm{ST}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}}$ | `ST__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, stomach) | $\mathrm{ST}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}}$ | `ST__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, stomach) | $\mathrm{ST}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ | `GU__Cpl_gli` | glimepiride (plasma, small intestine) | $\mathrm{GU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cis\_gli}}$ | `GU__Cis_gli` | glimepiride (interstitial, small intestine) | $\mathrm{GU}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cic\_gli}}$ | `GU__Cic_gli` | glimepiride (intracellular, small intestine) | $\mathrm{GU}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}}$ | `GU__Clumen_st_gli` | glimepiride (lumen stomach) | $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}$ | `GU__Clumen_du_gli` | glimepiride (lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}}$ | `GU__Clumen_jej1_gli` | glimepiride (lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}}$ | `GU__Clumen_jej2_gli` | glimepiride (lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}}$ | `GU__Clumen_ile1_gli` | glimepiride (lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}}$ | `GU__Clumen_ile2_gli` | glimepiride (lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}}$ | `GU__Clumen_cae_gli` | glimepiride (lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}}$ | `GU__Clumen_asc_gli` | glimepiride (lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}}$ | `GU__Clumen_tra_gli` | glimepiride (lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}}$ | `GU__Clumen_des_gli` | glimepiride (lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}}$ | `GU__Clumen_sig_gli` | glimepiride (lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}}$ | `GU__Clumen_rec_gli` | glimepiride (lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}}$ | `GU__Asolid_du_gli` | glimepiride (undissolved, lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}}$ | `GU__Asolid_jej1_gli` | glimepiride (undissolved, lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}}$ | `GU__Asolid_jej2_gli` | glimepiride (undissolved, lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}}$ | `GU__Asolid_ile1_gli` | glimepiride (undissolved, lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}}$ | `GU__Asolid_ile2_gli` | glimepiride (undissolved, lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}}$ | `GU__Asolid_cae_gli` | glimepiride (undissolved, lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}}$ | `GU__Asolid_asc_gli` | glimepiride (undissolved, lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}}$ | `GU__Asolid_tra_gli` | glimepiride (undissolved, lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}}$ | `GU__Asolid_des_gli` | glimepiride (undissolved, lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}}$ | `GU__Asolid_sig_gli` | glimepiride (undissolved, lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}}$ | `GU__Asolid_rec_gli` | glimepiride (undissolved, lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ | `GU__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, small intestine) | $\mathrm{GU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}}$ | `GU__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, small intestine) | $\mathrm{GU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m1}}$ | `GU__Clumen_st_gli_m1` | hydroxy-glimepiride (M1) (lumen stomach) | $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}}$ | `GU__Clumen_du_gli_m1` | hydroxy-glimepiride (M1) (lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}}$ | `GU__Clumen_jej1_gli_m1` | hydroxy-glimepiride (M1) (lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}}$ | `GU__Clumen_jej2_gli_m1` | hydroxy-glimepiride (M1) (lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}}$ | `GU__Clumen_ile1_gli_m1` | hydroxy-glimepiride (M1) (lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}}$ | `GU__Clumen_ile2_gli_m1` | hydroxy-glimepiride (M1) (lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}}$ | `GU__Clumen_cae_gli_m1` | hydroxy-glimepiride (M1) (lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}}$ | `GU__Clumen_asc_gli_m1` | hydroxy-glimepiride (M1) (lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}}$ | `GU__Clumen_tra_gli_m1` | hydroxy-glimepiride (M1) (lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}}$ | `GU__Clumen_des_gli_m1` | hydroxy-glimepiride (M1) (lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}}$ | `GU__Clumen_sig_gli_m1` | hydroxy-glimepiride (M1) (lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}}$ | `GU__Clumen_rec_gli_m1` | hydroxy-glimepiride (M1) (lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ | `GU__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, small intestine) | $\mathrm{GU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}}$ | `GU__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, small intestine) | $\mathrm{GU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m2}}$ | `GU__Clumen_st_gli_m2` | carboxy-glimepiride (M2) (lumen stomach) | $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}}$ | `GU__Clumen_du_gli_m2` | carboxy-glimepiride (M2) (lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}}$ | `GU__Clumen_jej1_gli_m2` | carboxy-glimepiride (M2) (lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}}$ | `GU__Clumen_jej2_gli_m2` | carboxy-glimepiride (M2) (lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}}$ | `GU__Clumen_ile1_gli_m2` | carboxy-glimepiride (M2) (lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}}$ | `GU__Clumen_ile2_gli_m2` | carboxy-glimepiride (M2) (lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}}$ | `GU__Clumen_cae_gli_m2` | carboxy-glimepiride (M2) (lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}}$ | `GU__Clumen_asc_gli_m2` | carboxy-glimepiride (M2) (lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}}$ | `GU__Clumen_tra_gli_m2` | carboxy-glimepiride (M2) (lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}}$ | `GU__Clumen_des_gli_m2` | carboxy-glimepiride (M2) (lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}}$ | `GU__Clumen_sig_gli_m2` | carboxy-glimepiride (M2) (lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}}$ | `GU__Clumen_rec_gli_m2` | carboxy-glimepiride (M2) (lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cpl\_gli}}$ | `SP__Cpl_gli` | glimepiride (plasma, spleen) | $\mathrm{SP}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cis\_gli}}$ | `SP__Cis_gli` | glimepiride (interstitial, spleen) | $\mathrm{SP}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cic\_gli}}$ | `SP__Cic_gli` | glimepiride (intracellular, spleen) | $\mathrm{SP}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}}$ | `SP__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, spleen) | $\mathrm{SP}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}}$ | `SP__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, spleen) | $\mathrm{SP}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}}$ | `SP__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, spleen) | $\mathrm{SP}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}}$ | `SP__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, spleen) | $\mathrm{SP}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cpl\_gli}}$ | `PA__Cpl_gli` | glimepiride (plasma, pancreas) | $\mathrm{PA}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cis\_gli}}$ | `PA__Cis_gli` | glimepiride (interstitial, pancreas) | $\mathrm{PA}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cic\_gli}}$ | `PA__Cic_gli` | glimepiride (intracellular, pancreas) | $\mathrm{PA}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}}$ | `PA__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, pancreas) | $\mathrm{PA}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}}$ | `PA__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, pancreas) | $\mathrm{PA}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}}$ | `PA__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, pancreas) | $\mathrm{PA}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}}$ | `PA__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, pancreas) | $\mathrm{PA}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cpl\_gli}}$ | `MU__Cpl_gli` | glimepiride (plasma, muscle) | $\mathrm{MU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cis\_gli}}$ | `MU__Cis_gli` | glimepiride (interstitial, muscle) | $\mathrm{MU}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cic\_gli}}$ | `MU__Cic_gli` | glimepiride (intracellular, muscle) | $\mathrm{MU}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}}$ | `MU__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, muscle) | $\mathrm{MU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}}$ | `MU__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, muscle) | $\mathrm{MU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}}$ | `MU__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, muscle) | $\mathrm{MU}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}}$ | `MU__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, muscle) | $\mathrm{MU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cpl\_gli}}$ | `SK__Cpl_gli` | glimepiride (plasma, skin) | $\mathrm{SK}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cis\_gli}}$ | `SK__Cis_gli` | glimepiride (interstitial, skin) | $\mathrm{SK}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cic\_gli}}$ | `SK__Cic_gli` | glimepiride (intracellular, skin) | $\mathrm{SK}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}}$ | `SK__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, skin) | $\mathrm{SK}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}}$ | `SK__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, skin) | $\mathrm{SK}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}}$ | `SK__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, skin) | $\mathrm{SK}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}}$ | `SK__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, skin) | $\mathrm{SK}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cpl\_gli}}$ | `AD__Cpl_gli` | glimepiride (plasma, adipose) | $\mathrm{AD}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cis\_gli}}$ | `AD__Cis_gli` | glimepiride (interstitial, adipose) | $\mathrm{AD}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cic\_gli}}$ | `AD__Cic_gli` | glimepiride (intracellular, adipose) | $\mathrm{AD}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}}$ | `AD__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, adipose) | $\mathrm{AD}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}}$ | `AD__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, adipose) | $\mathrm{AD}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}}$ | `AD__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, adipose) | $\mathrm{AD}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}}$ | `AD__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, adipose) | $\mathrm{AD}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cpl\_gli}}$ | `BO__Cpl_gli` | glimepiride (plasma, bone) | $\mathrm{BO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cis\_gli}}$ | `BO__Cis_gli` | glimepiride (interstitial, bone) | $\mathrm{BO}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cic\_gli}}$ | `BO__Cic_gli` | glimepiride (intracellular, bone) | $\mathrm{BO}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}}$ | `BO__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, bone) | $\mathrm{BO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}}$ | `BO__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, bone) | $\mathrm{BO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}}$ | `BO__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, bone) | $\mathrm{BO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}}$ | `BO__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, bone) | $\mathrm{BO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cpl\_gli}}$ | `GO__Cpl_gli` | glimepiride (plasma, gonads) | $\mathrm{GO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cis\_gli}}$ | `GO__Cis_gli` | glimepiride (interstitial, gonads) | $\mathrm{GO}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cic\_gli}}$ | `GO__Cic_gli` | glimepiride (intracellular, gonads) | $\mathrm{GO}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}}$ | `GO__Cpl_gli_m1` | hydroxy-glimepiride (M1) (plasma, gonads) | $\mathrm{GO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}}$ | `GO__Cti_gli_m1` | hydroxy-glimepiride (M1) (tissue, gonads) | $\mathrm{GO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}}$ | `GO__Cpl_gli_m2` | carboxy-glimepiride (M2) (plasma, gonads) | $\mathrm{GO}_{\mathrm{\_Vpl}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}}$ | `GO__Cti_gli_m2` | carboxy-glimepiride (M2) (tissue, gonads) | $\mathrm{GO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{BW}$ | `BW` | body weight \[kg\] | $60$ | kg | ✓ |
| $\mathrm{HEIGHT}$ | `HEIGHT` | height \[cm\] | $163$ | cm | ✓ |
| $f_{\mathrm{renal\_function}}$ | `f_renal_function` | renal function | $1$ | \- | ✓ |
| $f_{\mathrm{cardiac\_function}}$ | `f_cardiac_function` | cardiac function | $1$ | \- | ✓ |
| $f_{\mathrm{shunt}}$ | `f_shunt` | portosystemic shunt | $0$ | \- | ✓ |
| $f_{\mathrm{functional}}$ | `f_functional` | functional liver fraction | $1$ | \- | ✓ |
| $\mathrm{BW}_{\mathrm{ref}}$ | `BW_ref` | reference body weight \[kg\] | $60$ | kg | ✓ |
| $\mathrm{HEIGHT}_{\mathrm{ref}}$ | `HEIGHT_ref` | reference height \[cm\] | $163$ | cm | ✓ |
| $\mathrm{BSA}_{\mathrm{ref}}$ | `BSA_ref` | reference body surface area \[m2\] |  | m<sup>2</sup> | ✓ |
| $\mathrm{fage}_{\mathrm{FFM}}$ | `fage_FFM` | age factor fat-free mass | $1$ | \- | ✓ |
| $\mathrm{FFM}_{\mathrm{ref}}$ | `FFM_ref` | reference fat-free mass \[kg\] |  | kg | ✓ |
| $\mathrm{CO}_{\mathrm{ref}}$ | `CO_ref` | reference cardiac output \[l/min\] | $5.9$ | l/min | ✓ |
| $\mathrm{GFR}_{\mathrm{ref}}$ | `GFR_ref` | reference glomerular filtration rate \[l/min\] | $0.109$ | l/min | ✓ |
| $\mathrm{Vblood}_{\mathrm{ref}}$ | `Vblood_ref` | reference blood volume \[l\] | $3.9$ | l | ✓ |
| $\mathrm{fage}_{\mathrm{HCT}}$ | `fage_HCT` | age factor hematocrit | $1$ | \- | ✓ |
| $\mathrm{HCT}_{\mathrm{ref}}$ | `HCT_ref` | reference hematocrit |  | \- | ✓ |
| $\mathrm{HCT}$ | `HCT` | hematocrit |  | \- | ✓ |
| $\mathrm{Mlu}_{\mathrm{ref}}$ | `Mlu_ref` | reference tissue mass lung \[kg\] | $0.42$ | kg | ✓ |
| $\mathrm{Mhe}_{\mathrm{ref}}$ | `Mhe_ref` | reference tissue mass heart \[kg\] | $0.25$ | kg | ✓ |
| $\mathrm{Mbr}_{\mathrm{ref}}$ | `Mbr_ref` | reference tissue mass brain \[kg\] | $1.3$ | kg | ✓ |
| $\mathrm{Mli}_{\mathrm{ref}}$ | `Mli_ref` | reference tissue mass liver \[kg\] | $1.4$ | kg | ✓ |
| $\mathrm{Mki}_{\mathrm{ref}}$ | `Mki_ref` | reference tissue mass kidney \[kg\] | $0.275$ | kg | ✓ |
| $\mathrm{Mst}_{\mathrm{ref}}$ | `Mst_ref` | reference tissue mass stomach \[kg\] | $0.14$ | kg | ✓ |
| $\mathrm{Msi}_{\mathrm{ref}}$ | `Msi_ref` | reference tissue mass small intestine \[kg\] | $0.6$ | kg | ✓ |
| $\mathrm{Mla}_{\mathrm{ref}}$ | `Mla_ref` | reference tissue mass large intestine \[kg\] | $0.36$ | kg | ✓ |
| $\mathrm{Msp}_{\mathrm{ref}}$ | `Msp_ref` | reference tissue mass spleen \[kg\] | $0.13$ | kg | ✓ |
| $\mathrm{Mpa}_{\mathrm{ref}}$ | `Mpa_ref` | reference tissue mass pancreas \[kg\] | $0.12$ | kg | ✓ |
| $\mathrm{Mmu}_{\mathrm{ref}}$ | `Mmu_ref` | reference tissue mass muscle \[kg\] | $17.5$ | kg | ✓ |
| $\mathrm{Msk}_{\mathrm{ref}}$ | `Msk_ref` | reference tissue mass skin \[kg\] | $2.3$ | kg | ✓ |
| $\mathrm{Mbo}_{\mathrm{ref}}$ | `Mbo_ref` | reference tissue mass bone \[kg\] | $7.8$ | kg | ✓ |
| $\mathrm{Mgo}_{\mathrm{ref}}$ | `Mgo_ref` | reference tissue mass gonads \[kg\] | $0.011$ | kg | ✓ |
| $\mathrm{fage}_{\mathrm{Qbr}}$ | `fage_Qbr` | age factor brain flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qli}}$ | `fage_Qli` | age factor liver flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qki}}$ | `fage_Qki` | age factor kidney flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qrest}}$ | `fage_Qrest` | age factor of the organs besides the brain |  | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qother}}$ | `fage_Qother` | age factor of the organs without a factor of their own |  | \- | ✓ |
| $\mathrm{fQhe}$ | `fQhe` | blood flow fraction heart |  | \- | ✓ |
| $\mathrm{fQbr}$ | `fQbr` | blood flow fraction brain |  | \- | ✓ |
| $\mathrm{fQli}$ | `fQli` | blood flow fraction liver |  | \- | ✓ |
| $\mathrm{fQki}$ | `fQki` | blood flow fraction kidney |  | \- | ✓ |
| $\mathrm{fQst}$ | `fQst` | blood flow fraction stomach |  | \- | ✓ |
| $\mathrm{fQsi}$ | `fQsi` | blood flow fraction small intestine |  | \- | ✓ |
| $\mathrm{fQla}$ | `fQla` | blood flow fraction large intestine |  | \- | ✓ |
| $\mathrm{fQsp}$ | `fQsp` | blood flow fraction spleen |  | \- | ✓ |
| $\mathrm{fQpa}$ | `fQpa` | blood flow fraction pancreas |  | \- | ✓ |
| $\mathrm{fQmu}$ | `fQmu` | blood flow fraction muscle |  | \- | ✓ |
| $\mathrm{fQsk}$ | `fQsk` | blood flow fraction skin |  | \- | ✓ |
| $\mathrm{fQad}$ | `fQad` | blood flow fraction adipose |  | \- | ✓ |
| $\mathrm{fQbo}$ | `fQbo` | blood flow fraction bone |  | \- | ✓ |
| $\mathrm{fQgo}$ | `fQgo` | blood flow fraction gonads |  | \- | ✓ |
| $\mathrm{fVar}$ | `fVar` | blood fraction arterial pool | $0.105$ | \- | ✓ |
| $\mathrm{fVve}$ | `fVve` | blood fraction venous pool | $0.24667$ | \- | ✓ |
| $\mathrm{fVpo}$ | `fVpo` | blood fraction portal pool | $0.00113$ | \- | ✓ |
| $\mathrm{fsex}_{\mathrm{CO}}$ | `fsex_CO` | sex factor cardiac output | $0.913735556072023$ | \- | ✓ |
| $\mathrm{fsex}_{\mathrm{Qbr}}$ | `fsex_Qbr` | sex factor brain fraction of the cardiac output | $1.257$ | \- | ✓ |
| $\mathrm{fsex}_{\mathrm{t\_stomach\_fed}}$ | `fsex_t_stomach_fed` | sex factor transit time of the stomach in the fed state | $1.2$ | \- | ✓ |
| $\mathrm{fsex}_{\mathrm{t\_colon}}$ | `fsex_t_colon` | sex factor transit times of the large intestine | $1.333$ | \- | ✓ |
| $\mathrm{BMI}$ | `BMI` | body mass index \[kg/m2\] |  | kg/m<sup>2</sup> | ✓ |
| $\mathrm{BSA}$ | `BSA` | body surface area \[m2\] |  | m<sup>2</sup> | ✓ |
| $\mathrm{FFM}$ | `FFM` | fat-free mass \[kg\] |  | kg | ✓ |
| $\mathrm{SV}_{\mathrm{tis}}$ | `SV_tis` | scaling factor of the lean tissues |  | \- | ✓ |
| $\mathrm{Vblood}$ | `Vblood` | blood volume \[l\] |  | l | ✓ |
| $\mathrm{Mlu}$ | `Mlu` | tissue mass lung \[kg\] |  | kg | ✓ |
| $\mathrm{Mhe}$ | `Mhe` | tissue mass heart \[kg\] |  | kg | ✓ |
| $\mathrm{Mbr}$ | `Mbr` | tissue mass brain \[kg\] |  | kg | ✓ |
| $\mathrm{Mli}$ | `Mli` | tissue mass liver \[kg\] |  | kg | ✓ |
| $\mathrm{Mki}$ | `Mki` | tissue mass kidney \[kg\] |  | kg | ✓ |
| $\mathrm{Mst}$ | `Mst` | tissue mass stomach \[kg\] |  | kg | ✓ |
| $\mathrm{Msi}$ | `Msi` | tissue mass small intestine \[kg\] |  | kg | ✓ |
| $\mathrm{Mla}$ | `Mla` | tissue mass large intestine \[kg\] |  | kg | ✓ |
| $\mathrm{Msp}$ | `Msp` | tissue mass spleen \[kg\] |  | kg | ✓ |
| $\mathrm{Mpa}$ | `Mpa` | tissue mass pancreas \[kg\] |  | kg | ✓ |
| $\mathrm{Mmu}$ | `Mmu` | tissue mass muscle \[kg\] |  | kg | ✓ |
| $\mathrm{Msk}$ | `Msk` | tissue mass skin \[kg\] |  | kg | ✓ |
| $\mathrm{Mbo}$ | `Mbo` | tissue mass bone \[kg\] |  | kg | ✓ |
| $\mathrm{Mgo}$ | `Mgo` | tissue mass gonads \[kg\] |  | kg | ✓ |
| $\mathrm{Mlean}$ | `Mlean` | mass of the lean organ tissues \[kg\] |  | kg | ✓ |
| $\mathrm{Mad}$ | `Mad` | tissue mass adipose \[kg\] |  | kg | ✓ |
| $\mathrm{Vlu}$ | `Vlu` | volume lung \[l\] |  | l | ✓ |
| $\mathrm{Vhe}$ | `Vhe` | volume heart \[l\] |  | l | ✓ |
| $\mathrm{Vbr}$ | `Vbr` | volume brain \[l\] |  | l | ✓ |
| $\mathrm{Vli}$ | `Vli` | volume liver \[l\] |  | l | ✓ |
| $\mathrm{Vki}$ | `Vki` | volume kidney \[l\] |  | l | ✓ |
| $\mathrm{Vst}$ | `Vst` | volume stomach \[l\] |  | l | ✓ |
| $\mathrm{Vsi}$ | `Vsi` | volume small intestine \[l\] |  | l | ✓ |
| $\mathrm{Vla}$ | `Vla` | volume large intestine \[l\] |  | l | ✓ |
| $\mathrm{Vsp}$ | `Vsp` | volume spleen \[l\] |  | l | ✓ |
| $\mathrm{Vpa}$ | `Vpa` | volume pancreas \[l\] |  | l | ✓ |
| $\mathrm{Vmu}$ | `Vmu` | volume muscle \[l\] |  | l | ✓ |
| $\mathrm{Vsk}$ | `Vsk` | volume skin \[l\] |  | l | ✓ |
| $\mathrm{Vad}$ | `Vad` | volume adipose \[l\] |  | l | ✓ |
| $\mathrm{Vbo}$ | `Vbo` | volume bone \[l\] |  | l | ✓ |
| $\mathrm{Vgo}$ | `Vgo` | volume gonads \[l\] |  | l | ✓ |
| $\mathrm{Var}$ | `Var` | volume arterial blood \[l\] |  | l | ✓ |
| $\mathrm{Vve}$ | `Vve` | volume venous blood \[l\] |  | l | ✓ |
| $\mathrm{Vpo}$ | `Vpo` | volume portal blood \[l\] |  | l | ✓ |
| $f_{\mathrm{vas\_lu}}$ | `f_vas_lu` | vascular fraction lung |  | \- | ✓ |
| $f_{\mathrm{int\_lu}}$ | `f_int_lu` | interstitial fraction lung |  | \- | ✓ |
| $f_{\mathrm{vas\_he}}$ | `f_vas_he` | vascular fraction heart |  | \- | ✓ |
| $f_{\mathrm{int\_he}}$ | `f_int_he` | interstitial fraction heart |  | \- | ✓ |
| $f_{\mathrm{vas\_br}}$ | `f_vas_br` | vascular fraction brain |  | \- | ✓ |
| $f_{\mathrm{int\_br}}$ | `f_int_br` | interstitial fraction brain |  | \- | ✓ |
| $f_{\mathrm{vas\_li}}$ | `f_vas_li` | vascular fraction liver |  | \- | ✓ |
| $f_{\mathrm{int\_li}}$ | `f_int_li` | interstitial fraction liver |  | \- | ✓ |
| $f_{\mathrm{vas\_ki}}$ | `f_vas_ki` | vascular fraction kidney |  | \- | ✓ |
| $f_{\mathrm{int\_ki}}$ | `f_int_ki` | interstitial fraction kidney |  | \- | ✓ |
| $f_{\mathrm{vas\_st}}$ | `f_vas_st` | vascular fraction stomach |  | \- | ✓ |
| $f_{\mathrm{int\_st}}$ | `f_int_st` | interstitial fraction stomach |  | \- | ✓ |
| $f_{\mathrm{vas\_si}}$ | `f_vas_si` | vascular fraction small intestine |  | \- | ✓ |
| $f_{\mathrm{int\_si}}$ | `f_int_si` | interstitial fraction small intestine |  | \- | ✓ |
| $f_{\mathrm{vas\_la}}$ | `f_vas_la` | vascular fraction large intestine |  | \- | ✓ |
| $f_{\mathrm{int\_la}}$ | `f_int_la` | interstitial fraction large intestine |  | \- | ✓ |
| $f_{\mathrm{vas\_sp}}$ | `f_vas_sp` | vascular fraction spleen |  | \- | ✓ |
| $f_{\mathrm{int\_sp}}$ | `f_int_sp` | interstitial fraction spleen |  | \- | ✓ |
| $f_{\mathrm{vas\_pa}}$ | `f_vas_pa` | vascular fraction pancreas |  | \- | ✓ |
| $f_{\mathrm{int\_pa}}$ | `f_int_pa` | interstitial fraction pancreas |  | \- | ✓ |
| $f_{\mathrm{vas\_mu}}$ | `f_vas_mu` | vascular fraction muscle |  | \- | ✓ |
| $f_{\mathrm{int\_mu}}$ | `f_int_mu` | interstitial fraction muscle |  | \- | ✓ |
| $f_{\mathrm{vas\_sk}}$ | `f_vas_sk` | vascular fraction skin |  | \- | ✓ |
| $f_{\mathrm{int\_sk}}$ | `f_int_sk` | interstitial fraction skin |  | \- | ✓ |
| $f_{\mathrm{vas\_ad}}$ | `f_vas_ad` | vascular fraction adipose |  | \- | ✓ |
| $f_{\mathrm{int\_ad}}$ | `f_int_ad` | interstitial fraction adipose |  | \- | ✓ |
| $f_{\mathrm{vas\_bo}}$ | `f_vas_bo` | vascular fraction bone |  | \- | ✓ |
| $f_{\mathrm{int\_bo}}$ | `f_int_bo` | interstitial fraction bone |  | \- | ✓ |
| $f_{\mathrm{vas\_go}}$ | `f_vas_go` | vascular fraction gonads |  | \- | ✓ |
| $f_{\mathrm{int\_go}}$ | `f_int_go` | interstitial fraction gonads |  | \- | ✓ |
| $\mathrm{CO}_{\mathrm{base}}$ | `CO_base` | cardiac output without impairment \[l/min\] |  | l/min | ✓ |
| $\mathrm{CO}$ | `CO` | cardiac output \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qlu}$ | `Qlu` | blood flow lung \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qhe}$ | `Qhe` | blood flow heart \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qbr}$ | `Qbr` | blood flow brain \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qli}$ | `Qli` | blood flow liver \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qki}$ | `Qki` | blood flow kidney \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qst}$ | `Qst` | blood flow stomach \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsi}$ | `Qsi` | blood flow small intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qla}$ | `Qla` | blood flow large intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsp}$ | `Qsp` | blood flow spleen \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qpa}$ | `Qpa` | blood flow pancreas \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qmu}$ | `Qmu` | blood flow muscle \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsk}$ | `Qsk` | blood flow skin \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qad}$ | `Qad` | blood flow adipose \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qbo}$ | `Qbo` | blood flow bone \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qgo}$ | `Qgo` | blood flow gonads \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qha}$ | `Qha` | hepatic arterial blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qpo}$ | `Qpo` | portal venous blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qh}$ | `Qh` | liver blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{fage}_{\mathrm{GFR}}$ | `fage_GFR` | age factor GFR | $1$ | \- | ✓ |
| $\mathrm{GFR}_{\mathrm{base}}$ | `GFR_base` | glomerular filtration rate at renal function 1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GFR}$ | `GFR` | glomerular filtration rate \[l/min\] |  | l/min | ✓ |
| $\mathrm{CP}_{\mathrm{severity}}$ | `CP_severity` | severity of liver cirrhosis | $0$ | \- | ✓ |
| $\mathrm{HF}_{\mathrm{severity}}$ | `HF_severity` | severity of heart failure | $0$ | \- | ✓ |
| $\mathrm{CA}_{\mathrm{severity}}$ | `CA_severity` | severity of cancer | $0$ | \- | ✓ |
| $\mathrm{CKD}_{\mathrm{hepatic}}$ | `CKD_hepatic` | hepatic changes of chronic kidney disease | $0$ | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{functional\_liver}}$ | `fcp_functional_liver` | cirrhosis factor functional\_liver |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}}$ | `fcp_hepatic_artery_flow` | cirrhosis factor hepatic\_artery\_flow |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{kidney\_flow}}$ | `fcp_kidney_flow` | cirrhosis factor kidney\_flow |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{cardiac\_index}}$ | `fcp_cardiac_index` | cirrhosis factor cardiac\_index |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{gfr}}$ | `fcp_gfr` | cirrhosis factor gfr |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{albumin}}$ | `fcp_albumin` | cirrhosis factor albumin |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{agp}}$ | `fcp_agp` | cirrhosis factor agp |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{hematocrit}}$ | `fcp_hematocrit` | cirrhosis factor hematocrit |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{shunt}}$ | `fcp_shunt` | cirrhosis factor shunt |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{cyp2c9}}$ | `fcp_cyp2c9` | cirrhosis factor CYP2C9 |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{rest\_flow}}$ | `fcp_rest_flow` | cirrhosis factor flow of the other organs |  | \- | ✓ |
| $\mathrm{eGFR}$ | `eGFR` | GFR per 1.73 m2 of the renal function \[l/min\] |  | l/min | ✓ |
| $\mathrm{fckd}_{\mathrm{plasma\_protein}}$ | `fckd_plasma_protein` | CKD factor plasma\_protein |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{hematocrit}}$ | `fckd_hematocrit` | CKD factor hematocrit |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{kidney\_volume}}$ | `fckd_kidney_volume` | CKD factor kidney\_volume |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{kidney\_flow}}$ | `fckd_kidney_flow` | CKD factor kidney\_flow |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{gastric\_emptying\_time}}$ | `fckd_gastric_emptying_time` | CKD factor gastric\_emptying\_time |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{si\_transit\_time}}$ | `fckd_si_transit_time` | CKD factor si\_transit\_time |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{albumin}}$ | `fckd_albumin` | CKD factor albumin |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{albumin\_binding}}$ | `fckd_albumin_binding` | CKD factor albumin\_binding |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{liver\_flow}}$ | `fhf_liver_flow` | heart failure factor liver flow |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{kidney\_flow}}$ | `fhf_kidney_flow` | heart failure factor kidney flow |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{peripheral\_flow}}$ | `fhf_peripheral_flow` | heart failure factor peripheral flow |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{albumin}}$ | `fca_albumin` | cancer factor albumin |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{agp}}$ | `fca_agp` | cancer factor agp |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{hematocrit}}$ | `fca_hematocrit` | cancer factor hematocrit |  | \- | ✓ |
| $\mathrm{fsex}_{\mathrm{albumin}}$ | `fsex_albumin` | sex factor albumin |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qhe}}$ | `fimp_Qhe` | impairment factor Qhe |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qbr}}$ | `fimp_Qbr` | impairment factor Qbr |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qli}}$ | `fimp_Qli` | impairment factor Qli |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qki}}$ | `fimp_Qki` | impairment factor Qki |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qst}}$ | `fimp_Qst` | impairment factor Qst |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsi}}$ | `fimp_Qsi` | impairment factor Qsi |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qla}}$ | `fimp_Qla` | impairment factor Qla |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsp}}$ | `fimp_Qsp` | impairment factor Qsp |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qpa}}$ | `fimp_Qpa` | impairment factor Qpa |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qmu}}$ | `fimp_Qmu` | impairment factor Qmu |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsk}}$ | `fimp_Qsk` | impairment factor Qsk |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qad}}$ | `fimp_Qad` | impairment factor Qad |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qbo}}$ | `fimp_Qbo` | impairment factor Qbo |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qgo}}$ | `fimp_Qgo` | impairment factor Qgo |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{CO}}$ | `fimp_CO` | impairment factor cardiac output |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{GFR}}$ | `fimp_GFR` | impairment factor GFR |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{HCT}}$ | `fimp_HCT` | impairment factor HCT |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Mki}}$ | `fimp_Mki` | impairment factor Mki |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{albumin}}$ | `fimp_albumin` | impairment factor albumin |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{agp}}$ | `fimp_agp` | impairment factor agp |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{plasma\_protein}}$ | `fimp_plasma_protein` | impairment factor plasma\_protein |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{t\_stomach}}$ | `fimp_t_stomach` | impairment factor t\_stomach |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{t\_si}}$ | `fimp_t_si` | impairment factor t\_si |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{albumin\_ckd}}$ | `fimp_albumin_ckd` | impairment factor albumin ckd |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{li\_cyp2c9}}$ | `fimp_li_cyp2c9` | individual factor activity CYP2C9 liver |  | \- | ✓ |
| $\mathrm{Mr}_{\mathrm{gli\_m1\_m2}}$ | `Mr_gli_m1_m2` | molecular weight M1+M2 | $513.6$ | g/mol | ✓ |
| $\mathrm{Mr}_{\mathrm{gli}}$ | `Mr_gli` | molecular weight gli \[g/mole\] | $490.616$ | g/mol | ✓ |
| $\mathrm{fu}_{\mathrm{ref\_gli}}$ | `fu_ref_gli` | reference fraction unbound gli | $0.005$ | \- | ✓ |
| $\mathrm{fu}_{\mathrm{gli}}$ | `fu_gli` | fraction unbound gli |  | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{gli}}$ | `Kp_gli` | tissue to plasma coefficient gli | $0.587706538145077$ | \- | ✓ |
| $\mathrm{ftissue}_{\mathrm{gli}}$ | `ftissue_gli` | whole-body exchange gli \[l/min\] | $6.0056567653435$ | l/min | ✓ |
| $\mathrm{Vti}_{\mathrm{total\_ref\_gli}}$ | `Vti_total_ref_gli` | reference tissue volume of the organs gli enters \[l\] | $52.3385631316714$ | l | ✓ |
| $\mathrm{BP}_{\mathrm{gli}}$ | `BP_gli` | blood to plasma ratio gli |  | \- | ✓ |
| $\mathrm{Mr}_{\mathrm{gli\_m1}}$ | `Mr_gli_m1` | molecular weight gli\_m1 \[g/mole\] | $506.62$ | g/mol | ✓ |
| $\mathrm{fu}_{\mathrm{ref\_gli\_m1}}$ | `fu_ref_gli_m1` | reference fraction unbound gli\_m1 | $0.414100006043873$ | \- | ✓ |
| $\mathrm{fu}_{\mathrm{gli\_m1}}$ | `fu_gli_m1` | fraction unbound gli\_m1 |  | \- | ✓ |
| $f_{\mathrm{reabsorbed\_gli\_m1}}$ | `f_reabsorbed_gli_m1` | fraction reabsorbed gli\_m1 | $0$ | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{gli\_m1}}$ | `Kp_gli_m1` | tissue to plasma coefficient gli\_m1 |  | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{li\_gli\_m1}}$ | `Kp_li_gli_m1` | tissue to plasma coefficient gli\_m1 liver | $1$ | \- | ✓ |
| $\mathrm{ftissue}_{\mathrm{gli\_m1}}$ | `ftissue_gli_m1` | whole-body exchange gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}$ | `Vti_total_ref_gli_m1` | reference tissue volume of the organs gli\_m1 enters \[l\] | $52.3385631316714$ | l | ✓ |
| $\mathrm{BP}_{\mathrm{gli\_m1}}$ | `BP_gli_m1` | blood to plasma ratio gli\_m1 |  | \- | ✓ |
| $\mathrm{Mr}_{\mathrm{gli\_m2}}$ | `Mr_gli_m2` | molecular weight gli\_m2 \[g/mole\] | $520.6$ | g/mol | ✓ |
| $\mathrm{fu}_{\mathrm{ref\_gli\_m2}}$ | `fu_ref_gli_m2` | reference fraction unbound gli\_m2 | $0.319366596024657$ | \- | ✓ |
| $\mathrm{fu}_{\mathrm{gli\_m2}}$ | `fu_gli_m2` | fraction unbound gli\_m2 |  | \- | ✓ |
| $f_{\mathrm{reabsorbed\_gli\_m2}}$ | `f_reabsorbed_gli_m2` | fraction reabsorbed gli\_m2 | $0$ | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{gli\_m2}}$ | `Kp_gli_m2` | tissue to plasma coefficient gli\_m2 |  | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{li\_gli\_m2}}$ | `Kp_li_gli_m2` | tissue to plasma coefficient gli\_m2 liver | $1$ | \- | ✓ |
| $\mathrm{ftissue}_{\mathrm{gli\_m2}}$ | `ftissue_gli_m2` | whole-body exchange gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}$ | `Vti_total_ref_gli_m2` | reference tissue volume of the organs gli\_m2 enters \[l\] | $52.3385631316714$ | l | ✓ |
| $\mathrm{BP}_{\mathrm{gli\_m2}}$ | `BP_gli_m2` | blood to plasma ratio gli\_m2 |  | \- | ✓ |
| $k_{\mathrm{bile}}$ | `k_bile` | transit bile to intestinal lumen \[1/min\] | $0.01$ | 1/min | ✓ |
| $\mathrm{ka}_{\mathrm{gli}}$ | `ka_gli` | absorption gli \[1/hr\] | $1.28073455975849$ | 1/hr | ✓ |
| $\mathrm{ka}_{\mathrm{gli\_m1}}$ | `ka_gli_m1` | absorption gli\_m1 \[1/hr\] | $0$ | 1/hr | ✓ |
| $\mathrm{ka}_{\mathrm{gli\_m2}}$ | `ka_gli_m2` | absorption gli\_m2 \[1/hr\] | $0$ | 1/hr | ✓ |
| $\mathrm{FED}$ | `FED` | fed state (0 fasted, 1 fed) | $0$ | \- | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{gli}}$ | `IVDOSE_gli` | intravenous dose gli \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{gli}}$ | `ti_gli` | injection time gli \[s\] | $10$ | s | ✓ |
| $\mathrm{Kiv}_{\mathrm{gli}}$ | `Kiv_gli` | injection rate gli \[1/min\] |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{gli}}$ | `Ri_gli` | infusion rate gli \[mg/min\] | $0$ | mg/min | ✓ |
| $\mathrm{PODOSE}_{\mathrm{gli}}$ | `PODOSE_gli` | oral dose gli (tablet) \[mg\] | $0$ | mg |  |
| $\mathrm{Ka}_{\mathrm{dis\_gli}}$ | `Ka_dis_gli` | dissolution rate gli \[1/hr\] | $2$ | 1/hr | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{gli\_m1}}$ | `IVDOSE_gli_m1` | intravenous dose gli\_m1 \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{gli\_m1}}$ | `ti_gli_m1` | injection time gli\_m1 \[s\] | $10$ | s | ✓ |
| $\mathrm{Kiv}_{\mathrm{gli\_m1}}$ | `Kiv_gli_m1` | injection rate gli\_m1 \[1/min\] |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{gli\_m1}}$ | `Ri_gli_m1` | infusion rate gli\_m1 \[mg/min\] | $0$ | mg/min | ✓ |
| $w_{\mathrm{arm\_sk}}$ | `w_arm_sk` | weight of venous outflow of the skin in the arm vein | $0.7$ | \- | ✓ |
| $w_{\mathrm{arm\_mu}}$ | `w_arm_mu` | weight of venous outflow of the muscle in the arm vein | $0.3$ | \- | ✓ |
| $\mathrm{Car}_{\mathrm{free\_gli}}$ | `Car_free_gli` | unbound plasma concentration gli arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{blood\_gli}}$ | `Car_blood_gli` | blood concentration gli arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{free\_gli}}$ | `Cve_free_gli` | unbound plasma concentration gli venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{blood\_gli}}$ | `Cve_blood_gli` | blood concentration gli venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{free\_gli}}$ | `Cpo_free_gli` | unbound plasma concentration gli portal \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{blood\_gli}}$ | `Cpo_blood_gli` | blood concentration gli portal \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{gli}}$ | `Chv_gli` | hepatic vein plasma concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{free\_gli}}$ | `Chv_free_gli` | hepatic vein unbound plasma concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{blood\_gli}}$ | `Chv_blood_gli` | hepatic vein blood concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{gli}}$ | `Carm_gli` | arm vein plasma concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{free\_gli}}$ | `Carm_free_gli` | arm vein unbound plasma concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_gli}}$ | `Carm_blood_gli` | arm vein blood concentration gli \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{free\_gli\_m1}}$ | `Car_free_gli_m1` | unbound plasma concentration gli\_m1 arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{blood\_gli\_m1}}$ | `Car_blood_gli_m1` | blood concentration gli\_m1 arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{free\_gli\_m1}}$ | `Cve_free_gli_m1` | unbound plasma concentration gli\_m1 venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{blood\_gli\_m1}}$ | `Cve_blood_gli_m1` | blood concentration gli\_m1 venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{free\_gli\_m1}}$ | `Cpo_free_gli_m1` | unbound plasma concentration gli\_m1 portal \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{blood\_gli\_m1}}$ | `Cpo_blood_gli_m1` | blood concentration gli\_m1 portal \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{gli\_m1}}$ | `Chv_gli_m1` | hepatic vein plasma concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{free\_gli\_m1}}$ | `Chv_free_gli_m1` | hepatic vein unbound plasma concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{blood\_gli\_m1}}$ | `Chv_blood_gli_m1` | hepatic vein blood concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{gli\_m1}}$ | `Carm_gli_m1` | arm vein plasma concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{free\_gli\_m1}}$ | `Carm_free_gli_m1` | arm vein unbound plasma concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_gli\_m1}}$ | `Carm_blood_gli_m1` | arm vein blood concentration gli\_m1 \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{free\_gli\_m2}}$ | `Car_free_gli_m2` | unbound plasma concentration gli\_m2 arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{blood\_gli\_m2}}$ | `Car_blood_gli_m2` | blood concentration gli\_m2 arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{free\_gli\_m2}}$ | `Cve_free_gli_m2` | unbound plasma concentration gli\_m2 venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{blood\_gli\_m2}}$ | `Cve_blood_gli_m2` | blood concentration gli\_m2 venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{free\_gli\_m2}}$ | `Cpo_free_gli_m2` | unbound plasma concentration gli\_m2 portal \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{blood\_gli\_m2}}$ | `Cpo_blood_gli_m2` | blood concentration gli\_m2 portal \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{gli\_m2}}$ | `Chv_gli_m2` | hepatic vein plasma concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{free\_gli\_m2}}$ | `Chv_free_gli_m2` | hepatic vein unbound plasma concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{blood\_gli\_m2}}$ | `Chv_blood_gli_m2` | hepatic vein blood concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{gli\_m2}}$ | `Carm_gli_m2` | arm vein plasma concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{free\_gli\_m2}}$ | `Carm_free_gli_m2` | arm vein unbound plasma concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_gli\_m2}}$ | `Carm_blood_gli_m2` | arm vein blood concentration gli\_m2 \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{gli\_m1\_m2}}$ | `Carm_gli_m1_m2` | M1+M2 arm vein plasma |  | mmol/l |  |
| $\mathrm{Aurine}_{\mathrm{gli\_m1\_m2}}$ | `Aurine_gli_m1_m2` | M1+M2 urine |  | mmol |  |
| $\mathrm{Afeces}_{\mathrm{gli\_m1\_m2}}$ | `Afeces_gli_m1_m2` | M1+M2 feces |  | mmol |  |
| $\mathrm{Cout}_{\mathrm{lu\_gli}}$ | `Cout_lu_gli` | outflow plasma concentration gli lung \[mM\] |  | mmol/l |  |
| $\mathrm{LU}_{\mathrm{\_f\_water\_int}}$ | `LU__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{LU}_{\mathrm{\_f\_water\_pls}}$ | `LU__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{LU}_{\mathrm{\_r\_protein\_int\_pls}}$ | `LU__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}$ | `LU__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{LU}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `LU__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{LU}_{\mathrm{\_k\_vas}}$ | `LU__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_PS\_vas}}$ | `LU__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_PS\_gli}}$ | `LU__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_Cu\_is\_gli}}$ | `LU__Cu_is_gli` | unbound concentration gli interstitium lung \[mM\] |  | mmol/l |  |
| $\mathrm{LU}_{\mathrm{\_Cu\_ic\_gli}}$ | `LU__Cu_ic_gli` | unbound concentration gli intracellular space lung \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{lu\_gli\_m1}}$ | `Cout_lu_gli_m1` | outflow plasma concentration gli\_m1 lung \[mM\] |  | mmol/l |  |
| $\mathrm{LU}_{\mathrm{\_PS\_gli\_m1}}$ | `LU__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `LU__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue lung \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{lu\_gli\_m2}}$ | `Cout_lu_gli_m2` | outflow plasma concentration gli\_m2 lung \[mM\] |  | mmol/l |  |
| $\mathrm{LU}_{\mathrm{\_PS\_gli\_m2}}$ | `LU__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `LU__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue lung \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{he\_gli}}$ | `Cout_he_gli` | outflow plasma concentration gli heart \[mM\] |  | mmol/l |  |
| $\mathrm{HE}_{\mathrm{\_f\_water\_int}}$ | `HE__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{HE}_{\mathrm{\_f\_water\_pls}}$ | `HE__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{HE}_{\mathrm{\_r\_protein\_int\_pls}}$ | `HE__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}$ | `HE__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{HE}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `HE__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{HE}_{\mathrm{\_k\_vas}}$ | `HE__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_PS\_vas}}$ | `HE__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_PS\_gli}}$ | `HE__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_Cu\_is\_gli}}$ | `HE__Cu_is_gli` | unbound concentration gli interstitium heart \[mM\] |  | mmol/l |  |
| $\mathrm{HE}_{\mathrm{\_Cu\_ic\_gli}}$ | `HE__Cu_ic_gli` | unbound concentration gli intracellular space heart \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{he\_gli\_m1}}$ | `Cout_he_gli_m1` | outflow plasma concentration gli\_m1 heart \[mM\] |  | mmol/l |  |
| $\mathrm{HE}_{\mathrm{\_PS\_gli\_m1}}$ | `HE__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `HE__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue heart \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{he\_gli\_m2}}$ | `Cout_he_gli_m2` | outflow plasma concentration gli\_m2 heart \[mM\] |  | mmol/l |  |
| $\mathrm{HE}_{\mathrm{\_PS\_gli\_m2}}$ | `HE__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `HE__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue heart \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{br\_gli}}$ | `Cout_br_gli` | outflow plasma concentration gli brain \[mM\] |  | mmol/l |  |
| $\mathrm{BR}_{\mathrm{\_f\_water\_int}}$ | `BR__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{BR}_{\mathrm{\_f\_water\_pls}}$ | `BR__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{BR}_{\mathrm{\_r\_protein\_int\_pls}}$ | `BR__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}$ | `BR__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{BR}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `BR__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{BR}_{\mathrm{\_k\_vas}}$ | `BR__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_PS\_vas}}$ | `BR__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_PS\_gli}}$ | `BR__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_Cu\_is\_gli}}$ | `BR__Cu_is_gli` | unbound concentration gli interstitium brain \[mM\] |  | mmol/l |  |
| $\mathrm{BR}_{\mathrm{\_Cu\_ic\_gli}}$ | `BR__Cu_ic_gli` | unbound concentration gli intracellular space brain \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{br\_gli\_m1}}$ | `Cout_br_gli_m1` | outflow plasma concentration gli\_m1 brain \[mM\] |  | mmol/l |  |
| $\mathrm{BR}_{\mathrm{\_PS\_gli\_m1}}$ | `BR__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `BR__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue brain \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{br\_gli\_m2}}$ | `Cout_br_gli_m2` | outflow plasma concentration gli\_m2 brain \[mM\] |  | mmol/l |  |
| $\mathrm{BR}_{\mathrm{\_PS\_gli\_m2}}$ | `BR__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `BR__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue brain \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{li\_gli}}$ | `Cout_li_gli` | outflow plasma concentration gli liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_f\_water\_int}}$ | `LI__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_f\_water\_pls}}$ | `LI__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}}$ | `LI__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}$ | `LI__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `LI__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_k\_vas}}$ | `LI__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_vas}}$ | `LI__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_kps\_gli}}$ | `LI__kps_gli` | exchange per volume plasma and tissue gli \[1/min\] | $429.184549356223$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_gli}}$ | `LI__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_Cu\_is\_gli}}$ | `LI__Cu_is_gli` | unbound concentration gli interstitium liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli}}$ | `LI__Cu_ic_gli` | unbound concentration gli intracellular space liver \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{li\_gli\_m1}}$ | `Cout_li_gli_m1` | outflow plasma concentration gli\_m1 liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}$ | `LI__K_int_pls_gli_m1` | interstitial to plasma coefficient gli\_m1 |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}}$ | `LI__K_cell_pls_gli_m1` | intracellular to plasma coefficient gli\_m1 |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_kps\_gli\_m1}}$ | `LI__kps_gli_m1` | exchange per volume plasma and tissue gli\_m1 \[1/min\] | $0.0582838201898109$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_gli\_m1}}$ | `LI__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_Cu\_is\_gli\_m1}}$ | `LI__Cu_is_gli_m1` | unbound concentration gli\_m1 interstitium liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli\_m1}}$ | `LI__Cu_ic_gli_m1` | unbound concentration gli\_m1 intracellular space liver \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{li\_gli\_m2}}$ | `Cout_li_gli_m2` | outflow plasma concentration gli\_m2 liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}$ | `LI__K_int_pls_gli_m2` | interstitial to plasma coefficient gli\_m2 |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m2}}$ | `LI__K_cell_pls_gli_m2` | intracellular to plasma coefficient gli\_m2 |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_kps\_gli\_m2}}$ | `LI__kps_gli_m2` | exchange per volume plasma and tissue gli\_m2 \[1/min\] | $4.29184549356223$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_gli\_m2}}$ | `LI__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_Cu\_is\_gli\_m2}}$ | `LI__Cu_is_gli_m2` | unbound concentration gli\_m2 interstitium liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli\_m2}}$ | `LI__Cu_ic_gli_m2` | unbound concentration gli\_m2 intracellular space liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_f\_cyp2c9}}$ | `LI__f_cyp2c9` | activity CYP2C9 | $1$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_GLI2M1\_Vmax}}$ | `LI__GLI2M1_Vmax` | Vmax GLI2M1 \[mmole/min/l\] | $0.00420173251366557$ | mmol/min/l | ✓ |
| $\mathrm{LI}_{\mathrm{\_GLI2M1\_Km}}$ | `LI__GLI2M1_Km` | Km GLI2M1 \[mM\] | $0.00225$ | mmol/l | ✓ |
| $\mathrm{LI}_{\mathrm{\_M12M2\_k}}$ | `LI__M12M2_k` | clearance per volume M12M2 \[1/min\] | $0.0244949408362794$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M1BIL\_k}}$ | `LI__M1BIL_k` | clearance per volume M1BIL \[1/min\] | $0.00562567933367163$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_M2BIL\_k}}$ | `LI__M2BIL_k` | clearance per volume M2BIL \[1/min\] | $0.0313355667777878$ | 1/min | ✓ |
| $\mathrm{Cout}_{\mathrm{ki\_gli}}$ | `Cout_ki_gli` | outflow plasma concentration gli kidney \[mM\] |  | mmol/l |  |
| $\mathrm{KI}_{\mathrm{\_f\_water\_int}}$ | `KI__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_f\_water\_pls}}$ | `KI__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_r\_protein\_int\_pls}}$ | `KI__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}$ | `KI__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `KI__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{KI}_{\mathrm{\_k\_vas}}$ | `KI__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_PS\_vas}}$ | `KI__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_PS\_gli}}$ | `KI__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_Cu\_is\_gli}}$ | `KI__Cu_is_gli` | unbound concentration gli interstitium kidney \[mM\] |  | mmol/l |  |
| $\mathrm{KI}_{\mathrm{\_Cu\_ic\_gli}}$ | `KI__Cu_ic_gli` | unbound concentration gli intracellular space kidney \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ki\_gli\_m1}}$ | `Cout_ki_gli_m1` | outflow plasma concentration gli\_m1 kidney \[mM\] |  | mmol/l |  |
| $\mathrm{KI}_{\mathrm{\_PS\_gli\_m1}}$ | `KI__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `KI__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue kidney \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ki\_gli\_m2}}$ | `Cout_ki_gli_m2` | outflow plasma concentration gli\_m2 kidney \[mM\] |  | mmol/l |  |
| $\mathrm{KI}_{\mathrm{\_PS\_gli\_m2}}$ | `KI__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `KI__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue kidney \[mM\] |  | mmol/l |  |
| $\mathrm{Rurine}_{\mathrm{gli\_m1}}$ | `Rurine_gli_m1` | urinary excretion rate gli\_m1 \[mmole/min\] |  | mmol/min |  |
| $\mathrm{Rurine}_{\mathrm{gli\_m2}}$ | `Rurine_gli_m2` | urinary excretion rate gli\_m2 \[mmole/min\] |  | mmol/min |  |
| $\mathrm{Cout}_{\mathrm{st\_gli}}$ | `Cout_st_gli` | outflow plasma concentration gli stomach \[mM\] |  | mmol/l |  |
| $\mathrm{ST}_{\mathrm{\_f\_water\_int}}$ | `ST__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{ST}_{\mathrm{\_f\_water\_pls}}$ | `ST__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{ST}_{\mathrm{\_r\_protein\_int\_pls}}$ | `ST__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}$ | `ST__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{ST}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `ST__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{ST}_{\mathrm{\_k\_vas}}$ | `ST__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_PS\_vas}}$ | `ST__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_PS\_gli}}$ | `ST__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_Cu\_is\_gli}}$ | `ST__Cu_is_gli` | unbound concentration gli interstitium stomach \[mM\] |  | mmol/l |  |
| $\mathrm{ST}_{\mathrm{\_Cu\_ic\_gli}}$ | `ST__Cu_ic_gli` | unbound concentration gli intracellular space stomach \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{st\_gli\_m1}}$ | `Cout_st_gli_m1` | outflow plasma concentration gli\_m1 stomach \[mM\] |  | mmol/l |  |
| $\mathrm{ST}_{\mathrm{\_PS\_gli\_m1}}$ | `ST__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `ST__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue stomach \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{st\_gli\_m2}}$ | `Cout_st_gli_m2` | outflow plasma concentration gli\_m2 stomach \[mM\] |  | mmol/l |  |
| $\mathrm{ST}_{\mathrm{\_PS\_gli\_m2}}$ | `ST__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `ST__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue stomach \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_Vgu}}$ | `GU__Vgu` | volume intestine \[l\] |  | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_vas\_gu}}$ | `GU__f_vas_gu` | vascular fraction intestine |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_int\_gu}}$ | `GU__f_int_gu` | interstitial fraction intestine |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_st}}$ | `GU__T_st` | transit time stomach \[min\] | $22.79$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_du}}$ | `GU__T_du` | transit time duodenum \[min\] | $14.3$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_du}}$ | `GU__f_area_du` | absorption area factor duodenum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_jej1}}$ | `GU__T_jej1` | transit time upper jejunum \[min\] | $35.74$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_jej1}}$ | `GU__f_area_jej1` | absorption area factor upper jejunum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_jej2}}$ | `GU__T_jej2` | transit time lower jejunum \[min\] | $35.74$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_jej2}}$ | `GU__f_area_jej2` | absorption area factor lower jejunum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_ile1}}$ | `GU__T_ile1` | transit time upper ileum \[min\] | $53.11$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_ile1}}$ | `GU__f_area_ile1` | absorption area factor upper ileum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_ile2}}$ | `GU__T_ile2` | transit time lower ileum \[min\] | $53.11$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_ile2}}$ | `GU__f_area_ile2` | absorption area factor lower ileum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_cae}}$ | `GU__T_cae` | transit time caecum \[min\] | $339$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_cae}}$ | `GU__f_area_cae` | absorption area factor caecum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_asc}}$ | `GU__T_asc` | transit time colon ascendens \[min\] | $339$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_asc}}$ | `GU__f_area_asc` | absorption area factor colon ascendens | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_tra}}$ | `GU__T_tra` | transit time colon transversum \[min\] | $342$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_tra}}$ | `GU__f_area_tra` | absorption area factor colon transversum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_des}}$ | `GU__T_des` | transit time colon descendens \[min\] | $342$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_des}}$ | `GU__f_area_des` | absorption area factor colon descendens | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_sig}}$ | `GU__T_sig` | transit time colon sigmoid \[min\] | $372$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_sig}}$ | `GU__f_area_sig` | absorption area factor colon sigmoid | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_rec}}$ | `GU__T_rec` | transit time rectum \[min\] | $372$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_rec}}$ | `GU__f_area_rec` | absorption area factor rectum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_st\_fed}}$ | `GU__T_st_fed` | transit time stomach fed \[min\] | $63.48$ | min | ✓ |
| $\mathrm{Cout}_{\mathrm{si\_gli}}$ | `Cout_si_gli` | outflow plasma concentration gli small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_Qgu}}$ | `GU__Qgu` | blood flow intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_water\_int}}$ | `GU__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_water\_pls}}$ | `GU__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_r\_protein\_int\_pls}}$ | `GU__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}$ | `GU__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `GU__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_k\_vas}}$ | `GU__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_vas}}$ | `GU__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_gli}}$ | `GU__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_is\_gli}}$ | `GU__Cu_is_gli` | unbound concentration gli interstitium small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_Cu\_ic\_gli}}$ | `GU__Cu_ic_gli` | unbound concentration gli intracellular space small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{si\_gli\_m1}}$ | `Cout_si_gli_m1` | outflow plasma concentration gli\_m1 small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_gli\_m1}}$ | `GU__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `GU__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{si\_gli\_m2}}$ | `Cout_si_gli_m2` | outflow plasma concentration gli\_m2 small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_gli\_m2}}$ | `GU__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `GU__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue small intestine \[mM\] |  | mmol/l |  |
| $T_{\mathrm{st\_eff}}$ | `T_st_eff` | transit time stomach \[min\] |  | min | ✓ |
| $\mathrm{Cout}_{\mathrm{sp\_gli}}$ | `Cout_sp_gli` | outflow plasma concentration gli spleen \[mM\] |  | mmol/l |  |
| $\mathrm{SP}_{\mathrm{\_f\_water\_int}}$ | `SP__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{SP}_{\mathrm{\_f\_water\_pls}}$ | `SP__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{SP}_{\mathrm{\_r\_protein\_int\_pls}}$ | `SP__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}$ | `SP__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{SP}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `SP__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{SP}_{\mathrm{\_k\_vas}}$ | `SP__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_PS\_vas}}$ | `SP__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_PS\_gli}}$ | `SP__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_Cu\_is\_gli}}$ | `SP__Cu_is_gli` | unbound concentration gli interstitium spleen \[mM\] |  | mmol/l |  |
| $\mathrm{SP}_{\mathrm{\_Cu\_ic\_gli}}$ | `SP__Cu_ic_gli` | unbound concentration gli intracellular space spleen \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sp\_gli\_m1}}$ | `Cout_sp_gli_m1` | outflow plasma concentration gli\_m1 spleen \[mM\] |  | mmol/l |  |
| $\mathrm{SP}_{\mathrm{\_PS\_gli\_m1}}$ | `SP__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `SP__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue spleen \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sp\_gli\_m2}}$ | `Cout_sp_gli_m2` | outflow plasma concentration gli\_m2 spleen \[mM\] |  | mmol/l |  |
| $\mathrm{SP}_{\mathrm{\_PS\_gli\_m2}}$ | `SP__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `SP__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue spleen \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{pa\_gli}}$ | `Cout_pa_gli` | outflow plasma concentration gli pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{PA}_{\mathrm{\_f\_water\_int}}$ | `PA__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{PA}_{\mathrm{\_f\_water\_pls}}$ | `PA__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{PA}_{\mathrm{\_r\_protein\_int\_pls}}$ | `PA__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}$ | `PA__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{PA}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `PA__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{PA}_{\mathrm{\_k\_vas}}$ | `PA__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_PS\_vas}}$ | `PA__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_PS\_gli}}$ | `PA__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_Cu\_is\_gli}}$ | `PA__Cu_is_gli` | unbound concentration gli interstitium pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{PA}_{\mathrm{\_Cu\_ic\_gli}}$ | `PA__Cu_ic_gli` | unbound concentration gli intracellular space pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{pa\_gli\_m1}}$ | `Cout_pa_gli_m1` | outflow plasma concentration gli\_m1 pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{PA}_{\mathrm{\_PS\_gli\_m1}}$ | `PA__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `PA__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{pa\_gli\_m2}}$ | `Cout_pa_gli_m2` | outflow plasma concentration gli\_m2 pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{PA}_{\mathrm{\_PS\_gli\_m2}}$ | `PA__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `PA__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{mu\_gli}}$ | `Cout_mu_gli` | outflow plasma concentration gli muscle \[mM\] |  | mmol/l |  |
| $\mathrm{MU}_{\mathrm{\_f\_water\_int}}$ | `MU__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{MU}_{\mathrm{\_f\_water\_pls}}$ | `MU__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{MU}_{\mathrm{\_r\_protein\_int\_pls}}$ | `MU__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}$ | `MU__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{MU}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `MU__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{MU}_{\mathrm{\_k\_vas}}$ | `MU__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_PS\_vas}}$ | `MU__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_PS\_gli}}$ | `MU__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_Cu\_is\_gli}}$ | `MU__Cu_is_gli` | unbound concentration gli interstitium muscle \[mM\] |  | mmol/l |  |
| $\mathrm{MU}_{\mathrm{\_Cu\_ic\_gli}}$ | `MU__Cu_ic_gli` | unbound concentration gli intracellular space muscle \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{mu\_gli\_m1}}$ | `Cout_mu_gli_m1` | outflow plasma concentration gli\_m1 muscle \[mM\] |  | mmol/l |  |
| $\mathrm{MU}_{\mathrm{\_PS\_gli\_m1}}$ | `MU__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `MU__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue muscle \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{mu\_gli\_m2}}$ | `Cout_mu_gli_m2` | outflow plasma concentration gli\_m2 muscle \[mM\] |  | mmol/l |  |
| $\mathrm{MU}_{\mathrm{\_PS\_gli\_m2}}$ | `MU__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `MU__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue muscle \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sk\_gli}}$ | `Cout_sk_gli` | outflow plasma concentration gli skin \[mM\] |  | mmol/l |  |
| $\mathrm{SK}_{\mathrm{\_f\_water\_int}}$ | `SK__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{SK}_{\mathrm{\_f\_water\_pls}}$ | `SK__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{SK}_{\mathrm{\_r\_protein\_int\_pls}}$ | `SK__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}$ | `SK__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{SK}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `SK__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{SK}_{\mathrm{\_k\_vas}}$ | `SK__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_PS\_vas}}$ | `SK__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_PS\_gli}}$ | `SK__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_Cu\_is\_gli}}$ | `SK__Cu_is_gli` | unbound concentration gli interstitium skin \[mM\] |  | mmol/l |  |
| $\mathrm{SK}_{\mathrm{\_Cu\_ic\_gli}}$ | `SK__Cu_ic_gli` | unbound concentration gli intracellular space skin \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sk\_gli\_m1}}$ | `Cout_sk_gli_m1` | outflow plasma concentration gli\_m1 skin \[mM\] |  | mmol/l |  |
| $\mathrm{SK}_{\mathrm{\_PS\_gli\_m1}}$ | `SK__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `SK__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue skin \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sk\_gli\_m2}}$ | `Cout_sk_gli_m2` | outflow plasma concentration gli\_m2 skin \[mM\] |  | mmol/l |  |
| $\mathrm{SK}_{\mathrm{\_PS\_gli\_m2}}$ | `SK__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `SK__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue skin \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ad\_gli}}$ | `Cout_ad_gli` | outflow plasma concentration gli adipose \[mM\] |  | mmol/l |  |
| $\mathrm{AD}_{\mathrm{\_f\_water\_int}}$ | `AD__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{AD}_{\mathrm{\_f\_water\_pls}}$ | `AD__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{AD}_{\mathrm{\_r\_protein\_int\_pls}}$ | `AD__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}$ | `AD__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{AD}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `AD__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{AD}_{\mathrm{\_k\_vas}}$ | `AD__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_PS\_vas}}$ | `AD__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_PS\_gli}}$ | `AD__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_Cu\_is\_gli}}$ | `AD__Cu_is_gli` | unbound concentration gli interstitium adipose \[mM\] |  | mmol/l |  |
| $\mathrm{AD}_{\mathrm{\_Cu\_ic\_gli}}$ | `AD__Cu_ic_gli` | unbound concentration gli intracellular space adipose \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ad\_gli\_m1}}$ | `Cout_ad_gli_m1` | outflow plasma concentration gli\_m1 adipose \[mM\] |  | mmol/l |  |
| $\mathrm{AD}_{\mathrm{\_PS\_gli\_m1}}$ | `AD__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `AD__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue adipose \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ad\_gli\_m2}}$ | `Cout_ad_gli_m2` | outflow plasma concentration gli\_m2 adipose \[mM\] |  | mmol/l |  |
| $\mathrm{AD}_{\mathrm{\_PS\_gli\_m2}}$ | `AD__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `AD__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue adipose \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{bo\_gli}}$ | `Cout_bo_gli` | outflow plasma concentration gli bone \[mM\] |  | mmol/l |  |
| $\mathrm{BO}_{\mathrm{\_f\_water\_int}}$ | `BO__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{BO}_{\mathrm{\_f\_water\_pls}}$ | `BO__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{BO}_{\mathrm{\_r\_protein\_int\_pls}}$ | `BO__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}$ | `BO__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{BO}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `BO__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{BO}_{\mathrm{\_k\_vas}}$ | `BO__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_PS\_vas}}$ | `BO__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_PS\_gli}}$ | `BO__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_Cu\_is\_gli}}$ | `BO__Cu_is_gli` | unbound concentration gli interstitium bone \[mM\] |  | mmol/l |  |
| $\mathrm{BO}_{\mathrm{\_Cu\_ic\_gli}}$ | `BO__Cu_ic_gli` | unbound concentration gli intracellular space bone \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{bo\_gli\_m1}}$ | `Cout_bo_gli_m1` | outflow plasma concentration gli\_m1 bone \[mM\] |  | mmol/l |  |
| $\mathrm{BO}_{\mathrm{\_PS\_gli\_m1}}$ | `BO__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `BO__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue bone \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{bo\_gli\_m2}}$ | `Cout_bo_gli_m2` | outflow plasma concentration gli\_m2 bone \[mM\] |  | mmol/l |  |
| $\mathrm{BO}_{\mathrm{\_PS\_gli\_m2}}$ | `BO__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `BO__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue bone \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{go\_gli}}$ | `Cout_go_gli` | outflow plasma concentration gli gonads \[mM\] |  | mmol/l |  |
| $\mathrm{GO}_{\mathrm{\_f\_water\_int}}$ | `GO__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{GO}_{\mathrm{\_f\_water\_pls}}$ | `GO__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{GO}_{\mathrm{\_r\_protein\_int\_pls}}$ | `GO__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}$ | `GO__K_int_pls_gli` | interstitial to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{GO}_{\mathrm{\_K\_cell\_pls\_gli}}$ | `GO__K_cell_pls_gli` | intracellular to plasma coefficient gli |  | \- | ✓ |
| $\mathrm{GO}_{\mathrm{\_k\_vas}}$ | `GO__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_PS\_vas}}$ | `GO__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_PS\_gli}}$ | `GO__PS_gli` | exchange plasma and tissue gli \[l/min\] |  | l/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_Cu\_is\_gli}}$ | `GO__Cu_is_gli` | unbound concentration gli interstitium gonads \[mM\] |  | mmol/l |  |
| $\mathrm{GO}_{\mathrm{\_Cu\_ic\_gli}}$ | `GO__Cu_ic_gli` | unbound concentration gli intracellular space gonads \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{go\_gli\_m1}}$ | `Cout_go_gli_m1` | outflow plasma concentration gli\_m1 gonads \[mM\] |  | mmol/l |  |
| $\mathrm{GO}_{\mathrm{\_PS\_gli\_m1}}$ | `GO__PS_gli_m1` | exchange plasma and tissue gli\_m1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_Cu\_ti\_gli\_m1}}$ | `GO__Cu_ti_gli_m1` | unbound concentration gli\_m1 tissue gonads \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{go\_gli\_m2}}$ | `Cout_go_gli_m2` | outflow plasma concentration gli\_m2 gonads \[mM\] |  | mmol/l |  |
| $\mathrm{GO}_{\mathrm{\_PS\_gli\_m2}}$ | `GO__PS_gli_m2` | exchange plasma and tissue gli\_m2 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_Cu\_ti\_gli\_m2}}$ | `GO__Cu_ti_gli_m2` | unbound concentration gli\_m2 tissue gonads \[mM\] |  | mmol/l |  |

## Initial values and assignment rules

The model starts with these values at $t = 0$.

$$
\begin{aligned}
\mathrm{Car}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{Car}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Car}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{Cve}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{Cve}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Cve}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{Cpo}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{Cpo}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Cpo}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{Afeces}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{Cbile}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{Aurine}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Afeces}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Cbile}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{Aurine}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{Afeces}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{Cbile}_{\mathrm{gli\_m2}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cpl\_gli}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cis\_gli}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cic\_gli}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}} &= 0 \\[1ex]
\mathrm{BSA}_{\mathrm{ref}} &= 0.007184 \cdot \mathopen{}\left(\frac{\mathrm{BW}_{\mathrm{ref}}}{1}\right)^{0.425} \cdot \mathopen{}\left(\frac{\mathrm{HEIGHT}_{\mathrm{ref}}}{1}\right)^{0.725} \\[1ex]
\mathrm{FFM}_{\mathrm{ref}} &= \frac{\mathrm{BW}_{\mathrm{ref}} \cdot 9270}{8780 + \frac{244 \cdot \frac{\mathrm{BW}_{\mathrm{ref}}}{1}}{\mathopen{}\left(\frac{\mathrm{HEIGHT}_{\mathrm{ref}}}{100}\right)^{2}}} \cdot \mathrm{fage}_{\mathrm{FFM}} \\[1ex]
\mathrm{HCT}_{\mathrm{ref}} &= 0.38 \cdot \mathrm{fage}_{\mathrm{HCT}} \\[1ex]
\mathrm{fage}_{\mathrm{Qrest}} &= \frac{1 - 0.130406433384047 \cdot \mathrm{fage}_{\mathrm{Qbr}} \cdot \mathrm{fsex}_{\mathrm{Qbr}}}{0.869593566615953} \\[1ex]
\mathrm{fage}_{\mathrm{Qother}} &= \frac{1 - 0.130406433384047 - 0.0706368180830254 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0543360139100196 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0108672027820039 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.119539230602043 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0326016083460117 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0108672027820039 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.184742447294067 \cdot \mathrm{fage}_{\mathrm{Qki}}}{0.386003042816779} \\[1ex]
\mathrm{fQhe} &= 0.0543360139100196 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQbr} &= 0.130406433384047 \cdot \mathrm{fage}_{\mathrm{Qbr}} \cdot \mathrm{fsex}_{\mathrm{Qbr}} \\[1ex]
\mathrm{fQli} &= 0.0706368180830254 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQki} &= 0.184742447294067 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qki}} \\[1ex]
\mathrm{fQst} &= 0.0108672027820039 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQsi} &= 0.119539230602043 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQla} &= 0.0543360139100196 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQsp} &= 0.0326016083460117 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQpa} &= 0.0108672027820039 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQmu} &= 0.130406433384047 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQsk} &= 0.0543360139100196 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQad} &= 0.0923712236470333 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQbo} &= 0.0543360139100196 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQgo} &= 0.000217344055640078 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{BMI} &= \frac{\frac{\mathrm{BW}}{1}}{\mathopen{}\left(\frac{\mathrm{HEIGHT}}{100}\right)^{2}} \cdot 1 \\[1ex]
\mathrm{BSA} &= 0.007184 \cdot \mathopen{}\left(\frac{\mathrm{BW}}{1}\right)^{0.425} \cdot \mathopen{}\left(\frac{\mathrm{HEIGHT}}{1}\right)^{0.725} \\[1ex]
\mathrm{FFM} &= \frac{\mathrm{BW} \cdot 9270}{8780 + \frac{244 \cdot \mathrm{BMI}}{1}} \cdot \mathrm{fage}_{\mathrm{FFM}} \\[1ex]
\mathrm{Mbr} &= \mathrm{Mbr}_{\mathrm{ref}} \\[1ex]
\mathrm{Msk} &= \frac{\mathrm{Msk}_{\mathrm{ref}} \cdot \mathrm{BSA}}{\mathrm{BSA}_{\mathrm{ref}}} \\[1ex]
\mathrm{SV}_{\mathrm{tis}} &= \frac{\mathrm{FFM} - \mathrm{Mbr} - \mathrm{Msk}}{\mathrm{FFM}_{\mathrm{ref}} - \mathrm{Mbr}_{\mathrm{ref}} - \mathrm{Msk}_{\mathrm{ref}}} \\[1ex]
\mathrm{Vblood} &= \mathrm{Vblood}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mlu} &= \mathrm{Mlu}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mhe} &= \mathrm{Mhe}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mli} &= \mathrm{Mli}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mst} &= \mathrm{Mst}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Msi} &= \mathrm{Msi}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mla} &= \mathrm{Mla}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Msp} &= \mathrm{Msp}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mpa} &= \mathrm{Mpa}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mmu} &= \mathrm{Mmu}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mbo} &= \mathrm{Mbo}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mgo} &= \mathrm{Mgo}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Vlu} &= \frac{\mathrm{Mlu}}{1} + 0.125 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vhe} &= \frac{\mathrm{Mhe}}{1} + 0.01 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vbr} &= \frac{\mathrm{Mbr}}{1.04} + 0.012 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vli} &= \frac{\mathrm{Mli}}{1} + 0.1 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vst} &= \frac{\mathrm{Mst}}{1.045} + 0.01 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsi} &= \frac{\mathrm{Msi}}{1.045} + 0.038 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vla} &= \frac{\mathrm{Mla}}{1.045} + 0.022 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsp} &= \frac{\mathrm{Msp}}{1.06} + 0.014 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vpa} &= \frac{\mathrm{Mpa}}{1} + 0.006 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vmu} &= \frac{\mathrm{Mmu}}{1} + 0.105 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsk} &= \frac{\mathrm{Msk}}{1.1} + 0.03 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vbo} &= \frac{\mathrm{Mbo}}{1.3} + 0.07 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vgo} &= \frac{\mathrm{Mgo}}{1.05} + 0.0002 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Var} &= \mathrm{fVar} \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vve} &= \mathrm{fVve} \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vpo} &= \mathrm{fVpo} \cdot \mathrm{Vblood} \\[1ex]
f_{\mathrm{vas\_lu}} &= \frac{0.125 \cdot \mathrm{Vblood}}{\mathrm{Vlu}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vti}} &= \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right) \\[1ex]
f_{\mathrm{int\_lu}} &= 0.2 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right) \\[1ex]
\mathrm{LU}_{\mathrm{\_Vis}} &= \mathrm{Vlu} \cdot f_{\mathrm{int\_lu}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vic}} &= \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}} - f_{\mathrm{int\_lu}}\right) \\[1ex]
f_{\mathrm{vas\_he}} &= \frac{0.01 \cdot \mathrm{Vblood}}{\mathrm{Vhe}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Vti}} &= \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right) \\[1ex]
f_{\mathrm{int\_he}} &= 0.250028898393249 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right) \\[1ex]
\mathrm{HE}_{\mathrm{\_Vis}} &= \mathrm{Vhe} \cdot f_{\mathrm{int\_he}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Vic}} &= \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}} - f_{\mathrm{int\_he}}\right) \\[1ex]
f_{\mathrm{vas\_br}} &= \frac{0.012 \cdot \mathrm{Vblood}}{\mathrm{Vbr}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Vti}} &= \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right) \\[1ex]
f_{\mathrm{int\_br}} &= 0.0050004668485647 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right) \\[1ex]
\mathrm{BR}_{\mathrm{\_Vis}} &= \mathrm{Vbr} \cdot f_{\mathrm{int\_br}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Vic}} &= \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}} - f_{\mathrm{int\_br}}\right) \\[1ex]
f_{\mathrm{vas\_li}} &= \frac{0.1 \cdot \mathrm{Vblood}}{\mathrm{Vli}} \\[1ex]
f_{\mathrm{int\_li}} &= 0.23002173635085 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_li}}\right) \\[1ex]
f_{\mathrm{vas\_st}} &= \frac{0.01 \cdot \mathrm{Vblood}}{\mathrm{Vst}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Vti}} &= \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right) \\[1ex]
f_{\mathrm{int\_st}} &= 0.0959974176888315 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right) \\[1ex]
\mathrm{ST}_{\mathrm{\_Vis}} &= \mathrm{Vst} \cdot f_{\mathrm{int\_st}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Vic}} &= \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}} - f_{\mathrm{int\_st}}\right) \\[1ex]
f_{\mathrm{vas\_si}} &= \frac{0.038 \cdot \mathrm{Vblood}}{\mathrm{Vsi}} \\[1ex]
f_{\mathrm{int\_si}} &= 0.0959989934574736 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \\[1ex]
f_{\mathrm{vas\_la}} &= \frac{0.022 \cdot \mathrm{Vblood}}{\mathrm{Vla}} \\[1ex]
f_{\mathrm{int\_la}} &= 0.0960029977516862 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \\[1ex]
f_{\mathrm{vas\_sp}} &= \frac{0.014 \cdot \mathrm{Vblood}}{\mathrm{Vsp}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Vti}} &= \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right) \\[1ex]
f_{\mathrm{int\_sp}} &= 0.254950137303078 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right) \\[1ex]
\mathrm{SP}_{\mathrm{\_Vis}} &= \mathrm{Vsp} \cdot f_{\mathrm{int\_sp}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Vic}} &= \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}} - f_{\mathrm{int\_sp}}\right) \\[1ex]
f_{\mathrm{vas\_pa}} &= \frac{0.006 \cdot \mathrm{Vblood}}{\mathrm{Vpa}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Vti}} &= \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right) \\[1ex]
f_{\mathrm{int\_pa}} &= 0.0959966539196941 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right) \\[1ex]
\mathrm{PA}_{\mathrm{\_Vis}} &= \mathrm{Vpa} \cdot f_{\mathrm{int\_pa}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Vic}} &= \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}} - f_{\mathrm{int\_pa}}\right) \\[1ex]
f_{\mathrm{vas\_mu}} &= \frac{0.105 \cdot \mathrm{Vblood}}{\mathrm{Vmu}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Vti}} &= \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right) \\[1ex]
f_{\mathrm{int\_mu}} &= 0.150029678449352 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right) \\[1ex]
\mathrm{MU}_{\mathrm{\_Vis}} &= \mathrm{Vmu} \cdot f_{\mathrm{int\_mu}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Vic}} &= \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}} - f_{\mathrm{int\_mu}}\right) \\[1ex]
f_{\mathrm{vas\_sk}} &= \frac{0.03 \cdot \mathrm{Vblood}}{\mathrm{Vsk}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Vti}} &= \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right) \\[1ex]
f_{\mathrm{int\_sk}} &= 0.599993664269649 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right) \\[1ex]
\mathrm{SK}_{\mathrm{\_Vis}} &= \mathrm{Vsk} \cdot f_{\mathrm{int\_sk}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Vic}} &= \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}} - f_{\mathrm{int\_sk}}\right) \\[1ex]
f_{\mathrm{vas\_bo}} &= \frac{0.07 \cdot \mathrm{Vblood}}{\mathrm{Vbo}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Vti}} &= \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right) \\[1ex]
f_{\mathrm{int\_bo}} &= 0.100002091000335 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right) \\[1ex]
\mathrm{BO}_{\mathrm{\_Vis}} &= \mathrm{Vbo} \cdot f_{\mathrm{int\_bo}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Vic}} &= \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}} - f_{\mathrm{int\_bo}}\right) \\[1ex]
f_{\mathrm{vas\_go}} &= \frac{0.0002 \cdot \mathrm{Vblood}}{\mathrm{Vgo}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Vti}} &= \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right) \\[1ex]
f_{\mathrm{int\_go}} &= 0.0960030084882347 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right) \\[1ex]
\mathrm{GO}_{\mathrm{\_Vis}} &= \mathrm{Vgo} \cdot f_{\mathrm{int\_go}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Vic}} &= \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}} - f_{\mathrm{int\_go}}\right) \\[1ex]
\mathrm{CO}_{\mathrm{base}} &= \mathrm{CO}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \cdot f_{\mathrm{cardiac\_function}} \cdot \mathrm{fsex}_{\mathrm{CO}} \\[1ex]
\mathrm{fcp}_{\mathrm{functional\_liver}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1018 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.8982 - 0.1128 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7854 - 0.1199 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.6655 & \text{otherwise} \end{cases} \\[1ex]
f_{\mathrm{functional}} &= \mathrm{fcp}_{\mathrm{functional\_liver}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vis}} &= \mathrm{Vli} \cdot f_{\mathrm{int\_li}} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vic}} &= \mathrm{Vli} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0.3 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1.3 + 1 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 2.3 + 1.1 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 3.4 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.12 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.88 - 0.23 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.65 - 0.17 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.48 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{cardiac\_index}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0.099 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1.099 + 0.111 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 1.21 + 0.15 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 1.36 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{gfr}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1 - 0.3 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7 - 0.34 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.36 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1355 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.8645 - 0.1847 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.6798 - 0.1906 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.4892 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{agp}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.4 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.6 - 0.0399999999999999 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.56 - 0.26 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.3 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.0768 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.9232 - 0.1821 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7411 - 0.0179 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.7232 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{shunt}} &= \begin{cases} 0 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 0 + 0.399489795918367 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.399489795918367 + 0.298469387755102 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.697959183673469 + 0.114795918367347 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.812755102040816 & \text{otherwise} \end{cases} \\[1ex]
f_{\mathrm{shunt}} &= \mathrm{fcp}_{\mathrm{shunt}} \\[1ex]
\mathrm{fcp}_{\mathrm{cyp2c9}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.0947 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.9053 - 0.1901 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7152 - 0.3002 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.415 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{rest\_flow}} &= 1 + \frac{\mathrm{fcp}_{\mathrm{cardiac\_index}} - 1 - \mathrm{fQli} \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} - 1\right) - \mathrm{fQki} \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{kidney\_flow}} - 1\right)}{\mathrm{fQhe} + \mathrm{fQmu} + \mathrm{fQsk} + \mathrm{fQad} + \mathrm{fQbo} + \mathrm{fQgo}} \\[1ex]
\mathrm{eGFR} &= 0.114698036359284 \cdot f_{\mathrm{renal\_function}} \\[1ex]
\mathrm{fckd}_{\mathrm{plasma\_protein}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 + \frac{0.45 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1.45 + \frac{0.75 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 2.2 + \frac{0.3 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 2.5 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.0651 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.9349 + \frac{-0.0491999999999999 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.8857 + \frac{-0.0948 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.7909 + \frac{-0.0803 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.7106 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{kidney\_volume}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.2288 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.7712 + \frac{-0.2145 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.5567 + \frac{-0.1384 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.4183 + \frac{-0.0839 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.3344 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{gastric\_emptying\_time}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 + \frac{0.6 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1.6 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1.6 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{si\_transit\_time}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 + \frac{0.4 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1.4 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1.4 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.0346 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.9654 + \frac{-0.0346000000000001 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.9308 + \frac{-0.0187999999999999 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.912 + \frac{-0.0567000000000001 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.8553 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{albumin\_binding}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 + \frac{-0.0590000000000001 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.941 + \frac{-0.102 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.839 + \frac{-0.17 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.669 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{liver\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1272 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8728 - 0.1272 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.7456 - 0.2189 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5267 - 0.0604999999999999 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.4662 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1208 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8792 - 0.1208 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.7584 - 0.2092 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5492 + 0.0806 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.6298 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{peripheral\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1756 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8244 - 0.1756 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.6488 - 0.0779000000000001 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5709 - 0.1055 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.4654 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.2 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.8 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{agp}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 + 0.77 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 1.77 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.9 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fsex}_{\mathrm{albumin}} &= 0.939819933659769 \\[1ex]
\mathrm{fimp}_{\mathrm{Qhe}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qhe} &= \mathrm{fQhe} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qhe}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qbr}} &= 1 \\[1ex]
\mathrm{Qbr} &= \mathrm{fQbr} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qbr}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qli}} &= \mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} \cdot \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qli} &= \mathrm{fQli} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qli}} \\[1ex]
\mathrm{Qha} &= \mathrm{Qli} \\[1ex]
\mathrm{fimp}_{\mathrm{Qki}} &= \mathrm{fcp}_{\mathrm{kidney\_flow}} \cdot \mathrm{fckd}_{\mathrm{kidney\_flow}} \cdot \mathrm{fhf}_{\mathrm{kidney\_flow}} \\[1ex]
\mathrm{Qki} &= \mathrm{fQki} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qki}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qst}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qst} &= \mathrm{fQst} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qst}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsi}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qsi} &= \mathrm{fQsi} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsi}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qla}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qla} &= \mathrm{fQla} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qla}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsp}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qsp} &= \mathrm{fQsp} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsp}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qpa}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qpa} &= \mathrm{fQpa} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qpa}} \\[1ex]
\mathrm{Qpo} &= \mathrm{Qst} + \mathrm{Qsi} + \mathrm{Qla} + \mathrm{Qsp} \\
&\quad {} + \mathrm{Qpa} \\[1ex]
\mathrm{Qh} &= \mathrm{Qha} + \mathrm{Qpo} \\[1ex]
\mathrm{fimp}_{\mathrm{Qmu}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qmu} &= \mathrm{fQmu} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qmu}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsk}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qsk} &= \mathrm{fQsk} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsk}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qad}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qad} &= \mathrm{fQad} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qad}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qbo}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qbo} &= \mathrm{fQbo} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qbo}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qgo}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qgo} &= \mathrm{fQgo} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qgo}} \\[1ex]
\mathrm{fimp}_{\mathrm{CO}} &= 1 + \mathrm{fQbr} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qbr}} - 1\right) + \mathrm{fQli} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qli}} - 1\right) + \mathrm{fQki} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qki}} - 1\right) \\
&\quad {} + \mathrm{fQst} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qst}} - 1\right) + \mathrm{fQsi} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qsi}} - 1\right) + \mathrm{fQla} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qla}} - 1\right) + \mathrm{fQsp} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qsp}} - 1\right) \\
&\quad {} + \mathrm{fQpa} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qpa}} - 1\right) + \mathopen{}\left(\mathrm{fQhe} + \mathrm{fQbo} + \mathrm{fQgo}\right) \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{rest\_flow}} - 1\right) + \mathopen{}\left(\mathrm{fQmu} + \mathrm{fQsk} + \mathrm{fQad}\right) \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} - 1\right) \\[1ex]
\mathrm{CO} &= \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{CO}} \\[1ex]
\mathrm{Qlu} &= \mathrm{CO} \\[1ex]
\mathrm{fimp}_{\mathrm{GFR}} &= \mathrm{fcp}_{\mathrm{gfr}} \cdot \mathrm{fhf}_{\mathrm{kidney\_flow}} \\[1ex]
\mathrm{GFR}_{\mathrm{base}} &= \frac{\mathrm{GFR}_{\mathrm{ref}} \cdot \mathrm{BSA}}{1.64405604477236} \cdot \mathrm{fage}_{\mathrm{GFR}} \cdot \mathrm{fimp}_{\mathrm{GFR}} \\[1ex]
\mathrm{GFR} &= \mathrm{GFR}_{\mathrm{base}} \cdot f_{\mathrm{renal\_function}} \\[1ex]
\mathrm{fimp}_{\mathrm{HCT}} &= \mathrm{fcp}_{\mathrm{hematocrit}} \cdot \mathrm{fckd}_{\mathrm{hematocrit}} \cdot \mathrm{fca}_{\mathrm{hematocrit}} \\[1ex]
\mathrm{HCT} &= \mathrm{HCT}_{\mathrm{ref}} \cdot \mathrm{fimp}_{\mathrm{HCT}} \\[1ex]
\mathrm{Var}_{\mathrm{pl}} &= \mathrm{Var} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Var}_{\mathrm{bc}} &= \mathrm{Var} \cdot \mathrm{HCT} \\[1ex]
\mathrm{Vve}_{\mathrm{pl}} &= \mathrm{Vve} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vve}_{\mathrm{bc}} &= \mathrm{Vve} \cdot \mathrm{HCT} \\[1ex]
\mathrm{Vpo}_{\mathrm{pl}} &= \mathrm{Vpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vpo}_{\mathrm{bc}} &= \mathrm{Vpo} \cdot \mathrm{HCT} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vpl}} &= \mathrm{Vlu} \cdot f_{\mathrm{vas\_lu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{HE}_{\mathrm{\_Vpl}} &= \mathrm{Vhe} \cdot f_{\mathrm{vas\_he}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{BR}_{\mathrm{\_Vpl}} &= \mathrm{Vbr} \cdot f_{\mathrm{vas\_br}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{LI}_{\mathrm{\_Vpl}} &= \mathrm{Vli} \cdot f_{\mathrm{vas\_li}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{ST}_{\mathrm{\_Vpl}} &= \mathrm{Vst} \cdot f_{\mathrm{vas\_st}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{SP}_{\mathrm{\_Vpl}} &= \mathrm{Vsp} \cdot f_{\mathrm{vas\_sp}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{PA}_{\mathrm{\_Vpl}} &= \mathrm{Vpa} \cdot f_{\mathrm{vas\_pa}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{MU}_{\mathrm{\_Vpl}} &= \mathrm{Vmu} \cdot f_{\mathrm{vas\_mu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{SK}_{\mathrm{\_Vpl}} &= \mathrm{Vsk} \cdot f_{\mathrm{vas\_sk}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{BO}_{\mathrm{\_Vpl}} &= \mathrm{Vbo} \cdot f_{\mathrm{vas\_bo}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{GO}_{\mathrm{\_Vpl}} &= \mathrm{Vgo} \cdot f_{\mathrm{vas\_go}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{fimp}_{\mathrm{Mki}} &= \mathrm{fckd}_{\mathrm{kidney\_volume}} \\[1ex]
\mathrm{Mki} &= \mathrm{Mki}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \cdot \mathrm{fimp}_{\mathrm{Mki}} \\[1ex]
\mathrm{Mlean} &= \mathrm{Mlu} + \mathrm{Mhe} + \mathrm{Mbr} + \mathrm{Mli} \\
&\quad {} + \mathrm{Mki} + \mathrm{Mst} + \mathrm{Msi} + \mathrm{Mla} \\
&\quad {} + \mathrm{Msp} + \mathrm{Mpa} + \mathrm{Mmu} + \mathrm{Msk} \\
&\quad {} + \mathrm{Mbo} + \mathrm{Mgo} \\[1ex]
\mathrm{Mad} &= \mathrm{BW} - \mathrm{Mlean} - \mathrm{Vblood} \cdot 1.06 \\[1ex]
\mathrm{Vki} &= \frac{\mathrm{Mki}}{1.05} + 0.02 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vad} &= \frac{\mathrm{Mad}}{1} + 0.085 \cdot \mathrm{Vblood} \\[1ex]
f_{\mathrm{vas\_ki}} &= \frac{0.02 \cdot \mathrm{Vblood}}{\mathrm{Vki}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Vpl}} &= \mathrm{Vki} \cdot f_{\mathrm{vas\_ki}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{KI}_{\mathrm{\_Vti}} &= \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right) \\[1ex]
f_{\mathrm{int\_ki}} &= 0.164957819597664 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right) \\[1ex]
\mathrm{KI}_{\mathrm{\_Vis}} &= \mathrm{Vki} \cdot f_{\mathrm{int\_ki}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Vic}} &= \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}} - f_{\mathrm{int\_ki}}\right) \\[1ex]
f_{\mathrm{vas\_ad}} &= \frac{0.085 \cdot \mathrm{Vblood}}{\mathrm{Vad}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Vpl}} &= \mathrm{Vad} \cdot f_{\mathrm{vas\_ad}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{AD}_{\mathrm{\_Vti}} &= \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right) \\[1ex]
f_{\mathrm{int\_ad}} &= 0.140001017449255 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right) \\[1ex]
\mathrm{AD}_{\mathrm{\_Vis}} &= \mathrm{Vad} \cdot f_{\mathrm{int\_ad}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Vic}} &= \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}} - f_{\mathrm{int\_ad}}\right) \\[1ex]
\mathrm{fimp}_{\mathrm{albumin}} &= \mathrm{fcp}_{\mathrm{albumin}} \cdot \mathrm{fca}_{\mathrm{albumin}} \cdot \mathrm{fsex}_{\mathrm{albumin}} \\[1ex]
\mathrm{fimp}_{\mathrm{agp}} &= \mathrm{fcp}_{\mathrm{agp}} \cdot \mathrm{fca}_{\mathrm{agp}} \\[1ex]
\mathrm{fimp}_{\mathrm{plasma\_protein}} &= \mathrm{fckd}_{\mathrm{plasma\_protein}} \\[1ex]
\mathrm{fimp}_{\mathrm{t\_stomach}} &= \mathrm{fckd}_{\mathrm{gastric\_emptying\_time}} \\[1ex]
\mathrm{fimp}_{\mathrm{t\_si}} &= \mathrm{fckd}_{\mathrm{si\_transit\_time}} \\[1ex]
\mathrm{fimp}_{\mathrm{albumin\_ckd}} &= \mathrm{fckd}_{\mathrm{albumin}} \cdot \mathrm{fckd}_{\mathrm{albumin\_binding}} \\[1ex]
\mathrm{fimp}_{\mathrm{li\_cyp2c9}} &= \mathrm{fcp}_{\mathrm{cyp2c9}} \\[1ex]
\mathrm{fu}_{\mathrm{gli}} &= \frac{1}{1 + \frac{\mathrm{fimp}_{\mathrm{albumin}} \cdot \mathrm{fimp}_{\mathrm{albumin\_ckd}} \cdot \mathopen{}\left(1 - \mathrm{fu}_{\mathrm{ref\_gli}}\right)}{\mathrm{fu}_{\mathrm{ref\_gli}}}} \\[1ex]
\mathrm{BP}_{\mathrm{gli}} &= 1 - \mathrm{HCT} \\[1ex]
\mathrm{fu}_{\mathrm{gli\_m1}} &= \mathrm{fu}_{\mathrm{ref\_gli\_m1}} \\[1ex]
\mathrm{Kp}_{\mathrm{gli\_m1}} &= \mathrm{Kp}_{\mathrm{gli}} \\[1ex]
\mathrm{ftissue}_{\mathrm{gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{fu}_{\mathrm{ref\_gli}}}{\mathrm{fu}_{\mathrm{ref\_gli\_m1}}} \\[1ex]
\mathrm{BP}_{\mathrm{gli\_m1}} &= 1 - \mathrm{HCT} \\[1ex]
\mathrm{fu}_{\mathrm{gli\_m2}} &= \mathrm{fu}_{\mathrm{ref\_gli\_m2}} \\[1ex]
\mathrm{Kp}_{\mathrm{gli\_m2}} &= \mathrm{Kp}_{\mathrm{gli}} \\[1ex]
\mathrm{ftissue}_{\mathrm{gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{fu}_{\mathrm{ref\_gli}}}{\mathrm{fu}_{\mathrm{ref\_gli\_m2}}} \\[1ex]
\mathrm{BP}_{\mathrm{gli\_m2}} &= 1 - \mathrm{HCT} \\[1ex]
\mathrm{IVDOSE}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{PODOSE}_{\mathrm{gli}} &= 0 \\[1ex]
\mathrm{IVDOSE}_{\mathrm{gli\_m1}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{LU}_{\mathrm{\_f\_water\_int}} + \mathrm{LU}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{LU}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{LU}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_lu}} + 1 - f_{\mathrm{vas\_lu}} - f_{\mathrm{int\_lu}}\right) - f_{\mathrm{int\_lu}} \cdot \mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_lu}} - f_{\mathrm{int\_lu}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_lu}} + 1 - f_{\mathrm{vas\_lu}} - f_{\mathrm{int\_lu}}\right) - f_{\mathrm{int\_lu}} \cdot \mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_lu}} - f_{\mathrm{int\_lu}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{LU}_{\mathrm{\_PS\_vas}} &= \mathrm{LU}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vlu} \\[1ex]
\mathrm{LU}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{LU}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{LU}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{HE}_{\mathrm{\_f\_water\_int}} + \mathrm{HE}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{HE}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{HE}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_he}} + 1 - f_{\mathrm{vas\_he}} - f_{\mathrm{int\_he}}\right) - f_{\mathrm{int\_he}} \cdot \mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_he}} - f_{\mathrm{int\_he}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_he}} + 1 - f_{\mathrm{vas\_he}} - f_{\mathrm{int\_he}}\right) - f_{\mathrm{int\_he}} \cdot \mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_he}} - f_{\mathrm{int\_he}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{HE}_{\mathrm{\_PS\_vas}} &= \mathrm{HE}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vhe} \\[1ex]
\mathrm{HE}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{HE}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{HE}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{BR}_{\mathrm{\_f\_water\_int}} + \mathrm{BR}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{BR}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{BR}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_br}} + 1 - f_{\mathrm{vas\_br}} - f_{\mathrm{int\_br}}\right) - f_{\mathrm{int\_br}} \cdot \mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_br}} - f_{\mathrm{int\_br}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_br}} + 1 - f_{\mathrm{vas\_br}} - f_{\mathrm{int\_br}}\right) - f_{\mathrm{int\_br}} \cdot \mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_br}} - f_{\mathrm{int\_br}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{BR}_{\mathrm{\_PS\_vas}} &= \mathrm{BR}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vbr} \\[1ex]
\mathrm{BR}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{BR}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{BR}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{LI}_{\mathrm{\_f\_water\_int}} + \mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{LI}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_vas}} &= \mathrm{LI}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vli} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_gli}} &= \mathrm{LI}_{\mathrm{\_kps\_gli}} \cdot \mathrm{Vli} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}} &= \mathopen{}\left(\mathrm{LI}_{\mathrm{\_f\_water\_int}} + \mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli\_m1}}} - \mathrm{LI}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{li\_gli\_m1}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{li\_gli\_m1}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_gli\_m1}} &= \mathrm{LI}_{\mathrm{\_kps\_gli\_m1}} \cdot \mathrm{Vli} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}} &= \mathopen{}\left(\mathrm{LI}_{\mathrm{\_f\_water\_int}} + \mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli\_m2}}} - \mathrm{LI}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m2}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{li\_gli\_m2}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{li\_gli\_m2}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_gli\_m2}} &= \mathrm{LI}_{\mathrm{\_kps\_gli\_m2}} \cdot \mathrm{Vli} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{KI}_{\mathrm{\_f\_water\_int}} + \mathrm{KI}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{KI}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{KI}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_ki}} + 1 - f_{\mathrm{vas\_ki}} - f_{\mathrm{int\_ki}}\right) - f_{\mathrm{int\_ki}} \cdot \mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_ki}} - f_{\mathrm{int\_ki}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_ki}} + 1 - f_{\mathrm{vas\_ki}} - f_{\mathrm{int\_ki}}\right) - f_{\mathrm{int\_ki}} \cdot \mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_ki}} - f_{\mathrm{int\_ki}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{KI}_{\mathrm{\_PS\_vas}} &= \mathrm{KI}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vki} \\[1ex]
\mathrm{KI}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{KI}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{KI}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{ST}_{\mathrm{\_f\_water\_int}} + \mathrm{ST}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{ST}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{ST}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_st}} + 1 - f_{\mathrm{vas\_st}} - f_{\mathrm{int\_st}}\right) - f_{\mathrm{int\_st}} \cdot \mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_st}} - f_{\mathrm{int\_st}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_st}} + 1 - f_{\mathrm{vas\_st}} - f_{\mathrm{int\_st}}\right) - f_{\mathrm{int\_st}} \cdot \mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_st}} - f_{\mathrm{int\_st}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{ST}_{\mathrm{\_PS\_vas}} &= \mathrm{ST}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vst} \\[1ex]
\mathrm{ST}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{ST}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{ST}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vgu}} &= \mathrm{Vsi} + \mathrm{Vla} \\[1ex]
\mathrm{GU}_{\mathrm{\_f\_vas\_gu}} &= \frac{\mathrm{Vsi} \cdot f_{\mathrm{vas\_si}} + \mathrm{Vla} \cdot f_{\mathrm{vas\_la}}}{\mathrm{GU}_{\mathrm{\_Vgu}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vpl}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{GU}_{\mathrm{\_Vti}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right) \\[1ex]
\mathrm{GU}_{\mathrm{\_f\_int\_gu}} &= \frac{\mathrm{Vsi} \cdot f_{\mathrm{int\_si}} + \mathrm{Vla} \cdot f_{\mathrm{int\_la}}}{\mathrm{GU}_{\mathrm{\_Vgu}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vis}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathrm{GU}_{\mathrm{\_f\_int\_gu}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vic}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} - \mathrm{GU}_{\mathrm{\_f\_int\_gu}}\right) \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgu}} &= \mathrm{Qsi} + \mathrm{Qla} \\[1ex]
\mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_f\_water\_int}} + \mathrm{GU}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{GU}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{GU}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_f\_int\_gu}} + 1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} - \mathrm{GU}_{\mathrm{\_f\_int\_gu}}\right) - \mathrm{GU}_{\mathrm{\_f\_int\_gu}} \cdot \mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} - \mathrm{GU}_{\mathrm{\_f\_int\_gu}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_f\_int\_gu}} + 1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} - \mathrm{GU}_{\mathrm{\_f\_int\_gu}}\right) - \mathrm{GU}_{\mathrm{\_f\_int\_gu}} \cdot \mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} - \mathrm{GU}_{\mathrm{\_f\_int\_gu}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_vas}} &= \mathrm{GU}_{\mathrm{\_k\_vas}} \cdot \mathrm{GU}_{\mathrm{\_Vgu}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
T_{\mathrm{st\_eff}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} \cdot \mathrm{fsex}_{\mathrm{t\_stomach\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}} \\[1ex]
\mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{SP}_{\mathrm{\_f\_water\_int}} + \mathrm{SP}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{SP}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{SP}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_sp}} + 1 - f_{\mathrm{vas\_sp}} - f_{\mathrm{int\_sp}}\right) - f_{\mathrm{int\_sp}} \cdot \mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_sp}} - f_{\mathrm{int\_sp}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_sp}} + 1 - f_{\mathrm{vas\_sp}} - f_{\mathrm{int\_sp}}\right) - f_{\mathrm{int\_sp}} \cdot \mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_sp}} - f_{\mathrm{int\_sp}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{SP}_{\mathrm{\_PS\_vas}} &= \mathrm{SP}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vsp} \\[1ex]
\mathrm{SP}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{SP}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{SP}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{PA}_{\mathrm{\_f\_water\_int}} + \mathrm{PA}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{PA}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{PA}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_pa}} + 1 - f_{\mathrm{vas\_pa}} - f_{\mathrm{int\_pa}}\right) - f_{\mathrm{int\_pa}} \cdot \mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_pa}} - f_{\mathrm{int\_pa}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_pa}} + 1 - f_{\mathrm{vas\_pa}} - f_{\mathrm{int\_pa}}\right) - f_{\mathrm{int\_pa}} \cdot \mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_pa}} - f_{\mathrm{int\_pa}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{PA}_{\mathrm{\_PS\_vas}} &= \mathrm{PA}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vpa} \\[1ex]
\mathrm{PA}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{PA}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{PA}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{MU}_{\mathrm{\_f\_water\_int}} + \mathrm{MU}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{MU}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{MU}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_mu}} + 1 - f_{\mathrm{vas\_mu}} - f_{\mathrm{int\_mu}}\right) - f_{\mathrm{int\_mu}} \cdot \mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_mu}} - f_{\mathrm{int\_mu}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_mu}} + 1 - f_{\mathrm{vas\_mu}} - f_{\mathrm{int\_mu}}\right) - f_{\mathrm{int\_mu}} \cdot \mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_mu}} - f_{\mathrm{int\_mu}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{MU}_{\mathrm{\_PS\_vas}} &= \mathrm{MU}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vmu} \\[1ex]
\mathrm{MU}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{MU}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{MU}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{SK}_{\mathrm{\_f\_water\_int}} + \mathrm{SK}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{SK}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{SK}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_sk}} + 1 - f_{\mathrm{vas\_sk}} - f_{\mathrm{int\_sk}}\right) - f_{\mathrm{int\_sk}} \cdot \mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_sk}} - f_{\mathrm{int\_sk}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_sk}} + 1 - f_{\mathrm{vas\_sk}} - f_{\mathrm{int\_sk}}\right) - f_{\mathrm{int\_sk}} \cdot \mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_sk}} - f_{\mathrm{int\_sk}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{SK}_{\mathrm{\_PS\_vas}} &= \mathrm{SK}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vsk} \\[1ex]
\mathrm{SK}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{SK}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{SK}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{AD}_{\mathrm{\_f\_water\_int}} + \mathrm{AD}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{AD}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{AD}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_ad}} + 1 - f_{\mathrm{vas\_ad}} - f_{\mathrm{int\_ad}}\right) - f_{\mathrm{int\_ad}} \cdot \mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_ad}} - f_{\mathrm{int\_ad}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_ad}} + 1 - f_{\mathrm{vas\_ad}} - f_{\mathrm{int\_ad}}\right) - f_{\mathrm{int\_ad}} \cdot \mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_ad}} - f_{\mathrm{int\_ad}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{AD}_{\mathrm{\_PS\_vas}} &= \mathrm{AD}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vad} \\[1ex]
\mathrm{AD}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{AD}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{AD}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{BO}_{\mathrm{\_f\_water\_int}} + \mathrm{BO}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{BO}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{BO}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_bo}} + 1 - f_{\mathrm{vas\_bo}} - f_{\mathrm{int\_bo}}\right) - f_{\mathrm{int\_bo}} \cdot \mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_bo}} - f_{\mathrm{int\_bo}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_bo}} + 1 - f_{\mathrm{vas\_bo}} - f_{\mathrm{int\_bo}}\right) - f_{\mathrm{int\_bo}} \cdot \mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_bo}} - f_{\mathrm{int\_bo}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{BO}_{\mathrm{\_PS\_vas}} &= \mathrm{BO}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vbo} \\[1ex]
\mathrm{BO}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{BO}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{BO}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}} \\[1ex]
\mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}} &= \mathopen{}\left(\mathrm{GO}_{\mathrm{\_f\_water\_int}} + \mathrm{GO}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{gli}}} - \mathrm{GO}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{gli}} \\[1ex]
\mathrm{GO}_{\mathrm{\_K\_cell\_pls\_gli}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_go}} + 1 - f_{\mathrm{vas\_go}} - f_{\mathrm{int\_go}}\right) - f_{\mathrm{int\_go}} \cdot \mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_go}} - f_{\mathrm{int\_go}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{gli}} \cdot \mathopen{}\left(f_{\mathrm{int\_go}} + 1 - f_{\mathrm{vas\_go}} - f_{\mathrm{int\_go}}\right) - f_{\mathrm{int\_go}} \cdot \mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}}{1 - f_{\mathrm{vas\_go}} - f_{\mathrm{int\_go}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{GO}_{\mathrm{\_PS\_vas}} &= \mathrm{GO}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vgo} \\[1ex]
\mathrm{GO}_{\mathrm{\_PS\_gli}} &= \frac{\mathrm{ftissue}_{\mathrm{gli}} \cdot \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli}}} \\[1ex]
\mathrm{GO}_{\mathrm{\_PS\_gli\_m1}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m1}} \cdot \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m1}}} \\[1ex]
\mathrm{GO}_{\mathrm{\_PS\_gli\_m2}} &= \frac{\mathrm{ftissue}_{\mathrm{gli\_m2}} \cdot \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_gli\_m2}}}
\end{aligned}
$$

The assignment rules hold at every time $t$:

$$
\begin{aligned}
\mathrm{Kiv}_{\mathrm{gli}} &= \frac{\ln\mathopen{}\left(2\right)}{\mathrm{ti}_{\mathrm{gli}}} \cdot 60 \\[1ex]
\mathrm{Kiv}_{\mathrm{gli\_m1}} &= \frac{\ln\mathopen{}\left(2\right)}{\mathrm{ti}_{\mathrm{gli\_m1}}} \cdot 60 \\[1ex]
\mathrm{Car}_{\mathrm{free\_gli}} &= \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
\mathrm{Car}_{\mathrm{blood\_gli}} &= \mathrm{BP}_{\mathrm{gli}} \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
\mathrm{Cve}_{\mathrm{free\_gli}} &= \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{Cve}_{\mathrm{gli}} \\[1ex]
\mathrm{Cve}_{\mathrm{blood\_gli}} &= \mathrm{BP}_{\mathrm{gli}} \cdot \mathrm{Cve}_{\mathrm{gli}} \\[1ex]
\mathrm{Cpo}_{\mathrm{free\_gli}} &= \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
\mathrm{Cpo}_{\mathrm{blood\_gli}} &= \mathrm{BP}_{\mathrm{gli}} \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
\mathrm{Car}_{\mathrm{free\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Car}_{\mathrm{blood\_gli\_m1}} &= \mathrm{BP}_{\mathrm{gli\_m1}} \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Cve}_{\mathrm{free\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{Cve}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Cve}_{\mathrm{blood\_gli\_m1}} &= \mathrm{BP}_{\mathrm{gli\_m1}} \cdot \mathrm{Cve}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Cpo}_{\mathrm{free\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{Cpo}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Cpo}_{\mathrm{blood\_gli\_m1}} &= \mathrm{BP}_{\mathrm{gli\_m1}} \cdot \mathrm{Cpo}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Car}_{\mathrm{free\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Car}_{\mathrm{blood\_gli\_m2}} &= \mathrm{BP}_{\mathrm{gli\_m2}} \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Cve}_{\mathrm{free\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{Cve}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Cve}_{\mathrm{blood\_gli\_m2}} &= \mathrm{BP}_{\mathrm{gli\_m2}} \cdot \mathrm{Cve}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Cpo}_{\mathrm{free\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{Cpo}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Cpo}_{\mathrm{blood\_gli\_m2}} &= \mathrm{BP}_{\mathrm{gli\_m2}} \cdot \mathrm{Cpo}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Aurine}_{\mathrm{gli\_m1\_m2}} &= \mathrm{Aurine}_{\mathrm{gli\_m1}} + \mathrm{Aurine}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Afeces}_{\mathrm{gli\_m1\_m2}} &= \mathrm{Afeces}_{\mathrm{gli\_m1}} + \mathrm{Afeces}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{lu\_gli}} &= \mathrm{LU}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{LU}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LU}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{lu\_gli\_m1}} &= \mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{lu\_gli\_m2}} &= \mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{he\_gli}} &= \mathrm{HE}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{HE}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{HE}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{HE}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{he\_gli\_m1}} &= \mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{he\_gli\_m2}} &= \mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{br\_gli}} &= \mathrm{BR}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{BR}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BR}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{BR}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{br\_gli\_m1}} &= \mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{br\_gli\_m2}} &= \mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{li\_gli}} &= \mathrm{LI}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{Chv}_{\mathrm{gli}} &= \frac{\mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{Cout}_{\mathrm{li\_gli}} + f_{\mathrm{shunt}} \cdot \mathopen{}\left(\mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{gli}} + \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{gli}}\right)}{\mathrm{Qh}} \\[1ex]
\mathrm{Chv}_{\mathrm{free\_gli}} &= \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{Chv}_{\mathrm{gli}} \\[1ex]
\mathrm{Chv}_{\mathrm{blood\_gli}} &= \mathrm{BP}_{\mathrm{gli}} \cdot \mathrm{Chv}_{\mathrm{gli}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{li\_gli\_m1}} &= \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{Chv}_{\mathrm{gli\_m1}} &= \frac{\mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{Cout}_{\mathrm{li\_gli\_m1}} + f_{\mathrm{shunt}} \cdot \mathopen{}\left(\mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{gli\_m1}} + \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{gli\_m1}}\right)}{\mathrm{Qh}} \\[1ex]
\mathrm{Chv}_{\mathrm{free\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{Chv}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Chv}_{\mathrm{blood\_gli\_m1}} &= \mathrm{BP}_{\mathrm{gli\_m1}} \cdot \mathrm{Chv}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_is\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{li\_gli\_m2}} &= \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{Chv}_{\mathrm{gli\_m2}} &= \frac{\mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{Cout}_{\mathrm{li\_gli\_m2}} + f_{\mathrm{shunt}} \cdot \mathopen{}\left(\mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{gli\_m2}} + \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{gli\_m2}}\right)}{\mathrm{Qh}} \\[1ex]
\mathrm{Chv}_{\mathrm{free\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{Chv}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Chv}_{\mathrm{blood\_gli\_m2}} &= \mathrm{BP}_{\mathrm{gli\_m2}} \cdot \mathrm{Chv}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_is\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_ic\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m2}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{ki\_gli}} &= \mathrm{KI}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{KI}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{KI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{KI}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{ki\_gli\_m1}} &= \mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{ki\_gli\_m2}} &= \mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{st\_gli}} &= \mathrm{ST}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{ST}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{ST}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{ST}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{st\_gli\_m1}} &= \mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{st\_gli\_m2}} &= \mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{si\_gli}} &= \mathrm{GU}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{GU}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{GU}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{si\_gli\_m1}} &= \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{si\_gli\_m2}} &= \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{sp\_gli}} &= \mathrm{SP}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{SP}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SP}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{SP}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{sp\_gli\_m1}} &= \mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{sp\_gli\_m2}} &= \mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{pa\_gli}} &= \mathrm{PA}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{PA}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{PA}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{PA}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{pa\_gli\_m1}} &= \mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{pa\_gli\_m2}} &= \mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{mu\_gli}} &= \mathrm{MU}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{MU}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{MU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{MU}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{mu\_gli\_m1}} &= \mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{mu\_gli\_m2}} &= \mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{sk\_gli}} &= \mathrm{SK}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{Carm}_{\mathrm{gli}} &= w_{\mathrm{arm\_sk}} \cdot \mathrm{Cout}_{\mathrm{sk\_gli}} + w_{\mathrm{arm\_mu}} \cdot \mathrm{Cout}_{\mathrm{mu\_gli}} \\[1ex]
\mathrm{Carm}_{\mathrm{free\_gli}} &= \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{Carm}_{\mathrm{gli}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_gli}} &= \mathrm{BP}_{\mathrm{gli}} \cdot \mathrm{Carm}_{\mathrm{gli}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{SK}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SK}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{SK}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{sk\_gli\_m1}} &= \mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{Carm}_{\mathrm{gli\_m1}} &= w_{\mathrm{arm\_sk}} \cdot \mathrm{Cout}_{\mathrm{sk\_gli\_m1}} + w_{\mathrm{arm\_mu}} \cdot \mathrm{Cout}_{\mathrm{mu\_gli\_m1}} \\[1ex]
\mathrm{Carm}_{\mathrm{free\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{Carm}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_gli\_m1}} &= \mathrm{BP}_{\mathrm{gli\_m1}} \cdot \mathrm{Carm}_{\mathrm{gli\_m1}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{sk\_gli\_m2}} &= \mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{Carm}_{\mathrm{gli\_m2}} &= w_{\mathrm{arm\_sk}} \cdot \mathrm{Cout}_{\mathrm{sk\_gli\_m2}} + w_{\mathrm{arm\_mu}} \cdot \mathrm{Cout}_{\mathrm{mu\_gli\_m2}} \\[1ex]
\mathrm{Carm}_{\mathrm{free\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{Carm}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_gli\_m2}} &= \mathrm{BP}_{\mathrm{gli\_m2}} \cdot \mathrm{Carm}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{Carm}_{\mathrm{gli\_m1\_m2}} &= \mathrm{Carm}_{\mathrm{gli\_m1}} + \mathrm{Carm}_{\mathrm{gli\_m2}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{ad\_gli}} &= \mathrm{AD}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{AD}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{AD}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{AD}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{ad\_gli\_m1}} &= \mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{ad\_gli\_m2}} &= \mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{bo\_gli}} &= \mathrm{BO}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{BO}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BO}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{BO}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{bo\_gli\_m1}} &= \mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{bo\_gli\_m2}} &= \mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Cout}_{\mathrm{go\_gli}} &= \mathrm{GO}_{\mathrm{\_Cpl\_gli}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Cu\_is\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{GO}_{\mathrm{\_Cis\_gli}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Cu\_ic\_gli}} &= \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GO}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{GO}_{\mathrm{\_Cic\_gli}} \\[1ex]
\mathrm{Cout}_{\mathrm{go\_gli\_m1}} &= \mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Cu\_ti\_gli\_m1}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}} \cdot \mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}} \\[1ex]
\mathrm{Cout}_{\mathrm{go\_gli\_m2}} &= \mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Cu\_ti\_gli\_m2}} &= \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}} \cdot \mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}} \\[1ex]
\mathrm{Rurine}_{\mathrm{gli\_m1}} &= v_{\mathrm{KI\_\_J\_gfr\_gli\_m1}} \\[1ex]
\mathrm{Rurine}_{\mathrm{gli\_m2}} &= v_{\mathrm{KI\_\_J\_gfr\_gli\_m2}}
\end{aligned}
$$

## Reactions

| Rate | Id | Name | Equation | Modifiers |
| --- | --- | --- | --- | --- |
| $v_{\mathrm{J\_iv\_gli}}$ | `J_iv_gli` | intravenous application gli | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{J\_iv\_gli\_m1}}$ | `J_iv_gli_m1` | intravenous application gli\_m1 | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli}}$ | `LU__J_in_ve_pl_gli` | inflow gli from venous pool | $\mathrm{Cve}_{\mathrm{gli}} \longrightarrow \mathrm{LU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{LU\_\_J\_out\_pl\_gli}}$ | `LU__J_out_pl_gli` | outflow gli into arterial pool | $\mathrm{LU}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Car}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{LU\_\_J\_is\_gli}}$ | `LU__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{LU}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{LU}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{LU\_\_J\_ic\_gli}}$ | `LU__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{LU}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{LU}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m1}}$ | `LU__J_in_ve_pl_gli_m1` | inflow gli\_m1 from venous pool | $\mathrm{Cve}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m1}}$ | `LU__J_out_pl_gli_m1` | outflow gli\_m1 into arterial pool | $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Car}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LU\_\_J\_ti\_gli\_m1}}$ | `LU__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m2}}$ | `LU__J_in_ve_pl_gli_m2` | inflow gli\_m2 from venous pool | $\mathrm{Cve}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m2}}$ | `LU__J_out_pl_gli_m2` | outflow gli\_m2 into arterial pool | $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Car}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{LU\_\_J\_ti\_gli\_m2}}$ | `LU__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli}}$ | `HE__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{HE}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{HE\_\_J\_out\_pl\_gli}}$ | `HE__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{HE}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{HE\_\_J\_is\_gli}}$ | `HE__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{HE}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{HE\_\_J\_ic\_gli}}$ | `HE__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{HE}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `HE__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m1}}$ | `HE__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{HE\_\_J\_ti\_gli\_m1}}$ | `HE__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `HE__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m2}}$ | `HE__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{HE\_\_J\_ti\_gli\_m2}}$ | `HE__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli}}$ | `BR__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{BR}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{BR\_\_J\_out\_pl\_gli}}$ | `BR__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{BR}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{BR\_\_J\_is\_gli}}$ | `BR__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{BR}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{BR\_\_J\_ic\_gli}}$ | `BR__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{BR}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `BR__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m1}}$ | `BR__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{BR\_\_J\_ti\_gli\_m1}}$ | `BR__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `BR__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m2}}$ | `BR__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{BR\_\_J\_ti\_gli\_m2}}$ | `BR__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli}}$ | `LI__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli}}$ | `LI__J_shunt_ar_pl_gli` | shunt gli from arterial pool past the liver into venous pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli}}$ | `LI__J_in_po_pl_gli` | inflow gli from portal pool | $\mathrm{Cpo}_{\mathrm{gli}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli}}$ | `LI__J_shunt_po_pl_gli` | shunt gli from portal pool past the liver into venous pool | $\mathrm{Cpo}_{\mathrm{gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_out\_pl\_gli}}$ | `LI__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{LI}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_is\_gli}}$ | `LI__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{LI}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_ic\_gli}}$ | `LI__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{LI}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `LI__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m1}}$ | `LI__J_shunt_ar_pl_gli_m1` | shunt gli\_m1 from arterial pool past the liver into venous pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m1}}$ | `LI__J_in_po_pl_gli_m1` | inflow gli\_m1 from portal pool | $\mathrm{Cpo}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m1}}$ | `LI__J_shunt_po_pl_gli_m1` | shunt gli\_m1 from portal pool past the liver into venous pool | $\mathrm{Cpo}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m1}}$ | `LI__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_is\_gli\_m1}}$ | `LI__J_is_gli_m1` | exchange gli\_m1 plasma and interstitium | $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_ic\_gli\_m1}}$ | `LI__J_ic_gli_m1` | passive exchange gli\_m1 interstitium and cells | $\mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `LI__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m2}}$ | `LI__J_shunt_ar_pl_gli_m2` | shunt gli\_m2 from arterial pool past the liver into venous pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m2}}$ | `LI__J_in_po_pl_gli_m2` | inflow gli\_m2 from portal pool | $\mathrm{Cpo}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m2}}$ | `LI__J_shunt_po_pl_gli_m2` | shunt gli\_m2 from portal pool past the liver into venous pool | $\mathrm{Cpo}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m2}}$ | `LI__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_is\_gli\_m2}}$ | `LI__J_is_gli_m2` | exchange gli\_m2 plasma and interstitium | $\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_J\_ic\_gli\_m2}}$ | `LI__J_ic_gli_m2` | passive exchange gli\_m2 interstitium and cells | $\mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_GLI2M1}}$ | `LI__GLI2M1` | gli -&gt; gli\_m1 (CYP2C9) | $\mathrm{LI}_{\mathrm{\_Cic\_gli}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_M12M2}}$ | `LI__M12M2` | gli\_m1 -&gt; gli\_m2 | $\mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}}$ |  |
| $v_{\mathrm{LI\_\_M1BIL}}$ | `LI__M1BIL` | efflux gli\_m1 apical | $\mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} \longrightarrow \mathrm{Cbile}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{LI\_\_M2BIL}}$ | `LI__M2BIL` | efflux gli\_m2 apical | $\mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}} \longrightarrow \mathrm{Cbile}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli}}$ | `KI__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{KI}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{KI\_\_J\_out\_pl\_gli}}$ | `KI__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{KI}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{KI\_\_J\_is\_gli}}$ | `KI__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{KI}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{KI}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{KI\_\_J\_ic\_gli}}$ | `KI__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{KI}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{KI}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `KI__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m1}}$ | `KI__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{KI\_\_J\_gfr\_gli\_m1}}$ | `KI__J_gfr_gli_m1` | glomerular filtration gli\_m1 | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Aurine}_{\mathrm{gli\_m1}}$ | $\mathrm{Car}_{\mathrm{gli\_m1}}$ |
| $v_{\mathrm{KI\_\_J\_ti\_gli\_m1}}$ | `KI__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `KI__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m2}}$ | `KI__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{KI\_\_J\_gfr\_gli\_m2}}$ | `KI__J_gfr_gli_m2` | glomerular filtration gli\_m2 | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Aurine}_{\mathrm{gli\_m2}}$ | $\mathrm{Car}_{\mathrm{gli\_m2}}$ |
| $v_{\mathrm{KI\_\_J\_ti\_gli\_m2}}$ | `KI__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli}}$ | `ST__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{ST}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{ST\_\_J\_out\_pl\_gli}}$ | `ST__J_out_pl_gli` | outflow gli into portal pool | $\mathrm{ST}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{ST\_\_J\_is\_gli}}$ | `ST__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{ST}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{ST}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{ST\_\_J\_ic\_gli}}$ | `ST__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{ST}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{ST}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `ST__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m1}}$ | `ST__J_out_pl_gli_m1` | outflow gli\_m1 into portal pool | $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{ST\_\_J\_ti\_gli\_m1}}$ | `ST__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `ST__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m2}}$ | `ST__J_out_pl_gli_m2` | outflow gli\_m2 into portal pool | $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{ST\_\_J\_ti\_gli\_m2}}$ | `ST__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli}}$ | `GU__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_out\_pl\_gli}}$ | `GU__J_out_pl_gli` | outflow gli into portal pool | $\mathrm{GU}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_is\_gli}}$ | `GU__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{GU}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{GU}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_ic\_gli}}$ | `GU__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{GU}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{GU}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_st\_gli}}$ | `GU__J_tr_st_gli` | transit gli stomach | $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_du\_gli}}$ | `GU__J_tr_du_gli` | transit gli duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_du\_gli}}$ | `GU__J_abs_du_gli` | absorption gli duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej1\_gli}}$ | `GU__J_tr_jej1_gli` | transit gli upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej1\_gli}}$ | `GU__J_abs_jej1_gli` | absorption gli upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej2\_gli}}$ | `GU__J_tr_jej2_gli` | transit gli lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej2\_gli}}$ | `GU__J_abs_jej2_gli` | absorption gli lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile1\_gli}}$ | `GU__J_tr_ile1_gli` | transit gli upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile1\_gli}}$ | `GU__J_abs_ile1_gli` | absorption gli upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile2\_gli}}$ | `GU__J_tr_ile2_gli` | transit gli lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile2\_gli}}$ | `GU__J_abs_ile2_gli` | absorption gli lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_cae\_gli}}$ | `GU__J_tr_cae_gli` | transit gli caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_cae\_gli}}$ | `GU__J_abs_cae_gli` | absorption gli caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_asc\_gli}}$ | `GU__J_tr_asc_gli` | transit gli colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_asc\_gli}}$ | `GU__J_abs_asc_gli` | absorption gli colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_tra\_gli}}$ | `GU__J_tr_tra_gli` | transit gli colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_tra\_gli}}$ | `GU__J_abs_tra_gli` | absorption gli colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_des\_gli}}$ | `GU__J_tr_des_gli` | transit gli colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_des\_gli}}$ | `GU__J_abs_des_gli` | absorption gli colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_sig\_gli}}$ | `GU__J_tr_sig_gli` | transit gli colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_sig\_gli}}$ | `GU__J_abs_sig_gli` | absorption gli colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_rec\_gli}}$ | `GU__J_tr_rec_gli` | transit gli rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}} \longrightarrow \mathrm{Afeces}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_rec\_gli}}$ | `GU__J_abs_rec_gli` | absorption gli rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_bile\_gli}}$ | `GU__J_bile_gli` | transit gli bile to intestinal lumen | $\mathrm{Cbile}_{\mathrm{gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_po\_gli}}$ | `GU__J_po_gli` | dissolution gli (tablet) stomach | $\varnothing \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_st\_gli}}$ | `GU__J_trs_st_gli` | transit gli undissolved stomach | $\varnothing \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_du\_gli}}$ | `GU__J_dis_du_gli` | dissolution gli duodenum | $\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_du\_gli}}$ | `GU__J_trs_du_gli` | transit gli undissolved duodenum | $\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_jej1\_gli}}$ | `GU__J_dis_jej1_gli` | dissolution gli upper jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_jej1\_gli}}$ | `GU__J_trs_jej1_gli` | transit gli undissolved upper jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_jej2\_gli}}$ | `GU__J_dis_jej2_gli` | dissolution gli lower jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_jej2\_gli}}$ | `GU__J_trs_jej2_gli` | transit gli undissolved lower jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_ile1\_gli}}$ | `GU__J_dis_ile1_gli` | dissolution gli upper ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_ile1\_gli}}$ | `GU__J_trs_ile1_gli` | transit gli undissolved upper ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_ile2\_gli}}$ | `GU__J_dis_ile2_gli` | dissolution gli lower ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_ile2\_gli}}$ | `GU__J_trs_ile2_gli` | transit gli undissolved lower ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_cae\_gli}}$ | `GU__J_dis_cae_gli` | dissolution gli caecum | $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_cae\_gli}}$ | `GU__J_trs_cae_gli` | transit gli undissolved caecum | $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_asc\_gli}}$ | `GU__J_dis_asc_gli` | dissolution gli colon ascendens | $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_asc\_gli}}$ | `GU__J_trs_asc_gli` | transit gli undissolved colon ascendens | $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_tra\_gli}}$ | `GU__J_dis_tra_gli` | dissolution gli colon transversum | $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_tra\_gli}}$ | `GU__J_trs_tra_gli` | transit gli undissolved colon transversum | $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_des\_gli}}$ | `GU__J_dis_des_gli` | dissolution gli colon descendens | $\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_des\_gli}}$ | `GU__J_trs_des_gli` | transit gli undissolved colon descendens | $\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_sig\_gli}}$ | `GU__J_dis_sig_gli` | dissolution gli colon sigmoid | $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_sig\_gli}}$ | `GU__J_trs_sig_gli` | transit gli undissolved colon sigmoid | $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_rec\_gli}}$ | `GU__J_dis_rec_gli` | dissolution gli rectum | $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_rec\_gli}}$ | `GU__J_trs_rec_gli` | transit gli undissolved rectum | $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}} \longrightarrow \mathrm{Afeces}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `GU__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m1}}$ | `GU__J_out_pl_gli_m1` | outflow gli\_m1 into portal pool | $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_ti\_gli\_m1}}$ | `GU__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m1}}$ | `GU__J_tr_st_gli_m1` | transit gli\_m1 stomach | $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m1}}$ | `GU__J_tr_du_gli_m1` | transit gli\_m1 duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m1}}$ | `GU__J_abs_du_gli_m1` | absorption gli\_m1 duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m1}}$ | `GU__J_tr_jej1_gli_m1` | transit gli\_m1 upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m1}}$ | `GU__J_abs_jej1_gli_m1` | absorption gli\_m1 upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m1}}$ | `GU__J_tr_jej2_gli_m1` | transit gli\_m1 lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m1}}$ | `GU__J_abs_jej2_gli_m1` | absorption gli\_m1 lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m1}}$ | `GU__J_tr_ile1_gli_m1` | transit gli\_m1 upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m1}}$ | `GU__J_abs_ile1_gli_m1` | absorption gli\_m1 upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m1}}$ | `GU__J_tr_ile2_gli_m1` | transit gli\_m1 lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m1}}$ | `GU__J_abs_ile2_gli_m1` | absorption gli\_m1 lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m1}}$ | `GU__J_tr_cae_gli_m1` | transit gli\_m1 caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m1}}$ | `GU__J_abs_cae_gli_m1` | absorption gli\_m1 caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m1}}$ | `GU__J_tr_asc_gli_m1` | transit gli\_m1 colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m1}}$ | `GU__J_abs_asc_gli_m1` | absorption gli\_m1 colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m1}}$ | `GU__J_tr_tra_gli_m1` | transit gli\_m1 colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m1}}$ | `GU__J_abs_tra_gli_m1` | absorption gli\_m1 colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m1}}$ | `GU__J_tr_des_gli_m1` | transit gli\_m1 colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m1}}$ | `GU__J_abs_des_gli_m1` | absorption gli\_m1 colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m1}}$ | `GU__J_tr_sig_gli_m1` | transit gli\_m1 colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m1}}$ | `GU__J_abs_sig_gli_m1` | absorption gli\_m1 colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m1}}$ | `GU__J_tr_rec_gli_m1` | transit gli\_m1 rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}} \longrightarrow \mathrm{Afeces}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m1}}$ | `GU__J_abs_rec_gli_m1` | absorption gli\_m1 rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_bile\_gli\_m1}}$ | `GU__J_bile_gli_m1` | transit gli\_m1 bile to intestinal lumen | $\mathrm{Cbile}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}}$ |  |
| $v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `GU__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m2}}$ | `GU__J_out_pl_gli_m2` | outflow gli\_m2 into portal pool | $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_ti\_gli\_m2}}$ | `GU__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m2}}$ | `GU__J_tr_st_gli_m2` | transit gli\_m2 stomach | $\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m2}}$ | `GU__J_tr_du_gli_m2` | transit gli\_m2 duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m2}}$ | `GU__J_abs_du_gli_m2` | absorption gli\_m2 duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m2}}$ | `GU__J_tr_jej1_gli_m2` | transit gli\_m2 upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m2}}$ | `GU__J_abs_jej1_gli_m2` | absorption gli\_m2 upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m2}}$ | `GU__J_tr_jej2_gli_m2` | transit gli\_m2 lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m2}}$ | `GU__J_abs_jej2_gli_m2` | absorption gli\_m2 lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m2}}$ | `GU__J_tr_ile1_gli_m2` | transit gli\_m2 upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m2}}$ | `GU__J_abs_ile1_gli_m2` | absorption gli\_m2 upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m2}}$ | `GU__J_tr_ile2_gli_m2` | transit gli\_m2 lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m2}}$ | `GU__J_abs_ile2_gli_m2` | absorption gli\_m2 lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m2}}$ | `GU__J_tr_cae_gli_m2` | transit gli\_m2 caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m2}}$ | `GU__J_abs_cae_gli_m2` | absorption gli\_m2 caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m2}}$ | `GU__J_tr_asc_gli_m2` | transit gli\_m2 colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m2}}$ | `GU__J_abs_asc_gli_m2` | absorption gli\_m2 colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m2}}$ | `GU__J_tr_tra_gli_m2` | transit gli\_m2 colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m2}}$ | `GU__J_abs_tra_gli_m2` | absorption gli\_m2 colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m2}}$ | `GU__J_tr_des_gli_m2` | transit gli\_m2 colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m2}}$ | `GU__J_abs_des_gli_m2` | absorption gli\_m2 colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m2}}$ | `GU__J_tr_sig_gli_m2` | transit gli\_m2 colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m2}}$ | `GU__J_abs_sig_gli_m2` | absorption gli\_m2 colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m2}}$ | `GU__J_tr_rec_gli_m2` | transit gli\_m2 rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}} \longrightarrow \mathrm{Afeces}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m2}}$ | `GU__J_abs_rec_gli_m2` | absorption gli\_m2 rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GU\_\_J\_bile\_gli\_m2}}$ | `GU__J_bile_gli_m2` | transit gli\_m2 bile to intestinal lumen | $\mathrm{Cbile}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}}$ |  |
| $v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli}}$ | `SP__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{SP}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{SP\_\_J\_out\_pl\_gli}}$ | `SP__J_out_pl_gli` | outflow gli into portal pool | $\mathrm{SP}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{SP\_\_J\_is\_gli}}$ | `SP__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{SP}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{SP}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{SP\_\_J\_ic\_gli}}$ | `SP__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{SP}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{SP}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `SP__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m1}}$ | `SP__J_out_pl_gli_m1` | outflow gli\_m1 into portal pool | $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{SP\_\_J\_ti\_gli\_m1}}$ | `SP__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `SP__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m2}}$ | `SP__J_out_pl_gli_m2` | outflow gli\_m2 into portal pool | $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{SP\_\_J\_ti\_gli\_m2}}$ | `SP__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli}}$ | `PA__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{PA}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{PA\_\_J\_out\_pl\_gli}}$ | `PA__J_out_pl_gli` | outflow gli into portal pool | $\mathrm{PA}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{PA\_\_J\_is\_gli}}$ | `PA__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{PA}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{PA}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{PA\_\_J\_ic\_gli}}$ | `PA__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{PA}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{PA}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `PA__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m1}}$ | `PA__J_out_pl_gli_m1` | outflow gli\_m1 into portal pool | $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{PA\_\_J\_ti\_gli\_m1}}$ | `PA__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `PA__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m2}}$ | `PA__J_out_pl_gli_m2` | outflow gli\_m2 into portal pool | $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cpo}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{PA\_\_J\_ti\_gli\_m2}}$ | `PA__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli}}$ | `MU__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{MU}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{MU\_\_J\_out\_pl\_gli}}$ | `MU__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{MU}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{MU\_\_J\_is\_gli}}$ | `MU__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{MU}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{MU\_\_J\_ic\_gli}}$ | `MU__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{MU}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `MU__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m1}}$ | `MU__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{MU\_\_J\_ti\_gli\_m1}}$ | `MU__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `MU__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m2}}$ | `MU__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{MU\_\_J\_ti\_gli\_m2}}$ | `MU__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli}}$ | `SK__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{SK}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{SK\_\_J\_out\_pl\_gli}}$ | `SK__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{SK}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{SK\_\_J\_is\_gli}}$ | `SK__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{SK}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{SK\_\_J\_ic\_gli}}$ | `SK__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{SK}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `SK__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m1}}$ | `SK__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{SK\_\_J\_ti\_gli\_m1}}$ | `SK__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `SK__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m2}}$ | `SK__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{SK\_\_J\_ti\_gli\_m2}}$ | `SK__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli}}$ | `AD__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{AD}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{AD\_\_J\_out\_pl\_gli}}$ | `AD__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{AD}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{AD\_\_J\_is\_gli}}$ | `AD__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{AD}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{AD\_\_J\_ic\_gli}}$ | `AD__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{AD}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `AD__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m1}}$ | `AD__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{AD\_\_J\_ti\_gli\_m1}}$ | `AD__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `AD__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m2}}$ | `AD__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{AD\_\_J\_ti\_gli\_m2}}$ | `AD__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli}}$ | `BO__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{BO}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{BO\_\_J\_out\_pl\_gli}}$ | `BO__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{BO}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{BO\_\_J\_is\_gli}}$ | `BO__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{BO}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{BO\_\_J\_ic\_gli}}$ | `BO__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{BO}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `BO__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m1}}$ | `BO__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{BO\_\_J\_ti\_gli\_m1}}$ | `BO__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `BO__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m2}}$ | `BO__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{BO\_\_J\_ti\_gli\_m2}}$ | `BO__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}}$ |  |
| $v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli}}$ | `GO__J_in_ar_pl_gli` | inflow gli from arterial pool | $\mathrm{Car}_{\mathrm{gli}} \longrightarrow \mathrm{GO}_{\mathrm{\_Cpl\_gli}}$ |  |
| $v_{\mathrm{GO\_\_J\_out\_pl\_gli}}$ | `GO__J_out_pl_gli` | outflow gli into venous pool | $\mathrm{GO}_{\mathrm{\_Cpl\_gli}} \longrightarrow \mathrm{Cve}_{\mathrm{gli}}$ |  |
| $v_{\mathrm{GO\_\_J\_is\_gli}}$ | `GO__J_is_gli` | exchange gli plasma and interstitium | $\mathrm{GO}_{\mathrm{\_Cpl\_gli}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cis\_gli}}$ |  |
| $v_{\mathrm{GO\_\_J\_ic\_gli}}$ | `GO__J_ic_gli` | passive exchange gli interstitium and cells | $\mathrm{GO}_{\mathrm{\_Cis\_gli}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cic\_gli}}$ |  |
| $v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m1}}$ | `GO__J_in_ar_pl_gli_m1` | inflow gli\_m1 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m1}} \longrightarrow \mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}}$ |  |
| $v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m1}}$ | `GO__J_out_pl_gli_m1` | outflow gli\_m1 into venous pool | $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m1}}$ |  |
| $v_{\mathrm{GO\_\_J\_ti\_gli\_m1}}$ | `GO__J_ti_gli_m1` | exchange gli\_m1 plasma and tissue | $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}}$ |  |
| $v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m2}}$ | `GO__J_in_ar_pl_gli_m2` | inflow gli\_m2 from arterial pool | $\mathrm{Car}_{\mathrm{gli\_m2}} \longrightarrow \mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}}$ |  |
| $v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m2}}$ | `GO__J_out_pl_gli_m2` | outflow gli\_m2 into venous pool | $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}} \longrightarrow \mathrm{Cve}_{\mathrm{gli\_m2}}$ |  |
| $v_{\mathrm{GO\_\_J\_ti\_gli\_m2}}$ | `GO__J_ti_gli_m2` | exchange gli\_m2 plasma and tissue | $\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}}$ |  |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{J\_iv\_gli}} &= \frac{\mathrm{Kiv}_{\mathrm{gli}} \cdot \mathrm{IVDOSE}_{\mathrm{gli}}}{\mathrm{Mr}_{\mathrm{gli}}} \\[1ex]
v_{\mathrm{J\_iv\_gli\_m1}} &= \frac{\mathrm{Kiv}_{\mathrm{gli\_m1}} \cdot \mathrm{IVDOSE}_{\mathrm{gli\_m1}}}{\mathrm{Mr}_{\mathrm{gli\_m1}}} \\[1ex]
v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cve}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{LU\_\_J\_out\_pl\_gli}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{lu\_gli}} \\[1ex]
v_{\mathrm{LU\_\_J\_is\_gli}} &= \mathrm{LU}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{LU}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{LU}_{\mathrm{\_Cis\_gli}}}{\mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{LU\_\_J\_ic\_gli}} &= \mathrm{LU}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{LU}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LU}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m1}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cve}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{lu\_gli\_m1}} \\[1ex]
v_{\mathrm{LU\_\_J\_ti\_gli\_m1}} &= \mathrm{LU}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m2}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cve}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qlu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{lu\_gli\_m2}} \\[1ex]
v_{\mathrm{LU\_\_J\_ti\_gli\_m2}} &= \mathrm{LU}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{HE\_\_J\_out\_pl\_gli}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{he\_gli}} \\[1ex]
v_{\mathrm{HE\_\_J\_is\_gli}} &= \mathrm{HE}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{HE}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{HE}_{\mathrm{\_Cis\_gli}}}{\mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{HE\_\_J\_ic\_gli}} &= \mathrm{HE}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{HE}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{HE}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{HE}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{HE}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{he\_gli\_m1}} \\[1ex]
v_{\mathrm{HE\_\_J\_ti\_gli\_m1}} &= \mathrm{HE}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qhe} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{he\_gli\_m2}} \\[1ex]
v_{\mathrm{HE\_\_J\_ti\_gli\_m2}} &= \mathrm{HE}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{BR\_\_J\_out\_pl\_gli}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{br\_gli}} \\[1ex]
v_{\mathrm{BR\_\_J\_is\_gli}} &= \mathrm{BR}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{BR}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{BR}_{\mathrm{\_Cis\_gli}}}{\mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_ic\_gli}} &= \mathrm{BR}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BR}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{BR}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BR}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{BR}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{br\_gli\_m1}} \\[1ex]
v_{\mathrm{BR\_\_J\_ti\_gli\_m1}} &= \mathrm{BR}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qbr} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{br\_gli\_m2}} \\[1ex]
v_{\mathrm{BR\_\_J\_ti\_gli\_m2}} &= \mathrm{BR}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{LI\_\_J\_out\_pl\_gli}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{li\_gli}} \\[1ex]
v_{\mathrm{LI\_\_J\_is\_gli}} &= \mathrm{LI}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{LI}_{\mathrm{\_Cis\_gli}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_ic\_gli}} &= \mathrm{LI}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m1}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m1}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m1}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{li\_gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_J\_is\_gli\_m1}} &= \mathrm{LI}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_ic\_gli\_m1}} &= \mathrm{LI}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}} - \frac{\mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m2}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qha} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m2}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cpo}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m2}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{li\_gli\_m2}} \\[1ex]
v_{\mathrm{LI\_\_J\_is\_gli\_m2}} &= \mathrm{LI}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_ic\_gli\_m2}} &= \mathrm{LI}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_gli\_m2}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}} - \frac{\mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m2}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}}\right) \\[1ex]
v_{\mathrm{LI\_\_GLI2M1}} &= \frac{\mathrm{LI}_{\mathrm{\_f\_cyp2c9}} \cdot \mathrm{fimp}_{\mathrm{li\_cyp2c9}} \cdot f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_GLI2M1\_Vmax}} \cdot \mathrm{Vli} \cdot \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli}}}{\mathrm{LI}_{\mathrm{\_GLI2M1\_Km}} + \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli}}} \\[1ex]
v_{\mathrm{LI\_\_M12M2}} &= \frac{f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_M12M2\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_M1BIL}} &= \frac{f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_M1BIL\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{gli\_m1}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m1}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}} \\[1ex]
v_{\mathrm{LI\_\_M2BIL}} &= \frac{f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_M2BIL\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{gli\_m2}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_gli\_m2}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}} \\[1ex]
v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{KI\_\_J\_out\_pl\_gli}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ki\_gli}} \\[1ex]
v_{\mathrm{KI\_\_J\_is\_gli}} &= \mathrm{KI}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{KI}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{KI}_{\mathrm{\_Cis\_gli}}}{\mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_ic\_gli}} &= \mathrm{KI}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{KI}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{KI}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{KI}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{KI}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ki\_gli\_m1}} - \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{GFR} \cdot \mathrm{Cout}_{\mathrm{ki\_gli\_m1}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_gli\_m1}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_gfr\_gli\_m1}} &= \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathrm{GFR} \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_gli\_m1}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_ti\_gli\_m1}} &= \mathrm{KI}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qki} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ki\_gli\_m2}} - \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{GFR} \cdot \mathrm{Cout}_{\mathrm{ki\_gli\_m2}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_gli\_m2}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_gfr\_gli\_m2}} &= \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathrm{GFR} \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_gli\_m2}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_ti\_gli\_m2}} &= \mathrm{KI}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{ST\_\_J\_out\_pl\_gli}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{st\_gli}} \\[1ex]
v_{\mathrm{ST\_\_J\_is\_gli}} &= \mathrm{ST}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{ST}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{ST}_{\mathrm{\_Cis\_gli}}}{\mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_ic\_gli}} &= \mathrm{ST}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{ST}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{ST}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{ST}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{ST}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{st\_gli\_m1}} \\[1ex]
v_{\mathrm{ST\_\_J\_ti\_gli\_m1}} &= \mathrm{ST}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qst} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{st\_gli\_m2}} \\[1ex]
v_{\mathrm{ST\_\_J\_ti\_gli\_m2}} &= \mathrm{ST}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_out\_pl\_gli}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{si\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_is\_gli}} &= \mathrm{GU}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{GU}_{\mathrm{\_Cis\_gli}}}{\mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_ic\_gli}} &= \mathrm{GU}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{GU}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{GU}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_st\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_st}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} \cdot \mathrm{fsex}_{\mathrm{t\_stomach\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_du\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_du\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej1\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej1\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej2\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej2\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile1\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile1\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile2\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile2\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_cae\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_cae}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_cae\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_asc\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_asc}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_asc\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_tra\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_tra}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_tra\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_des\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_des}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_des\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_sig\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_sig}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_sig\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_rec\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_rec}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_rec\_gli}} &= \frac{\mathrm{ka}_{\mathrm{gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_bile\_gli}} &= k_{\mathrm{bile}} \cdot \mathrm{Vbile} \cdot \mathrm{Cbile}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_po\_gli}} &= \frac{\frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{Mr}_{\mathrm{gli}}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_st\_gli}} &= \frac{\frac{\mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{Mr}_{\mathrm{gli}}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} \cdot \mathrm{fsex}_{\mathrm{t\_stomach\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_du\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_du\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_jej1\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_jej1\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_jej2\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_jej2\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_ile1\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_ile1\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_ile2\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_ile2\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_cae\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_cae\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_cae}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_asc\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_asc\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_asc}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_tra\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_tra\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_tra}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_des\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_des\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_des}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_sig\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_sig\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_sig}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_rec\_gli}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_rec\_gli}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}}}{\mathrm{GU}_{\mathrm{\_T\_rec}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{si\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_ti\_gli\_m1}} &= \mathrm{GU}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_st}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m1}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} \cdot \mathrm{fsex}_{\mathrm{t\_stomach\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_cae}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_asc}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_tra}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_des}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_sig}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_T\_rec}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m1}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m1}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_bile\_gli\_m1}} &= k_{\mathrm{bile}} \cdot \mathrm{Vbile} \cdot \mathrm{Cbile}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{GU}_{\mathrm{\_Qgu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{si\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_ti\_gli\_m2}} &= \mathrm{GU}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_st}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m2}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} \cdot \mathrm{fsex}_{\mathrm{t\_stomach\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_cae}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_asc}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_tra}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_des}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_sig}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_T\_rec}} \cdot \mathrm{fsex}_{\mathrm{t\_colon}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m2}} &= \frac{\mathrm{ka}_{\mathrm{gli\_m2}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}} \\[1ex]
v_{\mathrm{GU\_\_J\_bile\_gli\_m2}} &= k_{\mathrm{bile}} \cdot \mathrm{Vbile} \cdot \mathrm{Cbile}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{SP\_\_J\_out\_pl\_gli}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sp\_gli}} \\[1ex]
v_{\mathrm{SP\_\_J\_is\_gli}} &= \mathrm{SP}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{SP}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{SP}_{\mathrm{\_Cis\_gli}}}{\mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{SP\_\_J\_ic\_gli}} &= \mathrm{SP}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SP}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{SP}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SP}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{SP}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sp\_gli\_m1}} \\[1ex]
v_{\mathrm{SP\_\_J\_ti\_gli\_m1}} &= \mathrm{SP}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qsp} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sp\_gli\_m2}} \\[1ex]
v_{\mathrm{SP\_\_J\_ti\_gli\_m2}} &= \mathrm{SP}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{PA\_\_J\_out\_pl\_gli}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{pa\_gli}} \\[1ex]
v_{\mathrm{PA\_\_J\_is\_gli}} &= \mathrm{PA}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{PA}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{PA}_{\mathrm{\_Cis\_gli}}}{\mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{PA\_\_J\_ic\_gli}} &= \mathrm{PA}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{PA}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{PA}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{PA}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{PA}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{pa\_gli\_m1}} \\[1ex]
v_{\mathrm{PA\_\_J\_ti\_gli\_m1}} &= \mathrm{PA}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qpa} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{pa\_gli\_m2}} \\[1ex]
v_{\mathrm{PA\_\_J\_ti\_gli\_m2}} &= \mathrm{PA}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{MU\_\_J\_out\_pl\_gli}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{mu\_gli}} \\[1ex]
v_{\mathrm{MU\_\_J\_is\_gli}} &= \mathrm{MU}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{MU}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{MU}_{\mathrm{\_Cis\_gli}}}{\mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{MU\_\_J\_ic\_gli}} &= \mathrm{MU}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{MU}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{MU}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{MU}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{MU}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{mu\_gli\_m1}} \\[1ex]
v_{\mathrm{MU\_\_J\_ti\_gli\_m1}} &= \mathrm{MU}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qmu} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{mu\_gli\_m2}} \\[1ex]
v_{\mathrm{MU\_\_J\_ti\_gli\_m2}} &= \mathrm{MU}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{SK\_\_J\_out\_pl\_gli}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sk\_gli}} \\[1ex]
v_{\mathrm{SK\_\_J\_is\_gli}} &= \mathrm{SK}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{SK}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{SK}_{\mathrm{\_Cis\_gli}}}{\mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_ic\_gli}} &= \mathrm{SK}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SK}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{SK}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{SK}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{SK}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sk\_gli\_m1}} \\[1ex]
v_{\mathrm{SK\_\_J\_ti\_gli\_m1}} &= \mathrm{SK}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qsk} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{sk\_gli\_m2}} \\[1ex]
v_{\mathrm{SK\_\_J\_ti\_gli\_m2}} &= \mathrm{SK}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{AD\_\_J\_out\_pl\_gli}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ad\_gli}} \\[1ex]
v_{\mathrm{AD\_\_J\_is\_gli}} &= \mathrm{AD}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{AD}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{AD}_{\mathrm{\_Cis\_gli}}}{\mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_ic\_gli}} &= \mathrm{AD}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{AD}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{AD}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{AD}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{AD}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ad\_gli\_m1}} \\[1ex]
v_{\mathrm{AD\_\_J\_ti\_gli\_m1}} &= \mathrm{AD}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qad} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{ad\_gli\_m2}} \\[1ex]
v_{\mathrm{AD\_\_J\_ti\_gli\_m2}} &= \mathrm{AD}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{BO\_\_J\_out\_pl\_gli}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{bo\_gli}} \\[1ex]
v_{\mathrm{BO\_\_J\_is\_gli}} &= \mathrm{BO}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{BO}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{BO}_{\mathrm{\_Cis\_gli}}}{\mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_ic\_gli}} &= \mathrm{BO}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BO}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{BO}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{BO}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{BO}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{bo\_gli\_m1}} \\[1ex]
v_{\mathrm{BO\_\_J\_ti\_gli\_m1}} &= \mathrm{BO}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qbo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{bo\_gli\_m2}} \\[1ex]
v_{\mathrm{BO\_\_J\_ti\_gli\_m2}} &= \mathrm{BO}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli}} \\[1ex]
v_{\mathrm{GO\_\_J\_out\_pl\_gli}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{go\_gli}} \\[1ex]
v_{\mathrm{GO\_\_J\_is\_gli}} &= \mathrm{GO}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathopen{}\left(\mathrm{GO}_{\mathrm{\_Cpl\_gli}} - \frac{\mathrm{GO}_{\mathrm{\_Cis\_gli}}}{\mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_ic\_gli}} &= \mathrm{GO}_{\mathrm{\_PS\_gli}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GO}_{\mathrm{\_K\_int\_pls\_gli}}} \cdot \mathrm{GO}_{\mathrm{\_Cis\_gli}} - \frac{\mathrm{fu}_{\mathrm{gli}}}{\mathrm{GO}_{\mathrm{\_K\_cell\_pls\_gli}}} \cdot \mathrm{GO}_{\mathrm{\_Cic\_gli}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m1}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m1}} \\[1ex]
v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m1}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{go\_gli\_m1}} \\[1ex]
v_{\mathrm{GO\_\_J\_ti\_gli\_m1}} &= \mathrm{GO}_{\mathrm{\_PS\_gli\_m1}} \cdot \mathrm{fu}_{\mathrm{gli\_m1}} \cdot \mathopen{}\left(\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}} - \frac{\mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{Kp}_{\mathrm{gli\_m1}}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m2}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Car}_{\mathrm{gli\_m2}} \\[1ex]
v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m2}} &= \mathrm{Qgo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \cdot \mathrm{Cout}_{\mathrm{go\_gli\_m2}} \\[1ex]
v_{\mathrm{GO\_\_J\_ti\_gli\_m2}} &= \mathrm{GO}_{\mathrm{\_PS\_gli\_m2}} \cdot \mathrm{fu}_{\mathrm{gli\_m2}} \cdot \mathopen{}\left(\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}} - \frac{\mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{Kp}_{\mathrm{gli\_m2}}}\right)
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions and the rate rules:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}_{\mathrm{pl}}} \Bigl( v_{\mathrm{LU\_\_J\_out\_pl\_gli}} - v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli}} \\
&\quad {} - v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli}} - v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli}} \\
&\quad {} - v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli}} \\
&\quad {} - v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}_{\mathrm{pl}}} \Bigl( v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m1}} \\
&\quad {} - v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m1}} - v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m1}} \\
&\quad {} - v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m1}} \\
&\quad {} - v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}_{\mathrm{pl}}} \Bigl( v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m2}} \\
&\quad {} - v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m2}} - v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m2}} \\
&\quad {} - v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m2}} \\
&\quad {} - v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}_{\mathrm{pl}}} \Bigl( v_{\mathrm{J\_iv\_gli}} - v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli}} + v_{\mathrm{HE\_\_J\_out\_pl\_gli}} + v_{\mathrm{BR\_\_J\_out\_pl\_gli}} \\
&\quad {} + v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli}} + v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli}} + v_{\mathrm{LI\_\_J\_out\_pl\_gli}} + v_{\mathrm{KI\_\_J\_out\_pl\_gli}} \\
&\quad {} + v_{\mathrm{MU\_\_J\_out\_pl\_gli}} + v_{\mathrm{SK\_\_J\_out\_pl\_gli}} + v_{\mathrm{AD\_\_J\_out\_pl\_gli}} + v_{\mathrm{BO\_\_J\_out\_pl\_gli}} \\
&\quad {} + v_{\mathrm{GO\_\_J\_out\_pl\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}_{\mathrm{pl}}} \Bigl( v_{\mathrm{J\_iv\_gli\_m1}} - v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m1}} + v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m1}} \\
&\quad {} + v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m1}} + v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m1}} + v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m1}} \\
&\quad {} + v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m1}} \\
&\quad {} + v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}_{\mathrm{pl}}} \Bigl( -v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m2}} + v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_gli\_m2}} \\
&\quad {} + v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m2}} + v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m2}} \\
&\quad {} + v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vpo}_{\mathrm{pl}}} \Bigl( -v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli}} - v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli}} + v_{\mathrm{ST\_\_J\_out\_pl\_gli}} + v_{\mathrm{GU\_\_J\_out\_pl\_gli}} \\
&\quad {} + v_{\mathrm{SP\_\_J\_out\_pl\_gli}} + v_{\mathrm{PA\_\_J\_out\_pl\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vpo}_{\mathrm{pl}}} \Bigl( -v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m1}} - v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m1}} + v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m1}} \\
&\quad {} + v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m1}} + v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vpo}_{\mathrm{pl}}} \Bigl( -v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m2}} - v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_gli\_m2}} + v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m2}} \\
&\quad {} + v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m2}} + v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_tr\_rec\_gli}} + v_{\mathrm{GU\_\_J\_trs\_rec\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cbile}_{\mathrm{gli}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_bile\_gli}}}{\mathrm{Vbile}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Aurine}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= v_{\mathrm{KI\_\_J\_gfr\_gli\_m1}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m1}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cbile}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_M1BIL}} - v_{\mathrm{GU\_\_J\_bile\_gli\_m1}}}{\mathrm{Vbile}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Aurine}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= v_{\mathrm{KI\_\_J\_gfr\_gli\_m2}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m2}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cbile}_{\mathrm{gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_M2BIL}} - v_{\mathrm{GU\_\_J\_bile\_gli\_m2}}}{\mathrm{Vbile}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli}} - v_{\mathrm{LU\_\_J\_out\_pl\_gli}} - v_{\mathrm{LU\_\_J\_is\_gli}}}{\mathrm{LU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_is\_gli}} - v_{\mathrm{LU\_\_J\_ic\_gli}}}{\mathrm{LU}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_ic\_gli}}}{\mathrm{LU}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m1}} - v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{LU\_\_J\_ti\_gli\_m1}}}{\mathrm{LU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_ti\_gli\_m1}}}{\mathrm{LU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_in\_ve\_pl\_gli\_m2}} - v_{\mathrm{LU\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{LU\_\_J\_ti\_gli\_m2}}}{\mathrm{LU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_ti\_gli\_m2}}}{\mathrm{LU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{HE\_\_J\_out\_pl\_gli}} - v_{\mathrm{HE\_\_J\_is\_gli}}}{\mathrm{HE}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_is\_gli}} - v_{\mathrm{HE\_\_J\_ic\_gli}}}{\mathrm{HE}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_ic\_gli}}}{\mathrm{HE}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{HE\_\_J\_ti\_gli\_m1}}}{\mathrm{HE}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_ti\_gli\_m1}}}{\mathrm{HE}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{HE\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{HE\_\_J\_ti\_gli\_m2}}}{\mathrm{HE}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_ti\_gli\_m2}}}{\mathrm{HE}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{BR\_\_J\_out\_pl\_gli}} - v_{\mathrm{BR\_\_J\_is\_gli}}}{\mathrm{BR}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_is\_gli}} - v_{\mathrm{BR\_\_J\_ic\_gli}}}{\mathrm{BR}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_ic\_gli}}}{\mathrm{BR}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{BR\_\_J\_ti\_gli\_m1}}}{\mathrm{BR}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_ti\_gli\_m1}}}{\mathrm{BR}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{BR\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{BR\_\_J\_ti\_gli\_m2}}}{\mathrm{BR}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_ti\_gli\_m2}}}{\mathrm{BR}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli}} + v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli}} - v_{\mathrm{LI\_\_J\_out\_pl\_gli}} - v_{\mathrm{LI\_\_J\_is\_gli}}}{\mathrm{LI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_is\_gli}} - v_{\mathrm{LI\_\_J\_ic\_gli}}}{\mathrm{LI}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_ic\_gli}} - v_{\mathrm{LI\_\_GLI2M1}}}{\mathrm{LI}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m1}} + v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m1}} - v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{LI\_\_J\_is\_gli\_m1}}}{\mathrm{LI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cis\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_is\_gli\_m1}} - v_{\mathrm{LI\_\_J\_ic\_gli\_m1}}}{\mathrm{LI}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cic\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_ic\_gli\_m1}} + v_{\mathrm{LI\_\_GLI2M1}} - v_{\mathrm{LI\_\_M12M2}} - v_{\mathrm{LI\_\_M1BIL}}}{\mathrm{LI}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_in\_ar\_pl\_gli\_m2}} + v_{\mathrm{LI\_\_J\_in\_po\_pl\_gli\_m2}} - v_{\mathrm{LI\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{LI\_\_J\_is\_gli\_m2}}}{\mathrm{LI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cis\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_is\_gli\_m2}} - v_{\mathrm{LI\_\_J\_ic\_gli\_m2}}}{\mathrm{LI}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cic\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_ic\_gli\_m2}} + v_{\mathrm{LI\_\_M12M2}} - v_{\mathrm{LI\_\_M2BIL}}}{\mathrm{LI}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{KI\_\_J\_out\_pl\_gli}} - v_{\mathrm{KI\_\_J\_is\_gli}}}{\mathrm{KI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_is\_gli}} - v_{\mathrm{KI\_\_J\_ic\_gli}}}{\mathrm{KI}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_ic\_gli}}}{\mathrm{KI}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{KI\_\_J\_gfr\_gli\_m1}} - v_{\mathrm{KI\_\_J\_ti\_gli\_m1}}}{\mathrm{KI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_ti\_gli\_m1}}}{\mathrm{KI}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{KI\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{KI\_\_J\_gfr\_gli\_m2}} - v_{\mathrm{KI\_\_J\_ti\_gli\_m2}}}{\mathrm{KI}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_ti\_gli\_m2}}}{\mathrm{KI}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{ST\_\_J\_out\_pl\_gli}} - v_{\mathrm{ST\_\_J\_is\_gli}}}{\mathrm{ST}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_is\_gli}} - v_{\mathrm{ST\_\_J\_ic\_gli}}}{\mathrm{ST}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_ic\_gli}}}{\mathrm{ST}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{ST\_\_J\_ti\_gli\_m1}}}{\mathrm{ST}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_ti\_gli\_m1}}}{\mathrm{ST}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{ST\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{ST\_\_J\_ti\_gli\_m2}}}{\mathrm{ST}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_ti\_gli\_m2}}}{\mathrm{ST}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vpl}}} \Bigl( v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{GU\_\_J\_out\_pl\_gli}} - v_{\mathrm{GU\_\_J\_is\_gli}} + v_{\mathrm{GU\_\_J\_abs\_du\_gli}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_jej1\_gli}} + v_{\mathrm{GU\_\_J\_abs\_jej2\_gli}} + v_{\mathrm{GU\_\_J\_abs\_ile1\_gli}} + v_{\mathrm{GU\_\_J\_abs\_ile2\_gli}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_cae\_gli}} + v_{\mathrm{GU\_\_J\_abs\_asc\_gli}} + v_{\mathrm{GU\_\_J\_abs\_tra\_gli}} + v_{\mathrm{GU\_\_J\_abs\_des\_gli}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_sig\_gli}} + v_{\mathrm{GU\_\_J\_abs\_rec\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_is\_gli}} - v_{\mathrm{GU\_\_J\_ic\_gli}}}{\mathrm{GU}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_ic\_gli}}}{\mathrm{GU}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_tr\_st\_gli}} + v_{\mathrm{GU\_\_J\_po\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_st}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_du}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_st\_gli}} - v_{\mathrm{GU\_\_J\_tr\_du\_gli}} - v_{\mathrm{GU\_\_J\_abs\_du\_gli}} + v_{\mathrm{GU\_\_J\_bile\_gli}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_du\_gli}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_du\_gli}} - v_{\mathrm{GU\_\_J\_tr\_jej1\_gli}} - v_{\mathrm{GU\_\_J\_abs\_jej1\_gli}} + v_{\mathrm{GU\_\_J\_dis\_jej1\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej1\_gli}} - v_{\mathrm{GU\_\_J\_tr\_jej2\_gli}} - v_{\mathrm{GU\_\_J\_abs\_jej2\_gli}} + v_{\mathrm{GU\_\_J\_dis\_jej2\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej2\_gli}} - v_{\mathrm{GU\_\_J\_tr\_ile1\_gli}} - v_{\mathrm{GU\_\_J\_abs\_ile1\_gli}} + v_{\mathrm{GU\_\_J\_dis\_ile1\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile1\_gli}} - v_{\mathrm{GU\_\_J\_tr\_ile2\_gli}} - v_{\mathrm{GU\_\_J\_abs\_ile2\_gli}} + v_{\mathrm{GU\_\_J\_dis\_ile2\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile2\_gli}} - v_{\mathrm{GU\_\_J\_tr\_cae\_gli}} - v_{\mathrm{GU\_\_J\_abs\_cae\_gli}} + v_{\mathrm{GU\_\_J\_dis\_cae\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_cae\_gli}} - v_{\mathrm{GU\_\_J\_tr\_asc\_gli}} - v_{\mathrm{GU\_\_J\_abs\_asc\_gli}} + v_{\mathrm{GU\_\_J\_dis\_asc\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_asc\_gli}} - v_{\mathrm{GU\_\_J\_tr\_tra\_gli}} - v_{\mathrm{GU\_\_J\_abs\_tra\_gli}} + v_{\mathrm{GU\_\_J\_dis\_tra\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_tra\_gli}} - v_{\mathrm{GU\_\_J\_tr\_des\_gli}} - v_{\mathrm{GU\_\_J\_abs\_des\_gli}} + v_{\mathrm{GU\_\_J\_dis\_des\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_des\_gli}} - v_{\mathrm{GU\_\_J\_tr\_sig\_gli}} - v_{\mathrm{GU\_\_J\_abs\_sig\_gli}} + v_{\mathrm{GU\_\_J\_dis\_sig\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_sig\_gli}} - v_{\mathrm{GU\_\_J\_tr\_rec\_gli}} - v_{\mathrm{GU\_\_J\_abs\_rec\_gli}} + v_{\mathrm{GU\_\_J\_dis\_rec\_gli}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_du\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_st\_gli}} - v_{\mathrm{GU\_\_J\_dis\_du\_gli}} - v_{\mathrm{GU\_\_J\_trs\_du\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_du\_gli}} - v_{\mathrm{GU\_\_J\_dis\_jej1\_gli}} - v_{\mathrm{GU\_\_J\_trs\_jej1\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_jej1\_gli}} - v_{\mathrm{GU\_\_J\_dis\_jej2\_gli}} - v_{\mathrm{GU\_\_J\_trs\_jej2\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_jej2\_gli}} - v_{\mathrm{GU\_\_J\_dis\_ile1\_gli}} - v_{\mathrm{GU\_\_J\_trs\_ile1\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_ile1\_gli}} - v_{\mathrm{GU\_\_J\_dis\_ile2\_gli}} - v_{\mathrm{GU\_\_J\_trs\_ile2\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_cae\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_ile2\_gli}} - v_{\mathrm{GU\_\_J\_dis\_cae\_gli}} - v_{\mathrm{GU\_\_J\_trs\_cae\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_asc\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_cae\_gli}} - v_{\mathrm{GU\_\_J\_dis\_asc\_gli}} - v_{\mathrm{GU\_\_J\_trs\_asc\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_tra\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_asc\_gli}} - v_{\mathrm{GU\_\_J\_dis\_tra\_gli}} - v_{\mathrm{GU\_\_J\_trs\_tra\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_des\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_tra\_gli}} - v_{\mathrm{GU\_\_J\_dis\_des\_gli}} - v_{\mathrm{GU\_\_J\_trs\_des\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_sig\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_des\_gli}} - v_{\mathrm{GU\_\_J\_dis\_sig\_gli}} - v_{\mathrm{GU\_\_J\_trs\_sig\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_rec\_gli}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_sig\_gli}} - v_{\mathrm{GU\_\_J\_dis\_rec\_gli}} - v_{\mathrm{GU\_\_J\_trs\_rec\_gli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vpl}}} \Bigl( v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{GU\_\_J\_ti\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m1}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m1}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m1}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m1}} + v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_ti\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m1}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_st}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m1}} + v_{\mathrm{GU\_\_J\_bile\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_du}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m1}} - v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m1}} - v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vpl}}} \Bigl( v_{\mathrm{GU\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{GU\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{GU\_\_J\_ti\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m2}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m2}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m2}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m2}} + v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_ti\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_st\_gli\_m2}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_st}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_du\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_st\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_du\_gli\_m2}} + v_{\mathrm{GU\_\_J\_bile\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_du}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_du\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_jej1\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej1\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_jej2\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej2\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_ile1\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile1\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_ile2\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_cae\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile2\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_cae\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_asc\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_cae\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_asc\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_tra\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_asc\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_tra\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_des\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_tra\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_des\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_sig\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_des\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_sig\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_rec\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_sig\_gli\_m2}} - v_{\mathrm{GU\_\_J\_tr\_rec\_gli\_m2}} - v_{\mathrm{GU\_\_J\_abs\_rec\_gli\_m2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{SP\_\_J\_out\_pl\_gli}} - v_{\mathrm{SP\_\_J\_is\_gli}}}{\mathrm{SP}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_is\_gli}} - v_{\mathrm{SP\_\_J\_ic\_gli}}}{\mathrm{SP}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_ic\_gli}}}{\mathrm{SP}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{SP\_\_J\_ti\_gli\_m1}}}{\mathrm{SP}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_ti\_gli\_m1}}}{\mathrm{SP}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{SP\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{SP\_\_J\_ti\_gli\_m2}}}{\mathrm{SP}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_ti\_gli\_m2}}}{\mathrm{SP}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{PA\_\_J\_out\_pl\_gli}} - v_{\mathrm{PA\_\_J\_is\_gli}}}{\mathrm{PA}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_is\_gli}} - v_{\mathrm{PA\_\_J\_ic\_gli}}}{\mathrm{PA}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_ic\_gli}}}{\mathrm{PA}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{PA\_\_J\_ti\_gli\_m1}}}{\mathrm{PA}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_ti\_gli\_m1}}}{\mathrm{PA}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{PA\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{PA\_\_J\_ti\_gli\_m2}}}{\mathrm{PA}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_ti\_gli\_m2}}}{\mathrm{PA}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{MU\_\_J\_out\_pl\_gli}} - v_{\mathrm{MU\_\_J\_is\_gli}}}{\mathrm{MU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_is\_gli}} - v_{\mathrm{MU\_\_J\_ic\_gli}}}{\mathrm{MU}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_ic\_gli}}}{\mathrm{MU}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{MU\_\_J\_ti\_gli\_m1}}}{\mathrm{MU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_ti\_gli\_m1}}}{\mathrm{MU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{MU\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{MU\_\_J\_ti\_gli\_m2}}}{\mathrm{MU}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_ti\_gli\_m2}}}{\mathrm{MU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{SK\_\_J\_out\_pl\_gli}} - v_{\mathrm{SK\_\_J\_is\_gli}}}{\mathrm{SK}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_is\_gli}} - v_{\mathrm{SK\_\_J\_ic\_gli}}}{\mathrm{SK}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_ic\_gli}}}{\mathrm{SK}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{SK\_\_J\_ti\_gli\_m1}}}{\mathrm{SK}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_ti\_gli\_m1}}}{\mathrm{SK}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{SK\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{SK\_\_J\_ti\_gli\_m2}}}{\mathrm{SK}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_ti\_gli\_m2}}}{\mathrm{SK}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{AD\_\_J\_out\_pl\_gli}} - v_{\mathrm{AD\_\_J\_is\_gli}}}{\mathrm{AD}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_is\_gli}} - v_{\mathrm{AD\_\_J\_ic\_gli}}}{\mathrm{AD}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_ic\_gli}}}{\mathrm{AD}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{AD\_\_J\_ti\_gli\_m1}}}{\mathrm{AD}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_ti\_gli\_m1}}}{\mathrm{AD}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{AD\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{AD\_\_J\_ti\_gli\_m2}}}{\mathrm{AD}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_ti\_gli\_m2}}}{\mathrm{AD}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{BO\_\_J\_out\_pl\_gli}} - v_{\mathrm{BO\_\_J\_is\_gli}}}{\mathrm{BO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_is\_gli}} - v_{\mathrm{BO\_\_J\_ic\_gli}}}{\mathrm{BO}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_ic\_gli}}}{\mathrm{BO}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{BO\_\_J\_ti\_gli\_m1}}}{\mathrm{BO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_ti\_gli\_m1}}}{\mathrm{BO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{BO\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{BO\_\_J\_ti\_gli\_m2}}}{\mathrm{BO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_ti\_gli\_m2}}}{\mathrm{BO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cpl\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli}} - v_{\mathrm{GO\_\_J\_out\_pl\_gli}} - v_{\mathrm{GO\_\_J\_is\_gli}}}{\mathrm{GO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cis\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_is\_gli}} - v_{\mathrm{GO\_\_J\_ic\_gli}}}{\mathrm{GO}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cic\_gli}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_ic\_gli}}}{\mathrm{GO}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m1}} - v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m1}} - v_{\mathrm{GO\_\_J\_ti\_gli\_m1}}}{\mathrm{GO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cti\_gli\_m1}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_ti\_gli\_m1}}}{\mathrm{GO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cpl\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_in\_ar\_pl\_gli\_m2}} - v_{\mathrm{GO\_\_J\_out\_pl\_gli\_m2}} - v_{\mathrm{GO\_\_J\_ti\_gli\_m2}}}{\mathrm{GO}_{\mathrm{\_Vpl}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cti\_gli\_m2}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_ti\_gli\_m2}}}{\mathrm{GO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{gli}}}{\mathrm{d} t} &= -v_{\mathrm{J\_iv\_gli}} \cdot \mathrm{Mr}_{\mathrm{gli}} + \mathrm{Ri}_{\mathrm{gli}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{d} t} &= -\mathopen{}\left(v_{\mathrm{GU\_\_J\_po\_gli}} + v_{\mathrm{GU\_\_J\_trs\_st\_gli}}\right) \cdot \mathrm{Mr}_{\mathrm{gli}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{gli\_m1}}}{\mathrm{d} t} &= -v_{\mathrm{J\_iv\_gli\_m1}} \cdot \mathrm{Mr}_{\mathrm{gli\_m1}} + \mathrm{Ri}_{\mathrm{gli\_m1}} \qquad \text{(rate rule)}
\end{aligned}
$$
