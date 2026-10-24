# Model for glimepiride absorption in the small intestine

Model `glimepiride_intestine`, SBML Level 3 Version 2, read from glimepiride\_intestine.xml, written by sbmlode 0.3.0.

Model for glimepiride absorption

dissolution of the tablet and absorption of glimepiride, nearly complete (F\_gli\_abs, bioavailability \~100 % \[Badian1994\]); the unabsorbed glimepiride is excreted in feces (1-2 % of the dose \[FDA1995\])

fecal excretion of the metabolites M1 and M2, which reach the lumen with the bile (liver model)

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
| $\mathrm{Vext}$ | `Vext` | plasma | $1$ | l | ✓ |
| $\mathrm{Vlumen}$ | `Vlumen` | intestinal lumen (inner part of intestine) | $1$ | l |  |
| $\mathrm{Vfeces}$ | `Vfeces` | feces | $1$ | l | ✓ |
| $\mathrm{Vstomach}$ | `Vstomach` | stomach | $1$ | l | ✓ |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{gli}_{\mathrm{stomach}}$ | `gli_stomach` | glimepiride (stomach) | $\mathrm{Vstomach}$ |  | mmol | amount, boundary |
| $\mathrm{gli}_{\mathrm{lumen}}$ | `gli_lumen` | glimepiride (intestines) | $\mathrm{Vlumen}$ | $0$ | mmol/l | concentration |
| $\mathrm{gli}_{\mathrm{ext}}$ | `gli_ext` | glimepiride (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $\mathrm{m1}_{\mathrm{lumen}}$ | `m1_lumen` | M1 (intestines) | $\mathrm{Vlumen}$ | $0$ | mmol/l | concentration |
| $\mathrm{m2}_{\mathrm{lumen}}$ | `m2_lumen` | M2 (intestines) | $\mathrm{Vlumen}$ | $0$ | mmol/l | concentration |
| $\mathrm{gli}_{\mathrm{feces}}$ | `gli_feces` | glimepiride (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{m1}_{\mathrm{feces}}$ | `m1_feces` | M1 (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |
| $\mathrm{m2}_{\mathrm{feces}}$ | `m2_feces` | M2 (feces) | $\mathrm{Vfeces}$ |  | mmol | amount |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $F_{\mathrm{gli\_abs}}$ | `F_gli_abs` | fraction absorbed glimepiride | $0.985$ | \- | ✓ |
| $\mathrm{GLIABS}_{\mathrm{k}}$ | `GLIABS_k` | rate of glimepiride absorption | $0.0112790723699065$ | 1/min | ✓ |
| $\mathrm{MEXC}_{\mathrm{k}}$ | `MEXC_k` | rate of the fecal excretion of M1 and M2 | $0.0007$ | 1/min | ✓ |
| $\mathrm{PODOSE}_{\mathrm{gli}}$ | `PODOSE_gli` | oral dose glimepiride \[mg\] | $0$ | mg |  |
| $\mathrm{Ka}_{\mathrm{dis\_gli}}$ | `Ka_dis_gli` | Ka\_dis \[1/hr\] dissolution glimepiride | $2$ | 1/hr | ✓ |
| $\mathrm{Mr}_{\mathrm{gli}}$ | `Mr_gli` | Molecular weight glimepiride \[g/mole\] | $490.616$ | g/mol | ✓ |
| $\mathrm{absorption}$ | `absorption` | absorption glimepiride |  | mmol/min |  |

## Initial assignments and assignment rules

The initial assignments set the values at $t = 0$:

$$
\begin{aligned}
\mathrm{gli}_{\mathrm{stomach}} &= 0 \cdot \mathrm{Vstomach} \\[1ex]
\mathrm{gli}_{\mathrm{feces}} &= 0 \cdot \mathrm{Vfeces} \\[1ex]
\mathrm{m1}_{\mathrm{feces}} &= 0 \cdot \mathrm{Vfeces} \\[1ex]
\mathrm{m2}_{\mathrm{feces}} &= 0 \cdot \mathrm{Vfeces}
\end{aligned}
$$

The assignment rules hold at every time $t$:

$$
\begin{aligned}
\mathrm{absorption} &= \mathrm{GLIABS}_{\mathrm{k}} \cdot \mathrm{Vlumen} \cdot \mathrm{gli}_{\mathrm{lumen}}
\end{aligned}
$$

## Reactions

| Rate | Id | Name | Equation |
| --- | --- | --- | --- |
| $v_{\mathrm{GLIABS}}$ | `GLIABS` | absorption glimepiride | $\mathrm{gli}_{\mathrm{lumen}} \longrightarrow \mathrm{gli}_{\mathrm{ext}}$ |
| $v_{\mathrm{GLIEXC}}$ | `GLIEXC` | excretion glimepiride (feces) | $\mathrm{gli}_{\mathrm{lumen}} \longrightarrow \mathrm{gli}_{\mathrm{feces}}$ |
| $v_{\mathrm{M1EXC}}$ | `M1EXC` | excretion M1 (feces) | $\mathrm{m1}_{\mathrm{lumen}} \longrightarrow \mathrm{m1}_{\mathrm{feces}}$ |
| $v_{\mathrm{M2EXC}}$ | `M2EXC` | excretion M2 (feces) | $\mathrm{m2}_{\mathrm{lumen}} \longrightarrow \mathrm{m2}_{\mathrm{feces}}$ |
| $v_{\mathrm{dissolution\_gli}}$ | `dissolution_gli` | dissolution glimepiride | $\mathrm{gli}_{\mathrm{stomach}} \longrightarrow \mathrm{gli}_{\mathrm{lumen}}$ |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{GLIABS}} &= F_{\mathrm{gli\_abs}} \cdot \mathrm{absorption} \\[1ex]
v_{\mathrm{GLIEXC}} &= \mathopen{}\left(1 - F_{\mathrm{gli\_abs}}\right) \cdot \mathrm{absorption} \\[1ex]
v_{\mathrm{M1EXC}} &= \mathrm{MEXC}_{\mathrm{k}} \cdot \mathrm{Vlumen} \cdot \mathrm{m1}_{\mathrm{lumen}} \\[1ex]
v_{\mathrm{M2EXC}} &= \mathrm{MEXC}_{\mathrm{k}} \cdot \mathrm{Vlumen} \cdot \mathrm{m2}_{\mathrm{lumen}} \\[1ex]
v_{\mathrm{dissolution\_gli}} &= \frac{\frac{\mathrm{Ka}_{\mathrm{dis\_gli}}}{60} \cdot \mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{Mr}_{\mathrm{gli}}}
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions and the rate rules:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{gli}_{\mathrm{lumen}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GLIABS}} - v_{\mathrm{GLIEXC}} + v_{\mathrm{dissolution\_gli}}}{\mathrm{Vlumen}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{gli}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GLIABS}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{lumen}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{M1EXC}}}{\mathrm{Vlumen}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{lumen}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{M2EXC}}}{\mathrm{Vlumen}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{gli}_{\mathrm{feces}}}{\mathrm{d} t} &= v_{\mathrm{GLIEXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{feces}}}{\mathrm{d} t} &= v_{\mathrm{M1EXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{feces}}}{\mathrm{d} t} &= v_{\mathrm{M2EXC}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PODOSE}_{\mathrm{gli}}}{\mathrm{d} t} &= -v_{\mathrm{dissolution\_gli}} \cdot \mathrm{Mr}_{\mathrm{gli}} \qquad \text{(rate rule)}
\end{aligned}
$$
