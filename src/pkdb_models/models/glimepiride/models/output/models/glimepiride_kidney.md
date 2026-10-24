# Model for renal M1 and M2 excretion.

Model `glimepiride_kidney`, SBML Level 3 Version 2, read from glimepiride\_kidney.xml, written by sbmlode 0.3.0.

Model for renal M1 and M2 excretion.

Glimepiride is fully metabolized in the liver, and no unchanged drug is excreted \[FDA label\].

\~60 % of the total radioactivity is excreted in urine (M1: predominant), and \~40% is excreted in feces (M2: predominant) \[FDA label\].

The renal clearances of M1 and M2 are proportional to the glomerular filtration rate (GFR = f\_renal\_function \* GFR\_base), 0.57 and 0.73 times the creatinine clearance \[Rosenkranz1996a\].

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
| $\mathrm{Vext}$ | `Vext` | plasma | $1.5$ | l | ✓ |
| $\mathrm{Vki}$ | `Vki` | kidney | $0.3$ | l | ✓ |
| $\mathrm{Vurine}$ | `Vurine` | urine | $1$ | l | ✓ |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{m1}_{\mathrm{ext}}$ | `m1_ext` | M1 (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $\mathrm{m1}_{\mathrm{urine}}$ | `m1_urine` | M1 (urine) | $\mathrm{Vurine}$ |  | mmol | amount |
| $\mathrm{m2}_{\mathrm{ext}}$ | `m2_ext` | M2 (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $\mathrm{m2}_{\mathrm{urine}}$ | `m2_urine` | M2 (urine) | $\mathrm{Vurine}$ |  | mmol | amount |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $f_{\mathrm{renal\_function}}$ | `f_renal_function` | renal function | $1$ | \- | ✓ |
| $\mathrm{GFR}_{\mathrm{base}}$ | `GFR_base` | glomerular filtration rate (healthy) | $101$ | ml/min | ✓ |
| $\mathrm{GFR}$ | `GFR` | glomerular filtration rate |  | ml/min |  |
| $\mathrm{crcl}$ | `crcl` | creatinine clearance |  | ml/min |  |
| $\mathrm{M1EX}_{\mathrm{f}}$ | `M1EX_f` | renal clearance of M1 relative to the GFR | $0.595985609129237$ | \- | ✓ |
| $\mathrm{M2EX}_{\mathrm{f}}$ | `M2EX_f` | renal clearance of M2 relative to the GFR | $0.400311235899188$ | \- | ✓ |

## Initial assignments and assignment rules

The initial assignments set the values at $t = 0$:

$$
\begin{aligned}
\mathrm{m1}_{\mathrm{urine}} &= 0 \cdot \mathrm{Vurine} \\[1ex]
\mathrm{m2}_{\mathrm{urine}} &= 0 \cdot \mathrm{Vurine}
\end{aligned}
$$

The assignment rules hold at every time $t$:

$$
\begin{aligned}
\mathrm{GFR} &= f_{\mathrm{renal\_function}} \cdot \mathrm{GFR}_{\mathrm{base}} \\[1ex]
\mathrm{crcl} &= \mathrm{GFR}
\end{aligned}
$$

## Reactions

| Rate | Id | Name | Equation |
| --- | --- | --- | --- |
| $v_{\mathrm{M1EX}}$ | `M1EX` | M1 excretion (M1EX) | $\mathrm{m1}_{\mathrm{ext}} \longrightarrow \mathrm{m1}_{\mathrm{urine}}$ |
| $v_{\mathrm{M2EX}}$ | `M2EX` | M2 excretion (M2EX) | $\mathrm{m2}_{\mathrm{ext}} \longrightarrow \mathrm{m2}_{\mathrm{urine}}$ |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{M1EX}} &= \mathrm{GFR} \cdot 0.001 \cdot \mathrm{M1EX}_{\mathrm{f}} \cdot \mathrm{m1}_{\mathrm{ext}} \\[1ex]
v_{\mathrm{M2EX}} &= \mathrm{GFR} \cdot 0.001 \cdot \mathrm{M2EX}_{\mathrm{f}} \cdot \mathrm{m2}_{\mathrm{ext}}
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{M1EX}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{urine}}}{\mathrm{d} t} &= v_{\mathrm{M1EX}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{M2EX}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{urine}}}{\mathrm{d} t} &= v_{\mathrm{M2EX}}
\end{aligned}
$$
