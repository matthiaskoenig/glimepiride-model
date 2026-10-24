# Model for hepatic glimepiride metabolism.

Model `glimepiride_liver`, SBML Level 3 Version 2, read from glimepiride\_liver.xml, written by sbmlode 0.3.0.

Model for hepatic glimepiride metabolism. Glimepiride is completely biotransformed by hepatic oxidative metabolism. The CYP2C9 enzyme transforms glimepiride to the cyclohexylhydroxymethyl derivative (M1), which is further metabolized to form the carboxy derivative (M2) by cytosolic enzymes. \[FDA label\]

CYP2C9 acts on the unbound glimepiride (fu\_gli, &gt;99.5 % bound to plasma proteins), with the in vitro Km of the unbound drug, so that the metabolism is linear at clinical doses.

M1 and M2 are exported into the plasma and excreted into the bile (M1BIL, M2BIL), from where they reach the lumen of the intestine and the feces (M2 &gt; M1 in feces \[FDA1995\]).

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
| $\mathrm{Vli}$ | `Vli` | liver | $1.5$ | l | ✓ |
| $\mathrm{Vlumen}$ | `Vlumen` | intestinal lumen (inner part of intestine) | $1$ | l |  |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{gli}_{\mathrm{ext}}$ | `gli_ext` | glimepiride (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $\mathrm{gli}$ | `gli` | glimepiride (liver) | $\mathrm{Vli}$ | $0$ | mmol/l | concentration |
| $\mathrm{m1}_{\mathrm{ext}}$ | `m1_ext` | M1 (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $m_{1}$ | `m1` | M1 (liver) | $\mathrm{Vli}$ | $0$ | mmol/l | concentration |
| $\mathrm{m2}_{\mathrm{ext}}$ | `m2_ext` | M2 (plasma) | $\mathrm{Vext}$ | $0$ | mmol/l | concentration |
| $m_{2}$ | `m2` | M2 (liver) | $\mathrm{Vli}$ | $0$ | mmol/l | concentration |
| $\mathrm{m1}_{\mathrm{lumen}}$ | `m1_lumen` | M1 (intestinal lumen) | $\mathrm{Vlumen}$ | $0$ | mmol/l | concentration |
| $\mathrm{m2}_{\mathrm{lumen}}$ | `m2_lumen` | M2 (intestinal lumen) | $\mathrm{Vlumen}$ | $0$ | mmol/l | concentration |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{GLIIM}_{\mathrm{k}}$ | `GLIIM_k` | rate glimepiride import | $100$ | 1/min | ✓ |
| $\mathrm{GLI2M1}_{\mathrm{Vmax}}$ | `GLI2M1_Vmax` | rate glimepiride conversion | $0.00721430264593211$ | mmol/min/l | ✓ |
| $\mathrm{fu}_{\mathrm{gli}}$ | `fu_gli` | fraction unbound glimepiride | $0.005$ | \- | ✓ |
| $\mathrm{GLI2M1}_{\mathrm{Km\_gli}}$ | `GLI2M1_Km_gli` | Km gli | $0.00225$ | mmol/l | ✓ |
| $f_{\mathrm{cyp2c9}}$ | `f_cyp2c9` | scaling factor CYP2C9 activity | $1$ | \- | ✓ |
| $\mathrm{M1EX}_{\mathrm{k}}$ | `M1EX_k` | rate M1 export | $0.0538897673608325$ | 1/min | ✓ |
| $\mathrm{M12M2}_{\mathrm{k}}$ | `M12M2_k` | rate m1 -&gt; m2 conversion | $0.0209464345316096$ | 1/min | ✓ |
| $\mathrm{M2EX}_{\mathrm{k}}$ | `M2EX_k` | rate M2 export | $1$ | 1/min | ✓ |
| $\mathrm{M1BIL}_{\mathrm{k}}$ | `M1BIL_k` | rate M1 biliary excretion | $0.00495759263956684$ | 1/min | ✓ |
| $\mathrm{M2BIL}_{\mathrm{k}}$ | `M2BIL_k` | rate M2 biliary excretion | $0.0157486897800933$ | 1/min | ✓ |

## Reactions

| Rate | Id | Name | Equation |
| --- | --- | --- | --- |
| $v_{\mathrm{GLIIM}}$ | `GLIIM` | glimepiride import | $\mathrm{gli}_{\mathrm{ext}} \rightleftharpoons \mathrm{gli}$ |
| $v_{\mathrm{GLI2M1}}$ | `GLI2M1` | glimepiride → M1 (CYP2C9) | $\mathrm{gli} \longrightarrow m_{1}$ |
| $v_{\mathrm{M1EX}}$ | `M1EX` | M1 export | $m_{1} \rightleftharpoons \mathrm{m1}_{\mathrm{ext}}$ |
| $v_{\mathrm{M12M2}}$ | `M12M2` | M1 → M2 | $m_{1} \longrightarrow m_{2}$ |
| $v_{\mathrm{M2EX}}$ | `M2EX` | M2 export | $m_{2} \rightleftharpoons \mathrm{m2}_{\mathrm{ext}}$ |
| $v_{\mathrm{M1BIL}}$ | `M1BIL` | M1 biliary excretion | $m_{1} \longrightarrow \mathrm{m1}_{\mathrm{lumen}}$ |
| $v_{\mathrm{M2BIL}}$ | `M2BIL` | M2 biliary excretion | $m_{2} \longrightarrow \mathrm{m2}_{\mathrm{lumen}}$ |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{GLIIM}} &= \mathrm{GLIIM}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot \mathopen{}\left(\mathrm{gli}_{\mathrm{ext}} - \mathrm{gli}\right) \\[1ex]
v_{\mathrm{GLI2M1}} &= \frac{f_{\mathrm{cyp2c9}} \cdot \mathrm{GLI2M1}_{\mathrm{Vmax}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{gli}}{\mathrm{fu}_{\mathrm{gli}} \cdot \mathrm{gli} + \mathrm{GLI2M1}_{\mathrm{Km\_gli}}} \\[1ex]
v_{\mathrm{M1EX}} &= \mathrm{M1EX}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot \mathopen{}\left(m_{1} - \mathrm{m1}_{\mathrm{ext}}\right) \\[1ex]
v_{\mathrm{M12M2}} &= \mathrm{M12M2}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot m_{1} \\[1ex]
v_{\mathrm{M2EX}} &= \mathrm{M2EX}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot \mathopen{}\left(m_{2} - \mathrm{m2}_{\mathrm{ext}}\right) \\[1ex]
v_{\mathrm{M1BIL}} &= \mathrm{M1BIL}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot m_{1} \\[1ex]
v_{\mathrm{M2BIL}} &= \mathrm{M2BIL}_{\mathrm{k}} \cdot \mathrm{Vli} \cdot m_{2}
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{gli}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GLIIM}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{gli}}{\mathrm{d} t} &= \frac{v_{\mathrm{GLIIM}} - v_{\mathrm{GLI2M1}}}{\mathrm{Vli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{v_{\mathrm{M1EX}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} m_{1}}{\mathrm{d} t} &= \frac{v_{\mathrm{GLI2M1}} - v_{\mathrm{M1EX}} - v_{\mathrm{M12M2}} - v_{\mathrm{M1BIL}}}{\mathrm{Vli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{ext}}}{\mathrm{d} t} &= \frac{v_{\mathrm{M2EX}}}{\mathrm{Vext}} \\[1ex]
\frac{\mathrm{d} m_{2}}{\mathrm{d} t} &= \frac{v_{\mathrm{M12M2}} - v_{\mathrm{M2EX}} - v_{\mathrm{M2BIL}}}{\mathrm{Vli}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m1}_{\mathrm{lumen}}}{\mathrm{d} t} &= \frac{v_{\mathrm{M1BIL}}}{\mathrm{Vlumen}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{m2}_{\mathrm{lumen}}}{\mathrm{d} t} &= \frac{v_{\mathrm{M2BIL}}}{\mathrm{Vlumen}}
\end{aligned}
$$
