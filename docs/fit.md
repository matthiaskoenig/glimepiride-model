# Fit

The adopted fits with their parameters and the figures of their reports. Every figure is interactive: a click on a legend entry hides its curves, a click on a curve selects it and the pointer reads out the point under it.

## PK_20261031_024416__3c43d

[Fit report](https://matthiaskoenig.github.io/glimepiride-model/fit/PK_20261031_024416__3c43d/index.html) · [Methods report (PDF)](https://matthiaskoenig.github.io/glimepiride-model/fit/PK_20261031_024416__3c43d/report.pdf)

| Parameter | Value | Unit | Confidence interval | Identifiability |
| --- | --- | --- | --- | --- |
| `Kp_gli` | 0.5877 | dimensionless | 0.4405 - 0.8078 | identifiable |
| `LI__GLI2M1_Vmax` | 0.004202 | mmol/min/l | 0.003597 - 0.004905 | identifiable |
| `LI__M12M2_k` | 0.02449 | 1/min | 0.0175 - 0.03301 | identifiable |
| `LI__M1BIL_k` | 0.005626 | 1/min | 0.002313 - 0.009927 | identifiable |
| `LI__M2BIL_k` | 0.03134 | 1/min | 0.01586 - 0.05004 | identifiable |
| `LI__kps_gli_m1` | 0.05828 | 1/min | 0.0344 - 0.1014 | identifiable |
| `ftissue_gli` | 6.006 | l/min | 4.859 - 7.337 | identifiable |
| `fu_ref_gli_m1` | 0.4141 | dimensionless | 0.3289 - 0.5257 | identifiable |
| `fu_ref_gli_m2` | 0.3194 | dimensionless | 0.2138 - 0.4997 | identifiable |
| `ka_gli` | 1.281 | 1/hr | 1.153 - 1.457 | identifiable |

### Traces of the optimizers

<figure class="release-figure" data-figure="fit/PK_20261031_024416__3c43d/plots/traces" data-figure-spec-src="fit/PK_20261031_024416__3c43d/plots/traces.spec.js"><img src="fit/PK_20261031_024416__3c43d/plots/traces.svg" alt="Traces of the optimizers" loading="lazy"><figcaption>Cost of the optimizers over their steps.</figcaption></figure>

### Waterfall

<figure class="release-figure" data-figure="fit/PK_20261031_024416__3c43d/plots/waterfall" data-figure-spec-src="fit/PK_20261031_024416__3c43d/plots/waterfall.spec.js"><img src="fit/PK_20261031_024416__3c43d/plots/waterfall.svg" alt="Waterfall" loading="lazy"><figcaption>Cost of the optimization runs, ordered.</figcaption></figure>

### Goodness of fit

<figure class="release-figure" data-figure="fit/PK_20261031_024416__3c43d/plots/goodness_of_fit" data-figure-spec-src="fit/PK_20261031_024416__3c43d/plots/goodness_of_fit.spec.js"><img src="fit/PK_20261031_024416__3c43d/plots/goodness_of_fit.svg" alt="Goodness of fit" loading="lazy"><figcaption>Prediction against the measured data points, per kind of fit mapping, with the agreement of the training data, the lines of twofold and the metrics of the panel.</figcaption></figure>

### Bland-Altman

<figure class="release-figure" data-figure="fit/PK_20261031_024416__3c43d/plots/bland_altman" data-figure-spec-src="fit/PK_20261031_024416__3c43d/plots/bland_altman.spec.js"><img src="fit/PK_20261031_024416__3c43d/plots/bland_altman.svg" alt="Bland-Altman" loading="lazy"><figcaption>Agreement of prediction and measurement as a ratio, per kind of fit mapping, with the agreement of the training data and the agreement of the panel.</figcaption></figure>

### Profile likelihood

<figure class="release-figure" data-figure="fit/PK_20261031_024416__3c43d/plots/profiles" data-figure-spec-src="fit/PK_20261031_024416__3c43d/plots/profiles.spec.js"><img src="fit/PK_20261031_024416__3c43d/plots/profiles.svg" alt="Profile likelihood" loading="lazy"><figcaption>Profile likelihood of every parameter: the cost with the parameter fixed and the other parameters optimized, the threshold of the confidence level and the confidence interval.</figcaption></figure>

<script src="figures.js" defer></script>
