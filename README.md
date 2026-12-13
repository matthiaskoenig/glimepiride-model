[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14628700.svg)](https://doi.org/10.5281/zenodo.14628700)
[![Release](https://img.shields.io/github/v/release/matthiaskoenig/glimepiride-model)](https://github.com/matthiaskoenig/glimepiride-model/releases)
[![Documentation](https://github.com/matthiaskoenig/glimepiride-model/actions/workflows/docs.yml/badge.svg)](https://matthiaskoenig.github.io/glimepiride-model/)
[![CI](https://github.com/matthiaskoenig/glimepiride-model/actions/workflows/ci.yml/badge.svg)](https://github.com/matthiaskoenig/glimepiride-model/actions/workflows/ci.yml)
[![Docker](https://img.shields.io/docker/v/matthiaskoenig/glimepiride?sort=semver&label=docker)](https://hub.docker.com/r/matthiaskoenig/glimepiride)
[![Python](https://img.shields.io/badge/python-3.14%20%7C%203.15-blue)](https://www.python.org)
[![Code license: MIT](https://img.shields.io/badge/code%20license-MIT-blue)](https://opensource.org/license/MIT)
[![Model license: CC BY-SA 4.0](https://img.shields.io/badge/model%20license-CC%20BY--SA%204.0-lightgrey)](https://creativecommons.org/licenses/by-sa/4.0/)

# Physiologically based pharmacokinetic (PBPK) model of glimepiride

This repository provides the glimepiride physiologically based pharmacokinetic (PBPK) model: the absorption of glimepiride, its metabolism by CYP2C9 in the liver to hydroxy-glimepiride (M1) and carboxy-glimepiride (M2), the renal and biliary excretion of the metabolites and the effects of the CYP2C9 genotype, of impaired renal and hepatic function and of the body weight.

Open the app of the model in your browser, every simulation runs there: <https://matthiaskoenig.github.io/glimepiride-model/glimepiride_app.html> (one file, also [`models/glimepiride_app.html`](models/glimepiride_app.html))

Documentation: <https://matthiaskoenig.github.io/glimepiride-model/>

Credibility of the model for its contexts of use: [https://matthiaskoenig.github.io/glimepiride-model/credibility.html](https://matthiaskoenig.github.io/glimepiride-model/credibility.html)

## Model

![glimepiride_body_body](models/glimepiride_body_body.svg)

![glimepiride_body](models/glimepiride_body.svg)

## Quick start

```bash
git clone https://github.com/matthiaskoenig/glimepiride-model.git && cd glimepiride-model
uv sync
uv run python -m sbmlsim.run simulate specs/simulate.json --out results/simulate
```

All analyses of the release in one workflow of [simrun](https://github.com/matthiaskoenig/simrun) on this machine (Linux), see [Running the model](https://matthiaskoenig.github.io/glimepiride-model/running.html#simrun):

```bash
uv run --group simrun simrun submit specs/analysis.yaml --source model=. --local
```

## How to cite

> Elias, M. & König, M. (2026). *Physiologically based pharmacokinetic (PBPK) model of glimepiride*. Zenodo. https://doi.org/10.5281/zenodo.14628700

## License

* Source Code: [MIT](https://opensource.org/license/MIT)
* Documentation: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)
* Models: [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)

&copy; 2024-2026 Michelle Elias and Matthias König
