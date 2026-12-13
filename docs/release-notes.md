# Release notes

## Release notes for glimepiride-model 0.8.0

Made from pkdb_models 2e80016d6b with pkpdsim 0.67.0.

App: <https://matthiaskoenig.github.io/glimepiride-model/glimepiride_app.html>

This release rebuilds the model on the PBPK library of pkpdsim and refits it. 0.7.0 was the hand-written model of the publication; 0.8.0 is the same drug with the physiology, the organs and the impairments of the library, fitted again to the data of 20 studies, which are now collected from pkdb_data.

**The PBPK library of pkpdsim.** The model is built with `pkpdsim.pbpk` (`models/definition.py`): the physiology of the reference man and of the reference woman, a build each, with the organs scaled by the fat-free mass; the segmented intestine with the dissolution of the tablet; glimepiride in the tissues in its full form (permeability limited); CYP2C9 metabolizing the unbound glimepiride with the in vitro Km, so the pharmacokinetics are linear in the dose; M1 and M2 excreted from the liver into the bile and filtered by the kidneys. Niemi2002, Rosenkranz1996a and case 1 of Suzuki2006 run on the female build. The model figure is the body of the library (`glimepiride_body.svg`).

**The renal clearance scales with the body.** In 0.7.0 the GFR was `f_renal * GFR_base` with a fixed `GFR_base` of 101 ml/min, so a small child cleared M1 and M2 like an adult. The GFR is now `f_renal_function * GFR_base`, and `GFR_base`, the healthy GFR of the individual, scales with the body surface area (the same GFR per 1.73 m2, 125 ml/min for the reference man) and with the factor of the age `fage_GFR` of the library (the maturation of the children and the decline of the adults; 1 for the reference adults). A measured creatinine clearance, as in Rosenkranz1996a, is taken relative to the healthy GFR of the individual of the study. The renal clearance of M1 and M2 is `fu*GFR` with the fitted renal factors `fu_ref_gli_m1` and `fu_ref_gli_m2`.

**Chronic kidney disease and cirrhosis.** Chronic kidney disease lowers the binding of glimepiride to albumin with the albumin profile of the library (fraction unbound up to x1.65 in end stage disease), which raises the apparent clearance of glimepiride in renal impairment; the renal factors of M1 and M2 are not changed by it. The Child-Pugh severity of cirrhosis (`CP_severity`) is the one of the library.

**The data from pkdb_data.** The 20 studies read the tables collected from pkdb_data with the corrections of the review (`data/collect_data.py`); the experiments encode the protocols of the publications, the molecular weights of what was measured, serum and plasma, and the health, fasting and dosing of the groups.

**The adopted fit `PK_20261031_024416__3c43d`.** The 10 parameters are fitted with differential evolution on the female build and the CKD profile, all of them identifiable. The fit selection names the validation data by question (interactions, doses, populations, limitations), the aggregates and the outliers. The scans and the sensitivity analysis run with the draws of the fitted parameters, and the tables of the CYP2C9 population scan are those of the fitted model.

**Contexts of use.** The model declares six contexts of use (description of the data, doses, renal impairment, obesity, interactions, CYP2C9 genotypes) with the evidence of their credibility, shown on the page Credibility of the site. The assessment of this release supports none of them yet: the first five are not supported by their calibration and validation data, and the CYP2C9 genotypes have no evaluable points (insufficient evidence). The verification of all six passes.

**The app and the figures.** The release carries the web app of the model, its body figure with the uncertainty of the fit, and the figures of the simulations and of the fit as interactive SVGs; the models are simulated with the engine core of sbmlsim.

**Known limitations.** The terminal phase of glimepiride follows the late samples of five studies (half-lives of 9-28 hr after 12 hr), so the effective half-life of once daily dosing is about 19 hr against 5-8 hr of the label, and the volume of distribution is above the label; M1 is two to three times below several studies; M2 accumulates less than measured in severe renal impairment. The model TODO lists them with the decisions they need.

The changes since 0.7.0.

### Core libraries

pkpdsim 0.11.0 → 0.67.0 (latest 5 of 401):

- **The engine is only permissive code.**
- The default app of a model, written by sbmlsim 0.78.0, embeds sbmlsim-web 0.15.0 and ends in the footer of the lab.
- **The form fields of the lobes explorer have an id and a name** (#401).
- **The body of the cardiovascular dashboard starts below its heading** (#401).
- The libsbml document stays bound while its model is read (`accumulating_states` and the tests of the proteins), which crashed a worker of the tests on windows (#400).

sbmlsim 0.13.0 → 0.79.2 (latest 5 of 740):

- The fit report names its paths relative to itself (#978).
- Hidden tooltips take no room (#978).
- The start of a fit is named, not located (#976).
- The provenance of a fit names the remote of its repository (#974).
- The JSON of an experiment names its paths relative to itself (#974).

sbmlutils 0.17.0 → 0.23.0 (latest 5 of 61):

- **sbmlsim-core 0.82.0 or newer is required**, formerly 0.74.0.
- `jinja2` and `xmltodict` are no longer dependencies (#558).
- **Removed:** `Model.get_json` and the deprecated name `sbmlutils.factory.xmltodict` (#558).
- The citation information carries the release 0.22.0 (#559), and a test of the downloads closes the connections of its responses, so the tests pass with warnings treated as errors.
- Nothing changes in the written SBML or in what is read back.

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `numpy` | 2.5.3 | 2.5.5 |
| `pandas` | 3.0.6 | 3.1.2 |
| `petab` | 0.9.0 | 0.11.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkpdsim` | 0.11.0 | 0.67.0 |
| `pkpdutils` | 1.3.0 | 2.0.2 |
| `pymetadata` | 0.8.1 | 0.10.0 |
| `python-libsbml` | 5.21.2 | 5.22.0 |
| `sbmlsim` | 0.13.0 | 0.79.2 |
| `sbmlsim-core` | - | 0.87.0 |
| `sbmlutils` | 0.17.0 | 0.23.0 |
| `typst` | 0.15.0 | 0.15.2 |
| `xarray` | 2026.9.0 | 2026.12.0 |

61 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `antimony` | 3.1.3 | 3.3.0 |
| `anyio` | - | 4.16.0 |
| `backoff` | 2.2.1 | - |
| `certifi` | 2026.10.19 | - |
| `chardet` | 7.6.0 | - |
| `charset-normalizer` | 3.5.2 | - |
| `click` | 8.5.0 | 8.5.1 |
| `cloudpickle` | 3.1.2 | 3.1.3 |
| `colorbrewer` | 0.3 | - |
| `colour` | 0.1.5 | - |
| `cycler` | 0.12.1 | - |
| `decorator` | 5.3.1 | - |
| `deepmerge` | 3.0.1 | - |
| `dill` | 0.4.1 | - |
| `fastexcel` | - | 0.21.0 |
| `fonttools` | 4.66.1 | - |
| `h11` | - | 0.16.0 |
| `h5netcdf` | 1.8.1 | 1.8.3 |
| `hdf5plugin` | - | 7.1.0 |
| `httpcore2` | - | 2.18.1 |
| `httpx2` | - | 2.18.1 |
| `httpx2-jsfetch` | - | 1.0 |
| `igraph` | 1.0.0 | - |
| `kiwisolver` | 1.5.1 | - |
| `libroadrunner` | 2.11.0 | - |
| `markdown` | 3.11 | 3.11.3 |
| `markdown-it-py` | 4.2.0 | 4.3.0 |
| `matplotlib` | 3.11.2 | - |
| `multiprocess` | 0.70.19 | - |
| `narwhals` | 2.26.0 | 2.29.0 |
| `networkx` | 3.7 | - |
| `numpy` | 2.5.3 | 2.5.5 |
| `packaging` | 26.3 | 26.4 |
| `pandas` | 3.0.6 | 3.1.2 |
| `petab` | 0.9.0 | 0.11.0 |
| `pillow` | 12.3.0 | 13.0.0 |
| `pint` | 0.26.1 | 0.26.2 |
| `pkdb` | - | 0.12.20 |
| `pkpdsim` | 0.11.0 | 0.67.0 |
| `pkpdutils` | 1.3.0 | 2.0.2 |
| `pkpdutils-core` | - | 0.8.0 |
| `platformdirs` | 4.12.4 | 4.14.8 |
| `polars` | - | 1.44.2 |
| `polars-runtime-32` | - | 1.44.2 |
| `py4cytoscape` | 1.13.0 | - |
| `pydantic` | 2.14.1 | 2.14.4 |
| `pydantic-core` | 2.50.1 | 2.50.5 |
| `pymdown-extensions` | 12.1 | 13.1.2 |
| `pymetadata` | 0.8.1 | 0.10.0 |
| `pymetadata-core` | - | 0.5.0 |
| `pyparsing` | 3.3.3 | - |
| `python-dateutil` | 2.9.0.post0 | 4.0.0 |
| `python-libsbml` | 5.21.2 | 5.22.0 |
| `pyyaml` | 6.0.3 | 6.0.4 |
| `requests` | 2.34.2 | - |
| `salib` | 1.6.0 | - |
| `sbmlmath` | 0.4.1 | 0.6.0 |
| `sbmlode` | 0.3.0 | - |
| `sbmlsim` | 0.13.0 | 0.79.2 |
| `sbmlsim-core` | - | 0.87.0 |
| `sbmlutils` | 0.17.0 | 0.23.0 |
| `seaborn` | 0.13.2 | - |
| `simrun` | - | 0.7.0 |
| `six` | 1.17.0 | - |
| `texttable` | 1.7.0 | - |
| `threadpoolctl` | 3.7.0 | 3.8.0 |
| `truststore` | - | 0.10.5 |
| `typing-inspection` | 0.4.4 | 0.4.5 |
| `typst` | 0.15.0 | 0.15.2 |
| `tzdata` | 2026.5 | 2026.6 |
| `urllib3` | 2.8.0 | - |
| `xarray` | 2026.9.0 | 2026.12.0 |
| `xmltodict` | 1.0.4 | - |
| `zensical` | 0.0.70 | 0.1.3 |
| `zensical-ui` | - | 0.0.43 |

</details>

### Data

- Changed: `dapagliflozin/Kasichayanula2011c`, `glimepiride/Ahmed2016`, `glimepiride/Badian1994`, `glimepiride/Badian1996`, `glimepiride/Cho2011`, `glimepiride/Choi2014`, `glimepiride/FDA1995`, `glimepiride/Helmy2013`, `glimepiride/Kim2017`, `glimepiride/Lee2012`, `glimepiride/Lehr1990`, `glimepiride/Liu2010`, `glimepiride/Malerczyk1994`, `glimepiride/Matsuki2007`, `glimepiride/Niemi2002`, `glimepiride/Ratheiser1993`, `glimepiride/Rosenkranz1996a`, `glimepiride/Shukla2004`, `glimepiride/Suzuki2006`, `glimepiride/Wang2005`, `glimepiride/Yoo2011`

### Analysis

#### Models

- `glimepiride_body.xml`: added 14 species, 2 reactions, 308 parameters; removed 39 species, 51 reactions, 43 parameters; changed values `BW` 75 → 73, `BW_ref` 75 → 73, `HEIGHT` 170 → 176, `Kp_gli` 0.666515 → 0.587707, `ftissue_gli` 0.0444515 → 6.00566
- `glimepiride_body_female.xml`: new, 18 species, 2 reactions, 332 parameters
- `glimepiride_body_female_flat.xml`: new, 165 species, 255 reactions, 571 parameters
- `glimepiride_body_flat.xml`: added 161 species, 251 reactions, 542 parameters; removed 44 species, 61 reactions, 60 parameters; changed values `BW` 75 → 73, `BW_ref` 75 → 73, `HEIGHT` 170 → 176, `Kp_gli` 0.666515 → 0.587707, `LI__GLI2M1_Vmax` 0.0072143 → 0.00420173, `LI__M12M2_k` 0.0209464 → 0.0244949, `LI__M1BIL_k` 0.00495759 → 0.00562568, `LI__M2BIL_k` 0.0157487 → 0.0313356, `ftissue_gli` 0.0444515 → 6.00566
- `glimepiride_intestine.xml`: removed
- `glimepiride_kidney.xml`: removed
- `glimepiride_liver.xml`: removed

#### Experiments

- Changed data, figures: `Ahmed2016`, `Badian1994`, `BodyweightExperiment`, `Choi2014`, `DoseDependencyExperiment`, `FDA1995`, `GeneticVariantExperiment`, `Helmy2013`, `Kim2017`, `Lee2012`, `Lehr1990`, `Malerczyk1994`, `Ratheiser1993`, `Shukla2004`, `Wang2005`, `Yoo2011`
- Changed simulations, data: `GlimepirideBodyweightScan`, `GlimepirideCirrhosisScan`, `GlimepirideCrClScan`, `GlimepirideDoseScan`, `GlimepirideParameterScan`
- Changed simulations, data, figures: `Badian1996`, `HepaticRenalImpairmentExperiment`, `Kasichayanula2011c`, `Liu2010`, `Matsuki2007`, `Niemi2002`, `Rosenkranz1996a`
- Changed simulations, tasks, data, figures: `Suzuki2006`

#### Fits

- `PK`: `PK_20261018_052121__96f1e` → `PK_20261031_024416__3c43d`, moved `GU__GLIABS_k` 0.0112791 → none, `KI__M1EX_f` 0.595986 → none, `KI__M2EX_f` 0.400311 → none, `Kp_gli` 0.666515 → 0.587707, `LI__GLI2M1_Vmax` 0.0072143 → 0.00420173, `LI__M12M2_k` 0.0209464 → 0.0244949, `LI__M1BIL_k` 0.00495759 → 0.00562568, `LI__M1EX_k` 0.0538898 → none, `LI__M2BIL_k` 0.0157487 → 0.0313356, `LI__kps_gli_m1` none → 0.0582838, `ftissue_gli` 0.0444515 → 6.00566, `fu_ref_gli_m1` none → 0.4141, `fu_ref_gli_m2` none → 0.319367, `ka_gli` none → 1.28073

## Release notes for glimepiride-model 0.7.0

Made from pkdb_models 3a0b49144b with pkpdsim 0.11.0.

The changes since 0.6.3.

### Core libraries

pkpdsim 0.11.0: not used by the previous release.

sbmlsim 0.2.2 → 0.13.0 (latest 5 of 428):

- **The experiments of a run run in a pool of worker processes** ([#387](https://github.com/matthiaskoenig/sbmlsim/pull/387)).
- **A figure of the serializer is saved without a second drawing** ([#388](https://github.com/matthiaskoenig/sbmlsim/pull/388)).
- **Formulas are parsed without importing the package petab** ([#389](https://github.com/matthiaskoenig/sbmlsim/pull/389)).
- **The points of a PK observable are analysed in padded groups** ([#390](https://github.com/matthiaskoenig/sbmlsim/pull/390)).
- **The derived units of a model are matched without `areIdentical` of libsbml** ([#383](https://github.com/matthiaskoenig/sbmlsim/pull/383)).

sbmlutils 0.9.1 → 0.17.0 (latest 5 of 275):

- `certifi>=2026.10.19` is a dependency: sbmlutils reaches the network through requests, which verifies with the CA bundle of certifi, and certifi 2026.10.19 removes the distrusted emSign root (GHSA-6q48-6c7w-9gw2) (#510)
- continuous integration, the documentation and the release are built with uv 0.13.4, whose bundled CA store removes the emSign root (GHSA-hq85-5cpj-mr62) (#510)
- model creation returns immutable, grouped construction diagnostics separately from the final validation; the opt-in `strict=True` rejects reported input losses, failed checked libSBML operations and undeclared targets of rules and initial assignments before writing, preserving an existing output file; the default continues to create missing target parameters; `ConstructionError` exposes the findings, annotation resources retained verbatim are informational (#509)
- the SBML parser reports grouped known round-trip losses through `Model.preservation_diagnostics`; factory results carry them independently from the construction and validation findings, also after merging models; the opt-in `strict_preservation=True` of parsing or model creation raises `PreservationError`, and a strict write rejects known source losses before touching its destination; default parsing and writing remain permissive (#509)
- `FactoryResult.validation` exposes the validation result of the final file, after annotations; `create_model(raise_on_error=True)` raises on validation errors while leaving the file available for diagnosis (#509)

### Libraries

| Package | Previous | New |
| --- | --- | --- |
| `libroadrunner` | 2.8.0 | 2.11.0 |
| `matplotlib` | 3.10.6 | 3.11.2 |
| `numpy` | 2.3.3 | 2.5.3 |
| `pandas` | 2.3.2 | 3.0.6 |
| `petab` | 0.5.0 | 0.9.0 |
| `pillow` | 11.3.0 | 12.3.0 |
| `pint` | 0.25 | 0.26.1 |
| `pkpdsim` | - | 0.11.0 |
| `pkpdutils` | - | 1.3.0 |
| `pymetadata` | 0.5.3 | 0.8.1 |
| `python-libsbml` | 5.20.5 | 5.21.2 |
| `rich` | 14.1.0 | 15.0.0 |
| `sbmlode` | - | 0.3.0 |
| `sbmlsim` | 0.2.2 | 0.13.0 |
| `sbmlutils` | 0.9.1 | 0.17.0 |
| `scikit-learn` | 1.7.2 | 1.9.1 |
| `scipy` | 1.16.2 | 1.18.1 |
| `typst` | - | 0.15.0 |
| `xarray` | 2025.9.0 | 2026.9.0 |

116 other packages changed.

<details>
<summary>All changed packages</summary>

| Package | Previous | New |
| --- | --- | --- |
| `altair` | 5.5.0 | - |
| `annotated-types` | 0.7.0 | 0.8.0 |
| `antimony` | 3.0.0 | 3.1.3 |
| `anyio` | 4.10.0 | - |
| `asttokens` | 3.0.0 | - |
| `attrs` | 25.3.0 | 26.1.0 |
| `blosc2` | 3.8.0 | - |
| `bottleneck` | 1.6.0 | - |
| `cachetools` | 5.5.2 | - |
| `certifi` | 2025.8.3 | 2026.10.19 |
| `chardet` | 5.2.0 | 7.6.0 |
| `charset-normalizer` | 3.4.3 | 3.5.2 |
| `click` | 8.2.1 | 8.5.0 |
| `cloudpickle` | - | 3.1.2 |
| `coloredlogs` | 15.0.1 | - |
| `contourpy` | 1.3.3 | 1.4.0 |
| `decorator` | 5.2.1 | 5.3.1 |
| `deepmerge` | - | 3.0.1 |
| `depinfo` | 2.2.0 | - |
| `dill` | - | 0.4.1 |
| `elementpath` | 5.0.4 | - |
| `executing` | 2.2.1 | - |
| `fastapi` | 0.116.2 | - |
| `fastobo` | 0.13.0 | - |
| `fonttools` | 4.59.2 | 4.66.1 |
| `google-auth` | 2.40.3 | - |
| `google-auth-oauthlib` | 1.2.2 | - |
| `gspread` | 5.12.4 | - |
| `gspread-pandas` | 3.3.0 | - |
| `h11` | 0.16.0 | - |
| `h5netcdf` | - | 1.8.1 |
| `h5py` | - | 3.16.0 |
| `humanfriendly` | 10.0 | - |
| `idna` | 3.10 | 3.20 |
| `igraph` | 0.11.9 | 1.0.0 |
| `ipython` | 9.5.0 | - |
| `ipython-pygments-lexers` | 1.1.1 | - |
| `isodate` | 0.7.2 | - |
| `jedi` | 0.19.2 | - |
| `joblib` | 1.5.2 | 1.6.0 |
| `jsonschema` | 4.25.1 | 4.26.0 |
| `kiwisolver` | 1.4.9 | 1.5.1 |
| `latex2mathml` | - | 3.81.1 |
| `libroadrunner` | 2.8.0 | 2.11.0 |
| `lxml` | 6.0.1 | 6.1.3 |
| `markdown` | - | 3.11 |
| `markdown-it-py` | 4.0.0 | 4.2.0 |
| `markupsafe` | 3.0.2 | 3.0.4 |
| `matplotlib` | 3.10.6 | 3.11.2 |
| `matplotlib-inline` | 0.1.7 | - |
| `msgpack` | 1.1.1 | - |
| `multiprocess` | - | 0.70.19 |
| `narwhals` | 2.5.0 | 2.26.0 |
| `ndindex` | 1.10.0 | - |
| `networkx` | 3.5 | 3.7 |
| `numexpr` | 2.12.1 | - |
| `numpy` | 2.3.3 | 2.5.3 |
| `oauthlib` | 3.3.1 | - |
| `packaging` | 25.0 | 26.3 |
| `pandas` | 2.3.2 | 3.0.6 |
| `parso` | 0.8.5 | - |
| `pathspec` | - | 1.1.1 |
| `patsy` | 1.0.1 | - |
| `petab` | 0.5.0 | 0.9.0 |
| `pexpect` | 4.9.0 | - |
| `pillow` | 11.3.0 | 12.3.0 |
| `pint` | 0.25 | 0.26.1 |
| `pkdb-analysis` | 0.2.2 | - |
| `pkpdsim` | - | 0.11.0 |
| `pkpdutils` | - | 1.3.0 |
| `platformdirs` | 4.4.0 | 4.12.4 |
| `plotly` | 6.3.0 | - |
| `prompt-toolkit` | 3.0.52 | - |
| `pronto` | 2.7.0 | - |
| `psutil` | 7.0.0 | - |
| `ptyprocess` | 0.7.0 | - |
| `pure-eval` | 0.2.3 | - |
| `py-cpuinfo` | 9.0.0 | - |
| `py4cytoscape` | 1.12.0 | 1.13.0 |
| `pyarrow` | 21.0.0 | - |
| `pyasn1` | 0.6.1 | - |
| `pyasn1-modules` | 0.4.2 | - |
| `pydantic` | 2.11.9 | 2.14.1 |
| `pydantic-core` | 2.33.2 | 2.50.1 |
| `pydoe` | 0.3.8 | - |
| `pygments` | 2.19.2 | 2.21.0 |
| `pymdown-extensions` | - | 12.1 |
| `pymetadata` | 0.5.3 | 0.8.1 |
| `pyparsing` | 3.2.4 | 3.3.3 |
| `pyreadline3` | 3.5.4 | - |
| `python-libnuml` | 1.1.7 | - |
| `python-libsbml` | 5.20.5 | 5.21.2 |
| `python-libsedml` | 2.0.33 | - |
| `python-multipart` | 0.0.20 | - |
| `pytz` | 2025.2 | - |
| `pyyaml` | 6.0.2 | 6.0.3 |
| `referencing` | 0.36.2 | 0.37.0 |
| `requests` | 2.32.5 | 2.34.2 |
| `requests-file` | 2.1.0 | - |
| `requests-oauthlib` | 2.0.0 | - |
| `requests-toolbelt` | 1.0.0 | - |
| `rich` | 14.1.0 | 15.0.0 |
| `rpds-py` | 0.27.1 | 2026.9.1 |
| `rsa` | 4.9.1 | - |
| `salib` | - | 1.6.0 |
| `sbmlmath` | - | 0.4.1 |
| `sbmlode` | - | 0.3.0 |
| `sbmlsim` | 0.2.2 | 0.13.0 |
| `sbmlutils` | 0.9.1 | 0.17.0 |
| `scikit-learn` | 1.7.2 | 1.9.1 |
| `scipy` | 1.16.2 | 1.18.1 |
| `setproctitle` | 1.3.7 | - |
| `setuptools` | 80.9.0 | - |
| `sniffio` | 1.3.1 | - |
| `stack-data` | 0.6.3 | - |
| `starlette` | 0.48.0 | - |
| `statsmodels` | 0.14.5 | - |
| `tables` | 3.10.2 | - |
| `tabulate` | 0.9.0 | - |
| `threadpoolctl` | 3.6.0 | 3.7.0 |
| `tomli` | - | 2.5.0 |
| `traitlets` | 5.14.3 | - |
| `typing-extensions` | 4.15.0 | 4.16.0 |
| `typing-inspection` | 0.4.1 | 0.4.4 |
| `typst` | - | 0.15.0 |
| `tzdata` | 2025.2 | 2026.5 |
| `urllib3` | 2.5.0 | 2.8.0 |
| `uvicorn` | 0.35.0 | - |
| `wcwidth` | 0.2.13 | - |
| `xarray` | 2025.9.0 | 2026.9.0 |
| `xlsxwriter` | 3.2.9 | - |
| `xmlschema` | 4.1.0 | - |
| `xmltodict` | 1.0.1 | 1.0.4 |
| `zeep` | 4.3.2 | - |
| `zensical` | - | 0.0.70 |

</details>

### Data

- Changed: `dapagliflozin/Kasichayanula2011c`, `glimepiride/Ahmed2016`, `glimepiride/Badian1994`, `glimepiride/Badian1996`, `glimepiride/Cho2011`, `glimepiride/Choi2014`, `glimepiride/FDA1995`, `glimepiride/Kim2017`, `glimepiride/Lee2012`, `glimepiride/Lehr1990`, `glimepiride/Liu2010`, `glimepiride/Malerczyk1994`, `glimepiride/Matsuki2007`, `glimepiride/Niemi2002`, `glimepiride/Ratheiser1993`, `glimepiride/Rosenkranz1996a`, `glimepiride/Shukla2004`, `glimepiride/Suzuki2006`, `glimepiride/Wang2005`, `glimepiride/Yoo2011`

### Analysis

#### Models

- `glimepiride_body.xml`: added 2 species, 1 parameter; changed values `Kp_gli` 10.0206 → 0.666515, `ftissue_gli` 0.000708642 → 0.0444515
- `glimepiride_body_flat.xml`: added 2 species, 3 reactions, 10 parameters; removed 2 species, 2 reactions, 7 parameters; changed values `GU__GLIABS_k` 0.0159008 → 0.0112791, `GU__MEXC_k` 0.00017193 → 0.0007, `Kp_gli` 10.0206 → 0.666515, `LI__GLI2M1_Vmax` 5.36204e-05 → 0.0072143, `LI__M12M2_k` 0.014852 → 0.0209464, `LI__M1EX_k` 0.0777435 → 0.0538898, `LI__M2EX_k` 99.9982 → 1, `ftissue_gli` 0.000708642 → 0.0444515
- `glimepiride_intestine.xml`: added 1 species, 1 reaction, 2 parameters; removed 2 species, 2 reactions, 3 parameters; changed values `GLIABS_k` 0.0159008 → 0.0112791, `MEXC_k` 0.00017193 → 0.0007
- `glimepiride_kidney.xml`: added 4 parameters; removed 5 parameters
- `glimepiride_liver.xml`: added 2 species, 2 reactions, 3 parameters; changed values `GLI2M1_Vmax` 5.36204e-05 → 0.0072143, `M12M2_k` 0.014852 → 0.0209464, `M1EX_k` 0.0777435 → 0.0538898, `M2EX_k` 99.9982 → 1

#### Experiments

- Added: `Ahmed2016`, `Badian1994`, `Badian1996`, `BodyweightExperiment`, `Choi2014`, `DoseDependencyExperiment`, `FDA1995`, `GeneticVariantExperiment`, `GlimepirideBodyweightScan`, `GlimepirideCirrhosisScan`, `GlimepirideCrClScan`, `GlimepirideDoseScan`, `GlimepirideParameterScan`, `Helmy2013`, `HepaticRenalImpairmentExperiment`, `Kasichayanula2011c`, `Kim2017`, `Lee2012`, `Lehr1990`, `Liu2010`, `Malerczyk1994`, `Matsuki2007`, `Niemi2002`, `Ratheiser1993`, `Rosenkranz1996a`, `Shukla2004`, `Suzuki2006`, `Wang2005`, `Yoo2011`

#### Fits

- `PK`: `PK_20261018_052121__96f1e`, no fit record in the previous release

## Release notes for glimepiride-model v0.6.3

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- bugfixes for windows permissions (#1)
- FAIR assessment added
- uv update
- update to python 14
- updated github actions
- bugfix uv environment

Your glimepiride-model team

## Release notes for glimepiride-model v0.6.2

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- added analysis code
- added CI workflow
- added docker workflow

Your glimepiride-model team

## Release notes for glimepiride-model v0.6.1

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- updated parameter optimization

Your glimepiride-model team

## Release notes for glimepiride-model v0.6.0

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- genotype simulations
- bodyweight dependency
- fit results
- simulation results

Your glimepiride-model team

## Release notes for glimepiride-model v0.5.1

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- initial model release
- fixed dois

Your glimepiride-model team

## Release notes for glimepiride-model v0.5.0

We are pleased to release a new version of the glimepiride-model including the 
following changes:

- initial model release

Your glimepiride-model team

