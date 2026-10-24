# Release notes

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

