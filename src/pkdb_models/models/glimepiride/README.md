# Glimepiride

Physiologically based pharmacokinetic (PBPK) model of the sulfonylurea glimepiride and its metabolites hydroxy-glimepiride (M1) and carboxy-glimepiride (M2): the oral absorption of glimepiride (dissolution, fraction absorbed, the unabsorbed rest in the feces) and its intravenous dosing (glimepiride and M1), the distribution into the tissues (M1 and M2 share the distribution of glimepiride), the hepatic metabolism of the unbound glimepiride (more than 99.5 % is bound) by CYP2C9 to M1 and the oxidation of M1 to M2, the biliary excretion of M1 and M2 into the feces and their renal excretion relative to the glomerular filtration rate. The model describes the effects of the dose (linear), of the CYP2C9 genotype (the activity of the alleles), of impaired renal function (the measured creatinine clearance over 101 ml/min), of cirrhosis and of the body weight.

The published version of the model is [glimepiride-model](https://github.com/matthiaskoenig/glimepiride-model) ([doi:10.5281/zenodo.14628700](https://doi.org/10.5281/zenodo.14628700)).

## Structure

- `__init__.py`: the paths of the model and its model object `MODEL` with its release metadata, its adopted fits and the CYP2C9 analyses, which the commands below run (pkpdsim).
- `models/`: the tissue models (`model_intestine.py`, `model_liver.py`, `model_kidney.py`) and the whole-body model (`model_body.py`). `models/factory.py` creates the SBML models, the flattened whole-body model which is simulated, the ODEs and the COMBINE archive in `models/output/`; the fitted values come from the adopted fits (`models/fits.py`, `models/output/fits/`).
- `experiments/`: the simulation experiments of the clinical studies (`studies/`), the dose, the CYP2C9 genotypes, the body weight and hepatic and renal impairment (`misc/`), the scans of the dose, the body weight, the creatinine clearance, cirrhosis and the renal function (`scans/`) and the CYP2C9 population analyses (`cyp2c9/`, `run_cyp2c9_analyses.py`). The fit mappings are described with the vocabulary of `pkpdsim.metadata`.
- `fitting/`: the fit problem of the pharmacokinetics (`PK`), its parameters and the selection of the training, validation, aggregate and outlier data.
- `sensitivity/`: the sensitivity analysis of the pharmacokinetics of glimepiride, M1 and M2 and of the urinary excretion.
- `glimepiride_pk.py`: the pharmacokinetic parameters of the scans, the non-compartmental analysis of `pkpdutils`.
- `tolerances.py`: the absolute tolerances of the integrator per state.
- `simulations.py`: the simulation experiments and their groups, `MODEL` runs them.
- `data/`: the data of the studies, a subset of the PK-DB studies (`data/collect_data.py`).
- `TODO.md`: the open issues of the model.

## Commands

```bash
# models, simulations
run_simulation pkdb_models.models.glimepiride --action factory
run_simulation pkdb_models.models.glimepiride --action list_experiments
run_simulation pkdb_models.models.glimepiride --action simulate --experiments all
run_simulation pkdb_models.models.glimepiride --action simulate --experiments all --uncertainty

# the CYP2C9 analyses
run_simulation pkdb_models.models.glimepiride --action list_cyp2c9
run_simulation pkdb_models.models.glimepiride --action analyze_cyp2c9
python -m pkdb_models.models.glimepiride.experiments.cyp2c9.scan_cyp2c9 pkdb_models/models/glimepiride/experiments/cyp2c9

# fits, adoption of a fit, reports of stored parameters, identifiability
run_fit pkdb_models.models.glimepiride --subset=PK --runs=3 --cores=3 --method=DE
run_fit pkdb_models.models.glimepiride --adopt PK_<fit id>
run_report pkdb_models.models.glimepiride --subset=PK results/fit/PK_<fit id>/parameters.json
run_identifiability pkdb_models.models.glimepiride --subset=PK results/fit/PK_<fit id>/parameters.json

# sensitivity analysis (local by default)
python -m pkdb_models.models.glimepiride.sensitivity.sensitivity_analysis
```

The results are written into `results/` of the model. The tables of the CYP2C9 population scan in `experiments/cyp2c9/` are created again with the scan whenever the model changes.

## Adopted fits and uncertainty

The values of the fitted parameters come from the adopted fit of the model,
not from numbers in the code: `PK_20261018_052121__96f1e` (the
pharmacokinetics of glimepiride, M1 and M2).
`run_fit pkdb_models.models.glimepiride --adopt <fit id>` copies the record of
a finished fit (its parameters, problem, profile likelihood and Fisher
information) into `models/output/fits/<fit id>/`, which is tracked; the ids of
the adopted fits are listed in `fits` of the model object (`__init__.py`). The
factory takes the fitted values and their uncertainty from the records
(`models/fits.py`) and writes the uncertainty into the SBML
(`distrib:uncertainty`). `run_simulation ... --uncertainty` runs the
experiments over draws of these distributions and draws the simulations as the
median with a band of quantiles into `results/simulation_uncertainty`. A refit
is: fit, adopt, replace the id in `fits`, rebuild the model. See the
documentation of the repository on fitting (`docs/fitting.md`).
