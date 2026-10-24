"""Parameter fit problems for glimepiride.

The data of a fit is selected from the fit mappings of the studies in three
steps, see `sbmlsim.fit.helpers`: the filters on the metadata of the mappings
select the training data of the fit and exclude the rest, the outliers are
named once for all mappings and are the training data which is not usable, and
the validation data is the part of the data a fit is evaluated on but not
fitted to. The metadata of a mapping describes its curve, what a fit does with
the curve is decided here.

The training data are the single oral and intravenous doses of glimepiride
(and of its metabolite M1) in healthy subjects and in patients with type 2
diabetes or hypertension without an interacting drug, of every CYP2C9
genotype (the model describes the genotypes with the activity of CYP2C9). The
model has no food effect, the fasting of a study does not select it.

The validation data has four parts, each a different question: the
interactions (`INTERACTION_VALIDATION`, the arms with a coadministered drug,
which the model simulates without an interaction), the doses
(`DOSE_VALIDATION`, the repeated doses of a steady state, which the single
doses of the training predict), the populations (`POPULATION_VALIDATION`,
impaired renal function and obesity, which the model describes by its renal
function and body weight) and the limitations (`LIMITATION_VALIDATION`, data
of a population, a formulation or a process the model does not describe). The
summaries of data which is fitted one by one are excluded
(`AGGREGATE_MAPPINGS`). A mapping is weighted by the number of subjects of its
data up to `MAX_WEIGHT`.
"""

from pkpdsim.fit import mapping_metadata
from pkpdsim.metadata import Coadministration, Dosing, Health, Route
from sbmlsim.console import console
from sbmlsim.experiment import SimulationExperiment
from sbmlsim.fit import FitMapping, FitMappingCollection, MappingKind
from sbmlsim.fit.helpers import FitMappings, MappingFilter

from pkdb_models.models.glimepiride import DATA_PATHS, GLIMEPIRIDE_PATH
from pkdb_models.models.glimepiride.experiments.studies import (
    FDA1995,
    Ahmed2016,
    Badian1994,
    Badian1996,
    Choi2014,
    Helmy2013,
    Kasichayanula2011c,
    Kim2017,
    Lee2012,
    Lehr1990,
    Liu2010,
    Malerczyk1994,
    Matsuki2007,
    Niemi2002,
    Ratheiser1993,
    Rosenkranz1996a,
    Shukla2004,
    Suzuki2006,
    Wang2005,
    Yoo2011,
)

#: the keys of fit mappings by study: the keys of the mappings are SIds of their
#: experiment, which two studies can share, so a named mapping is named with
#: its study
type NamedMappings = dict[str, set[str]]

EXPERIMENT_CLASSES: list[type[SimulationExperiment]] = [
    Ahmed2016,
    Badian1994,
    Badian1996,
    Choi2014,
    FDA1995,
    Helmy2013,
    Kasichayanula2011c,
    Kim2017,
    Lee2012,
    Lehr1990,
    Liu2010,
    Malerczyk1994,
    Matsuki2007,
    Niemi2002,
    Ratheiser1993,
    Rosenkranz1996a,
    Shukla2004,
    Suzuki2006,
    Wang2005,
    Yoo2011,
]

#: health of the training data
TRAINING_HEALTH: frozenset[Health] = frozenset(
    {Health.HEALTHY, Health.T2DM, Health.HYPERTENSION}
)

#: the largest weight of a mapping: a mapping is weighted by the number of
#: subjects of its data up to this number. Beyond a dozen subjects the
#: differences between the studies (population, assay, digitization) are larger
#: than the precision of a mean: with the counts Yoo2011 *1/*1 (n=163) carried
#: 20 % of the weight of the training data and pulled the clearance of all
#: studies to its exposure (AUC 536 ng*hr/ml per mg against 330-410 of
#: Badian1994, Malerczyk1994, Wang2005 and Shukla2004)
MAX_WEIGHT: float = 12.0

#: mappings which are not fitted, the data is not usable
OUTLIER_MAPPINGS: NamedMappings = {
    # M2 in serum "below or close to the detection limit": the means of the
    # values above the limit, a flat tail of 5-6 ng/ml
    "Badian1994": {"fm_badian1994_po_m2", "fm_badian1994_iv_m2"},
}

#: the validation of the interactions: the arms with a coadministered drug,
#: which the model simulates without an interaction (no factor of the drug).
#: `filter_coadministration` lets the validation data through, every other
#: arm with a coadministered drug stays out of the selection altogether
INTERACTION_VALIDATION: NamedMappings = {
    # gemigliptin, a substrate of CYP3A4 without an effect on CYP2C9 (GMR
    # Cmax 1.03, AUC 0.995)
    "Choi2014": {"fm_choi2014_po_gli4_gem50_gli", "fm_choi2014_po_gli4_gem50_m1"},
    # rosuvastatin, no inhibition of CYP2C9 (GMR AUC 1.03), 7 days of 4 mg
    # glimepiride once daily
    "Kim2017": {"fm_kim2017_po_GLI4_ROS20_gli"},
}

#: the validation of the doses: the repeated doses of the studies of a steady
#: state, which the single doses of the training predict
DOSE_VALIDATION: NamedMappings = {
    # 4 mg once daily for 7 days
    "Kim2017": {"fm_kim2017_po_GLI4_gli"},
    # 2 mg once daily and 1 mg twice daily for 4 weeks, type 2 diabetes
    "Matsuki2007": {"fm_matsuki2007_po_GLI2_gli", "fm_matsuki2007_po_GLI1_gli"},
}

#: the validation of the populations: impaired renal function and obesity,
#: which the model describes by the renal function and the body weight
POPULATION_VALIDATION: NamedMappings = {
    # impaired renal function by the measured creatinine clearance
    "Rosenkranz1996a": {
        "fm_rosenkranz1996a_po_GLI3_m1_m2_urine_single_group1",
        "fm_rosenkranz1996a_po_GLI3_m1_m2_urine_single_group2",
        "fm_rosenkranz1996a_po_GLI3_m1_m2_urine_single_group3",
        "fm_rosenkranz1996a_po_GLI3_m1_S1",
        "fm_rosenkranz1996a_po_GLI3_m2_S1",
        "fm_rosenkranz1996a_po_GLI3_gli_S2",
        "fm_rosenkranz1996a_po_GLI3_m1_S2",
        "fm_rosenkranz1996a_po_GLI3_m2_S2",
    },
    # obese patients with type 2 diabetes, the body weight
    "Shukla2004": {
        "fm_shukla2004_gli_obese",
        "fm_shukla2004_m1_obese",
        "fm_shukla2004_m2_obese",
        "fm_shukla2004_m1_urine_obese",
        "fm_shukla2004_m2_urine_obese",
    },
}

#: the validation of the limitations of the model: valid data of a population,
#: a formulation or a process the model does not describe, which would distort
#: the fitted parameters of the processes it does describe
LIMITATION_VALIDATION: NamedMappings = {
    # glucose drink with the dose and for 4 hr (240 g glucose): a delayed
    # gastric emptying with a second peak, which the model does not have; the
    # dapagliflozin arm is an interaction arm as well (AUC ratio 1.13)
    "Kasichayanula2011c": {
        "fm_kasichayanula2011c_po_GLI4",
        "fm_kasichayanula2011c_po_DAP20__GLI4",
    },
    # 240 g glucose over 4 hr, the same delayed gastric emptying
    "Liu2010": {
        "fm_liu2010_po_GLI2ref_gli",
        "fm_liu2010_po_GLI2ref_m1",
        "fm_liu2010_po_GLI2test_gli",
        "fm_liu2010_po_GLI2test_m1",
    },
    # glimepiride in severe renal impairment: the doubled CL/F, which the
    # authors attribute to a lower protein binding, is not in the model
    "Rosenkranz1996a": {"fm_rosenkranz1996a_po_GLI3_gli_S1"},
}

#: the summaries of data which the fits use one by one, excluded from every
#: fit: a sum or a mean of the same subjects would count them twice
AGGREGATE_MAPPINGS: NamedMappings = {
    # serum M1 + M2, the sum of M1 and M2
    "Badian1994": {"fm_badian1994_po_m1_m2", "fm_badian1994_iv_m1_m2"},
    # urine M1 + M2, the sum of urine M1 and M2
    "Badian1996": {"fm_badian1996_iv_m1_urine_m1_m2"},
    # Fig1 and Fig2 are the trial of Badian1994 again; feces M1 + M2 is the sum
    # of feces M1 and M2
    "FDA1995": {
        "fm_fda1995_po_gli",
        "fm_fda1995_iv_gli",
        "fm_fda1995_po_m1",
        "fm_fda1995_iv_m1",
        "fm_fda1995_po_m2",
        "fm_fda1995_iv_m2",
        "fm_fda1995_po_m1_m2",
        "fm_fda1995_iv_m1_m2",
        "fm_fda1995_po_urine_m1_m2",
        "fm_fda1995_iv_urine_m1_m2",
        "fm_fda1995_capsule_feces_m1_m2",
    },
    # the sum of the M1 and M2 points
    "Lehr1990": {"fm_lehr1990_po_GLI3_m1_m2"},
    # the 48 hr urine of Fig2 again
    "Malerczyk1994": {
        "fm_malerczyk1994_po_GLI1_mean_m1_m2",
        "fm_malerczyk1994_po_GLI2_mean_m1_m2",
        "fm_malerczyk1994_po_GLI4_mean_m1_m2",
        "fm_malerczyk1994_po_GLI8_mean_m1_m2",
    },
    # M1 + M2, the sum of M1 and M2 in serum and urine
    "Shukla2004": {
        "fm_shukla2004_m1_m2_normal",
        "fm_shukla2004_m1_m2_obese",
        "fm_shukla2004_m1_m2_urine_normal",
        "fm_shukla2004_m1_m2_urine_obese",
    },
}

#: the validation data
VALIDATION_MAPPINGS: NamedMappings = {
    study: set().union(
        *(
            mappings.get(study, set())
            for mappings in [
                INTERACTION_VALIDATION,
                DOSE_VALIDATION,
                POPULATION_VALIDATION,
                LIMITATION_VALIDATION,
            ]
        )
    )
    for study in INTERACTION_VALIDATION
    | DOSE_VALIDATION
    | POPULATION_VALIDATION
    | LIMITATION_VALIDATION
}


def study(fit_mapping: FitMapping) -> str:
    """Get the study of a fit mapping, the id of its experiment."""
    return fit_mapping.reference.experiment.sid


def named(
    mappings: NamedMappings, fit_mapping_key: str, fit_mapping: FitMapping
) -> bool:
    """Check whether a fit mapping is one of the named mappings of its study."""
    return fit_mapping_key in mappings.get(study(fit_mapping), set())


def check_named(mappings: NamedMappings, fit_mappings: FitMappings) -> None:
    """Check that the named mappings are fit mappings of their studies.

    Raises:
        ValueError: for a study which is no experiment, or a key which is no fit
            mapping of its study.
    """
    for sid, keys in mappings.items():
        experiment = fit_mappings.experiments.get(sid)
        if experiment is None:
            raise ValueError(f"'{sid}' is no experiment of the fits.")
        if unknown := sorted(keys - set(experiment._fit_mappings)):
            raise ValueError(f"'{unknown}' are no fit mappings of '{sid}'.")


def filter_aggregates(fit_mapping_key: str, fit_mapping: FitMapping) -> bool:
    """No summaries of data which is fitted one by one, see `AGGREGATE_MAPPINGS`."""
    return not named(AGGREGATE_MAPPINGS, fit_mapping_key, fit_mapping)


def filter_coadministration(fit_mapping_key: str, fit_mapping: FitMapping) -> bool:
    """No coadministered drug, besides the validation data."""
    if named(VALIDATION_MAPPINGS, fit_mapping_key, fit_mapping):
        return True
    return mapping_metadata(fit_mapping).coadministration == Coadministration.NONE


def filter_training(fit_mapping_key: str, fit_mapping: FitMapping) -> bool:
    """The training data, besides the validation data.

    Single oral or intravenous doses in healthy subjects and in patients with
    type 2 diabetes or hypertension; the named validation data passes, every
    other mapping stays out of the selection.
    """
    if named(VALIDATION_MAPPINGS, fit_mapping_key, fit_mapping):
        return True
    metadata = mapping_metadata(fit_mapping)
    return (
        metadata.route in {Route.PO, Route.IV}
        and metadata.dosing != Dosing.MULTIPLE
        and metadata.health in TRAINING_HEALTH
    )


def mapping_collections(
    filters: MappingFilter | list[MappingFilter],
    validation: NamedMappings = VALIDATION_MAPPINGS,
) -> dict[str, list[FitMappingCollection]]:
    """Select the data of a fit from the fit mappings of the studies.

    The filters select the training data, the mappings which fail them are
    excluded, and so are the summaries of data which is fitted one by one
    (`AGGREGATE_MAPPINGS`) and the arms with a coadministered drug
    (`filter_coadministration`). The outliers are `OUTLIER_MAPPINGS`, the
    validation data is `VALIDATION_MAPPINGS`. Neither kind enters the cost;
    both are simulated and evaluated with the training data, so a report says
    how the fitted parameters describe data they were not fitted on.

    Args:
        filters: filters of the training data.
        validation: the keys of the validation data by study.

    Returns:
        The fit mapping collections of all kinds by experiment id.

    Raises:
        ValueError: if an outlier is a mapping of no study or of several.
    """
    fit_mappings = FitMappings(
        experiment_classes=EXPERIMENT_CLASSES,
        base_path=GLIMEPIRIDE_PATH,
        data_path=DATA_PATHS,
    )
    for mappings in [OUTLIER_MAPPINGS, AGGREGATE_MAPPINGS, validation]:
        check_named(mappings, fit_mappings)
    # sbmlsim selects the outliers by their keys alone, which must name one
    # mapping of all studies
    outliers = {key for keys in OUTLIER_MAPPINGS.values() for key in keys}
    for key in outliers:
        studies = [
            sid
            for sid, experiment in fit_mappings.experiments.items()
            if key in experiment._fit_mappings
        ]
        if len(studies) != 1:
            raise ValueError(f"The outlier '{key}' is a mapping of {studies}.")
    selection = fit_mappings.select(
        filters=[
            *(filters if isinstance(filters, list) else [filters]),
            filter_aggregates,
            filter_coadministration,
        ],
        outliers=outliers,
        validation=lambda key, fit_mapping: named(validation, key, fit_mapping),
        print_info=False,
    )
    # the counts per experiment and kind, not the single mappings
    selection.print(detail=False)
    # the weights of the mappings, the number of subjects up to `MAX_WEIGHT`
    for sid, collections in selection.collections.items():
        experiment = fit_mappings.experiments[sid]
        for collection in collections:
            weights = [
                min(experiment._fit_mappings[key].weight, MAX_WEIGHT)
                for key in collection.mappings
            ]
            collection.use_mapping_weights = False
            collection.weights = weights
    # the validation mappings by the question they answer
    selected = {
        (sid, key)
        for sid, kinds in selection.kinds.items()
        for key, kind in kinds.items()
        if kind is MappingKind.VALIDATION
    }

    def pairs(mappings: NamedMappings) -> set[tuple[str, str]]:
        return {(sid, key) for sid, keys in mappings.items() for key in keys}

    console.print(
        "validation: "
        + ", ".join(
            f"{len(selected & pairs(mappings))} {question}"
            for question, mappings in [
                ("interactions", INTERACTION_VALIDATION),
                ("doses", DOSE_VALIDATION),
                ("populations", POPULATION_VALIDATION),
                ("limitations", LIMITATION_VALIDATION),
            ]
        )
    )
    return selection.collections


def f_collections_pk() -> dict[str, list[FitMappingCollection]]:
    """Pharmacokinetic data of glimepiride, M1 and M2."""
    return mapping_collections([filter_training])


if __name__ == "__main__":
    console.rule(title=f_collections_pk.__name__, align="left", style="white")
    f_collections_pk()
