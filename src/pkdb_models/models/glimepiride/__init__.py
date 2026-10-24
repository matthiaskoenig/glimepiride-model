"""Glimepiride: PBPK model of glimepiride and its metabolites M1 and M2.

The paths of the model and its model object `MODEL`, which the commands
`run_simulation`, `run_fit`, `run_report` and `run_identifiability` of pkpdsim
run by its package `pkdb_models.models.glimepiride`. The paths are those of the
model which is simulated, the data of the studies and the results of the
simulations, fits and CYP2C9 analyses; `run_simulation` also lists and runs the
CYP2C9 analyses (`run_cyp2c9_analyses`).
"""

from pathlib import Path

from pkpdsim.model import (
    CheckSettings,
    ExtraAction,
    FigureSettings,
    PKPDModel,
    SimulatorSettings,
)
from pkpdsim.release.settings import Author, ReleaseSettings

from pkdb_models.models.glimepiride.tolerances import ABSOLUTE_TOLERANCE

GLIMEPIRIDE_PATH = Path(__file__).parent

MODEL_BASE_PATH = GLIMEPIRIDE_PATH / "models" / "output" / "models"
MODEL_PATH = MODEL_BASE_PATH / "glimepiride_body_flat.xml"

DATA_PATH_BASE = GLIMEPIRIDE_PATH / "data"
DATA_PATH_GLIMEPIRIDE = DATA_PATH_BASE / "glimepiride"
DATA_PATH_DAPAGLIFLOZIN = DATA_PATH_BASE / "dapagliflozin"
DATA_PATHS = [
    DATA_PATH_GLIMEPIRIDE,
    DATA_PATH_DAPAGLIFLOZIN,
]

MODEL = PKPDModel(
    name="glimepiride",
    package=__name__,
    title="Glimepiride PBPK model",
    path=GLIMEPIRIDE_PATH,
    model_path=MODEL_PATH,
    data_paths=tuple(DATA_PATHS),
    archive_path=MODEL_BASE_PATH.parent / "glimepiride_model.omex",
    factory=".models.factory:create_glimepiride_models",
    experiments=".simulations:EXPERIMENTS",
    fit_definitions=".fitting.fitting:FIT_DEFINITIONS",
    # the adopted fits, whose values the factory takes (`models/fits.py`)
    fits=("PK_20261018_052121__96f1e",),
    simulator=SimulatorSettings(
        absolute_tolerance=ABSOLUTE_TOLERANCE, relative_tolerance=1e-10
    ),
    figures=FigureSettings(
        formats=("svg",),
        fig_dpi=300,
        legend_fontsize=10,
        axes_labelsize=16,
        xtick_labelsize=12,
        ytick_labelsize=12,
    ),
    extra_actions=(
        ExtraAction(
            name="list_cyp2c9",
            help="print the CYP2C9 analyses which can be run",
            function=".run_cyp2c9_analyses:list_cyp2c9",
        ),
        ExtraAction(
            name="analyze_cyp2c9",
            help="run the CYP2C9 analyses given by --analyses",
            function=".run_cyp2c9_analyses:analyze_cyp2c9",
            in_all=True,
        ),
    ),
    extra_arguments=".run_cyp2c9_analyses:add_arguments",
    fit_identifiability=True,
    checks=CheckSettings(
        not_registered={
            "GlimepirideCYP2C9Scan": (
                "population scan which `run_cyp2c9_scan` runs on its own, the CYP2C9 "
                "analysis `pk` reads its tables"
            )
        },
    ),
    # the release of the model repository
    release=ReleaseSettings(
        title="Physiologically based pharmacokinetic (PBPK) model of glimepiride",
        repository="matthiaskoenig/glimepiride-model",
        doi="10.5281/zenodo.14628700",
        authors=(
            Author(
                "Elias, Michelle",
                "0009-0005-7959-3164",
                "Humboldt-University Berlin, Institute for Theoretical Biology, Berlin",
            ),
            Author(
                "König, Matthias",
                "0000-0003-1725-179X",
                (
                    "Humboldt-Universität zu Berlin, Faculty of Life Sciences, Department of Biology, Institute of Theoretical Biology, Systems Medicine of the Liver; University of Stuttgart, Institute of Structural Mechanics and Dynamics in Aerospace Engineering; University of Southern Denmark, Clinical Pharmacology, Pharmacy and Environmental Medicine, Department of Public Health; University Hospital Schleswig-Holstein, Campus Lübeck, First Department of Medicine, Lübeck, Germany"
                ),
            ),
        ),
        keywords=(
            "model",
            "glimepiride",
            "sulfonylurea",
            "CYP2C9",
            "pharmacokinetics",
            "PBPK",
            "physiologically based pharmacokinetic model",
            "SBML",
        ),
        docker_image="matthiaskoenig/glimepiride",
        funding=(
            "Matthias König was supported by the Federal Ministry of Research, Technology and Space (BMFTR, Germany) within ATLAS by grant number 031L0304B and by the German Research Foundation (DFG) within the Research Unit Program FOR 5151 QuaLiPerF (Quantifying Liver Perfusion-Function Relationship in Complex Resection - A Systems Medicine Approach) by grant number 436883643 and by grant number 465194077 (Priority Programme SPP 2311, Subproject SimLivA). This work was supported by the BMBF-funded de.NBI Cloud within the German Network for Bioinformatics Infrastructure (de.NBI) (031A537B, 031A533A, 031A538A, 031A533B, 031A535A, 031A537C, 031A534A, 031A532B)."
        ),
        description=(
            "This repository provides the glimepiride physiologically based"
            " pharmacokinetic (PBPK) model: the absorption of glimepiride, its"
            " metabolism by CYP2C9 in the liver to hydroxy-glimepiride (M1)"
            " and carboxy-glimepiride (M2), the renal and biliary excretion of"
            " the metabolites and the effects of the CYP2C9 genotype, of"
            " impaired renal and hepatic function and of the body weight."
        ),
        first_year=2024,
    ),
)
"""The glimepiride model: its commands, see `pkpdsim.model`."""

RESULTS_PATH_ANALYSES = MODEL.results_dir / "cyp2c9_analyses"
