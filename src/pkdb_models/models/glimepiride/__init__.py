"""Glimepiride: PBPK model of glimepiride and its metabolites M1 and M2.

The paths of the model and its model object `MODEL`, which the commands
`run_simulation`, `run_fit`, `run_report` and `run_identifiability` of pkpdsim
run by its package `pkdb_models.models.glimepiride`. The paths are those of the
model which is simulated, the data of the studies and the results of the
simulations, fits and CYP2C9 analyses; `run_simulation` also lists and runs the
CYP2C9 analyses (`run_cyp2c9_analyses`).
"""

from pathlib import Path

from pkpdsim.model import ExtraAction, FigureSettings, PKPDModel, PKPDReleaseSettings
from sbmlsim.panel import App
from sbmlsim.project import CheckSettings, SimulatorSettings
from sbmlsim.release.settings import Author

from pkdb_models.models.glimepiride.panels import FIGURE, PAGES
from pkdb_models.models.glimepiride.tolerances import ABSOLUTE_TOLERANCE

GLIMEPIRIDE_PATH = Path(__file__).parent

MODEL_BASE_PATH = GLIMEPIRIDE_PATH / "models" / "output" / "models"
MODEL_PATH = MODEL_BASE_PATH / "glimepiride_body_flat.xml"
#: the female build of the model, which the studies of women simulate
FEMALE_MODEL_PATH = MODEL_BASE_PATH / "glimepiride_body_female_flat.xml"

DATA_PATH_BASE = GLIMEPIRIDE_PATH / "data"
DATA_PATH_GLIMEPIRIDE = DATA_PATH_BASE / "glimepiride"
DATA_PATH_DAPAGLIFLOZIN = DATA_PATH_BASE / "dapagliflozin"
DATA_PATHS = [
    DATA_PATH_GLIMEPIRIDE,
    DATA_PATH_DAPAGLIFLOZIN,
]

RELEASE = PKPDReleaseSettings(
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
                "University of Lübeck, Lübeck, Germany; "
                "University Hospital Schleswig-Holstein, Campus Lübeck, "
                "First Department of Medicine, Lübeck, Germany; "
                "Humboldt-Universität zu Berlin, Faculty of Life Sciences, "
                "Department of Biology, Institute of Theoretical Biology, Berlin, Germany"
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
    data_license=None,
)
"""The release of the model repository, whose title, authors and DOI the app
cites."""

#: the year of the latest release of the model repository, which the app cites;
#: it is given and not the current year, so the citation of the app does not
#: change on New Year, and it is raised with a release of another year
RELEASE_YEAR = 2026

# the app which places the interactive panels, the port of the glimepiride web
# app. The panels are declared for the male build (`panels.py`), the build the
# app simulates, and live in its SBML, which the factory writes them into, so the
# model passes no `panels`: they would win over the annotation
APP = App(
    title="Glimepiride",
    subtitle="PBPK model of glimepiride and its metabolites M1 and M2",
    pages=PAGES,
    figure=FIGURE,
    citation=RELEASE.citation(RELEASE_YEAR, markdown=False),
    doi=RELEASE.doi,
    # the licenses of the parts of the release (`Project.default_app_licenses`),
    # which the factory checks against the data license of the release
    licenses=RELEASE.app_licenses,
)

MODEL = PKPDModel(
    name="glimepiride",
    package=__name__,
    title="Glimepiride PBPK model",
    path=GLIMEPIRIDE_PATH,
    model_path=MODEL_PATH,
    female_model_path=FEMALE_MODEL_PATH,
    data_paths=tuple(DATA_PATHS),
    archive_path=MODEL_BASE_PATH.parent / "glimepiride_model.omex",
    factory=".models.factory:create_glimepiride_models",
    experiments=".simulations:EXPERIMENTS",
    fit_definitions=".fitting.fitting:FIT_DEFINITIONS",
    sensitivities={"sensitivity": ".sensitivity.sensitivity_analysis:SENSITIVITY"},
    # the contexts of use of the model and their evidence
    credibility=".credibility:CREDIBILITY",
    # the adopted fits, whose values the factory takes (`models/fits.py`)
    fits=("PK_20261031_024416__3c43d",),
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
    app=APP,
    release=RELEASE,
)
"""The glimepiride model: its commands, see `pkpdsim.model`."""

RESULTS_PATH_ANALYSES = MODEL.results_dir / "cyp2c9_analyses"
