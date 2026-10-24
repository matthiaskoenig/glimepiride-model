"""Collect the data of the glimepiride studies from the PK-DB study folders.

The studies are copied from a `pkdb_data` checkout (`PKDB_DATA`, else
`../pkdb_data`, see `pkpdsim.data.studies_dir`) into the data folder of the
model, see `pkpdsim.data.collect_tsv_files`.
Besides the glimepiride studies, the dapagliflozin study Kasichayanula2011c has
glimepiride groups. The tables of the CYP2C9 activities and frequencies
(`cyp2c9_data.xlsx`) and of the dose dependency (`dose_dependency_data.xlsx`)
are part of the glimepiride studies folder and copied as well.
"""

import shutil
from pathlib import Path

from pkpdsim.data import collect_tsv_files
from pkpdsim.data import studies_dir as pkdb_studies_dir

from pkdb_models.models.glimepiride import (
    DATA_PATH_DAPAGLIFLOZIN,
    DATA_PATH_GLIMEPIRIDE,
)

#: the studies of other substances which the glimepiride experiments use
DAPAGLIFLOZIN_STUDIES = {"Kasichayanula2011c"}

#: tables of the glimepiride studies folder which the analyses and scans read
GLIMEPIRIDE_TABLES = ["cyp2c9_data.xlsx", "dose_dependency_data.xlsx"]


def collect_data(studies_dir: Path | None = None) -> None:
    """Copy the data of the glimepiride studies into the data folder of the model.

    Args:
        studies_dir: the `studies` folder of pkdb_data, by default the one of
            the checkout `pkpdsim.data.studies_dir` finds.
    """
    if studies_dir is None:
        studies_dir = pkdb_studies_dir()
    collect_tsv_files(
        source_dir=studies_dir / "glimepiride", target_dir=DATA_PATH_GLIMEPIRIDE
    )
    for filename in GLIMEPIRIDE_TABLES:
        shutil.copy2(
            studies_dir / "glimepiride" / filename, DATA_PATH_GLIMEPIRIDE / filename
        )
    collect_tsv_files(
        source_dir=studies_dir / "dapagliflozin",
        target_dir=DATA_PATH_DAPAGLIFLOZIN,
        filter_study=lambda study: study in DAPAGLIFLOZIN_STUDIES,
    )


if __name__ == "__main__":
    collect_data()
