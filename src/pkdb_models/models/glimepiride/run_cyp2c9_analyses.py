"""The CYP2C9 analyses of the glimepiride model.

The analyses of the CYP2C9 genotypes and of the populations by ethnicity are
modules of `experiments/cyp2c9`, they write their figures and tables into the
`cyp2c9_analyses` folder of the results:

- `activity`: the distribution of the CYP2C9 activity, fitted to the
  intrinsic clearances of Yang2012, and the activities of the alleles and
  genotypes;
- `pk`: the pharmacokinetics of glimepiride by CYP2C9 genotype and by
  ethnicity, from the tables of the population scan `GlimepirideCYP2C9Scan`;
- `population`: the CYP2C9 activities of the populations by ethnicity, sampled
  from the genotype frequencies.

Every analysis runs in a process of its own: they set the seed of the random
numbers globally. The figures are charts of sbmlsim, drawn as SVG by the
renderer of sbmlsim-core. `run_simulation
pkdb_models.models.glimepiride --action analyze_cyp2c9` runs them,
`run_simulation pkdb_models.models.glimepiride --action list_cyp2c9` lists
them: the actions and the option `--analyses` which this module adds to the run
command of the model object `MODEL` (`ExtraAction`, see `pkpdsim.model`).
"""

import argparse
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

from pkpdsim.model import PKPDModel
from sbmlsim import display
from sbmlutils.console import console

from pkdb_models.models.glimepiride import MODEL

#: the modules of the CYP2C9 analyses by name
CYP2C9_ANALYSES: dict[str, str] = {
    "activity": "pkdb_models.models.glimepiride.experiments.cyp2c9.analyze_cyp2c9_activity",
    "pk": "pkdb_models.models.glimepiride.experiments.cyp2c9.plot_cyp2c9_pk",
    "population": "pkdb_models.models.glimepiride.experiments.cyp2c9.population_sampling",
}


def run_cyp2c9_analyses(names: Sequence[str], results_dir: Path) -> Path:
    """Run the given CYP2C9 analyses.

    Args:
        names: names of the analyses, keys of `CYP2C9_ANALYSES`.
        results_dir: directory of the results, the analyses are written to its
            `cyp2c9_analyses` folder.

    Returns:
        The directory of the analyses.
    """
    output_dir = results_dir / "cyp2c9_analyses"
    for name in names:
        subprocess.run(
            [sys.executable, "-m", CYP2C9_ANALYSES[name], str(output_dir)],
            check=True,
        )
    return output_dir


def add_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the option of the CYP2C9 analyses to the run command."""
    parser.add_argument(
        "-n",
        "--analyses",
        default="all",
        help="comma separated CYP2C9 analyses to run, see `--action list_cyp2c9` "
        "(default: all)",
    )


def list_cyp2c9(
    model: PKPDModel, options: argparse.Namespace, results_dir: Path
) -> None:
    """Print the CYP2C9 analyses which can be run."""
    display.section("CYP2C9 analyses", icon=":dna:")
    display.key_values(CYP2C9_ANALYSES)


def analyze_cyp2c9(
    model: PKPDModel, options: argparse.Namespace, results_dir: Path
) -> None:
    """Run the CYP2C9 analyses given by `--analyses`."""
    names = [name.strip() for name in options.analyses.split(",")]
    if "all" in names:
        names = list(CYP2C9_ANALYSES)
    not_found = [name for name in names if name not in CYP2C9_ANALYSES]
    if not_found:
        console.print(f"Not found: {', '.join(not_found)}", style="warning")
    names = [name for name in names if name in CYP2C9_ANALYSES]
    if not names:
        console.print("No CYP2C9 analyses to run.", style="error")
        sys.exit(1)

    display.section("CYP2C9 analyses", icon=":dna:")
    display.key_values({"analyses": ", ".join(names)})
    run_cyp2c9_analyses(names, results_dir)
    display.link("output", results_dir / "cyp2c9_analyses")


def main() -> None:
    """Run all CYP2C9 analyses into the results of the model."""
    run_cyp2c9_analyses(list(CYP2C9_ANALYSES), MODEL.results_dir)


if __name__ == "__main__":
    main()
