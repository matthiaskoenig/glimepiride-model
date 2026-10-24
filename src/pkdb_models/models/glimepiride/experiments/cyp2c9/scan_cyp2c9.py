"""CYP2C9 population scan of the glimepiride pharmacokinetics.

The scan simulates 1000 individuals per genotype and per ethnicity (about 12600
simulations), whose CYP2C9 activities are sampled with `population_sampling`;
`run_cyp2c9_scan` writes the pharmacokinetic parameters of every individual into
the tables `GlimepirideCYP2C9Scan_cyp2c9_pharmacokinetics.tsv` and
`GlimepirideCYP2C9Scan_ethnicities_pharmacokinetics.tsv`. The tables in this
folder, which the CYP2C9 analysis `plot_cyp2c9_pk` reads, are such a run:

    python -m pkdb_models.models.glimepiride.experiments.cyp2c9.scan_cyp2c9 [output_dir]
"""

import argparse
from pathlib import Path
from typing import ClassVar, NamedTuple, override

import numpy as np
import pandas as pd
from pkpdsim.experiment import to_sid
from pkpdsim.run import create_simulator
from sbmlsim import Q
from sbmlsim.data import Data
from sbmlsim.experiment import ExperimentRunner
from sbmlsim.simulation import Dimension, Scan, Simulation

from pkdb_models.models.glimepiride import (
    DATA_PATH_GLIMEPIRIDE,
    DATA_PATHS,
    GLIMEPIRIDE_PATH,
    MODEL,
    RESULTS_PATH_ANALYSES,
)
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)
from pkdb_models.models.glimepiride.experiments.cyp2c9.analyze_cyp2c9_activity import (
    get_lognorm_pars,
)
from pkdb_models.models.glimepiride.experiments.cyp2c9.population_sampling import (
    SEED,
    sample_diplotype,
)
from pkdb_models.models.glimepiride.glimepiride_pk import calculate_glimepiride_pk

#: activities of the CYP2C9 alleles
cyp2c9_allele_activity = GlimepirideSimulationExperiment.cyp2c9_allele_activity

#: the genotypes of the scan by genotype
GENOTYPES: list[str] = ["*1/*1", "*1/*2", "*1/*3", "*3/*3"]

#: the populations of the scan by ethnicity, columns of `diplotype_frequencies`
POPULATIONS: list[str] = [
    "African American/Afro-Caribbean",
    "American",
    "Central/South Asian",
    "East Asian",
    "European",
    "Latino",
    "Near Eastern",
    "Oceanian",
    "Sub-Saharan African",
]

#: individuals per genotype and per ethnicity
N_SAMPLES = 1000

#: the pharmacokinetic parameters of the tables, each with its unit (`<name>_unit`)
TABLE_PARAMETERS: list[str] = [
    "dose",
    "cmax",
    "tmax",
    "auc_last",
    "auc_inf_obs",
    "thalf",
    "lambda_z",
    "cl_f",
    "vz_f",
    "Aurine_m1",
    "Afeces_m1",
    "Aurine_m2",
    "Afeces_m2",
    "cl_renal",
    "cl_fecal",
    "cl_total",
]


class CYP2C9Samples(NamedTuple):
    """CYP2C9 activities of the individuals of the scan."""

    genotypes: np.ndarray  # genotype of every individual of the genotypes
    activities: np.ndarray  # activity of every individual of the genotypes
    by_ethnicity: dict[str, np.ndarray]  # activities by ethnicity


def _filter_diplotype(diplotype_str: str, allele_dict: dict[str, float]) -> bool:
    """Check if both alleles exist in allele-activity dict."""
    a1, a2 = diplotype_str.split("/")
    return (a1 in allele_dict) and (a2 in allele_dict)


def sample_activities(n_genotype: int, n_ethnicity: int) -> CYP2C9Samples:
    """Sample the CYP2C9 activities by genotype and by ethnicity.

    The random numbers start from the seed of `population_sampling`, which
    reproduces the activities of the tables in this folder.

    Args:
        n_genotype: individuals per genotype.
        n_ethnicity: individuals per ethnicity, distributed by the frequencies of
            the diplotypes.

    Returns:
        The activities of the individuals.
    """
    np.random.seed(SEED)
    shape = get_lognorm_pars()["All"]["shape"]

    genotypes_list = []
    activities_list = []
    for genotype in GENOTYPES:
        allele1, allele2 = genotype.split("/")
        genotype_samples = sample_diplotype(allele1, allele2, shape, n=n_genotype)
        genotypes_list.append([genotype] * n_genotype)
        activities_list.append(genotype_samples)

    # Filter diplotypes with non-zero frequencies and valid alleles
    df_diplotype_original = pd.read_excel(
        DATA_PATH_GLIMEPIRIDE / "cyp2c9_data.xlsx",
        sheet_name="diplotype_frequencies",
        comment="#",
    )
    df_filled = df_diplotype_original[POPULATIONS].fillna(0.0)
    df_diplotype = df_diplotype_original[df_filled.sum(axis=1) > 0].copy()
    df_diplotype["mean_freq"] = df_diplotype[POPULATIONS].fillna(0).mean(axis=1)
    mask_valid = df_diplotype["CYP2C9_allele"].apply(
        lambda x: _filter_diplotype(x, cyp2c9_allele_activity)
    )
    df_diplotype = df_diplotype[mask_valid].sort_values(by="mean_freq", ascending=False)

    by_ethnicity: dict[str, np.ndarray] = {}
    for eth in POPULATIONS:
        population_data: list[float] = []
        for _, row in df_diplotype.iterrows():
            genotype = row["CYP2C9_allele"]
            freq = row.get(eth, 0.0)
            if pd.isna(freq):
                freq = 0.0

            count = int(n_ethnicity * freq)
            if count < 1:
                continue

            a1, a2 = genotype.split("/")
            population_data.extend(sample_diplotype(a1, a2, shape, n=count))

        by_ethnicity[eth] = np.array(population_data)

    return CYP2C9Samples(
        genotypes=np.concatenate(genotypes_list),
        activities=np.concatenate(activities_list),
        by_ethnicity=by_ethnicity,
    )


def pk_table(df_pk: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    """Get the table of the given columns and of the parameters of `TABLE_PARAMETERS`."""
    parameters = [c for p in TABLE_PARAMETERS for c in (p, f"{p}_unit")]
    return df_pk[[*columns, "compound", "substance", *parameters]]


_SAMPLES = sample_activities(n_genotype=N_SAMPLES, n_ethnicity=N_SAMPLES)


class GlimepirideCYP2C9Scan(GlimepirideSimulationExperiment):
    """Genotype-based PK simulations for glimepiride."""

    genotypes_all: ClassVar[np.ndarray] = _SAMPLES.genotypes
    activities_all: ClassVar[np.ndarray] = _SAMPLES.activities
    samples_by_ethnicity: ClassVar[dict[str, np.ndarray]] = _SAMPLES.by_ethnicity
    # the simulation of an ethnicity is named by the SId of the ethnicity
    task_eth_map: ClassVar[dict[str, str]] = {
        to_sid(eth): eth for eth in _SAMPLES.by_ethnicity
    }

    def _simulation(self) -> Simulation:
        """Get the simulation of an individual: 4 mg glimepiride orally, healthy."""
        return Simulation(
            time_unit="hr",
            end=24,
            preinit_changes={
                **self.default_changes(),
                "PODOSE_gli": Q(4, "mg"),
                "KI__f_renal_function": Q(1.0, "dimensionless"),
                "f_cirrhosis": Q(0.0, "dimensionless"),
            },
        )

    @override
    def simulations(self) -> dict[str, Scan]:
        sim_dict = {}
        sim_dict["all"] = Scan(
            simulation=self._simulation(),
            dimensions=[
                Dimension(
                    "dim_scan",
                    values={"LI__f_cyp2c9": Q(self.activities_all, "dimensionless")},
                )
            ],
        )

        # Ethnicity-specific approaches
        for safe_eth, eth in self.task_eth_map.items():
            sim_dict[safe_eth] = Scan(
                simulation=self._simulation(),
                dimensions=[
                    Dimension(
                        "dim_scan",
                        values={
                            "LI__f_cyp2c9": Q(
                                self.samples_by_ethnicity[eth], "dimensionless"
                            )
                        },
                    )
                ],
            )
        return sim_dict

    @override
    def data(self) -> dict[str, Data]:
        self.add_selections_data(
            selections=[
                "time",
                "PODOSE_gli",
                # venous plasma
                "[Cve_gli]",
                "[Cve_m1]",
                "[Cve_m2]",
                # urine
                "Aurine_m1",
                "Aurine_m2",
                # feces
                "Afeces_gli",
                "Afeces_m1",
                "Afeces_m2",
                "LI__f_cyp2c9",
            ]
        )
        return {}

    def pharmacokinetics(self) -> dict[str, pd.DataFrame]:
        """Pharmacokinetic parameters of every individual of the scan.

        Returns:
            The tables by genotype (`cyp2c9`) and by ethnicity (`ethnicities`).
        """
        df_pk = calculate_glimepiride_pk(experiment=self, res=self.results["task_all"])
        df_pk.insert(0, "genotype", np.concatenate([self.genotypes_all] * 3))
        df_pk.insert(1, "f_cyp2c9", np.concatenate([self.activities_all] * 3))
        df_pk.insert(0, "task", "all_genotypes")

        df_ethnicities = []
        for task_key, eth in self.task_eth_map.items():
            df_eth = calculate_glimepiride_pk(
                experiment=self, res=self.results[f"task_{task_key}"]
            )
            df_eth.insert(0, "ethnicity", eth)
            df_ethnicities.append(df_eth)

        return {
            "cyp2c9": pk_table(df_pk, ["task", "genotype", "f_cyp2c9"]),
            "ethnicities": pk_table(
                pd.concat(df_ethnicities, ignore_index=True), ["ethnicity"]
            ),
        }


def run_cyp2c9_scan(output_dir: Path) -> dict[str, Path]:
    """Simulate the CYP2C9 scan and write its pharmacokinetic parameters.

    Args:
        output_dir: directory of the tables.

    Returns:
        The paths of the tables by name.
    """
    # an analysis: an error of the scan raises, and the results are read after
    # the run
    runner = ExperimentRunner(
        experiment_classes=[GlimepirideCYP2C9Scan],
        data_path=DATA_PATHS,
        base_path=GLIMEPIRIDE_PATH,
        simulator=create_simulator(MODEL.simulator),
        on_error="raise",
    )
    experiment = runner.experiments[GlimepirideCYP2C9Scan.__name__]
    if not isinstance(experiment, GlimepirideCYP2C9Scan):
        raise TypeError(f"Not the CYP2C9 scan: '{experiment}'")
    experiment.run(
        runner.simulator, output_path=None, keep_results=True, on_error="raise"
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for name, df in experiment.pharmacokinetics().items():
        paths[name] = output_dir / f"GlimepirideCYP2C9Scan_{name}_pharmacokinetics.tsv"
        df.to_csv(paths[name], sep="\t", index=False)
    return paths


def main() -> None:
    """Simulate the scan and write its tables into the given directory."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "output_dir",
        nargs="?",
        type=Path,
        default=RESULTS_PATH_ANALYSES,
        help="directory of the tables (default: the CYP2C9 analyses of the model)",
    )
    run_cyp2c9_scan(parser.parse_args().output_dir)


if __name__ == "__main__":
    main()
