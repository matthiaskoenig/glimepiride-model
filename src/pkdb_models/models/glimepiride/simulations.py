"""The simulation experiments of the glimepiride model and their groups.

They are the registry of `MODEL`, the experiments its commands simulate.
"""

from sbmlsim.experiment import SimulationExperiment

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.misc import (
    BodyweightExperiment,
    DoseDependencyExperiment,
    GeneticVariantExperiment,
    HepaticRenalImpairmentExperiment,
)
from pkdb_models.models.glimepiride.experiments.scans import (
    GlimepirideBodyweightScan,
    GlimepirideCirrhosisScan,
    GlimepirideCrClScan,
    GlimepirideDoseScan,
    GlimepirideParameterScan,
)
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

EXPERIMENTS: dict[str, list[type[SimulationExperiment]]] = {
    "studies": [
        Ahmed2016,
        Badian1994,
        Badian1996,
        Choi2014,
        FDA1995,
        Helmy2013,
        Kasichayanula2011c,  # glimepiride groups of the dapagliflozin study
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
    ],
    "dose_dependency": [
        Malerczyk1994,
        Helmy2013,
        Ratheiser1993,
    ],
    "bodyweight": [
        Shukla2004,
    ],
    "cyp2c9": [
        Lee2012,
        Niemi2002,
        Suzuki2006,
        Wang2005,
        Yoo2011,
    ],
    "renal_impairment": [
        Rosenkranz1996a,
    ],
    "misc": [
        BodyweightExperiment,
        DoseDependencyExperiment,
        GeneticVariantExperiment,
        HepaticRenalImpairmentExperiment,
    ],
    "scans": [
        GlimepirideBodyweightScan,
        GlimepirideCirrhosisScan,
        GlimepirideCrClScan,
        GlimepirideDoseScan,
        GlimepirideParameterScan,
    ],
}
EXPERIMENTS["all"] = EXPERIMENTS["studies"] + EXPERIMENTS["misc"] + EXPERIMENTS["scans"]


if __name__ == "__main__":
    MODEL.run_simulation_experiments(EXPERIMENTS["all"], MODEL.simulation_dir / "all")
