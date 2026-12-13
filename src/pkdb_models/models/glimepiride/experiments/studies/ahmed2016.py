"""Simulation experiment of the study Ahmed2016."""

from typing import override

from pkpdsim.metadata import (
    ApplicationForm,
    Coadministration,
    Dosing,
    Fasting,
    Genotype,
    Health,
    PKPDMappingMetaData,
    Route,
    Tissue,
)
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.fit import FitData, FitMapping
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class Ahmed2016(GlimepirideSimulationExperiment):
    """Simulation experiment of Ahmed2016.

    Transdermal films of glimepiride against the tablet in 9 healthy men,
    parallel groups of 3; only the tablet arm (group III, Amaryl 1 mg, the
    intervention GLI3 of the data) is simulated. Fasting is not reported. The
    error bars of Fig5 are of an unreported type (stored as SE, the SD is
    derived with n=3).
    """

    bodyweight = 75.0  # [kg] "75 ± 7.5 kg median weight"

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        df = self.load_dataframe("Fig5")
        dset = DataSet.from_df(df[df.label == "glimepiride_GLI3"], self.ureg)
        dset.unit_conversion("mean", 1 / self.Mr["gli"])
        dsets["glimepiride_GLI3"] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        return {
            "po_gli1": Simulation(
                time_unit="hr",
                end=25,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(1, "mg"),
                },
            )
        }

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        return {
            "fm_ahmed2016_po_gli1": FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset="glimepiride_GLI3",
                    xid="time",
                    yid="mean",
                    count="count",
                ),
                observable=FitData(
                    self, task="task_po_gli1", xid="time", yid="Carm_gli"
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.NR,
                    coadministration=Coadministration.NONE,
                    genotype=Genotype.NR,
                ),
            )
        }

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig5",
            num_rows=1,
            name=f"{self.__class__.__name__} (Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_plasma, unit=self.unit_gli)
        plots[0].add_data(
            task="task_po_gli1",
            xid="time",
            yid="Carm_gli",
            label="Sim 1mg PO",
            color="black",
        )
        plots[0].add_data(
            dataset="glimepiride_GLI3",
            xid="time",
            yid="mean",
            yid_se="mean_se",
            count="count",
            label="Data 1mg PO",
            color="black",
        )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Ahmed2016, output_dir=Ahmed2016.__name__)
