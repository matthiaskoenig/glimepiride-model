"""Simulation experiment of the study Helmy2013."""

from typing import ClassVar, override

from pkpdsim.metadata import (
    ApplicationForm,
    Coadministration,
    Dosing,
    Fasting,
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


class Helmy2013(GlimepirideSimulationExperiment):
    """Simulation experiment of Helmy2013.

    Dose linearity: 1, 2, 3, 4 and 6 mg glimepiride (Amaryl) in 24 healthy
    Egyptian men (five-way split-group crossover), after a 12 hr overnight
    fast, standardized meals at 2, 5 and 10 hr. The error bars of Fig1 are
    smaller than the SD of Tab1 (Cmax 6 mg: bar about 32, SD 100 ng/ml), they
    are not used by the fits.
    """

    # [kg] "weight range (60 - 80 kg) with a mean value of 72.75 +/- 7.75 kg"
    bodyweight = 72.75
    doses: ClassVar[list[int]] = [1, 2, 3, 4, 6]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        df = self.load_dataframe("Fig1")
        for label, df_label in df.groupby("label"):
            dset = DataSet.from_df(df_label, self.ureg)
            dset.unit_conversion("mean", 1 / self.Mr["gli"])
            dsets[str(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        for dose in self.doses:
            simulations[f"po_gli{dose}"] = Simulation(
                time_unit="hr",
                end=25,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(dose, "mg"),
                },
            )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for dose in self.doses:
            mappings[f"fm_helmy2013_po_gli{dose}"] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=f"glimepiride_GLI{dose}",
                    xid="time",
                    yid="mean",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=f"task_po_gli{dose}",
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.FASTED,  # 12 hr overnight fast, meals at 2, 5 and 10 hr
                    coadministration=Coadministration.NONE,
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            name=f"{self.__class__.__name__} (Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_plasma, unit=self.unit_gli)
        for dose in self.doses:
            # Simulation data
            plots[0].add_data(
                task=f"task_po_gli{dose}",
                xid="time",
                yid="Carm_gli",
                label=f"Sim {dose}mg PO",
                color=self.dose_colors[dose],
            )
            # Experimental data
            plots[0].add_data(
                dataset=f"glimepiride_GLI{dose}",
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data {dose}mg PO",
                color=self.dose_colors[dose],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Helmy2013, output_dir=Helmy2013.__name__)
