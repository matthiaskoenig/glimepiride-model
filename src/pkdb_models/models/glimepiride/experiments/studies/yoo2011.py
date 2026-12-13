"""Simulation experiment of the study Yoo2011."""

from typing import ClassVar, override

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


class Yoo2011(GlimepirideSimulationExperiment):
    """Simulation experiment of Yoo2011.

    Healthy Korean men of seven bioequivalence studies (reference tablet),
    CYP2C9 *1/*1 (n=163) and *1/*3 (n=14), 67.6 kg, single oral dose of 2 mg
    glimepiride after an overnight fast, serum glimepiride to 12 hr (Fig1,
    mean +- SD).
    """

    bodyweight = 67.6  # "weights from 44 to 106.3 kg (mean±SD 67.6±9.5 kg)"

    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}
    interventions: ClassVar[list[str]] = ["GLI2"]
    groups: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",
        "group2": "*1/*3",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for group, genotype in self.groups.items():
            tcsims[self.to_sid(f"po_gli2_{group}")] = Simulation(
                time_unit="hr",
                end=15,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(2, "mg"),
                    "LI__f_cyp2c9": Q(self.cyp2c9_activity[genotype], "dimensionless"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for group, genotype in self.groups.items():
            dataset_label = f"glimepiride_{group}"
            mappings[self.to_sid(f"fm_yoo2011_po_GLI2_{group}")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(dataset_label),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_po_gli2_{group}"),
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.SERUM,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.FASTED,  # overnight fast
                    coadministration=Coadministration.NONE,
                    genotype=Genotype(f"CYP2C9 {genotype}"),
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            name=f"{self.__class__.__name__} (CYP2C9)",
        )
        plot = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )[0]
        plot.set_yaxis(self.label_gli_serum, unit=self.unit_gli)

        for group, genotype in self.groups.items():
            plot.add_data(
                task=self.to_sid(f"task_po_gli2_{group}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim 2mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
            )
            plot.add_data(
                dataset=self.to_sid(f"glimepiride_{group}"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data 2mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Yoo2011, output_dir=Yoo2011.__name__)
