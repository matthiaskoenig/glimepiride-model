"""Simulation experiment of the study Niemi2002."""

from typing import ClassVar, override

from pkpdsim.metadata import (
    ApplicationForm,
    Dosing,
    Fasting,
    Genotype,
    Health,
    PKPDMappingMetaData,
    Route,
    Tissue,
)
from pkpdsim.pbpk import Sex
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.fit import FitData, FitMapping
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class Niemi2002(GlimepirideSimulationExperiment):
    """Simulation experiment of Niemi2002.

    20 healthy Finnish volunteers (6 men, 14 women, simulated on the female
    build of the model, `sex`), single dose of 0.5 mg
    glimepiride after an overnight fast, breakfast 15 min after the dose,
    plasma to 12 hr by CYP2C9 genotype: *1/*1 (12), *1/*2 (5) and a group of
    two *1/*3 and one *2/*3 subject (3), simulated with the mean activity of
    its three diplotypes.
    """

    #: most subjects are women: the female build of the model
    sex: ClassVar[Sex] = Sex.FEMALE
    # the glimepiride study: 62 kg (48-78 kg); 68 kg is the glyburide study
    bodyweight = 62.0

    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}

    interventions: ClassVar[list[str]] = ["GLI"]

    groups: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",
        "group2": "*1/*2",
        "group3": "*1/*3",  # two *1/*3 and one *2/*3
    }
    group_labels: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",
        "group2": "*1/*2",
        "group3": "*1/*3, *2/*3",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig2"]:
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
        activity = self.cyp2c9_activity
        # group 3: two *1/*3 and one *2/*3 subject
        f_cyp2c9 = {
            "group1": activity["*1/*1"],
            "group2": activity["*1/*2"],
            "group3": (
                2 * activity["*1/*3"]
                + (
                    self.cyp2c9_allele_activity["*2"]
                    + self.cyp2c9_allele_activity["*3"]
                )
                / 2
            )
            / 3,
        }
        for group in self.groups:
            tcsims[f"po_gli_{group}"] = Simulation(
                time_unit="hr",
                end=13,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(0.5, "mg"),
                    "LI__f_cyp2c9": Q(f_cyp2c9[group], "dimensionless"),
                    # breakfast 15 min after the dose
                    "FED": Q(1, "dimensionless"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for group, genotype in self.groups.items():
            mappings[self.to_sid(f"fm_niemi2002_po_GLI0p5_{group}")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"glimepiride_GLI_{group}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_po_gli_{group}"),
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    # overnight fast, breakfast 15 min after the dose
                    fasting=Fasting.FED,
                    genotype=Genotype(f"CYP2C9 {genotype}"),
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig2",
            num_rows=1,
            name=f"{self.__class__.__name__} (CYP2C9)",
        )
        plot = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )[0]
        plot.set_yaxis(self.label_gli_plasma, unit=self.unit_gli)

        for group, genotype in self.groups.items():
            plot.add_data(
                task=self.to_sid(f"task_po_gli_{group}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim 0.5mg PO ({self.group_labels[group]})",
                color=self.cyp2c9_colors[genotype],
            )
            plot.add_data(
                dataset=self.to_sid(f"glimepiride_GLI_{group}"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data 0.5mg PO ({self.group_labels[group]})",
                color=self.cyp2c9_colors[genotype],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Niemi2002, output_dir=Niemi2002.__name__)
