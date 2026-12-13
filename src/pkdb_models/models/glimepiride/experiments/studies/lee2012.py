"""Simulation experiment of the study Lee2012."""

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
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.fit import FitData, FitMapping
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class Lee2012(GlimepirideSimulationExperiment):
    """Simulation experiment of Lee2012.

    24 healthy Korean men, single 2 mg tablet after an overnight fast (meal
    4 hr after the dose), CYP2C9 genotyped retrospectively: the mean of the 22
    *1/*1 subjects and the individual curves of the *1/*3 (S23) and the *3/*3
    (S21) subject.
    """

    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}
    interventions: ClassVar[list[str]] = ["GLI2"]
    groups: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",  # group data
        "S23": "*1/*3",  # individual data
        "S21": "*3/*3",  # individual data
    }
    # body weight of the groups (TabText1; all 24: 71.8 kg, 59-84 kg)
    group_bodyweights: ClassVar[dict[str, float]] = {
        "group1": 72.0,
        "S23": 71.0,
        "S21": 70.0,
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
                    dset.unit_conversion("value", 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        for group, genotype in self.groups.items():
            simulations[f"po_gli2_{group}"] = Simulation(
                time_unit="hr",
                end=13,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.group_bodyweights[group], "kg"),
                    "PODOSE_gli": Q(2, "mg"),
                    "LI__f_cyp2c9": Q(self.cyp2c9_activity[genotype], "dimensionless"),
                },
            )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for group, genotype in self.groups.items():
            mappings[self.to_sid(f"fm_lee2012_po_GLI2_{group}")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"glimepiride_GLI2_{group}"),
                    xid="time",
                    yid="value" if group in {"S23", "S21"} else "mean",
                    yid_sd=None if group in {"S23", "S21"} else "mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_po_gli2_{group}"),
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    # overnight fast, standardized meal 4 hr after the dose
                    fasting=Fasting.FASTED,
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

        # group data
        plot.add_data(
            task="task_po_gli2_group1",
            xid="time",
            yid="Carm_gli",
            label="Sim 2mg PO (*1/*1)",
            color=self.cyp2c9_colors["*1/*1"],
        )
        plot.add_data(
            dataset=self.to_sid("glimepiride_GLI2_group1"),
            xid="time",
            yid="mean",
            yid_sd="mean_sd",
            count="count",
            label="Data 2mg PO (*1/*1)",
            color=self.cyp2c9_colors["*1/*1"],
        )

        # individual data
        for group, genotype in self.groups.items():
            if group == "group1":
                continue
            plot.add_data(
                task=self.to_sid(f"task_po_gli2_{group}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim 2mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
            )
            plot.add_data(
                dataset=self.to_sid(f"glimepiride_GLI2_{group}"),
                xid="time",
                yid="value",
                count="count",
                label=f"Data 2mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Lee2012, output_dir=Lee2012.__name__)
