"""Simulation experiment of the study Wang2005."""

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


class Wang2005(GlimepirideSimulationExperiment):
    """Simulation experiment of Wang2005.

    Healthy Chinese volunteers of the CYP2C9 genotypes *1/*1 (n=9), *1/*3
    (n=9) and *3/*3 (n=1), single oral dose of 4 mg glimepiride (fasting not
    reported), plasma glimepiride to 48 hr (Fig1, mean +- SD of *1/*1). The
    axis of Fig1 reads ng/L, the values are ng/ml (Cmax 260.3 ug/l, Table I).
    The *3/*3 subject is an individual (`value`).
    """

    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}
    interventions: ClassVar[list[str]] = ["GLI4"]
    groups: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",
        "group2": "*1/*3",
        "group3": "*3/*3",
    }
    markers: ClassVar[dict[str, str]] = {
        "group1": "o",
        "group2": "s",
        "group3": "^",
    }

    @staticmethod
    def yid(group: str) -> str:
        """The column of the data of a group, the individual has a value."""
        return "value" if group.endswith("group3") else "mean"

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                if label.startswith("glimepiride_"):
                    dset.unit_conversion(self.yid(label), 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for group, genotype in self.groups.items():
            tcsims[self.to_sid(f"po_gli4_{group}")] = Simulation(
                time_unit="hr",
                end=50,
                preinit_changes={
                    **self.default_changes(),
                    "PODOSE_gli": Q(4, "mg"),
                    "LI__f_cyp2c9": Q(self.cyp2c9_activity[genotype], "dimensionless"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for group, genotype in self.groups.items():
            dataset_label = f"glimepiride_{group}"
            mappings[self.to_sid(f"fm_wang2005_po_GLI4_{group}")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(dataset_label),
                    xid="time",
                    yid=self.yid(group),
                    yid_sd="mean_sd" if group == "group1" else None,
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_po_gli4_{group}"),
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.NR,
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
            # the legend right of the plot, not over the data
            settings={"legend_scope": "row"},
        )
        plot = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )[0]
        # semilogarithmic as the publication: the terminal phase to 48 hr
        plot.set_yaxis(self.label_gli_plasma, unit=self.unit_gli, scale="log", min=2e-3)
        plot.set_xaxis(self.label_time, unit=self.unit_time, min=0, max=50)

        for group, genotype in self.groups.items():
            plot.add_data(
                task=self.to_sid(f"task_po_gli4_{group}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim 4mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
            )
            plot.add_data(
                dataset=self.to_sid(f"glimepiride_{group}"),
                xid="time",
                yid=self.yid(group),
                yid_sd="mean_sd" if group == "group1" else None,
                count="count",
                label=f"Data 4mg PO ({genotype})",
                color=self.cyp2c9_colors[genotype],
                marker=self.markers[group],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Wang2005, output_dir=Wang2005.__name__)
