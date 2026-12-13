"""Simulation experiment of the study Choi2014."""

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


class Choi2014(GlimepirideSimulationExperiment):
    """Simulation experiment of Choi2014.

    4 mg glimepiride alone and on day 7 of gemigliptin 50 mg qd in 23 healthy
    Korean men (crossover), overnight fast, no food until 1 hr after the dose.
    Gemigliptin does not change the PK of glimepiride (GMR Cmax 1.03, AUC
    0.995; gemigliptin is a CYP3A4 substrate without an effect on CYP2C9), the
    combination is simulated without an interaction.
    """

    bodyweight = 70.8  # "mean (SD) weight was 70.8 (7.8) kg"

    info: ClassVar[dict[str, str]] = {
        "gli": "glimepiride",
        "m1": "glimepiride-M1",
    }
    #: interventions of the data label: key of the mapping
    interventions: ClassVar[dict[str, str]] = {
        "GLI4": "po_gli4",
        "GLI4_GEM50": "po_gli4_gem50",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig2"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                # unit conversion
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                elif label.startswith("glimepiride-M1"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli_m1"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        simulations["po_gli4"] = Simulation(
            time_unit="hr",
            end=25,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "PODOSE_gli": Q(4, "mg"),
            },
        )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for intervention, key in self.interventions.items():
                mappings[f"fm_choi2014_{key}_{sid}"] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"{name}_{intervention}"),
                        xid="time",
                        yid="mean",
                        yid_sd="mean_sd",
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task="task_po_gli4",
                        xid="time",
                        yid=self.plasma_id(sid),
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=Tissue.PLASMA,
                        route=Route.PO,
                        application_form=ApplicationForm.TABLET,
                        dosing=Dosing.SINGLE,
                        health=Health.HEALTHY,
                        fasting=Fasting.FASTED,  # overnight fast, no food until 1 hr after the dose
                        coadministration=Coadministration.GEMIGLIPTIN
                        if "GEM50" in intervention
                        else Coadministration.NONE,
                        genotype=Genotype.NR,
                    ),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig2",
            num_rows=1,
            num_cols=2,
            name=f"{self.__class__.__name__} (Healthy, Coadmin)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_plasma, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_plasma, unit=self.unit_m1)

        for k, sid in enumerate(self.info):
            # simulation
            plots[k].add_data(
                task="task_po_gli4",
                xid="time",
                yid=self.plasma_id(sid),
                label="Sim 4mg GLI PO",
                color="black",
            )

        for k, name in enumerate(self.info.values()):
            for intervention in self.interventions:
                # study data
                plots[k].add_data(
                    dataset=self.to_sid(f"{name}_{intervention}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label="Data 4mg GLI PO"
                    if intervention == "GLI4"
                    else "Data 4mg GLI & 50mg GEM PO",
                    color="tab:blue" if "GEM50" in intervention else "black",
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Choi2014, output_dir=Choi2014.__name__)
