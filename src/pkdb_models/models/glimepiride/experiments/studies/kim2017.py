"""Simulation experiment of the study Kim2017."""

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


class Kim2017(GlimepirideSimulationExperiment):
    """Simulation experiment of Kim2017.

    24 healthy Korean men, glimepiride 4 mg once daily for 7 days alone and
    with rosuvastatin 20 mg once daily (crossover), plasma after the dose of
    day 7. The group mixes the CYP2C9 genotypes *1/*1 (19) and *1/*3 (3) of
    the 22 genotyped subjects (mean activity 0.95), simulated as *1/*1.
    Rosuvastatin is no inhibitor of CYP2C9 and does not change the
    pharmacokinetics of glimepiride (GMR of the AUC 1.03, 0.94-1.14), the
    model simulates both arms without an interaction.
    """

    bodyweight = 68.8  # 68.8 ± 7.1 kg (all 24 subjects, Table 1)
    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}
    interventions: ClassVar[list[str]] = [
        "GLI4",  # glimepiride only
        "GLI4_ROS20",  # glimepiride + rosuvastatin
    ]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                # Unit conversion
                if label.startswith("glimepiride"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}

        # 4 mg every 24 hr for 7 days, the time is relative to the last dose
        dose = Q(4, "mg")
        sim = Simulation(
            time_unit="hr",
            end=6 * 24 + 49,
            preinit_changes={
                **self.default_changes(),
                "PODOSE_gli": dose,
                "BW": Q(self.bodyweight, "kg"),
            },
            changes=[self.add_doses([24, 48, 72, 96, 120, 144], {"PODOSE_gli": dose})],
            time_shift=-6 * 24,
        )
        # both arms: rosuvastatin does not change glimepiride (no factor)
        simulations["po_gli4"] = sim
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for intervention in self.interventions:
                mappings[self.to_sid(f"fm_kim2017_po_{intervention}_{sid}")] = (
                    FitMapping(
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
                            dosing=Dosing.MULTIPLE,
                            health=Health.HEALTHY,
                            fasting=Fasting.FASTED,  # "under fasting conditions"
                            coadministration=(
                                Coadministration.NONE
                                if intervention == "GLI4"
                                else Coadministration.ROSUVASTATIN
                            ),
                        ),
                    )
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            name=f"{self.__class__.__name__} (Healthy, Coadmin)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-25, max=52),
            legend=True,
        )
        plots[0].set_yaxis(self.label_gli_plasma, unit=self.unit_gli)

        # Add simulation data
        plots[0].add_data(
            task="task_po_gli4",
            xid="time",
            yid="Carm_gli",
            label="Sim 4mg GLI PO",
            color="black",
        )

        # Add experimental data
        for name in self.info.values():
            for intervention in self.interventions:
                plots[0].add_data(
                    dataset=self.to_sid(f"{name}_{intervention}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label="Data 4mg GLI PO"
                    if intervention == "GLI4"
                    else "Data 4mg GLI & 20mg ROS PO",
                    color="tab:blue" if "ROS20" in intervention else "black",
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Kim2017, output_dir=Kim2017.__name__)
