"""Simulation experiment of the study Liu2010."""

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


class Liu2010(GlimepirideSimulationExperiment):
    """Simulation experiment of Liu2010.

    23 healthy Chinese men, single 2 mg tablet (test and reference) after a
    10 hr fast with 240 ml of 20 % glucose and 60 ml every 15 min for 4 hr
    (240 g glucose), meals at 4 and 9 hr. The glucose load delays the
    absorption (two peaks, tmax 5-6 hr), which the model does not describe:
    it simulates the glucose load as the fed state (`FED`, a slower gastric
    emptying); the data validate a limitation of the model.
    """

    bodyweight = 64.0  # "64.0 [8.4] kg [range, 52.0–82.0 kg]"

    info: ClassVar[dict[str, str]] = {
        "gli": "glimepiride",
        "m1": "glimepiride-M1",
    }
    interventions: ClassVar[list[str]] = [
        "GLI2test",
        "GLI2ref",
    ]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1A", "Fig1B"]:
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
        tcsims = {}
        tcsims["po_GLI2"] = Simulation(
            time_unit="hr",
            end=50,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "PODOSE_gli": Q(2, "mg"),
                # the glucose load with the dose and over 4 hr
                "FED": Q(1, "dimensionless"),
            },
        )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for intervention in self.interventions:
                mappings[self.to_sid(f"fm_liu2010_po_{intervention}_{sid}")] = (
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
                            task="task_po_GLI2",
                            xid="time",
                            yid=self.plasma_id(sid),
                        ),
                        metadata=PKPDMappingMetaData(
                            tissue=Tissue.PLASMA,
                            route=Route.PO,
                            application_form=ApplicationForm.TABLET,
                            dosing=Dosing.SINGLE,
                            health=Health.HEALTHY,
                            # 10 hr fast, meals 4 and 9 hr after the dose
                            fasting=Fasting.FASTED,
                            # 240 g glucose over 4 hr from the dose
                            coadministration=Coadministration.CARBOHYDRATE,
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
            num_cols=2,
            name=f"{self.__class__.__name__} (Healthy, glucose)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_plasma, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_plasma, unit=self.unit_m1)

        for sid in self.info:
            plots[0 if sid == "gli" else 1].add_data(
                task="task_po_GLI2",
                xid="time",
                yid=self.plasma_id(sid),
                label="Sim 2mg PO",
                color="black",
            )

        for sid, name in self.info.items():
            for intervention in self.interventions:
                # data
                plots[0 if sid == "gli" else 1].add_data(
                    dataset=self.to_sid(f"{name}_{intervention}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label="Data 2mg (test) PO"
                    if "test" in intervention
                    else "Data 2mg (ref) PO",
                    color="tab:blue" if "test" in intervention else "black",
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Liu2010, output_dir=Liu2010.__name__)
