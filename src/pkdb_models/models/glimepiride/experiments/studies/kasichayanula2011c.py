"""Simulation experiment of the study Kasichayanula2011c."""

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


class Kasichayanula2011c(GlimepirideSimulationExperiment):
    """Simulation experiment of Kasichayanula2011c (study 3).

    4 mg glimepiride alone and with 20 mg dapagliflozin in 18 healthy
    subjects (crossover), after a fast of at least 10 hr, no food until 4 hr
    after the dose, but 240 ml 20 % glucose with the dose and 60 ml every
    15 min for 4 hr against hypoglycaemia. The glucose delays the gastric
    emptying: the curves have a first peak at 1-1.5 hr, a dip at 4 hr and a
    second peak at 8 hr after the meal (tmax 8 hr), which the model does not
    describe: it simulates the glucose load as the fed state (`FED`, a slower
    gastric emptying). Dapagliflozin is glucuronidated by UGT1A9 and does not inhibit
    CYP2C9 (AUC ratio 1.13, Cmax 1.04): simulated without an interaction. The
    body weight is not reported (BMI 26.7, 12 men and 6 women). Most
    subjects are men: the male build of the model (`sex`).
    """

    colors: ClassVar[dict[str, str]] = {
        "GLI4": "black",
        "DAP20_GLI4": "tab:blue",
    }
    interventions: ClassVar[list[str]] = list(colors.keys())

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig4"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                # unit conversion
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                    dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        simulations["po_gli4"] = Simulation(
            time_unit="hr",
            end=49,
            preinit_changes={
                **self.default_changes(),
                "PODOSE_gli": Q(4, "mg"),
                # the glucose load with the dose and over 4 hr
                "FED": Q(1, "dimensionless"),
            },
        )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for intervention in self.interventions:
            mappings[self.to_sid(f"fm_kasichayanula2011c_po_{intervention}")] = (
                FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"glimepiride_{intervention}_S3"),
                        xid="time",
                        yid="mean",
                        yid_sd="mean_sd",
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task="task_po_gli4",
                        xid="time",
                        yid="Carm_gli",
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=Tissue.PLASMA,
                        route=Route.PO,
                        application_form=ApplicationForm.TABLET,
                        dosing=Dosing.SINGLE,
                        health=Health.HEALTHY,
                        fasting=Fasting.FED,  # fast >= 10 hr, but ~240 g glucose over 4 hr from the dose
                        coadministration=(
                            Coadministration.DAPAGLIFLOZIN
                            if "DAP" in intervention
                            else Coadministration.NONE
                        ),
                    ),
                )
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig4",
            name=f"{self.__class__.__name__}",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, max=49),
            yaxis=Axis(self.label_gli_plasma, unit=self.unit_gli),
            legend=True,
        )

        # simulation
        plots[0].add_data(
            task="task_po_gli4",
            xid="time",
            yid="Carm_gli",
            label="Sim 4mg GLI PO",
            color="black",
        )
        for intervention in self.interventions:
            # study data
            plots[0].add_data(
                dataset=self.to_sid(f"glimepiride_{intervention}_S3"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label="Data 4mg GLI PO"
                if intervention == "GLI4"
                else "Data 4mg GLI & 20mg DAP PO",
                color=self.colors[intervention],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Kasichayanula2011c, output_dir=Kasichayanula2011c.__name__)
