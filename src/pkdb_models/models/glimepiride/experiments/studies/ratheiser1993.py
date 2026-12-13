"""Simulation experiment of the study Ratheiser1993."""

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
from sbmlsim.simulation import Change, Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class Ratheiser1993(GlimepirideSimulationExperiment):
    """Simulation experiment of Ratheiser1993.

    Healthy men (n=42, BMI 22.5, body weight not reported) in six subgroups
    of 6 to 12 subjects, each with one intravenous dose of glimepiride (0.25
    to 1.5 mg over 1 min) after an overnight fast. Serum glimepiride is
    reported at 30 and 180 min of every dose (Fig1, mean +- SEM; the text
    gives mean +- SD of the lowest and highest dose). The urinary recovery of
    M1+M2 is one approximate value of all subjects ("about 50 %" of the dose
    within 48 hr), which is mapped once (1.25 mg, as curated) and shown for
    the other doses.
    """

    doses: ClassVar[list[float]] = [0.25, 0.5, 0.75, 1, 1.25, 1.5]
    #: the dose whose urinary recovery is mapped
    urine_dose: ClassVar[float] = 1.25

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # Fig1: the digitized means of 0.5 to 1.25 mg, TabText1: the values of
        # the text of 0.25 and 1.5 mg, Tab1: the urinary recovery
        for fig_id in ["Fig1", "TabText1", "Tab1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if fig_id == "Tab1" and not label.startswith(
                    "glimepiride-M1+glimepiride-M2_urine_"
                ):
                    continue  # the pharmacokinetic parameters
                dset = DataSet.from_df(df_label, self.ureg)
                # unit conversion
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for dose in self.doses:
            # infusion over 1 min; the bodyweight is not reported and not set
            tcsims[self.to_sid(f"iv_gli_{dose}")] = Simulation(
                time_unit="min",
                end=1 + 52 * 60,
                preinit_changes={
                    **self.default_changes(),
                    "Ri_gli": Q(dose, "mg/min"),
                },
                changes=[Change(1, {"Ri_gli": Q(0, "mg/min")})],
            )
        return tcsims

    @staticmethod
    def metadata(tissue: Tissue) -> PKPDMappingMetaData:
        """Metadata of the mappings."""
        return PKPDMappingMetaData(
            tissue=tissue,
            route=Route.IV,
            application_form=ApplicationForm.SOLUTION,
            dosing=Dosing.CONSTANT_INFUSION,  # injection over 1 min
            health=Health.HEALTHY,
            fasting=Fasting.FASTED,  # overnight fasting period of 10 - 12 hours
            coadministration=Coadministration.NONE,
        )

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for dose in self.doses:
            mappings[self.to_sid(f"fm_ratheiser1993_iv_GLI{dose}_gli")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"glimepiride_GLI{dose}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_iv_gli_{dose}"),
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=self.metadata(Tissue.SERUM),
            )
        # one approximate recovery of all subjects without SD, mapped once
        dose = self.urine_dose
        mappings[self.to_sid(f"fm_ratheiser1993_iv_GLI{dose}_m1_m2_urine")] = (
            FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(
                        f"glimepiride-M1+glimepiride-M2_urine_GLI{dose}"
                    ),
                    xid="time",
                    yid="mean",
                    yid_sd=None,
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_iv_gli_{dose}"),
                    xid="time",
                    yid="Aurine_gli_m1_m2",
                ),
                metadata=self.metadata(Tissue.URINE),
            )
        )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1_Tab1",
            num_rows=1,
            num_cols=2,
            name=f"{self.__class__.__name__} (Healthy)",
            # the panels share their simulations: one legend right of the row
            settings={"legend_scope": "row"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_m2_urine, unit=self.unit_m1_m2_urine)

        plots[0].set_xaxis(self.label_time, unit=self.unit_time, min=-0.5, max=10)

        for dose in self.doses:
            # Plot 0: Serum concentrations
            plots[0].add_data(
                task=self.to_sid(f"task_iv_gli_{dose}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim {dose} mg IV",
                color=self.dose_colors[dose],
            )
            plots[0].add_data(
                dataset=self.to_sid(f"glimepiride_GLI{dose}"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data serum {dose} mg IV",
                color=self.dose_colors[dose],
                linestyle="",
            )

            # Plot 1: Urine amounts
            plots[1].add_data(
                task=self.to_sid(f"task_iv_gli_{dose}"),
                xid="time",
                yid="Aurine_gli_m1_m2",
                label=f"Sim {dose} mg IV",
                color=self.dose_colors[dose],
            )
            plots[1].add_data(
                dataset=self.to_sid(f"glimepiride-M1+glimepiride-M2_urine_GLI{dose}"),
                xid="time",
                yid="mean",
                count="count",
                label=f"Data urine {dose} mg IV",
                color=self.dose_colors[dose],
                linestyle="",
            )

        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Ratheiser1993, output_dir=Ratheiser1993.__name__)
