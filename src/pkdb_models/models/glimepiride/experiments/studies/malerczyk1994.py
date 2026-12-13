"""Simulation experiment of the study Malerczyk1994."""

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


class Malerczyk1994(GlimepirideSimulationExperiment):
    """Simulation experiment of Malerczyk1994.

    12 healthy white men, single doses of 1, 2, 4 and 8 mg (crossover) after a
    12 hr fast, the first carbohydrate meal 2 hr after the dose. Serum
    glimepiride to 36 hr and the urinary recovery of M1+M2 to 48 hr (Fig2, in
    glimepiride equivalents). The means of the amounts of M1+M2 in the urine
    at 48 hr (Fig6) are the last points of Fig2 again, computed from the
    digitized individual points.
    """

    bodyweight = 78.0  # "mean weight 78 kg (64-98)"
    doses: ClassVar[list[int]] = [1, 2, 4, 8]
    info: ClassVar[dict[str, str]] = {
        "gli": "glimepiride",
        "m1_m2": "M1+M2",
        # the means of the individual amounts at 48 hr (Fig6)
        "mean_m1_m2": "cumulative_amount_glimepiride_M1_glimepiride_M2_urine",
    }
    interventions: ClassVar[list[str]] = ["GLI1", "GLI2", "GLI4", "GLI8"]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1", "Fig2", "Fig6"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if fig_id == "Fig6" and not label.endswith("_all"):
                    continue  # the individual amounts
                dset = DataSet.from_df(df_label, self.ureg)
                # unit conversion
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                if fig_id == "Fig6":
                    dset.unit_conversion("mean", 1 / self.Mr["gli_m1_m2"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for dose in self.doses:
            tcsims[self.to_sid(f"po_gli{dose}")] = Simulation(
                time_unit="hr",
                end=50,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(dose, "mg"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for dose in self.doses:
                if sid == "gli":
                    observable_yid = self.plasma_id(sid)
                    tissue = Tissue.SERUM
                    dataset_label = f"{name}_GLI{dose}"
                elif sid == "m1_m2":
                    observable_yid = "Aurine_gli_m1_m2"
                    tissue = Tissue.URINE
                    dataset_label = f"{name}_GLI{dose}"
                elif sid == "mean_m1_m2":
                    observable_yid = "Aurine_gli_m1_m2"
                    tissue = Tissue.URINE
                    dataset_label = f"{name}_GLI{dose}_all"
                else:
                    continue

                key = self.to_sid(f"fm_malerczyk1994_po_GLI{dose}_{sid}")
                mappings[key] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(dataset_label),
                        xid="time",
                        yid="mean",
                        yid_sd="mean_sd" if sid == "mean_m1_m2" else None,
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task=self.to_sid(f"task_po_gli{dose}"),
                        xid="time",
                        yid=observable_yid,
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=tissue,
                        route=Route.PO,
                        application_form=ApplicationForm.TABLET,
                        dosing=Dosing.SINGLE,
                        health=Health.HEALTHY,
                        # 12 hr overnight fast, first meal 2 hr after the dose
                        fasting=Fasting.FASTED,
                        coadministration=Coadministration.NONE,
                    ),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1_Fig2",
            num_rows=1,
            num_cols=2,
            name=f"{self.__class__.__name__} (Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_m2_urine, unit=self.unit_m1_m2_urine)

        plots[0].set_xaxis(self.label_time, unit=self.unit_time, max=37)

        for dose in self.doses:
            plots[0].add_data(
                task=self.to_sid(f"task_po_gli{dose}"),
                xid="time",
                yid="Carm_gli",
                label=f"Sim {dose}mg PO",
                color=self.dose_colors[dose],
            )
            plots[0].add_data(
                dataset=self.to_sid(f"glimepiride_GLI{dose}"),
                xid="time",
                yid="mean",
                yid_sd=None,
                count="count",
                label=f"Data {dose}mg PO",
                color=self.dose_colors[dose],
            )

            plots[1].add_data(
                task=self.to_sid(f"task_po_gli{dose}"),
                xid="time",
                yid="Aurine_gli_m1_m2",
                label=f"Sim {dose}mg PO",
                color=self.dose_colors[dose],
            )
            plots[1].add_data(
                dataset=self.to_sid(f"M1+M2_GLI{dose}"),
                xid="time",
                yid="mean",
                yid_sd=None,
                count="count",
                label=f"Data {dose}mg PO",
                color=self.dose_colors[dose],
            )
            plots[1].add_data(
                dataset=self.to_sid(f"{self.info['mean_m1_m2']}_GLI{dose}_all"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=None,
                color=self.dose_colors[dose],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Malerczyk1994, output_dir=Malerczyk1994.__name__)
