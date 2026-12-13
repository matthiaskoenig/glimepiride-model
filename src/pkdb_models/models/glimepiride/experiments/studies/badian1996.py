"""Simulation experiment of the study Badian1996."""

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


class Badian1996(GlimepirideSimulationExperiment):
    """Simulation experiment of Badian1996.

    1.5 mg of the metabolite M1 (hydroxy-glimepiride) as an injection over
    1 min in 12 healthy men, after a 12 hr fast, no food until 10 hr. Serum
    from 5 min to 6 hr (Fig2; the times are the protocol times of the
    samples, the digitized times were shifted by a few minutes), M1 and M2 in
    urine to 48 hr in mg of the metabolite (Fig3). M1+M2 in urine (Fig4) is
    the sum of M1 and M2 of Fig3 in µmole of the M1 dose (recovery x 1.5 mg /
    Mr(M1)).
    """

    bodyweight = 75.0  # [kg] "mean weight was 75 kg (69-85)"

    #: observable: (data label, key of the mapping)
    info: ClassVar[dict[str, tuple[str, str]]] = {
        # Fig2
        "Carm_gli_m1": ("glimepiride-M1", "m1"),
        "Carm_gli_m2": ("glimepiride-M2", "m2"),
        # Fig3
        "Aurine_gli_m1": ("glimepiride-M1_urine", "urine_m1"),
        "Aurine_gli_m2": ("glimepiride-M2_urine", "urine_m2"),
        # Fig4
        "Aurine_gli_m1_m2": ("glimepiride-M1+M2_urine", "urine_m1_m2"),
    }
    panels: ClassVar[dict[str, int]] = {
        "Carm_gli_m1": 0,
        "Carm_gli_m2": 1,
        "Aurine_gli_m1": 2,
        "Aurine_gli_m2": 2,
        "Aurine_gli_m1_m2": 2,
    }
    colors: ClassVar[dict[str, str]] = {
        "Carm_gli_m1": "tab:blue",
        "Carm_gli_m2": "tab:orange",
        "Aurine_gli_m1": "tab:blue",
        "Aurine_gli_m2": "tab:orange",
        "Aurine_gli_m1_m2": "black",
    }
    legend_suffixes: ClassVar[dict[str, str]] = {
        "Carm_gli_m1": "",
        "Carm_gli_m2": "",
        "Aurine_gli_m1": " M1",
        "Aurine_gli_m2": " M2",
        "Aurine_gli_m1_m2": " M1+M2",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # molecular weight of the data by name, M1+M2 in urine is in µmole
        molecular_weights = {
            "glimepiride-M1": self.Mr["gli_m1"],
            "glimepiride-M2": self.Mr["gli_m2"],
            "glimepiride-M1_urine": self.Mr["gli_m1"],
            "glimepiride-M2_urine": self.Mr["gli_m2"],
        }
        for fig_id in ["Fig2", "Fig3", "Fig4"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if (
                    label not in molecular_weights
                    and label != "glimepiride-M1+M2_urine"
                ):
                    continue  # M1+M2 in serum (computed) and the recovery
                dset = DataSet.from_df(df_label, self.ureg)
                if label in molecular_weights:
                    dset.unit_conversion("mean", 1 / molecular_weights[label])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        # injection over 1 min
        simulations["iv_m1_1p5"] = Simulation(
            time_unit="min",
            end=1 + 49 * 60,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "Ri_gli_m1": Q(1.5, "mg/min"),
            },
            changes=[Change(1, {"Ri_gli_m1": Q(0, "mg/min")})],
        )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, (name, key) in self.info.items():
            tissue = Tissue.URINE if "urine" in name else Tissue.SERUM
            mappings[f"fm_badian1996_iv_m1_{key}"] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(name),
                    xid="time",
                    yid="mean",
                    count="count",
                ),
                observable=FitData(self, task="task_iv_m1_1p5", xid="time", yid=sid),
                metadata=PKPDMappingMetaData(
                    tissue=tissue,
                    route=Route.IV,
                    application_form=ApplicationForm.SOLUTION,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.FASTED,  # 12 hr fast, meal 10 hr after the dose
                    coadministration=Coadministration.NONE,
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig2_Fig3_Fig4",
            num_cols=3,
            num_rows=1,
            name=f"{self.__class__.__name__} (Healthy)",
            settings={"legend_position": "outside"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-0.5), legend=True
        )
        plots[0].set_yaxis(self.label_m1_serum, unit=self.unit_m1)
        plots[1].set_yaxis(self.label_m2_serum, unit=self.unit_m2)
        plots[2].set_yaxis("M1, M2, M1+M2 Urine", unit=self.unit_m1_m2_urine)
        plots[0].set_xaxis(self.label_time, unit=self.unit_time, min=-0.5, max=10)
        plots[1].set_xaxis(self.label_time, unit=self.unit_time, min=-0.5, max=13)

        for sid, (name, _) in self.info.items():
            plot = plots[self.panels[sid]]
            color = self.colors[sid]
            label = self.legend_suffixes[sid]
            plot.add_data(
                task="task_iv_m1_1p5",
                xid="time",
                yid=sid,
                label=f"Sim 1.5mg M1 IV{label}",
                color=color,
            )
            plot.add_data(
                dataset=self.to_sid(name),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data 1.5mg M1 IV{label}",
                color=color,
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Badian1996, output_dir=Badian1996.__name__)
