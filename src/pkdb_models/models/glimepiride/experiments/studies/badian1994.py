"""Simulation experiment of the study Badian1994."""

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


class Badian1994(GlimepirideSimulationExperiment):
    """Simulation experiment of Badian1994.

    Absolute bioavailability: 1 mg glimepiride as a tablet and as an injection
    over 1 min in 12 healthy men (crossover), after a 12 hr fast, no food until
    10 hr. Serum from 5 min (injection) or 15 min (tablet) to 12 hr, urine to
    48 hr. The times of Fig1 are the protocol times of the samples (the
    digitized times were shifted by a few minutes, the first sample of the
    injection is at 5 min, not at 0). M1+M2 in serum is no published curve
    but the sum of the M1 and M2 curves (nmol/ml); M1+M2 in urine (Fig2) is
    in mg glimepiride equivalents (recovery x 1 mg), M1 and M2 in urine
    (Tab2) in mg of the metabolite.
    """

    bodyweight = 78.0  # [kg] "mean weight 78kg (72-88)"

    #: observable: (data label, key of the mapping)
    info: ClassVar[dict[str, tuple[str, str]]] = {
        "Carm_gli": ("glimepiride", "gli"),
        "Carm_gli_m1": ("glimepiride-M1", "m1"),
        "Carm_gli_m2": ("glimepiride-M2", "m2"),
        "Carm_gli_m1_m2": ("M1+M2", "m1_m2"),
        "Aurine_gli_m1": ("glimepiride_urine-M1", "urine_m1"),
        "Aurine_gli_m2": ("glimepiride_urine-M2", "urine_m2"),
        "Aurine_gli_m1_m2": ("glimepiride_urine-M1+M2", "urine_m1_m2"),
    }
    routes: ClassVar[list[str]] = ["po", "iv"]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # molecular weight of the data by name; M1+M2 in serum is in nmol/ml
        # already, M1+M2 in urine in mg glimepiride equivalents
        molecular_weights = {
            "glimepiride": self.Mr["gli"],
            "glimepiride-M1": self.Mr["gli_m1"],
            "glimepiride-M2": self.Mr["gli_m2"],
            "glimepiride_urine-M1": self.Mr["gli_m1"],
            "glimepiride_urine-M2": self.Mr["gli_m2"],
            "glimepiride_urine-M1+M2": self.Mr["gli"],
        }
        for fig_id in ["Fig1", "Fig2", "Tab2"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                name = str(label).rsplit("_", 1)[0]
                if name not in molecular_weights and name != "M1+M2":
                    continue  # the recovery in percent
                dset = DataSet.from_df(df_label, self.ureg)
                if name in molecular_weights:
                    dset.unit_conversion("mean", 1 / molecular_weights[name])
                dsets[self.to_sid(str(label))] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        simulations["GLI1po"] = Simulation(
            time_unit="hr",
            end=49,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "PODOSE_gli": Q(1.0, "mg"),
            },
        )
        # injection over 1 min
        simulations["GLI1iv"] = Simulation(
            time_unit="min",
            end=49 * 60,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "Ri_gli": Q(1.0, "mg/min"),
            },
            changes=[Change(1, {"Ri_gli": Q(0, "mg/min")})],
        )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for route in self.routes:
            for sid, (name, key) in self.info.items():
                tissue = Tissue.URINE if "urine" in name else Tissue.SERUM
                mappings[f"fm_badian1994_{route}_{key}"] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"{name}_GLI1{route}"),
                        xid="time",
                        yid="mean",
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task=f"task_GLI1{route}",
                        xid="time",
                        yid=sid,
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=tissue,
                        route=Route.IV if route == "iv" else Route.PO,
                        application_form=ApplicationForm.SOLUTION
                        if route == "iv"
                        else ApplicationForm.TABLET,
                        dosing=Dosing.SINGLE,
                        health=Health.HEALTHY,
                        fasting=Fasting.FASTED,  # 12 hr fast, meal 10 hr after the dose
                        coadministration=Coadministration.NONE,
                    ),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig_serum = Figure(
            experiment=self,
            sid="Fig1",
            num_cols=4,
            num_rows=1,
            name=f"{self.__class__.__name__} (Serum, Healthy)",
        )
        plots_serum = fig_serum.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-0.5, max=13),
            legend=True,
        )
        plots_serum[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots_serum[1].set_yaxis(self.label_m1_serum, unit=self.unit_m1)
        plots_serum[2].set_yaxis(self.label_m2_serum, unit=self.unit_m2)
        plots_serum[3].set_yaxis(self.label_m1_m2_serum, unit=self.unit_m1_m2)

        fig_urine = Figure(
            experiment=self,
            sid="Fig2",
            num_cols=3,
            num_rows=1,
            name=f"{self.__class__.__name__} (Urine, Healthy)",
        )
        plots_urine = fig_urine.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, max=49), legend=True
        )
        plots_urine[0].set_yaxis(self.label_m1_urine, unit=self.unit_m1_urine)
        plots_urine[1].set_yaxis(self.label_m2_urine, unit=self.unit_m2_urine)
        plots_urine[2].set_yaxis(self.label_m1_m2_urine, unit=self.unit_m1_m2_urine)

        panels = {
            "Carm_gli": plots_serum[0],
            "Carm_gli_m1": plots_serum[1],
            "Carm_gli_m2": plots_serum[2],
            "Carm_gli_m1_m2": plots_serum[3],
            "Aurine_gli_m1": plots_urine[0],
            "Aurine_gli_m2": plots_urine[1],
            "Aurine_gli_m1_m2": plots_urine[2],
        }
        # the amounts of M1 and M2 in urine are at 48 hr only (Tab2)
        amounts = {"Aurine_gli_m1", "Aurine_gli_m2"}
        for route in self.routes:
            color = "tab:blue" if route == "iv" else "black"
            for sid, (name, _) in self.info.items():
                panels[sid].add_data(
                    task=f"task_GLI1{route}",
                    xid="time",
                    yid=sid,
                    label=f"Sim 1mg {route.upper()}",
                    color=color,
                )
                panels[sid].add_data(
                    dataset=self.to_sid(f"{name}_GLI1{route}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd" if sid in amounts else None,
                    count="count",
                    label=f"Data 1mg {route.upper()}",
                    color=color,
                    linestyle="" if sid in amounts else "--",
                )
        return self.figures_by_sid(fig_serum, fig_urine)


if __name__ == "__main__":
    MODEL.run_experiments(Badian1994, output_dir=Badian1994.__name__)
