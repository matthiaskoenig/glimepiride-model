"""Simulation experiment of the study FDA1995."""

from collections.abc import Sequence
from typing import ClassVar, override

import numpy as np
import pandas as pd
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


class FDA1995(GlimepirideSimulationExperiment):
    """Simulation experiment of FDA1995 (FDA review of the Amaryl NDA).

    Fig1 and Fig2 are the trial HOE490/1/A/114 of Badian1994 (1 mg tablet and
    injection over 1 min in 12 healthy men, 12 hr fast, serum and urine), a
    second digitization of the same means (M1+M2 in serum is the sum of the M1
    and M2 curves in nmol/ml, M1+M2 in urine in mg glimepiride equivalents).
    The times of Fig1 are digitized, up to 0.1 hr before the samples; the
    sampling schedule is not in the review, the points are moved to the
    protocol times of Badian1994 (`sampling_times`). The two IV points of
    183 ng/ml at 0.24 and 0.26 hr are the samples at 0.25 and 0.33 hr of
    Badian1994 (192 and 183 ng/ml). Tab3 is the 14C pilot study
    1/ZA/101: about 1.0 mg 14C-glimepiride in capsules in 3 healthy
    volunteers, fasting not reported, the feces of 7 days as glimepiride
    equivalents (midpoints of the reported ranges): parent drug 1-2 % of the
    dose, M2 45-50 % and M1 more than 20 % of the fecal radioactivity.
    """

    bodyweight = 78.0  # [kg] Badian1994: "mean weight 78kg (72-88)"

    #: observable: (data label, key of the mapping)
    info: ClassVar[dict[str, tuple[str, str]]] = {
        # Fig1 (serum)
        "Carm_gli": ("glimepiride", "gli"),
        "Carm_gli_m1": ("glimepiride-M1", "m1"),
        "Carm_gli_m2": ("glimepiride-M2", "m2"),
        "Carm_gli_m1_m2": ("M1+M2", "m1_m2"),
        # Fig2 (urine)
        "Aurine_gli_m1_m2": ("urine_M1+M2", "urine_m1_m2"),
    }
    info_feces: ClassVar[dict[str, tuple[str, str]]] = {
        # Tab3 (feces, capsule)
        "Afeces_gli": ("feces_glimepiride", "feces_gli"),
        "Afeces_gli_m1": ("feces_glimepiride-M1", "feces_m1"),
        "Afeces_gli_m2": ("feces_glimepiride-M2", "feces_m2"),
        "Afeces_gli_m1_m2": ("feces_M1+M2", "feces_m1_m2"),
    }
    colors: ClassVar[dict[str, str]] = {
        "iv": "tab:blue",
        "po": "black",
    }
    #: the sampling times of Fig1 [hr], the protocol of Badian1994
    times: ClassVar[list[float]] = [
        5 / 60,
        10 / 60,
        15 / 60,
        20 / 60,
        30 / 60,
        40 / 60,
        50 / 60,
        1.0,
        1.25,
        1.5,
        1.75,
        2.0,
        2.5,
        3.0,
        4.0,
        5.0,
        6.0,
        7.0,
        8.0,
        9.0,
        10.0,
        11.0,
        12.0,
        24.0,
    ]

    @staticmethod
    def sampling_times(df: pd.DataFrame, times: Sequence[float]) -> pd.DataFrame:
        """Move the digitized times of the curves to the sampling times.

        Within a curve (`label`) the points keep their order and go to distinct
        sampling times, the assignment with the least total shift.

        Args:
            df: the data of the curves, with the columns `time` and `label`.
            times: the sampling times in the time unit of the data.

        Returns:
            A copy of the data with the sampling times, sorted by time within a
            curve.

        Raises:
            ValueError: if a curve has more points than sampling times.
        """
        samples = np.sort(np.asarray(times, dtype=float))
        df = df.sort_values(["label", "time"]).copy()
        for curve, df_curve in df.groupby("label"):
            points = df_curve["time"].to_numpy(dtype=float)
            n, m = len(points), len(samples)
            if n > m:
                raise ValueError(f"'{curve}' has {n} points for {m} sampling times.")
            # cost[i, j]: the least shift of the points 0..i with point i at sample j
            shift = np.abs(points[:, None] - samples[None, :])
            cost = np.full((n, m), np.inf)
            cost[0] = shift[0]
            for i in range(1, n):
                cost[i, 1:] = np.minimum.accumulate(cost[i - 1])[:-1] + shift[i, 1:]
            assigned = np.empty(n, dtype=int)
            j = int(np.argmin(cost[-1]))
            for i in range(n - 1, -1, -1):
                assigned[i] = j
                if i:
                    j = int(np.argmin(cost[i - 1, :j]))
            df.loc[df_curve.index, "time"] = samples[assigned]
        return df

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # molecular weight of the data by name: the amounts in urine and feces
        # are glimepiride equivalents (recovery x dose), M1+M2 in serum is in
        # nmol/ml
        molecular_weights = {
            "glimepiride": self.Mr["gli"],
            "glimepiride-M1": self.Mr["gli_m1"],
            "glimepiride-M2": self.Mr["gli_m2"],
            "urine_M1+M2": self.Mr["gli"],
            "feces_glimepiride": self.Mr["gli"],
            "feces_glimepiride-M1": self.Mr["gli"],
            "feces_glimepiride-M2": self.Mr["gli"],
            "feces_M1+M2": self.Mr["gli"],
        }
        for fig_id in ["Fig1", "Fig2", "Tab3"]:
            df = self.load_dataframe(fig_id)
            if fig_id == "Fig1":
                df = self.sampling_times(df, self.times)
            for label, df_label in df.groupby("label"):
                name = str(label).rsplit("_", 1)[0]
                if name not in molecular_weights and name != "M1+M2":
                    continue  # the recovery in percent, the urine of Tab3
                dset = DataSet.from_df(df_label, self.ureg)
                if name in molecular_weights:
                    dset.unit_conversion("mean", 1 / molecular_weights[name])
                dsets[self.to_sid(str(label))] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        po_sim = Simulation(
            time_unit="hr",
            end=49,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "PODOSE_gli": Q(1.0, "mg"),
            },
        )
        # injection over 1 min
        iv_sim = Simulation(
            time_unit="min",
            end=49 * 60,
            preinit_changes={
                **self.default_changes(),
                "BW": Q(self.bodyweight, "kg"),
                "Ri_gli": Q(1.0, "mg/min"),
            },
            changes=[Change(1, {"Ri_gli": Q(0.0, "mg/min")})],
        )
        # 14C pilot study: about 1.0 mg in capsules, body weight not reported
        capsule_sim = Simulation(
            time_unit="hr",
            end=170,
            preinit_changes={
                **self.default_changes(),
                "PODOSE_gli": Q(1.0, "mg"),
            },
        )
        return {"GLI1_po": po_sim, "GLI1_iv": iv_sim, "GLI1_capsule": capsule_sim}

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for route in self.colors:
            for sid, (name, key) in self.info.items():
                tissue = Tissue.URINE if "urine" in name else Tissue.SERUM
                mappings[f"fm_fda1995_{route}_{key}"] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"{name}_GLI1{route}"),
                        xid="time",
                        yid="mean",
                        count="count",
                    ),
                    observable=FitData(
                        self, task=f"task_GLI1_{route}", xid="time", yid=sid
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=tissue,
                        route=Route(route),
                        application_form=ApplicationForm.TABLET
                        if route == "po"
                        else ApplicationForm.SOLUTION,
                        dosing=Dosing.SINGLE,
                        health=Health.HEALTHY,
                        fasting=Fasting.FASTED,  # Badian1994: 12 hr fast
                        coadministration=Coadministration.NONE,
                    ),
                )
        for sid, (name, key) in self.info_feces.items():
            mappings[f"fm_fda1995_capsule_{key}"] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"{name}_GLI1po"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(self, task="task_GLI1_capsule", xid="time", yid=sid),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.FECES,
                    route=Route.PO,
                    application_form=ApplicationForm.CAPSULE,
                    dosing=Dosing.SINGLE,
                    health=Health.HEALTHY,
                    fasting=Fasting.NR,
                    coadministration=Coadministration.NONE,
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        return {
            **self.fig1(),
            **self.fig2(),
            **self.tab3(),
        }

    def fig1(self) -> dict[str, Figure]:
        """Figure of the serum concentrations (Fig1)."""
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            num_cols=4,
            name=f"{self.__class__.__name__} (Serum, Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-0.5, max=25),
            legend=True,
        )
        plots[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_serum, unit=self.unit_m1)
        plots[2].set_yaxis(self.label_m2_serum, unit=self.unit_m2)
        plots[3].set_yaxis(self.label_m1_m2_serum, unit=self.unit_m1_m2)

        for route, color in self.colors.items():
            for k, substance in enumerate(["gli", "m1", "m2", "m1_m2"]):
                sid = self.plasma_id(substance)
                name = self.info[sid][0]
                plots[k].add_data(
                    task=f"task_GLI1_{route}",
                    xid="time",
                    yid=sid,
                    label=f"Sim 1mg {route.upper()}",
                    color=color,
                )
                plots[k].add_data(
                    dataset=self.to_sid(f"{name}_GLI1{route}"),
                    xid="time",
                    yid="mean",
                    count="count",
                    label=f"Data 1mg {route.upper()}",
                    color=color,
                )

        return self.figures_by_sid(fig)

    def fig2(self) -> dict[str, Figure]:
        """Figure of the urinary excretion of M1+M2 (Fig2)."""
        fig = Figure(
            experiment=self,
            sid="Fig2",
            name=f"{self.__class__.__name__} (Urine, Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-0.5, max=49),
            yaxis=Axis(self.label_m1_m2_urine, unit=self.unit_m1_m2_urine),
            legend=True,
        )

        for route, color in self.colors.items():
            plots[0].add_data(
                task=f"task_GLI1_{route}",
                xid="time",
                yid="Aurine_gli_m1_m2",
                label=f"Sim 1mg {route.upper()}",
                color=color,
            )
            plots[0].add_data(
                dataset=self.to_sid(f"urine_M1+M2_GLI1{route}"),
                xid="time",
                yid="mean",
                count="count",
                label=f"Data 1mg {route.upper()}",
                color=color,
            )
        return self.figures_by_sid(fig)

    def tab3(self) -> dict[str, Figure]:
        """Figure of the fecal excretion of glimepiride, M1, M2 and M1+M2 (Tab3)."""
        fig = Figure(
            experiment=self,
            sid="Tab3",
            num_rows=1,
            name=f"{self.__class__.__name__} (Feces, Healthy, 14C capsule)",
            settings={"legend_position": "outside"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time, min=-0.5), legend=True
        )
        plots[0].set_yaxis("Excretion Feces", unit=self.unit_gli_feces)
        colors = {
            "gli": "black",
            "m1": "#018571",
            "m2": "#dfc27d",
            "m1_m2": "tab:brown",
        }
        for substance, color in colors.items():
            sid = f"Afeces_{self.substance_ids[substance]}"
            name = self.info_feces[sid][0]
            label = "M1+M2" if substance == "m1_m2" else substance.upper()
            plots[0].add_data(
                task="task_GLI1_capsule",
                xid="time",
                yid=sid,
                label=f"Sim 1mg PO {label}",
                color=color,
            )
            plots[0].add_data(
                dataset=self.to_sid(f"{name}_GLI1po"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data 1mg PO {label}",
                color=color,
                linestyle="",
            )

        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(FDA1995, output_dir=FDA1995.__name__)
