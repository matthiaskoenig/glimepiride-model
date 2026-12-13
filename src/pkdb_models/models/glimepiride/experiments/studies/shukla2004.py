"""Simulation experiment of the study Shukla2004."""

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
from sbmlsim.plot import Axis, Figure, Plot
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
    map_color,
)


def _bodyweight_colors(
    bodyweights: dict[str, float],
) -> dict[str, str]:
    """Colors of the groups, consistent with the bodyweight scan (45-170 kg).

    The colors are hex strings, which the bands of a run over the draws of the
    fitted parameters take as well.
    """
    bw_min, bw_max = 45.0, 170.0
    return {
        group: map_color(
            ["#F5C6D0", "#BB4681", "#601038"], (bw - bw_min) / (bw_max - bw_min)
        )
        for group, bw in bodyweights.items()
    }


class Shukla2004(GlimepirideSimulationExperiment):
    """Simulation experiment of Shukla2004.

    Single dose of 8 mg glimepiride (two 4 mg tablets) in patients with type 2
    diabetes of normal weight (n=14, 72.2 kg) and morbid obesity (n=14, 130.0
    kg) after an overnight fast of at least 8 hr; water only for 4 hr, food
    from lunch on. Serum glimepiride, M1 and M2 to 24 hr (Fig1, mean) and the
    cumulative urinary excretion of M1 and M2 (Fig2, metabolite mass in ug;
    the 24 hr values with SD of Table 2).

    The M1+M2 data (serum in nmol/l, urine) are the sums of the M1 and M2 data
    of the same subjects (aggregates, not fitted). The urinary M1+M2 is
    computed here as the sum of the amounts of M1 and M2. Each group has 7
    men and 7 women, no majority of women: the male build of the model
    (`sex`).
    """

    # bodyweight of the groups, `bodyweights` of the base class are the
    # bodyweights of the bodyweight scan
    group_bodyweights: ClassVar[dict[str, float]] = {
        "normal": 72.2,  # [kg]
        "obese": 130.0,  # [kg]
    }
    groups: ClassVar[list[str]] = list(group_bodyweights)
    group_health: ClassVar[dict[str, Health]] = {
        "normal": Health.T2DM,
        # the vocabulary has no type 2 diabetes with obesity, the question of
        # the group is the body weight
        "obese": Health.OBESE,
    }
    group_colors: ClassVar[dict[str, str]] = _bodyweight_colors(group_bodyweights)

    #: observable: (dataset label, key of the mapping)
    info: ClassVar[dict[str, tuple[str, str]]] = {
        "Carm_gli": ("glimepiride", "gli"),
        "Carm_gli_m1": ("glimepiride-M1", "m1"),
        "Carm_gli_m2": ("glimepiride-M2", "m2"),
        "Carm_gli_m1_m2": ("M1+M2", "m1_m2"),
        "Aurine_gli_m1": ("glimepiride-M1_amount", "m1_urine"),
        "Aurine_gli_m2": ("glimepiride-M2_amount", "m2_urine"),
        "Aurine_gli_m1_m2": ("M1+M2_amount", "m1_m2_urine"),
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1", "Fig2"]:
            df = self.load_dataframe(fig_id)
            if fig_id == "Fig2":
                df = self._urine_m1_m2(df)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                if label.startswith("glimepiride-M1"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli_m1"])
                elif label.startswith("glimepiride-M2"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli_m2"])
                elif label.startswith("glimepiride_"):
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                # M1+M2: serum in nmol/l, urine in umole
                dsets[self.to_sid(label)] = dset
        return dsets

    def _urine_m1_m2(self, df: pd.DataFrame) -> pd.DataFrame:
        """Urinary M1+M2 as the sum of the amounts of M1 and M2 [umole].

        The curated M1+M2 is the sum of the masses, which has no molecular
        weight.
        """
        mw = {
            "glimepiride-M1_amount": self.Mr["gli_m1"].to("g/mole").magnitude,
            "glimepiride-M2_amount": self.Mr["gli_m2"].to("g/mole").magnitude,
        }
        df = df[~df["label"].str.startswith("M1+M2_amount")].copy()
        sums = []
        for group in self.groups:
            parts = []
            for label, mr in mw.items():
                part = df[df["label"] == f"{label}_{group}"]
                assert (part["unit"] == "µg").all()
                parts.append(part.set_index("time")["mean"] / mr)  # [umole]
            df_sum = df[df["label"] == f"glimepiride-M1_amount_{group}"].copy()
            df_sum["mean"] = (parts[0] + parts[1]).to_numpy()
            # no spread of the sum: neither the SD nor the SE of M1
            df_sum[["sd", "se", "cv"]] = np.nan
            df_sum["substance"] = "glimepiride-M1+glimepiride-M2"
            df_sum["label"] = f"M1+M2_amount_{group}"
            df_sum["unit"] = "µmole"
            sums.append(df_sum)
        return pd.concat([df, *sums], ignore_index=True)

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for group in self.groups:
            tcsims[self.to_sid(f"GLI8_{group}")] = Simulation(
                time_unit="hr",
                end=25,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.group_bodyweights[group], "kg"),
                    "PODOSE_gli": Q(8.0, "mg"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for group in self.groups:
            for sid, (name, key) in self.info.items():
                urine = sid.startswith("Aurine")
                tissue = Tissue.URINE if urine else Tissue.SERUM
                mappings[self.to_sid(f"fm_shukla2004_{key}_{group}")] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"{name}_{group}"),
                        xid="time",
                        yid="mean",
                        yid_sd="mean_sd" if urine else None,
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task=self.to_sid(f"task_GLI8_{group}"),
                        xid="time",
                        yid=sid,
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=tissue,
                        route=Route.PO,
                        application_form=ApplicationForm.TABLET,
                        dosing=Dosing.SINGLE,
                        health=self.group_health[group],
                        # overnight fast, water only for 4 hr, first meal lunch
                        fasting=Fasting.FASTED,
                        coadministration=Coadministration.NONE,
                    ),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        return {
            **self.figure_serum(),
            **self.figure_urine(),
        }

    def figure_serum(self) -> dict[str, Figure]:
        """Serum glimepiride, M1, M2 and M1+M2 in normal and obese patients."""
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            num_cols=4,
            name=f"{self.__class__.__name__} (Serum, Bodyweight)",
            # the panels share their curves: one legend right of the row
            settings={"legend_scope": "row"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, self.unit_gli)
        plots[1].set_yaxis(self.label_m1_serum, self.unit_m1)
        plots[2].set_yaxis(self.label_m2_serum, self.unit_m2)
        plots[3].set_yaxis(self.label_m1_m2_serum, self.unit_m1_m2)
        serum = [(sid, v[0]) for sid, v in self.info.items() if sid.startswith("Carm_")]
        for k, (sid, name) in enumerate(serum):
            self._add_group_data(plots[k], sid, name, yid_sd=None)
        return self.figures_by_sid(fig)

    def figure_urine(self) -> dict[str, Figure]:
        """Urinary excretion of M1, M2 and M1+M2 in normal and obese patients."""
        fig = Figure(
            experiment=self,
            sid="Fig2",
            num_rows=1,
            num_cols=3,
            name=f"{self.__class__.__name__} (Urine, Bodyweight)",
            settings={"legend_scope": "row"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_m1_urine, self.unit_m1_urine)
        plots[1].set_yaxis(self.label_m2_urine, self.unit_m2_urine)
        plots[2].set_yaxis(self.label_m1_m2_urine, self.unit_m1_m2_urine)
        urine = [(sid, v[0]) for sid, v in self.info.items() if sid.startswith("A")]
        for k, (sid, name) in enumerate(urine):
            self._add_group_data(plots[k], sid, name, yid_sd="mean_sd")
        return self.figures_by_sid(fig)

    def _add_group_data(
        self, plot: Plot, sid: str, name: str, yid_sd: str | None
    ) -> None:
        """Add the simulations and the data of both groups to a plot."""
        for group in self.groups:
            bw = self.group_bodyweights[group]
            plot.add_data(
                task=self.to_sid(f"task_GLI8_{group}"),
                xid="time",
                yid=sid,
                label=f"Sim 8mg PO ({group}, {bw} kg)",
                color=self.group_colors[group],
            )
            plot.add_data(
                dataset=self.to_sid(f"{name}_{group}"),
                xid="time",
                yid="mean",
                yid_sd=yid_sd,
                count="count",
                label=f"Data 8mg PO ({group})",
                color=self.group_colors[group],
            )


if __name__ == "__main__":
    MODEL.run_experiments(Shukla2004, output_dir=Shukla2004.__name__)
