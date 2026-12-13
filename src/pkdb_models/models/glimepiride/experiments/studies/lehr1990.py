"""Simulation experiment of the study Lehr1990."""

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


class Lehr1990(GlimepirideSimulationExperiment):
    """Simulation experiment of Lehr1990.

    An HPLC method with its application to one subject (the study of Gries
    and Koschinsky): single oral dose of 3 mg glimepiride, serum glimepiride,
    M1 and M2 to 8 hr. The M1+M2 series is the sum of the M1 and M2 points
    (at the times of M2), the same measurements again. The data are of one
    subject (`value`). The urinary recovery of the text (37.9 % of the dose
    as M1+M2 within 24 hr, TabText1) is not mapped.
    """

    info: ClassVar[dict[str, str]] = {
        "gli": "glimepiride",
        "m1": "glimepiride-M1",
        "m2": "glimepiride-M2",
        "m1_m2": "M1+M2",
    }
    interventions: ClassVar[list[str]] = ["GLI3"]

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # Map label prefixes to Mr
        conversion_map = {
            "glimepiride_": self.Mr["gli"],
            "glimepiride-M1": self.Mr["gli_m1"],
            "glimepiride-M2": self.Mr["gli_m2"],
        }
        for fig_id in ["Fig4"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                dset = DataSet.from_df(df_label, self.ureg)
                for prefix, mr in conversion_map.items():
                    if label.startswith(prefix):
                        dset.unit_conversion("value", 1 / mr)
                        break
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        simulations = {}
        simulations["po_gli3"] = Simulation(
            time_unit="hr",
            end=15,
            preinit_changes={
                **self.default_changes(),
                "PODOSE_gli": Q(3, "mg"),
            },
        )
        return simulations

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for intervention in self.interventions:
                mappings[self.to_sid(f"fm_lehr1990_po_{intervention}_{sid}")] = (
                    FitMapping(
                        self,
                        reference=FitData(
                            self,
                            dataset=self.to_sid(f"{name}_{intervention}"),
                            xid="time",
                            yid="value",
                            count="count",
                        ),
                        observable=FitData(
                            self,
                            task="task_po_gli3",
                            xid="time",
                            yid=self.plasma_id(sid),
                        ),
                        metadata=PKPDMappingMetaData(
                            tissue=Tissue.SERUM,
                            route=Route.PO,
                            application_form=ApplicationForm.TABLET,
                            dosing=Dosing.SINGLE,
                            health=Health.HEALTHY,
                            fasting=Fasting.NR,
                            coadministration=Coadministration.NONE,
                        ),
                    )
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig4",
            num_rows=1,
            num_cols=4,
            name=f"{self.__class__.__name__} (Healthy)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots[1].set_yaxis(self.label_m1_serum, unit=self.unit_m1)
        plots[2].set_yaxis(self.label_m2_serum, unit=self.unit_m2)
        plots[3].set_yaxis(self.label_m1_m2_serum, unit=self.unit_m1_m2)

        for intervention in self.interventions:
            for k, (sid, name) in enumerate(self.info.items()):
                # Simulation data
                plots[k].add_data(
                    task="task_po_gli3",
                    xid="time",
                    yid=self.plasma_id(sid),
                    label="Sim 3mg PO",
                    color="black",
                )
                # Experimental data
                plots[k].add_data(
                    dataset=self.to_sid(f"{name}_{intervention}"),
                    xid="time",
                    yid="value",
                    count="count",
                    label="Data 3mg PO",
                    color="black",
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Lehr1990, output_dir=Lehr1990.__name__)
