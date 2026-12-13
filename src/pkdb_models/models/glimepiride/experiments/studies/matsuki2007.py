"""Simulation experiment of the study Matsuki2007."""

from typing import ClassVar, override

from pkpdsim.metadata import (
    ApplicationForm,
    Coadministration,
    Dosing,
    Fasting,
    Genotype,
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


class Matsuki2007(GlimepirideSimulationExperiment):
    """Simulation experiment of Matsuki2007.

    8 Japanese patients with type 2 diabetes (6 men, 2 women, 63.5 years,
    BMI 22.9), crossover of 4 weeks each: 2 mg once daily before breakfast
    (8:00) or 1 mg twice daily before breakfast and dinner (8:00 and 18:00).
    Serum glimepiride over 24 hr on the last day (14 samples at 8:00, 8:30,
    9, 10, 11, 12, 14, 16, 18, 18:30, 19, 20, 22 and 8:00). The regimens are
    simulated for 7 days, the time is relative to the morning dose of day 7.
    Most patients are men: the male build of the model (`sex`).
    """

    # not reported: BMI 22.9 kg/m^2 at a height of about 1.61 m (6 men,
    # 2 women of 63 years, Japanese) is about 60 kg
    bodyweight = 60.0
    info: ClassVar[dict[str, str]] = {"gli": "glimepiride"}

    # dose [mg] and the times of the doses [hr] of a day
    regimens: ClassVar[dict[str, tuple[float, list[float]]]] = {
        "GLI2": (2.0, [0.0]),  # 2 mg once daily at 8:00
        "GLI1": (1.0, [0.0, 10.0]),  # 1 mg twice daily at 8:00 and 18:00
    }
    days = 7

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        for fig_id in ["Fig1"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if label.startswith("glimepiride_"):
                    dset = DataSet.from_df(df_label, self.ureg)
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                    dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        shift = (self.days - 1) * 24
        for intervention, (dose, times) in self.regimens.items():
            # the first dose at time 0 before the shift, then every day
            dose_times = [day * 24 + t for day in range(self.days) for t in times][1:]
            tcsims[self.to_sid(f"po_{intervention}")] = Simulation(
                time_unit="hr",
                end=shift + 25,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(dose, "mg"),
                    # the doses before breakfast (and dinner)
                    "FED": Q(1, "dimensionless"),
                },
                changes=[self.add_doses(dose_times, {"PODOSE_gli": Q(dose, "mg")})],
                time_shift=-shift,
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for sid, name in self.info.items():
            for intervention in self.regimens:
                key = self.to_sid(f"fm_matsuki2007_po_{intervention}_{sid}")
                mappings[key] = FitMapping(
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
                        task=self.to_sid(f"task_po_{intervention}"),
                        xid="time",
                        yid=self.plasma_id(sid),
                    ),
                    metadata=PKPDMappingMetaData(
                        tissue=Tissue.SERUM,
                        route=Route.PO,
                        application_form=ApplicationForm.TABLET,
                        dosing=Dosing.MULTIPLE,
                        health=Health.T2DM,
                        # the doses before breakfast (and dinner)
                        fasting=Fasting.FED,
                        coadministration=Coadministration.NONE,
                        genotype=Genotype.NR,
                    ),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1",
            num_rows=1,
            name=f"{self.__class__.__name__} (T2DM)",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, unit=self.unit_gli)
        plots[0].set_xaxis(self.label_time, unit=self.unit_time, min=-2, max=25)

        for sid, name in self.info.items():
            for intervention in self.regimens:
                # Simulation
                plots[0].add_data(
                    task=self.to_sid(f"task_po_{intervention}"),
                    xid="time",
                    yid=self.plasma_id(sid),
                    label="Sim 2mg QD PO"
                    if intervention == "GLI2"
                    else "Sim 1mg BID PO",
                    color="black" if intervention == "GLI2" else "tab:blue",
                )
                # Data
                plots[0].add_data(
                    dataset=self.to_sid(f"{name}_{intervention}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                    label="Data 2mg QD PO"
                    if intervention == "GLI2"
                    else "Data 1mg BID PO",
                    color="black" if intervention == "GLI2" else "tab:blue",
                )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Matsuki2007, output_dir=Matsuki2007.__name__)
