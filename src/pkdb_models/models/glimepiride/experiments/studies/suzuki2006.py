"""Simulation experiment of the study Suzuki2006."""

from collections.abc import Mapping
from types import MappingProxyType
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
from pkpdsim.pbpk import Sex
from sbmlsim import Q
from sbmlsim.data import DataSet
from sbmlsim.fit import FitData, FitMapping
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)

#: the subjects of the data (the group, mean; the individuals, value) and
#: their CYP2C9 genotypes
SUBJECTS: dict[str, str] = {
    "group1": "*1/*1",
    "S1": "*1/*3",
    "S2": "*1/*3",
}
#: the subjects who are women, simulated on the female build: case #1; the
#: group (2 women, 2 men) and case #2 on the male build
WOMEN: frozenset[str] = frozenset({"S1"})


def simulation_key(subject: str) -> str:
    """Get the key of the simulation of a subject: by genotype and sex."""
    genotype = SUBJECTS[subject].replace("*", "").replace("/", "_")
    key = f"po_gli1_{genotype}"
    return f"{key}_female" if subject in WOMEN else key


class Suzuki2006(GlimepirideSimulationExperiment):
    """Simulation experiment of Suzuki2006.

    Japanese patients with type 2 diabetes, 1 mg glimepiride (tablet) after a
    meal: four CYP2C9 *1/*1 (mean +- SD) and two *1/*3 patients (case #1, F,
    and case #2, M, individual data). The patients took glimepiride daily
    before the day of the pharmacokinetics (1 mg/day for 6 months, resumed 2
    weeks before, 17 months); the concentration before the dose is 0 (Fig3)
    and the dose is simulated as a single dose (the accumulation of a half-life
    of 2 to 5 hr is a few ng/ml at most). Case #1 is a woman, simulated on the
    female build of the model (`simulation_sexes`); case #2 and the *1/*1
    group (2 women and 2 men, no majority of women) on the male build.
    """

    #: the data of the group (mean) and of the individuals (value)
    subjects: ClassVar[dict[str, str]] = SUBJECTS
    subject_labels: ClassVar[dict[str, str]] = {
        "group1": "*1/*1, n=4",
        "S1": "*1/*3, case #1 (F)",
        "S2": "*1/*3, case #2 (M)",
    }
    #: the labels of the simulations of the subjects
    simulation_labels: ClassVar[dict[str, str]] = {
        "group1": "*1/*1",
        "S1": "*1/*3, case #1, female build",
        "S2": "*1/*3, case #2",
    }
    subject_markers: ClassVar[dict[str, str]] = {
        "group1": "o",
        "S1": "s",
        "S2": "^",
    }
    simulation_sexes: ClassVar[Mapping[str, Sex]] = MappingProxyType(
        {simulation_key(subject): Sex.FEMALE for subject in WOMEN}
    )

    def _simulation_key(self, subject: str) -> str:
        """Get the SId of the simulation of a subject (`simulation_key`)."""
        return self.to_sid(simulation_key(subject))

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # Fig3: the mean of the group and the values of the two individuals
        df = self.load_dataframe("Fig3")
        for label, df_label in df.groupby("label"):
            label = str(label)
            dset = DataSet.from_df(df_label, self.ureg)
            if label.startswith("glimepiride_"):
                yid = "mean" if label.endswith("group1") else "value"
                dset.unit_conversion(yid, 1 / self.Mr["gli"])
            dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for subject, genotype in self.subjects.items():
            tcsims[self._simulation_key(subject)] = Simulation(
                time_unit="hr",
                end=11,
                preinit_changes={
                    **self.default_changes(),
                    "PODOSE_gli": Q(1, "mg"),
                    "LI__f_cyp2c9": Q(self.cyp2c9_activity[genotype], "dimensionless"),
                    # after a meal
                    "FED": Q(1, "dimensionless"),
                },
            )
        return tcsims

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        for subject, genotype in self.subjects.items():
            group = subject.startswith("group")
            mappings[self.to_sid(f"fm_suzuki2006_po_GLI1_{subject}")] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"glimepiride_GLI1_{subject}"),
                    xid="time",
                    yid="mean" if group else "value",
                    yid_sd="mean_sd" if group else None,
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=f"task_{self._simulation_key(subject)}",
                    xid="time",
                    yid="Carm_gli",
                ),
                metadata=PKPDMappingMetaData(
                    tissue=Tissue.PLASMA,
                    route=Route.PO,
                    application_form=ApplicationForm.TABLET,
                    # the day of a daily regimen, simulated as a single dose
                    dosing=Dosing.SINGLE,
                    health=Health.T2DM,
                    fasting=Fasting.FED,  # after a meal
                    coadministration=Coadministration.NONE,
                    genotype=Genotype(f"CYP2C9 {genotype}"),
                ),
            )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig3",
            num_rows=1,
            name=f"{self.__class__.__name__} (CYP2C9)",
        )
        plot = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )[0]
        plot.set_yaxis(self.label_gli_plasma, unit=self.unit_gli)
        for subject, genotype in self.subjects.items():
            plot.add_data(
                task=f"task_{self._simulation_key(subject)}",
                xid="time",
                yid="Carm_gli",
                label=f"Sim 1mg PO ({self.simulation_labels[subject]})",
                color=self.cyp2c9_colors[genotype],
                linestyle="--" if subject in WOMEN else "-",
            )
        for subject, genotype in self.subjects.items():
            group = subject.startswith("group")
            plot.add_data(
                dataset=self.to_sid(f"glimepiride_GLI1_{subject}"),
                xid="time",
                yid="mean" if group else "value",
                yid_sd="mean_sd" if group else None,
                count="count",
                label=f"Data 1mg PO ({self.subject_labels[subject]})",
                color=self.cyp2c9_colors[genotype],
                marker=self.subject_markers[subject],
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Suzuki2006, output_dir=Suzuki2006.__name__)
