"""Simulation experiment of the study Rosenkranz1996a."""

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


class Rosenkranz1996a(GlimepirideSimulationExperiment):
    """Simulation experiment of Rosenkranz1996a.

    Single dose of 3 mg glimepiride (tablet, after an overnight fast,
    breakfast 30 min after the dose) in 15 insulin treated patients with type
    2 diabetes and diabetic nephropathy (71.4 kg), in three groups of the
    creatinine clearance (>50, 20-50, <20 ml/min, measured 77.7, 27.4 and 9.4
    ml/min, Table 2). The renal function of a group is its measured
    creatinine clearance relative to the healthy GFR of its individual
    (`renal_function`, 71.4 kg). The
    urinary recovery of M1+M2 within 48 hr is reported per group (Table 2,
    in % of the dose, glimepiride equivalents), the serum concentrations of
    glimepiride, M1 and M2 of two patients: S2 with a normal creatinine
    clearance (Fig1A, simulated with the renal function of group 1) and S1
    with a creatinine clearance < 20 ml/min (Fig1B, group 3).

    The doubled apparent clearance of glimepiride in renal impairment (CL/f
    41.6, 81.1 and 91.1 ml/min, x1.95 and x2.19 of group 1), explained by the
    authors with a lower protein binding, rises in the model with the higher
    fraction unbound in chronic kidney disease of the library (the CKD
    profile of the albumin binding, `f_renal_function`) by less: CL/F 19.2,
    23.3 and 30.1 ml/min, x1.21 and x1.57 (TODO.md P1, Glimepiride in renal
    impairment). The breakfast is the fed state `FED`. The single dose study
    has 7 men and 8 women (Table 1), a majority of women: the female build of
    the model (`sex`); the groups are not reported by sex.
    """

    #: most patients are women: the female build of the model
    sex: ClassVar[Sex] = Sex.FEMALE
    bodyweight: ClassVar[float] = 71.4  # [kg] mean of the single dose study

    #: measured creatinine clearance of the groups [ml/min] (Table 2)
    group_crcl: ClassVar[dict[str, float]] = {
        "single_group1": 77.7,
        "single_group2": 27.4,
        "single_group3": 9.4,
    }
    group_labels: ClassVar[dict[str, str]] = {
        "single_group1": "CLcr > 50 ml/min",
        "single_group2": "CLcr 20-50 ml/min",
        "single_group3": "CLcr < 20 ml/min",
    }
    group_colors: ClassVar[dict[str, str]] = {
        "single_group1": "#66c2a4",
        "single_group2": "#2ca25f",
        "single_group3": "#006d2c",
    }
    #: the patients of Fig1 and their groups
    individuals: ClassVar[dict[str, str]] = {
        "S2": "single_group1",  # Fig1A, normal creatinine clearance
        "S1": "single_group3",  # Fig1B, creatinine clearance < 20 ml/min
    }
    individual_markers: ClassVar[dict[str, str]] = {"S2": "o", "S1": "s"}

    #: observables of the serum data
    serum: ClassVar[dict[str, str]] = {
        "gli": "glimepiride",
        "m1": "glimepiride-M1",
        "m2": "glimepiride-M2",
    }

    @override
    def datasets(self) -> dict[str, DataSet]:
        dsets = {}
        # Fig1A: patient S2, Fig1B: patient S1, Tab2: the urinary recovery
        for fig_id in ["Fig1A", "Fig1B", "Tab2"]:
            df = self.load_dataframe(fig_id)
            for label, df_label in df.groupby("label"):
                label = str(label)
                if fig_id == "Tab2" and not label.startswith(
                    ("M1+M2_urine", "recovery_urine")
                ):
                    continue  # the pharmacokinetic parameters
                dset = DataSet.from_df(df_label, self.ureg)
                if label.startswith("glimepiride_"):
                    dset.unit_conversion("value", 1 / self.Mr["gli"])
                elif label.startswith("glimepiride-M1"):
                    dset.unit_conversion("value", 1 / self.Mr["gli_m1"])
                elif label.startswith("glimepiride-M2"):
                    dset.unit_conversion("value", 1 / self.Mr["gli_m2"])
                elif label.startswith("M1+M2_urine"):
                    # the recovery in % of the dose, glimepiride equivalents
                    dset.unit_conversion("mean", 1 / self.Mr["gli"])
                dsets[self.to_sid(label)] = dset
        return dsets

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}
        for group, crcl in self.group_crcl.items():
            tcsims[self.to_sid(f"po_gli3_{group}")] = Simulation(
                time_unit="hr",
                end=50,
                preinit_changes={
                    **self.default_changes(),
                    "BW": Q(self.bodyweight, "kg"),
                    "PODOSE_gli": Q(3, "mg"),
                    # creatinine clearance relative to the healthy GFR of the
                    # individual of the study
                    "f_renal_function": self.renal_function(crcl, bw=self.bodyweight),
                    # breakfast 30 min after the dose
                    "FED": Q(1, "dimensionless"),
                },
            )
        return tcsims

    @staticmethod
    def metadata(tissue: Tissue) -> PKPDMappingMetaData:
        """Metadata of the mappings."""
        return PKPDMappingMetaData(
            tissue=tissue,
            route=Route.PO,
            application_form=ApplicationForm.TABLET,
            dosing=Dosing.SINGLE,
            health=Health.T2DM_RENAL_IMPAIRMENT,
            fasting=Fasting.FED,  # breakfast 30 min after the dose
            coadministration=Coadministration.NONE,
        )

    @override
    def fit_mappings(self) -> dict[str, FitMapping]:
        mappings = {}
        # urinary recovery of M1+M2 by group
        for group in self.group_crcl:
            key = f"fm_rosenkranz1996a_po_GLI3_m1_m2_urine_{group}"
            mappings[self.to_sid(key)] = FitMapping(
                self,
                reference=FitData(
                    self,
                    dataset=self.to_sid(f"M1+M2_urine_GLI3_{group}"),
                    xid="time",
                    yid="mean",
                    yid_sd="mean_sd",
                    count="count",
                ),
                observable=FitData(
                    self,
                    task=self.to_sid(f"task_po_gli3_{group}"),
                    xid="time",
                    yid="Aurine_gli_m1_m2",
                ),
                metadata=self.metadata(Tissue.URINE),
            )
        # serum of the individuals of Fig1
        for individual, group in self.individuals.items():
            for sid, name in self.serum.items():
                key = f"fm_rosenkranz1996a_po_GLI3_{sid}_{individual}"
                mappings[self.to_sid(key)] = FitMapping(
                    self,
                    reference=FitData(
                        self,
                        dataset=self.to_sid(f"{name}_GLI3_{individual}"),
                        xid="time",
                        yid="value",
                        count="count",
                    ),
                    observable=FitData(
                        self,
                        task=self.to_sid(f"task_po_gli3_{group}"),
                        xid="time",
                        yid=self.plasma_id(sid),
                    ),
                    metadata=self.metadata(Tissue.SERUM),
                )
        return mappings

    @override
    def figures(self) -> dict[str, Figure]:
        fig = Figure(
            experiment=self,
            sid="Fig1_Tab2",
            num_rows=1,
            num_cols=4,
            name=f"{self.__class__.__name__} (Renal Impairment)",
            # the panels share their simulations: one legend right of the row
            settings={"legend_scope": "row"},
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, unit=self.unit_time), legend=True
        )
        plots[0].set_yaxis(self.label_gli_serum, self.unit_gli, scale="log", min=5e-3)
        plots[1].set_yaxis(self.label_m1_serum, self.unit_m1, scale="log", min=5e-3)
        plots[2].set_yaxis(self.label_m2_serum, self.unit_m2, scale="log", min=5e-3)
        plots[3].set_yaxis(self.label_m1_m2_urine, unit=self.unit_m1_m2_urine)
        for k, xmax in enumerate([10, 15, 50, 50]):
            plots[k].set_xaxis(self.label_time, unit=self.unit_time, min=0, max=xmax)

        # serum of the individuals with the simulation of their group
        for k, (sid, name) in enumerate(self.serum.items()):
            for individual, group in self.individuals.items():
                plots[k].add_data(
                    task=self.to_sid(f"task_po_gli3_{group}"),
                    xid="time",
                    yid=self.plasma_id(sid),
                    label=f"Sim 3mg PO ({self.group_labels[group]})",
                    color=self.group_colors[group],
                )
                plots[k].add_data(
                    dataset=self.to_sid(f"{name}_GLI3_{individual}"),
                    xid="time",
                    yid="value",
                    count="count",
                    label=f"Data patient {individual} ({self.group_labels[group]})",
                    color=self.group_colors[group],
                    marker=self.individual_markers[individual],
                )

        # urinary recovery of M1+M2 by group
        for group, color in self.group_colors.items():
            plots[3].add_data(
                task=self.to_sid(f"task_po_gli3_{group}"),
                xid="time",
                yid="Aurine_gli_m1_m2",
                label=f"Sim 3mg PO ({self.group_labels[group]})",
                color=color,
            )
            plots[3].add_data(
                dataset=self.to_sid(f"M1+M2_urine_GLI3_{group}"),
                xid="time",
                yid="mean",
                yid_sd="mean_sd",
                count="count",
                label=f"Data group ({self.group_labels[group]})",
                color=color,
                linestyle="",
            )
        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(Rosenkranz1996a, output_dir=Rosenkranz1996a.__name__)
