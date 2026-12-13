"""Dependency of the pharmacokinetics of glimepiride on the CYP2C9 genotype."""

from typing import override

from sbmlsim import Q
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class GeneticVariantExperiment(GlimepirideSimulationExperiment):
    """Simulation of CYP2C9 variant effects on glimepiride pharmacokinetics."""

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}

        for variant, activity in self.cyp2c9_activity.items():
            tcsims[self.to_sid(f"gli_{variant}")] = Simulation(
                time_unit="hr",
                end=24,
                preinit_changes={
                    **self.default_changes(),
                    "PODOSE_gli": Q(4, "mg"),
                    "LI__f_cyp2c9": Q(activity, "dimensionless"),
                },
            )
        return tcsims

    @override
    def figures(self) -> dict[str, Figure]:
        return {
            **self.figure_pk(),
        }

    def figure_pk(self) -> dict[str, Figure]:
        """Timecourses of glimepiride, M1 and M2 in plasma, urine and feces."""
        fig = Figure(
            experiment=self,
            sid="timecourse_po_genetic_variants",
            num_rows=3,
            num_cols=3,
            name="Glimepiride - CYP2C9 Variants",
        )
        plots = fig.create_plots(
            xaxis=Axis(self.label_time, self.unit_time), legend=True
        )

        sids = [
            # plasma
            "Carm_gli",
            "Carm_gli_m1",
            "Carm_gli_m2",
            # urine
            "Aurine_gli_m1_m2",
            "Aurine_gli_m1",
            "Aurine_gli_m2",
            # feces
            "Afeces_gli_m1_m2",
            "Afeces_gli_m1",
            "Afeces_gli_m2",
        ]

        for ksid, sid in enumerate(sids):
            plots[ksid].set_yaxis(label=self.labels[sid], unit=self.units[sid])

            for variant in self.cyp2c9_activity:
                plots[ksid].add_data(
                    task=self.to_sid(f"task_gli_{variant}"),
                    xid="time",
                    yid=sid,
                    label=variant,
                    color=self.cyp2c9_colors[variant],
                )

        return self.figures_by_sid(fig)

    def figure_liver(self) -> dict[str, Figure]:
        """Timecourses of glimepiride, M1 and M2 in plasma and liver."""
        fig = Figure(
            experiment=self,
            sid="Fig_genetic_variants_liver",
            num_rows=2,
            num_cols=3,
            name="Genetic Variants - Liver",
        )
        plots = fig.create_plots(xaxis=Axis("Time", unit="hr"), legend=True)

        sids = [
            # plasma & liver compartments
            "Carm_gli",
            "Carm_gli_m1",
            "Carm_gli_m2",
            "[LI__Cic_gli]",
            "[LI__Cic_gli_m1]",
            "[LI__Cic_gli_m2]",
        ]

        for ksid, sid in enumerate(sids):
            plots[ksid].set_yaxis(label=self.labels[sid], unit=self.units[sid])

            for variant in self.cyp2c9_activity:
                plots[ksid].add_data(
                    task=f"task_gli_{variant}",
                    xid="time",
                    yid=sid,
                    label=variant,
                    color=self.cyp2c9_colors[variant],
                )

        return self.figures_by_sid(fig)


if __name__ == "__main__":
    MODEL.run_experiments(
        GeneticVariantExperiment, output_dir=GeneticVariantExperiment.__name__
    )
