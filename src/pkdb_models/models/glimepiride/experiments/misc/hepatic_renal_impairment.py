"""Dependency of the pharmacokinetics of glimepiride on hepatic and renal impairment."""

from collections.abc import Mapping
from typing import ClassVar, override

from sbmlsim import Q
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class HepaticRenalImpairmentExperiment(GlimepirideSimulationExperiment):
    """Tests hepatic and renal impairment effects on glimepiride."""

    maps: ClassVar[dict[str, Mapping[str, float]]] = {
        "hepatic": GlimepirideSimulationExperiment.cirrhosis_map,
        "renal": GlimepirideSimulationExperiment.renal_map,
    }
    parameters: ClassVar[dict[str, str]] = {
        "hepatic": "CP_severity",
        "renal": "f_renal_function",
    }
    colors: ClassVar[dict[str, Mapping[str, str]]] = {
        "hepatic": GlimepirideSimulationExperiment.cirrhosis_colors,
        "renal": GlimepirideSimulationExperiment.renal_colors,
    }

    impairments: ClassVar[list[str]] = list(maps)

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}

        for impairment in self.impairments:
            impairment_map = self.maps[impairment]
            parameter = self.parameters[impairment]

            for group, value in impairment_map.items():
                tcsims[self.to_sid(f"gli_{impairment}_{group}")] = Simulation(
                    time_unit="hr",
                    end=36,
                    preinit_changes={
                        **self.default_changes(),
                        "PODOSE_gli": Q(3, "mg"),
                        parameter: Q(value, "dimensionless"),
                    },
                )
        return tcsims

    @override
    def figures(self) -> dict[str, Figure]:
        figures = []

        for impairment in self.impairments:
            impairment_map = self.maps[impairment]
            colors = self.colors[impairment]

            fig = Figure(
                experiment=self,
                sid=self.to_sid(f"timecourse_po_{impairment}"),
                num_rows=3,
                num_cols=3,
                name=f"Glimepiride - {impairment.title()} Impairment",
            )
            plots = fig.create_plots(
                xaxis=Axis(label=self.label_time, unit=self.unit_time), legend=True
            )

            # Species to plot in each subplot
            species = [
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

            for ksid, sid in enumerate(species):
                plots[ksid].set_yaxis(label=self.labels[sid], unit=self.units[sid])

                for group in impairment_map:
                    plots[ksid].add_data(
                        task=self.to_sid(f"task_gli_{impairment}_{group}"),
                        xid="time",
                        yid=sid,
                        label=group,
                        color=colors[group],
                    )
            figures.append(fig)
        return self.figures_by_sid(*figures)


if __name__ == "__main__":
    MODEL.run_experiments(
        HepaticRenalImpairmentExperiment,
        output_dir=HepaticRenalImpairmentExperiment.__name__,
    )
