"""Dependency of the pharmacokinetics of glimepiride on the dose."""

from typing import ClassVar, override

from sbmlsim import Q
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class DoseDependencyExperiment(GlimepirideSimulationExperiment):
    """Dose-response simulation for glimepiride administration."""

    routes: ClassVar[dict[str, list[str]]] = {"gli": ["PO"]}

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}

        for substance, routes in self.routes.items():
            for route in routes:
                for dose in self.dose_values:
                    tcsims[self.to_sid(f"{substance}_{route}_{dose}")] = Simulation(
                        time_unit="hr",
                        end=24,
                        preinit_changes={
                            **self.default_changes(),
                            f"{route}DOSE_{substance}": Q(dose, "mg"),
                        },
                    )
        return tcsims

    @override
    def figures(self) -> dict[str, Figure]:
        figures = []
        for substance, routes in self.routes.items():
            for route in routes:
                fig = Figure(
                    experiment=self,
                    sid="timecourse_po_dose",
                    num_rows=3,
                    num_cols=3,
                    name="Glimepiride - Dose Dependency",
                    settings={"legend_scope": "row"},
                )

                plots = fig.create_plots(
                    xaxis=Axis(label=self.label_time, unit=self.unit_time), legend=True
                )

                # Define plot contents (plasma, urine, feces)
                sids = [
                    "Carm_gli",
                    "Carm_gli_m1",
                    "Carm_gli_m2",  # plasma
                    "Aurine_gli_m1_m2",
                    "Aurine_gli_m1",
                    "Aurine_gli_m2",  # urine
                    "Afeces_gli_m1_m2",
                    "Afeces_gli_m1",
                    "Afeces_gli_m2",  # feces
                ]

                # Set axis labels and units
                for ksid, sid in enumerate(sids):
                    plots[ksid].set_yaxis(label=self.labels[sid], unit=self.units[sid])

                # Add data for each dose
                for ksid, sid in enumerate(sids):
                    for dose in self.dose_values:
                        plots[ksid].add_data(
                            task=self.to_sid(f"task_{substance}_{route}_{dose}"),
                            xid="time",
                            yid=sid,
                            label=f"{dose} mg",
                            color=self.dose_colors[dose],
                        )
                figures.append(fig)
        return self.figures_by_sid(*figures)


if __name__ == "__main__":
    MODEL.run_experiments(
        DoseDependencyExperiment, output_dir=DoseDependencyExperiment.__name__
    )
