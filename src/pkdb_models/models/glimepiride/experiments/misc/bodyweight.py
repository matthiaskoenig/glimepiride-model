"""Dependency of the pharmacokinetics of glimepiride on the bodyweight."""

from typing import ClassVar, override

from sbmlsim import Q
from sbmlsim.plot import Axis, Figure
from sbmlsim.simulation import Simulation

from pkdb_models.models.glimepiride import MODEL
from pkdb_models.models.glimepiride.experiments.base_experiment import (
    GlimepirideSimulationExperiment,
)


class BodyweightExperiment(GlimepirideSimulationExperiment):
    """Bodyweight-dependent simulation for glimepiride administration."""

    routes: ClassVar[dict[str, list[str]]] = {"gli": ["PO"]}

    @override
    def simulations(self) -> dict[str, Simulation]:
        tcsims = {}

        for substance, routes in self.routes.items():
            for route in routes:
                for bodyweight in self.bodyweights:
                    tcsims[f"{substance}_{route}_{bodyweight}"] = Simulation(
                        time_unit="hr",
                        end=24,
                        preinit_changes={
                            **self.default_changes(),
                            "PODOSE_gli": Q(8, "mg"),
                            "BW": Q(bodyweight, "kg"),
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
                    sid="timecourse_po_bw",
                    num_rows=3,
                    num_cols=3,
                    name="Glimepiride - Bodyweight",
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

                # Add data for each bodyweight
                for ksid, sid in enumerate(sids):
                    for bodyweight in self.bodyweights:
                        plots[ksid].add_data(
                            task=f"task_{substance}_{route}_{bodyweight}",
                            xid="time",
                            yid=sid,
                            label=f"{bodyweight} kg",
                            color=self.bodyweight_colors[bodyweight],
                        )
                figures.append(fig)
        return self.figures_by_sid(*figures)


if __name__ == "__main__":
    MODEL.run_experiments(
        BodyweightExperiment, output_dir=BodyweightExperiment.__name__
    )
