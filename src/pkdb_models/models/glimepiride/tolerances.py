"""The tolerances of the integrator for the glimepiride model."""

from sbmlsim.model.tolerances import AbsoluteTolerance


def absolute_tolerance(value: float, species: float) -> AbsoluteTolerance:
    """Get the absolute tolerance of the integrator for the glimepiride model.

    Glimepiride is dosed in mg, about 1e-3 mmole: the amounts of glimepiride
    and its metabolites M1 and M2 in the compartments of the model are
    1e-8 - 1e-3 mmole, so the species get absolute tolerances of their own
    scale.

    Args:
        value: tolerance of every other state (the doses and their rates).
        species: tolerance of the amounts of the species [mmole].

    Returns:
        The absolute tolerance per kind of state.
    """
    return AbsoluteTolerance(amount=species, concentration=species, other=value)


#: the absolute tolerance of the simulation experiments
ABSOLUTE_TOLERANCE = absolute_tolerance(1e-10, species=1e-14)
