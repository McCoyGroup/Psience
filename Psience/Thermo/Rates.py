"""
Conventional transition-state theory from `IdealGasThermochemistry` objects
"""

import numpy as np

from .IdealGas import StandardState, IdealGasThermochemistry, _thermal_energy

__all__ = [
    "tst_ln_rate"
]

def tst_ln_rate(reactants, transition_state, temperature, standard_state=None, transmission=1.):
    """
    `ln k` of conventional (Eyring) transition-state theory,

        k = κ (kT/h) c0^(1-m) exp(-(G‡ - Σ G_reactants) / kT)

    for `m` reactants with free energies at the standard number density `c0`, in atomic units
    (k in Bohr^(3(m-1)) per atomic unit of time). The result does not depend on the standard state,
    which only sets where the free energies are referenced. Reaction-path degeneracy enters through
    the symmetry numbers and chiral-isomer weights of the species.

    :param reactants: the reactants' thermochemistry
    :type reactants: IdealGasThermochemistry | Iterable[IdealGasThermochemistry]
    :param transition_state: the transition state's thermochemistry
    :type transition_state: IdealGasThermochemistry
    :param temperature: the temperature (K)
    :type temperature: float
    :param standard_state: the standard state (1 bar by default)
    :type standard_state: StandardState | None
    :param transmission: the transmission coefficient κ
    :type transmission: float
    :return: ln k
    :rtype: float
    """
    if isinstance(reactants, IdealGasThermochemistry):
        reactants = [reactants]
    reactants = list(reactants)
    if len(reactants) == 0:
        raise ValueError("need at least one reactant")
    if not transition_state.transition_state:
        raise ValueError("the transition state must be built with `transition_state=True`")
    for r in reactants:
        if r.transition_state:
            raise ValueError(f"reactant {r!r} is flagged as a transition state")
    if not transmission > 0:
        raise ValueError(f"transmission coefficient must be positive, got {transmission}")
    standard_state = StandardState.coerce(standard_state)
    kT = _thermal_energy(temperature)
    c0 = standard_state.get_number_density(temperature)
    m = len(reactants)
    dG = (
            transition_state.free_energy(temperature, standard_state)
            - sum(r.free_energy(temperature, standard_state) for r in reactants)
    )
    return float(
        np.log(transmission) + np.log(kT / (2 * np.pi)) # h = 2π in atomic units
        + (1 - m) * np.log(c0)
        - dG / kT
    )
