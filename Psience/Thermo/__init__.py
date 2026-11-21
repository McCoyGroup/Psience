"""
Ideal-gas thermochemistry (rigid rotor, harmonic oscillator) and transition-state-theory rates
for stationary points, in atomic units. Vibrational frequencies come from `Psience.Modes` and
rotational terms from `Psience.Roto`; this package only assembles partition functions.
"""

__all__ = []
from .IdealGas import *; from .IdealGas import __all__ as exposed
__all__ += exposed
from .Rates import *; from .Rates import __all__ as exposed
__all__ += exposed
