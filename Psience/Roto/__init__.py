"""
Rotational structure of molecules: rigid-rotor descriptions built from principal moments of inertia
and point groups, rotational constants and symmetry numbers, and rotational partition functions.
Currently classical (high-temperature) rigid rotors for thermochemistry; quantum rotational levels
(e.g. for rotational band contours and broadening) belong here as well.
"""

__all__ = []
from .RigidRotor import *; from .RigidRotor import __all__ as exposed
__all__ += exposed
