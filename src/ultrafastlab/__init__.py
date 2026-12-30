"""Ultrashort pulses, passive dispersion and relative multiphoton excitation (simulation)."""
__version__ = "0.1.1rc4"

from .checks import SamplingError, SamplingWarning
from .convergence import refine
from .dispersion import Slab, SpectralPhase, Stack, broadened_fwhm, chirp_rate, compensation, gdd_from_broadening
from .field import PulseField, TimeGrid, suggest_grid
from .materials import Material, PendingDataError, RangeError, UserMaterial, material, material_names
from .multiphoton import Excitation, compare, concentration, shape_factor
from .pulse import Pulse, bandwidth_nm, bandwidth_thz

__all__ = ["Excitation", "Material", "PendingDataError", "Pulse", "PulseField", "RangeError", "SamplingError", "SamplingWarning", "Slab",
           "SpectralPhase", "Stack", "TimeGrid", "UserMaterial", "bandwidth_nm", "bandwidth_thz", "broadened_fwhm", "chirp_rate", "compare",
           "compensation", "concentration", "gdd_from_broadening", "material", "material_names", "refine", "shape_factor", "suggest_grid"]
