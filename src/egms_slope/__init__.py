"""egms-slope: how much of a landslide's downslope motion an InSAR line of sight sees.

Importing the package loads only numpy (geometry). dem, egms, plots and cli load
their heavier libraries when used.
"""
from .geometry import (EXAMPLE_LOS, blind_slope, combine_wls, downslope_vector, effective_c,
                       los_vector, plunge_test, project, sensitivity, sensitivity_grid)

__version__ = "0.1.0"
