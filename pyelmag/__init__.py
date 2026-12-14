"""
pyelmag -- python interface to ELMAG 3.03 (electromagnetic cascades in the
intergalactic medium) via f2py.

Install with ``pip install pyelmag`` (or ``pip install .`` from a checkout).
"""
from importlib.metadata import version as _version, PackageNotFoundError
try:
    __version__ = _version("pyelmag")
except PackageNotFoundError:          # running from a source tree
    __version__ = "unknown"

from .config import (ElmagConfig, BField, Jet, Accuracy, Plasma, Output,
                     EBLTable, BUILTIN_EBL, config_to_dict, config_from_dict)
from .core import Elmag, run_parallel
from .bins import Bins
from .events import EventList
from .binbybin import run_bin_by_bin, BinByBinResult, n_per_bin_from_tau
from . import spectra, ebl, standalone, scripting, skyplot

__all__ = ["ElmagConfig", "BField", "Jet", "Accuracy", "Plasma", "Output",
           "EBLTable", "BUILTIN_EBL", "config_to_dict", "config_from_dict", "Elmag", "run_parallel", "Bins", "EventList",
           "run_bin_by_bin", "BinByBinResult", "n_per_bin_from_tau",
           "spectra", "ebl", "standalone", "scripting", "skyplot"]
