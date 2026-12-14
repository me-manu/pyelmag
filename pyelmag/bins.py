"""
Bins: edges plus the derived quantities (centres, widths) of a 1D binning,
for energy, angle, time-delay or any other axis.

    >>> eb = Bins.log(1e9, 3e13, 30)          # 30 log-spaced energy bins
    >>> tb = Bins.lin(0.0, 1.0, 20)           # 20 linear theta bins
    >>> Bins([0.01, 0.1, 1, 10])              # scale inferred: 'log'
    >>> eb.centers, eb.widths, eb.lo, eb.hi, len(eb)

Every pyelmag function that takes bin edges also accepts a Bins object, and
EventList.spectrum / BinByBinResult.observed_spectrum return one.
A Bins object also works where numpy expects the edges
(np.histogram(x, bins=eb)), because np.asarray(eb) gives the edges.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True, eq=False)       # eq=False: '==' on array fields is ambiguous
class Bins:
    """1D binning defined by its edges.

    Parameters
    ----------
    edges : increasing bin edges (at least 2)
    scale : 'log' (centres are geometric means, needs edges > 0), 'lin'
        (arithmetic means), or None (default) to infer it: 'lin' if the
        edges are equally spaced, otherwise 'log' if all edges are > 0,
        otherwise 'lin'.
    """
    edges: np.ndarray
    scale: str | None = None

    def __post_init__(self):
        e = np.array(self.edges, dtype=float)          # own copy
        if e.ndim != 1 or len(e) < 2:
            raise ValueError("Bins needs a 1D array of at least 2 edges")
        if np.any(np.diff(e) <= 0):
            raise ValueError("bin edges must be strictly increasing")
        scale = self.scale if self.scale is not None else _infer_scale(e)
        if scale not in ("lin", "log"):
            raise ValueError("scale must be 'lin' or 'log'")
        if scale == "log" and e[0] <= 0:
            raise ValueError("scale='log' needs positive edges (use scale='lin')")
        e.flags.writeable = False                      # immutable, like the dataclass
        # frozen dataclass: fields can only be set through object.__setattr__
        object.__setattr__(self, "edges", e)
        object.__setattr__(self, "scale", scale)

    # ---------------------------------------------------------- constructors
    @classmethod
    def log(cls, lo: float, hi: float, n: int) -> "Bins":
        """n log-spaced bins between lo and hi"""
        return cls(np.geomspace(lo, hi, n + 1), "log")

    @classmethod
    def lin(cls, lo: float, hi: float, n: int) -> "Bins":
        """n equally spaced bins between lo and hi"""
        return cls(np.linspace(lo, hi, n + 1), "lin")

    # ------------------------------------------------------------ properties
    @property
    def n(self) -> int:
        """number of bins (= len(edges) - 1)"""
        return len(self.edges) - 1

    def __len__(self):
        return self.n

    @property
    def lo(self) -> np.ndarray:
        """lower edge of every bin"""
        return self.edges[:-1]

    @property
    def hi(self) -> np.ndarray:
        """upper edge of every bin"""
        return self.edges[1:]

    @property
    def centers(self) -> np.ndarray:
        """geometric mean of the edges ('log') or arithmetic mean ('lin')"""
        if self.scale == "log":
            return np.sqrt(self.lo * self.hi)
        return 0.5 * (self.lo + self.hi)

    @property
    def widths(self) -> np.ndarray:
        """hi - lo of every bin (linear width, e.g. dE for dN/dE)"""
        return np.diff(self.edges)

    @property
    def log_widths(self) -> np.ndarray:
        """ln(hi / lo) of every bin (only for scale 'log')"""
        if self.scale != "log":
            raise ValueError("log_widths needs scale='log'")
        return np.log(self.hi / self.lo)

    # --------------------------------------------------------------- helpers
    def index(self, x) -> np.ndarray:
        """bin index of every value in x; -1 outside [edges[0], edges[-1])"""
        i = np.searchsorted(self.edges, np.asarray(x, float), side="right") - 1
        return np.where((i >= 0) & (i < self.n), i, -1)

    def __array__(self, dtype=None, copy=None):
        """np.asarray(bins) -> the edges, so numpy functions accept a Bins"""
        return np.asarray(self.edges, dtype=dtype)

    def __repr__(self):
        return (f"Bins({self.n} {self.scale} bins, "
                f"{self.edges[0]:.4g} ... {self.edges[-1]:.4g})")


def as_bins(edges, scale: str | None = None) -> Bins:
    """Bins object from a Bins (returned unchanged) or an array of edges"""
    return edges if isinstance(edges, Bins) else Bins(edges, scale)


def _infer_scale(e: np.ndarray) -> str:
    d = np.diff(e)
    if np.allclose(d, d[0], rtol=1e-6):               # equal spacing -> linear
        return "lin"
    return "log" if e[0] > 0 else "lin"
