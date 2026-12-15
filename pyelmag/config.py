"""
Configuration objects for pyelmag.

Everything that ELMAG 3.03 reads from the files input_b, input_src, input_oth
and input_pls -- plus the numerics that are hard-coded in the Fortran -- is
collected in small, picklable dataclasses. A full configuration
(:class:`ElmagConfig`) can therefore be sent to worker processes.

Units follow ELMAG: energies in eV, angles in degree, time delays in years,
magnetic field in Gauss, lengths in Mpc (converted to cm internally).
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Optional, Sequence, Union

import numpy as np

#: built-in ELMAG EBL tables (value of EBL_model)
BUILTIN_EBL = {
    "kneiske": 1,             # Kneiske & Dole best fit
    "kneiske-lowerlimit": 2,  # Kneiske & Dole lower limit
    "franceschini": 3,        # arXiv:0805.1841
    "finke": 4,               # model C, arXiv:0905.1115
    "gilmore": 5,             # arXiv:1104.0671
    "dominguez": 6,           # arXiv:1007.1459
}

PLASMA_MODELS = {"N": 0, "A": 1, "B": 2, "C": 3, "D": 4, "E": 5}

#: default location of the ELMAG tables (Tables/redshift, n_*.dat, ...)
DEFAULT_TABLEDIR = os.environ.get(
    "PYELMAG_TABLES",
    os.path.join(os.path.dirname(os.path.realpath(__file__)), "data", "tables"),
)


@dataclass
class BField:
    """Intergalactic magnetic field (formerly ``input_b``).

    Parameters
    ----------
    model : str
        ``'uniform'`` (along x), ``'turbulent'``, ``'grid'`` or ``'cell'``.
        ``'cell'`` is a pyelmag addition (``b_model=4``): cubes of side
        `l_c`, each with a uniform field of strength `b_rms` and an
        isotropically random direction. In 1.5D mode the model is ignored;
        1.5D is always a cell model with cell size `l_c`.
    b_rms : float
        rms field strength in Gauss. Use a value > 0 (e.g. 1e-20) instead
        of 0. For ``'cell'``, ``|B| = b_rms`` in every cell.
    l_c : float
        "Correlation length" L_c in Mpc. For ``'cell'`` and 1.5D: the cell
        size. In 3D turbulent mode it only sets the unit for `l_max_over_lc`,
        `l_min_over_lc` and the ODE step sizes; the *effective* coherence
        length follows from these and `spectral_index` (see
        docs/03_physics_and_parameters.md).
    spectral_index : float
        gamma in the per-mode amplitude ~ k^(-gamma/2).
    l_max_over_lc, l_min_over_lc : float
        Largest / smallest turbulent scale in units of `l_c`.
    n_modes : int
        Number of (log-spaced) Fourier modes.
    helicity : float
        Helicity h, ``abs(h) <= 1``.
    grid : tuple or None
        For ``model='grid'``: ``(x, y, z, B)`` with x, y, z in cm (1D,
        increasing) and B with shape (nx, ny, nz, 3) in Gauss.
    cell_offset : sequence of 3 float or None
        For ``model='cell'``: shift of the cell grid in units of `l_c`, three
        numbers in [0, 1). None: drawn from the field seed, so the source is
        not at a cell corner. The cell directions are drawn from the field
        seed (``ElmagConfig.field_seed``, default: ``seed``).
    """
    model: str = "turbulent"
    b_rms: float = 1e-15
    l_c: float = 1.0
    spectral_index: float = 5.0 / 3.0
    l_max_over_lc: float = 5.0
    l_min_over_lc: float = 5e-4
    n_modes: int = 200
    helicity: float = 0.0
    grid: Optional[tuple] = None
    cell_offset: Optional[Sequence[float]] = None

    @property
    def model_id(self) -> int:
        return {"uniform": 1, "turbulent": 2, "grid": 3, "cell": 4}[self.model]


@dataclass
class Jet:
    """Source geometry (lines 10-11 of ``input_src``).

    Parameters
    ----------
    opening : float
        Jet **half**-opening angle th_jet in degree, axis to edge (full
        aperture = 2 * opening). It is the Gaussian sigma of the jet weight
        *and* a hard cut on the emission angle.
    misalignment : float
        Viewing angle th_jetx between jet axis and line of sight in degree
        (axis tilted towards +x, i.e. towards positive thx).
    profile : str
        ``'gaussian'`` (ELMAG default) or ``'uniform'``. Use ``'uniform'``
        together with a large opening angle to re-weight the jet profile
        afterwards with :meth:`EventList.reweight_jet`.
    """
    opening: float = 6.0
    misalignment: float = 0.0
    profile: str = "gaussian"


@dataclass
class Accuracy:
    """Numerical / resolution parameters (hard-coded in the original code).

    Parameters
    ----------
    ethr : float
        Energy threshold in eV below which particles are no longer tracked
        (original: 1e6). Strong effect on run time and memory.
    a_smp : float
        Weighted (thinning) sampling: 0 = none (every secondary followed),
        1 = maximal thinning. Original: 0.9.
    dz_max : float
        Maximal redshift step of a single tracking step (original: 0.05).
    ode_eps : float
        Relative accuracy of the Runge-Kutta integrator (3D).
    ode_h1_frac, ode_hmin_frac : float
        First / minimal Runge-Kutta step in units of `l_c`.
    r_stop : float
        Tracking ends when a particle's distance from the source reaches
        ``r_stop`` times the light-travel distance; photons are then
        extrapolated exactly onto the observer sphere, e+- are not followed
        further (original: 0.999, see docs/03 "End of tracking").
    fix_boundary_step : bool
        True (default): a step that ends at the observer sphere never
        triggers an interaction. False: original ELMAG behaviour, in which 3D
        photons with a delay above ``(1 - r_stop)`` times the light-travel
        time are forced to interact near the observer (docs/06, item 18).
    """
    ethr: float = 1e8
    a_smp: float = 0.9
    dz_max: float = 0.05
    ode_eps: float = 1e-5
    ode_h1_frac: float = 1e-3
    ode_hmin_frac: float = 1e-8
    r_stop: float = 0.999
    fix_boundary_step: bool = True


@dataclass
class Plasma:
    """Plasma-instability energy losses of the pair beam (``input_pls``).

    Parameters
    ----------
    model : str
        ``'N'`` none, ``'A'`` Broderick+12, ``'B'`` Miniati & Elyiv 13,
        ``'C'`` Schlickeiser+12/13, ``'D'`` Sironi & Giannios 14,
        ``'E'`` Vafin+19.
    t_igm : float
        IGM temperature in K.
    n_igm : float
        IGM density in cm^-3.
    luminosity : float
        Isotropic-equivalent source luminosity in erg/s.
    scale : float
        Rescaling factor of the plasma losses.
    """
    model: str = "N"
    t_igm: float = 1e4        # K
    n_igm: float = 1e-7       # cm^-3
    luminosity: float = 1e45  # erg/s, isotropic equivalent
    scale: float = 1.0        # rescaling of the plasma losses


@dataclass
class Output:
    """What is recorded.

    Parameters
    ----------
    store_events : bool
        Keep every particle reaching the observer (unbinned).
    store_leptons : bool
        Also keep e+- reaching the observer.
    store_vectors : bool
        Also store, for 3D photons, the arrival point and arrival direction
        on the observer sphere (unit vectors in the simulation frame, 6 extra
        columns). Needed for :meth:`EventList.transport` (exact rotation
        onto the line of sight).
    ev_emin, ev_thmax : float
        Only keep events with E >= `ev_emin` (eV) and theta <= `ev_thmax`
        (deg). These are the main memory knobs.
    ev_max : int
        Hard limit on the number of events kept in Fortran memory per run
        chunk (the Python side empties the buffer after each chunk).
    fill_hist : bool
        Fill the original ELMAG histograms (cheap).
    fill_skymap : bool
        Fill the original ELMAG sky maps (expensive).
    psf_tophat, skymap_nx, skymap_ny, skymap_bins_per_deg, skymap_shiftx, t_bins
        As lines 4-14 of ``input_oth``.
    """
    store_events: bool = True
    store_leptons: bool = False
    store_vectors: bool = False
    ev_emin: float = 0.0
    ev_thmax: float = 180.0
    ev_max: int = 20_000_000
    fill_hist: bool = True
    fill_skymap: bool = False
    psf_tophat: bool = True
    skymap_nx: int = 541
    skymap_ny: int = 421
    skymap_bins_per_deg: int = 30
    skymap_shiftx: int = 3
    t_bins: Sequence[float] = (1e5, 1e6, 3e6, 1e7, 1e-4)


@dataclass
class EBLTable:
    """A user EBL table passed to ELMAG as EBL_model 7.

    Parameters
    ----------
    eps : numpy.ndarray
        Photon energies in eV (any order; sorted internally).
    z : numpy.ndarray
        Redshifts (increasing, at least 3 values).
    dnde : numpy.ndarray
        **Comoving** photon density dn/deps in cm^-3 eV^-1, shape
        ``(len(eps), len(z))``.
    name : str
        Label only.
    """
    eps: np.ndarray
    z: np.ndarray
    dnde: np.ndarray
    name: str = "user"


@dataclass
class ElmagConfig:
    """Complete configuration of one ELMAG set-up.

    Parameters
    ----------
    z_source : float
        Source redshift (``z_dist = 1`` in ELMAG).
    e_max : float
        Maximal energy in eV. The interaction-rate tables are computed up to
        `e_max`, so **all** injected energies must be <= `e_max`.
    ebl : str, int or EBLTable
        Name of a built-in model (see ``BUILTIN_EBL``), its integer id, or an
        :class:`EBLTable` (e.g. from :func:`pyelmag.ebl.from_ebltable`).
    ebl_rescale : float
        Multiplicative rescaling of the EBL density (``ir_rescale``).
    three_dim : bool
        3D propagation (True) or the 1.5D small-angle mode of ELMAG 2.
    seed : int
        Seed for the cascade random numbers.
    field_seed : int or None
        Seed used to draw the turbulent field (default: `seed`). Keep it
        fixed to use the *same* B-field realisation in all runs.
    """
    z_source: float = 0.1
    e_max: float = 1e14
    ebl: Union[str, int, EBLTable] = "dominguez"
    ebl_rescale: float = 1.0
    three_dim: bool = True
    bfield: BField = field(default_factory=BField)
    jet: Jet = field(default_factory=Jet)
    accuracy: Accuracy = field(default_factory=Accuracy)
    plasma: Plasma = field(default_factory=Plasma)
    output: Output = field(default_factory=Output)
    seed: int = 1
    field_seed: Optional[int] = None
    tabledir: str = DEFAULT_TABLEDIR
    verbose: int = 0

    def ebl_model_id(self) -> int:
        if isinstance(self.ebl, EBLTable):
            return 7
        if isinstance(self.ebl, (int, np.integer)):
            return int(self.ebl)
        try:
            return BUILTIN_EBL[self.ebl.lower()]
        except KeyError:
            raise ValueError(f"unknown EBL model {self.ebl!r}; built-in: "
                             f"{list(BUILTIN_EBL)} -- or pass an EBLTable")


# ------------------------------------------------------- (de)serialisation
def config_to_dict(cfg: ElmagConfig) -> dict:
    """JSON-serialisable dict of a configuration.

    Large arrays are not stored: an EBLTable is replaced by its name and grid
    ranges, a B grid by its shape. Everything else round-trips through
    :func:`config_from_dict`.
    """
    from dataclasses import asdict, fields, is_dataclass

    def conv(v):
        """recursively turn dataclasses / numpy objects into JSON types"""
        if isinstance(v, EBLTable):          # too large for a header: summary only
            return {"EBLTable": v.name, "eps_range_eV": [float(np.min(v.eps)), float(np.max(v.eps))],
                    "z_range": [float(np.min(v.z)), float(np.max(v.z))]}
        if is_dataclass(v):                  # ElmagConfig, BField, Jet, ...
            return {f.name: conv(getattr(v, f.name)) for f in fields(v)}
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, (list, tuple)):
            return [conv(x) for x in v]
        if isinstance(v, np.generic):
            return v.item()
        return v

    d = conv(cfg)
    if cfg.bfield.grid is not None:          # replace the grid arrays by their shape
        d["bfield"]["grid"] = {"shape": list(np.shape(cfg.bfield.grid[3]))}
    return d


def config_from_dict(d: dict) -> ElmagConfig:
    """Inverse of :func:`config_to_dict` (an EBLTable / B grid is not restored)."""
    d = dict(d)
    # sections stored as nested dicts -> the dataclass that rebuilds them
    sub = {"bfield": BField, "jet": Jet, "accuracy": Accuracy, "plasma": Plasma,
           "output": Output}
    kw = {}
    for k, v in d.items():
        if k in sub:
            v = dict(v)
            if k == "bfield" and isinstance(v.get("grid"), dict):
                v["grid"] = None             # only the shape was stored
            kw[k] = sub[k](**v)
        elif k == "ebl" and isinstance(v, dict):
            kw[k] = v.get("EBLTable", "user")   # name only: table is not restored
        else:
            kw[k] = v
    return ElmagConfig(**kw)
