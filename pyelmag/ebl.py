"""
EBL helpers: build an ELMAG-compatible EBL table from ebltable
(https://ebltable.readthedocs.io) or read the built-in ELMAG tables.

ELMAG convention (Tables/n_*.dat, EBL_model 2,4,6 and the user model 7):
    * photon energies eps in eV, DECREASING
    * dn/deps in cm^-3 eV^-1, COMOVING (ELMAG multiplies by (1+z)^3)
    * only 2.5e-3 eV <= eps <= 12 eV is used from the table; the CMB and the
      radio background are added analytically inside ELMAG
    * rates are tabulated for 0 <= z <= 5, so the table should cover z=0..5

ebltable's ``EBL.n_array(z, EeV)`` returns the comoving density in
cm^-3 eV^-1 (checked against Tables/n_Dom.dat with compare(): ~1 % at
z = 0, 5-17 % at z = 0.1-0.5, 10-30 % at z = 1 -- different tabulations of
the same model). See docs/03_physics_and_parameters.md.
"""
from __future__ import annotations

import os
import warnings

import numpy as np

from .config import EBLTable, BUILTIN_EBL, DEFAULT_TABLEDIR

#: ELMAG uses the EBL table only in this range (module EBL_fit)
EIR_MIN, EIR_MAX = 2.5e-3, 12.0


def from_ebltable(model: str, z_max_model: float = 3.0, n_eps: int = 120,
                  z_grid=None, eps_min: float = 1e-3, eps_max: float = 15.0,
                  ) -> EBLTable:
    """Tabulate an ebltable model on a grid ELMAG can use.

    Parameters
    ----------
    model : any name known to ``ebltable.ebl_from_model.EBL.readmodel``
        (e.g. 'dominguez', 'saldana-lopez', 'finke2022', 'gilmore', ...)
    z_max_model : the model is evaluated at min(z, z_max_model); beyond that
        the comoving density is held constant (ELMAG tabulates up to z=5;
        irrelevant for sources at z < z_max_model)
    n_eps : number of log-spaced energies between eps_min and eps_max (eV)
    z_grid : redshift grid (default: 0..5, dense at low z)
    """
    from ebltable.ebl_from_model import EBL

    if z_grid is None:
        # dense steps at low z where most sources are; np.unique removes the
        # duplicated joint points (0.1, 1.0, 3.0) and sorts
        z_grid = np.unique(np.concatenate([
            np.linspace(0.0, 0.1, 11), np.linspace(0.1, 1.0, 19),
            np.linspace(1.0, 3.0, 11), np.linspace(3.0, 5.0, 5)]))
    z_grid = np.asarray(z_grid, dtype=float)
    eps = np.logspace(np.log10(eps_max), np.log10(eps_min), n_eps)  # decreasing

    ebl = EBL.readmodel(model)
    # z = 0 is evaluated at z = 1e-3 (keeps away from the lower edge of the
    # model's z grid); beyond z_max_model the model is held constant
    z_eval = np.clip(z_grid, 1e-3, z_max_model)
    with warnings.catch_warnings():
        # silence numpy RuntimeWarnings (e.g. log of 0) that ebltable can emit
        # outside the model's tabulated energy range
        warnings.simplefilter("ignore", RuntimeWarning)
        n = np.asarray(ebl.n_array(z_eval, eps))   # shape (n_z, n_eps)
    # floor at 1e-60: ELMAG interpolates log(n), which must stay finite
    n = np.clip(n, 1e-60, None).T                   # -> (n_eps, n_z)
    return EBLTable(eps=eps, z=z_grid, dnde=n, name=f"ebltable:{model}")


def read_builtin(model, tabledir: str = DEFAULT_TABLEDIR) -> EBLTable:
    """Read one of the built-in ELMAG tables into an EBLTable (models 2,4,5,6).

    Useful to compare with :func:`from_ebltable`. Model 5 (Gilmore) is stored
    in PROPER density and converted to comoving here.
    """
    mid = BUILTIN_EBL[model] if isinstance(model, str) else int(model)
    files = {2: ("n_lowerlimit10.dat", "z-IR.dat"), 4: ("n_Finke.dat", None),
             5: ("n_Gil.dat", "z-IR_Gil.dat"), 6: ("n_Dom.dat", "z-IR_Dom.dat")}
    if mid not in files:
        raise NotImplementedError("reader only for EBL models 2, 4, 5, 6")
    fn, fz = files[mid]
    d = np.loadtxt(os.path.join(tabledir, fn))
    eps, n = d[:, 0], d[:, 1:]           # first column eps, then one column per z
    if fz is None:                       # Finke: z = 0, 0.01, ...
        z = 0.01 * np.arange(n.shape[1])
    else:
        # z file: 'index z' per line; use as many z as there are columns
        z = np.loadtxt(os.path.join(tabledir, fz))[:, 1][: n.shape[1]]
        n = n[:, : len(z)]
    if mid == 5:
        n = n / (1.0 + z) ** 3           # proper -> comoving density
    return EBLTable(eps=eps, z=z, dnde=n, name=f"elmag:{model}")


def compare(table_a: EBLTable, table_b: EBLTable, z=(0.0, 0.1, 0.5, 1.0),
            eps=np.logspace(np.log10(EIR_MIN), np.log10(EIR_MAX), 7)):
    """Print the ratio a/b of two tables (log-log interpolation)."""
    def interp(t, zz, ee):
        o = np.argsort(t.eps)                # np.interp needs increasing x
        le = np.log(t.eps[o])
        ln = np.log(np.clip(t.dnde[o], 1e-300, None))
        # interpolate in z (linear) then in log eps
        # iz: index of the z-grid interval containing zz (clipped to the table)
        iz = np.clip(np.searchsorted(t.z, zz) - 1, 0, len(t.z) - 2)
        f = (zz - t.z[iz]) / (t.z[iz + 1] - t.z[iz])   # fractional position in it
        col = (1 - f) * ln[:, iz] + f * ln[:, iz + 1]
        return np.exp(np.interp(np.log(ee), le, col))

    print(f"ratio {table_a.name} / {table_b.name}")
    print("   eps[eV] " + " ".join(f"z={zz:<6.2f}" for zz in z))
    for e in eps:
        print(f"{e:10.3e} " + " ".join(
            f"{interp(table_a, zz, e) / interp(table_b, zz, e):8.3f}" for zz in z))
