"""
Drive the original, compiled ELMAG 3.03 program for one-to-one comparisons.

Build it once in elmag303/ (``make single`` -> ``a.out``; delete
``elmag303/Modules/*.mod`` first if your gfortran rejects them). Then

    >>> from pyelmag import standalone
    >>> res = standalone.run_standalone("elmag303/a.out", cfg, n=200,
    ...                                 source=standalone.Source(...))

writes input_src / input_b / input_oth / input_pls (and Bgrid) for the
configuration into a run directory, links the tables, runs the program and
reads its Output/ files.

For *identical* numbers (same random sequence) the pyelmag run must use

* ``Elmag.run_source`` (the Fortran sampler ``initial_particle``) with the
  same Source,
* ``seed = 15321`` and ``field_seed = None`` (the standalone code seeds once
  and draws the turbulent field from the same stream),
* the standalone's hard-coded numerics: ``ethr = 1e6`` eV, ``a_smp = 0.9``,
  ``dz_max``, ODE settings at their defaults, Gaussian jet profile,
* a built-in EBL model and b_model 1, 2 or 3 (no ebltable, no ``'cell'``).

:func:`check_compatible` lists every difference.
"""
from __future__ import annotations

import os
import subprocess
import time
from dataclasses import dataclass

import numpy as np

from .config import ElmagConfig, Accuracy, EBLTable

#: seed of the standalone code (init303.f90: iseed = 15321 + 2*myid)
STANDALONE_SEED = 15321
#: numerics hard-coded in the standalone code
STANDALONE_ACCURACY = Accuracy(ethr=1e6, a_smp=0.9, fix_boundary_step=False)


@dataclass
class Source:
    """Primary spectrum as in input_src with en_dist = 2 (broken power law,
    energies log-uniform in [e_min, e_max]) and z_dist = 1."""
    gam1: float = 2.0       # dN/dE ~ E^-gam1 below e_break (positive number)
    gam2: float = 2.0       # dN/dE ~ E^-gam2 above e_break
    e_min: float = 1e11     # eV; e_max is ElmagConfig.e_max
    e_break: float = 1e12   # eV


def check_compatible(cfg: ElmagConfig) -> list[str]:
    """Differences between cfg and what the standalone program can do."""
    issues = []
    if isinstance(cfg.ebl, EBLTable):
        issues.append("EBL table from python (model 7) does not exist in the "
                      "standalone code; use a built-in model")
    if cfg.bfield.model == "cell":
        issues.append("b_model 'cell' is a pyelmag addition (3D); the standalone "
                      "code has 1 uniform, 2 turbulent, 3 grid")
    a, d = cfg.accuracy, STANDALONE_ACCURACY
    for k in ("ethr", "a_smp", "dz_max", "ode_eps", "ode_h1_frac", "ode_hmin_frac",
              "r_stop", "fix_boundary_step"):
        if getattr(a, k) != getattr(d, k):
            issues.append(f"accuracy.{k} = {getattr(a, k)} but the standalone code "
                          f"uses {getattr(d, k)} (hard-coded)")
    if cfg.ebl_rescale != 1.0:
        issues.append("ebl_rescale is hard-coded to 1 in the standalone code")
    if cfg.jet.profile != "gaussian":
        issues.append("the standalone jet profile is Gaussian")
    if cfg.seed != STANDALONE_SEED or cfg.field_seed is not None:
        issues.append(f"seed = {cfg.seed}, field_seed = {cfg.field_seed}: random "
                      f"numbers differ (standalone: seed {STANDALONE_SEED}, one "
                      "stream) -> only statistical agreement")
    if cfg.three_dim and cfg.jet.opening == cfg.jet.misalignment:
        issues.append("jet opening == misalignment: unscattered photons sit on "
                      "the hard cut (docs/06, item 4)")
    return issues


def _f(x):
    """number in Fortran double-precision notation, e.g. 1.0000000000d-15"""
    return f"{float(x):.10e}".replace("e", "d")


def write_inputs(cfg: ElmagConfig, rundir: str, n: int, source: Source):
    """Write the four input files (and Bgrid) for cfg into rundir and link
    the tables. Returns rundir."""
    os.makedirs(os.path.join(rundir, "Output", "AngRes"), exist_ok=True)
    tables = os.path.join(rundir, "Tables")
    if not os.path.exists(tables):
        # ELMAG opens 'Tables/...' relative to its working directory
        os.symlink(os.path.realpath(cfg.tabledir), tables)
    b, j, o, p = cfg.bfield, cfg.jet, cfg.output, cfg.plasma
    L = lambda v: ".true." if v else ".false."      # Fortran logical literal
    # one (value, comment) pair per line, in the order read_input_files reads them
    files = {
        "input_src": [
            ("2", "en_dist: broken power law"), (_f(source.gam1), "gam1"),
            (_f(source.gam2), "gam2"), (_f(cfg.e_max), "en_max (eV)"),
            (_f(source.e_min), "en_min (eV)"), (_f(source.e_break), "en_br (eV)"),
            ("1", "z_dist: single source"), (_f(0.0), "m"),
            (_f(cfg.z_source), "z_max"), (_f(j.opening), "th_jet (deg)"),
            (_f(j.misalignment), "th_jetx (deg)")],
        "input_b": [
            (str(b.model_id), "b_model"), (_f(b.b_rms), "B_rms (G)"),
            (_f(b.l_c), "L_c (Mpc)"), (_f(b.spectral_index), "gamma"),
            (_f(b.l_max_over_lc), "L_max/L_c"), (_f(b.l_min_over_lc), "L_min/L_c"),
            (str(b.n_modes), "n_k"), (_f(b.helicity), "helicity")]
            # lines 9-11 (grid size) must be present even without a grid
            + [(str(len(b.grid[i]) if b.grid is not None else 10), f"n{c} grid")
               for i, c in enumerate("xyz")],
        "input_oth": [
            (L(cfg.three_dim), "three_dim"), (str(cfg.ebl_model_id()), "EBL_model"),
            (str(n), "nmax"), (L(o.psf_tophat), "psf_homo"),
            (str(o.skymap_nx), "n_binx"), (str(o.skymap_ny), "n_biny"),
            (str(o.skymap_bins_per_deg), "n_bind"), (str(o.skymap_shiftx), "shiftx"),
            (str(len(o.t_bins)), "n_bint")] + [(_f(t), "t_bins") for t in o.t_bins],
        "input_pls": [
            (p.model.upper(), "instability model"), (_f(p.t_igm), "T_igm (K)"),
            (_f(p.n_igm), "n_igm (cm^-3)"), (_f(p.luminosity), "L (erg/s)"),
            (_f(p.scale), "f_scale")],
    }
    for name, lines in files.items():
        with open(os.path.join(rundir, name), "w") as fh:
            # list-directed read(1,*) takes the first value of a line and
            # ignores the rest, so the '! comment' is harmless
            fh.writelines(f"{v:<20s} ! {c}\n" for v, c in lines)
    if b.model == "grid":
        x, y, z, B = (np.asarray(a, float) for a in b.grid)
        # ravel() of 'ij'-indexed grids (C order) varies z fastest, as
        # ELMAG's read loop (do i; do j; do k) expects
        X, Y, Z = np.meshgrid(x, y, z, indexing="ij")         # z fastest
        np.savetxt(os.path.join(rundir, "Bgrid"),
                   np.column_stack([X.ravel(), Y.ravel(), Z.ravel(),
                                    B.reshape(-1, 3)]))
    return rundir


def read_output(rundir: str, n_bint: int | None = None) -> dict:
    """Read the files the standalone program wrote to rundir/Output."""
    out = os.path.join(rundir, "Output")
    d = {}
    s = np.loadtxt(os.path.join(out, "spec_diff_303"))
    d["E"], d["spec_gamma"], d["spec_lepton"] = s[:, 0], s[:, 1], s[:, 2]
    s = np.loadtxt(os.path.join(out, "spec_95_303"))
    d["gamma_in_psf"], d["gamma_out_psf"] = s[:, 1], s[:, 2]
    d["spec_t"] = np.loadtxt(os.path.join(out, "spec_t_303"))[:, 1:]
    maps = []
    k = 1
    # one map per time bin: 'angle_matrix_303 1', '... 2', ... (space in the name)
    while os.path.exists(os.path.join(out, "AngRes", f"angle_matrix_303 {k}")) \
            and (n_bint is None or k <= n_bint):
        # skiprows=1: the first line holds th_jetx, n_binx, n_biny, shiftx, n_bind
        maps.append(np.loadtxt(os.path.join(out, "AngRes", f"angle_matrix_303 {k}"),
                               skiprows=1))
        k += 1
    if maps:
        d["maps"] = np.array(maps)
    return d


def run_standalone(exe: str, cfg: ElmagConfig, n: int, source: Source,
                   rundir: str = "elmag_standalone_run", timeout=None) -> dict:
    """Write the inputs, run the compiled ELMAG and return read_output()."""
    exe = os.path.realpath(exe)
    if not os.access(exe, os.X_OK):
        raise FileNotFoundError(f"standalone ELMAG executable not found: {exe}")
    write_inputs(cfg, rundir, n, source)
    t0 = time.time()
    # run inside rundir: ELMAG reads input_* and writes Output/ relative to cwd
    r = subprocess.run([exe], cwd=rundir, capture_output=True, text=True,
                       timeout=timeout)
    with open(os.path.join(rundir, "stdout.log"), "w") as fh:
        fh.write(r.stdout + r.stderr)
    if r.returncode != 0:
        raise RuntimeError(f"ELMAG exited with {r.returncode}; see {rundir}/stdout.log "
                           f"and {rundir}/error")
    d = read_output(rundir, len(cfg.output.t_bins))
    d["runtime_s"] = time.time() - t0
    d["stdout"] = r.stdout
    return d
