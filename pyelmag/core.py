"""
Python driver for the ELMAG 3.03 f2py extension (_elmagcore).

IMPORTANT: the Fortran code keeps its state in module (global) variables.
There is therefore exactly ONE ELMAG instance per Python process. Creating a
second :class:`Elmag` and calling ``setup()`` re-initialises the shared
Fortran state. For parallel runs use separate processes
(:func:`run_parallel`), never threads.

Fatal ELMAG errors call Fortran ``STOP``, which terminates the Python
interpreter. Run production jobs in worker processes / batch scripts.
"""
from __future__ import annotations

import copy
import logging
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import tqdm

import numpy as np

from . import _elmagcore as _core
from .config import ElmagConfig, EBLTable, PLASMA_MODELS, config_to_dict
from .events import EventList, COLUMNS, VECTOR_COLUMNS
from . import spectra

log = logging.getLogger(__name__)

MPC_CM = 3.086e24
SPECIES = {"gamma": 0, "photon": 0, "electron": 1, "positron": -1}


class Elmag:
    """Thin, stateful wrapper around the ELMAG Fortran core.

    Examples
    --------
    >>> from pyelmag import Elmag, ElmagConfig, BField, Jet, Bins
    >>> cfg = ElmagConfig(z_source=0.14, e_max=1e14, ebl="dominguez",
    ...                   bfield=BField(b_rms=1e-15, l_c=1.0),
    ...                   jet=Jet(opening=6., misalignment=0.))
    >>> sim = Elmag(cfg).setup()
    >>> ev = sim.run_spectrum(spectra.power_law(2.0), n=10_000, e_min=1e11)
    >>> eb, dnde, err = ev.spectrum(Bins.log(1e8, 1e14, 30), theta_max=0.5)
    >>> E = eb.centers
    """

    _active = None   # the instance whose parameters are currently in Fortran

    def __init__(self, config: ElmagConfig | None = None, **overrides):
        self.config = copy.deepcopy(config) if config is not None else ElmagConfig()
        for k, v in overrides.items():
            if not hasattr(self.config, k):
                raise AttributeError(f"ElmagConfig has no field {k!r}")
            setattr(self.config, k, v)
        self.core = _core            # direct access to the f2py module
        self.n_injected = 0          # primaries since last reset (for histograms)
        self._ready = False

    # ------------------------------------------------------------------ set-up
    def setup(self) -> "Elmag":
        """Push the configuration into Fortran and tabulate the rates.

        Must be called again after any change of the configuration
        (EBL, e_max, ethr, ebl_rescale, B-field, jet misalignment ...).
        """
        cfg, c = self.config, _core
        # f2py exposes Fortran module variables as attributes of these objects;
        # assigning to them writes directly into the Fortran globals
        uv, el = c.user_variables, c.event_list
        acc, jet, out, bf, pl = cfg.accuracy, cfg.jet, cfg.output, cfg.bfield, cfg.plasma

        if cfg.three_dim and bf.b_rms <= 0:
            warnings.warn("b_rms <= 0 in 3D mode: using straight lines; "
                          "consider a tiny value like 1e-20 G instead")
        if not os.path.isfile(os.path.join(cfg.tabledir, "redshift")):
            raise FileNotFoundError(f"ELMAG tables not found in {cfg.tabledir}")

        # join with "" appends the trailing '/': Fortran concatenates
        # tabledir//'n_Dom.dat' etc. without a separator
        c.set_tabledir(os.path.join(cfg.tabledir, ""))
        uv.three_dim = int(cfg.three_dim)      # Fortran logicals are set as 0/1
        uv.ebl_model = cfg.ebl_model_id()
        uv.ir_rescale = cfg.ebl_rescale
        uv.en_max = cfg.e_max                  # also the top of the rate tables
        uv.z_max = cfg.z_source                # ELMAG name of the source redshift
        uv.ethr = acc.ethr
        uv.a_smp = acc.a_smp
        uv.dz_max = acc.dz_max
        uv.ode_eps = acc.ode_eps
        uv.ode_h1_frac = acc.ode_h1_frac
        uv.ode_hmin_frac = acc.ode_hmin_frac
        if not 0.0 < acc.r_stop < 1.0:
            raise ValueError("accuracy.r_stop must be in (0, 1)")
        uv.r_stop = acc.r_stop
        uv.fix_boundary = int(acc.fix_boundary_step)
        uv.th_jet = jet.opening                # half-opening angle (deg)
        uv.th_jetx = jet.misalignment          # viewing angle (deg)
        uv.jet_profile = {"gaussian": 1, "uniform": 0}[jet.profile]
        uv.psf_homo = int(out.psf_tophat)
        uv.verbose = cfg.verbose

        if isinstance(cfg.ebl, EBLTable):
            t = cfg.ebl
            o = np.argsort(t.eps)[::-1]      # ELMAG expects decreasing energies
            # asfortranarray: column-major copy, so f2py passes the 2D array
            # without an extra transposed temporary
            c.set_ebl_table(np.asarray(t.eps, float)[o], np.asarray(t.z, float),
                            np.asfortranarray(np.asarray(t.dnde, float)[o]))

        c.set_bfield(bf.model_id, bf.b_rms, bf.l_c, bf.spectral_index,
                     bf.l_max_over_lc, bf.l_min_over_lc, bf.n_modes, bf.helicity)
        if bf.model == "grid":
            if bf.grid is None:
                raise ValueError("BField(model='grid') needs grid=(x, y, z, B)")
            x, y, z, B = (np.asarray(a, float) for a in bf.grid)
            c.set_bgrid(x, y, z, np.asfortranarray(B))
        fseed = cfg.field_seed if cfg.field_seed is not None else cfg.seed
        if bf.model == "cell":
            # random shift of the cell grid (reproducible from the field seed),
            # so that the source does not sit exactly on a cell corner
            off = (np.random.default_rng(fseed).random(3) if bf.cell_offset is None
                   else np.asarray(bf.cell_offset, float))
            c.set_bcell(int(fseed), off)
        c.set_plasma(PLASMA_MODELS[pl.model.upper()], pl.t_igm, pl.n_igm,
                     pl.luminosity, pl.scale)
        c.set_skymap(out.skymap_nx, out.skymap_ny, out.skymap_bins_per_deg,
                     out.skymap_shiftx, np.asarray(out.t_bins, float))

        el.store_events = int(out.store_events)
        el.store_leptons = int(out.store_leptons)
        el.store_vectors = int(out.store_vectors and cfg.three_dim)   # only defined in 3D
        el.fill_hist = int(out.fill_hist)
        el.fill_skymap = int(out.fill_skymap)
        el.ev_emin = out.ev_emin
        el.ev_thmax = out.ev_thmax
        el.ev_max = out.ev_max

        # The turbulent field is drawn inside init from the random stream.
        # field_seed None: one stream (as in the standalone code); otherwise
        # the field uses field_seed and the cascades are re-seeded with seed.
        c.set_seed(fseed)
        t0 = time.time()
        c.init_simulation()        # reads/tabulates EBL + rates, draws the field modes
        if cfg.field_seed is not None:
            c.set_seed(cfg.seed)
        log.info("ELMAG initialised in %.2fs", time.time() - t0)

        self.n_injected = 0
        self._ready = True
        Elmag._active = self       # remember who owns the (global) Fortran state
        return self

    def _check(self):
        if not self._ready:
            raise RuntimeError("call setup() first")
        if Elmag._active is not self:
            raise RuntimeError("another Elmag instance re-initialised the Fortran "
                               "core; call setup() again")

    def reset(self):
        """Zero the ELMAG histograms / sky maps and the event buffer."""
        self._check()
        _core.reset_results()
        self.n_injected = 0

    # ------------------------------------------------------------------- runs
    def run(self, energies, weights=None, z=None, species="gamma", p0=None,
            chunk: int = 5000, progress: bool = False) -> EventList:
        """Cascade the given primaries and return all particles at the observer.

        Parameters
        ----------
        energies : array of primary energies in eV (<= config.e_max)
        weights : primary weights (default 1)
        z : primary redshifts (default config.z_source)
        species : 'gamma', 'electron' or 'positron'
        p0 : proposal density of the energies (stored for later re-weighting)
        chunk : number of primaries per Fortran call (event buffer is emptied
            after each chunk)
        """
        self._check()
        cfg = self.config
        E = np.atleast_1d(np.asarray(energies, float))
        n = len(E)
        # scalars or arrays -> arrays of length n; .copy() because
        # broadcast_to returns a read-only view and f2py needs real arrays
        W = np.ones(n) if weights is None else np.broadcast_to(np.asarray(weights, float), (n,)).copy()
        Z = np.full(n, cfg.z_source) if z is None else np.broadcast_to(np.asarray(z, float), (n,)).copy()
        P = np.full(n, np.nan) if p0 is None else np.broadcast_to(np.asarray(p0, float), (n,)).copy()
        if E.max() > cfg.e_max * (1 + 1e-9):     # 1e-9: tolerate round-off at the edge
            raise ValueError(f"primary energy {E.max():.3e} eV > e_max={cfg.e_max:.3e} eV "
                             "(rate tables end at e_max)")
        if E.min() <= cfg.accuracy.ethr:
            raise ValueError("primary energies must be above accuracy.ethr")
        icq = SPECIES[species]

        el = _core.event_list
        parts = []
        t0 = time.time()
        for i0 in range(0, n, chunk):
            i1 = min(n, i0 + chunk)
            _core.clear_events()                 # empty the Fortran event buffer
            # cascade primaries i0..i1-1 entirely in Fortran; the offset i0
            # makes the stored primary ids global (ev_prim = i0 + 1 ... i1)
            _core.run_batch(E[i0:i1], W[i0:i1], Z[i0:i1], icq, i0)
            parts.append(self._fetch_events())   # copy the buffer to numpy
            if el.ev_overflow:                   # set in Fortran when ev_max was hit
                warnings.warn("event buffer overflow (ev_max reached): events lost; "
                              "reduce chunk or tighten ev_emin / ev_thmax")
            if progress:
                log.info("%d/%d primaries, %.1fs", i1, n, time.time() - t0)
        self.n_injected += n

        cols = {k: np.concatenate([p[k] for p in parts]) if parts else np.zeros(0)
                for k in COLUMNS}
        extra = {}
        if parts and VECTOR_COLUMNS[0] in parts[0]:      # only with store_vectors
            extra = {k: np.concatenate([p[k] for p in parts]) for k in VECTOR_COLUMNS}
        meta = dict(z_source=cfg.z_source, three_dim=cfg.three_dim,
                    jet_profile=cfg.jet.profile, jet_opening=cfg.jet.opening,
                    jet_misalignment=cfg.jet.misalignment, ethr=cfg.accuracy.ethr,
                    # n_kc: particles dropped because the RK integration failed
                    species=species, bad_particles=int(_core.user_result.n_kc),
                    config=config_to_dict(cfg))
        return EventList(**cols, primaries=dict(e0=E, w0=W, z0=Z, p0=P),
                         meta=meta, extra=extra)

    @staticmethod
    def _fetch_events():
        el = _core.event_list
        n = int(el.n_ev)
        if n == 0:
            z = np.zeros(0)
            out = dict(e=z, thx=z, thy=z, dt=z, w=z, thjet=z,
                       icq=np.zeros(0, int), prim=np.zeros(0, int))
            if el.store_vectors:
                out.update({k: z for k in VECTOR_COLUMNS})
            return out
        # The buffers are larger than n (capacity); only the first n entries
        # are valid. np.array(...) copies, because f2py returns views on Fortran
        # memory that is re-used or re-allocated by the next run_batch.
        out = dict(e=np.array(el.ev_e[:n]), thx=np.array(el.ev_thx[:n]),
                    thy=np.array(el.ev_thy[:n]), dt=np.array(el.ev_dt[:n]),
                    w=np.array(el.ev_w[:n]), thjet=np.array(el.ev_thjet[:n]),
                    # Fortran ids start at 1 -> 0-based row index into primaries
                    icq=np.array(el.ev_icq[:n]), prim=np.array(el.ev_prim[:n]) - 1)
        if el.store_vectors:
            for k in VECTOR_COLUMNS:
                out[k] = np.array(getattr(el, "ev_" + k)[:n])
        return out

    def run_spectrum(self, spectrum, n: int, e_min: float, e_max: float | None = None,
                     rng=None, **kw) -> EventList:
        """Primaries log-uniform in [e_min, e_max] weighted to dN/dE = spectrum(E)."""
        e_max = self.config.e_max if e_max is None else e_max
        E, p = spectra.sample_log_uniform(n, e_min, e_max, rng)
        ev = self.run(E, weights=spectrum(E) / p, p0=p, **kw)
        # record what the weights mean (-> meta['injection'], FITS header)
        ev.meta["injection"] = dict(spectrum=spectra.describe(spectrum),
                                    e_min=e_min, e_max=e_max, sampling="log-uniform")
        return ev

    def run_source(self, n: int, gam1: float, gam2: float, e_min: float,
                   e_break: float) -> EventList:
        """Primaries drawn by ELMAG's own sampler (initial_particle, en_dist=2):
        E log-uniform in [e_min, config.e_max], weight
        (E/e_break)^(1-gam) * ln(e_max/e_min), gam = gam1 below / gam2 above
        e_break. Same random sequence as the standalone program -> use this
        for one-to-one comparisons (see pyelmag.standalone)."""
        self._check()
        cfg, uv = self.config, _core.user_variables
        uv.en_dist, uv.z_dist = 2, 1     # broken power law, single source (input_src)
        uv.gam1, uv.gam2, uv.en_min, uv.en_br = gam1, gam2, e_min, e_break
        _core.clear_events()
        E, W, Z = _core.run_source(n, 0) # Fortran draws and returns the primaries
        self.n_injected += n
        ev = self._fetch_events()
        extra = {k: ev.pop(k) for k in VECTOR_COLUMNS if k in ev}   # optional columns
        # proposal density of ELMAG's log-uniform sampling, for reweight()
        P = 1.0 / (E * np.log(cfg.e_max / e_min))
        meta = dict(z_source=cfg.z_source, three_dim=cfg.three_dim,
                    jet_profile=cfg.jet.profile, jet_opening=cfg.jet.opening,
                    jet_misalignment=cfg.jet.misalignment, ethr=cfg.accuracy.ethr,
                    species="gamma", bad_particles=int(_core.user_result.n_kc),
                    source=dict(gam1=gam1, gam2=gam2, e_min=e_min, e_break=e_break),
                    config=config_to_dict(cfg))
        return EventList(**ev, primaries=dict(e0=E, w0=W, z0=Z, p0=P),
                         meta=meta, extra=extra)

    def run_monoenergetic(self, energy: float, n: int, **kw) -> EventList:
        """n primaries with identical energy (weight 1 each)."""
        return self.run(np.full(n, float(energy)), **kw)

    # ------------------------------------------------- original ELMAG output
    def histograms(self) -> dict:
        """The original ELMAG 1D histograms, normalised like ``user_output``.

        All spectra are E^2 dN/dE [eV] per injected primary (weights included)
        on 80 log bins between ``ethr`` and ``e_max``.

        Returns
        -------
        dict
            Keys ``E``, ``spec_gamma``, ``spec_lepton``, ``gamma_in_psf``,
            ``gamma_out_psf`` and ``spec_t`` (shape (80, 7): time-delay
            decades dt < 10 yr, 10-100 yr, ...).
        """
        self._check()
        ur, cfg = _core.user_result, self.config
        n = max(self.n_injected, 1)      # avoid division by zero before any run
        nb = ur.spec.shape[0]            # 81: the last bin collects overflow
        i = np.arange(1, nb)
        # log bin centres, as written by user_output in user303.f90
        E = cfg.accuracy.ethr * (cfg.e_max / cfg.accuracy.ethr) ** ((i - 0.5) / (nb - 1))
        return dict(E=E,
                    spec_gamma=ur.spec[:-1, 0] / n, spec_lepton=ur.spec[:-1, 1] / n,
                    gamma_in_psf=ur.gam_th[:-1, 0] / n, gamma_out_psf=ur.gam_th[:-1, 1] / n,
                    spec_t=ur.spec_t[:-1, :] / n)

    def skymaps(self) -> dict:
        """The original ELMAG sky maps (only if output.fill_skymap=True)."""
        self._check()
        ur, out = _core.user_result, self.config.output
        nx, ny, nd = out.skymap_nx, out.skymap_ny, out.skymap_bins_per_deg
        # pixel centres in degrees (see docs/04, "Sky maps")
        x = (np.arange(1, nx + 1) - nx / 2) / nd + out.skymap_shiftx
        y = (np.arange(1, ny + 1) - ny / 2) / nd
        return dict(maps=np.array(ur.anobs) / max(self.n_injected, 1),
                    theta_x=x, theta_y=y, t_bins=np.array(ur.t_bins),
                    n_registered=np.array(ur.n_reg))

    # ------------------------------------------------------------ diagnostics
    def interaction_length(self, energy, z=0.0, species="gamma"):
        """Mean free path in Mpc from ELMAG's tabulated rates."""
        self._check()
        icq = abs(SPECIES[species])      # e- and e+ have the same rates
        E = np.atleast_1d(energy)
        r = np.array([_core.interaction_rate(e, z, icq) for e in E])   # in 1/cm
        with np.errstate(divide="ignore"):       # rate 0 below threshold -> inf
            return 1.0 / (r * MPC_CM)

    @staticmethod
    def psf95(energy):
        """95% containment radius [deg] of the PSF hard-coded in ELMAG."""
        return np.array([_core.psf95(e) for e in np.atleast_1d(energy)])


# ------------------------------------------------------------------ parallel
def _worker(cfg, E, W, P, species, seed):
    cfg = copy.deepcopy(cfg)
    if cfg.field_seed is None:
        cfg.field_seed = cfg.seed       # same B-field realisation in all workers
    cfg.seed = seed
    sim = Elmag(cfg).setup()
    return sim.run(E, weights=W, p0=P, species=species)


def run_parallel(config: ElmagConfig, energies, weights=None, p0=None,
                 species="gamma", n_workers: int = 4) -> EventList:
    """Split the primaries over n_workers processes (spawned: fresh Fortran state).

    All workers use the same turbulent B-field (config.field_seed, default
    config.seed) and different cascade seeds.
    """
    E = np.asarray(energies, float)
    W = np.ones_like(E) if weights is None else np.asarray(weights, float)
    P = np.full_like(E, np.nan) if p0 is None else np.asarray(p0, float)
    idx = np.array_split(np.arange(len(E)), n_workers)   # nearly equal shares
    # 'spawn' starts fresh interpreters: each worker loads its own copy of the
    # Fortran module (with 'fork' they would inherit the parent's global state)
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(n_workers, mp_context=ctx) as ex:
        # worker k gets its own cascade seed; the field seed stays the same
        futs = [ex.submit(_worker, config, E[i], W[i], P[i], species,
                          config.seed + 1000 * (k + 1)) for k, i in enumerate(idx)]
        parts = [f.result() for f in futs]       # keeps the order of the primaries
    return EventList.concatenate(parts)
