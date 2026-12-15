"""
Unbinned ELMAG output: one entry per particle that reached the observer.

Columns (all numpy arrays of equal length):
    e      energy at z=0 [eV]
    thx    observed angle in x [deg] (3D); in 1.5D mode: total angle theta
    thy    observed angle in y [deg] (3D only, 0 in 1.5D)
    dt     time delay w.r.t. a straight line [years]
    w      weight (primary weight x thinning weights x jet weight)
    thjet  emission angle of the primary w.r.t. the jet axis [deg] (3D, -1 otherwise)
    icq    0 photon, +-1 electron/positron
    prim   index (0-based) into the primaries table

Optional columns (Output(store_vectors=True), 3D photons; NaN otherwise),
kept in ``EventList.extra``:
    rx, ry, rz   arrival point on the observer sphere (unit vector)
    vx, vy, vz   arrival direction (unit vector)
both in the simulation frame (all primaries emitted along
(sin th_jetx, 0, cos th_jetx)). Used by :meth:`EventList.transport`.

Primaries table (dict of arrays, one entry per injected particle):
    e0, w0, z0, p0   energy, weight, redshift, proposal density p(E0)
                     (p0 = nan for mono-energetic injection)

Normalisation: the expectation value of sum(w)/n_primaries over an
observable bin equals the number of particles in that bin per injected
"unit" of the spectrum used for the weights.
"""
from __future__ import annotations

import json
import warnings
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from .bins import Bins, as_bins

COLUMNS = ("e", "thx", "thy", "dt", "w", "thjet", "icq", "prim")
VECTOR_COLUMNS = ("rx", "ry", "rz", "vx", "vy", "vz")

#: unit and description of every column (used for astropy / FITS output)
COLUMN_INFO = {
    "e": ("eV", "energy at the observer (z=0)"),
    "thx": ("deg", "observed angle x (1.5D: total angle)"),
    "thy": ("deg", "observed angle y (0 in 1.5D)"),
    "dt": ("yr", "time delay w.r.t. straight line"),
    "w": ("", "weight per event"),
    "thjet": ("deg", "emission angle w.r.t. jet axis (-1 if n/a)"),
    "icq": ("", "0 photon, +-1 electron/positron"),
    "prim": ("", "row index of the primary in PRIMARIES"),
    "rx": ("", "arrival point x, unit vector, sim. frame"),
    "ry": ("", "arrival point y, unit vector, sim. frame"),
    "rz": ("", "arrival point z, unit vector, sim. frame"),
    "vx": ("", "arrival direction x, unit vector, sim. frame"),
    "vy": ("", "arrival direction y, unit vector, sim. frame"),
    "vz": ("", "arrival direction z, unit vector, sim. frame"),
    "e0": ("eV", "injected energy"),
    "w0": ("", "primary weight = spectrum(e0)/p0"),
    "z0": ("", "injection redshift"),
    "p0": ("1/eV", "proposal density of e0 (nan: mono-energetic)"),
    "ibin": ("", "injection bin (bin-by-bin runs)"),
    "job": ("", "job number (combined runs)"),
}


@dataclass
class EventList:
    e: np.ndarray
    thx: np.ndarray
    thy: np.ndarray
    dt: np.ndarray
    w: np.ndarray
    thjet: np.ndarray
    icq: np.ndarray
    prim: np.ndarray
    primaries: dict = field(default_factory=dict)
    meta: dict = field(default_factory=dict)
    extra: dict = field(default_factory=dict)   # optional per-event columns

    # ------------------------------------------------------------------ basics
    def __len__(self):
        return len(self.e)

    @property
    def n_primaries(self) -> int:
        """number of injected primaries = the normalisation of all histograms"""
        return len(self.primaries.get("e0", []))

    @property
    def theta(self) -> np.ndarray:
        """total observed angle [deg]"""
        return np.hypot(self.thx, self.thy)      # sqrt(thx^2 + thy^2)

    @property
    def direct(self) -> np.ndarray:
        """Boolean mask: photons that reached the observer without interacting
        (the primary itself). ELMAG gives them exactly dt = 0 (and theta = 0
        before transport()); every cascade photon has dt > 0. At most one per
        primary; its energy is ~e0/(1+z0) (0.1 % lower: stepwise adiabatic loss)."""
        return (self.icq == 0) & (self.dt == 0.0)

    @property
    def e0(self) -> np.ndarray:
        """energy of the primary of every event"""
        return self.primaries["e0"][self.prim]   # fancy indexing: one entry per event

    @classmethod
    def empty(cls):
        z = np.zeros(0)
        # 6 float columns (e ... thjet), then the integer columns icq and prim
        return cls(z, z, z, z, z, z, np.zeros(0, int), np.zeros(0, int),
                   primaries={k: np.zeros(0) for k in ("e0", "w0", "z0", "p0")})

    def select(self, mask) -> "EventList":
        """subset of events (primaries table is shared -> normalisation kept)"""
        # positional arguments in the order of COLUMNS (= dataclass field order)
        return EventList(*(getattr(self, c)[mask] for c in COLUMNS),
                         primaries=self.primaries, meta=dict(self.meta),
                         extra={k: v[mask] for k, v in self.extra.items()})

    def select_primaries(self, mask) -> "EventList":
        """Keep only the primaries in mask (bool array over the primaries
        table) and their events. Unlike select(), the primaries table is
        reduced too, so n_primaries -- the normalisation -- changes."""
        keep = np.asarray(mask, bool)
        # old primary row -> new row in the reduced table (-1 = removed)
        new_index = np.full(len(keep), -1)
        new_index[keep] = np.arange(keep.sum())
        m = keep[self.prim]                  # events whose primary is kept
        out = EventList(*(getattr(self, c)[m] for c in COLUMNS),
                        primaries={k: v[keep] for k, v in self.primaries.items()},
                        meta=dict(self.meta),
                        extra={k: v[m] for k, v in self.extra.items()})
        out.prim = new_index[self.prim[m]]   # re-point events to the new rows
        return out

    def cut(self, e_min=None, e_max=None, theta_max=None, dt_max=None,
            dt_min=None, photons_only=True) -> "EventList":
        """Subset of events passing all given cuts (None = no cut).

        Parameters
        ----------
        e_min, e_max : float, optional
            Energy range in eV: keep ``e_min <= E < e_max``.
        theta_max : float, optional
            Keep ``sqrt(thx**2 + thy**2) <= theta_max`` (deg).
        dt_max : float, optional
            Keep ``dt <= dt_max`` (years).
        dt_min : float, optional
            Keep ``dt > dt_min`` (years, strict). ``dt_min=0`` keeps only
            cascade photons, because unscattered primaries have exactly
            ``dt = 0``.
        photons_only : bool
            Keep only ``icq == 0`` (default True).

        Notes
        -----
        The primaries table is shared, so the normalisation is unchanged.
        """
        m = np.ones(len(self), bool)         # start with all events, AND each cut
        if photons_only:
            m &= self.icq == 0
        if e_min is not None:
            m &= self.e >= e_min
        if e_max is not None:
            m &= self.e < e_max
        if theta_max is not None:
            m &= self.theta <= theta_max
        if dt_max is not None:
            m &= self.dt <= dt_max
        if dt_min is not None:
            m &= self.dt > dt_min            # strict: dt_min=0 removes the direct photons
        return self.select(m)

    @classmethod
    def concatenate(cls, lists) -> "EventList":
        """merge event lists of independent runs (primary ids are shifted)"""
        lists = [l for l in lists if l is not None]
        if not lists:
            return cls.empty()
        out, prims, off = {c: [] for c in COLUMNS}, {}, 0
        # optional columns survive only if every list has them
        ext_keys = set.intersection(*(set(l.extra) for l in lists))
        ext = {k: [] for k in ext_keys}
        for l in lists:
            for c in COLUMNS:
                # 'prim' points into this list's primaries table, which is
                # appended after 'off' rows of the previous lists -> shift it
                out[c].append(getattr(l, c) + (off if c == "prim" else 0))
            for k in ext_keys:
                ext[k].append(l.extra[k])
            for k, v in l.primaries.items():
                prims.setdefault(k, []).append(v)
            off += l.n_primaries
        return cls(*(np.concatenate(out[c]) for c in COLUMNS),
                   primaries={k: np.concatenate(v) for k, v in prims.items()},
                   meta=dict(lists[0].meta),
                   extra={k: np.concatenate(v) for k, v in ext.items()})

    # -------------------------------------------------------------- reweighting
    def reweight(self, spectrum) -> "EventList":
        """New weights for a different injection spectrum, without re-simulating.

        Every primary gets the weight w0_new = spectrum(e0) / p0, and every
        event of that primary is rescaled by w0_new / w0_old. This is exact,
        because the cascade itself does not depend on the weights (thinning
        and jet weights inside ``w`` are kept).

        Parameters
        ----------
        spectrum : callable
            dN/dE as a function of the injected energy E [eV] in the SOURCE
            frame (energy at emission; all parameters such as e_cut too;
            numpy array in, array out), in any units and normalisation. The
            results of
            spectrum(), histogram(), sky_map() ... are then in the same
            units, per primary. Use the functions in :mod:`pyelmag.spectra`:

            * ``power_law(index, e0=1e12, norm=1)``
            * ``power_law_cutoff(index, e_cut, e0=1e12, norm=1)``
            * ``broken_power_law(index1, index2, e_break, norm=1)``
            * ``log_parabola(alpha, beta, e0=1e12, norm=1)``

            or any own function, e.g. ``lambda E: E**-2 * np.exp(-(E/1e13)**2)``.
            Those from pyelmag.spectra are recorded with their parameters in
            meta['injection'] (also in the FITS header); for own functions
            only the name is recorded.

        Returns
        -------
        EventList
            A new event list (the original is unchanged) with the new event
            weights ``w`` and primary weights ``primaries['w0']``.

        Notes
        -----
        * Requires the proposal density p0 of the primaries, i.e. energies
          that were sampled: Elmag.run_spectrum, run_simulation.py
          (spectrum mode) or bin-by-bin with sampling='log-uniform'.
          Mono-energetic runs (run_monoenergetic, sampling='center') raise
          ValueError.
        * The new spectrum is only represented within the simulated energy
          range [e_min, e_max] of the primaries; outside of it the injected
          flux is effectively zero.
        * Primaries whose old weight was 0 (old spectrum 0 at their energy)
          stay at weight 0.
        * Bin-by-bin event lists: reweight each bin separately (every bin is
          normalised by its own primaries), i.e. use
          ``BinByBinResult.from_eventlist(ev).observed_spectrum(spectrum, ...)``
          instead of reweighting the combined list.

        Example
        -------
        >>> soft = ev.reweight(spectra.power_law_cutoff(2.4, e_cut=5e12))
        >>> eb, dnde, err = soft.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2)
        """
        p0 = self.primaries["p0"]
        if np.any(~np.isfinite(p0)):           # p0 = nan: energies were not sampled
            raise ValueError("primaries have no proposal density (mono-energetic "
                             "injection); use BinByBinResult.observed_spectrum")
        e0, w0 = self.primaries["e0"], self.primaries["w0"]
        new_w0 = spectrum(e0) / p0             # importance weight for the new spectrum
        # factor new/old per primary; 0 where the old weight was 0 (no div. by 0)
        scale = np.divide(new_w0, w0, out=np.zeros_like(w0), where=w0 != 0)
        new = self.select(slice(None))         # copy of all events
        # every event inherits its primary's factor (thinning and jet weights
        # inside w are unaffected because they multiply the primary weight)
        new.w = self.w * scale[self.prim]
        new.primaries = dict(self.primaries, w0=new_w0)
        if "injection" in new.meta:          # the weights now refer to 'spectrum'
            from .spectra import describe
            new.meta["injection"] = dict(new.meta["injection"], spectrum=describe(spectrum))
        return new

    def reweight_jet(self, sigma_deg: float, cut_deg: Optional[float] = None,
                     ) -> "EventList":
        """Apply a Gaussian jet profile exp(-thjet^2 / 2 sigma^2) afterwards.

        Only meaningful if the simulation used Jet(profile='uniform') and an
        opening angle >= cut_deg (the opening angle is also a hard cut).
        """
        if self.meta.get("jet_profile", "gaussian") != "uniform":
            raise ValueError("simulate with Jet(profile='uniform') to re-weight the jet")
        w = self.w * np.exp(-self.thjet ** 2 / (2 * sigma_deg ** 2))
        if cut_deg is not None:
            w = np.where(self.thjet <= cut_deg, w, 0.0)   # weight 0 outside the cone
        new = self.select(slice(None))         # copy of all events
        new.w = w
        return new

    # ------------------------------------------------- exact geometry
    def transport(self, misalignment: Optional[float] = None,
                  opening: Optional[float] = None, profile: Optional[str] = None,
                  hard_cut: bool = True, random_azimuth: bool = False,
                  rng=None) -> "EventList":
        """Exact (all-angle) version of ELMAG's observer rotation.

        ELMAG emits every primary in the same direction p0 and rotates each
        detected photon so that its arrival point R on the sphere lands on the
        line of sight (z axis), using small-angle differences of atan
        angles (angle_delay_3d). Here the rotation Q is the exact minimal
        rotation R -> z (= parallel transport of the arrival direction along
        the great circle from R to the line of sight, Rodrigues formula).

        For each photon:

        * observed direction ``d = Q v``; sky position ``-d`` (angles thx, thy)
        * emission direction ``e = Q p0``
        * jet weight ``f(angle(e, j))`` with ``j = (sin m, 0, cos m)``

        Because p0 only fixes the simulation frame, the misalignment m, the
        opening angle and the jet profile can be chosen here, after the run.
        For this, simulate with Jet(profile='uniform', opening=180) so that
        ELMAG neither weights nor cuts (any misalignment for p0 is fine).
        If the simulation used the Gaussian profile, that weight is divided
        out first.

        Needs ``Output(store_vectors=True)``.

        Parameters
        ----------
        misalignment, opening : float, optional
            In deg; default: the values of the simulation.
        profile : str, optional
            ``'gaussian'`` or ``'uniform'``; default: the simulation's.
        hard_cut : bool
            Zero weight if ``angle(e, j) > opening`` (as ELMAG does).
        random_azimuth : bool
            Additionally rotate every event by a random angle about the line
            of sight (the remaining freedom of Q). This makes the estimate
            independent of the assumption that the cascade is axially
            symmetric around p0; it adds noise.

        Returns
        -------
        EventList
            A new event list with thx, thy, thjet and w replaced; photons
            without vectors are dropped.
        """
        if not set(VECTOR_COLUMNS) <= set(self.extra):
            raise ValueError("simulate with Output(store_vectors=True) (3D only)")
        m = self.meta
        sim_mis = float(m.get("jet_misalignment", 0.0))
        sim_open = float(m.get("jet_opening", 180.0))
        sim_prof = m.get("jet_profile", "gaussian")
        mis = sim_mis if misalignment is None else misalignment
        opening = sim_open if opening is None else opening
        profile = sim_prof if profile is None else profile

        # only photons that have vectors (NaN for e+- and 1.5D events)
        ev = self.select(np.isfinite(self.extra["rx"]) & (self.icq == 0))
        R = np.column_stack([ev.extra[k] for k in ("rx", "ry", "rz")])   # (n, 3) arrival points
        V = np.column_stack([ev.extra[k] for k in ("vx", "vy", "vz")])   # (n, 3) directions
        a0 = np.radians(sim_mis)
        # emission direction of every primary in the simulation (the jet axis
        # of the run), repeated for every event without copying
        P = np.broadcast_to([np.sin(a0), 0.0, np.cos(a0)], R.shape)

        # minimal rotation R -> z: axis k = R x z / |R x z|, angle beta with
        # sin(beta) = |R x z| = sqrt(Rx^2 + Ry^2), cos(beta) = R.z = Rz
        sinb = np.hypot(R[:, 0], R[:, 1])
        cosb = R[:, 2]
        with np.errstate(invalid="ignore", divide="ignore"):
            k = np.column_stack([R[:, 1], -R[:, 0], np.zeros(len(R))]) / sinb[:, None]
        k[sinb == 0] = 0.0                     # R already on z: no rotation (identity)

        def rot(a):
            """Rodrigues: a cos(b) + (k x a) sin(b) + k (k.a)(1 - cos(b)), row-wise"""
            kxa = np.cross(k, a)
            kda = np.sum(k * a, axis=1)[:, None]          # row-wise dot product
            return a * cosb[:, None] + kxa * sinb[:, None] + k * kda * (1 - cosb[:, None])

        D, E = rot(V), rot(P)          # arrival and emission direction, observer frame
        if random_azimuth:
            # extra rotation by a random angle psi about the line of sight (z)
            psi = np.random.default_rng(rng).uniform(0, 2 * np.pi, len(R))
            c, s_ = np.cos(psi), np.sin(psi)
            def rz(a):
                return np.column_stack([c * a[:, 0] - s_ * a[:, 1],
                                        s_ * a[:, 0] + c * a[:, 1], a[:, 2]])
            D, E = rz(D), rz(E)

        # sky position: angle theta between arrival direction and z, split
        # into x/y along the azimuth of D; minus sign: the observer sees the
        # photon coming from -D (same convention as ELMAG's thetax/thetay)
        theta = np.degrees(np.arccos(np.clip(D[:, 2], -1, 1)))   # clip: round-off > 1
        rho = np.hypot(D[:, 0], D[:, 1])
        with np.errstate(invalid="ignore", divide="ignore"):
            thx = np.where(rho > 0, -theta * D[:, 0] / rho, 0.0)
            thy = np.where(rho > 0, -theta * D[:, 1] / rho, 0.0)
        a1 = np.radians(mis)
        # emission angle = angle between E and the jet axis j = (sin m, 0, cos m)
        thjet = np.degrees(np.arccos(np.clip(
            E[:, 0] * np.sin(a1) + E[:, 2] * np.cos(a1), -1, 1)))

        w = ev.w.copy()
        if sim_prof == "gaussian":            # divide out ELMAG's jet weight
            w = w * np.exp(ev.thjet ** 2 / (2 * sim_open ** 2))
        if profile == "gaussian":
            w = w * np.exp(-thjet ** 2 / (2 * opening ** 2))
        elif profile != "uniform":
            raise ValueError("profile must be 'gaussian' or 'uniform'")
        if hard_cut:
            w = np.where(thjet <= opening, w, 0.0)

        ev.thx, ev.thy, ev.thjet, ev.w = thx, thy, thjet, w
        ev.meta = dict(ev.meta, jet_misalignment=mis, jet_opening=opening,
                       jet_profile=profile, transported=True,
                       random_azimuth=bool(random_azimuth))
        return ev

    # ---------------------------------------------------------------- binning
    def spectrum(self, e_edges, **cuts):
        """dN/dE per primary in the energy bins e_edges, after optional cuts.

        Parameters
        ----------
        e_edges : :class:`~pyelmag.bins.Bins` or array of energy bin edges [eV]
            (observed energies); an array is converted with Bins(e_edges),
            i.e. the scale ('log' / 'lin') is inferred from the spacing
        **cuts : keyword arguments passed to :meth:`cut`; any combination of

            theta_max : float, deg
                keep events with total angle sqrt(thx^2 + thy^2) <= theta_max
                (e.g. a PSF / containment radius)
            dt_max : float, years
                keep events with time delay dt <= dt_max
            dt_min : float, years
                keep events with dt > dt_min (strict). dt_min=0 gives the
                cascade photons only: unscattered primaries have exactly dt = 0
                (the direct photons are ``ev.select(ev.direct)``)
            e_min, e_max : float, eV
                keep e_min <= E < e_max (usually redundant with e_edges)
            photons_only : bool, default True
                False also counts e+- (only stored with Output(store_leptons=True))

        Without cuts, all photons are used. For cuts not listed here (e.g. a
        minimum angle), select the events first:
        ``ev.select(ev.theta > 0.1).spectrum(e_edges)``.

        The normalisation is always the total number of primaries, so cuts
        reduce the flux as they should.

        Returns
        -------
        (bins, dnde, dnde_err) : the energy bins as a Bins object (centres:
        bins.centers, widths: bins.widths), dN/dE and its statistical error
        (sqrt of the sum of squared weights), both per primary and per eV,
        in the units of the injected spectrum

        Example
        -------
        >>> eb, dnde, err = ev.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2)
        >>> _, casc, _ = ev.spectrum(eb, dt_min=0)                 # cascade only
        >>> _, prim, _ = ev.select(ev.direct).spectrum(eb)         # primaries only
        >>> plt.errorbar(eb.centers, eb.centers**2 * dnde, yerr=eb.centers**2 * err)
        """
        eb = as_bins(e_edges)
        ev = self.cut(**cuts) if cuts else self.cut()   # cut() alone = photons only
        n = max(self.n_primaries, 1)
        h, _ = np.histogram(ev.e, eb.edges, weights=ev.w)
        # error of a weighted sum: sqrt(sum w^2) per bin
        h2, _ = np.histogram(ev.e, eb.edges, weights=ev.w ** 2)
        return eb, h / n / eb.widths, np.sqrt(h2) / n / eb.widths

    def histogram(self, e_edges, theta_edges=None, t_edges=None,
                  photons_only=True):
        """N-dim weighted histogram (E [, theta] [, dt]) per primary.

        e_edges, theta_edges (deg), t_edges (years) : Bins objects or arrays
        of edges (arrays are converted with Bins(), scale inferred).
        Counts are NOT divided by bin widths. Returns (hist, [Bins, ...]),
        one Bins per axis in the order E, theta, dt.
        """
        ev = self.cut(photons_only=photons_only)
        cols, bins = [ev.e], [as_bins(e_edges)]
        if theta_edges is not None:
            cols.append(ev.theta); bins.append(as_bins(theta_edges))
        if t_edges is not None:
            cols.append(ev.dt); bins.append(as_bins(t_edges))
        # one row per event, one column per histogram dimension
        h, _ = np.histogramdd(np.column_stack(cols), bins=[b.edges for b in bins],
                              weights=ev.w)
        return h / max(self.n_primaries, 1), bins

    def skymap(self, e_min, e_max, half_width_deg=5.0, n_pix=101, center=(0., 0.),
               dt_max=None, energy_weighted=False):
        """2D map (thx, thy) of photons with e_min <= E < e_max (no PSF).

        returns (map per primary, x_bins, y_bins); the bins are linear Bins
        objects in deg (pixel centres: x_bins.centers)
        """
        ev = self.cut(e_min=e_min, e_max=e_max, dt_max=dt_max)
        xb = Bins.lin(center[0] - half_width_deg, center[0] + half_width_deg, n_pix)
        yb = Bins.lin(center[1] - half_width_deg, center[1] + half_width_deg, n_pix)
        w = ev.w * (ev.e if energy_weighted else 1.0)   # counts or energy flux
        # m[i, j]: x index first (rows = thx), like ELMAG's angle_matrix files
        m, _, _ = np.histogram2d(ev.thx, ev.thy, [xb.edges, yb.edges], weights=w)
        return m / max(self.n_primaries, 1), xb, yb

    def sky_map(self, source, frame="icrs", **kw):
        """Map on real sky coordinates around the source (astropy WCS);
        returns (data, wcs). See pyelmag.skyplot.sky_map for all options."""
        from .skyplot import sky_map
        return sky_map(self, source, frame, **kw)

    def plot_sky_map(self, source, frame="icrs", **kw):
        """Plot the map on WCS axes; keyword arguments not used by
        pyelmag.skyplot.plot_sky_map go to imshow. Returns (ax, im, data, wcs)."""
        from .skyplot import plot_sky_map
        return plot_sky_map(self, source, frame, **kw)

    # --------------------------------------------------------------------- I/O
    def save(self, path):
        """compressed numpy archive (.npz); see also write_fits"""
        # one array per column; prefixes keep the three groups apart; meta is
        # stored as a JSON string (no pickle -> safe to load)
        np.savez_compressed(path, **{c: getattr(self, c) for c in COLUMNS},
                            **{"ext_" + k: v for k, v in self.extra.items()},
                            **{"prim_" + k: v for k, v in self.primaries.items()},
                            meta=np.array(json.dumps(_jsonable(self.meta))))

    @classmethod
    def load(cls, path) -> "EventList":
        d = np.load(path, allow_pickle=False)
        prim = {k[5:]: d[k] for k in d.files if k.startswith("prim_")}   # strip 'prim_'
        ext = {k[4:]: d[k] for k in d.files if k.startswith("ext_")}     # strip 'ext_'
        try:
            meta = json.loads(str(d["meta"]))
        except ValueError:                    # files written by older versions
            meta = {"repr": str(d["meta"])}
        return cls(*(d[c] for c in COLUMNS), primaries=prim, meta=meta, extra=ext)

    # ------------------------------------------------------- astropy / FITS
    def to_astropy(self):
        """Return (events, primaries) as two astropy Tables with units.

        The configuration and run information are in ``table.meta``
        (key 'CONFIG' holds the full configuration as a JSON string).
        """
        from astropy.table import Table
        import astropy.units as u

        def make(cols):
            t = Table()
            for name, arr in cols.items():
                unit, desc = COLUMN_INFO.get(name, ("", ""))
                t[name] = arr
                if unit:
                    t[name].unit = u.Unit(unit)
                t[name].description = desc
            return t

        ev = make({**{c: getattr(self, c) for c in COLUMNS}, **self.extra})
        pr = make(dict(self.primaries))
        meta = _header_meta(self.meta, self.n_primaries)   # -> FITS header cards
        ev.meta.update(meta)
        pr.meta.update(meta)
        return ev, pr

    def write_fits(self, path, overwrite=False):
        """Write the event list to a FITS file with the extensions

        EVENTS     one row per particle at the observer (to_astropy()[0])
        PRIMARIES  one row per injected particle; EVENTS['prim'] is the row index

        Every column has a unit (TUNITn) and a description (TTYPEn comment).
        Both extension headers contain the configuration: one HIERARCH card
        per parameter (e.g. 'HIERARCH BFIELD B_RMS') and the full
        configuration as JSON in the card CONFIG (read back by read_fits).
        """
        from astropy.io import fits
        from astropy.io.fits.verify import VerifyWarning

        ev_t, pr_t = self.to_astropy()
        hdus = [fits.PrimaryHDU()]           # FITS requires an (here empty) primary HDU
        for t, name in ((ev_t, "EVENTS"), (pr_t, "PRIMARIES")):
            # write the header cards ourselves (_fill_header) instead of
            # letting astropy convert table.meta: this controls HIERARCH keys,
            # skips values that do not fit, and keeps CONFIG as a long string
            meta = dict(t.meta)
            t.meta.clear()
            hdu = fits.table_to_hdu(t)       # sets TTYPEn / TFORMn / TUNITn
            hdu.name = name                  # EXTNAME, used by Table.read(hdu=...)
            for i, col in enumerate(t.colnames, 1):    # FITS columns count from 1
                hdu.header.comments[f"TTYPE{i}"] = COLUMN_INFO.get(col, ("", ""))[1]
            _fill_header(hdu.header, meta)
            hdus.append(hdu)
        # summary cards in the primary header too (without the long JSON)
        _fill_header(hdus[0].header, {k: v for k, v in _header_meta(
            self.meta, self.n_primaries).items() if k != "CONFIG"})
        with warnings.catch_warnings():
            # astropy warns for every HIERARCH card; they are intended
            warnings.simplefilter("ignore", VerifyWarning)
            fits.HDUList(hdus).writeto(path, overwrite=overwrite)

    @classmethod
    def read_fits(cls, path) -> "EventList":
        """Read a file written by write_fits. meta['config'] holds the
        configuration as a dict (pyelmag.config.config_from_dict rebuilds
        an ElmagConfig from it)."""
        from astropy.table import Table
        ev = Table.read(path, hdu="EVENTS")
        pr = Table.read(path, hdu="PRIMARIES")
        cols = [np.asarray(ev[c]) for c in COLUMNS]     # astropy Column -> plain numpy
        extra = {c: np.asarray(ev[c]) for c in ev.colnames if c not in COLUMNS}
        prim = {c: np.asarray(pr[c]) for c in pr.colnames}
        meta = {}
        # Table.read puts the header cards into table.meta; the JSON cards
        # hold the full information, the single cards are only for reading
        if "RUNINFO" in ev.meta:
            meta.update(json.loads(ev.meta["RUNINFO"]))
        if "CONFIG" in ev.meta:
            meta["config"] = json.loads(ev.meta["CONFIG"])
        return cls(*cols, primaries=prim, meta=meta, extra=extra)


# ------------------------------------------------------------ header helpers
def _jsonable(v):
    """nested dicts/lists with numpy arrays and scalars -> plain Python types
    (json.dumps cannot serialise numpy objects)"""
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()                      # e.g. np.float64 -> float
    return v


def _flatten(d, prefix=""):
    """{'bfield': {'b_rms': 1e-15}} -> {'bfield b_rms': 1e-15}; the space
    becomes part of the HIERARCH key ('HIERARCH BFIELD B_RMS')"""
    out = {}
    for k, v in d.items():
        key = f"{prefix} {k}".strip()
        if isinstance(v, dict):
            out.update(_flatten(v, key))
        else:
            out[key] = v
    return out


def _header_meta(meta, n_primaries):
    """meta dict -> {header key: value}; CONFIG / RUNINFO are JSON strings"""
    from . import __version__                # at call time: the package __init__ imports this module
    meta = _jsonable(meta)
    cfg = meta.get("config", {})
    run = {k: v for k, v in meta.items() if k != "config"}   # everything else
    out = {"ORIGIN": "pyelmag", "PYELMAG": __version__, "ELMAG": "3.03",
           "N_PRIM": n_primaries,
           "NORMALIS": "sum(w)/N_PRIM per bin = particles per injected unit",
           "RUNINFO": json.dumps(run)}
    dup = {"z_source", "three_dim", "jet_profile", "jet_opening",
           "jet_misalignment", "ethr"}            # already in the config cards
    out.update({k.upper(): v for k, v in _flatten(run).items()
                if not (cfg and k in dup)})
    out.update({k.upper(): v for k, v in _flatten(cfg).items()})
    if cfg:
        out["CONFIG"] = json.dumps(cfg)
    return out


def _fill_header(header, meta):
    """add cards; skip values that do not fit (they are in CONFIG / RUNINFO)"""
    for k, v in meta.items():
        if v is None:
            v = "None"                       # FITS has no null value
        elif isinstance(v, (list, tuple)):
            v = json.dumps(v)                # lists as text, e.g. '[1e5, 1e6]'
        if not isinstance(v, (str, bool, int, float)):
            continue
        # standard FITS keywords: max. 8 characters, no spaces; longer ones
        # need the HIERARCH convention
        key = k if (len(k) <= 8 and " " not in k) else "HIERARCH " + k
        try:
            if k in ("CONFIG", "RUNINFO"):
                header[k] = v                       # long string -> CONTINUE
            elif isinstance(v, str) and len(k) + len(v) > 60:
                continue                     # a HIERARCH card must fit in 80 chars
            else:
                header[key] = v
        except (ValueError, KeyError):       # card astropy cannot format: skip
            pass
