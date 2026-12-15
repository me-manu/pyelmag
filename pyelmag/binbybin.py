"""
Bin-by-bin simulations: inject (quasi) mono-energetic primaries in each bin
of an energy grid, store the full event list per bin, and fold with ANY
injection spectrum afterwards -- without re-running the cascade.

Two sampling modes per injection bin j = [E_j, E_j+1):
    'log-uniform' (default): E0 log-uniform inside the bin. Folding is exact
                  (event-by-event re-weighting with f(E0)).
    'center'    : all primaries at the log-centre of the bin (true
                  mono-energetic). Folding uses the response matrix and
                  N_inj,j = int_bin f(E) dE (piecewise-constant approximation).
"""
from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field

import numpy as np

from .bins import Bins, as_bins
from .core import Elmag
from .events import EventList

log = logging.getLogger(__name__)


@dataclass
class BinByBinResult:
    e_edges: np.ndarray                 # injection bin edges [eV]
    sampling: str
    events: list = field(default_factory=list)   # one EventList per bin
    n_inj: np.ndarray = None            # injected primaries per bin

    @property
    def e_centers(self):
        return np.sqrt(self.e_edges[1:] * self.e_edges[:-1])

    @property
    def bins(self) -> Bins:
        """the injection bins as a (log) Bins object"""
        return Bins(self.e_edges, "log")

    def response(self, e_obs_edges, **cuts) -> np.ndarray:
        """R[j, k] = observed particles in obs. bin k per primary injected in bin j

        e_obs_edges : Bins or array of observed-energy edges [eV]
        cuts: e.g. theta_max=0.1 (deg), dt_max=10 (yr), photons_only=True
        """
        ob = as_bins(e_obs_edges)
        R = np.zeros((len(self.events), ob.n))
        for j, ev in enumerate(self.events):
            sel = ev.cut(**cuts)
            h, _ = np.histogram(sel.e, ob.edges, weights=sel.w)
            R[j] = h / max(ev.n_primaries, 1)    # per injected primary; empty bin -> 0
        return R

    def observed_spectrum(self, spectrum, e_obs_edges, exact=True, **cuts):
        """Observed dN/dE for injected dN/dE = spectrum(E) (same units as spectrum).

        Parameters
        ----------
        spectrum : callable
            Injected dN/dE as a function of E [eV].
        e_obs_edges : Bins or array_like
            Observed-energy bin edges [eV].
        exact : bool
            True (default, only for log-uniform sampling): re-weight every
            event to `spectrum`. False: fold the response matrix with the
            number of injected photons per bin (integral of `spectrum` over
            each injection bin).
        **cuts
            As for :meth:`EventList.spectrum` (theta_max, dt_max, e_min,
            e_max, photons_only).

        Returns
        -------
        bins : Bins
            The observed-energy bins.
        dnde_obs : numpy.ndarray
            Observed dN/dE.
        """
        ob = as_bins(e_obs_edges)
        if exact and self.sampling == "log-uniform":
            tot = np.zeros(ob.n)
            for ev in self.events:
                # each bin is normalised by its own primaries, with weights
                # f(E0)/p0 -> its share of the observed spectrum; sum the bins
                _, dnde, _ = ev.reweight(spectrum).spectrum(ob, **cuts)
                tot += dnde
            return ob, tot
        # response-matrix folding: photons injected per bin, N_j = int_bin f dE,
        # times the response per injected photon, summed over j (matrix product)
        n_inj = np.array([_integrate_loglog(spectrum, a, b)
                          for a, b in zip(self.e_edges[:-1], self.e_edges[1:])])
        return ob, n_inj @ self.response(ob, **cuts) / ob.widths

    @classmethod
    def from_eventlist(cls, ev: EventList) -> "BinByBinResult":
        """Split an EventList written by a bin-by-bin job (pyelmag.scripting /
        examples/run_simulation.py, also after combining jobs) into bins.
        Needs the primaries column 'ibin' and meta['run']['bin_edges']."""
        run = ev.meta.get("run", {})
        if "ibin" not in ev.primaries or "bin_edges" not in run:
            raise ValueError("not a bin-by-bin event list (no 'ibin' / bin_edges)")
        edges = np.asarray(run["bin_edges"], float)
        ibin = np.asarray(ev.primaries["ibin"])
        # select_primaries (not select): each bin needs its own primaries
        # table, because every bin is normalised by its own n_primaries
        evs = [ev.select_primaries(ibin == j) for j in range(len(edges) - 1)]
        return cls(edges, run.get("sampling", "log-uniform"), evs,
                   np.array([e.n_primaries for e in evs]))

    def all_events(self) -> EventList:
        return EventList.concatenate(self.events)

    def save(self, directory):
        os.makedirs(directory, exist_ok=True)
        np.savez(os.path.join(directory, "bins.npz"), e_edges=self.e_edges,
                 n_inj=self.n_inj, sampling=self.sampling)
        for j, ev in enumerate(self.events):
            ev.save(os.path.join(directory, f"bin_{j:03d}.npz"))

    @classmethod
    def load(cls, directory):
        d = np.load(os.path.join(directory, "bins.npz"))
        evs = [EventList.load(os.path.join(directory, f"bin_{j:03d}.npz"))
               for j in range(len(d["e_edges"]) - 1)]
        return cls(d["e_edges"], str(d["sampling"]), evs, d["n_inj"])


def _integrate_loglog(f, a, b, n=64):
    """int_a^b f(E) dE, evaluated as int f(E) E dlnE on a log grid"""
    x = np.geomspace(a, b, n)
    # np.trapezoid in numpy >= 2.0, np.trapz before
    trapz = getattr(np, "trapezoid", None) or np.trapz
    return trapz(f(x) * x, np.log(x))


def n_per_bin_from_tau(tau, n_min: int, max_boost: float = 10.0):
    """Oversample optically thick bins (as in myElmag202): n_min*min(floor(tau)+1, max_boost)."""
    return (n_min * np.minimum(np.floor(tau) + 1, max_boost)).astype(int)


def run_bin_by_bin(sim: Elmag, e_edges, n_per_bin, sampling="log-uniform",
                   species="gamma", rng=None, bins=None) -> BinByBinResult:
    """Run one set of primaries per injection bin.

    Parameters
    ----------
    sim : a set-up :class:`Elmag` instance; sim.config.e_max must be >= e_edges[-1]
    e_edges : injection bin edges in eV
    n_per_bin : int or array (len(e_edges)-1) of primaries per bin
    sampling : 'log-uniform' or 'center'
    bins : optional list of bin indices to run (others stay empty), e.g. to
        distribute bins over cluster jobs
    """
    e_edges = np.asarray(e_edges, float)
    nb = len(e_edges) - 1
    n_per_bin = np.broadcast_to(np.asarray(n_per_bin, int), (nb,))   # scalar -> one per bin
    rng = np.random.default_rng(rng)     # accepts None, a seed or a Generator
    if e_edges[-1] > sim.config.e_max * (1 + 1e-9):
        raise ValueError("highest bin edge above config.e_max: increase e_max and setup()")

    # bins that are not run (bins=...) stay empty
    res = BinByBinResult(e_edges, sampling, [EventList.empty() for _ in range(nb)],
                         np.zeros(nb, int))
    for j in (range(nb) if bins is None else bins):
        lo, hi, n = e_edges[j], e_edges[j + 1], int(n_per_bin[j])
        if sampling == "log-uniform":
            E = lo * (hi / lo) ** rng.random(n)      # uniform in ln E within the bin
            p0 = 1.0 / (E * np.log(hi / lo))   # weights 1 -> per injected photon
        elif sampling == "center":
            # all at the log centre; p0 = None (nan) disables reweight()
            E, p0 = np.full(n, np.sqrt(lo * hi)), None
        else:
            raise ValueError(sampling)
        res.events[j] = sim.run(E, weights=1.0, p0=p0, species=species)
        res.n_inj[j] = n
        log.info("bin %d [%.2e, %.2e] eV: %d primaries -> %d events",
                 j, lo, hi, n, len(res.events[j]))
    return res
