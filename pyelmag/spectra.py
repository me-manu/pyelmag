"""
Injection spectra and sampling helpers.

Convention: a spectrum is any callable ``f(E)`` returning dN/dE (arbitrary
normalisation, E in eV). Primaries are sampled from a proposal density p(E)
(by default uniform in ln E) and carry the weight

    w0 = f(E) / p(E)        so that  <sum_i w0_i g(E_i)> / N = int f(E) g(E) dE

i.e. the observed histograms divided by the number of primaries are
normalised to the injected spectrum f.

Frames: E and all spectral parameters (index, e_cut, e0, e_min, e_max) refer
to the SOURCE frame (energy at emission). Simulated photons are at the
observer (E_obs = E/(1+z) without interactions); to compare, evaluate the
injected spectrum as f(E_obs*(1+z))*(1+z). See docs/05, "Source frame vs.
observer frame".
"""
from __future__ import annotations

import numpy as np


def _tag(f, name, **params):
    """attach the spectrum's name and parameters to the function (f.spec), so
    that runs can record which spectrum the weights refer to"""
    f.spec = dict(name=name, **{k: float(v) for k, v in params.items()})
    return f


def power_law(index: float, e0: float = 1e12, norm: float = 1.0):
    """dN/dE = norm * (E/e0)^-index"""
    f = lambda E: norm * (np.asarray(E) / e0) ** (-index)
    return _tag(f, "power_law", index=index, e0=e0, norm=norm)


def power_law_cutoff(index: float, e_cut: float, e0: float = 1e12, norm: float = 1.0):
    """dN/dE = norm * (E/e0)^-index * exp(-E/e_cut)"""
    f = lambda E: norm * (np.asarray(E) / e0) ** (-index) * np.exp(-np.asarray(E) / e_cut)
    return _tag(f, "power_law_cutoff", index=index, e_cut=e_cut, e0=e0, norm=norm)


def broken_power_law(index1: float, index2: float, e_break: float, norm: float = 1.0):
    """ELMAG en_dist=2: dN/dE ~ (E/E_br)^-index1 below, ^-index2 above E_br"""
    def f(E):
        E = np.asarray(E, dtype=float)
        x = E / e_break
        # continuous at E_br (both branches are 1 there)
        return norm * np.where(x < 1, x ** (-index1), x ** (-index2))
    return _tag(f, "broken_power_law", index1=index1, index2=index2,
                e_break=e_break, norm=norm)


def log_parabola(alpha: float, beta: float, e0: float = 1e12, norm: float = 1.0):
    """dN/dE = norm * (E/e0)^-(alpha + beta*ln(E/e0))"""
    def f(E):
        x = np.asarray(E) / e0
        return norm * x ** (-(alpha + beta * np.log(x)))
    return _tag(f, "log_parabola", alpha=alpha, beta=beta, e0=e0, norm=norm)


def describe(spectrum) -> dict:
    """{'name': ..., parameters} of a spectrum from this module; for any other
    callable only its name"""
    spec = getattr(spectrum, "spec", None)
    if spec is not None:
        return dict(spec)
    return {"name": getattr(spectrum, "__name__", type(spectrum).__name__),
            "custom": True}


def sample_log_uniform(n: int, e_min: float, e_max: float, rng=None):
    """Draw n energies uniform in ln E; return (E, p(E)) with p = 1/(E ln(e_max/e_min))."""
    rng = np.random.default_rng(rng)     # accepts None, a seed or a Generator
    # inverse transform: u uniform in [0,1) -> ln E uniform in [ln e_min, ln e_max)
    E = e_min * (e_max / e_min) ** rng.random(n)
    p = 1.0 / (E * np.log(e_max / e_min))   # normalised density in E (1/eV)
    return E, p


def primaries_for_spectrum(spectrum, n: int, e_min: float, e_max: float, rng=None):
    """Energies and weights of n primaries representing dN/dE = spectrum(E)."""
    E, p = sample_log_uniform(n, e_min, e_max, rng)
    return E, spectrum(E) / p

