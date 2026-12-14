"""Quick checks that the compiled extension loads and a tiny cascade runs."""
import os

import numpy as np

import pyelmag
from pyelmag import Elmag, ElmagConfig, BField, Jet, Accuracy, Bins, spectra
from pyelmag.config import DEFAULT_TABLEDIR


def test_tables_installed():
    assert os.path.isfile(os.path.join(DEFAULT_TABLEDIR, "redshift"))
    assert os.path.isfile(os.path.join(DEFAULT_TABLEDIR, "n_Dom.dat"))


def test_extension_imports():
    from pyelmag import _elmagcore
    assert hasattr(_elmagcore, "run_batch")


def test_tiny_cascade():
    cfg = ElmagConfig(z_source=0.14, e_max=1e13, ebl="dominguez",
                      bfield=BField(b_rms=1e-15, l_c=1.0), jet=Jet(opening=6.),
                      accuracy=Accuracy(ethr=1e10), seed=1)
    sim = Elmag(cfg).setup()
    ev = sim.run_spectrum(spectra.power_law(2.0), n=20, e_min=1e12)
    eb, dnde, err = ev.spectrum(Bins.log(1e10, 1e13, 10))
    assert np.all(np.isfinite(dnde))
    assert np.sum(dnde) > 0
