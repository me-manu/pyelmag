# pyelmag

A Python interface to **[ELMAG 3.03](https://elmag.sourceforge.net/)**, the Monte Carlo code for electromagnetic cascades of very-high-energy photons and electrons in the intergalactic medium, by M. Kachelrieß, S. Ostapchenko, R. Tomàs and M. Blytt.

```bash
pip install pyelmag            # core (numpy, tqdm)
pip install "pyelmag[all]"     # plus astropy, ebltable, pyyaml, matplotlib
```

```python
from pyelmag import Elmag, ElmagConfig, BField, Jet, Accuracy, Bins, spectra

sim = Elmag(ElmagConfig(z_source=0.14, e_max=3e13, ebl="dominguez",
                        bfield=BField(b_rms=1e-15, l_c=1.0), jet=Jet(opening=6.),
                        accuracy=Accuracy(ethr=1e9))).setup()
ev = sim.run_spectrum(spectra.power_law(2.0), n=10_000, e_min=1e11)
eb, dnde, err = ev.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2, dt_max=10.)
```

If you use pyelmag, please cite the ELMAG papers: Kachelrieß, Ostapchenko & Tomàs, Comput. Phys. Commun. 183 (2012) 1036, [arXiv:1106.5508](https://arxiv.org/abs/1106.5508), and Blytt, Kachelrieß & Ostapchenko, Comput. Phys. Commun. 252 (2020) 107163, [arXiv:1909.09210](https://arxiv.org/abs/1909.09210).

```{toctree}
:maxdepth: 2
:caption: User guide

05_python_interface
api
```

```{toctree}
:maxdepth: 2
:caption: ELMAG 3.03 reference

01_overview
02_input_files
03_physics_and_parameters
04_output
06_known_issues
```

## License

BSD-3-Clause for the Python package; CC BY-NC 3.0 (non-commercial use only) for the Fortran sources and tables adapted from ELMAG. See [NOTICE](https://github.com/me-manu/pyelmag/blob/main/NOTICE).
