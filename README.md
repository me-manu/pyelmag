# pyelmag

A Python interface to **[ELMAG 3.03](https://elmag.sourceforge.net/)**, the Monte Carlo code for electromagnetic cascades of very-high-energy photons and electrons in the intergalactic medium (pair production on the EBL/CMB, inverse Compton scattering, deflection in intergalactic magnetic fields), by M. Kachelrieß, S. Ostapchenko, R. Tomàs and M. Blytt.

The Fortran code is compiled into a Python extension with f2py. On top of it, pyelmag gives you:

* configuration of every ELMAG parameter as Python objects (no input files);
* an **unbinned event list** of every particle that reaches the observer (energy, arrival direction, time delay, weight, primary), with cuts, spectra, re-weighting to other injection spectra, sky maps and FITS output;
* bin-by-bin runs, response matrices, parallel and batch runs;
* bug fixes to the original code, see [known issues](docs/06_known_issues.md).

## Installation

```bash
pip install pyelmag            # core (numpy, tqdm)
pip install "pyelmag[all]"     # plus astropy, ebltable, pyyaml, matplotlib
```

Wheels are available for Linux (x86_64, aarch64) and macOS on Apple silicon (macOS ≥ 15). On other platforms pip builds from source, which needs a Fortran compiler (gfortran), see [installation](docs/05_python_interface.md#requirements-and-installation).

## Quick start

```python
from pyelmag import Elmag, ElmagConfig, BField, Jet, Accuracy, Bins, spectra

sim = Elmag(ElmagConfig(z_source=0.14, e_max=3e13, ebl="dominguez",
                        bfield=BField(b_rms=1e-15, l_c=1.0), jet=Jet(opening=6.),
                        accuracy=Accuracy(ethr=1e9))).setup()
ev = sim.run_spectrum(spectra.power_law(2.0), n=10_000, e_min=1e11)   # every photon at Earth
eb, dnde, err = ev.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2, dt_max=10.)
E = eb.centers                  # also eb.edges, eb.widths
ev.write_fits("run.fits")       # EVENTS + PRIMARIES tables, units, config in the header (needs astropy)
```

Example scripts (clone the repository):

```bash
python examples/example_cascade.py --quick          # --help lists all options
python examples/example_cascade.py --config examples/example_config.yaml

# production: simulate only, parallel jobs, then combine into one table
seq 0 7 | xargs -P 8 -I{} python examples/run_simulation.py --config examples/run_config.yaml -i {}
python examples/run_simulation.py --config examples/run_config.yaml --combine
```

## Documentation

1. [Overview, code structure, standalone build](docs/01_overview.md)
2. [Input files (format, every line)](docs/02_input_files.md)
3. [Physics, geometry, numerical parameters](docs/03_physics_and_parameters.md)
4. [Output (files, normalisation, what is available per particle)](docs/04_output.md)
5. [Python interface, API, bin-by-bin, parallel runs](docs/05_python_interface.md)
6. [Known issues found in the code](docs/06_known_issues.md)

## Comparison with the original ELMAG

`elmag303/` holds the unchanged ELMAG 3.03 sources (only in this repository, not in the PyPI package). To compare pyelmag one-to-one with the original program:

```bash
(cd elmag303 && rm -f Modules/*.mod && make single)   # -> elmag303/a.out
python examples/example_cascade.py --quick --skip-bbb --mode 1.5d --standalone elmag303/a.out
```

## Citing

pyelmag is a wrapper around ELMAG. If you use it in a publication, **please cite the ELMAG papers**:

* M. Kachelrieß, S. Ostapchenko, R. Tomàs, *ELMAG: A Monte Carlo simulation of electromagnetic cascades on the extragalactic background light and in magnetic fields*, Comput. Phys. Commun. 183 (2012) 1036, [arXiv:1106.5508](https://arxiv.org/abs/1106.5508)
* M. Blytt, M. Kachelrieß, S. Ostapchenko, *ELMAG 3.01: A three-dimensional Monte Carlo simulation of electromagnetic cascades on the extragalactic background light and in magnetic fields*, Comput. Phys. Commun. 252 (2020) 107163, [arXiv:1909.09210](https://arxiv.org/abs/1909.09210)

GitHub's "Cite this repository" button gives these from [CITATION.cff](CITATION.cff).

## License

pyelmag contains code under two licenses, see [NOTICE](NOTICE):

* the Python package, build files, examples and docs: [BSD-3-Clause](LICENSE);
* the Fortran sources in `src/`, the original sources in `elmag303/` and the data tables, adapted from ELMAG 3.03: [CC BY-NC 3.0](LICENSE-ELMAG), as published with ELMAG 3.01 and with the agreement of the ELMAG authors. **Non-commercial use only.**
