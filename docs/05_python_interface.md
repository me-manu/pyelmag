# Python interface (`pyelmag`)

`pyelmag` makes the ELMAG 3.03 Fortran code usable from Python. The Fortran sources are compiled into a Python extension module with [f2py](https://numpy.org/doc/stable/f2py/) (part of numpy). The Python package then provides:

* **Configuration:** every input-file parameter, and the numerics that are hard-coded in the original code, as Python objects.
* **Unbinned output:** **every particle that reaches the observer** (energy, arrival angles, time delay, weight, primary), instead of only ELMAG's fixed histograms.
* **Analysis tools:** cuts, spectra, histograms, re-weighting to other injection spectra, sky maps in sky coordinates, FITS output with the full configuration in the header.
* **Runs:** bin-by-bin runs, parallel and batch runs, and a one-to-one comparison with the compiled standalone ELMAG.

With the same parameters and random seed, the interface reproduces the histograms and sky maps of the unmodified standalone ELMAG 3.03 to within ~10⁻⁷ (see [Validation](#validation)).

Contents:
1. [Requirements and installation](#requirements-and-installation)
2. [Quick start](#quick-start)
3. [Things to know first](#things-to-know-first)
4. [Configuration](#configuration)
5. [Running simulations](#running-simulations)
6. [Working with the event list](#working-with-the-event-list)
7. [Bin-by-bin simulations](#bin-by-bin-simulations)
8. [Parallel and batch runs](#parallel-and-batch-runs)
9. [Comparison with the standalone ELMAG](#comparison-with-the-standalone-elmag)
10. [Low-level Fortran API](#low-level-fortran-api)
11. [Repository layout and changes to the Fortran code](#repository-layout-and-changes-to-the-fortran-code)
12. [Caveats](#caveats), [Validation](#validation)
13. [For users of the ELMAG 2.02 wrapper](#for-users-of-the-elmag-202-wrapper)

---

## Requirements and installation

**From PyPI (recommended).** Pre-built wheels exist for Linux (x86_64, aarch64) and macOS on Apple silicon (arm64, macOS ≥ 15), Python 3.10–3.14. No compiler is needed:

```bash
pip install pyelmag            # core: numpy, tqdm
pip install "pyelmag[all]"     # plus astropy (FITS, sky maps), ebltable, pyyaml, matplotlib
python -c "import pyelmag; print(pyelmag.__version__)"
```

**From source** (other platforms, e.g. Intel Macs or macOS < 15, or a development checkout). You need a Fortran compiler (gfortran). The build itself uses [meson-python](https://meson-python.readthedocs.io/), which pip installs automatically:

```bash
conda create -n elmag -c conda-forge python=3.12 gfortran pip   # or: apt install gfortran
conda activate elmag
git clone https://github.com/me-manu/pyelmag && cd pyelmag
pip install ".[all]"
# development install, rebuilds the extension on import after changes in src/:
# pip install --no-build-isolation -e . (needs: pip install meson-python meson ninja numpy)
```

**Windows:** use [WSL](https://learn.microsoft.com/windows/wsl/) and follow the Linux instructions there.

**What the build does** (`meson.build`):
1. **Signature file:** f2py generates one from `src/pyelmag_interface.f90` **only**. This exposes just the routines listed in `f2py_only` and the modules `user_variables`, `user_result` and `event_list`. The ELMAG core modules are not wrapped: `stack` contains a derived type, which f2py cannot handle.
2. **Compile:** all sources in `src/` are compiled (gfortran, `-O2`) into the extension module `pyelmag/_elmagcore`.

**ELMAG tables:** the EBL and cosmology tables are installed with the package (`pyelmag/data/tables/`). Use another location with the environment variable `PYELMAG_TABLES` or with `ElmagConfig(tabledir=...)`.

**Troubleshooting**
* `gfortran: command not found` (source builds): activate the conda environment, or install gfortran.
* `ImportError` / undefined symbols when importing `pyelmag`: the extension was built for a different Python. Reinstall with the Python you use.
* Stale `.mod` files: only relevant for the *standalone* build in `elmag303/`. Delete `elmag303/Modules/*.mod` if your compiler rejects them.

---

## Quick start

```python
import numpy as np
from pyelmag import Elmag, ElmagConfig, BField, Jet, Accuracy, Bins, spectra

cfg = ElmagConfig(z_source=0.14,                         # source redshift
                  e_max=3e13,                            # highest injected energy [eV]
                  ebl="dominguez",                       # built-in EBL model
                  bfield=BField(model="turbulent", b_rms=1e-15, l_c=1.0),
                  jet=Jet(opening=6.0),                  # half-opening angle [deg]
                  accuracy=Accuracy(ethr=1e9))           # track particles down to 1 GeV
sim = Elmag(cfg).setup()                                 # tabulates the interaction rates

# 10 000 primaries between 100 GeV and 30 TeV, weighted to dN/dE ~ E^-2
ev = sim.run_spectrum(spectra.power_law(2.0), n=10_000, e_min=1e11)

eb, dnde, err = ev.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2)   # photons within 0.2 deg
ev.write_fits("run.fits")                                # all photons, with units and config
```

Two complete scripts are in `examples/`:
* **`example_cascade.py`:** a tour of the features.
* **`run_simulation.py`:** production runs; see [Parallel and batch runs](#parallel-and-batch-runs).

Run either with `--help` for all options. `examples/analyze_simulation_results.ipynb` shows a typical analysis of a saved file.

---

## Things to know first

* **One ELMAG per process.** The Fortran code keeps its state in global module variables. Creating a second `Elmag` and calling `setup()` re-initialises that shared state. For parallel runs use processes (`run_parallel`, or independent jobs), never threads.
* **`setup()` after every change** of the configuration. It pushes the parameters into Fortran and re-tabulates the rates, which takes about 0.05 s.
* **Fatal errors end Python.** ELMAG's fatal errors call Fortran `STOP`, which terminates the interpreter without a Python exception. Run long jobs as scripts.
* **Normalisation.** Every histogram (`spectrum`, `histogram`, sky maps) is Σ(weights) / (number of injected primaries). For a run weighted to an injection spectrum f(E), the result is the observed dN/dE for that injected spectrum, in the units of f.
* **Units:** energies in eV, angles in degrees, time delays in years, magnetic field in Gauss, lengths in Mpc.
* **Observed energies.** The simulated photons have observed energies, at z = 0. The injected spectrum is defined in the source frame. See [Source frame vs. observer frame](#source-frame-vs-observer-frame).

---

## Configuration

A complete set-up is one `ElmagConfig`. It replaces the four input files of the standalone code (see [02](02_input_files.md)) and adds the numerics that are hard-coded there.

```python
from pyelmag import (ElmagConfig, BField, Jet, Accuracy, Output, Plasma, ebl)

cfg = ElmagConfig(
    z_source=0.14,                            # source redshift
    e_max=3e13,                               # top of the rate tables; primaries must be <= e_max
    ebl=ebl.from_ebltable("saldana-lopez"),   # or a built-in name: "dominguez", "franceschini", ...
    ebl_rescale=1.0,
    three_dim=True,                           # False: 1.5D small-angle mode
    bfield=BField(model="turbulent", b_rms=1e-15, l_c=1.0, spectral_index=5/3,
                  l_max_over_lc=5., l_min_over_lc=5e-4, n_modes=200, helicity=0.),
    jet=Jet(opening=6.0, misalignment=0.0, profile="gaussian"),
    accuracy=Accuracy(ethr=1e9, a_smp=0.9, dz_max=0.05, ode_eps=1e-5),
    plasma=Plasma(model="N"),
    output=Output(ev_emin=1e9, ev_thmax=10.0, store_vectors=False),
    seed=42, field_seed=7,
)
```

| To set | Use |
|---|---|
| Injected γ-ray spectrum | `sim.run_spectrum(f, ...)` or `sim.run(E, weights)`, or afterwards with `EventList.reweight(f)` |
| Source distance | `z_source` (redshift; ELMAG uses the light-travel distance internally) |
| EBL model | `ebl` = built-in name, or `ebl.from_ebltable(name)` for any [ebltable](https://ebltable.readthedocs.io) model |
| Jet half-opening angle, viewing angle, profile | `Jet(opening, misalignment, profile)`. Post-hoc: `EventList.reweight_jet` or `EventList.transport` (see [03](03_physics_and_parameters.md#source-geometry-jet)) |
| Magnetic field | `BField(model="turbulent" / "cell" / "uniform" / "grid", b_rms, l_c, ...)`. Read the caveat on `spectral_index` in [03](03_physics_and_parameters.md#magnetic-field). |
| Resolution / accuracy | `Accuracy(ethr, a_smp, dz_max, ode_eps, ode_h1_frac, ode_hmin_frac, r_stop, fix_boundary_step)`; see [03](03_physics_and_parameters.md#resolution-and-accuracy-parameters) |
| Plasma-instability losses | `Plasma(model, t_igm, n_igm, luminosity, scale)` |
| What is stored | `Output(store_events, store_leptons, store_vectors, ev_emin, ev_thmax, fill_hist, fill_skymap)` |
| Random numbers | `seed` (cascades); `field_seed` (B-field realisation, default: same stream as `seed`) |

All parameters and their physical meaning are described in [03](03_physics_and_parameters.md). `config_to_dict` and `config_from_dict` convert a configuration to and from a plain dict; this is how it is stored in output files.

---

## Running simulations

```python
sim = Elmag(cfg).setup()

# (a) primaries log-uniform in [e_min, e_max], weighted to an injection spectrum
ev = sim.run_spectrum(spectra.power_law_cutoff(1.8, e_cut=1e13), n=20000, e_min=1e11)
# (b) explicit primaries: any energies and weights (p0 = proposal density, for reweight)
ev = sim.run(energies, weights=w, p0=proposal_density)
# (c) mono-energetic
ev = sim.run_monoenergetic(1e13, n=5000)
# (d) ELMAG's own sampler (en_dist = 2), same random sequence as the standalone code
ev = sim.run_source(n=1000, gam1=2., gam2=2., e_min=1e11, e_break=1e12)
```

Injection spectra are in `pyelmag.spectra`: `power_law`, `power_law_cutoff`, `broken_power_law` and `log_parabola`. Any function `f(E)` returning dN/dE also works. With the functions from `pyelmag.spectra`, the spectrum and its parameters are recorded in `ev.meta["injection"]` and in the FITS header.

The original ELMAG outputs are still filled: `sim.histograms()` gives E²dN/dE per primary, as in the `spec_*` files, and `sim.skymaps()` gives the sky maps (needs `Output(fill_skymap=True)`). They accumulate over several `run` calls until `sim.reset()`.

---

## Working with the event list

Every run returns an `EventList`: one entry per particle at the observer, plus a table of the injected primaries.

```python
ev.e, ev.thx, ev.thy, ev.theta, ev.dt, ev.w, ev.icq, ev.thjet, ev.prim   # per event
ev.primaries["e0"], ev.primaries["w0"], ev.primaries["z0"], ev.primaries["p0"]
ev.direct                      # mask: unscattered primaries (dt == 0)
ev.e0                          # energy of each event's primary
```

The columns, their units and the normalisation are described in [04](04_output.md).

**Cuts and spectra**

```python
eb, dnde, err = ev.spectrum(Bins.log(1e9, 3e13, 30), theta_max=0.2, dt_max=10.)
_, casc, _    = ev.spectrum(eb, dt_min=0)                    # cascade photons only
H, (be, bth)  = ev.histogram(eb, theta_edges=Bins.log(1e-3, 10, 20))   # per primary
sub           = ev.cut(e_min=1e10, theta_max=1.0)            # an EventList again
sub           = ev.select(ev.theta > 0.1)                    # any boolean mask
```

Cuts: `e_min`/`e_max` (eV), `theta_max` (deg), `dt_max` and `dt_min` (yr), `photons_only` (default True). The normalisation is always the total number of primaries, so cuts reduce the flux.

**Re-weighting (no re-run)**

```python
soft = ev.reweight(spectra.log_parabola(2.0, 0.1))          # another injection spectrum
jet  = ev.reweight_jet(sigma_deg=3.0, cut_deg=6.0)          # needs Jet(profile="uniform")
ex   = ev.transport(misalignment=3., opening=4.)            # exact rotation, needs store_vectors
```

See the docstrings and [03](03_physics_and_parameters.md#source-geometry-jet) for `transport`.

**Bins.** `Bins` holds the edges of one axis (energy, angle, delay):
* **Quantities:** `centers` (geometric mean for `scale="log"`, arithmetic mean for `"lin"`), `widths`, `lo`, `hi`, `log_widths`, `index(x)`, and `len()` (the number of bins).
* **Construction:** `Bins.log(lo, hi, n)`, `Bins.lin(lo, hi, n)`, or `Bins(edges)`, which infers the scale.
* **Input:** every function that takes edges accepts a `Bins` or a plain array.
* **Output:** `spectrum` and `observed_spectrum` return the energy `Bins`, `histogram` returns one per axis, and `skymap` returns linear `Bins`.
* **numpy:** `np.asarray(bins)` gives the edges.

**Sky maps in sky coordinates** (`pyelmag.skyplot`, astropy WCS):

```python
data, wcs = ev.sky_map((43.06, 20.29), frame="icrs", width_deg=4, pixel_deg=0.05,
                       e_min=1e9, e_max=1e11)                 # source as (RA, Dec) in deg
ax, im, data, wcs = ev.plot_sky_map("1ES 0229+200", frame="galactic", width_deg=4,
                                    cuts=dict(e_min=1e9, e_max=1e11, dt_max=10),
                                    cmap="magma", norm="log")  # extra kwargs -> imshow
fits.PrimaryHDU(data, header=wcs.to_header()).writeto("map.fits")
```

* **Source:** a `SkyCoord`, `(lon, lat)` in degrees in the chosen frame, or an object name (resolved online).
* **Frame:** `frame` is `"icrs"` (RA/Dec) or `"galactic"`. Each photon is placed exactly on the sphere at its offset `(thx, thy)` from the source.
* **Orientation:** `position_angle` sets the direction of `+thx` on the sky, in degrees east of north. The default is 90 (east); `+thy` then points north. A misaligned jet shifts the halo towards `+thx`.
* **Other options:** `projection` (`"TAN"`, `"CAR"`, ...), `energy_weighted`, `per_sr`, and the event cuts.
* **Plotting:** `plot_sky_map` takes the cuts as `cuts=dict(...)` and passes every other keyword argument to `imshow`. `colorbar`, `mark_source` and `grid` switch the extras on and off, and `ax` reuses existing WCS axes.
* **Plain map:** `ev.skymap(...)` gives a plain (thx, thy) map without sky coordinates.

**Saving and loading**

```python
ev.write_fits("run.fits"); ev = EventList.read_fits("run.fits")   # EVENTS + PRIMARIES, see docs/04
events, primaries = ev.to_astropy()                                 # astropy Tables with units
ev.save("run.npz"); ev = EventList.load("run.npz")                  # numpy archive
EventList.concatenate([ev1, ev2])                                   # merge independent runs
```

### Source frame vs. observer frame

The two sides of a simulation are in different frames:

* **Source frame:** the primaries (`primaries["e0"]`) and every parameter of the injection spectrum (`index`, `e_cut`, `e0`, `e_min`, `e_max`, also in `ev.meta["injection"]`). These are energies at emission, at redshift z.
* **Observer frame:** everything `spectrum()`, `histogram()` and the sky maps return (`ev.e`). These are energies at z = 0. ELMAG applies the adiabatic loss along the path, so an unscattered photon arrives with E = e0/(1+z), about 0.1 % lower because the loss is applied in steps.

To compare the injected spectrum f with a simulated spectrum, transform f to the observer frame:

```python
z = ev.meta["config"]["z_source"]
dnde_inj_obs = f(E * (1 + z)) * (1 + z)                  # f at the source energy, Jacobian (1+z)
dnde_abs_obs = dnde_inj_obs * np.exp(-tau.opt_depth(z, E / 1e12))   # ebltable: tau vs. OBSERVED energy (TeV)
```

* `E` is the observed energy (e.g. `eb.centers`), and the factor (1+z) is dE₀/dE.
* There is no (1+z)² or distance factor, because all spectra are per injected primary.
* A cut-off at `e_cut` in the source therefore appears at `e_cut/(1+z)`.
* Even for zero optical depth an E⁻ᵅ spectrum comes out lower by (1+z)^(1−α): obs/inj ≈ 0.95 for E⁻² at z = 0.05.

Plotting f(E) directly against the observed energy mixes the two frames. In a test at z = 0.14, this put the absorbed curve about 6 % too high compared with the unscattered primaries, and the cut-off at the wrong energy.

---

## Bin-by-bin simulations

Inject photons separately in each bin of an energy grid. Afterwards, fold with any spectrum without re-running:

```python
from pyelmag import run_bin_by_bin, Bins
inj = Bins.log(1e11, 3e13, 15)
bbb = run_bin_by_bin(sim, inj.edges, n_per_bin=2000, sampling="log-uniform")
R   = bbb.response(obs_bins, theta_max=0.1, dt_max=10.)   # R[j,k]: obs. photons per injected photon
ob, dnde = bbb.observed_spectrum(any_spectrum, obs_bins, theta_max=0.1)
bbb.save("bbb_z0.14_B1e-15")
```

* **`sampling="log-uniform"`** draws the energies log-uniformly inside each bin and stores the proposal density. Folding with any spectrum is then **exact**: each event is re-weighted with f(E₀).
* **`sampling="center"`** is truly mono-energetic: all primaries sit at the bin's log-centre. Folding uses the response matrix and ∫_bin f dE, a piecewise-constant approximation.
* **`n_per_bin`** can be an array. `n_per_bin_from_tau(tau, n_min, max_boost)` oversamples optically thick bins.
* **`bins=[...]`** runs a subset of the bins, e.g. to distribute the grid over cluster jobs.

---

## Parallel and batch runs

**Within one script:** `run_parallel(cfg, E, weights, p0, n_workers=8)` splits the primaries over fresh worker processes (`spawn`).
* All workers use the same B-field realisation (`field_seed`) and different cascade seeds.
* The results are concatenated with consistent primary ids.
* On macOS and Windows, guard the calling code with `if __name__ == "__main__":`; this is required for `spawn`.

**Production runs: `examples/run_simulation.py`.** This script only simulates and saves. Binning, re-weighting, PSF and so on are done afterwards on the saved files.

```bash
python examples/run_simulation.py --config examples/run_config.yaml -i 0        # one job
seq 0 15 | xargs -P 8 -I{} python examples/run_simulation.py --config examples/run_config.yaml -i {}
python examples/run_simulation.py --config examples/run_config.yaml --combine   # all jobs -> one table
```

On a batch system, pass the array index as `-i`, e.g. `-i $SLURM_ARRAY_TASK_ID`.

* **Modes:**
  * `--sim-mode spectrum` runs `n` primaries, log-uniform in [`e-min`, `e-max`] and weighted to a power law with cut-off.
  * `--sim-mode bin-by-bin` runs `n-per-bin` primaries in each of `n-bins` log-spaced injection bins. The PRIMARIES table gets a column `ibin`.
* **Job `i`:** uses the cascade seed `seed + i`. All jobs share one B-field realisation unless `--vary-field-seed` is given (then the field seed is `field-seed + i`). Each job writes `<outdir>/<name>_job<i:05d>.fits`.
  * The file is written under a temporary name and renamed at the end, so a crashed job leaves no truncated file.
  * Existing job files are skipped unless `--overwrite`, so a failed batch array can simply be resubmitted.
* **`--combine`:** checks that all job files have the same configuration and run options (apart from seeds), then writes `<outdir>/<name>_combined.fits`.
  * The PRIMARIES table gets a column `job`, and the header lists all jobs and seeds.
  * The normalisation (`n_primaries` = sum over jobs) is kept.
* **YAML precedence:** values in the YAML file override the command line. Keep `-i`, and anything else you change per call, out of the file.

Post-processing:

```python
ev = EventList.read_fits("elmag_output/.../casc_combined.fits")
ev.spectrum(e_bins, theta_max=0.2)                     # spectrum mode
bbb = BinByBinResult.from_eventlist(ev)                # bin-by-bin mode: split into bins again
bbb.observed_spectrum(my_spectrum, e_bins, theta_max=0.2)
```

`pyelmag.scripting` contains the building blocks of both example scripts: `add_physics_arguments`, `apply_yaml`, `make_config`, `job_seeds`, `run_job`, `write_atomic` and `combine_jobs`. Use them to write your own driver, e.g. for a parameter grid.

---

## Comparison with the standalone ELMAG

`pyelmag.standalone` lets you check results against the original program:
1. It writes `input_src`, `input_b`, `input_oth`, `input_pls` (and `Bgrid`) for an `ElmagConfig` into a run directory.
2. It links the tables and runs the compiled program.
3. It reads `Output/`.

Build the program first: `cd elmag303 && make single`, which produces `a.out`.

```python
from pyelmag import standalone
src = standalone.Source(gam1=2., gam2=2., e_min=1e11, e_break=1e12)   # en_dist = 2
print(standalone.check_compatible(cfg))     # what the standalone code cannot do
ref = standalone.run_standalone("elmag303/a.out", cfg, n=200, source=src)
sim = Elmag(cfg).setup(); sim.run_source(200, src.gam1, src.gam2, src.e_min, src.e_break)
ratio = sim.histograms()["spec_gamma"].sum() / ref["spec_gamma"].sum()
```

For identical numbers, the configuration must use:
* the standalone's hard-coded numerics, `standalone.STANDALONE_ACCURACY`: `ethr` = 1 MeV, `a_smp` = 0.9, and `fix_boundary_step=False`. The last one is the original 3D behaviour, which removes photons with very long delays; see [06](06_known_issues.md), item 18.
* `seed = 15321` and `field_seed = None`;
* a built-in EBL model and no cell field.

`python examples/example_cascade.py --standalone elmag303/a.out` does all of this.

**Seeds.** With `field_seed=None`, the turbulent field and the cascades use one random stream started at `seed`, as in the standalone code. If `field_seed` is set, the field is drawn with `field_seed` and the cascades are re-seeded with `seed`.

---

## Low-level Fortran API

`pyelmag._elmagcore` is the compiled module. The `Elmag` class uses it; you normally do not need it directly.

| Routine / module | Purpose |
|---|---|
| `user_variables.*` | All former input-file parameters plus `ethr`, `a_smp`, `ir_rescale`, `dz_max`, `ode_eps`, `ode_h1_frac`, `ode_hmin_frac`, `r_stop`, `fix_boundary`, `jet_profile`, `tabledir` |
| `set_bfield(model, b_rms, l_c_Mpc, gamma, lmax/lc, lmin/lc, n_k, h)` | Same as `input_b` |
| `set_bgrid(x, y, z, B[nx,ny,nz,3])` | Grid field; replaces the file `Bgrid` |
| `set_bcell(seed, offset[3])` | Cell model (`b_model=4`): seed of the cell directions, grid offset in units of L_c |
| `set_plasma(model 0..5, T, n, L, scale)` | Same as `input_pls` (0 = N, 1 = A, …) |
| `set_ebl_table(eps[↓], z[↑], dnde[ne,nz])` | User EBL (comoving, cm⁻³ eV⁻¹); sets `EBL_model = 7` |
| `set_skymap(nx, ny, nd, shiftx, t_bins)` | Sky-map binning (`input_oth` lines 5–14) |
| `set_seed(seed)` | Re-seeds ELMAG's random number generator |
| `init_simulation()` | Tabulates the rates, initialises the B-field and resets the results. **Call it after every parameter change.** |
| `run_batch(E, w, z, icq, offset)` | Cascades the given primaries |
| `run_source(n, offset)` | The original `initial_particle` sampling (`en_dist`, `z_dist`) |
| `event_list.*` | `n_ev`; arrays `ev_e`, `ev_thx`, `ev_thy`, `ev_dt`, `ev_w`, `ev_thjet`, `ev_icq`, `ev_prim`; flags `store_events`, `store_leptons`, `store_vectors`, `fill_hist`, `fill_skymap`; with `store_vectors`: `ev_rx … ev_vz`; cuts `ev_emin`, `ev_thmax`; limit `ev_max` |
| `user_result.*` | The original histograms `spec`, `gam_th`, `spec_t`, `anobs`, `n_reg`, `n_kc` |
| `clear_events()`, `reset_results()` | Empty the event buffer / all results |
| `interaction_rate(E, z, icq)`, `psf95(E)` | Diagnostics |

---

## Repository layout and changes to the Fortran code

```
elmag303/                     the original ELMAG 3.03 sources (unchanged; GitHub repository only, not in the PyPI package)
src/                          f2py-ready copies of the ELMAG sources
  modules_f2py.f90            = modules303.f90, stack size 100 -> 2000
  plasma_f2py.f90             = plasma303.f90
  bturb_f2py.f90              = bturb303.f90, re-initialisable, grid set from Python, cell model (b_model=4)
  init_f2py.f90               = init303.f90 without file reading; table directory settable; EBL model 7;
                                fix for EBL model 1 (n_EBL2)
  elmag_f2py.f90              = elmag303.f90, dz_max/RK parameters from user_variables, B_rms=0 guard,
                                stores jet angle and arrival point/direction, round-off fix in zsigics,
                                settable stop radius, fix for forced interactions at the sphere
  aux_f2py.f90                = aux303.f90, initialised warning counter
  pyelmag_interface.f90       replaces user303.f90: parameters, event list, setters, run routines
meson.build, pyproject.toml    build the extension pyelmag/_elmagcore (pip install .)
pyelmag/
  config.py                   ElmagConfig, BField, Jet, Accuracy, Plasma, Output, EBLTable
  core.py                     Elmag class, run_parallel
  events.py                   EventList: unbinned output, cuts, binning, re-weighting, I/O
  bins.py                     Bins: edges, centres (lin/log), widths of one binned axis
  binbybin.py                 bin-by-bin runs, response matrix, folding
  spectra.py                  injection spectra and sampling
  ebl.py                      ebltable -> ELMAG table, reading/comparing built-in tables
  skyplot.py                  sky maps in sky coordinates (astropy WCS)
  standalone.py               write input files, run the compiled ELMAG, read its output
  scripting.py                command-line options, YAML, job seeds/files, combining jobs
examples/
  example_cascade.py          tour of the features (--help; --config example_config.yaml)
  run_simulation.py           production runs: one file per job, --combine (run_config.yaml)
  analyze_simulation_results.ipynb   analysis of a saved event list
```

Every change to the Fortran copies is marked with a `[pyelmag]` comment (`grep -n pyelmag src/*.f90`). The bugs fixed there are listed in [06](06_known_issues.md).

---

## Caveats

* **Fatal ELMAG errors call `STOP`** and end the Python process without an exception. This happens for example on `enlarge storage!`, an invalid model number, or the sampling failures in `sample_electron`.
* **Fortran output.** ELMAG writes warnings to stdout and to `elmag_error.log` in the working directory.
* **Memory.** At low `ethr`, each primary can produce many registered photons. Restrict what is stored with `Output(ev_emin, ev_thmax)`. Events are fetched from Fortran after each `chunk` of primaries; `ev_max` is the buffer limit per chunk.
* **Performance.** For reference: about 120 primaries/s on one core, in 3D, for 0.1–10 TeV primaries, z = 0.05, B = 10⁻¹⁶ G and `ethr` = 1 GeV. Weaker fields, lower `ethr` and smaller `a_smp` all make runs slower.

## Validation

With the same parameters and seed as the standalone code (`examples/example_cascade.py --standalone elmag303/a.out`):
* **1.5D:** identical histograms (ratios 1 ± 3·10⁻⁸).
* **3D:** identical histograms and sky maps (ratios 1 ± 5·10⁻⁸), as long as `th_jet = th_jetx` is avoided (see [06](06_known_issues.md)).

Further checks:
* **Bin-by-bin folding vs. a direct run:** same injected spectrum, agreement within about 2σ in every observed-energy bin.
* **Normalisation:** below the pair-production threshold, the observed spectrum equals the injected one shifted by 1/(1+z).
* **Cell field, exact rotation and post-hoc jets, the forced-interaction fix:** see [03](03_physics_and_parameters.md).

---

## For users of the ELMAG 2.02 wrapper

If you used the earlier f2py wrapper for ELMAG 2.02 (`myElmag202`), the main differences are:

| ELMAG 2.02 wrapper | This interface |
|---|---|
| `numpy.distutils` / `setup.py` | numpy.distutils no longer exists for Python ≥ 3.12; built with `meson-python` + `numpy.f2py`, `pip install pyelmag` |
| Python called `cascade` once per primary | `run_batch(E[], w[], z[])` loops in Fortran; Python only passes arrays of primaries |
| Binned results only (`hist_etht`) | Event list of all particles at the observer, plus the original ELMAG histograms |
| EBL from fixed tables | Built-in tables **or** any table passed from Python, e.g. from `ebltable` |
| — | 3D propagation (uniform, turbulent, grid and cell fields), jet geometry, plasma losses, all numerics settable |
| — | Arrival point/direction per photon, exact observer rotation |
| — | FITS output with units and the configuration in the header |
| — | One-to-one comparison with the compiled standalone code |
