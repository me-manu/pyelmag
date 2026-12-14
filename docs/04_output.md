# Output

## What the standalone code writes

`user_output` (in `user303.f90`) writes the following files to `Output/`. The suffix is `filename = '_303'`. Every histogram is divided by the total number of primaries (`nmax · n_proc`).

All spectra are **E²dN/dE in eV per primary**, on 80 log bins between `ethr` and `en_max`. The first column is the bin centre `E_i = ethr·(en_max/ethr)^((i−0.5)/80)`. Internally each registered particle adds `w·E/Δln E`.

The normalisation follows the primary weights. For `en_dist=2`, the injected spectrum histogrammed the same way would be E²dN/dE = E·(E/E_br)^(1−α), so ratios to it are straightforward.

| File | Columns |
|---|---|
| `spec_diff_303` | `E`, photons, e± (all particles reaching the observer, any angle and delay) |
| `spec_95_303` | `E`, photons with θ < θ₉₅(E), photons with θ ≥ θ₉₅(E) (built-in PSF) |
| `spec_t_303` | `E`, then 7 columns: photons inside θ₉₅ split by time delay into dt < 10 yr, 10–10², 10²–10³, 10³–10⁴, 10⁴–10⁵, 10⁵–10⁶, ≥ 10⁶ yr. Photons with θ = 0 or dt = 0 go into the first column. In the standalone 3D code, delays above 10⁻³ × the light-travel time are depleted (1.8·10⁶ yr at z = 0.14, 2.8·10⁵ yr at z = 0.02): see [06](06_known_issues.md), item 18. |
| `spec_c_303` | Same as `spec_t`, but cumulative over the time columns |
| `AngRes/angle_matrix_303<k>`, k = 1…n_bint | Sky map for time bin k (see below) |
| `lint` | `E`, inverse mean free path at z = 0 for photons and e±, in Mpc⁻¹ (written by `plots`) |
| `psf95` | `E`, θ₉₅(E) |
| `tau_303` | Optical depth vs E for z = 0.01, 0.2, …, 1 (only if `debug>0`) |

ELMAG also writes the file `error` (warnings and errors) and, on stdout, the number of photons per sky-map time bin and the number of "bad particles".

### Sky maps

The first line of each map file is `th_jetx  n_binx  n_biny  shiftx  n_bind`. It is followed by `n_binx` lines (x index i) of `n_biny` values (y index j). The pixel centres are

```
theta_x(i) = (i - n_binx/2)/n_bind + shiftx      [deg]
theta_y(j) = (j - n_biny/2)/n_bind               [deg]
```

Each photon with E > `ethr` adds to the maps (`psf_spread`):
* with a top-hat PSF: `w·E/σ²` to every pixel within σ = θ₉₅(E);
* with a Gaussian PSF: `w·E·exp(−2r²/σ²)` (not normalised).

The maps are therefore **energy-flux maps integrated over all energies above `ethr`**. There is **no energy selection**: you cannot get a map for, say, 1–10 GeV only.

The time bins:
* Map k < `n_bint` holds `t_bins(k−1) ≤ dt < t_bins(k)`, with `t_bins(0)` effectively `t_bins(n_bint)`.
* Map `n_bint` holds dt < `t_bins(n_bint)` (direct photons).
* Photons with dt > `t_bins(n_bint−1)` are dropped.

`psf_spread` loops over every pixel for every photon (541 × 421 by default). For low `ethr` this costs more than the cascade itself.

## Is per-particle information available?

**Yes, internally.** `cascade` calls

```fortran
call register(e0, thex, they, weight, dt, icq)
```

once for **every particle with E > `ethr` that reaches the observer**. The arguments are:

| Argument | Meaning |
|---|---|
| `e0` | Observed energy (eV) |
| `thex`, `they` | Observed angles in x and y (deg); in 1.5D mode `thex` = θ and `they` = 0 |
| `weight` | Full weight (primary × thinning × jet) |
| `dt` | Time delay (yr) |
| `icq` | Particle type |

The standalone code only bins these into the histograms above and throws the particle away.

The Python interface ([05](05_python_interface.md)) replaces `register` and stores every call in an event list. You therefore get the **unbinned** photons (and optionally e±) at the observer. On top of that, it records:
* the id of the primary, from which its energy, weight and redshift follow;
* for 3D runs, the jet angle ϑ.

With these you can:

* bin in E, θ and dt in any way (energy-resolved halos, light curves with any time binning);
* apply any PSF or instrument response;
* re-weight to any injection spectrum **without re-running** (weights are linear and the cascade does not depend on them);
* re-weight the jet profile, if you simulated with a uniform profile.

What is *not* available, even internally:
* the full cascade tree (which interaction produced which particle);
* the arrival position on the sphere is not passed to `register`. The Python interface takes it from `angle_delay_3d`: with `Output(store_vectors=True)` you get the arrival point and arrival direction of every 3D photon (see [03](03_physics_and_parameters.md#how-the-3d-mode-gets-photons-to-the-observer-and-how-this-compares-with-parallel-transport));
* sensible angles for e± (for leptons, `thex`/`they` hold stale values from the last photon).

## Direct vs. cascade photons

There is no explicit flag, but the two are cleanly separated. A primary photon that never interacts reaches the observer with **exactly** `dt = 0`. It also has `theta = 0`, because ELMAG's rotation puts it on the line of sight. Every cascade photon has `dt > 0`: in a test with B = 10⁻¹⁵ G, the smallest cascade delay was 1.6·10⁻⁵ yr. So:

```python
direct  = ev.direct              # same as (ev.icq == 0) & (ev.dt == 0)
cascade = ev.select(~ev.direct)  # normalisation (primaries table) is kept
_, casc_dnde, _ = ev.spectrum(e_bins, dt_min=0)   # cascade spectrum directly (dt > 0)
```

Further checks on a 3D and a 1.5D run (z = 0.14, ~3000 primaries each):
* There is at most one direct photon per primary.
* Its energy is e₀/(1+z) to within 0.15 %. The adiabatic loss is applied step by step, so the energy comes out about 0.14 % low.
* In 3D, its `thjet` equals the misalignment, and its weight is w₀ times the jet weight at that angle.
* All cascade photons had E < 0.16·e₀ in this test. Do not use an energy cut as the criterion, though; use `dt == 0`.
* ELMAG's own convention for "non-interacting" photons is `dt < t_bins[-1]` (10⁻⁴ yr by default). That is less clean: one cascade photon in the test had dt = 1.6·10⁻⁵ yr.

After `EventList.transport()` the angles of direct photons are only zero to round-off, but `dt` is unchanged, so `ev.direct` still works. The direct flux per primary is `ev.select(ev.direct).spectrum(e_edges)`. Its ratio to the injected spectrum gives exp(−τ).

## Saving the event list (FITS / astropy)

`EventList.write_fits(path)` writes one FITS file with two binary-table extensions:

| Extension | Rows | Columns (unit) |
|---|---|---|
| `EVENTS` | One per particle at the observer | `e` (eV), `thx`, `thy` (deg), `dt` (yr), `w`, `thjet` (deg), `icq`, `prim`; with `store_vectors` also `rx ry rz vx vy vz` (unit vectors) |
| `PRIMARIES` | One per injected particle | `e0` (eV), `w0`, `z0`, `p0` (1/eV, proposal density) |

`EVENTS['prim']` is the row index into `PRIMARIES`. Every column has its unit in `TUNITn` and a description as the comment of `TTYPEn`.

Both extension headers contain the configuration:
* one `HIERARCH` card per parameter, e.g. `HIERARCH BFIELD B_RMS = 1E-15` or `HIERARCH JET MISALIGNMENT = 0.0`;
* `N_PRIM` and the normalisation convention;
* run information such as `HIERARCH BAD_PARTICLES`;
* the complete configuration as JSON in the long-string card `CONFIG`.

```python
ev.write_fits("run.fits", overwrite=True)
ev = EventList.read_fits("run.fits")                # meta['config'] = dict
cfg = pyelmag.config_from_dict(ev.meta["config"])   # rebuild ElmagConfig
events, primaries = ev.to_astropy()                 # astropy Tables with units

from astropy.table import Table                     # or without pyelmag
t = Table.read("run.fits", hdu="EVENTS")
```

An EBL table passed from Python (e.g. from ebltable) is recorded by name and range only. A B grid is recorded by its shape only.
