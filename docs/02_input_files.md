# Input files

ELMAG 3.03 reads four plain-text files from the working directory (`read_input_files` in `init303.f90`).

**Format rules**

* The files are read with Fortran list-directed `read(1,*)`, **one value per line, in a fixed order**. Everything after the value on a line is ignored, so `! comment` is just a convention.
* No line may be skipped or added. If a value has the wrong type, ELMAG stops with `wrong type of variable for <name>`. If the file is too short, it stops with `end of file reached`.
* Numbers can be written as `1d-14`, `1.e-14` or `1e-14`.
* Logicals are `.true.` / `.false.` (also `T` / `F`).
* Plasma model codes such as `N`, `A`, … are read as strings and may be unquoted.

Unless stated otherwise, the units are: **energies in eV, angles in degrees, time delays in years, field strength in Gauss.**

## `input_src` – source

| Line | Variable | Example | Meaning |
|---|---|---|---|
| 1 | `en_dist` | `2` | Primary energy distribution:<br>1 = fixed energy `en_br`<br>2 = broken power law<br>3 = user function `w_spec(E)` in `user303.f90` (edit and recompile) |
| 2 | `gam1` | `0.67d0` | Index α₁ in dN/dE ∝ E^(−α₁) for E < E_br. Enter it **positive**: 2 means E⁻². |
| 3 | `gam2` | `0.67d0` | Index α₂ for E > E_br |
| 4 | `en_max` | `2d13` | Maximal injection energy. **Also the upper end of all rate tables and histograms.** |
| 5 | `en_min` | `1d12` | Minimal injection energy |
| 6 | `en_br` | `2d12` | Break energy. For `en_dist=1` this is the injection energy. |
| 7 | `z_dist` | `1` | Redshift distribution:<br>1 = single source at `z_max`<br>2 = source population uniform in comoving distance up to `z_max`, weighted by (1+z)^m. (The comment in the file also mentions 3; that is not implemented.) |
| 8 | `m` | `2.d0` | Evolution index for `z_dist=2` |
| 9 | `z_max` | `0.14d0` | Source redshift (`z_dist=1`) or maximal redshift (`z_dist=2`) |
| 10 | `th_jet` | `3.d0` | Jet **half-opening angle** θ_jet (deg; axis to edge, the full aperture is 2θ_jet). In 3D it is both the σ of the Gaussian jet weight and a hard cut; in 1.5D only the cut. See [03](03_physics_and_parameters.md#source-geometry-jet). |
| 11 | `th_jetx` | `3.d0` | Viewing angle (misalignment) between the jet axis and the line of sight (deg); the axis is tilted towards +x. Used only in 3D mode. |

**How energies are sampled.** For `en_dist = 2` and `3`, energies are drawn uniformly in ln E between `en_min` and `en_max`. Each primary carries the weight

* `w = (E/E_br)^(1-α) · ln(en_max/en_min)` for `en_dist=2`
* `w = w_spec(E)` for `en_dist=3`, where `w_spec` must return **E·dN/dE**.

For `en_dist=1`, `w = ln(en_max/en_min)`.

## `input_b` – intergalactic magnetic field

| Line | Variable | Example | Meaning |
|---|---|---|---|
| 1 | `b_model` | `2` | 1 = uniform field (along x, \|B\| = B_rms)<br>2 = turbulent field<br>3 = field on a grid from file `Bgrid`<br>(4 = cell model: only in the Python interface, see [03](03_physics_and_parameters.md#magnetic-field). The standalone code has no 3D cell model. In 1.5D mode the deflections are always computed cell by cell with cell size `L_c`.) |
| 2 | `B_rms` | `1.d-14` | rms field strength (G). Also used for synchrotron losses and the step-size correction for **all** `b_model`s. Do not use 0 in 3D mode (see [06](06_known_issues.md)). |
| 3 | `L_c` | `1d0` | "Correlation length" in Mpc. This is the unit of lines 5–6, the RK step size and the cell size of the 1.5D mode. In 3D turbulent mode the **effective** coherence length follows from lines 4–6. |
| 4 | `gamma` | `1.66667d0` | Spectral index: per-mode amplitude ∝ k^(−γ/2). See [03](03_physics_and_parameters.md#magnetic-field) for what this means for E(k). |
| 5 | `L_max/L_c` | `5d0` | Largest turbulent scale, in units of L_c (k_min = 2π/L_max) |
| 6 | `L_min/L_c` | `5d-4` | Smallest turbulent scale (k_max = 2π/L_min) |
| 7 | `n_k` | `200` | Number of Fourier modes, log-spaced between k_min and k_max |
| 8 | `h` | `0.d0` | Helicity, \|h\| ≤ 1 |
| 9–11 | `nx, ny, nz` | `10` | Grid dimensions for `b_model=3`. Ignored otherwise, but the lines must be present. |

### File `Bgrid` (only `b_model=3`)

The file is read from the working directory and has `nx*ny*nz` lines with 6 columns:

```
x  y  z  Bx  By  Bz        (x,y,z in cm, B in Gauss)
```

The loop order is `do i=1,nx; do j=1,ny; do k=1,nz`, so **z runs fastest**. The axes must be strictly increasing. The field is interpolated bilinearly in x-y and linearly in z.

The source sits at the origin and the primaries start along +z (tilted by `th_jetx` in the x-z plane). The grid must therefore cover all positions the e± can reach, out to `rcmb` (the light-travel distance to the observer). There are no bounds checks.

## `input_pls` – plasma instabilities

| Line | Variable | Example | Meaning |
|---|---|---|---|
| 1 | `instability_model` | `N` | N = none<br>A = Broderick et al. 2012<br>B = Miniati & Elyiv 2013<br>C = Schlickeiser et al. 2012/13<br>D = Sironi & Giannios 2014<br>E = Vafin et al. 2019 |
| 2 | `tigm` | `1d4` | IGM temperature (K) |
| 3 | `nigm0` | `1d-7` | IGM density today (cm⁻³). It scales as (1+z)³. |
| 4 | `lum` | `1d45` | Isotropic-equivalent source luminosity (erg/s). Sets the beam density. |
| 5 | `f_scale` | `1.0` | Multiplicative rescaling of the plasma losses |

## `input_oth` – run control and output binning

| Line | Variable | Example | Meaning |
|---|---|---|---|
| 1 | `three_dim` | `.true.` | 3D propagation (true) or the 1.5D small-angle mode of ELMAG 2 (false) |
| 2 | `EBL_model` | `3` | 1 = Kneiske & Dole best fit<br>2 = Kneiske & Dole lower limit<br>3 = Franceschini 2008<br>4 = Finke 2010 model C<br>5 = Gilmore 2012<br>6 = Domínguez 2011 |
| 3 | `nmax` | `10000` | Number of primaries (per MPI process) |
| 4 | `psf_homo` | `.true.` | Sky maps: top-hat PSF (true) or Gaussian (false) |
| 5 | `n_binx` | `541` | Sky-map pixels in x |
| 6 | `n_biny` | `421` | Sky-map pixels in y |
| 7 | `n_bind` | `30` | Pixels per degree |
| 8 | `shiftx` | `3` | Shift of the x axis of the map (deg, **integer**) |
| 9 | `n_bint` | `5` | Number of time-delay maps |
| 10 … 9+`n_bint` | `t_bins(i)` | `1d5` `1d6` `3d6` `1d7` `1d-4` | **Exactly `n_bint` lines.** The first `n_bint-1` values are increasing upper limits of the time-delay bins (years). The **last** value is a small limit: photons with dt below it ("non-interacting", i.e. direct) go into the last map. |

The sky maps cover

* x ∈ [(1 − n_binx/2)/n_bind + shiftx, (n_binx − n_binx/2)/n_bind + shiftx]
* y ∈ [(1 − n_biny/2)/n_bind, (n_biny − n_biny/2)/n_bind]

## Parameters hard-coded in the source

To change these in the standalone code you must edit the source and recompile. In the Python interface they are all settable.

| Where | Name | Value | Meaning |
|---|---|---|---|
| `user303.f90`, `user_variables` | `ethr` | `1.d6` eV | Tracking threshold. Particles below it are dropped, and ICS photons below it count as continuous loss. |
| | `ir_rescale` | `1.d0` | Multiplies the EBL density |
| | `a_smp` | `0.9d0` | Weighted ("thinned") sampling of secondaries: 0 = none, 1 = maximal |
| `user303.f90`, `user_result` | `n_bin, n_bin2, n_bin3` | 81, 2, 7 | Histogram sizes |
| | `filename` | `'_303'` | Suffix of the output files |
| `user303.f90` | `w_spec` | E^(−1.2)·exp(−E/10 TeV) | Spectrum for `en_dist=3` (returns E·dN/dE) |
| | `jet_distribution` | Gaussian | Jet profile |
| | `thereg_en` | Fermi / H.E.S.S. | 95 % PSF used for `spec_95` and the sky maps |
| `elmag303.f90` | `dz_max` | 0.05 | Maximal redshift step |
| | `eps, h1, hmin` | 1e-5, L_c/1e3, L_c/1e8 | Runge-Kutta accuracy and step sizes (3D) |
| `modules303.f90` | `n_max` | 100 | Stack size (`enlarge storage!` error) |
| | `cosmology` | Ω_m=0.3, Ω_Λ=0.7, h=0.7 | Must match `Tables/redshift` |
| `init303.f90` | `iseed` | 15321+2·myid | Random seed |

## Tables

| File | Used for | Format |
|---|---|---|
| `redshift` | All models: t(z), z(t), distance(z) | 311 lines: `t/t0  z  r` (cosmology of module `cosmology`) |
| `n_bestfit10.dat` | EBL 1 | 201 lines: `eps[eV]` (increasing), then 201 densities on a z grid with Δz = 0.025 |
| `z-IR.dat`, `n_lowerlimit10.dat` | EBL 2 | z grid (`index z`); 160 lines `eps` (decreasing) + 200 densities |
| `n_Fra1.dat`, `n_Fra2.dat` | EBL 3 | Pairs (log10 eps, log10 eps·dn/deps) for z = 0, 0.2, …, 2 |
| `n_Finke.dat` | EBL 4 | 397 lines `eps` + 500 values, z = 0, 0.01, … |
| `z-IR_Gil.dat`, `n_Gil.dat` | EBL 5 | Proper (not comoving) density |
| `z-IR_Dom.dat`, `n_Dom.dat` | EBL 6 | 17 redshifts; 50 lines `eps` (decreasing) + 17 values |
| `n_Fra.dat` | not used in 3.03 | Old Franceschini format |

The densities are dn/dε in cm⁻³ eV⁻¹. They are **comoving**, and ELMAG multiplies them by (1+z)³; the exception is Gilmore, whose table is already proper. Only 2.5 meV ≤ ε ≤ 12 eV is taken from the tables. The CMB and the radio background are added analytically.

The number of rows and columns of each table is hard-coded in `init_EBL`. To use a new EBL model in the standalone code, the simplest route is to overwrite `n_Dom.dat` / `z-IR_Dom.dat` with a table of the **same shape** (50 × 17). With the Python interface, any shape can be passed directly (EBL model 7).
