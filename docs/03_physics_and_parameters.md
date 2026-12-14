# Physics, geometry and numerical parameters

This page describes what the code does with the parameters, as read from the source. Where the code behaves in a non-obvious way, the relevant routine is named so you can check it.

## Units and conventions

| Quantity | Unit | Note |
|---|---|---|
| Energy | eV | Particle energies at the observer are **observed** energies: the adiabatic loss over the path is included. |
| Angles | degree | |
| Time delay `dt` | **years** | Delay relative to straight-line propagation (`cy` = c in cm/yr) |
| Lengths (internal) | cm | `L_c` is given in Mpc in the input |
| Magnetic field | Gauss | |
| Particle type `icq` | 0 = photon, ±1 = e± | |

## Cosmology and distances

The module `cosmology` hard-codes flat ΛCDM with Ω_m = 0.3, Ω_Λ = 0.7, h = 0.7. The table `Tables/redshift` (t/t₀, z, r) must be consistent with it.

A source at redshift z sits at the centre of a sphere of radius `rcmb = (1 − t(z)/t₀)·t₀·c`, the **light-travel distance**. Particles are tracked until they reach this sphere. The redshift along the path follows from the travelled light time (`t_z`, `z_t`).

## Source geometry (jet)

### Angles and symbols

| ELMAG name | pyelmag name | Meaning |
|---|---|---|
| `th_jet` | `Jet.opening` | Jet **half-opening angle** θ_jet: the angle between the jet axis and the edge of the jet, *not* the full aperture (which is 2·θ_jet). In 3D it plays two roles: it is the σ of the Gaussian jet profile exp(−ϑ²/2θ_jet²), and it is a hard cut (photons with ϑ > θ_jet are dropped). The Gaussian is therefore truncated at 1σ. In 1.5D it is only the hard cut (top-hat jet). |
| `th_jetx` | `Jet.misalignment` | **Viewing angle:** the angle between the jet axis and the line of sight. The jet axis is tilted towards +x (hence the "x"). Used in 3D only; 1.5D assumes an on-axis jet. |
| `the_s` | `thjet` (event column) | **Emission angle** ϑ: the angle between the direction in which the photon's primary left the source and the jet axis (see below how it is obtained). |
| `thex`, `they` | `thx`, `thy` | **Observed position on the sky**, relative to the source, in degrees: two orthogonal components. `thx` lies in the plane of the line of sight and the jet axis; for a misaligned jet the halo is shifted to positive `thx`. θ = √(thx² + thy²) is the angular distance from the source. In 1.5D, `thx` = θ and `thy` = 0. |
| `dt` | `dt` | Time delay relative to a photon that travelled straight from the source (years). |

All angles are in degrees.

### 1.5D mode

`three_dim = .false.` (`angle_delay_1d`): the deflection of the e± is accumulated as a random walk, with one independent kick per cell of length `L_c` (deflection per cm = 294·B/E). The code then uses small-angle geometry in the triangle source → point where the photon was produced → observer:
* the photon's total deflection β;
* its observed angle θ = asin(d/r_obs · sin β), where d is the distance of the production point from the source;
* its emission angle β − θ.

A photon is dropped if β − θ > `th_jet`; there is no Gaussian weight and no misalignment. If the accumulated deflection exceeds 90°, the code gives up and assigns a random direction.

### How the 3D mode gets photons to the observer (and how this compares with parallel transport)

#### Frame, state vector, observer sphere

* **Simulation frame:** Cartesian coordinates with the source at the origin. The **z axis is the line of sight**, i.e. the direction from the source to the observer.
* **Jet axis:** p₀ = (sin θ_jetx, 0, cos θ_jetx), tilted by `th_jetx` from z in the x-z plane. In the code its components are the variables `vx0` = sin θ_jetx and `vz0` = cos θ_jetx (set in `init`).
* **Particle state:** every particle carries a 6-vector `y`. `y(1:3)` is the position relative to the source in cm, and `y(4:6)` is the unit vector of its direction of motion (velocity / c). The RK integrator advances this vector through the B-field; photons move in straight lines.
* **Observer distance:** r_obs (`rcmb` in the code) is the light-travel distance between source and observer, (1 − t(z)/t₀)·c·t₀.
* **Observer sphere:** the sphere of radius r_obs around the source. Every point on it is a possible observer position.

#### Why one emission direction is enough

ELMAG does **not** inject primaries into a cone. *Every* primary leaves the source in exactly the same direction, the jet axis p₀. The cone is produced afterwards, through a symmetry argument and a weight:

1. In a statistically isotropic field (turbulent or cell), any rigid rotation of a particle history about the source gives another history that is just as likely.
2. A photon that arrives at the point R on the observer sphere misses the real observer, who sits on the z axis, unless R = ẑ.
3. Rotate the photon's whole history (its primary, every e± and the photon itself) by the rotation Q that carries R onto ẑ. The rotated history ends exactly at the observer. It started in direction Q·p₀ instead of p₀: it was emitted at an angle ϑ from the jet axis, with ϑ ≈ the angle between R and ẑ.
4. Give the photon the jet weight f(ϑ). Rotations preserve solid angle, so the spread of arrival points over the sphere samples the emission directions in the cone with the correct density; no extra Jacobian is needed.

So no statistics are wasted: every photon that reaches the sphere counts, and a photon arriving far from ẑ stands for emission far from the jet axis.

Example: an unscattered primary arrives at R = p₀. Its angle to ẑ is θ_jetx, so its emission angle is ϑ = θ_jetx: the line of sight lies θ_jetx off the jet axis, as it should. The rotation puts it at the source position, (thx, thy) = (0, 0).

Each detected photon gets its own rotation. The photons of one primary are therefore not "one cascade seen by one observer", but the expectation values (spectra, maps, light curves) are correct.

#### What the code does at detection (`angle_delay_3d`)

1. **End of tracking:** a particle is tracked until its distance from the source, |x| = √(y(1)² + y(2)² + y(3)²) (`pos` in the code), reaches 0.999·r_obs (`Accuracy.r_stop`), or until E ≤ `ethr`. See "End of tracking and time delays" below.
2. **Projection onto the sphere:** the position is extrapolated along `y(4:6)` onto the sphere. This gives the **arrival point** R and the **arrival direction** v (both unit vectors).
3. **Discards:** particles whose z velocity `y(6)` becomes negative during tracking, and arrivals with R_z < 0, are thrown away.
4. **Observed position:** with the per-component angles α = (atan(R_x/R_z), atan(R_y/R_z)) and β = (atan(v_x/v_z), atan(v_y/v_z)), the code sets

   thx = −(β_x − α_x),  thy = −(β_y − α_y).

   This approximates the rotation Q by a shift in the (atan x/z, atan y/z) plane. The minus sign is there because the observer sees the photon coming from the direction opposite to its motion.
5. **Emission angle and weight:** ϑ = √(α_x² + α_y²), approximately the polar angle of R. The photon gets the weight exp(−ϑ²/2θ_jet²) and is dropped if ϑ > θ_jet. (The "mirror" construction with `xa = th_jetx/2` in the code reduces algebraically to this.)

#### End of tracking and time delays

**How the delay is computed.** For each photon, `dt` is the length of the path the particle and all its ancestors actually travelled, minus r_obs, divided by c. The e± also add a kinematic term (the time lag from their speed being below c). Nothing is binned or discretised in time: the step size and the 0.999·r_obs stop do **not** limit the time resolution.
* Photons always move in straight lines. Stopping them at 0.999·r_obs and extrapolating onto the sphere (step 2) is therefore exact.
* The RK tolerance does not matter: `ode_eps` = 10⁻⁸ instead of 10⁻⁵ gave the same delay distribution down to 10⁻⁶ yr.
* The only resolution floor is floating-point rounding of the path length: about 10⁻¹⁶·r_obs/c, i.e. about 2 s at z = 0.02, 12 s at z = 0.14 and 35 s at z = 0.5, per operation. Delays below roughly a minute (10⁻⁶ yr) are therefore not reliable in 3D. In practice this only matters for very fast flares.

**Why the stop is at 0.999·r_obs.** Each step is at most the remaining radial distance r_obs − |x|. A particle that does not move exactly radially therefore approaches the sphere only asymptotically, so the code needs a tolerance to stop. Two consequences follow.

1. **e± near the observer are not followed.** An e± that gets closer than (1 − r_stop)·r_obs to the sphere is stopped: 0.6 Mpc at z = 0.14, or 80 kpc at z = 0.02. Its further deflection and its later inverse-Compton photons are lost. This affects only cascades that start within that distance of the observer, i.e. a fraction of order (1 − r_stop)·r_obs / (photon mean free path) of the flux: well below 1 % for the usual set-ups.

2. **Bug in the original code: maximum delay.** After a step that was cut short at the sphere, the original code calls the **interaction** routine whenever the particle ended inside r_stop·r_obs. It assumes that such a step always reaches the stop radius. For a photon on a straight line, the gap left after that step equals its own geometric path excess, i.e. c·dt. So **every photon with dt > (1 − r_stop)·t_LT is forced to pair-produce close to the observer** and removed, where t_LT is the light-travel time:

   | z | t_LT | max. delay in the original code (r_stop = 0.999) |
   |---|---|---|
   | 0.02 | 2.8·10⁸ yr | 2.8·10⁵ yr |
   | 0.05 | 6.7·10⁸ yr | 6.7·10⁵ yr |
   | 0.14 | 1.8·10⁹ yr | 1.8·10⁶ yr |
   | 0.5 | 5.0·10⁹ yr | 5.0·10⁶ yr |
   | 1.0 | 7.7·10⁹ yr | 7.7·10⁶ yr |

   Photons whose delay comes mostly from their parent e± (not from their own straight path) can still exceed this limit, so the cut is not sharp. The flux beyond it is nevertheless strongly depleted. Moving `r_stop` closer to 1 makes this worse: in a test at z = 0.02 with B = 10⁻¹⁷ G, the flux disappeared above 2.7·10³ yr for r_stop = 0.99999 and above 27 yr for r_stop = 0.9999999.

   **Fix in `src/` (`Accuracy.fix_boundary_step = True`, the default):** a step cut short at the sphere never ends in an interaction; the particle simply continues to be tracked. Tests at z = 0.14, B = 10⁻¹⁵ G (16 000 primaries, 1–30 TeV):
   * Below 1.8·10⁶ yr, the original and the fixed code agree within the statistical errors in every energy and delay bin.
   * Above it, the original misses 37 % of the 1–10 GeV flux in that bin (about 10σ) and about 18 % at 10–100 GeV.
   * With the fix, `r_stop` = 0.999, 0.99999 and 0.9999999 give the same delay distribution, at the same run time.

   This matters for steady-state cascade fluxes and for weak fields, where much of the GeV flux has delays of Myr. For delays of up to ~10⁵ yr at z ≳ 0.02 the original code is fine. The 1.5D mode is not affected: there the step ends exactly at the sphere.

**Recommendation:** keep `fix_boundary_step=True` and, if e± close to the observer matter, use e.g. `r_stop=0.99999`. Only for the one-to-one comparison with the standalone code does `pyelmag.standalone.STANDALONE_ACCURACY` switch the fix off.

#### Where the small-angle approximation enters, and how good it is

The **propagation itself is exact**: full 3D integration of the Lorentz force, with no small-angle approximation. Only the final mapping in steps 4 and 5 is approximate. It treats the rotation Q as a shift of atan angles, which is correct to first order in the angles. The error depends on two angles:

* α, the angle between the arrival point R and the line of sight. Because of the cut ϑ ≤ θ_jet, and ϑ ≈ α, **α never exceeds `th_jet`**.
* θ, the observed angle of the photon (the halo size).

The table compares ELMAG's mapping with the exact rotation (maximum over all orientations; error of the observed position in degrees, relative error in brackets):

| α (≤ `th_jet`) | θ = 0.1° | θ = 1° | θ = 5° | θ = 20° | error of ϑ |
|---|---|---|---|---|---|
| 1° | 2·10⁻⁵ (0.02 %) | 3·10⁻⁴ (0.03 %) | 0.01 (0.2 %) | 0.4 (2 %) | 4·10⁻⁵ |
| 3° | 1·10⁻⁴ (0.1 %) | 0.002 (0.2 %) | 0.02 (0.4 %) | 0.6 (3 %) | 0.001 |
| 10° | 0.002 (2 %) | 0.02 (2 %) | 0.12 (2 %) | 1.2 (6 %) | 0.04 |
| 30° | 0.015 (20 %) | 0.15 (20 %) | 0.85 (20 %) | 5 (30 %) | 1.1 |
| 60° | 0.1 (100 %) | 1 (100 %) | 5 (100 %) | 29 (100 %) | 10 |

Rule of thumb: the relative error of the observed position is about α² (α in radians), plus about θ²/6 for large halos. The error of ϑ is about α³/3.

* **Percent-level or better** if `th_jet` ≲ 5–10° and the halo is ≲ 10°. This covers the usual blazar set-ups.
* **Wrong** for wide jets or large viewing angles (`th_jet` ≳ 30°, e.g. radio galaxies seen far off-axis). Halo sizes and shapes are then off by tens of percent, and the jet weights are evaluated at the wrong angles.

Further limitations of ELMAG's geometry, independent of the approximation:
* Because of step 3, photons or e± that are turned by ≳ 90° away from +z are lost. In the per-component atan formulas v_z → 0 would diverge anyway.
* The symmetry argument requires a statistically isotropic field. For `b_model = 1` (uniform field along x) and for grid fields, the rotation changes the field orientation that the particle effectively saw, so the 3D jet geometry is only approximate there.
* A single field realisation adds cosmic variance. Average over several `field_seed`s for final results.

#### Comparison with CRPropa and parallel transport

CRPropa propagates full 3D vectors and never uses a small-angle approximation. A parallel-transport post-processing like simCRpropa rotates the vectors exactly. The underlying idea, using the whole sphere and rotating each hit onto the line of sight, is the same as in ELMAG.

| | ELMAG 3.03 | CRPropa + parallel transport |
|---|---|---|
| Detector | Whole sphere of radius r_obs | Whole sphere around the source |
| Initial direction | Same for all primaries (jet axis p₀); a global constant, so it is not stored per particle | Sampled in a cone and stored with each candidate |
| Needed at detection | R, v (p₀ is known) | Position, momentum, initial momentum |
| Rotation of R onto the line of sight | Shift of atan angles (first order; see the table above) | Exact rotation |
| Jet geometry | Weight and hard cut on ϑ ≈ angle(R, z), applied during the run | Weight on the angle between the rotated initial momentum and the jet axis |
| Large deflections | Lost beyond ≈ 90° from +z | Kept |

#### Exact rotation in Python

`Output(store_vectors=True)` stores R and v for every 3D photon (event columns `rx`, `ry`, `rz`, `vx`, `vy`, `vz`: unit vectors in the simulation frame). `EventList.transport()` then replaces steps 4 and 5 by the exact rotation:
* Q is the minimal rotation that carries R onto ẑ (Rodrigues formula), i.e. parallel transport along the great circle from R to the line of sight.
* The observed position follows from Q·v.
* The emission angle is the exact angle between Q·p₀ and the jet axis.

This removes the small-angle error, but not the loss of particles turned by more than 90°.

Because p₀ only fixes the simulation frame, `transport` can also change the **viewing angle, half-opening angle and jet profile after the run**. Simulate once with `Jet(misalignment=0, opening=180, profile="uniform")`, which switches off ELMAG's own weight and cut, then call `ev.transport(misalignment=..., opening=..., profile=...)`. `random_azimuth=True` additionally rotates each event by a random angle about the line of sight (the remaining freedom of Q). This removes the assumption that the cascade is axially symmetric around p₀, at the cost of extra noise.

Checks done:
* With the simulation's own jet, the exact and the small-angle mapping agree to 10⁻⁴–10⁻² degrees for halos below 1°.
* A run with an on-axis, uniform jet, transported afterwards to a Gaussian jet with θ_jet = 4° viewed 3° off-axis, reproduces a direct run with that jet within about 1σ. This holds for the photon number, ⟨θ⟩ and ⟨thx⟩ in the 3–30 GeV, 30–300 GeV and 0.3–3 TeV bins (8 field realisations, 12 000 primaries each).

#### Practical consequences

* Inside the run, `th_jet` acts **twice**: as the Gaussian width and as a hard cut at 1σ. In the default `input_src`, `th_jet = th_jetx = 3°`. The unscattered primaries then sit exactly on the cut, and whether they are kept depends on rounding (see [06](06_known_issues.md)). Use `th_jet` slightly larger than `th_jetx`, or clearly different.
* `EventList.reweight_jet` (uses ELMAG's ϑ) or `EventList.transport` (exact, needs `store_vectors`) apply any jet profile afterwards.

## EBL and photon backgrounds

Every background includes the CMB (black body, T = 2.35·10⁻⁴ eV) and a radio background (broken power law, constants in `EBL_fit`), both added analytically. On top of this comes the chosen EBL table between ε = 2.5 meV and 12 eV (`eirmin`, `eirmax`), interpolated quadratically in log n.

`ir_rescale` multiplies the EBL part.

Interaction rates are tabulated once at start-up (`tabulate_rates`):
* **Energy:** 100 log-spaced energies from threshold up to **`en_max`**. Injecting above `en_max` therefore means extrapolating.
* **Redshift:** 51 redshifts, z = 0 … 5.

The rejection-sampling parameters in `sample_photon` / `sample_electron` were tuned for the built-in EBL models. A comment in the source warns that they may need re-tuning for much higher EBL densities.

### Using EBL models from `ebltable`

`ebltable.ebl_from_model.EBL.readmodel(name).n_array(z, E_eV)` returns dn/dε in cm⁻³ eV⁻¹. Compared with ELMAG's `n_Dom.dat` (`pyelmag.ebl.compare`), the Domínguez model agrees to about 1 % at z = 0 for 10 meV–3 eV. Elsewhere the differences are 5–17 % at z = 0.1–0.5 (largest at the edges of the energy range) and 10–30 % at z = 1. Both tables are therefore on the same footing: `n_array` returns the **comoving** density, which is what ELMAG expects (no (1+z)³ conversion is needed). The remaining differences come from different tabulations and interpolations of the same model; at z = 2.5 they reach a factor of about 2. Use `pyelmag.ebl.compare` to check the model you use.

`pyelmag.ebl.from_ebltable` builds a table on the energy grid ELMAG needs and passes it in as EBL model 7.

## Magnetic field

* **`b_model=1`**: uniform field B_rms along x.
* **`b_model=2`**: turbulent field (`generate_B_turb`). It is the superposition of `n_k` plane waves:
  * k is log-spaced between 2π/L_max and 2π/L_min;
  * directions, phases and polarisations are random, with helicity h;
  * the amplitude is ∝ k^(−γ/2);
  * the total is normalised so that ⟨B²⟩ = B_rms².

  The random modes are drawn once at initialisation. With the standalone code's fixed seed this is always the same realisation.
* **`b_model=3`**: grid field (see [02](02_input_files.md#file-bgrid-only-b_model3)). The grid must cover every position the e± can reach, out to `rcmb` (hundreds of Mpc), with no bounds checks. A fine cell-like field on such a grid would need far too much memory: (1200 cells)³ × 3 doubles ≈ 40 GB for 1 Mpc cells at z = 0.14.
* **`b_model=4`, cell model (pyelmag addition, 3D)**: space is divided into cubes of side `L_c`. Each cube has a uniform field of strength `B_rms` and an isotropically random direction (`generate_B_cell` in `src/bturb_f2py.f90`). The direction is a hash of the integer cell index and a seed. The field therefore needs no memory, is defined everywhere and is reproducible. `BField(model="cell", cell_offset=...)` shifts the grid; by default the shift is random, so the source is not on a cell corner. Checked: the field is constant within a cell, ⟨B_i²⟩ = B_rms²/3 for each component, and the mean is about 0. The RK integrator handles the jumps at the cell faces through its adaptive step size. This model is not available in the standalone code.
* **1.5D mode** is always a cell model: the deflection is accumulated as a random walk with one independent kick per cell of length `L_c` (`b_model` is ignored).

**Coherence length.** `test_turbB` (run with `debug>0`) prints the effective coherence length

  L_c,eff = L_max/2 · (α−1)/α · (1 − ρ^α)/(1 − ρ^(α−1)),  with ρ = L_min/L_max and α = `gamma`.

For α = 5/3 and L_min ≪ L_max this gives L_c,eff ≈ L_max/5. This is why the default input uses `L_max/L_c = 5`: the effective coherence length then equals the `L_c` you enter.

**Spectral index – please check.** The modes are log-spaced and each has variance ∝ k^(−γ). The field therefore has dB²/d ln k ∝ k^(−γ), which means E(k) = dB²/dk ∝ k^(−γ−1). A Kolmogorov spectrum E(k) ∝ k^(−5/3) would correspond to `gamma = 2/3`, not 5/3. The L_c,eff formula above, on the other hand, assumes E(k) ∝ k^(−α) with α = `gamma`. Either the meaning of `gamma` or the coherence-length formula is off by one in the exponent. Please verify this, for example by computing the power spectrum of `generate_B` along a line, before quoting a turbulence spectrum.

**Field strength elsewhere.** `B_rms`, not the local field, is used for:
* synchrotron losses (`eloss`);
* the Larmor-radius step correction (`propagate`);
* the whole 1.5D mode.

The field is not rescaled with redshift.

## Energy losses and interactions

* Pair production and ICS on the background photons are sampled exactly.
* For e±, the energy lost to ICS photons below `ethr` is treated as a continuous loss (`zloss`).
* Synchrotron loss uses `B_rms`.
* Plasma-instability losses `instability_rate(E,z,D)` (models A–E) are scaled by `f_scale`. They depend on the beam density, which is set by `lum`.
* Adiabatic loss applies to all particles.

## Weights and thinning

* **Primary weights:** see [02](02_input_files.md#input_src--source).
* **Thinning:** each secondary with energy fraction x of its parent is kept with probability x^`a_smp` and then gets its weight divided by that probability (`store_particle`). `a_smp = 0` follows every secondary, which is slow. `a_smp = 0.9` (the default) strongly thins low-energy secondaries; the results are still unbiased, but with larger weight fluctuations.
* **Jet weights:** in 3D mode, the jet weight multiplies the particle weight at registration.

Each registered particle's weight is the product of all of these. Histograms are Σ w (·E) divided by the number of primaries.

## Resolution and accuracy parameters

| Parameter | Default | Effect |
|---|---|---|
| `ethr` | 1 MeV (standalone), 100 MeV (Python default) | Lowest tracked energy. The dominant factor for CPU time and the number of output particles. Set it just below the lowest energy you want to analyse. |
| `a_smp` | 0.9 | Thinning. Lower values mean more particles and smaller weight fluctuations. |
| `dz_max` | 0.05 | Maximal step in redshift. Matters for sources at large z or when energy losses change quickly. |
| `r_stop` | 0.999 | Tracking ends at r_stop·r_obs; the last (1 − r_stop)·r_obs of the e± paths is not followed. See [End of tracking and time delays](#end-of-tracking-and-time-delays). |
| `fix_boundary_step` | True (original behaviour: False) | Prevents the forced interaction that removes photons with dt > (1 − r_stop)·t_LT. |
| RK `eps`, `h1`, `hmin` | 1e-5, L_c/10³, L_c/10⁸ | Accuracy of the 3D orbit integration. Particles whose orbit cannot be integrated are dropped and counted as "bad particles" (`n_kc`). |
| `n_k`, `L_min/L_c`, `L_max/L_c` | 200, 5e-4, 5 | Resolution of the turbulent field. Very low-energy electrons with Larmor radius below L_min see no resonant modes. |
| Histogram binning | 80 log bins from `ethr` to `en_max`; 7 time decades | Fixed in `user_result`. In Python, use the event list instead. |

There is **no fixed time step** in ELMAG (see also [End of tracking and time delays](#end-of-tracking-and-time-delays)). The path is cut into interaction lengths (and at most Δz = `dz_max`), and the 3D RK integrator chooses its own adaptive step within each segment. "Time resolution" of the output therefore only means how you bin `dt`. Each particle's `dt` itself is computed exactly up to the accuracy of the orbit integration.

## Built-in PSF

`thereg_en(E)` returns a 95 % containment radius in degrees:
* E ≤ 300 GeV: Fermi-LAT-like, 10^7.12 · E^(−0.766) + 0.2·exp(−10¹⁰/E);
* above 300 GeV: 0.11° (H.E.S.S.-like).

It is used only for `spec_95`, `spec_t` and the sky maps. With the event list you can apply any IRF yourself.
