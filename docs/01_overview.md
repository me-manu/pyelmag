# ELMAG 3.03 – Overview

ELMAG is a Monte Carlo code for electromagnetic cascades that very-high-energy (VHE) photons or electrons start in the intergalactic medium. It follows:

* **Pair production** γ + γ_bg → e⁺e⁻ on the EBL, CMB and radio background.
* **Inverse Compton scattering (ICS)** e + γ_bg → e + γ.
* **Continuous energy losses:**
  * adiabatic (redshift) losses
  * synchrotron losses
  * ICS losses where the up-scattered photon falls below the threshold `ethr`
  * optionally, plasma-instability losses of the pair beam (new in 3.x)
* **Deflections** of e± in the intergalactic magnetic field (IGMF). These are computed either
  * in a **1.5D small-angle approximation** (as in ELMAG 2.x), or
  * by **full 3D integration** of the equations of motion in a uniform, turbulent or gridded field (new in 3.x). The Python interface adds a cell field.

The code returns spectra, time-delay spectra and sky maps of the photons that reach the observer.

References (printed by `banner`):

* M. Kachelrieß, S. Ostapchenko, R. Tomàs, Comput. Phys. Commun. 183 (2012) 1036, arXiv:1106.5508 (ELMAG 1/2)
* M. Blytt, M. Kachelrieß, S. Ostapchenko, Comput. Phys. Commun. (2020), arXiv:1909.09210 (ELMAG 3)

## Source files

| File | Content |
|---|---|
| `modules303.f90` | Modules `stack` (particle stack, `n_max`=100), `EBL_fit` (EBL arrays, CMB/radio constants), `xsec` (rate tables), `bfield_parameters`, `constants`, `cosmology` (Ω_m=0.3, Ω_Λ=0.7, h=0.7), `internal` (random seed, `debug`). |
| `user303.f90` | **User-editable part.** Module `user_variables` (input parameters plus the hard-coded `ethr`, `ir_rescale` and `a_smp`) and module `user_result` (histograms). Main loop `user_main`, sampling of primaries (`initial_particle`, `w_spec`), jet profile (`jet_distribution`), the **`register`** routine that is called for every particle reaching the observer, PSF smearing (`psf_spread`, `thereg_en`), and output (`user_output`, `plots`). |
| `init303.f90` | `init`, reading of the input files (`read_input_files`), EBL tables (`init_EBL`, `aintIR`), tabulation of interaction rates (`tabulate_rates`, `rate_EBL_tab`, `eloss_thr_tab`), redshift tables (`init_arrays`), `banner`. |
| `elmag303.f90` | Cascade engine: `cascade` (tracking loop), `propagate` (3D Runge-Kutta in the B-field), `angle_delay_3d`/`angle_delay_1d`, `interaction`, stack handling, sampling of the background photon (`sample_photon`, `sample_electron`), cross-sections, energy partition, losses. |
| `bturb303.f90` | Magnetic field: turbulent field from `n_k` Fourier modes (`init_phases`, `init_norm`, `generate_B_turb`), uniform field, grid field read from file `Bgrid` (`init_Bgrid`, `B_interpolation`), `test_turbB`. |
| `plasma303.f90` | Plasma-instability loss rates (models A–E). |
| `aux303.f90` | `error`, random numbers (`ran0`, `psran`), interpolation (`DIVDIF`), cosmology tables (`t_z`, `z_t`, `r_z`, `z_r`), Numerical Recipes ODE solver (`odeint`, `rkqs`, `rkck`). |
| `main_sp301.f90` / `main_mpi301.f90` | Main program, single-processor or MPI version. |
| `Tables/` | EBL tables and the cosmology table `redshift`. In this repository a link to `pyelmag/data/tables/`. |
| `Output/`, `Output/AngRes/` | Output directory. It **must exist** before the run. `plot_ang_res.py` plots a sky map. |

## Program flow

```
main
 ├─ init(myid,n_proc)
 │   ├─ read_input_files     input_b, input_src, input_pls, input_oth
 │   ├─ iseed = 15321 + 2*myid          (fixed seed!)
 │   ├─ init_EBL             read Tables/n_*.dat
 │   ├─ tabulate_rates       rate tables, 0<=z<=5, up to en_max
 │   ├─ init_arrays          Tables/redshift
 │   └─ init_turb            random B-field modes (b_model=2)
 ├─ user_main(myid,nmax)
 │   └─ for nl = 1..nmax:
 │        initial_particle(e0,weight,z)   sample primary
 │        cascade(0,e0,weight,z)          full cascade of this primary
 │           └─ register(E,thx,thy,w,dt,icq)  for each particle at the observer
 ├─ (MPI_REDUCE of histograms)
 └─ user_output          write Output/*
```

`cascade` propagates particles from a stack. Each particle is moved by a sampled interaction length, or at most to Δz = 0.05. Charged particles are deflected and lose energy along the way. The particle then either:
* interacts, putting its secondaries on the stack;
* drops below `ethr` and is forgotten;
* reaches the sphere of radius `rcmb` around the source, where `register` is called.

`rcmb` is the light-travel distance from the source to the observer.

## Building and running the standalone code

```bash
cd elmag303
rm -f Modules/*.mod          # stale .mod files from another compiler break the build
make single                  # gfortran -> ./a.out
# or: make mpi               # mpif90  -> ./a.out ; run with mpirun -np N ./a.out
./a.out
```

The executable must be started in a directory that contains:
* `input_b`, `input_src`, `input_oth`, `input_pls`
* `Tables/`
* `Output/AngRes/`

Notes:
* **Seed.** The random seed is hard-coded (`iseed = 15321+2*myid` in `init303.f90`). Every run with the same input gives the identical result. Change it there to get independent statistics.
* **MPI.** `nmax` is the number of primaries **per process**. The results are normalised to `nmax * n_proc`.
* **Errors.** Errors and warnings go to stdout and to the file `error`. ELMAG stops after more than 100 warnings.
* **Comparison with the Python interface.** `pyelmag.standalone` writes the input files from a Python configuration, runs `a.out` and reads `Output/`. Try `python examples/example_cascade.py --standalone elmag303/a.out --standalone-n 100`.

See [02_input_files.md](02_input_files.md) for the inputs, [03_physics_and_parameters.md](03_physics_and_parameters.md) for physics and numerics, [04_output.md](04_output.md) for the output, and [05_python_interface.md](05_python_interface.md) for the Python/f2py interface. [06_known_issues.md](06_known_issues.md) lists problems found while reading the code.
