#!/usr/bin/env python
"""
Example: cascade emission of a blazar with pyelmag.

  1. configure source (z, spectrum, jet), EBL (built-in or ebltable),
     B field (uniform / turbulent / cell) and accuracy
  2. run with a power-law spectrum and get the unbinned event list
  3. bin it (spectrum within an angular / time cut, E-theta histogram)
  4. re-weight to another spectrum without re-running
  5. exact (all-angle) observer rotation, post-hoc jet misalignment (3D)
  6. save the event list as FITS (astropy) and read it back
  7. bin-by-bin run and folding with an arbitrary spectrum
  8. optional: one-to-one comparison with the compiled standalone ELMAG

Run from the repository root, e.g.

  python examples/example_cascade.py --quick
  python examples/example_cascade.py --bfield cell --b-rms 1e-15 --lc 1 --fits ev.fits
  python examples/example_cascade.py --mode 1.5d --ebl ebltable:saldana-lopez
  python examples/example_cascade.py --config examples/example_config.yaml
  python examples/example_cascade.py --quick --skip-bbb \\
         --standalone elmag303/a.out --standalone-n 100 --mode 1.5d

See --help for all options.
"""
import argparse
import logging
import os
import sys
import time

import numpy as np

from pyelmag import (Elmag, ElmagConfig, Jet, Output, EventList, Bins,
                     spectra, run_bin_by_bin, standalone, scripting)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    scripting.add_config_argument(p)          # --config examples/example_config.yaml
    scripting.add_physics_arguments(p)        # source, propagation, B field, accuracy

    g = p.add_argument_group("run")
    g.add_argument("--n", type=int, default=5000, help="number of primaries")
    g.add_argument("--quick", action="store_true", help="few primaries (smoke test)")

    g = p.add_argument_group("output")
    g.add_argument("--fits", default="example_events.fits",
                   help="write the event list to this FITS file ('' to skip)")
    g.add_argument("--vectors", action="store_true",
                   help="store arrival point/direction (3D) and demonstrate the exact "
                        "observer rotation EventList.transport")
    g.add_argument("--skip-bbb", action="store_true", help="skip the bin-by-bin part")
    g.add_argument("--bbb-dir", default="bbb_example")

    g = p.add_argument_group("comparison with the compiled ELMAG")
    g.add_argument("--standalone", metavar="EXE", default=None,
                   help="path to the compiled standalone ELMAG (elmag303: 'make single' "
                        "-> a.out). Runs both codes with identical settings and seed.")
    g.add_argument("--standalone-n", type=int, default=100,
                   help="primaries for the comparison (standalone ethr is 1 MeV: slow)")
    g.add_argument("--standalone-dir", default="elmag_standalone_run")
    g.add_argument("--gam", type=float, default=2.0,
                   help="comparison: index of the broken power law (gam1 = gam2)")
    g.add_argument("--e-break", type=float, default=1e12, help="comparison: break energy [eV]")
    return scripting.parse_args_with_yaml(p, argv)


def compare_standalone(a, cfg):
    """Run the compiled ELMAG and pyelmag with identical settings."""
    print("\n=== comparison with the standalone ELMAG ===")
    # shallow copy: the sub-configs replaced below are new objects, so cfg
    # itself is not changed
    c = ElmagConfig(**{**cfg.__dict__})
    c.accuracy = standalone.STANDALONE_ACCURACY                # hard-coded there
    c.seed, c.field_seed = standalone.STANDALONE_SEED, None    # same random stream
    # the standalone code always fills histograms and (3D) sky maps
    c.output = Output(fill_hist=True, fill_skymap=c.three_dim, store_events=True)
    # default profile 'gaussian', the only one the standalone code knows
    c.jet = Jet(opening=cfg.jet.opening, misalignment=cfg.jet.misalignment)
    if not isinstance(c.ebl, str):           # an EBLTable from ebltable
        print("  EBL from ebltable is not available in the standalone code -> "
              "both runs use the built-in Dominguez table")
        c.ebl = "dominguez"
    issues = standalone.check_compatible(c)
    # the cell field does not exist in the standalone code: nothing to compare;
    # the other issues only spoil bit-for-bit agreement -> print and continue
    if any("cell" in i for i in issues):
        print("  skipped:", *issues, sep="\n   ")
        return
    for i in issues:
        print("  note:", i)
    src = standalone.Source(gam1=a.gam, gam2=a.gam, e_min=a.e_min, e_break=a.e_break)
    n = a.standalone_n

    ref = standalone.run_standalone(a.standalone, c, n, src, rundir=a.standalone_dir)
    print(f"  standalone: {n} primaries in {ref['runtime_s']:.1f}s "
          f"(inputs/outputs in {a.standalone_dir}/)")

    t = time.time()
    sim = Elmag(c).setup()
    # ELMAG's own sampler -> the same random sequence as the standalone run
    sim.run_source(n, src.gam1, src.gam2, src.e_min, src.e_break)
    h = sim.histograms()
    print(f"  pyelmag   : {n} primaries in {time.time() - t:.1f}s")

    print(f"  {'E [eV]':>10s} {'standalone':>12s} {'pyelmag':>12s} {'ratio':>9s}"
          "   (E^2 dN/dE per primary, photons)")
    for i in range(0, len(h["E"]), 8):      # every 8th of the 80 energy bins
        r, p_ = ref["spec_gamma"][i], h["spec_gamma"][i]
        print(f"  {h['E'][i]:10.3e} {r:12.4e} {p_:12.4e} "
              f"{(p_ / r if r > 0 else np.nan):9.6f}")
    for key in ("spec_gamma", "spec_lepton", "gamma_in_psf", "gamma_out_psf"):
        r, p_ = ref[key].sum(), h[key].sum()
        print(f"  total {key:14s} ratio pyelmag/standalone = "
              f"{(p_ / r if r > 0 else np.nan):.8f}")
    if c.three_dim and "maps" in ref:
        m = sim.skymaps()["maps"]
        for k in range(min(len(m), len(ref["maps"]))):
            r = ref["maps"][k].sum()
            print(f"  sky map {k + 1}: sum ratio = {(m[k].sum() / r if r > 0 else np.nan):.8f}")


def main(argv=None):
    a = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    n = 300 if a.quick else a.n

    # ------------------------------------------------------------ 1. config
    cfg = scripting.make_config(a, ev_thmax=10.0,            # keep theta < 10 deg
                                store_vectors=a.vectors)
    sim = Elmag(cfg).setup()                 # tabulates the rates (~0.05 s)
    print("gamma mean free path at 1, 10 TeV [Mpc]:", sim.interaction_length([1e12, 1e13]))

    # --------------------------------------------------- 2. spectrum run
    t = time.time()
    spec = scripting.injection_spectrum(a)    # power law with cut-off
    # n primaries log-uniform in E, weighted to spec; rng=1: reproducible energies
    ev = sim.run_spectrum(spec, n=n, e_min=a.e_min, e_max=a.e_max, rng=1)
    print(f"{n} primaries -> {len(ev)} events in {time.time() - t:.1f}s "
          f"({ev.meta['bad_particles']} bad particles)")

    # --------------------------------------------------------- 3. binning
    e_bins = Bins.log(a.ethr, a.e_max, 18)                      # 18 log energy bins
    eb, dnde, err = ev.spectrum(e_bins)                         # all photons
    _, dnde_psf, _ = ev.spectrum(e_bins, theta_max=0.2)         # within 0.2 deg
    _, dnde_10y, _ = ev.spectrum(e_bins, dt_max=10.0)           # delay < 10 yr
    print("E^2 dN/dE per primary [eV]:")
    for e, x, y, z in zip(eb.centers, dnde, dnde_psf, dnde_10y):
        print(f"  E={e:9.3e} eV  all={e*e*x:9.3e}  th<0.2deg={e*e*y:9.3e}  dt<10yr={e*e*z:9.3e}")
    h, (hb_e, hb_th) = ev.histogram(e_bins, theta_edges=Bins.log(1e-4, 10.0, 25))
    print("E-theta histogram shape:", h.shape, "| theta bins:", hb_th)

    # --------------------------------------------- 4. re-weight (no re-run)
    ev_soft = ev.reweight(spectra.power_law(2.5))
    print("re-weighted to E^-2.5: total weight ratio", ev_soft.w.sum() / ev.w.sum())

    # ------------------------------------ 5. exact geometry (3D, --vectors)
    if a.vectors and cfg.three_dim:
        ex = ev.transport()                       # same jet, exact rotation
        ph = ev.cut()
        print("exact vs. ELMAG small-angle rotation: max |d theta| = "
              f"{np.max(np.abs(ex.theta - ph.theta)):.2e} deg")
        ev_mis = ev.transport(misalignment=cfg.jet.misalignment + 3.0)
        print(f"post-hoc misalignment +3 deg: total photon weight ratio "
              f"{ev_mis.w.sum() / ph.w.sum():.3f} (simulate with --jet-profile uniform "
              "and a large --jet-opening for unrestricted post-hoc jets)")

    # ------------------------------------------------------ 6. FITS output
    if a.fits:
        ev.write_fits(a.fits, overwrite=True)
        back = EventList.read_fits(a.fits)
        print(f"wrote {a.fits} (EVENTS: {len(back)} rows, PRIMARIES: "
              f"{back.n_primaries} rows); B model in header: "
              f"{back.meta['config']['bfield']['model']}")
        tab_events, tab_primaries = ev.to_astropy()   # same as astropy Tables
        print("astropy columns:", ", ".join(f"{c}[{tab_events[c].unit or '-'}]"
                                            for c in tab_events.colnames))

    # ------------------------------------------------------- 7. bin-by-bin
    if not a.skip_bbb:
        inj_edges = np.logspace(np.log10(a.e_min), np.log10(a.e_max), 6)
        bbb = run_bin_by_bin(sim, inj_edges, n_per_bin=50 if a.quick else 1000, rng=2)
        R = bbb.response(e_bins, theta_max=0.2)     # (n_inj_bins, n_obs_bins)
        print("response matrix shape:", R.shape)
        ob, dnde_obs = bbb.observed_spectrum(spectra.log_parabola(2.0, 0.1), e_bins,
                                             theta_max=0.2)
        bbb.save(a.bbb_dir)
        print(f"bin-by-bin results saved in ./{a.bbb_dir}")

    # ----------------------------------------- 8. standalone comparison
    if a.standalone:
        compare_standalone(a, cfg)


if __name__ == "__main__":
    main()
