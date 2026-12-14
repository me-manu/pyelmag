#!/usr/bin/env python
"""
Run an ELMAG cascade simulation and save the unbinned event list.

Only the simulation is done here; binning, re-weighting, PSF, light curves,
... are post-processing steps on the saved files (pyelmag.EventList).

Two simulation modes (--sim-mode):
  spectrum    n primaries, log-uniform in [e-min, e-max], weighted to a
              power law with cut-off (re-weight later with EventList.reweight)
  bin-by-bin  n-per-bin primaries in each of n-bins log-spaced injection bins
              (fold later with BinByBinResult.from_eventlist(ev))

Parallel / batch runs: start the same configuration with different job
numbers -i 0, 1, 2, ... Job i uses the cascade seed seed+i (and the field
seed field-seed+i with --vary-field-seed; otherwise all jobs share one
B-field realisation) and writes <outdir>/<name>_job<i:05d>.fits. Then
combine all jobs into <outdir>/<name>_combined.fits with --combine.

Examples (from the repository root):

  python examples/run_simulation.py --config examples/run_config.yaml -i 0
  for i in 0 1 2 3; do python examples/run_simulation.py --config examples/run_config.yaml -i $i & done; wait
  seq 0 15 | xargs -P 8 -I{} python examples/run_simulation.py --config examples/run_config.yaml -i {}
  python examples/run_simulation.py --config examples/run_config.yaml --combine

On a batch farm, pass the array index as -i (e.g. -i $SLURM_ARRAY_TASK_ID).
Existing job files are skipped unless --overwrite, so a failed array can
simply be resubmitted.
"""
import argparse
import logging
import os
import sys
import time

import numpy as np

from pyelmag import scripting


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    scripting.add_config_argument(p)

    g = p.add_argument_group("job / files")
    g.add_argument("-i", "--job", type=int, default=0,
                   help="job number: cascade seed = seed + i, file name <name>_job<i>.fits")
    g.add_argument("--outdir", default="elmag_output", help="output folder")
    g.add_argument("--name", default="elmag", help="file name prefix")
    g.add_argument("--vary-field-seed", action="store_true",
                   help="also change the B-field realisation per job (field seed + i)")
    g.add_argument("--overwrite", action="store_true",
                   help="re-run a job whose file exists / overwrite the combined file")
    g.add_argument("--combine", action="store_true",
                   help="do not simulate: combine all <name>_job*.fits in outdir into "
                        "<name>_combined.fits")

    g = p.add_argument_group("simulation")
    g.add_argument("--sim-mode", choices=("spectrum", "bin-by-bin"), default="spectrum")
    g.add_argument("--n", type=int, default=5000, help="spectrum: primaries per job")
    g.add_argument("--n-bins", type=int, default=10,
                   help="bin-by-bin: log-spaced injection bins between e-min and e-max")
    g.add_argument("--n-per-bin", type=int, default=500, help="bin-by-bin: primaries per bin and job")
    g.add_argument("--sampling", choices=("log-uniform", "center"), default="log-uniform",
                   help="bin-by-bin: energies log-uniform in each bin (exact folding) or "
                        "all at the bin centre (mono-energetic)")
    g.add_argument("--chunk", type=int, default=5000,
                   help="spectrum: primaries per Fortran call (memory of the event buffer)")

    scripting.add_physics_arguments(p)

    g = p.add_argument_group("what is stored")
    g.add_argument("--vectors", action="store_true",
                   help="store arrival point/direction (3D) for EventList.transport")
    g.add_argument("--ev-emin", type=float, default=None,
                   help="store only photons above this energy [eV] (default: ethr)")
    g.add_argument("--ev-thmax", type=float, default=180.0,
                   help="store only photons within this angle [deg] (memory)")
    g.add_argument("--leptons", action="store_true", help="also store e+- at the observer")
    return scripting.parse_args_with_yaml(p, argv)


def main(argv=None):
    a = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    log = logging.getLogger("run_simulation")

    if a.combine:
        try:
            # glob pattern of all job files of this simulation
            scripting.combine_jobs(os.path.join(a.outdir, f"{a.name}_job*.fits"),
                                   scripting.combined_filename(a.outdir, a.name),
                                   overwrite=a.overwrite)
        except (FileNotFoundError, FileExistsError, ValueError) as err:
            log.error("%s", err)
            sys.exit(1)                  # non-zero exit status for batch systems
        return

    path = scripting.job_filename(a.outdir, a.name, a.job)
    if os.path.exists(path) and not a.overwrite:    # finished earlier: allows resubmitting
        log.info("%s exists, skipping job %d (use --overwrite to re-run)", path, a.job)
        return

    # per-job seeds: cascade seed + i; field seed fixed (or + i with --vary-field-seed)
    a.seed, a.field_seed = scripting.job_seeds(a.seed, a.field_seed, a.job, a.vary_field_seed)
    cfg = scripting.make_config(
        a, store_vectors=a.vectors, store_leptons=a.leptons, ev_thmax=a.ev_thmax,
        ev_emin=a.ethr if a.ev_emin is None else a.ev_emin)
    log.info("job %d: seed %d, field seed %d, %s, -> %s", a.job, a.seed, a.field_seed,
             a.sim_mode, path)

    if a.sim_mode == "spectrum":
        ev = scripting.run_job(cfg, "spectrum", a.job, spectrum=scripting.injection_spectrum(a),
                               n=a.n, e_min=a.e_min, e_max=a.e_max, chunk=a.chunk)
        # record the weighting spectrum -> header (needed to interpret the weights)
        ev.meta["run"].update(index=a.index, e_cut=a.e_cut)
    else:
        edges = np.geomspace(a.e_min, a.e_max, a.n_bins + 1)   # n_bins log-spaced bins
        ev = scripting.run_job(cfg, "bin-by-bin", a.job, bin_edges=edges,
                               n_per_bin=a.n_per_bin, sampling=a.sampling)
    scripting.write_atomic(ev, path)    # temporary file + rename: no partial files
    log.info("wrote %s (%d primaries, %d events)", path, ev.n_primaries, len(ev))


if __name__ == "__main__":
    t0 = time.time()
    main()
    logging.getLogger("run_simulation").info("total %.1f s", time.time() - t0)
