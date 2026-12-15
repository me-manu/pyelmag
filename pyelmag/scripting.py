"""
Helpers for command-line scripts (examples/example_cascade.py,
examples/run_simulation.py):

* the common command-line options (source, propagation, B field, accuracy)
  and their translation into an :class:`ElmagConfig`,
* YAML configuration files that override the command line,
* job handling for parallel / batch runs: per-job seeds, file names,
  running one job, writing it atomically, and combining all jobs into one
  table.

Job model (as in simCRpropa): every job ``i`` is an independent process with
seed ``seed + i`` (and, if requested, field seed ``field_seed + i``). It
writes ``<outdir>/<name>_job<i:05d>.fits``. :func:`combine_jobs` checks that
all jobs used the same configuration and concatenates them into
``<outdir>/<name>_combined.fits``.
"""
from __future__ import annotations

import copy
import glob
import json
import logging
import os
import time

import numpy as np

from .config import ElmagConfig, BField, Jet, Accuracy, Output, config_to_dict
from .core import Elmag
from .events import EventList
from .binbybin import run_bin_by_bin
from . import ebl, spectra

log = logging.getLogger(__name__)


# ------------------------------------------------------------ command line
def add_config_argument(parser):
    parser.add_argument(
        "--config", metavar="YAML", default=None,
        help="YAML file with any of the options below (key = option name without "
             "'--'; '-' or '_'; optionally grouped in sections). Values in the file "
             "take precedence over the command line.")


def add_physics_arguments(parser):
    """Source, propagation, magnetic-field and accuracy options."""
    g = parser.add_argument_group("source")
    g.add_argument("--z", type=float, default=0.14, help="source redshift")
    g.add_argument("--e-max", type=float, default=3e13,
                   help="max. injected energy [eV] (also top of the rate tables)")
    g.add_argument("--e-min", type=float, default=1e11, help="min. injected energy [eV]")
    g.add_argument("--index", type=float, default=1.8,
                   help="power-law index of the injected dN/dE (weights; can be "
                        "changed afterwards with EventList.reweight)")
    g.add_argument("--e-cut", type=float, default=1e13, help="exponential cut-off [eV]")
    g.add_argument("--jet-opening", type=float, default=6.0,
                   help="jet half-opening angle th_jet [deg] (axis to edge; "
                        "Gaussian sigma and hard cut)")
    g.add_argument("--misalignment", type=float, default=0.0,
                   help="viewing angle between jet axis and line of sight [deg]")
    g.add_argument("--jet-profile", choices=("gaussian", "uniform"), default="gaussian")

    g = parser.add_argument_group("propagation")
    g.add_argument("--mode", choices=("3d", "1.5d"), default="3d")
    g.add_argument("--ebl", default="ebltable:dominguez",
                   help="built-in ELMAG model (kneiske, kneiske-lowerlimit, "
                        "franceschini, finke, gilmore, dominguez) or "
                        "'ebltable:<model>' for any ebltable model")

    g = parser.add_argument_group("magnetic field")
    g.add_argument("--bfield", choices=("turbulent", "cell", "uniform"), default="turbulent",
                   help="turbulent: sum of Fourier modes; cell: cubes of size L_c with "
                        "random direction (pyelmag addition); uniform: along x. "
                        "1.5D mode always uses cells of size L_c.")
    g.add_argument("--b-rms", type=float, default=1e-15, help="rms field strength [G]")
    g.add_argument("--lc", type=float, default=1.0,
                   help="L_c [Mpc]: cell size (cell, 1.5D) or unit of l-max/l-min (turbulent)")
    g.add_argument("--spectral-index", type=float, default=5 / 3,
                   help="turbulent: per-mode amplitude ~ k^(-index/2)")
    g.add_argument("--l-max", type=float, default=5.0, help="turbulent: L_max / L_c")
    g.add_argument("--l-min", type=float, default=5e-4, help="turbulent: L_min / L_c")
    g.add_argument("--n-modes", type=int, default=200, help="turbulent: number of modes")
    g.add_argument("--helicity", type=float, default=0.0, help="turbulent: helicity")
    g.add_argument("--field-seed", type=int, default=None,
                   help="seed of the field realisation (default: --seed)")

    g = parser.add_argument_group("accuracy / seed")
    g.add_argument("--ethr", type=float, default=1e9, help="tracking threshold [eV]")
    g.add_argument("--a-smp", type=float, default=0.9, help="thinning 0..1")
    g.add_argument("--r-stop", type=float, default=0.999,
                   help="tracking ends at r_stop * light-travel distance (docs/03)")
    g.add_argument("--seed", type=int, default=42, help="cascade seed")
    return parser


def parse_args_with_yaml(parser, argv=None):
    """parse_args, then let a --config YAML file override the values"""
    args = parser.parse_args(argv)
    # scripts without a --config option have no attribute 'config' at all
    if getattr(args, "config", None):
        apply_yaml(parser, args, args.config)
    return args


def apply_yaml(parser, args, path):
    """Override args with the values in a YAML file.

    Keys are the long option names ('b-rms' or 'b_rms'). They may be given
    flat or grouped in sections of any name (e.g. 'magnetic_field:'); the
    section names are ignored. Values are converted with the option's type,
    so '1e-15' works although YAML reads it as a string.
    """
    import yaml                                  # conda install pyyaml
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}          # empty file -> None -> {}
    if not isinstance(data, dict):
        parser.error(f"{path}: top level must be a mapping")

    # every option known to argparse, keyed by its attribute name in args
    # ('--b-rms' -> 'b_rms'); parser._actions is argparse's (private but
    # stable) list of all defined options
    actions = {a.dest: a for a in parser._actions if a.dest not in ("help", "config")}

    def flatten(d, where):
        """yield (attribute name, value, key path for messages) for every
        option in the YAML tree; dicts that are not options are sections"""
        for k, v in d.items():
            dest = str(k).replace("-", "_")
            if isinstance(v, dict) and dest not in actions:
                yield from flatten(v, f"{where}{k}.")      # a section
            else:
                yield dest, v, f"{where}{k}"

    for dest, value, name in flatten(data, ""):
        if dest not in actions:
            parser.error(f"{path}: unknown option '{name}' "     # exits with usage message
                         f"(known: {', '.join(sorted(actions))})")
        a = actions[dest]
        if value is not None and a.nargs == 0:     # store_true flags take no argument
            if not isinstance(value, bool):
                parser.error(f"{path}: '{name}' must be true or false")
        elif value is not None and a.type is not None:
            try:
                # convert with the option's own type, e.g. float('1e-15'):
                # PyYAML (YAML 1.1) reads 1e-15 without a '.' as a string
                value = a.type(value)
            except (TypeError, ValueError):
                parser.error(f"{path}: cannot convert '{name}: {value}' with {a.type.__name__}")
        if a.choices is not None and value not in a.choices:
            parser.error(f"{path}: '{name}' must be one of {list(a.choices)}")
        setattr(args, dest, value)
    log.info("options from %s override the command line", path)


def make_config(a, **output_kw) -> ElmagConfig:
    """ElmagConfig from the options of add_physics_arguments.

    output_kw are passed to Output (e.g. store_vectors, ev_emin, ev_thmax).
    """
    if a.ebl.startswith("ebltable:"):
        try:
            # 'ebltable:saldana-lopez' -> tabulate that model as EBL table (model 7)
            ebl_model = ebl.from_ebltable(a.ebl.split(":", 1)[1])
        except ImportError:
            log.warning("ebltable not installed -> built-in Dominguez table")
            ebl_model = "dominguez"
    else:
        ebl_model = a.ebl
    # by default store every photon that ELMAG tracks (E > ethr)
    output_kw.setdefault("ev_emin", a.ethr)
    return ElmagConfig(
        z_source=a.z,
        e_max=a.e_max,
        ebl=ebl_model,
        three_dim=(a.mode == "3d"),
        bfield=BField(model=a.bfield, b_rms=a.b_rms, l_c=a.lc,
                      spectral_index=a.spectral_index, l_max_over_lc=a.l_max,
                      l_min_over_lc=a.l_min, n_modes=a.n_modes, helicity=a.helicity),
        jet=Jet(opening=a.jet_opening, misalignment=a.misalignment, profile=a.jet_profile),
        accuracy=Accuracy(ethr=a.ethr, a_smp=a.a_smp, r_stop=a.r_stop),
        output=Output(**output_kw),
        seed=a.seed,
        field_seed=a.field_seed,
    )


def injection_spectrum(a):
    """dN/dE used for the primary weights (power law with exponential cut-off)"""
    return spectra.power_law_cutoff(a.index, e_cut=a.e_cut)


# -------------------------------------------------------------------- jobs
def job_seeds(seed: int, field_seed, job: int, vary_field: bool = False):
    """(cascade seed, field seed) of job i.

    The cascade seed is seed + i. The field seed is field_seed (default: seed)
    for every job -- i.e. the same B-field realisation in all jobs -- or
    field_seed + i if vary_field is True.
    """
    fseed = seed if field_seed is None else field_seed
    return seed + job, (fseed + job if vary_field else fseed)


def job_filename(outdir: str, name: str, job: int) -> str:
    return os.path.join(outdir, f"{name}_job{job:05d}.fits")


def combined_filename(outdir: str, name: str) -> str:
    return os.path.join(outdir, f"{name}_combined.fits")


def run_job(cfg: ElmagConfig, sim_mode: str, job: int, *, spectrum=None, n=None,
            e_min=None, e_max=None, bin_edges=None, n_per_bin=None,
            sampling="log-uniform", chunk=5000) -> EventList:
    """Run one job and return its EventList with the run information in ``meta['run']``.

    * ``sim_mode='spectrum'``: n primaries log-uniform in [e_min, e_max],
      weighted to dN/dE = spectrum(E).
    * ``sim_mode='bin-by-bin'``: n_per_bin primaries in each injection bin
      (bin_edges); the primaries table gets a column ``ibin``.
      ``BinByBinResult.from_eventlist(ev)`` splits it into bins again.

    The primary energies are drawn with numpy's generator seeded by
    ``cfg.seed``.
    """
    t0 = time.time()
    sim = Elmag(cfg).setup()              # pushes cfg into Fortran, tabulates the rates
    # numpy generator for the primary energies; the cascade itself uses
    # ELMAG's own Fortran RNG, seeded by setup() with the same cfg.seed
    rng = np.random.default_rng(cfg.seed)
    run = dict(sim_mode=sim_mode, job=job, seed=cfg.seed, field_seed=cfg.field_seed)
    if sim_mode == "spectrum":
        e_max = cfg.e_max if e_max is None else e_max
        # E log-uniform with density p(E); weight f(E)/p(E) makes the sample
        # represent dN/dE = f(E). p0 is stored so that EventList.reweight can
        # switch to another spectrum later
        # (run_spectrum also records the spectrum in meta['injection'])
        ev = sim.run_spectrum(spectrum, n=n, e_min=e_min, e_max=e_max, rng=rng,
                              chunk=chunk)
        run.update(n=n, e_min=e_min, e_max=e_max)
    elif sim_mode == "bin-by-bin":
        bin_edges = np.asarray(bin_edges, float)
        res = run_bin_by_bin(sim, bin_edges, n_per_bin, sampling=sampling, rng=rng)
        # tag every primary with its injection bin, then store all bins in one
        # table; BinByBinResult.from_eventlist undoes this
        for j, evj in enumerate(res.events):
            evj.primaries = dict(evj.primaries, ibin=np.full(evj.n_primaries, j))
        ev = EventList.concatenate(res.events)   # shifts the 'prim' indices per bin
        ev.meta = dict(res.events[0].meta)
        # n_per_bin may be a scalar or one number per bin -> always store a list
        run.update(bin_edges=bin_edges.tolist(), sampling=sampling,
                   n_per_bin=np.broadcast_to(n_per_bin, (len(bin_edges) - 1,)).tolist())
    else:
        raise ValueError(f"unknown sim_mode {sim_mode!r}")
    run["runtime_s"] = round(time.time() - t0, 2)
    ev.meta["run"] = run                  # -> RUNINFO / 'HIERARCH RUN ...' header cards
    ev.meta.setdefault("config", config_to_dict(cfg))   # -> CONFIG header card
    log.info("job %d: %d primaries -> %d events in %.1f s", job, ev.n_primaries,
             len(ev), run["runtime_s"])
    return ev


def write_atomic(ev: EventList, path: str):
    """write_fits to a temporary file and rename it, so that a crashed job
    never leaves a truncated file that combine_jobs would pick up"""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".part"                  # not matched by the '*_job*.fits' glob
    ev.write_fits(tmp, overwrite=True)
    os.replace(tmp, path)                 # atomic rename on the same file system


#: keys that may differ between the jobs of one simulation
_JOB_KEYS = {"seed", "field_seed", "job", "runtime_s"}


def _strip(d):
    """copy of a config / run dict without the per-job keys"""
    return {k: v for k, v in d.items() if k not in _JOB_KEYS}


def combine_jobs(files, outfile=None, overwrite=False) -> EventList:
    """Concatenate the job files of one simulation into one EventList.

    files : list of paths or a glob pattern
    Checks that all jobs have the same configuration and run options (apart
    from seeds); the PRIMARIES table gets a column 'job'. The normalisation
    is kept (n_primaries = sum over jobs). If outfile is given, the result
    is written there.
    """
    if isinstance(files, str):
        files = glob.glob(files)          # pattern -> list of paths
    # never combine an earlier combined file with its own jobs
    files = sorted(f for f in files if not f.endswith("_combined.fits"))
    if not files:
        raise FileNotFoundError("no job files to combine")
    if outfile and os.path.exists(outfile) and not overwrite:
        raise FileExistsError(f"{outfile} exists (use overwrite=True / --overwrite)")

    parts, ref, jobs, seeds, fseeds = [], None, [], [], []
    for f in files:
        ev = EventList.read_fits(f)
        cfg, run = ev.meta.get("config", {}), ev.meta.get("run", {})
        # canonical string of everything that must agree between jobs
        # (sort_keys -> independent of the dict order in the file)
        key = (json.dumps(_strip(cfg), sort_keys=True), json.dumps(_strip(run), sort_keys=True))
        if ref is None:
            ref, ref_file = key, f        # the first file is the reference
        elif key != ref:
            # list the differing parameters for the error message
            diff = _diff(json.loads(ref[0]), _strip(cfg)) + _diff(json.loads(ref[1]), _strip(run))
            raise ValueError(f"{f} was run with a different configuration than "
                             f"{ref_file}: {', '.join(diff)}")
        job = run.get("job", len(jobs))
        jobs.append(job); seeds.append(run.get("seed")); fseeds.append(run.get("field_seed"))
        ev.primaries = dict(ev.primaries, job=np.full(ev.n_primaries, job))
        parts.append(ev)
        log.info("%s: %d primaries, %d events", os.path.basename(f), ev.n_primaries, len(ev))
    if len(set(jobs)) != len(jobs):
        raise ValueError(f"duplicate job numbers {jobs}")

    # concatenate shifts each job's 'prim' indices by the number of primaries
    # before it, so events keep pointing to their own primary
    out = EventList.concatenate(parts)
    meta = copy.deepcopy(parts[0].meta)   # config of job 0 (identical apart from seeds)
    meta["run"] = dict(_strip(meta.get("run", {})), jobs=jobs, seeds=seeds,
                       field_seeds=fseeds, n_jobs=len(jobs))
    meta["bad_particles"] = int(sum(p.meta.get("bad_particles", 0) for p in parts))
    out.meta = meta
    if outfile:
        write_atomic(out, outfile)
        log.info("combined %d jobs (%d primaries, %d events) -> %s", len(jobs),
                 out.n_primaries, len(out), outfile)
    return out


def _diff(a, b, prefix=""):
    """'key.subkey: a != b' strings for all differences of two nested dicts"""
    out = []
    for k in sorted(set(a) | set(b)):
        va, vb = a.get(k), b.get(k)
        if isinstance(va, dict) and isinstance(vb, dict):
            out += _diff(va, vb, f"{prefix}{k}.")
        elif va != vb:
            out.append(f"{prefix}{k}: {va!r} != {vb!r}")
    return out
