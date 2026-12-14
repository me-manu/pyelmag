project('pyelmag', 'c', 'fortran',
  version : '0.2.0',
  meson_version : '>= 1.1.0',
  default_options : ['warning_level=0', 'optimization=2'],
)

py = import('python').find_installation(pure : false)
py_dep = py.dependency()

incdir_numpy = run_command(py,
  ['-c', 'import numpy; print(numpy.get_include())'], check : true).stdout().strip()
incdir_f2py = run_command(py,
  ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'], check : true).stdout().strip()
inc_np = include_directories(incdir_numpy, incdir_f2py)
# f2py runtime support (PyFortran_Type etc.), compiled into the extension
fortranobject_c = incdir_f2py / 'fortranobject.c'

# routines exposed to python (everything else stays internal)
f2py_only = ['set_tabledir', 'set_seed', 'set_bfield', 'set_bcell', 'set_bgrid',
             'set_plasma', 'set_ebl_table', 'set_skymap', 'init_simulation',
             'reset_results', 'clear_events', 'run_batch', 'run_source',
             'interaction_rate', 'psf95']

# 1) signature file: only the interface file is scanned
elmagcore_pyf = custom_target('_elmagcore.pyf',
  input : 'src/pyelmag_interface.f90',
  output : '_elmagcore.pyf',
  command : [py, '-m', 'numpy.f2py', '-h', '@OUTPUT@', '-m', '_elmagcore',
             '@INPUT@', 'only:'] + f2py_only + [':', '--overwrite-signature',
             '--quiet'],
)

# 2) C wrapper + Fortran wrappers from the signature file
elmagcore_wrap = custom_target('_elmagcore_wrappers',
  input : elmagcore_pyf,
  output : ['_elmagcoremodule.c', '_elmagcore-f2pywrappers.f',
            '_elmagcore-f2pywrappers2.f90'],
  command : [py, '-m', 'numpy.f2py', '@INPUT@', '--build-dir', '@OUTDIR@',
             '--quiet'],
)

fortran_sources = files(
  'src/modules_f2py.f90',
  'src/plasma_f2py.f90',
  'src/bturb_f2py.f90',
  'src/pyelmag_interface.f90',
  'src/init_f2py.f90',
  'src/elmag_f2py.f90',
  'src/aux_f2py.f90',
)

fc = meson.get_compiler('fortran')
fortran_args = fc.get_supported_arguments('-w')

py.extension_module('_elmagcore',
  [fortran_sources, elmagcore_wrap, fortranobject_c],
  include_directories : inc_np,
  fortran_args : fortran_args,
  c_args : ['-DNPY_NO_DEPRECATED_API=NPY_1_9_API_VERSION'],
  link_language : 'fortran',
  dependencies : py_dep,
  install : true,
  subdir : 'pyelmag',
)

install_subdir('pyelmag', install_dir : py.get_install_dir())
