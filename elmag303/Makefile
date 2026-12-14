###############################################################################
# makefile for ELMAG 3.03
#
mpi: modules303.f90 user303.f90 bturb303.f90 plasma303.f90 main_mpi301.f90 init303.f90 elmag303.f90 aux303.f90 
	mpif90 -JModules -O -w modules303.f90 user303.f90 bturb303.f90 plasma303.f90 main_mpi301.f90 init303.f90 elmag303.f90 aux303.f90
#
single: modules303.f90 bturb303.f90 user303.f90 plasma303.f90 main_sp301.f90 init303.f90 elmag303.f90 aux303.f90 
	gfortran -JModules -O modules303.f90 bturb303.f90 user303.f90 plasma303.f90 main_sp301.f90 init303.f90 elmag303.f90 aux303.f90
#
#
##################################
