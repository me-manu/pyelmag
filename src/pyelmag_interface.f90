!=============================================================================!
!  pyelmag_interface.f90                                                      !
!                                                                             !
!  f2py interface layer for ELMAG 3.03. Replaces user303.f90 and the          !
!  input-file reader of init303.f90.                                          !
!                                                                             !
!  * all user parameters live in module variables (no PARAMETERs), so they   !
!    can be set from python before calling init_simulation()                  !
!  * every particle reaching the observer (E > ethr) can be stored in an     !
!    event list (module event_list) -> unbinned output in python              !
!  * the original histograms (spec, gam_th, spec_t, anobs) are still filled  !
!    if fill_hist / fill_skymap are true                                      !
!                                                                             !
!  Units: energies eV, angles degree, time delays years, lengths cm unless   !
!  stated otherwise.                                                          !
!                                                                             !
!  Lines starting with '!f2py' are directives for f2py (comments for the     !
!  compiler). 'intent(hide), depend(x) :: n=len(x)' removes the array-size   !
!  argument n from the python signature and sets it from len(x), so python   !
!  calls e.g. run_batch(E, w, z, icq, offset) without passing n.             !
!=============================================================================!
module user_variables
   implicit none
   save
   ! --- formerly input_oth / input_src --------------------------------------
   logical :: three_dim = .true.        ! 3D propagation (else 1.5D, Elmag2 like)
   logical :: psf_homo  = .true.        ! sky map PSF: top hat (T) or Gaussian (F)
   integer :: EBL_model = 6             ! 1..6 built-in tables, 7 = user table
   integer :: nmax      = 0             ! only used by run_source
   integer :: en_dist   = 2             ! 1 fixed E, 2 broken PL, 3 w_spec()
   integer :: z_dist    = 1             ! 1 fixed z, 2 (1+z)^m up to z_max
   double precision :: en_max = 1.d14   ! max. energy (eV) -> also top of rate tables!
   double precision :: en_min = 1.d9    ! min. injection energy (eV)
   double precision :: en_br  = 1.d12   ! break energy (eV) (= E for en_dist=1)
   double precision :: gam1   = 2.d0    ! dN/dE ~ E^-gam1 below en_br
   double precision :: gam2   = 2.d0    ! dN/dE ~ E^-gam2 above en_br
   double precision :: m      = 0.d0    ! source evolution (1+z)^m (z_dist=2)
   double precision :: z_max  = 0.1d0   ! source redshift (z_dist=1)
   double precision :: th_jet = 6.d0    ! jet opening angle (deg)
   double precision :: th_jetx = 0.d0   ! jet misalignment wrt line of sight (deg)
   ! --- formerly PARAMETERs in user303.f90 ----------------------------------
   double precision :: ethr       = 1.d8  ! tracking threshold (eV); orig. 1d6
   double precision :: ir_rescale = 1.d0  ! rescaling of the EBL density
   double precision :: a_smp      = 0.9d0 ! weighted sampling: 0 none, 1 max.
   ! --- formerly hard-coded numerics in elmag303.f90 ------------------------
   double precision :: dz_max        = 5.d-2  ! max. redshift step per tracking step
   double precision :: ode_eps       = 1.d-5  ! rel. accuracy of RK integrator (3D)
   double precision :: ode_h1_frac   = 1.d-3  ! first RK step / L_c
   double precision :: ode_hmin_frac = 1.d-8  ! min. RK step / L_c
   double precision :: r_stop        = 0.999d0 ! stop tracking at r_stop*rcmb (orig. 0.999)
   logical :: fix_boundary = .true.     ! no interaction after a step cut at the sphere
   ! --- new --------------------------------------------------------------------
   integer :: jet_profile = 1           ! 1 Gaussian weight (orig.), 0 uniform
   integer :: verbose     = 0
   double precision :: the_s_last = 0.d0 ! set in angle_delay_3d
   double precision :: last_pos(3) = 0.d0, last_vel(3) = 0.d0 ! idem (unit vectors)
   character(len=512) :: tabledir = 'Tables/'
end module user_variables
!=============================================================================!
!=============================================================================!
module user_result
  implicit none
  save
  integer, parameter ::            &  ! for (1+1)-dimensional output
      n_bin = 81,                   &  ! # of energy bins (ethr..en_max, log)
      n_bin2 = 2,                   &  ! inside / outside 95% PSF
      n_bin3 = 7                       ! decades of time delay (years)

  double precision spec(n_bin,0:1)             ! diffuse spectrum g, e
  double precision gam_th(n_bin,n_bin2)        ! g spectrum in/out of PSF
  double precision spec_t(n_bin,n_bin3)        ! g spectrum in PSF per dt decade

  integer :: n_bint=0,n_binx=0,n_biny=0,n_bind=0,shiftx=0   ! sky maps
  double precision, allocatable, dimension(:,:,:) :: anobs
  integer, allocatable, dimension(:) :: n_reg
  double precision, allocatable, dimension(:) :: t_bins

  integer     :: n_kc = 0                ! counting bad particles
  character*5 :: filename = '_py'        ! only used by banner
end module user_result
!=============================================================================!
!=============================================================================!
module event_list
  implicit none
  save
  logical :: store_events   = .true.   ! fill the event list
  logical :: store_leptons  = .false.  ! also store e+- reaching the observer
  logical :: fill_hist      = .true.   ! fill the ELMAG 1D histograms
  logical :: fill_skymap    = .false.  ! fill anobs (slow: loops over all pixels)
  logical :: store_vectors  = .false.  ! store arrival point/direction (3D photons)
  double precision :: ev_emin  = 0.d0  ! store only events with E >= ev_emin (eV)
  double precision :: ev_thmax = 180.d0! store only events with theta <= ev_thmax (deg)
  integer :: ev_max = 20000000         ! hard limit on stored events (~1 GB)
  logical :: ev_overflow = .false.

  integer :: n_ev = 0                  ! number of stored events
  integer :: ev_cap = 0                ! current capacity
  integer :: current_primary = 0       ! id of primary being cascaded

  double precision, allocatable, dimension(:) :: &
       ev_e,     & ! energy at z=0 (eV)
       ev_thx,   & ! observed angle x (deg)  (3D; in 1.5D: total angle)
       ev_thy,   & ! observed angle y (deg)  (3D only)
       ev_dt,    & ! time delay (years)
       ev_w,     & ! weight (incl. primary weight and jet weight)
       ev_thjet    ! angle of emission wrt jet axis (deg, 3D only, -1 else)
  ! arrival point (r) and direction (v) on the sphere, simulation frame,
  ! unit vectors, only if store_vectors (3D photons; NaN otherwise)
  double precision, allocatable, dimension(:) :: &
       ev_rx, ev_ry, ev_rz, ev_vx, ev_vy, ev_vz
  integer, allocatable, dimension(:) :: &
       ev_icq,   & ! 0 photon, +-1 e+-
       ev_prim     ! id of primary (index in the run_batch input + offset)
end module event_list
!=============================================================================!
!=============================================================================!
!                    SETTERS (called from python)                             !
!=============================================================================!
subroutine set_tabledir(path)
  use user_variables, only : tabledir
  implicit none
  character(len=*), intent(in) :: path
  tabledir = path
end subroutine set_tabledir
!=============================================================================!
subroutine set_seed(seed)
!  re-seed the ELMAG random number generator (ran0)
  use internal, only : iseed
  implicit none
  integer, intent(in) :: seed
  iseed = -abs(seed)          ! iseed<=0 forces re-initialisation in ran0
end subroutine set_seed
!=============================================================================!
subroutine set_bfield(model,brms,lc_mpc,spec_index,lmax_over_lc,lmin_over_lc, &
                      nk,helicity)
!  same content and units as file input_b (lines 1-8)
!  model 1 uniform (along x), 2 turbulent, 3 grid (set_bgrid), 4 cells (set_bcell)
  use bfield_parameters
  use constants, only : two_pi
  implicit none
  integer, intent(in) :: model,nk
  double precision, intent(in) :: brms,lc_mpc,spec_index,lmax_over_lc, &
                                  lmin_over_lc,helicity
  double precision :: lmin,lmax
  b_model = model
  B_rms   = brms
  gamma   = spec_index
  n_k     = nk
  h       = helicity
  L_c     = 3.086d24*lc_mpc            ! Mpc -> cm
  lmin    = lmin_over_lc*L_c
  lmax    = lmax_over_lc*L_c
  k_min   = two_pi/lmax
  k_max   = two_pi/lmin
end subroutine set_bfield
!=============================================================================!
subroutine set_bcell(seed,offset)
!  [pyelmag] cell model (b_model=4): seed of the cell directions and offset
!  of the cell grid in units of L_c (each component in [0,1))
  use Bcell
  implicit none
  integer, intent(in) :: seed
  double precision, intent(in) :: offset(3)
  cell_seed = int(seed,8)
  cell_off  = offset
end subroutine set_bcell
!=============================================================================!
subroutine set_bgrid(x,y,z,b,nx_,ny_,nz_)
!  magnetic field on a grid (b_model=3): x(nx),y(ny),z(nz) in cm,
!  b(nx,ny,nz,3) in Gauss. Replaces the file 'Bgrid'.
  use Bgrid
  implicit none
  integer, intent(in) :: nx_,ny_,nz_
  double precision, intent(in) :: x(nx_),y(ny_),z(nz_),b(nx_,ny_,nz_,3)
!f2py integer, intent(hide), depend(x) :: nx_=len(x)
!f2py integer, intent(hide), depend(y) :: ny_=len(y)
!f2py integer, intent(hide), depend(z) :: nz_=len(z)
  if (allocated(Ba)) deallocate(xa,ya,za,Ba)
  nx=nx_; ny=ny_; nz=nz_
  allocate(xa(nx),ya(ny),za(nz),Ba(nx,ny,nz,3))
  xa=x; ya=y; za=z; Ba=b
end subroutine set_bgrid
!=============================================================================!
subroutine set_plasma(model,t_igm,n_igm,lum_iso,scale)
!  same content as file input_pls; model: 0=N(one),1=A,2=B,3=C,4=D,5=E
  use plasma_instability_parameters
  implicit none
  integer, intent(in) :: model
  double precision, intent(in) :: t_igm,n_igm,lum_iso,scale
  character(len=6), parameter :: codes='NABCDE'
  if (model<0.or.model>5) call error('set_plasma: model must be 0..5',0)
  instability_model = codes(model+1:model+1)
  tigm = t_igm; nigm0 = n_igm; lum = lum_iso; f_scale = scale
end subroutine set_plasma
!=============================================================================!
subroutine set_ebl_table(eps,zgrid,dnde,ne,nz)
!  user EBL table (EBL_model is set to 7):
!     eps(ne)       photon energies in eV, strictly DECREASING
!     zgrid(nz)     redshifts, strictly INCREASING, nz >= 3
!     dnde(ne,nz)   COMOVING photon density dn/deps in cm^-3 eV^-1
!  (same convention as Tables/n_Dom.dat; ELMAG multiplies by (1+z)^3)
  use EBL_fit
  use user_variables, only : EBL_model
  implicit none
  integer, intent(in) :: ne,nz
  double precision, intent(in) :: eps(ne),zgrid(nz),dnde(ne,nz)
!f2py integer, intent(hide), depend(eps) :: ne=len(eps)
!f2py integer, intent(hide), depend(zgrid) :: nz=len(zgrid)
  if (nz<3) call error('set_ebl_table: need >= 3 redshifts',0)
  if (allocated(z_ir)) deallocate(z_ir)
  if (allocated(eir)) deallocate(eir)
  if (allocated(anir)) deallocate(anir)
  if (allocated(eir3)) deallocate(eir3)
  n_EBL1 = ne
  n_EBL2 = nz
  allocate(eir(ne),z_ir(nz),anir(ne,nz))
  eir  = eps
  z_ir = zgrid
  anir = max(dnde,1.d-60)        ! log-interpolated -> no zeros allowed
  EBL_model = 7
end subroutine set_ebl_table
!=============================================================================!
subroutine set_skymap(nbx,nby,nbd,shx,tb,nt)
!  same content as lines 5-9(+) of input_oth: sky-map binning and time bins
!  tb(1..nt-1): upper limits of the dt bins (years), tb(nt): upper limit
!  for "non-interacting" photons collected in the last map
  use user_result
  implicit none
  integer, intent(in) :: nbx,nby,nbd,shx,nt
  double precision, intent(in) :: tb(nt)
!f2py integer, intent(hide), depend(tb) :: nt=len(tb)
  n_binx=nbx; n_biny=nby; n_bind=nbd; shiftx=shx; n_bint=nt
  if (allocated(anobs)) deallocate(anobs,n_reg,t_bins)
  allocate(anobs(n_bint,n_binx,n_biny),n_reg(n_bint),t_bins(n_bint))
  t_bins = tb
  anobs = 0.d0
  n_reg = 0
end subroutine set_skymap
!=============================================================================!
!=============================================================================!
!                    INIT / RUN (called from python)                          !
!=============================================================================!
subroutine init_simulation()
!  tabulate rates for the current EBL / ethr / en_max, init B-field phases.
!  Must be called again after changing EBL, ethr, en_max, ir_rescale,
!  th_jetx or the B-field.
  use user_result
  implicit none
  if (.not.allocated(anobs)) call set_skymap(1,1,1,0,(/1.d5,1.d-4/),2)
  call init(0,1)
  call reset_results()
end subroutine init_simulation
!=============================================================================!
subroutine reset_results()
  use user_result
  use event_list
  implicit none
  spec=0.d0; gam_th=0.d0; spec_t=0.d0
  if (allocated(anobs)) anobs=0.d0
  if (allocated(n_reg)) n_reg=0
  n_kc=0
  n_ev=0
  ev_overflow=.false.
end subroutine reset_results
!=============================================================================!
subroutine clear_events()
!  forget stored events (keeps the memory allocated)
  use event_list
  implicit none
  n_ev=0
  ev_overflow=.false.
end subroutine clear_events
!=============================================================================!
subroutine run_batch(e0,w0,z0,n,icq0,prim_offset)
!  cascade n primaries with energies e0 (eV), weights w0, redshifts z0.
!  icq0: 0 photons, +-1 electrons/positrons.
!  Event ids: ev_prim = prim_offset + i  (i=1..n)
  use event_list, only : current_primary
  implicit none
  integer, intent(in) :: n,icq0,prim_offset
  double precision, intent(in) :: e0(n),w0(n),z0(n)
!f2py integer, intent(hide), depend(e0) :: n=len(e0)
  integer :: i,icq
  double precision :: e,w,z
  do i=1,n
     current_primary = prim_offset+i
     icq = icq0
     e = e0(i); w = w0(i); z = z0(i)
     call cascade(icq,e,w,z)
  end do
end subroutine run_batch
!=============================================================================!
subroutine run_source(n,prim_offset,e_prim,w_prim,z_prim)
!  original ELMAG behaviour: primaries drawn by initial_particle()
!  (en_dist, z_dist, ...). Returns the primaries for bookkeeping.
  use event_list, only : current_primary
  implicit none
  integer, intent(in) :: n,prim_offset
  double precision, intent(out) :: e_prim(n),w_prim(n),z_prim(n)
  integer :: i,icq
  double precision :: e,w,z
  do i=1,n
     current_primary = prim_offset+i
     call initial_particle(e,w,z)
     e_prim(i)=e; w_prim(i)=w; z_prim(i)=z
     icq = 0
     call cascade(icq,e,w,z)
  end do
end subroutine run_source
!=============================================================================!
double precision function interaction_rate(e,z,icq)
!  tabulated inverse mean free path (1/cm) for photons (icq=0) or e+- (icq=1)
!  at energy e (eV) and redshift z. Only valid after init_simulation.
  implicit none
  double precision, intent(in) :: e,z
  integer, intent(in) :: icq
  double precision :: rate_bb
  interaction_rate = rate_bb(e,z,icq)
end function interaction_rate
!=============================================================================!
double precision function psf95(e)
!  95% containment radius (deg) of the built-in Fermi/HESS PSF
  implicit none
  double precision, intent(in) :: e
  double precision :: thereg_en
  psf95 = thereg_en(e)
end function psf95
!=============================================================================!
!=============================================================================!
!          INTERNAL ROUTINES called by the ELMAG core                         !
!=============================================================================!
subroutine initial_particle(e0,weight,z)
!  identical to user303.f90
  use user_variables
  implicit none
  double precision e0,weight,z,r,r_max
  double precision psran,w_spec,r_z,z_r

  select case (en_dist)
  case (1)
     e0 = en_br
     weight=(e0/en_br)**(-gam1+1.d0)*log(en_max/en_min)
  case (2)
     e0=en_min*(en_max/en_min)**psran()
     if (e0<en_br) then
        weight=(e0/en_br)**(-gam1+1.d0)*log(en_max/en_min)
     else
        weight=(e0/en_br)**(-gam2+1.d0)*log(en_max/en_min)
     end if
  case (3)
     e0=en_min*(en_max/en_min)**psran()
     weight = w_spec(e0)
  case default
     call error('wrong value of en_dist',0)
  end select

  select case (z_dist)
  case (1)
     z = z_max
  case (2)
     r_max = r_z(z_max)
     r = r_max * psran()
     z = z_r(r)
     weight = weight * (1.d0+z)**m
  case default
     call error('wrong value of z_dist',0)
  end select
end subroutine initial_particle
!=============================================================================!
double precision function w_spec(E)
!  user-defined E*dN/dE for en_dist=3 (as in user303.f90)
   implicit none
   double precision E
   double precision, parameter :: Ecut = 1.d13,alpha=2.2d0
   w_spec = E**(1.d0-alpha) * exp(-E/Ecut)
end function w_spec
!=============================================================================!
subroutine jet_distribution(the_s,w_jet)
   use user_variables, only : th_jet,jet_profile
   implicit none
   double precision the_s,w_jet
   if (jet_profile==1) then
      w_jet=exp(-the_s**2/(2.d0*th_jet**2))   ! Gaussian (original)
   else
      w_jet=1.d0                              ! uniform -> reweight later
   end if
end subroutine jet_distribution
!=============================================================================!
subroutine register(e0,thex,they,weight,dt,icq)
!  called by cascade() for every particle with E>ethr reaching the observer
   use user_variables
   use user_result
   use event_list
   implicit none
   integer icq,i,j,k
   double precision e0,weight,thex,they,dt
   double precision thereg_en,theta,theta95,add

   theta = sqrt( thex**2+they**2 )

   ! ---------------- event list ------------------------------------------
   if (store_events .and. e0>=ev_emin .and. (icq==0 .or. store_leptons)) then
      if (theta<=ev_thmax) call push_event(e0,thex,they,dt,weight,icq)
   end if

   if (.not.fill_hist) return
   ! ---------------- original histograms (user303.f90) -------------------
   add = weight*e0/log(en_max/ethr)*(n_bin-1)
   i=min(n_bin,int(log(e0/ethr)/log(en_max/ethr)*(n_bin-1))+1)
   i=max(i,1)
   spec(i,abs(icq))=spec(i,abs(icq))+add

   if (icq.ne.0) return                                ! forget electrons

   if (three_dim.and.fill_skymap) call psf_spread(e0,thex,they,weight,dt)

   theta95 = thereg_en(e0)
   if (theta<theta95) then
      j=1
   else
      j=2
   end if
   gam_th(i,j)=gam_th(i,j)+add
   if (j.eq.1) then
      if (theta.eq.0.d0.or.dt.eq.0) then
         k=1
      else
         k = int(log10(dt))+1
      end if
      if (k<1) k=1
      if (k>n_bin3) k=n_bin3
      spec_t(i,k)=spec_t(i,k)+add
   end if
end subroutine register
!=============================================================================!
subroutine push_event(e0,thex,they,dt,weight,icq)
   use, intrinsic :: ieee_arithmetic, only : ieee_value,ieee_quiet_nan
   use event_list
   use user_variables, only : three_dim,the_s_last,last_pos,last_vel
   implicit none
   integer icq
   double precision e0,thex,they,dt,weight
   if (n_ev>=ev_max) then
      ev_overflow=.true.
      return
   end if
   if (n_ev>=ev_cap) call grow_events(max(2*ev_cap,100000))
   if (store_vectors) then        ! switched on after the buffer was allocated
      if (.not.allocated(ev_rx)) then
         call alloc_vectors()
      else if (size(ev_rx)<ev_cap) then
         deallocate(ev_rx,ev_ry,ev_rz,ev_vx,ev_vy,ev_vz)
         call alloc_vectors()
      end if
   end if
   n_ev = n_ev+1
   ev_e(n_ev)    = e0
   ev_thx(n_ev)  = thex
   ev_thy(n_ev)  = they
   ev_dt(n_ev)   = dt
   ev_w(n_ev)    = weight
   ev_icq(n_ev)  = icq
   ev_prim(n_ev) = current_primary
   if (three_dim.and.icq==0) then
      ev_thjet(n_ev) = the_s_last
   else
      ev_thjet(n_ev) = -1.d0
   end if
   if (store_vectors) then
      if (three_dim.and.icq==0) then
         ev_rx(n_ev)=last_pos(1); ev_ry(n_ev)=last_pos(2); ev_rz(n_ev)=last_pos(3)
         ev_vx(n_ev)=last_vel(1); ev_vy(n_ev)=last_vel(2); ev_vz(n_ev)=last_vel(3)
      else
         ev_rx(n_ev)=ieee_value(1.d0,ieee_quiet_nan); ev_ry(n_ev)=ev_rx(n_ev)
         ev_rz(n_ev)=ev_rx(n_ev); ev_vx(n_ev)=ev_rx(n_ev)
         ev_vy(n_ev)=ev_rx(n_ev); ev_vz(n_ev)=ev_rx(n_ev)
      end if
   end if
contains
   subroutine alloc_vectors()
     allocate(ev_rx(ev_cap),ev_ry(ev_cap),ev_rz(ev_cap), &
              ev_vx(ev_cap),ev_vy(ev_cap),ev_vz(ev_cap))
   end subroutine alloc_vectors
end subroutine push_event
!=============================================================================!
subroutine grow_events(newcap)
   use event_list
   implicit none
   integer newcap
   call grow_d(ev_e);   call grow_d(ev_thx); call grow_d(ev_thy)
   call grow_d(ev_dt);  call grow_d(ev_w);   call grow_d(ev_thjet)
   call grow_i(ev_icq); call grow_i(ev_prim)
   if (store_vectors) then
      call grow_d(ev_rx); call grow_d(ev_ry); call grow_d(ev_rz)
      call grow_d(ev_vx); call grow_d(ev_vy); call grow_d(ev_vz)
   end if
   ev_cap = newcap
contains
   subroutine grow_d(a)
     double precision, allocatable, intent(inout) :: a(:)
     double precision, allocatable :: tmp(:)
     allocate(tmp(newcap))
     if (allocated(a)) tmp(1:n_ev) = a(1:n_ev)
     call move_alloc(tmp,a)
   end subroutine grow_d
   subroutine grow_i(a)
     integer, allocatable, intent(inout) :: a(:)
     integer, allocatable :: tmp(:)
     allocate(tmp(newcap))
     if (allocated(a)) tmp(1:n_ev) = a(1:n_ev)
     call move_alloc(tmp,a)
   end subroutine grow_i
end subroutine grow_events
!=============================================================================!
subroutine psf_spread(e0,thex,they,weight,dt)
!  identical to user303.f90
   use user_result; use user_variables, only : psf_homo
   implicit none
   integer i,j,k
   double precision e0,thex,they,weight,dt
   double precision rx,ry,r,sig,thereg_en

   if (dt>t_bins(n_bint-1)) return
   if (dt<t_bins(n_bint)) then
      k = n_bint
   else
      k=1
      do
         if (dt<t_bins(k)) exit
         k=k+1
      end do
   end if
   n_reg(k) = n_reg(k) + 1

   sig=thereg_en(e0)
   do i=1,n_binx
      rx=(i-n_binx/2.d0)/dble(n_bind) + shiftx
      do j=1,n_biny
         ry=(j-n_biny/2.d0)/dble(n_bind)
         r=sqrt((rx-thex)**2 + (ry-they)**2)
         if (psf_homo) then
            if (r.lt.sig) anobs(k,i,j) = anobs(k,i,j) + weight*e0/sig**2
         else
            anobs(k,i,j) = anobs(k,i,j) + weight*e0*exp(-2.d0*r**2/sig**2)
         end if
      end do
   end do
end subroutine psf_spread
!=============================================================================!
double precision function thereg_en(en)
!  theta_PSF/degree (95%) from Fermi and HESS (identical to user303.f90)
   implicit none
   double precision en
   if (en.lt.1.d6) then
      thereg_en = 359.d0
      return
   end if
   if (en.le.3e11) then
      thereg_en = 10.d0**7.12d0*en**(-0.766d0)
      if (en>1d9) thereg_en = thereg_en + 0.2d0*exp(-1.d10/en)
   else
      thereg_en = 0.11d0
   endif
end function thereg_en
!=============================================================================!
