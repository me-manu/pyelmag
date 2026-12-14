!=============================================================================!
!=============================================================================!
module plasma_instability_parameters
  implicit none
  save
  character(len=2) :: instability_model
  double precision :: tigm,nigm0,lum,f_scale
  double precision, parameter :: ccms = 2.998d+10 ! Speed of light cm/s

  ! Tabulated values used in model B (table 2 Batista et. al)
  integer, parameter :: tabsize = 16
  double precision, dimension(tabsize) :: tabx = &
       (/ -0.05, 0.14, 0.35, 0.59, 0.79, 0.96, 1.17, 1.40, 1.57, 1.77, 1.99, &
       2.20, 2.41, 2.60, 2.80, 3.00 /)
  double precision, dimension(tabsize) :: taby = &
       (/ 3.28, 3.46, 3.14, 3.08, 3.05, 3.00, 2.84, 2.56, 2.40, 2.55, 2.36, &
       2.08, 1.73, 1.55, 1.05, 0.75/)
  
end module plasma_instability_parameters
!===========================================================================!
!===========================================================================!
double precision function nbeam(e0,z)
  !--------------------------------------------------------------------------
  ! Beam plasma number density
  ! Input:
  !       e0 - electron/positron energy
  !       z - redshift
  !--------------------------------------------------------------------------
  use plasma_instability_parameters
  implicit none
  double precision e0, z
  double precision, parameter :: zeta=4.5d0
  nbeam = 3.7d-22 * (lum/1.d45) * (e0/1.d12) * &
       ( (1.d0+z)/2.d0 )**(3.d0*zeta-4.d0)         ! Eqn. 13 Batista et al
end function nbeam
!===========================================================================!
!===========================================================================!
double precision function instability_rate(e0,z,D)
  !--------------------------------------------------------------------------
  ! Input:
  !       e0 - electron/positron energy
  !       z - redshift
  !       D - distance to electron
  !--------------------------------------------------------------------------
  use plasma_instability_parameters
  implicit none
  double precision e0,z,nb,tau,tau1,tau2,ncrit,nigm,x,f,D
  double precision nbeam,divdif,Lof

  nigm = nigm0*(1.d0+z)**3
  nb = nbeam(e0,z)

  select case (instability_model)
     
  case ('A')                                              ! Broderick et al.
      ncrit = 1.6d-19 * (e0/1.d12)**(-2) * (nigm/1.d-7)
      tau1 = 5.1d+5*(e0/1.0d12)**(1.0/3.0) * (nb/1.0d-22)**(-1.0/3.0) * &
             (nigm/1.0d-7)**(-1.0/6.0)
      tau2 = 7.1d+7*(e0/1.0d12)**(-1.0) * (nb/1.0d-22)**(-1.0) * &
           (nigm/1.0d-7)**(1.0/2.0)

   case ('B')                                              ! Miniati & Elyiv
      f = DIVDIF(taby, tabx, tabsize, log10(D), 3)
      tau = 3.9d13 * (e0/1.0d12)**(-1.0) * (1.0+z)**(-2.0) * 10.d0**f

   case ('C')                                              ! Schlickeiser et al.
      ncrit = 2.5d-25 * (e0/1.0d12)**(-1) * (nigm/1.0d-7) * (tigm/1.0d4)**2
      f = 1.0 + 5.0/4.0*log(tigm/1.0d4) - 1.0/4.0*log(nigm/1.0d-7)
      if (f<0.d0) f=0.d0
      tau1 = 8.3d6*(e0/1.0d12)**(1.0/3.0) * (nb/1.0d-22)**(-1.0/3.0) * &
            (nigm/1.0d-7)**(-1.0/6.0) * f
      tau2 = 5.2d14*(e0/1.0d12)**(5.0/3.0) * (nb/1.0d-22)**(1.0/3.0) * &
           (nigm/1.0d-7)**(-5.0/6.0) * (tigm/1.0d4)**(-2)

   case ('D')                                              ! Sironi & Giannios
      ncrit = 8.0d-20 * (e0/1.0d12)**(-2) * (nigm/1.0d-7)
      tau1 = 9.6d+5*(e0/1.0d12)**(1.0/3.0) * (nb/1.0d-22)**(-1.0/3.0) * &
          (nigm/1.0d-7)**(-1.0/6.0)
      tau2 = 1.4d+7*(e0/1.0d12)**(-1) * (nb/1.0d-22)**(-1) * &
           (nigm/1.0d-7)**(1.0/2.0)

   case ('E')                                              ! Vafin et al.
      tau = 1.9d11 * (e0/1.0d12)**(4.0/3.0) * (nb/1.0d-22)**(-1.0/3.0) * &
       (nigm/1.0d-7)**(1.0/3.0) * (tigm/1.0d4)**(-1)

   case default
      call error('wrong instability model',0)

   end select

  select case (instability_model)
  case ('C')                                              
     x = log10(nb/ncrit)
     tau = Lof(x)/tau1 + (1.d0-Lof(x))/tau2
     tau = 1.d0/tau
  case ('A','D')                                              
     if (nb > ncrit) then
        tau = tau1
     else
        tau = tau2
     end if
  end select
  
  instability_rate = e0 / (ccms * tau) ! eV/cm
  
end function instability_rate
!===========================================================================!
!===========================================================================!
double precision function Lof(x)
  implicit none
  double precision x
  double precision, parameter :: w=1.d0
  Lof = 1.d0/(1.d0+exp(-x/w))
end function Lof
!===========================================================================!
!===========================================================================!
