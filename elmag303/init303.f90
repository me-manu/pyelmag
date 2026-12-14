!=============================================================================!
!=============================================================================!
!                 inititialization of general purpose tools                   !
!=============================================================================!
!=============================================================================!
subroutine init(myid,n_proc)
!-----------------------------------------------------------------------------
! calls: banner,init_EBL,tabulate_rates,init_arrays
!-----------------------------------------------------------------------------
  use constants, only : degree_rad
  use internal, only  : iseed,vx0,vz0
  use user_variables, only : th_jetx
  use user_result, only : filename
  use bfield_parameters, only : b_model
  use cosmology
  implicit none
  integer myid,n_proc

  if (myid==0) then
     call banner(n_proc,0)
     write(*,*) '!!!!!  init starts  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
  end if

  call read_input_files(myid)
   
  iseed = 15321+2*myid      ! initialisation for randon number (NumRec)

  t_0 = 2.d0/(3.d0*sqrt(Omega_v)*H_0) * log((1.d0+sqrt(Omega_v))/sqrt(Omega_m))
  if (myid==0) then
     open(99,file='error')
      !     write(*,*) 'cosmological parameters:'
      !     write(*,*) 'Omega_m = ',Omega_m
      !     write(*,*) 'Omega_v = ',Omega_v
      !     write(*,*) 'age of the Universe/sec ',t_0
      !     write(*,*)
  end if

  vx0 = sin(th_jetx*degree_rad)
  vz0 = cos(th_jetx*degree_rad)

  call init_EBL(myid)           ! initialize EBL
  call tabulate_rates           ! tabulate integrated EBL density,
                                ! m.f.p. of particles, ICS energy loss (E<Ethr)
  if (myid==0) write(*,*) '!  elmag. rates tabulated '
  call init_arrays(myid)        !initialize redshift tables

  if (b_model==2) call init_turb                   ! initialize phases

  if (myid==0) then
     write(*,*) '!  init done '
     write(*,*) '!  files will be saved *',filename
     write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
     write(*,*) 
  end if

end subroutine init
!=============================================================================!
!              read input variables from files                                !
!=============================================================================!
!=============================================================================!
subroutine read_input_files(myid)
  use bfield_parameters; use user_variables; use user_result; use bgrid
  use plasma_instability_parameters
  use constants, only : two_pi 
  implicit none
  integer :: myid,check,i
  double precision :: L_min,L_max,x

  if (myid==0) then
     write(*,*)'!  reading file input_b                                  !'
  end if
  open(1,file='input_b')
  read(1,*,IOSTAT=check)  b_model; call check_read(check,'b_model')
  read(1,*,IOSTAT=check)  B_rms;   call check_read(check,'B_rms')
  read(1,*,IOSTAT=check)  L_c;     call check_read(check,'L_c')
  read(1,*,IOSTAT=check)  gamma;   call check_read(check,'gamma')
  read(1,*,IOSTAT=check)  L_max;   call check_read(check,'L_min')
  read(1,*,IOSTAT=check)  L_min;   call check_read(check,'L_max')
  read(1,*,IOSTAT=check)  n_k;     call check_read(check,'n_k')
  read(1,*,IOSTAT=check)  h;       call check_read(check,'h')
  read(1,*,IOSTAT=check)  nx;       call check_read(check,'nx')
  read(1,*,IOSTAT=check)  ny;       call check_read(check,'ny')
  read(1,*,IOSTAT=check)  nz;       call check_read(check,'nz')
  close(1)

!  write(*,*) "Lc for",L_c
  L_c = 3.086d24*L_c                                              ! Mpc -> cm
  L_min = L_min*L_c;      L_max = L_max*L_c;      ! rescale L_i/L_c to L_i/cm 
  k_min = two_pi/L_max;   k_max = two_pi/L_min; 
!  write(*,*) "Lc after",L_c
!  write(*,*) "gamma",gamma
  if (b_model==3) call init_Bgrid

  if (myid==0) then
     write(*,*)'!  reading file input_src                                !'
  end if
  open(1,file='input_src')
  read(1,*,IOSTAT=check)  en_dist; call check_read(check,'en_dist')
  read(1,*,IOSTAT=check)  gam1; call check_read(check,'gam1')
  read(1,*,IOSTAT=check)  gam2; call check_read(check,'gam2')
  read(1,*,IOSTAT=check)  en_max; call check_read(check,'en_max')
  read(1,*,IOSTAT=check)  en_min; call check_read(check,'en_min')
  read(1,*,IOSTAT=check)  en_br; call check_read(check,'en_br')
  read(1,*,IOSTAT=check)  z_dist; call check_read(check,'z_dist')
  read(1,*,IOSTAT=check)  m; call check_read(check,'m')
  read(1,*,IOSTAT=check)  z_max; call check_read(check,'z_max')
  read(1,*,IOSTAT=check)  th_jet; call check_read(check,'th_jet')
  read(1,*,IOSTAT=check)  th_jetx; call check_read(check,'th_jetx')
  close(1)



  if (myid==0) then
     write(*,*)'!  reading file input_pls                                !'
  end if
  open(1,file='input_pls')
  read(1,*,IOSTAT=check)  instability_model
  call check_read(check,'instability_model')
  read(1,*,IOSTAT=check)  tigm; call check_read(check,'tigm')
  read(1,*,IOSTAT=check)  nigm0; call check_read(check,'nigm0')
  read(1,*,IOSTAT=check)  lum; call check_read(check,'lum')
  read(1,*,IOSTAT=check)  f_scale; call check_read(check,'f_scale')
  close(1)
  

  if (myid==0) then
     write(*,*)'!  reading file input_oth                                !'
  end if
  open(1,file='input_oth')
  read(1,*,IOSTAT=check)  three_dim; call check_read(check,'three_dim')
  read(1,*,IOSTAT=check)  EBL_model; call check_read(check,'EBL_model')
  read(1,*,IOSTAT=check)  nmax; call check_read(check,'nmax')
  read(1,*,IOSTAT=check)  psf_homo; call check_read(check,'psf_homo')
  read(1,*,IOSTAT=check)  n_binx; call check_read(check,'n_binx')
  read(1,*,IOSTAT=check)  n_biny; call check_read(check,'n_biny')
  read(1,*,IOSTAT=check)  n_bind; call check_read(check,'n_bind')
  read(1,*,IOSTAT=check)  shiftx; call check_read(check,'shiftx')
  read(1,*,IOSTAT=check)  n_bint; call check_read(check,'n_bint')
  allocate (anobs(n_bint,n_binx,n_biny))
  allocate (anobs_tot(n_bint,n_binx,n_biny))
  allocate (n_reg(n_bint))
  allocate (t_bins(n_bint))

  do i=1,n_bint
       read(1,*,IOSTAT=check)  x; call check_read(check,'x')
       t_bins(i) = x
  end do
  close(1)

  
end subroutine read_input_files
!=============================================================================!
!             check type of variables and length of files                     !
!=============================================================================!
!=============================================================================!
subroutine check_read(check,string)
  implicit none
  integer :: check
  character (len=*), intent(in) :: string

  if (check==0) return                                     ! reak is ok
  
  if (check>0) then
     write(*,*) 'wrong type of variable for  ',string
  else 
     write(*,*)'end of file reached in read_input_files'
  end if
  call error('error in check_read',0)
  
end subroutine check_read
!=============================================================================!
!                   init_EBL - initialization of EBL                          !
!=============================================================================!
!=============================================================================!
subroutine init_EBL(myid)
!-----------------------------------------------------------------------------
! calls: error
!-----------------------------------------------------------------------------
  use user_variables, only : EBL_model
  use EBL_fit  
  implicit none
  integer :: myid,i,j,k
  double precision aintIR,zz

  select case (EBL_model)
  case(1)                     ! 'best-fit' model of Kneiske & Doll
     n_EBL1 = 201
     allocate (z_ir(n_EBL1))
     allocate (eir(n_EBL1))
     allocate (anir(n_EBL1,n_EBL1))
     open(1,file='Tables/n_bestfit10.dat',status='old')
     do i=1,n_EBL1
        read (1,*) eir(i),anir(i,:)
     end do
     close(1)     
     if (myid==0) write(*,*) '!  read in best fit' 

  case(2)                     ! 'lower limit' model of Kneiske & Doll
     n_EBL1 = 160
     n_EBL2 = 200
     allocate (z_ir(n_EBL2))
     allocate (eir(n_EBL1))
     allocate (anir(n_EBL1,n_EBL2))
     open(1,file='Tables/z-IR.dat',status='old')
     do i=1,n_EBL2
        read(1,*)k,z_ir(i)
     end do
     close(1)     
     open(1,file='Tables/n_lowerlimit10.dat',status='old')
     do i=1,n_EBL1
        read (1,*)eir(i),anir(i,:)
     end do
     close(1)   
     if (myid==0) write(*,*) '!  read in lower limit' 
 
  case(3)                      ! Franceschini model, arXiv:0805.1841.
     n_EBL1 = 31
     n_EBL2 = 11
     allocate (z_ir(n_EBL2))
     allocate (eir3(n_EBL1,n_EBL2))
     allocate (anir(n_EBL1,n_EBL2)) 
     do i=1,n_EBL2
        z_ir(i)=0.2d0*(i-1)
     end do

    open(1,file='Tables/n_Fra1.dat',status='old')
    do i=1,n_EBL1
       read(1,*)(eir3(i,j),anir(i,j),j=1,(n_EBL2+1)/2)
       do j=1,(n_EBL2+1)/2 
          eir3(i,j)=10.d0**eir3(i,j)
          anir(i,j)=10.d0**anir(i,j)/eir3(i,j)
       end do
    end do
    close(1)
    open(1,file='Tables/n_Fra2.dat',status='old')
    do i=1,n_EBL1
       read(1,*)(eir3(i,j),anir(i,j),j=(n_EBL2+3)/2,n_EBL2)  
       do j=(n_EBL2+3)/2,n_EBL2 
          eir3(i,j)=10.d0**eir3(i,j)
          anir(i,j)=10.d0**anir(i,j)/eir3(i,j)
       end do
    enddo
    close(1)
    if (myid==0) write(*,*) '!  read in model from Franceschini et al. (2008)'

  case(4)                      ! Model C from Finke et al. (2010), arXiv:0905.1115; data taken from http://www.phy.ohiou.edu/~finke/EBL/
     n_EBL1 = 397
     n_EBL2 = 500
     allocate (z_ir(n_EBL2))
     allocate (eir(n_EBL1))
     allocate (anir(n_EBL1,n_EBL2)) 
     open(1,file='Tables/n_Finke.dat',status='old')
     do i=1,n_EBL2
        z_ir(i)=0.01d0*(i-1)
     end do
     do i=1,n_EBL1
        read(1,*)eir(i),anir(i,:)
     end do
     close(1)
     if (myid==0) write(*,*) '!  read in model C from Finke et al. (2010)' 

  case(5)                     ! Model from Gilmore et al. (2012), arXiv:1104.0671; data taken from physics.ucsc.edu/~joel/EBLdata-Gilmore2012/
     n_EBL1 = 101
     n_EBL2 = 18
     allocate (z_ir(n_EBL2))
     allocate (eir(n_EBL1))
     allocate (anir(n_EBL1,n_EBL2))
     open(1,file='Tables/z-IR_Gil.dat',status='old')
     do i=1,n_EBL2
        read(1,*)k,z_ir(i)
     end do
     close(1)     
     open(1,file='Tables/n_Gil.dat',status='old')
     do i=1,n_EBL1
        read (1,*)eir(i),anir(i,:)
     end do
     close(1)   
     if (myid==0) write(*,*) '!  read in model from Gilmore et al. (2012)' 

  case(6)                           ! Model from Dominguez et el.arXiv:1007.1459
     n_EBL1 = 50
     n_EBL2 = 17
     allocate (z_ir(n_EBL2))
     allocate (eir(n_EBL1))
     allocate (anir(n_EBL1,n_EBL2))
     open(1,file='Tables/z-IR_Dom.dat',status='old')
     do i=1,n_EBL2
        read(1,*)k,z_ir(i)
     end do
     close(1)     
     open(1,file='Tables/n_Dom.dat',status='old')
     do i=1,n_EBL1
        read (1,*)eir(i),anir(i,:)
     end do
     close(1)   
     if (myid==0) write(*,*) '!  read in model from Dominguez et al. (2011)' 
    
  !End: New models  

  case default
     call error('wrong EBL model',0)
  end select

end subroutine init_EBL
!=============================================================================!
! tabulation of integrated EBL density, m.f.p., ICS energy loss (E<Ethr)      !
!=============================================================================!
subroutine tabulate_rates 
!-----------------------------------------------------------------------------
! calls: w_EBL_density_tab,rate_EBL_tab,eloss_thr_tab
!-----------------------------------------------------------------------------
  use constants
  use EBL_fit
  use user_variables, only : ethr,en_max
  use xsec
  implicit none
  integer icq,k,l
  double precision e0,emin,zz   
  double precision rate_EBL_tab,w_EBL_density_tab,eloss_thr_tab

!    interaction with photon background (integrated background density)
  do k=1,100 
     if(k.le.21) then
        emin=1.d-15*(erad1*1.d15)**((k-1)/20.d0)  !E-cutoff for the background 
     else
        emin=erad1*(eirmax/erad1)**((k-21)/80.d0)
     end if
     do l=1,51
        zz=.1d0*(l-1)                             !redshift
        denc(k,l)=log(max(1.d-10,w_EBL_density_tab(emin,zz)*emin**(1.d0-brad1)))
     end do
  end do
   
!    interaction with photon background (inverse m.f.p.)
  do icq=1,2
     if (icq.eq.1) then
        emin=ame**2/eirmax                        ! E-cutoff for HE photon
     else
        emin=ethr+.5d0*ame**2/eirmax &            ! E-cutoff for HE electron
       /(1.d0+dsqrt(1.d0+ame**2/ethr**2/eirmax*(ethr-eirmax)))
     end if
     do k=2,101
        e0=emin*(en_max/emin)**((k-1)/100.d0)       ! photon/electron energy
        do l=1,51
           zz=.1d0*(l-1)                          ! redshift
           if (k.eq.1) then       
              sigc(k,l,icq)=-80.d0
           else
              sigc(k,l,icq)=log(rate_EBL_tab(e0,zz,icq-1))   ! inverse m.f.p.
           end if	   	  
        end do
     end do
  end do

  
!    interaction with photon background (E-loss due to ICS under threshold)
  do k=2,101
     e0=ame*(en_max/ame)**((k-1)/100.d0)            ! electron energy
     do l=1,51
        zz=.1d0*(l-1)                             ! redshift
        zsigc(k,l)=log(eloss_thr_tab(e0,zz))      ! ICS energy-loss
     end do
  end do
 
end subroutine tabulate_rates
!=============================================================================!
!=============================================================================!
!       tabulation of interaction rate/cm on photon background                !
!=============================================================================!
double precision function rate_EBL_tab(e0,zz,icq)
!-----------------------------------------------------------------------------
! calls: w_EBL_density,sigics,sigpair
!-----------------------------------------------------------------------------
  use constants, only : ame
  use EBL_fit
  use user_variables, only : ethr
  implicit none
  integer i,icq,m
  double precision e0,zz,sig1,sig2,sig3,sig4,de,emin,em,emin1,emax1,s,dsq,power
  double precision x1(7),a1(7)
  double precision w_EBL_density,sigics,sigpair
  data x1/.9862838d0,.9284349d0,.8272013d0,.6872929d0,.5152486d0,.3191124d0,.1080549d0/
  data a1/.03511946d0,.08015809d0,.1215186d0,.1572032d0,.1855384d0,.2051985d0,.2152639d0/
     
  rate_EBL_tab=0.d0
  sig1=0.d0
  sig2=0.d0
  sig3=0.d0
  sig4=0.d0

  select case (icq)
  case (0)                                                      ! photons

     de=4.d0*e0
     emin=ame**2/e0

     if (emin.ge.eirmax) then       !below the threshold for pair production
          rate_EBL_tab=0.d0
        return
     end if

     if (emin.lt.erad1) then
        emin1=emin**brad1
        emax1=erad1**brad1
        do i=1,7
           do m=1,2
             em=(.5d0*(emin1+emax1+(2*m-3)*x1(i)*(emax1-emin1)))**(1.d0/brad1)
             s=em*de
             sig1=sig1+a1(i)*em**(2.d0-brad1)*sigpair(s)*w_EBL_density(em,zz)
           enddo
        enddo
        sig1=sig1*(emax1-emin1)/brad1
     endif

     if (emin.lt.erad2)then
        do i=1,7
           do m=1,2
              em=2.d0/(1.d0/erad2+1.d0/max(emin,erad1) &
	      +(2*m-3)*x1(i)*(1.d0/max(emin,erad1)-1.d0/erad2))
              s=em*de
              sig2=sig2+a1(i)*em**3*sigpair(s)*w_EBL_density(em,zz)
           enddo
        enddo
        sig2=sig2*(1.d0/max(emin,erad1)-1.d0/erad2)
     endif

     if (emin.lt.eirmin*(1.d0+zz))then
        do i=1,7
           do m=1,2
              em=max(emin,erad2)*(eirmin*(1.d0+zz)/max(emin,erad2)) &
	      **(.5d0+x1(i)*(m-1.5d0))
              s=em*de
              sig3=sig3+a1(i)*em**2*sigpair(s)*w_EBL_density(em,zz)
           enddo
        enddo
        sig3=sig3*dlog(eirmin*(1.d0+zz)/max(emin,erad2))
     endif

     do i=1,7
        do m=1,2
           em=eirmax/sqrt(.5d0*((eirmax/max(emin,eirmin*(1.d0+zz)))**2 &
	   +1.d0+(2*m-3)*x1(i)*((eirmax/max(emin,eirmin*(1.d0+zz)))**2-1.d0)))
           s=em*de
           sig4=sig4+a1(i)*em**4*sigpair(s)*w_EBL_density(em,zz)
        enddo
     enddo
     sig4=sig4*(1.d0/max(emin,eirmin*(1.d0+zz))**2-1.d0/eirmax**2)/2.d0
     rate_EBL_tab=sig1+sig2+sig3+sig4
       
  case (-1,1)                                                      ! e^+(e^-)

     dsq=dsqrt(max(0.d0,1.d0-ame**2/e0**2))
     de=2.d0*e0*(1.d0+dsq)
     emin=ame**2*ethr/(e0-ethr)/de
     if (emin.ge.eirmax) then      !too low energy 
                                    !(both final particles below Ethr)
        rate_EBL_tab = 0.d0
        return             
     end if

     if (emin.lt.erad1)then
        emin1=emin**brad1
        emax1=erad1**brad1
        do i=1,7
           do m=1,2
             em=(.5d0*(emin1+emax1+(2*m-3)*x1(i)*(emax1-emin1))) &
	     **(1.d0/brad1)
             s=ame**2+em*de
	     sig1=sig1+a1(i)*sigics(e0,s)*w_EBL_density(em,zz)*em**(2.d0-brad1)
           enddo
        enddo
        sig1=sig1*(emax1-emin1)/brad1
     endif

     if (emin.lt.erad2)then
        if(erad2*de.gt.10.d0*ame**2)then
	 power=brad2
	else
	 power=brad2+1.d0
	endif
       emax1=erad2**power
        emin1=max(emin,erad1)**power
        do i=1,7
           do m=1,2
              em=(.5d0*(emin1+emax1+(2*m-3)*x1(i)*(emax1-emin1)))**(1.d0/power)
              s=ame**2+em*de
              sig2=sig2+a1(i)*sigics(e0,s)*w_EBL_density(em,zz)*em**(2.d0-power)
           enddo
        enddo
        sig2=sig2*(emax1-emin1)/power
     endif

     if (emin.lt.eirmin*(1.d0+zz))then
        emax1=exp(-eirmin/akt)
        emin1=exp(-max(emin,erad2)/akt/(1.d0+zz))
        do i=1,7
           do m=1,2
              em=-akt*(1.d0+zz)*dlog(.5d0*(emin1+emax1 &
	      +(2*m-3)*x1(i)*(emax1-emin1)))
              s=ame**2+em*de
              sig3=sig3+a1(i)*sigics(e0,s)*w_EBL_density(em,zz)*em &
	      *exp(em/akt/(1.d0+zz))
           enddo
        enddo
        sig3=-sig3*(emax1-emin1)*akt*(1.d0+zz)
     endif

     do i=1,7
        do m=1,2
           em=eirmax/dsqrt(.5d0*((eirmax/max(emin,eirmin*(1.d0+zz)))**2 &
	   +1.d0+(2*m-3)*x1(i)*((eirmax/max(emin,eirmin*(1.d0+zz)))**2-1.d0)))
           s=ame**2+em*de
           sig4=sig4+a1(i)*sigics(e0,s)*w_EBL_density(em,zz)*em**4
        enddo
     enddo
     sig4=sig4*(1.d0/max(emin,eirmin*(1.d0+zz))**2-1.d0/eirmax**2)/2.d0 
     rate_EBL_tab=(sig1+sig2+sig3+sig4)/4.d0/dsq*(1.d0+dsq)**2

  end select

end function rate_EBL_tab
!=============================================================================!
!=============================================================================!
!       tabulation of energy loss/cm for ICS (E<E_thr) on photon background   !
!=============================================================================!
double precision function eloss_thr_tab(e0,zz)
!-----------------------------------------------------------------------------
! calls: w_EBL_density,zsigics
!-----------------------------------------------------------------------------
  use constants, only : ame
  use EBL_fit
  use user_variables, only : ethr
  implicit none
  integer i,m
  double precision e0,zz,sig1,sig2,sig3,sig4,de,dsq,emin,s,emin1,emax1
  double precision x1(7),a1(7)
  double precision w_EBL_density,zsigics
  data x1/.9862838d0,.9284349d0,.8272013d0,.6872929d0,.5152486d0,.3191124d0,.1080549d0/
  data a1/.03511946d0,.08015809d0,.1215186d0,.1572032d0,.1855384d0,.2051985d0,.2152639d0/
     
  eloss_thr_tab=0.d0
  sig1=0.d0
  sig2=0.d0
  sig3=0.d0
  sig4=0.d0

  dsq=dsqrt(max(0.d0,1.d0-ame**2/e0**2))
  de=2.d0*e0*(1.d0+dsq)

  do i=1,7
     do m=1,2
        emin=erad1*(.5d0+x1(i)*(m-1.5d0))**(1.d0/brad1)
        s=ame**2+emin*de
        sig1=sig1+a1(i)*zsigics(e0,s)*w_EBL_density(emin,zz)*emin**(2.d0-brad1)
     enddo
  enddo
  sig1=sig1*erad1**brad1/brad1

  emin1=erad1**brad2
  emax1=erad2**brad2
  do i=1,7
     do m=1,2
        emin=(.5d0*(emin1+emax1+(2*m-3)*x1(i)*(emax1-emin1)))**(1.d0/brad2)
        s=ame**2+emin*de
        sig2=sig2+a1(i)*zsigics(e0,s)*w_EBL_density(emin,zz)*emin**(2.d0-brad2)
     enddo
  enddo
  sig2=sig2*(emax1-emin1)/brad2

  do i=1,7
     do m=1,2
        emin=erad2*(eirmin*(1.d0+zz)/erad2)**(.5d0+x1(i)*(m-1.5d0))
        s=ame**2+emin*de
        sig3=sig3+a1(i)*zsigics(e0,s)*w_EBL_density(emin,zz)*emin**2
     enddo
  enddo
  sig3=sig3*dlog(eirmin*(1.d0+zz)/erad2)

  do i=1,7
     do m=1,2
        emin=eirmax/dsqrt(.5d0*((eirmax/eirmin/(1.d0+zz))**2+1.d0  &
	+(2*m-3)*x1(i)*((eirmax/eirmin/(1.d0+zz))**2-1.d0)))
        s=ame**2+emin*de
        sig4=sig4+a1(i)*zsigics(e0,s)*w_EBL_density(emin,zz)*emin**4
     enddo
  enddo
  sig4=sig4*(1.d0/(eirmin*(1.d0+zz))**2-1.d0/eirmax**2)/2.d0
  
  eloss_thr_tab=(sig1+sig2+sig3+sig4)/4.d0/dsq*(1.d0+dsq)**2

end function eloss_thr_tab  
!=============================================================================!
!=============================================================================!
!          tabulation of weighted background photon density Eq. (9)           ! 
!=============================================================================!
double precision function w_EBL_density_tab(emin,zz)
!-----------------------------------------------------------------------------
! calls: aintIR
!-----------------------------------------------------------------------------
  use EBL_fit
  implicit none
  integer i,m
  double precision emin,zz,z,zmin,zmax,emax1,emin1,eg,aktz,denc,wbb_density
  double precision x1(7),a1(7)
  data x1/.9862838d0,.9284349d0,.8272013d0,.6872929d0,.5152486d0, &
 .3191124d0,.1080549d0/
  data a1/.03511946d0,.08015809d0,.1215186d0,.1572032d0, &
 .1855384d0,.2051985d0,.2152639d0/
  double precision aintIR

  wbb_density=0.d0
  w_EBL_density_tab = 0.d0
  if (emin.ge.eirmax) return              !threshold above IR-cutoff for EBL
  
  emin1=max(emin,eirmin*(1.d0+zz))
  do i=1,7
     do m=1,2
        eg=eirmax/(.5d0*((eirmax/emin1)**3+1.d0+(2*m-3)*x1(i) &
             *((eirmax/emin1)**3-1.d0)))**(1.d0/3.d0)
        wbb_density=wbb_density+a1(i)*eg**2*aintIR(eg,zz)
     end do
  end do

  wbb_density=wbb_density/6.d0*(1.d0/emin1**3-1.d0/eirmax**3)

  aktz=akt*(1.d0+zz)
  zmax=exp(-emin/aktz)
  wbb_density=wbb_density-aktz*1.32d13*dlog(1.d0-zmax)
      
  if (emin.lt.erad2) wbb_density=wbb_density+arad2/(brad2-1.d0)  &
  *(erad2**(brad2-1.d0)-max(emin,erad1)**(brad2-1.d0))
     
  if (emin.lt.erad1) then
     denc=0.d0
     if (emin.gt.0.d0) then
        emin1=emin**(brad1-1.d0)
     else
        emin1=0.d0
     end if
     emax1=erad1**(brad1-1.d0)
     do i=1,7
        do m=1,2
           eg=(.5d0*(emax1+emin1+(2*m-3)*x1(i)*(emax1-emin1)))**(1.d0/(brad1-1.d0))
           denc=denc+a1(i)/(1.d0+crad*eg**drad)
        end do
     end do
     wbb_density=wbb_density+denc*arad1/(brad1-1.d0)/2.d0*(emax1-emin1)
  end if

  w_EBL_density_tab = wbb_density

end function w_EBL_density_tab
!=============================================================================!
!                    EBL density (interpolation)                              ! 
!=============================================================================!
double precision function aintIR(E,z)
  use user_variables, only : EBL_model,ir_rescale
  use EBL_fit
  implicit none
  integer ie,iz,je,jz,jzmax,jeF,i,j,iemax
  double precision e,z,zz,we(3),wz(3),eminF,emaxF,rparam,tparam,aintp(3)

  aintIR=0.d0

!!! MK n_EBL assignement deleted  

!  select case (EBL_model)
!  case (1)
!    n_EBL1 = 201
!    n_EBL2 = 201
!  case (2)
!    n_EBL1 = 160
!    n_EBL2 = 199   !200
!  case (3)
!    n_EBL1 = 31
!    n_EBL2 = 11
!  case (4)
!    n_EBL1 = 397
!    n_EBL2 = 500
!  case (5)
!    n_EBL1 = 101
!    n_EBL2 = 18
!  case (6)
!    n_EBL1 = 50
!    n_EBL2 = 17
!     
!  case default
!     stop 'wrong EBL model'
!
!  end select
 

  
  if (EBL_model==1) then
  
     if (e.gt.eir(n_EBL1).or.e.lt.eir(1).or.z.gt.5.d0) return          
  
     if (z.le.1.d-3) then
        jz=1
        wz(1)=1.d0
        wz(2)=0.d0
        jzmax=1
     elseif (z.le..025d0) then
        jz=1
        wz(2)=(z-1.d-3)/.024d0
        wz(1)=1.d0-wz(2)
        jzmax=2
     else
        jzmax=3
        zz=z/0.025d0+1.d0
        jz=min(int(zz),n_EBL2-2)
        wz(2)=zz-jz
        wz(3)=wz(2)*(wz(2)-1.d0)*.5d0
        wz(1)=1.d0-wz(2)+wz(3)
        wz(2)=wz(2)-2.d0*wz(3)
     endif

     do je=1,n_EBL1-1
        if (e.le.eir(je+1)) goto 1
     enddo
     stop 'wrong je'
1    je=min(je,n_EBL1-2)

  else
     
     if (z.gt.max(5.001d0,z_ir(n_EBL2))) return        
  
     if(z.le.z_ir(1))then
        jz=1
        wz(1)=1.d0
        wz(2)=0.d0
        jzmax=1
     else
        do jz=1,n_EBL2
           if(z.le.z_ir(jz+1))goto 2
        enddo
2       jz=min(jz,n_EBL2-2)

	if(z==z_ir(jz+1))then
         wz(1)=0.d0
	 wz(2)=1.d0
         wz(3)=0.d0
         jzmax=2
	else
         jzmax=3
         wz(1)=(z-z_ir(jz+1))*(z-z_ir(jz+2))/(z_ir(jz)-z_ir(jz+1))/(z_ir(jz)-z_ir(jz+2))
         wz(2)=(z-z_ir(jz))*(z-z_ir(jz+2))/(z_ir(jz+1)-z_ir(jz))/(z_ir(jz+1)-z_ir(jz+2))
         wz(3)=(z-z_ir(jz))*(z-z_ir(jz+1))/(z_ir(jz+2)-z_ir(jz))/(z_ir(jz+2)-z_ir(jz+1))
	endif
     endif

     if (EBL_model.ne.3) then
     
       if (e.lt.eir(n_EBL1).or.e.gt.max(eir(1),eirmax)) return        
  
       do je=2,n_EBL1-1
         if (e.lt.eir(n_EBL1-je)) goto 3
       enddo
3      je=max(n_EBL1-je,1)

     end if

  end if
  

  if (EBL_model==3) then
  
     if (e.lt.eir3(1,jz).or.e.gt.max(eir3(n_EBL1,jz+jzmax-1),eirmax)) return 
            
     do iz=jz,jz+jzmax-1
     
       aintp(iz-jz+1)=0.d0
       
       do je=1,n_EBL1-1
         if (e.le.eir3(je+1,iz)) goto 4
       enddo
4      je=min(je,n_EBL1-2)

       if(e==eir3(je,iz))then
	 we(1)=1.d0
         we(2)=0.d0
         we(3)=0.d0
         iemax=1
       elseif(e==eir3(je+1,iz))then
	 we(1)=0.d0
         we(2)=1.d0
         we(3)=0.d0
         iemax=2
       else
         we(1)=dlog(e/eir3(je+1,iz))*dlog(e/eir3(je+2,iz))/log(eir3(je,iz)/eir3(je+1,iz)) &
	  /log(eir3(je,iz)/eir3(je+2,iz))
         we(2)=dlog(e/eir3(je,iz))*dlog(e/eir3(je+2,iz))/log(eir3(je+1,iz)/eir3(je,iz)) &
	  /log(eir3(je+1,iz)/eir3(je+2,iz))
         we(3)=dlog(e/eir3(je,iz))*dlog(e/eir3(je+1,iz))/log(eir3(je+2,iz)/eir3(je,iz)) &
	  /log(eir3(je+2,iz)/eir3(je+1,iz))
         iemax=3
       endif      

       do ie=1,iemax
         aintp(iz-jz+1)=aintp(iz-jz+1)+log(anir(je+ie-1,iz))*we(ie)
       enddo

     enddo

     do iz=jz,jz+jzmax-1
       aintIR=aintIR+aintp(iz-jz+1)*wz(iz-jz+1)
     enddo
     
     aintIR=exp(aintIR)*ir_rescale
            
     if (e.gt.eir3(n_EBL1,jz+jzmax-1)) aintIR=0.d0 !???????
            
  else
     
     if(e==eir(je))then
	 we(1)=1.d0
         we(2)=0.d0
         we(3)=0.d0
         iemax=1
     elseif(e==eir(je+1))then
	 we(1)=0.d0
         we(2)=1.d0
         we(3)=0.d0
         iemax=2
     else
         we(1)=dlog(e/eir(je+1))*dlog(e/eir(je+2))/log(eir(je)/eir(je+1)) /log(eir(je)/eir(je+2))
         we(2)=dlog(e/eir(je))*dlog(e/eir(je+2))/log(eir(je+1)/eir(je)) /log(eir(je+1)/eir(je+2))
         we(3)=dlog(e/eir(je))*dlog(e/eir(je+1))/log(eir(je+2)/eir(je)) /log(eir(je+2)/eir(je+1))
         iemax=3
     endif      


     do ie=1,iemax
        do iz=1,jzmax
           aintIR=aintIR+log(anir(je+ie-1,jz+iz-1))*wz(iz)*we(ie)
        enddo
     enddo

     if (EBL_model==5) then
       aintIR=exp(aintIR)*ir_rescale
     else
       aintIR=exp(aintIR)*(1.d0+z)**3*ir_rescale
     end if
     
  end if

end function aintIR
!=============================================================================!
! initializion of redshift tables                                             !
!=============================================================================!
subroutine init_arrays(myid)
   implicit none
   integer i,n,n1,myid
   parameter (n=310,n1=69)
   double precision t1(0:n),z1(0:n),t2(0:n),z2(0:n),t3(0:n),r3(0:n), &
   &  z4(0:n),r4(0:n) 
   common /data_div1/ t1,z1
   common /data_div2/ t2,z2
   common /data_div3/ t3,r3
   common /data_div4/ z4,r4

   open(1,file='Tables/redshift')
   do i=0,n
      read(1,*) t1(i),z1(i),r3(i)
      z2(n-i) = z1(i)         
      t2(n-i) = t1(i)
   enddo
   close(1)
   t3 = t1
   z4 = z1
   r4 = r3
   if (myid==0) write(*,*) '!  redshift table read'

end subroutine init_arrays
!=============================================================================!
!=============================================================================!
subroutine banner(n_proc,i)
   use user_result
   implicit none
   integer n_proc,i
   character(8)  :: date
   character(10) :: time

   write(*,*) 
   write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
   if (i==0) then
      write(*,*) '!  ELMAG v3.03                            !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      write(*,*) '!  Please cite                                           !'
      write(*,*) '!  M.Kachelriess, S. Ostapchenko, R.Tomas,               !'
      write(*,*) '!  Comput.Phys.Commun. 183 (2012) 1036, arxiv[1106.5508] !'
      write(*,*) '!  and                                                   !'
      write(*,*) '!  M. Blytt, M.Kachelriess, S. Ostapchenko,              !'
      write(*,*) '!  submitted to Comput.Phys.Commun., arxiv[1909.09210]   !'
      write(*,*) '!  see http://elmag.sourceforge.net for more info        !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      write(*,*) '!  EBL models 3-5 contributed by Andrey Saveliev         !'
      write(*,*) '!  EBL model 6 contributed by Manuel Mayer               !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      write(*,*) '! Disclaimer: this program comes without any guarantees! !' 
      write(*,*) '! Beware of errors and use common sense                  !' 
      write(*,*) '! interpreting results!                                  !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      call date_and_time(DATE=date,TIME=time)
      print *, '! The run starts on ',  date(7:8),'/', date(5:6),'/',date(1:4), &
      ' at ',time(1:2), ':', time(3:4),'                  !'
      write(*,*) '!  on',n_proc,' processor(s)                          !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      write(*,*) '!  ELMAG  -- start of the main program                   !'
   else
      write(*,*) 
      write(*,*) ' files saved as *',filename
      write(*,*) 
      call date_and_time(DATE=date,TIME=time)
      print *, '! The run finished on ',  date(7:8),'/', date(5:6),'/',date(1:4), &
      ' at ',time(1:2), ':', time(3:4)

      write(*,*)
      write(*,*) 
      write(*,*) 
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
      write(*,*) '!  Elmag - end of the main program                       !'
      write(*,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
   end if

end subroutine banner
!=============================================================================!
!=============================================================================!
