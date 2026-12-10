!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module analysis
!
! various tests of the cooling solver module
!
! :References: None
!
! :Owner: Lionel Siess
!
! :Runtime parameters: None
!
! :Dependencies: chemistry_moments, cooling_solver, dim, dust_formation,
!   eos, infile_utils, initial, options, physcon, prompting,
!   readwrite_infile, units
!

 use cooling_solver,   only:calc_cooling_rate,energ_cooling_solver,init_cooling_solver,calc_Q,&
                            print_cooling_rates,excitation_HI,relax_Bowen,dust_collision,&
                            relax_Stefan,cooling_AGB,shock_problem,high_temp,icool_method,Townsend_test,&
                            T0_value
 use cooling_functions, only:T1_factor
 use physcon,          only:mass_proton_cgs,kboltz,atomic_mass_unit,patm,Rg
 use dust_formation,   only:calc_muGamma,set_abundances,calc_kappa_bowen,mass_per_H,eps,iC,&
                            icoolH,icoolH2,icoolHe,icoolCO,icoolH2O,icoolOH
 use units,            only:unit_ergg,unit_density

 implicit none

 character(len=20), parameter, public :: analysistype = 'cooling'
 public :: do_analysis

 private
 integer :: analysis_to_perform

contains

subroutine do_analysis(dumpfile,num,xyzh,vxyzu,particlemass,npart,time,iunit)

 use prompting,  only:prompt

 character(len=*), intent(in) :: dumpfile
 integer,          intent(in) :: num,npart,iunit
 real(kind=8),     intent(in) :: xyzh(:,:),vxyzu(:,:)
 real(kind=8),     intent(in) :: particlemass,time

 print "(29(a,/))", &
      ' 1) get rate (for winds)', &
      ' 2) generate table (for winds)', &
      ' 3) test integration'

 analysis_to_perform = 1

 call prompt('Choose analysis type ',analysis_to_perform,1,3)
 print *,''

 !analysis
 select case(analysis_to_perform)
 case(1) !test rate
    call get_rate()
 case(2)
    call generate_grid()
 case(3)
    call test_cooling_solvers(dumpfile)
 end select

end subroutine do_analysis

subroutine test_cooling_solvers(dumpfile)

 use prompting, only:prompt
 use options,   only:icooling
 use eos,       only:ieos,X_in,Z_in,gmw,eos_gamma=>gamma,init_eos
 ! For reading the input file:
 use units,            only:utime,umass,udist,set_units
 use infile_utils,     only:open_db_from_file,inopts,read_inopt,close_db
 use initial,          only:initialise
 use readwrite_infile, only:read_infile

 integer, parameter :: ndt = 100
 real :: tstart,tlast,dtstep,dti(ndt),tcool
 real :: rho, T_gas, rho_gas   !rho in code units
 real :: mu, gamma
 real :: kappa           !cgs
 real :: dust_prop(1)    ! index of the test cooling function
 real(kind=4) :: divv
 real :: Q, dlnQ_dlnT
 real :: u,ui,dudt,T_on_u,Tout,dt,tcool0
 real :: T_floor
 ! For reading the input file:
 character(len=*), intent(in) :: dumpfile
 real :: utime_tmp,umass_tmp,udist_tmp
 character(len=120)            :: infile,logfile,evfile,dfile

 integer :: i,imethod,ierr,iunit,ifunct,irate
 character(len=11) :: label

 !default cooling prescriptionHI
 excitation_HI  = 99
 icooling = 1
 icool_method = 1 !0=implicit, 1=explicit, 2=exact solution
 kappa = 0.
 divv  = 0.

 !temperature
 T_gas   = 1.d6
 rho_gas = 1.d-20 !cgs
 rho     = rho_gas/unit_density

 !
 !--store units, otherwise initialise() put them to 1
 !
 utime_tmp = utime
 umass_tmp = umass
 udist_tmp = udist

 !
 ! Read input file
 !
 infile = dumpfile(1:index(dumpfile,'_')-1)//'.in'
 call initialise()
 call set_units(udist_tmp,umass_tmp,utime_tmp)
 call read_infile(infile,logfile,evfile,dfile)
 ! the analytic solutions assume an ideal gas, T = (gamma-1)*mu*u/Rg
 ieos = 2
 call init_eos(ieos,ierr)

 ! only the test cooling function: switch off the other processes read from the input file
 relax_Bowen    = 0
 dust_collision = 0
 relax_Stefan   = 0
 cooling_AGB    = 0
 high_temp      = 0
 call init_cooling_solver(ierr)
 call set_abundances
 mu    = gmw
 gamma = eos_gamma

 print "(29(a,/))", &
      'Select cooling function',&
      ' 1) Q = -a', &
      ' 2) Q = -b*T', &
      ' 3) Q = -c*T**3', &
      ' 4) Q = -d/T**3', &
      ' 5) HI cooling', &
      ' 6) piecewise law'

 irate = 0
 call prompt('Choose cooling rate ',irate)
 print *,''

 excitation_HI  = 99
 shock_problem = 0
 ifunct = 0
 select case(irate)
 case(2)
    ifunct = 1  !cooling rate depends on T
    label = '_exp.dat'
 case(3)
    ifunct = 3  !cooling rate depends on T**3
    label = '_T3.dat'
 case(4)
    ifunct = -3 !cooling rate depends on T**-3
    label = '_Tm3.dat'
 case(5)
    excitation_HI = 1
    label = '_HI.dat'
 case(6)
    shock_problem = 1
    excitation_HI = 98
    label = '_piece.dat'
 case default
    ifunct = 0  !cst coolint rate
    label = '_linear.dat'
 end select

 tstart = 0.01
 if (excitation_HI == 1) then
    !HI cooling is only active between 3000 and 1.2e4 K
    Townsend_test = .true.
    T_gas   = 1.1d4
    T_floor = 3000.
 else
    Townsend_test = .false.
    T_floor = 10.
 endif
 if (shock_problem == 1) then
    !start at the peak of the piecewise law, Tmid = (T0+T1)/2, then cool towards T0
    T0_value = 2.*T_gas/(1.+T1_factor)
    T_floor  = T0_value
    call init_cooling_solver(ierr) !Tref depends on T0_value
 endif

 dust_prop(1) = real(ifunct)
 call calc_cooling_rate(Q, dlnQ_dlnT, rho, T_gas, T_gas, mu, gamma, kappa, divv, dust_prop)
 tcool  = abs(kboltz*T_gas/((gamma-1.)*mu*atomic_mass_unit*Q*unit_ergg)) !code unit
 tcool0 = tcool
 T_on_u = (gamma-1.)*mu*unit_ergg/Rg
 ui     = T_gas/T_on_u

!set timesteps
 tlast = 10.
 dtstep = log10(tlast/tstart)/(ndt-1)
 do i = 1,ndt
    dti(i) = log10(tstart)+(i-1)*dtstep
 enddo
 dti = 10.**dti

 !--------------------------------------------------------------
 ! test solver integration over timesteps of different durations
 !--------------------------------------------------------------

 open(newunit=iunit,file='test_cooling_solvers'//trim(label),status='replace')

 do imethod = 0,2
    icool_method = imethod !0=implicit, 1=explicit, 2=exact solution
    print *,'#Tin=',T_gas,', rho_cgs=',rho_gas,', imethod=',icool_method,', cooling funct =',ifunct,excitation_HI
    do i = 1,ndt
       dt = tcool0*dti(i)
       call energ_cooling_solver(ui,T_gas,dudt,rho,dt,mu,gamma,0.,kappa,divv,X_in,Z_in,dust_prop)
       u = ui+dt*dudt
       Tout = max(u*T_on_u,T_floor)
       write(iunit,*) dti(i),dt,Tout,dudt,get_Texact(ifunct,T_gas,dt,tcool0,T_floor)
    enddo
 enddo
 close(iunit)

 !-----------------------------------------------------------
 ! test full integration integration over timestep of different durations
 !-----------------------------------------------------------

 !perform explicit integration
 icool_method = 1
 call integrate_cooling('test_cooling_explicit'//trim(label),ifunct,T_gas,T_floor,tcool0,tstart,ui,rho,mu,gamma,kappa,dust_prop)

 !perform implicit integration
 icool_method = 0
 call integrate_cooling('test_cooling_implicit'//trim(label),ifunct,T_gas,T_floor,tcool0,tstart,ui,rho,mu,gamma,kappa,dust_prop)

 !perform exact integration
 icool_method = 2
 call integrate_cooling('test_cooling_exact'//trim(label),ifunct,T_gas,T_floor,tcool0,tstart,ui,rho,mu,gamma,kappa,dust_prop)

end subroutine test_cooling_solvers

!-----------------------------------------------------------
! time integration of du/dt between t=0 and t=10*tcool
!-----------------------------------------------------------
subroutine integrate_cooling(file_in,ifunct,T_gas,T_floor,tcool0,tstart,ui,rho,mu,gamma,kappa,dust_prop)
 use eos, only:X_in,Z_in
 integer,          intent(in) :: ifunct
 real,             intent(in) :: tcool0,ui,rho,mu,gamma,T_gas,T_floor,tstart,kappa,dust_prop(:)
 character(len=*), intent(in) :: file_in
 real(kind=4), parameter :: divv = 0.
 real :: time,dudt,dt,Tout,u,tend,dt_fact,T_on_u
 integer :: iunit

 T_on_u  = (gamma-1.)*mu*unit_ergg/Rg
 tend    = 10.*tcool0
 dt_fact = 0.1
 time    = 0.
 Tout    = T_gas
 dt      = tcool0*dt_fact
 u       = ui
 dudt    = 0.

 open(newunit=iunit,file=file_in,status='replace')
 write(iunit,*) tstart,dT,Tout,dudt,get_Texact(99,T_gas,time,tcool0,T_floor)
 do while (time < tend)! .and. Tout > T_floor)
    call energ_cooling_solver(u,u*T_on_u,dudt,rho,dt,mu,gamma,0.,kappa,divv,X_in,Z_in,dust_prop)
    u = u+dt*dudt
    Tout = max(u*T_on_u,T_floor)
    time = time+dt
    !update dt based on the new value of tcool (bad for linear cooling!)
    !dt = dt_fact*abs(kboltz*Tout/((gamma-1.)*mu*atomic_mass_unit*dudt*unit_ergg))
    write(iunit,*) time/tcool0,dt,Tout,dudt,get_Texact(ifunct,T_gas,time,tcool0,T_floor)
 enddo
 close(iunit)

end subroutine integrate_cooling

!-------------------------------------------------------
! analytic solution for the evolution of the temperature
!-------------------------------------------------------

real function get_Texact(ifunct,T_gas,time,tcool0,T_floor)

 integer, intent(in) :: ifunct
 real,    intent(in) :: T_gas,time,tcool0,T_floor

 select case(ifunct)
 case (0)
    get_Texact = max(T_gas*(1.-time/tcool0),T_floor)
 case (1)
    get_Texact = max(T_gas*exp(-time/tcool0),T_floor)
 case (3)
    get_Texact = max(1./sqrt(1./T_gas**2*(1.+2.*time/tcool0)),T_floor)
 case (-3)
    get_Texact = max(sqrt(sqrt(T_gas**4*max(1.-4.*time/tcool0,0.))),T_floor)
 case default
    get_Texact = T_gas
 end select

end function get_Texact

subroutine get_rate
 use eos, only:gmw,eos_gamma=>gamma

 real :: T_gas, rho_gas, mu, gamma, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas
 real :: pH, pH2, pH_tot
 real :: T_dust, v_drift, d2g, a, rho_grain, kappa_dust
 real :: JL
 real :: n_gas

 T_gas      = 1500.
 rho_gas    = 1.d-15

 call set_abundances
 mu    = gmw
 gamma = eos_gamma
 call calc_muGamma(rho_gas, T_gas, mu, gamma, pH_tot, pH, pH2)
 ! partial pressures (atm) to number densities
 nH         = pH *patm/(kboltz*T_gas)
 nH2        = pH2*patm/(kboltz*T_gas)

 n_gas      = rho_gas/(mu*mass_proton_cgs)
 nHe        = 1.d-1*n_gas
 nCO        = 1.d-4*n_gas
 nH2O       = 5.d-5*n_gas
 nOH        = 1.d-7*n_gas

 kappa_gas  = 2.d-4

 T_dust     = 1000.
 v_drift    = 1.d6
 d2g        = 1./200.
 a          = 1.d-5
 rho_grain  = 2.
 kappa_dust = calc_kappa_bowen(T_dust)

 JL         = 2.5d-12     ! Value taken from Barstow et al. 1997

 call print_cooling_rates(T_gas, rho_gas, mu, nH, nH2, nHe, nCO, nH2O, nOH, kappa_gas, &
                     T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)

end subroutine get_rate

subroutine generate_grid
 use dim,               only:nabn_AGB
 use eos,               only:gmw,eos_gamma=>gamma
 use chemistry_moments, only:chemical_equilibrium_light

 real :: logtmin,logtmax,logT,dlogt,T,crate,nH_tot,rho_cgs
 real :: pC, pC2, pC2H, pC2H2, mu, gamma, T_dust, d2g, v_drift
 real :: a, rho_grain, kappa_g, kappa_dust, JL, Tchem, abundi(nabn_AGB)
 integer :: i,iunit
 integer, parameter :: nt = 400

 logtmax = log10(1.e8)
 logtmin = log10(1.e0)

 call set_abundances()

 open(newunit=iunit,file='new_cooltable.txt',status='replace')
 write(iunit,"(a)") '#   T   \Lambda_E(T) erg s^{-1} cm^3   \Lambda erg s^{-1} cm^{-3}'
 dlogt = (logtmax - logtmin)/real(nt)
 d2g        = 1.d-2
 v_drift    = 0.
 a          = 1.d-5
 rho_grain  = 2.
 kappa_g    = 2.d-4
 JL         = 2.5d-12     ! Value taken from Barstow et al. 1997
 rho_cgs    = 1.d-15

 nH_tot     = rho_cgs/mass_per_H
 do i=1,nt
    logT   = logtmin + (i-1)*dlogt
    T      = 10**logT
    T_dust = T
    kappa_dust = calc_kappa_bowen(T)
    mu     = gmw
    gamma  = eos_gamma
    Tchem  = T   ! may be reset to Tmol by the chemistry
    call chemical_equilibrium_light(rho_cgs, Tchem, eps(iC), pC, pC2, pC2H, pC2H2, mu, gamma, abundi)
    crate = calc_Q(T, rho_cgs, mu, abundi(icoolH), abundi(icoolH2), abundi(icoolHe), abundi(icoolCO), &
                   abundi(icoolH2O), abundi(icoolOH), kappa_g, T_dust, v_drift, d2g, a, rho_grain, kappa_dust, JL)
    !ndens = (rho_cgs/mass_proton_cgs)*5.d0/7.d0
    !print *,rho_cgs, T, mu, gamma, nH, nH2, nHe, nCO, nH2O, nOH, crate
    write(iunit,*) t,crate/nH_tot**2,crate
 enddo
 close(iunit)

end subroutine generate_grid

end module analysis
