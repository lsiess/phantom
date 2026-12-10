!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module cooling_functions
!
! A library of cooling functions that can be handled by cooling_solver
!  Contributed by Lionel Siess and Ward Homan
!
! :References:
!
! :Owner: Daniel Price
!
! :Runtime parameters: None
!
! :Dependencies: physcon
!
 implicit none

 real, public :: bowen_Cprime     = 3.000d-5
 real, public :: lambda_shock_cgs = 1.d0
 real, public :: T1_factor = 20., T0_value = 0.
 real, public :: kappa_dust_min = 1e-3  ! dust opacity value below which dust cooling is not calculated

 public :: cool_dust_discrete_contact, cool_coulomb, &
           cool_HI, cool_H_ionisation, cool_He_ionisation, &
           cool_H2_rovib, cool_H2_dissociation, cool_CO_rovib, &
           cool_H2O_rovib, cool_OH_rot, heat_dust_friction, &
           heat_dust_photovoltaic_soft, heat_CosmicRays, &
           heat_H2_recombination, &
           cool_dust_full_contact, cool_dust_radiation, &
           cooling_neutral_hydrogen, cool_metal_ions, &
           cool_thermal_bremsstrahlung, &
           heat_Compton, heat_recombination, &
           heat_dust_photovoltaic_hard, &
           piecewise_law, cooling_high_temp, &
           cooling_Bowen_relaxation, &
           AGB_cooling, &
           cooling_dust_collision, &
           cooling_radiative_relaxation, &
           testing_cooling_functions, &
           rad_temp, radiative_heating, &
           rotational_CO_cooling_C, rotational_CO_cooling_WJ, &
           rotational_CO_cooling_McKee

 private
 real, parameter  :: xH = 0.7, xHe = 0.28 !assumed H and He mass fractions

contains
!-----------------------------------------------------------------------
!+
!  Piecewise cooling law for simple shock problem (Creasey et al. 2011)
!+
!-----------------------------------------------------------------------
subroutine piecewise_law(T, T0, rho_cgs, ndens, Q, dlnQ)

 real, intent(in)  :: T, T0, rho_cgs, ndens
 real, intent(out) :: Q, dlnQ
 real :: T1,Tmid !,dlnT,fac

 T1 = T1_factor*T0
 Tmid = 0.5*(T0+T1)
 if (T < T0) then
    Q    = 0.
    dlnQ = 0.
 elseif (T >= T0 .and. T <= Tmid) then
    !dlnT = (T-T0)/(T0/100.)
    Q = -lambda_shock_cgs*ndens**2/rho_cgs*(T-T0)/T0
    !fac = 2./(1.d0 + exp(dlnT))
    dlnQ = T/(T-T0+epsilon(0.))
 elseif (T >= Tmid .and. T <= T1) then
    Q = -lambda_shock_cgs*ndens**2/rho_cgs*(T1-T)/T0
    dlnQ = -T/(T1-T+epsilon(0.))
 else
    Q    = 0.
    dlnQ = 0.
 endif
 !derivatives are discontinuous!

end subroutine piecewise_law

!-----------------------------------------------------------------------
!+
!  Bowen 1988 cooling prescription
!+
!-----------------------------------------------------------------------
subroutine cooling_Bowen_relaxation(T, Tdust, rho_cgs, mu, gamma, Q_cgs, dlnQ_dlnT)

 use physcon, only:Rg

 real, intent(in)  :: T, Tdust, rho_cgs, mu, gamma
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 Q_cgs     = Rg/((gamma-1.)*mu)*rho_cgs*(Tdust-T)/bowen_Cprime
 dlnQ_dlnT = -T/(Tdust-T+1.d-10)

end subroutine cooling_Bowen_relaxation

!-----------------------------------------------------------------------
!+
!  AGB Cooling
!+
!-----------------------------------------------------------------------
subroutine AGB_cooling(T,Tdust,rho_cgs,mu,gamma,Q_cgs,dlnQ_cgs,divv,dust_prop,abundi_in)

 use dim,              only:nabn_AGB
 use cooling_AGBwinds, only:energ_cooling_AGB
 use dust_formation,   only:mass_per_H, icoolTi, icoolH, icoolHe, Tmol
 use units,            only:unit_density
 real, intent(in)               :: mu, gamma
 real, intent(in)               :: rho_cgs, T, Tdust
 real(kind=4), intent(in)       :: divv
 real, intent(in), optional     :: dust_prop(:)
 real, intent(inout), optional  :: abundi_in(:)
 real, intent(out)              :: Q_cgs, dlnQ_cgs

 real :: abundi(nabn_AGB)
 real :: dudti, ndens_H, rhoi
 real :: Tp, Tm, delta, dQdT, Qp, Qm
 real :: mui, gammai, T_chem, T_cool
 real :: Q_H_ion, Q_He_ion

 mui    = mu
 gammai = gamma
 T_chem = T

 if (present(abundi_in)) then
    abundi = abundi_in
 else
    abundi = 0.0
 end if

 ! compute chemical equilibrium abundances, unless flagged to skip
 ! (flag set in cooling_solver after first iteration of implicit loop)
 ! this call may modify T_chem, mui and gammai
 if (abundi(icoolTi) < 0.0) then
 elseif (present(dust_prop)) then
    call get_gas_abundances(rho_cgs,T_chem,mui,gammai,dust_prop,abundi)
 end if

 ndens_H = rho_cgs / mass_per_H
 abundi  = abundi / ndens_H
 rhoi    = rho_cgs / unit_density

 ! temperature used for cooling: the chemistry-adjusted one above Tmol,
 ! the original input temperature otherwise
 if (T > Tmol) then
    T_cool = T_chem
 else
    T_cool = T
 end if

 call energ_cooling_AGB(T_cool,Tdust,rhoi,divv,mui,abundi,dudti)

 ! numerical derivative of the cooling rate, only needed for icool_method == 2
 dlnQ_cgs = 0.0
 if (abs(dudti) > tiny(0.)) then
    delta = 1.e-6 * T_cool  ! perturbation
    Tp    = T_cool + delta
    Tm    = max(T_cool - delta, 1.0)  ! prevent T < 0
    call energ_cooling_AGB(Tp,Tdust,rhoi,divv,mui,abundi,Qp)
    call energ_cooling_AGB(Tm,Tdust,rhoi,divv,mui,abundi,Qm)
    dQdT     = (Qp - Qm) / (Tp - Tm)
    dlnQ_cgs = dQdT * T_cool / dudti
 end if

! Include H2 recombination heating
!  Q_H2_recomb = heat_H2_recombination(T_cool,rho_cgs,mu,abundi(icoolH)*ndens_H,abundi(icoolH2)*ndens_H,Tdust)

! Include H ionisation
 Q_H_ion = cool_H_ionisation(T_cool,rho_cgs,mu,abundi(icoolH)*ndens_H,abundi(icoolHe)*ndens_H)

! Include He ionisation
 Q_He_ion = cool_He_ionisation(T_cool,rho_cgs,mu,abundi(icoolH)*ndens_H,abundi(icoolHe)*ndens_H)

 Q_cgs = dudti !+ &
         ! Q_H2_recomb / rho_cgs - &
         ! Q_H_ion / rho_cgs - &
         ! Q_He_ion / rho_cgs

! Return the updated abundances
 if (present(abundi_in)) abundi_in = abundi * ndens_H

end subroutine AGB_cooling
!-----------------------------------------------------------------------
!+
!  Gas-phase number densities (cgs) of the species used by the AGB cooling,
!  from the chemistry of the dust model in use: the carbon chemistry of the
!  moment method (nucleation) or the full network of the condensation model.
!  Below Tmol the chemistry is frozen at Tmol, and T is returned as Tmol.
!+
!-----------------------------------------------------------------------
subroutine get_gas_abundances(rho_cgs,T,mu,gamma,dust_prop,abundi)
 use dim,                    only:do_nucleation,do_condensation
 use part,                   only:idK3,ifol,ifqu,ifpy,ifir,ifsc,ifcarb
 use dust_formation,         only:eps,iC,wind_CO_ratio,Tmol,icoolH,icoolC,icoolO,icoolSi,icoolH2,&
                                  icoolCO,icoolH2O,icoolOH,icoolC2,icoolC2H,icoolC2H2,icoolHe,&
                                  icoolSiO,icoolCH4,icoolS,icoolTi,icoolN
 use chemistry_moments,      only:chemical_equilibrium_light
 use chemistry_condensation, only:network,ncols,iH2,iOH,iH2O,iCO,iCH4,iC2H,iC2H2,iSiO,iC2,&
                                  iaH,iaHe,iaC,iaO,iaN,iaSi,iaS,iaTi
 real, intent(in)    :: rho_cgs,dust_prop(:)
 real, intent(inout) :: T,mu,gamma
 real, intent(out)   :: abundi(:)
 real :: pC,pC2,pC2H,pC2H2,pH_tot,rho,abundance(ncols)

 abundi = 0.
 if (do_nucleation) then
    call chemical_equilibrium_light(rho_cgs,T,eps(iC)-dust_prop(idK3),pC,pC2,pC2H,pC2H2,mu,gamma,abundi)
 elseif (do_condensation) then
    T   = max(T,Tmol)
    rho = rho_cgs
    call network(T,rho,mu,gamma,wind_CO_ratio,dust_prop(ifol),dust_prop(ifpy),dust_prop(ifqu),&
                 dust_prop(ifir),dust_prop(ifsc),dust_prop(ifcarb),pH_tot,abundance)
    abundi(icoolH)    = abundance(iaH)
    abundi(icoolC)    = abundance(iaC)
    abundi(icoolO)    = abundance(iaO)
    abundi(icoolSi)   = abundance(iaSi)
    abundi(icoolH2)   = abundance(iH2)
    abundi(icoolCO)   = abundance(iCO)
    abundi(icoolH2O)  = abundance(iH2O)
    abundi(icoolOH)   = abundance(iOH)
    abundi(icoolC2)   = abundance(iC2)
    abundi(icoolC2H)  = abundance(iC2H)
    abundi(icoolC2H2) = abundance(iC2H2)
    abundi(icoolHe)   = abundance(iaHe)
    abundi(icoolSiO)  = abundance(iSiO)
    abundi(icoolCH4)  = abundance(iCH4)
    abundi(icoolS)    = abundance(iaS)
    abundi(icoolTi)   = abundance(iaTi)
    abundi(icoolN)    = abundance(iaN)
 endif

end subroutine get_gas_abundances

!-----------------------------------------------------------------------
!+
!  collisionnal cooling
!+
!-----------------------------------------------------------------------
subroutine cooling_dust_collision(T, Tdust, rho, K2, mu, Q_cgs, dlnQ_dlnT)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in)  :: T, Tdust, rho, K2, mu
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 real, parameter   :: f = 0.15, a0 = 1.28e-8
 real              :: A

 A = 2. * f * kboltz * a0**2/(mass_proton_cgs**2*mu) &
         * (1.05/1.54) * sqrt(2.*pi*kboltz/mass_proton_cgs) * 2.*K2 * rho
 Q_cgs = A * sqrt(T) * (Tdust-T)
 if (Q_cgs  >  1.d6) then
    print *, f, kboltz, a0, mass_proton_cgs, mu
    print *, mu, K2, rho, T, Tdust, A, Q_cgs
    stop 'cooling'
 else
    dlnQ_dlnT = 0.5+T/(Tdust-T+1.d-10)
 endif

end subroutine cooling_dust_collision

!-----------------------------------------------------------------------
!+
!  Woitke (2006 A&A) cooling term
!+
!-----------------------------------------------------------------------
subroutine cooling_radiative_relaxation(T, Tdust, kappa, Q_cgs, dlnQ_dlnT)

 use physcon, only:steboltz

 real, intent(in)  :: T, Tdust, kappa
 real, intent(out) :: Q_cgs, dlnQ_dlnT

 Q_cgs     = 4.*steboltz*(Tdust**4-T**4)*kappa
 dlnQ_dlnT = -4.*T**4/(Tdust**4-T**4+1.d-10)

end subroutine cooling_radiative_relaxation

!-----------------------------------------------------------------------
!+
!  Cooling due to electron excitation of neutral H (Spitzer 1978)
!+
!-----------------------------------------------------------------------
subroutine cooling_neutral_hydrogen(T, rho_cgs, Q_cgs, dlnQ_dlnT)

 use physcon, only:mass_proton_cgs

 real, intent(in)  :: T, rho_cgs
 real, intent(out) :: Q_cgs,dlnQ_dlnT

 real, parameter   :: f = 1.0d0
 real              :: ne,nH

 if (T > 3000. .and. T < 1.2e+04) then
    nH = rho_cgs/(1.4*mass_proton_cgs)
    ne = min(calc_eps_e(T),1.)*nH
    !the term 1/(1+sqrt(T)) comes from Cen (1992, ApjS, 78, 341)
    Q_cgs  = -f*7.3d-19*ne*nH*exp(-118400./T)/rho_cgs/(1.+sqrt(T/1.d5))
    dlnQ_dlnT = 118400./T+log(nH*calc_eps_e(1.001*T)/ne)/log(1.001) &
         - 0.5*sqrt(T/1.d5)/(1.+sqrt(T/1.d5))
 else
    Q_cgs = 0.
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_neutral_hydrogen

!-----------------------------------------------------------------------
!+
!  high temperatures cooling & heating due to recombination, metal ions,
!  thermal bremsstrahlung & Compton contribution (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
subroutine cooling_high_temp(T, rho_cgs, Q_cgs, dlnQ_dlnT)
 use physcon,        only: mass_proton_cgs
 real, intent(in)  :: T,rho_cgs
 real, intent(out) :: Q_cgs,dlnQ_dlnT

 real, parameter :: b1 = 1.57e-27, b2 = 1.25e-09, p = 1.2, q = 1.85
 real, parameter :: A = 1.28e-19, B = 1.71e-06, C = 3.02e-49
 real, parameter :: lambda = 2.4e-27, T_Compton = 2e+07
 real            :: mu, ne ! mean molecular weight & LTE electron density

 if (T > 1.1d4) then
    ! solve Saha equations for H, H2 and He to get the mean molecular weight
    call nelectron_mu(T, rho_cgs, 0., 0., ne, mu)
    ! Mathews & Doane 1990 (eq. 1)
    Q_cgs = (A * T**(-0.8) * max(0., 1. - B * T) - b1 * T**p / (1. + b2 * T**q) &
         - lambda * T**(1./2.) + C * (T_Compton - T) / rho_cgs) &
         * rho_cgs / (mu * mass_proton_cgs)**2
    ! could compute analytical formula but not needed for implicit cooling
    dlnQ_dlnT = 0.
 else
    Q_cgs = 0.
    dlnQ_dlnT = 0.
 endif

end subroutine cooling_high_temp


!-------------------------------------------------------------------------
!+
!  CO rotational cooling using the fit of Ceulemans et al. (1996)
!+
!-------------------------------------------------------------------------
subroutine rotational_CO_cooling_C(T, rho_cgs, CO_ab, div_v, Q_CO, dlnQ_dlnT)
    use dust_formation, only:mass_per_H
   real, intent(in)  :: T, rho_cgs, CO_ab, div_v
    real, intent(out) :: Q_CO, dlnQ_dlnT

    real, parameter :: a = -1.74249389d1
    real, dimension(3), parameter :: b = [1.08678135, -6.83716540d-2, 3.08211028d-2]
    real, dimension(4), parameter :: c = [-6.13253761, 1.01649680, -5.32517202d-2, 9.04689294d-4]
    real, parameter :: d = 9.61193214d-1
    real, dimension(2), parameter :: e = [2.23296121d-1, -6.30372565d-3]
    real :: nH2, nCO

    real :: b_terms, c_terms, d_terms, e_terms

    nH2 = rho_cgs / mass_per_H * 0.5 * 1e6 ! Assuming H2 is the dominant species, converting to SI units
    nCO = rho_cgs / mass_per_H * CO_ab * 1e6

    b_terms = b(1)*log10(T) + b(2)*log10(T)**2 + b(3)*log10(T)**3
    c_terms = c(1)*log10(nH2) + c(2)*log10(nH2)**2 + c(3)*log10(nH2)**3 + c(4)*log10(nH2)**4
    d_terms = d*log10(CO_ab)
    e_terms = e(1)*log10(nCO/abs(div_v)) + e(2)*log10(nCO/abs(div_v))**2

    Q_CO = -10.**(a + b_terms + c_terms + d_terms + e_terms) * 1.d1 ! Convert from SI to cgs units (erg/s)
    dlnQ_dlnT = 0.0  ! For now

end subroutine rotational_CO_cooling_C


!-------------------------------------------------------------------------
!+
!  CO rotational cooling using the fit of Whitworth & Jaffa (2018)
!+
!-------------------------------------------------------------------------
subroutine rotational_CO_cooling_WJ(T, rho_cgs, CO_ab, div_v_cgs, Q_CO, dlnQ_dlnT)
    use dust_formation, only:mass_per_H
    real, intent(in)  :: T, rho_cgs, CO_ab, div_v_cgs
    real, intent(out) :: Q_CO, dlnQ_dlnT

    real :: nH2, nCO
    real :: Lambda_TOT
    real, parameter :: KM_S_PC_TO_S = 1.0d5 / 3.0856775814913673d18  ! 1 km/s/pc in s^-1 (cgs)
    real :: div_v_kms_pc, Lambda_LO_per_nCO, Lambda_HI_per_nCO, beta, Lambda_TOT_per_nCO

    nH2 = rho_cgs / mass_per_H * 0.5  ! Assuming H2 is the dominant species
    nCO = rho_cgs / mass_per_H * CO_ab

    div_v_kms_pc = abs(div_v_cgs) / KM_S_PC_TO_S  ! convert s^-1 -> km/s/pc

    Lambda_LO_per_nCO = 2.16d-27 * nH2 * T**1.5
    Lambda_HI_per_nCO = 2.21d-28 / (CO_ab / div_v_kms_pc) / nH2 * T**4

    beta = 1.23 * nH2**0.0533 * T**0.164
    Lambda_TOT_per_nCO = (Lambda_LO_per_nCO**(-1.0 / beta)    &
                         + Lambda_HI_per_nCO**(-1.0 / beta))**(-beta)

    Lambda_TOT = Lambda_TOT_per_nCO * nCO

    Q_CO = -Lambda_TOT/rho_cgs  ! Cooling rate is negative, return in cgs
    dlnQ_dlnT = 0.0  ! For now

end subroutine rotational_CO_cooling_WJ

!-----------------------------------------------------------------------
!+
! CO rotational cooling using the analytical expression from
! McKee et al. (1982), Eq. 5.5
!+
!-----------------------------------------------------------------------
subroutine rotational_CO_cooling_McKee(T, rho_cgs, CO_ab, Q_CO, dlnQ_dlnT)
 use dust_formation, only:mass_per_H

 real, intent(in)  :: T, rho_cgs, CO_ab
 real, intent(out) :: Q_CO, dlnQ_dlnT

 real :: ngas, ncrit

 ngas = rho_cgs / mass_per_H
 ncrit = 3.3d6 * (T / 1000.0)**0.75

 if (ngas > ncrit) then
    Q_CO = 8.3d-21 * (T / 1000.0)**2 * CO_ab/3.7d-4 * ngas
    dlnQ_dlnT = 0.0
 else
    Q_CO = 2.5d-27 * (T / 1000.0)**(5./4.) * CO_ab/3.7d-4 * ngas**2
    dlnQ_dlnT = 0.0
 endif

end subroutine rotational_CO_cooling_McKee
!-----------------------------------------------------------------------
!+
!  compute electron equilibrium abundance per nH atom (Palla et al 1983)
!+
!-----------------------------------------------------------------------
real function calc_eps_e(T)

 real, intent(in) :: T

 real             :: k1, k2, k3, k8, k9, p, q

 k1 = 1.88d-10 / T**6.44e-1
 k2 = 1.83d-18 * T
 k3 = 1.35d-9
 k8 = 5.80d-11 * sqrt(T) * exp(-1.58d5/T)
 k9 = 1.7d-4 * k8
 p  = .5*k8/k9
 q  = k1*(k2+k3)/(k3*k9)
 calc_eps_e = min(1.,(p + sqrt(q+p**2))/q) !must be <= 1

end function calc_eps_e

!-----------------------------------------------------------------------
!+
!  cooling functions with analytical solutions (for analysis)
!+
!-----------------------------------------------------------------------
subroutine testing_cooling_functions(ifunct, T, Q, dlnQ_dlnT)

 integer, intent(in)  :: ifunct
 real,    intent(in)  :: T
 real,    intent(out) :: Q,dlnQ_dlnT

 select case(ifunct)
 case (0)
    !test1 : du/dt = cst --> linear decrease in time
    Q = -1e13
    dlnQ_dlnT = 0.
 case(1)
    !test2 : du/dt = -a*u --> exponential decrease in time
    Q = -1e7*T
    dlnQ_dlnT = 1.
 case(3)
    !test3 : du/dt = -a*u**3 --> powerlaw decrease in time**(-1/2)
    Q = -1e-5*T**3
    dlnQ_dlnT = 3.
 case(-3)
    !test4 : du/dt = -a*u**-3 --> powerlaw decrease in time**(1/4)
    Q = -1e20/T**3
    dlnQ_dlnT = -3.
 case default
    Q = 0.
    dlnQ_dlnT = 0.
 end select

end subroutine testing_cooling_functions

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute LTE electron density from SAHA equations
!                      (following D'Angelo & Bodenheimer 2013)
!+
!-----------------------------------------------------------------------
subroutine nelectron_mu(T_gas, rho_gas, nH, nHe, n_e, mu)

 use physcon, only:kboltz, mass_proton_cgs, mass_electron_cgs, planckhbar, pi

 real, intent(in)  :: T_gas, rho_gas, nH, nHe
 real, intent(out) :: n_e
 real, intent(out), optional :: mu

 real, parameter  :: H2_diss = 7.178d-12    !  4.48 eV in erg
 real, parameter  :: H_ion   = 2.179d-11    ! 13.60 eV in erg
 real, parameter  :: He_ion  = 3.940d-11    ! 24.59 eV in erg
 real, parameter  :: He2_ion = 8.720d-11    ! 54.42 eV in erg
 real             :: KH, KH2, xx, yy, KHe, KHe2, z1, z2, cst

 cst = mass_proton_cgs/rho_gas*sqrt(mass_electron_cgs*kboltz*T_gas/(2.*pi*planckhbar**2))**3
 if (T_gas > 1.d5) then
    ! all hydrogen is ionized
    xx = 1.
 else
    KH   = cst/xH * exp(-H_ion /(kboltz*T_gas))
    ! solution to quadratic SAHA equations (Eq. 16 in D'Angelo et al 2013)
    xx   = 0.5 * (-KH + sqrt(KH**2+4.*KH))
 endif

 if (T_gas > 1.d4) then
    ! all H2 has been dissociated
    yy = 1.
 else
    KH2  = 0.5*cst/xH * sqrt(0.5*mass_proton_cgs/mass_electron_cgs)**3 * exp(-H2_diss/(kboltz*T_gas))
    ! solution to quadratic SAHA equations (Eq. 15 in D'Angelo et al 2013)
    yy   = 0.5 * (-KH2 + sqrt(KH2**2+4.*KH2))
 endif

 if (T_gas > 4.d5) then
    ! all helium has been ionized twice
    z1 = 1.
    z2 = 1.
 else
    KHe    = 4.*cst * exp(-He_ion/(kboltz*T_gas))
    KHe2   =    cst * exp(-He2_ion/(kboltz*T_gas))
    ! solution to quadratic SAHA equations (Eq. 17 in D'Angelo et al 2013)
    z1     = (2./XHe) * (-KHe-xH + sqrt((KHe+xH)**2+KHe*xHe))
    ! solution to quadratic SAHA equations (Eq. 18 in D'Angelo et al 2013)
    z2     = (2./xHe) * (-KHe2-xH-xHe/4. + sqrt((KHe2+xH+xHe/4.)**2+KHe2*xHe))
 endif

 n_e       = xx * nH + z1*(1.+z2) * nHe
 if (present(mu)) then
    ! mean molecular weight in units of proton mass
    mu        = 4./(2.*xH*(1.+yy+2.*xx*yy)+xHe*(1+z1+z1*z2))
 endif

end subroutine nelectron_mu

subroutine rad_temp(Tref, Trad, xi, yi, zi, r_in)
 use part, only:xyzmh_ptmass,iReff
 real, intent(in)  :: Tref
 real, intent(out) :: Trad
 real, intent(in), optional  :: xi, yi, zi
 real, intent(in), optional :: r_in
 real :: W, Rstar, r

!  Rstar = xyzmh_ptmass(iReff,1)
!BAD !!!!!!!!!!!!!!!!!!! Rstar = sqrt(L/(4.*pi*sigma*Teff**4))
 Rstar = 0.91 ! Radius in AU, since the input radius is actually the wind injection radius
 if (present(r_in)) then
    r = r_in
 elseif (present(xi) .and. present(yi) .and. present(zi)) then
    r = sqrt((xi-xyzmh_ptmass(1,1))**2 + (yi-xyzmh_ptmass(2,1))**2 + (zi-xyzmh_ptmass(3,1))**2)
 else
    print*, 'Error: either r_in or (xi, yi, zi) must be provided.'
    stop
 endif
 W = 0.5*( 1. - sqrt( 1 - (Rstar/r)**2 ) )
 Trad = Tref * W**0.20    ! p=1 for carbon dust

end subroutine rad_temp

subroutine radiative_heating(Trad, Tg, rho_cgs, Q_radHeat, dlnQ_radHeat)
 use physcon, only:steboltz
 real, intent(in)  :: Trad, Tg, rho_cgs
 real, intent(out) :: Q_radHeat, dlnQ_radHeat
 real, parameter   :: kappa_gas = 2.d-4      ! in cgs, from Woitke 2006, A&A, 452, 537–549

 Q_radHeat = 4*steboltz*kappa_gas*(Trad**4-Tg**4)
 dlnQ_radHeat = 0.

!  print*, 'Radiative heating: ', Q_radHeat, 'T rad: ', Trad, 'Tg: ', Tg, 'rho_cgs: ', rho_cgs

end subroutine radiative_heating


!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute mean thermal speed of molecules
!+
!-----------------------------------------------------------------------
real function v_th(T_gas,mu)

 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, mu

 v_th = sqrt((3.*kboltz*T_gas)/(mu*mass_proton_cgs))

end function v_th

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute fraction of gas that has speeds lower than v_crit
!                      from the cumulative distribution function of the
!                      Maxwell-Boltzmann distribution
! doi : 10.4236/ijaa.2020.103010
!-----------------------------------------------------------------------
real function MaxBol_cumul(T_gas, mu,  v_crit)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in) :: T_gas, mu, v_crit

 real             :: a

 a            = sqrt(2.*kboltz*T_gas/(mu*mass_proton_cgs))
 MaxBol_cumul = erf(v_crit/a) - 2./sqrt(pi) * v_crit/a *exp(-(v_crit/a)**2)

end function MaxBol_cumul

!-----------------------------------------------------------------------
!+
!  ADDITIONAL PHYSICS: compute dust number density from dust-to-gas mass ratio,
!                      mean grain size a, and specific density of the grain
!+
!-----------------------------------------------------------------------
real function n_dust(rho_gas, d2g, a, rho_grain)

 use physcon, only:pi

 real, intent(in) :: rho_gas,d2g,a,rho_grain

 n_dust = ( rho_gas*d2g ) / ( (4./3.)*pi*a**3.*rho_grain )

end function n_dust

!=======================================================================
!=======================================================================
!=======================================================================
!\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\
!
!  Cooling functions    **** ALL IN cgs  ****
!
!\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\/\
!=======================================================================
!=======================================================================
!=======================================================================

!-----------------------------------------------------------------------
!+
!  DUST:  Full contact cooling (Bowen 1988)
!+
!-----------------------------------------------------------------------
real function cool_dust_full_contact(T_gas, rho_gas, mu, T_dust, kappa_dust)

 use physcon, only:Rg

 real, intent(in) :: T_gas, rho_gas, mu
 real, intent(in) :: T_dust, kappa_dust

 if (kappa_dust > kappa_dust_min) then
    cool_dust_full_contact = (3.*Rg)/(2.*mu*bowen_Cprime)*rho_gas*(T_gas-T_dust)
 else
    cool_dust_full_contact = 0.0
 endif
end function cool_dust_full_contact

!-----------------------------------------------------------------------
!+
!  DUST: Discrete contact cooling (Hollenbach & McKee 1979)
!+
!-----------------------------------------------------------------------
real function cool_dust_discrete_contact(T_gas, rho_gas, mu, T_dust, d2g, a, rho_grain, kappa_dust)

 use physcon, only:kboltz, mass_proton_cgs, pi

 real, intent(in) :: T_gas, rho_gas, mu
 real, intent(in) :: T_dust, d2g, a, rho_grain, kappa_dust

 real, parameter   :: alpha = 0.33  ! See Burke & Hollenbach 1983
 real              :: n_gas, sigma_dust

 if (kappa_dust > kappa_dust_min) then
    sigma_dust                 = 2.*pi*a**2
    n_gas                      = rho_gas/(mu*mass_proton_cgs)
    cool_dust_discrete_contact = alpha*n_gas*n_dust(rho_gas,d2g,a,rho_grain)*sigma_dust*v_th(T_gas,mu)*kboltz*(T_gas-T_dust)
 else
    cool_dust_discrete_contact = 0.0
 endif
end function cool_dust_discrete_contact

!-----------------------------------------------------------------------
!+
!  DUST: Radiative cooling (Woitke 2006) - DO NOT USE, PHYSICALLY INCORRECT
!+
!-----------------------------------------------------------------------
real function cool_dust_radiation(T_gas, kappa_gas, T_dust, kappa_dust)

 use physcon, only:steboltz

 real, intent(in) :: T_gas, kappa_gas
 real, intent(in) :: T_dust, kappa_dust

 if (kappa_dust > kappa_dust_min) then
    cool_dust_radiation = 4.*steboltz*(kappa_gas*T_gas**4-kappa_dust*T_dust**4)
 else
    cool_dust_radiation = 0.0
 endif
end function cool_dust_radiation

!-----------------------------------------------------------------------
!+
!  DUST: Friction heating caused by dust-drift through gas (Golreich & Scoville 1976)
!+
!-----------------------------------------------------------------------
real function heat_dust_friction(rho_gas, v_drift, d2g, a, rho_grain, kappa_dust)
 use physcon, only:pi
 real, intent(in) :: rho_gas
 real, intent(in) :: v_drift, d2g, a, rho_grain, kappa_dust

 real              :: sigma_dust
 real, parameter   :: alpha = 0.33                            ! see Burke & Hollenbach 1983

 ! Warning, alpha depends on the type of dust
 if (kappa_dust > kappa_dust_min) then
    sigma_dust         = 2.*pi*a**2
    heat_dust_friction = n_dust(rho_gas,d2g,a,rho_grain)*sigma_dust*v_drift*alpha*0.5*rho_gas*v_drift**2
 else
    heat_dust_friction = 0.0
 endif

end function heat_dust_friction

!-----------------------------------------------------------------------
!+
!  DUST: photovoltaic heating by soft UV field (Weingartner & Draine 2001)
!+
!-----------------------------------------------------------------------
real function heat_dust_photovoltaic_soft(T_gas, rho_gas, mu, nH, nHe, kappa_dust)

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real, intent(in) :: kappa_dust

 real              :: x,n_e
 real, parameter   :: G=1.68 ! ratio of true background UV field to Habing field
 real, parameter   :: C0=5.45, C1=2.50, C2=0.00945, C3=0.01453, C4=0.147, C5=0.623, C6=0.511 ! see Table 2 in Weingartner & Draine 2001, last line

 if (kappa_dust > kappa_dust_min) then
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    x = G*sqrt(T_gas)/n_e
    heat_dust_photovoltaic_soft = 1.d-26*G*nH*(C0+C1*T_gas**C4)/(1.+C2*x**C5*(1.+C3*x**C6))
 else
    heat_dust_photovoltaic_soft = 0.0
 endif

end function heat_dust_photovoltaic_soft

!-----------------------------------------------------------------------
!+
!  DUST: photovoltaic heating by hard UV field (Inoue & Kamaya 2010)
!+
!-----------------------------------------------------------------------
real function heat_dust_photovoltaic_hard(T_gas, nH, d2g, kappa_dust, JL)

 real, intent(in) :: T_gas, nH
 real, intent(in) :: d2g, kappa_dust
 real, intent(in) :: JL       ! mean intensity of background UV radiation at hydrogen Lyman limit (91.2 nm)

 if (kappa_dust > kappa_dust_min) then
    heat_dust_photovoltaic_hard = 1.2d-34*(d2g   /1.d-4) &
                                         *(nH   /1.d-5 )**(4. /3.) &
                                         *(T_gas/1.d4  )**(-1./6.) &
                                         *(JL   /1.d-21)**(2. /3.)
 else
    heat_dust_photovoltaic_hard = 0.0
 endif

end function heat_dust_photovoltaic_hard

!-----------------------------------------------------------------------
!+
!  PARTICLE: Coulomb cooling via electron scattering (Weingartner & Draine 2001)
!+
!-----------------------------------------------------------------------
real function cool_coulomb(T_gas, rho_gas, mu, nH, nHe)

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe

 real              :: x, n_e
 real, parameter   :: G=1.68 ! ratio of true background UV field to Habing field
 real, parameter   :: D0=0.4255, D1=2.457, D2=-6.404, D3=1.513, D4=0.05343 ! see Table 3 in Weingartner & Draine 2001, last line

 if (T_gas > 1000.) then !. .and. T_gas < 1.e4) then
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    x  = log(G*sqrt(T_gas)/n_e)
    cool_coulomb = 1.d-28*n_e*nH*T_gas**(D0+D1/x)*exp(D2+D3*x-D4*x**2)
 else
    cool_coulomb = 0.0
 endif

end function cool_coulomb

!-----------------------------------------------------------------------
!+
!  PARTICLE: Cosmic ray heating (Jonkheid et al. 2004)
!+
!-----------------------------------------------------------------------
real function heat_CosmicRays(nH, nH2)

 real, intent(in) :: nH, nH2
 real, parameter  :: Rcr = 5.0d-17  !cosmic ray ionisation rate [s^-1]

 heat_CosmicRays = Rcr*(5.5d-12*nH+2.5d-11*nH2)

end function heat_CosmicRays

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to electron excitation of neutral H (Spitzer 1978, Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_HI(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas,n_e

 ! all hydrogen atomic, so nH = n_gas
 ! Dalgarno & McCray (1972) provide data starting at 3000K
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 3000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_HI = 7.3d-19*n_e*n_gas/(1.+sqrt(T_gas/1.d5))*exp(-118400./T_gas)
 else
    cool_HI = 0.0
 endif

end function cool_HI

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to collisional ionisation of neutral H (Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_H_ionisation(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas, n_e

 ! all hydrogen atomic, so nH = n_gas
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 4000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_H_ionisation = 1.27d-21*n_e*n_gas*sqrt(T_gas)/(1.+sqrt(T_gas/1.d5))*exp(-157809./T_gas)
 else
    cool_H_ionisation = 0.0
 endif

end function cool_H_ionisation

!-----------------------------------------------------------------------
!+
!  ATOMIC: Cooling due to collisional ionisation of neutral He (Black 1982, Cen 1992)
!+
!-----------------------------------------------------------------------
real function cool_He_ionisation(T_gas, rho_gas, mu, nH, nHe)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nHe
 real              :: n_gas, n_e

 ! all hydrogen atomic, so nH = n_gas
 ! (1+sqrt(T_gas/1.d5))**(-1) correction factor added by Cen 1992
 if (T_gas > 4000.) then
    n_gas   = rho_gas/(mu*mass_proton_cgs)
    !nH      = XH*n_gas
    call nelectron_mu(T_gas, rho_gas, nH, nHe, n_e)
    cool_He_ionisation = 9.38d-22*n_e*nHe*sqrt(T_gas)*(1+sqrt(T_gas/1.d5))**(-1)*exp(-285335./T_gas)
 else
    cool_He_ionisation = 0.0
 endif

end function cool_He_ionisation

!-----------------------------------------------------------------------
!+
!  CHEMICAL: Cooling due to ro-vibrational excitation of H2 (Lepp & Shull 1983)
!            (Smith & Rosen, 2003, MNRAS, 339)
!+
!-----------------------------------------------------------------------
real function cool_H2_rovib(T_gas, nH, nH2)

 real, intent(in) :: T_gas, nH, nH2
 real              :: kH_01, kH2_01
 real              :: Lvh, Lvl, Lrh, Lrl
 real              :: x, Qn

 if (T_gas < 1635.) then
    kH_01 = 1.4d-13*exp((T_gas/125.)-(T_gas/577.)**2)
 else
    kH_01 = 1.0d-12*sqrt(T_gas)*exp(-1000./T_gas)
 endif
 kH2_01 = 1.45d-12*sqrt(T_gas)*exp(-28728./(T_gas+1190.))
 Lvh    = 1.1d-18*exp(-6744./T_gas)
 Lvl    = 8.18d-13*(nH*kH_01+nH2*kH2_01)*exp(-6840./T_gas)

 x   = log10(T_gas/1.0d4)
 if (T_gas < 1087.) then
    Lrh = 10.**(-19.24+0.474*x-1.247*x**2)
 else
    Lrh = 3.9d-19*exp(-6118./T_gas)
 endif

 Qn = nH2**0.77+1.2*nH**0.77
 if (T_gas > 4031.) then
    Lrl = 10.**(-22.9-0.553*x-1.148*x**2)*Qn
 else
    Lrl = 1.38d-22*exp(-9243./T_gas)*Qn
 endif

 ! L/(1+L/Ll) written as L*Ll/(L+Ll), to avoid 0/0 when both rates underflow at low T
 cool_H2_rovib = nH2*( harmonic_rate(Lvh,Lvl) + harmonic_rate(Lrh,Lrl) )

end function cool_H2_rovib

!-----------------------------------------------------------------------
!+
!  combine a high-density (Lh) and a low-density (Ll) rate as
!  Lh/(1+Lh/Ll) = Lh*Ll/(Lh+Ll), which is zero when both rates vanish
!+
!-----------------------------------------------------------------------
pure real function harmonic_rate(Lh,Ll)
 real, intent(in) :: Lh,Ll

 if (Lh+Ll > 0.) then
    harmonic_rate = Lh*Ll/(Lh+Ll)
 else
    harmonic_rate = 0.
 endif

end function harmonic_rate

!-----------------------------------------------------------------------
!+
!  CHEMICAL: H2 dissociation cooling (Shapiro & Kang 1987, Smith & Rosen 2003)
!+
!-----------------------------------------------------------------------
real function cool_H2_dissociation(T_gas, rho_gas, mu, nH, nH2)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2

 real              :: n_gas
 real              :: x, n1, n2, beta
 real              :: kD_H, kD_H2

 n_gas = rho_gas/(mu*mass_proton_cgs)
 x     = log10(T_gas/1.0d4)
 n1    = 10.**(4.0   -0.416*x -0.327*x**2)
 n2    = 10.**(4.845 -1.3*x   +1.62*x**2)
 beta  = 1./(1.+n_gas*(2.*nH2/n_gas*((1./n2)-(1./n1))+1./n1))
 ! (a*exp(-b/T))**beta written as a**beta*exp(-b*beta/T), to avoid 0**beta at low T
 kD_H  = 1.2d-9*0.0933**beta*exp(-(52400.+17950.*beta)/T_gas)
 kD_H2 = 1.3d-9*0.0908**beta*exp(-(53300.+16200.*beta)/T_gas)

 cool_H2_dissociation = 7.18d-12*(nH2**2*kD_H2+nH*nH2*kD_H)

end function cool_H2_dissociation

!-----------------------------------------------------------------------
!+
!  CHEMICAL: H2 recombination heating (Hollenbach & Mckee 1979)
!            for an overview, see Wakelam et al. 2017, Smith & Rosen 2003
!+
!-----------------------------------------------------------------------
real function heat_H2_recombination(T_gas, rho_gas, mu, nH, nH2, T_dust)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, T_dust

 real              :: n_gas
 real              :: x, n1, n2, beta
 real              :: xi, fa, k_rec

 n_gas  = rho_gas/(mu*mass_proton_cgs)
 x      = log10(T_gas/1.0d4)
 n1     = 10.**(4.0   -0.416*x -0.327*x**2)
 n2     = 10.**(4.845 -1.3*x   +1.62*x**2)
 beta   = 1./(1.+n_gas*(2.*nH2/n_gas*((1./n2)-(1./n1))+1./n1))
 xi     = 7.18d-12*n_gas*nH*(1.-beta)

 fa     = 1./(1.+1.d4*exp(-600./T_dust))    ! eq 3.4
 k_rec  = 3.d-18*(sqrt(T_gas)*fa)/(1.+0.04*sqrt(T_gas+T_dust)+2.d-3*T_gas+8.d-6*T_gas**2) ! eq 3.8

 heat_H2_recombination = k_rec*xi

end function heat_H2_recombination

!-----------------------------------------------------------------------
!+
!  RADIATIVE: optically thin CO ro-vibrational cooling (Hollenbach & McKee 1979, McKee et al. 1982)
!+
!-----------------------------------------------------------------------
real function cool_CO_rovib(T_gas, rho_gas, mu, nH, nH2, nCO)

 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nCO

 real              :: Qrot, QvibH2, QvibH
 real              :: n_gas, n_crit, sigma
 real              :: v_crit, nfCO

! CO bond dissociation energy = 11.11 eV = 1.78e-11 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy CO

 if (T_gas > 3000. .or. T_gas < 250.) then
    cool_CO_rovib = 0.
    return
 endif
 v_crit = sqrt( 2.*1.78d-11/(mu*mass_proton_cgs) )  ! kinetic energy
 nfCO   = MaxBol_cumul(T_gas, mu,  v_crit) * nCO

 n_gas  = rho_gas/(mu*mass_proton_cgs)
 n_crit = 3.3d6*(T_gas/1000.)**0.75      !McKee et al. 1982 eq. 5.3
 sigma  = 3.d-16*(T_gas/1000.)**(-0.25)  !McKee et al. 1982 eq. 5.4
 !v_th = sqrt((8.*kboltz*T_gas)/(pi*mH2_cgs)) !3.1
 Qrot   = 0.5*n_gas*nfCO*kboltz*T_gas*sigma*v_th(T_gas, mu) / (1. + (n_gas/n_crit) + 1.5*sqrt(n_gas/n_crit))
!McKee et al. 1982 eq. 5.2

 QvibH2 = 1.83d-26*nH2*nfCO*T_gas*exp(-3080./T_gas)*exp(-68./(T_gas**(1./3.)))  !Smith & Rosen
 QvibH  = 1.28d-24*nH *nfCO*sqrt(T_gas)*exp(-3080./T_gas)*exp(-(2000./T_gas)**3.43) !Smith & Rosen

 cool_CO_rovib = Qrot+QvibH+QvibH2

end function cool_CO_rovib

!-----------------------------------------------------------------------
!+
!  RADIATIVE: H20 ro-vibrational cooling (Hollenbach & McKee 1989, Neufeld & Kaufman 1993)
!+
!-----------------------------------------------------------------------
real function cool_H2O_rovib(T_gas, rho_gas, mu, nH, nH2, nH2O)

 use physcon, only:mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nH, nH2, nH2O

 real              :: Qrot, QvibH2, QvibH
 real              :: alpha, lambdaH2O
 real              :: v_crit, nfH2O

! Binding energy of singular O-H bond = 5.151 eV = 8.25e-12 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy H2O

 v_crit = sqrt( 2.*8.25d-12/(mu*mass_proton_cgs) )  ! kinetic energy
 nfH2O  = MaxBol_cumul(T_gas, mu,  v_crit) * nH2O

 alpha     = 1.35 - 0.3*log10(T_gas/1000.)          ! Neufeld & Kaufmann 1993
 lambdaH2O = 1.32d-23*(T_gas/1000.)**alpha
 Qrot      = (nH2+1.39*nH)*nfH2O*LambdaH2O

 QvibH2    = 1.03d-26*nH2*nfH2O*T_gas*exp(-2352./T_gas)*exp(-47.5/(T_gas**(1./3.)))            !Hollenbach & McKee 1989 eq 2.14b
 QvibH     = 7.40d-27*nH *nfH2O*lambdaH2O*T_gas*exp(-2352./T_gas)*exp(-34.5/(T_gas**(1./3.)))  !Hollenbach & McKee 1989 eq 2.14a

 cool_H2O_rovib = Qrot+QvibH+QvibH2

end function cool_H2O_rovib

!-----------------------------------------------------------------------
!+
!  RADIATIVE: OH rotational cooling (Hollenbach & McKee 1979, McKee et al. 1982)
!+
!-----------------------------------------------------------------------
real function cool_OH_rot(T_gas, rho_gas, mu, nOH)
 use physcon, only:kboltz, mass_proton_cgs

 real, intent(in) :: T_gas, rho_gas, mu, nOH

 real              :: n_gas
 real              :: sigma, n_crit
 real              :: v_crit, nfOH

! Binding energy of singular O-H bond = 5.151 eV = 8.25e-12 erg
! use cumulative distribution of Maxwell-Boltzmann
! to account for collisions that destroy OH

 v_crit = sqrt( 2.*8.25d-12/(mu*mass_proton_cgs) )  ! kinetic energy
 nfOH   = MaxBol_cumul(T_gas, mu,  v_crit) * nOH

 n_gas     = rho_gas/(mu*mass_proton_cgs)
 sigma     = 2.0d-16
 !n_crit    = 1.33d7*sqrt(T_gas)
 n_crit    = 1.5d10*sqrt(T_gas/1000.) !table 3 Hollenbach & McKee 1989

 cool_OH_rot = n_gas*nfOH*(kboltz*T_gas*sigma*v_th(T_gas, mu)) / (1 + n_gas/n_crit + 1.5*sqrt(n_gas/n_crit))  !McKee et al. 1982 eq. 5.2

end function cool_OH_rot

!-----------------------------------------------------------------------
!+
!  RADIATIVE: heating due to recombination (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function heat_recombination(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: A = 1.28e-19, B = 1.71e-06

 if (T_gas > 1e+04) then
    heat_recombination = A * T_gas**(-0.8) * max(0., 1. - B * T_gas) ! Mathews & Doane 1990 eq. (1)
 else
    heat_recombination = 0.0
 endif

end function heat_recombination

!-----------------------------------------------------------------------
!+
!  RADIATIVE: radiative cooling & heating (Raymond et al. 1976, Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function cool_metal_ions(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: b1 = 1.53e-27, b2 = 1.25e-9, p = 1.2, q = 1.85

 if (T_gas > 1e+04) then
    cool_metal_ions = b1 * T_gas**p / (1. + b2 * T_gas**q) ! Mathews & Doane 1990 eq. (1)
 else
    cool_metal_ions = 0.0
 endif

end function cool_metal_ions

!-----------------------------------------------------------------------
!+
!  RADIATIVE: cooling due to thermal bremsstrahlung (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function cool_thermal_bremsstrahlung(T_gas)

 real, intent(in) :: T_gas
 real, parameter :: lambda = 2.4e-27

 if (T_gas > 1e+04) then
    cool_thermal_bremsstrahlung = lambda * sqrt(T_gas) ! Mathews & Doane 1990 eq. (1)
 else
    cool_thermal_bremsstrahlung = 0.0
 endif

end function cool_thermal_bremsstrahlung

!-----------------------------------------------------------------------
!+
!  RADIATIVE: Compton heating (Mathews & Doane 1990)
!+
!-----------------------------------------------------------------------
real function heat_Compton(T_gas, rho_gas)

 real, intent(in) :: T_gas, rho_gas
 real, parameter :: C = 3.02e-49, T_Compton = 2e+07

 if (T_gas > 1e+04) then
    heat_Compton = C * (T_Compton - T_gas) / rho_gas ! Mathews & Doane 1990 eq. (1)
 else
    heat_Compton = 0.0
 endif

end function heat_Compton

end module cooling_functions
