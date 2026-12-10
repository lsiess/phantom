!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module dust_moments
!
! Dust formation using the theory of moments
!
! :References: Gail & Sedlmayr textbook Physics and chemistry of Circumstellar dust shells
!              Siess +, 2202, A&A, 667, 75
!
! :Owner: Lionel Siess
!
! :Runtime parameters: None
!
! :Dependencies: chemistry_moments, dust_formation, eos, part, physcon,
!   units
!

 use physcon, only:kboltz,pi,atomic_mass_unit,mass_proton_cgs,patm

 implicit none

 public :: evolve_moments,evolve_chem,calc_nucleation

 real, public, parameter :: Scrit = 2. ! Critical saturation ratio

 private
 real, parameter :: vfactor = sqrt(kboltz/(2.*pi*atomic_mass_unit*12.01))
 !real, parameter :: vfactor = sqrt(kboltz/(8.*pi*atomic_mass_unit*12.01))

contains

!-----------------------------------------------------------------------
!
!  set particle dust properties (particle's call)
!
!-----------------------------------------------------------------------
subroutine evolve_moments(dtsph, xyzh, u, JKmuS, Tdust, rho)
 use units,  only:utime,unit_density
 use eos,    only:ieos,get_temperature
 use part,   only:idK3,idmu,idgamma,idkappa
 use dust_formation, only:calc_kappa_dust

 real,    intent(in) :: dtsph,Tdust,rho,u,xyzh(4)
 real,    intent(inout) :: JKmuS(:)

 real :: dt_cgs, T, rho_cgs, vxyzui(4)

 dt_cgs    = dtsph* utime
 rho_cgs   = rho*unit_density
 vxyzui(4) = u
 T         = get_temperature(ieos,xyzh,rho,vxyzui,gammai=JKmuS(idgamma),mui=JKmuS(idmu))
 call evolve_chem(dt_cgs, T, rho_cgs, JKmuS)
 JKmuS(idkappa)     = calc_kappa_dust(JKmuS(idK3), Tdust, rho_cgs)

end subroutine evolve_moments

!-----------------------------------------------------------------------
!
!  evolve the chemistry and moments
!
!-----------------------------------------------------------------------
subroutine evolve_chem(dt, T, rho_cgs, JKmuS)
!all quantities in cgs

 use dust_formation,    only:mass_per_H,iC,iOx,eps,iHe,Tmol
 use chemistry_moments, only:psat_C,chemical_equilibrium_light
 use part,              only:idJstar,idK0,idK1,idK2,idK3,idmu,idgamma,idsat
 use eos,               only:ieos
 use dim,               only:nabn_AGB
 real, intent(in)    :: dt, rho_cgs
 real, intent(inout) :: T, JKmuS(:)

 real :: pC, pC2, pC2H, pC2H2, nH_tot, epsC
 real :: JstarS, taustar, taugr, S, adot, v1
 real :: Jstar_new, K_new(0:3)
 real :: nH, nH2

 nH_tot = rho_cgs/mass_per_H
 epsC   = eps(iC) - JKmuS(idK3)
 pC2H   = 0.
 if (epsC < 0.) then
    print *,'eps(C) =',eps(iC),', K3=',JKmuS(idK3),', epsC=',epsC,', T=',T,' rho=',rho_cgs
    print *,'JKmuS=',JKmuS
    stop '[S-dust_formation] epsC < 0!'
 endif
 if (T > Tmol) then
    call chemical_equilibrium_light(rho_cgs,T,epsC,pC,pC2,pC2H,pC2H2,JKmuS(idmu),JKmuS(idgamma))
    S = pC/psat_C(T)
    if (S > Scrit) then
       call calc_nucleation(T,pC,pC2,0.0,pC2H,pC2H2,S,JstarS,taustar,taugr)
       JstarS = JstarS/ nH_tot
       call evol_K(JKmuS(idJstar),JKmuS(idK0:idK3),JstarS,taustar,taugr,dt,Jstar_new,K_new)
    else
       if (T > 1.d4) then
          Jstar_new = 0.0
          K_new(0:3) = 0.0 ! Instantaneous evaporation of dust at high temperature, to avoid numerical problems
       elseif (any(JKmuS(idK0:idK3) > 0.0) .and. S < 1. .and. T > 1800.) then
          taugr = calc_taugr(T,pC,pC2,pC2H,pC2H2,S)
          adot = 1. / 3. / taugr    ! Equation 28 in Gauger 1990
          call evap_shift_remove(JKmuS(idK0:idK3),dt,adot,K_new)
          Jstar_new = 0.0
       else
          Jstar_new = 0.0
          K_new(0:3) = JKmuS(idK0:idK3)
       endif
    endif
 else
! Simplified low-temperature chemistry: all hydrogen in H2 molecules, all O in CO
    if (epsC <= eps(iOx)) then
      ! All the carbon is locked in CO or in dust, no dust formation possible
       JKmuS(idJstar)  = 0.0
       S = 1.d-3
       return
    endif
    nH  = 0.
    nH2 = nH_tot/2.
    if (ieos == 5) then
       JKmuS(idmu)    = (1.+4.*eps(iHe))*nH_tot/(nH+nH2+eps(iHe)*nH_tot)
       JKmuS(idgamma) = (5.*eps(iHe)+3.5)/(3.*eps(iHe)+2.5)
    endif
    pC2H2 = .5*(epsC-eps(iOx))*nH_tot * kboltz * T
    pC2H  = 0.
    pC2   = 0.
    pC    = 0.
    S     = 1.d30
    v1    = vfactor*sqrt(T)
    taugr = calc_taugr(T,pC,pC2,pC2H,pC2H2,S)
    call evol_K(0.,JKmuS(idK0:idK3),0.,1.,taugr,dt,Jstar_new,K_new)
 endif
 JKmuS(idJstar)   = Jstar_new
 JKmuS(idK0:idK3) = K_new(0:3)
 JKmuS(idsat)     = S

end subroutine evolve_chem

!----------------------------
!
!  Compute nucleation rate
!
!----------------------------
subroutine calc_nucleation(T,pC,pC2,pC3,pC2H,pC2H2,S,JstarS,taustar,taugr)
! all quantities are in cgs
 real, intent(in)  :: T, pC, pC2, pC3, pC2H, pC2H2, S
 real, intent(out) :: JstarS, taustar, taugr
 real, parameter   :: A0 = 20.7d-16
 real, parameter   :: sigma = 1400.
 real, parameter   :: theta_inf = A0*sigma/kboltz
 real, parameter   :: alpha1 = 0.37 !sticking coef for C
 real, parameter   :: alpha2 = 0.34 !sticking coef for C2,C2H,C2H2
 real, parameter   :: alpha3 = 0.08 !sticking coef for C3
 real, parameter   :: Nl_13 = 5.**(1./3.)
 real, parameter   :: mproton = 1.6726485d-24

 real :: ln_S_g, Nstar_inf_13, Nstar_m1_13, Nstar_m1_23, theta_Nstar,Nstar_m1,Nstar_tmp
 real :: dtheta_dNstar, d2lnc_dN2star, Z, A_Nstar, v1, beta, c_star, expon

 ln_S_g = log(S)
 v1     = vfactor*sqrt(T)
 Nstar_inf_13  = 2.*theta_inf/(3.*T*ln_S_g)
 Nstar_tmp     = 1. + sqrt(1. + 2.*Nl_13/Nstar_inf_13) - 2.*Nl_13/Nstar_inf_13
 if (Nstar_tmp > 0.) then
    Nstar_m1      = (Nstar_inf_13**3)/8. * Nstar_tmp**3
    Nstar_m1_13   = 0.5*Nstar_inf_13*Nstar_tmp
    Nstar_m1_23   = Nstar_m1_13**2
    theta_Nstar   = theta_inf/(1. + Nl_13/Nstar_m1_13)
    dtheta_dNstar = Nl_13 * theta_Nstar**2/(3.*theta_inf * Nstar_m1_23**2)
    d2lnc_dN2star = 2.*theta_Nstar/(9.*T*Nstar_m1)*(Nstar_m1_13+2.*Nl_13)/(Nstar_m1_13+Nl_13)**2
    Z             = sqrt(d2lnc_dN2star/(2.*pi))
    A_Nstar       = A0 * (1.+Nstar_m1)**(2./3.)
    beta          = v1/(kboltz*T) * (pC*alpha1 + 4.*alpha2/sqrt(2.)*(pC2 + pC2H + pC2H2) + 9.*alpha3/sqrt(3.)*pC3)
    expon         = Nstar_m1*ln_S_g - theta_Nstar*Nstar_m1_23/T
    if (expon < -100.) then
       c_star = 1.d-70
    else
       c_star = pC/(kboltz*T) * exp(expon)
    endif
    JstarS  = beta * A_Nstar * Z * c_star
    taustar = 1./(d2lnc_dN2star*beta*A_Nstar)
    ! if (isnan(JstarS)) then
    !   print*,i,'(N-1)^1/3=',Nstar_m1_13,'exp=',expon,'T=',T,'theta_N=',theta_Nstar,'d2lnc/dN2=',d2lnc_dN2star,ddd,&
    !        'beta=',beta,'Z=',Z,'c_star=',c_star,'JstarS=',JstarS,'tau*=',taustar
    !   if (isnan(JstarS)) stop
    ! endif
 else
    JstarS  = 0.d0
    taustar = 1.d-30
 endif
 taugr = calc_taugr(T, pC, pC2, pC2H, pC2H2, S)
end subroutine calc_nucleation

!------------------------------------
!
! Compute growth timescale
!
!------------------------------------
function calc_taugr(T, pC, pC2, pC2H, pC2H2, S)
 real, intent(in)  :: T, pC, pC2, pC2H, pC2H2, S
 real, parameter   :: A0 = 20.7d-16
 real, parameter   :: alpha1 = 0.37 !sticking coef for C
 real, parameter   :: alpha2 = 0.34 !sticking coef for C2,C2H,C2H2
 real              :: v1,calc_taugr

 v1     = vfactor*sqrt(T)
 calc_taugr = kboltz*T/(A0*v1*(alpha1*pC*(1.-1./S) + 2.*alpha2/sqrt(2.)*(pC2+pC2H+pC2H2)*(1.-1./S**2)))

end function calc_taugr

!------------------------------------
!
!  Compute evolution of the moments
!
!------------------------------------
subroutine evol_K(Jstar_in, K, JstarS_in, taustar, taugr, dt, Jstar_new, K_new)
! all quantities are in cgs, K and K_new are the *normalized* moments (K/n<H>)
 use, intrinsic :: ieee_arithmetic, only:ieee_is_nan
 real, intent(in) :: Jstar_in, K(0:3), JstarS_in, taustar, taugr, dt
 real, intent(out) :: Jstar_new, K_new(0:3)

 real, parameter :: Nl_13 = 10. !(lower grain size limit)**1/3
 real :: d, i0, i1, i2, i3, i4, i5, dK0, dK1, dK2, dK3
 real :: Jstar, JstarS

 d = dt/taustar
 if (d > 500.) then
    i0 = 0.
 else
    i0 = exp(-d)
 endif
 i1 = 1. - i0
 i2 = d - i1
 i3 = d**2/2. - i2
 i4 = d**3/6. - i3
 i5 = d**4/24. - i4
 Jstar_new = Jstar_in*i0 + JstarS_in*i1
 ! When Jstar or JstarS are < 1.d-50 (around 1d-70), they make the moments grow in an unrealistic way,
 ! for example we are unable to reproduce the average radius.
 ! The correct values to be considered (to reproduce Gauger 1990) are only larger than 1d-50
 if (Jstar_in < 1.d-50) then
    Jstar = 0.0
 else
    Jstar = Jstar_in
 endif
 if (JstarS_in < 1.d-50) then
    JstarS = 0.0
 else
    JstarS = JstarS_in
 endif
 dK0 = taustar*(Jstar*i1 + JstarS*i2)
 K_new(0) = K(0) + dK0
 dK1 = taustar**2/(3.*taugr)*(Jstar*i2 + JstarS*i3)
 K_new(1) = K(1) + K(0)*dt/(3.*taugr) + dK1 + Nl_13*dK0
 dK2 = 2.*taustar**3/(3.*taugr)**2 * (Jstar*i3 + JstarS*i4)
 K_new(2) = K(2) + 2.*K(1)*dt/(3.*taugr) + (dt/(3.*taugr))**2*K(0) + dK2 + 2.*Nl_13*dK1 + Nl_13**2*dK0
 dK3 = 3.*dt/(3.*taugr)*K(2) + 3.*(dt/(3.*taugr))**2*K(1) + (dt/(3.*taugr))**3*K(0)  &
     + (6.*taustar**4)/(3.*taugr)**3*(Jstar*i4+JstarS*i5)
 K_new(3) = K(3) + dK3 + Nl_13**3*dK0 + 3.*Nl_13**2*dK1 + 3.*Nl_13*dK2
 !if (any(isnan(K_new))) then
 !  print*,'NaNs in K_new for particle #',i
 !  print *,'dt=',dt,'tau*=',taustar,'taug=',taugr,'d=',d,'i0=',i0,'i1=',i1,'Jstar=',Jstar,'JstarS=',JstarS,&
 !      'k1=',k(1),'dk1=',dk1,'Kn1=',k_new(1),'k2=',k(2),'dk2=',dk2,'Kn2=',k_new(2),'k3=',k(3),'dk3=',dk3,'Kn3=',k_new(3)
 !  stop
 !endif

 if (any(ieee_is_nan(K_new(:))) .or. ieee_is_nan(Jstar_new)) then
    print *,K,Jstar_in, JstarS_in, taustar, taugr, dt
    print *,K_new(0:3),Jstar_new
    stop
    endif


end subroutine evol_K

!---------------------------------------------
!
!  Compute lognormal distribution from moments
!
!---------------------------------------------
subroutine fit_lognormal_from_m012(M0, M1, M2, mu, sigma, info)
 implicit none
 real(8), intent(in) :: M0, M1, M2
 real(8), intent(out) :: mu, sigma
 integer, intent(out) :: info

 real(8) :: ratio, sigma2

 if (M0 <= 0.0d0 .or. M1 <= 0.0d0 .or. M2 <= 0.0d0) then
    mu = 0.0d0
    sigma = 0.0d0
    info = 0   ! no grains
    return
 end if

 ratio = (M2 * M0) / (M1 * M1)
 if (ratio <= 0.0d0) then
    sigma2 = 1.0d-14
    info = 2
 else
    sigma2 = log(ratio)
    if (sigma2 < 1.0d-14) then
       sigma2 = 1.0d-14
       info = 2   ! regularized
    else
       info = 1   ! normal fit
    end if
 end if

 sigma = sqrt(sigma2)
 mu = log(M1 / M0) - 0.5d0 * sigma2

end subroutine fit_lognormal_from_m012

!----------------------------------------
!  Standard normal cumulative distribution
!----------------------------------------
pure elemental function phi(z) result(cdf)
 implicit none
 real(8), intent(in) :: z
 real(8) :: cdf
 real(8) :: s2, sqrtpi, erc
 real(8), parameter :: thresh = 1.0d-300  ! adjust as needed

 s2 = sqrt(2.0d0)
 sqrtpi = sqrt(4.0d0*atan(1.0d0))  ! sqrt(pi)

 if (z >= 0.0d0) then
    erc = erfc(z / s2)
    cdf = 1.0d0 - 0.5d0 * erc
 else
    erc = erfc(-z / s2)
    cdf = 0.5d0 * erc
 end if

  ! fallback using asymptotic series if erfc underflowed to zero
!   if (cdf <= 0.0d0 .or. cdf < thresh) then
!     if (z < 0.0d0) then
!       t = -z / s2
!       ! first few terms of asymptotic expansion for erfc(t)
!       erc = exp(-t*t)/(t*sqrtpi) * (1.0d0 - 1.0d0/(2.0d0*t*t) + 3.0d0/(4.0d0*t**4))
!       cdf = 0.5d0 * erc
!     end if
!     ! for extremely large positive z, cdf ~ 1.0 (no need special handling)
!   end if
end function phi

!------------------------------------------------------------
!
!  Compute evaporation with shift and removal of small grains
!
!------------------------------------------------------------
subroutine evap_shift_remove(M, dt, adot, Mf)
 use physcon, only:pi

 implicit none

 real, intent(in) :: M(0:3)
 real, intent(in) :: dt, adot
 real, intent(out) :: Mf(0:3)

 real :: M0, M1, M2, M3
 real :: M0i, M1i, M2i, M3i
 real :: M0f, M1f, M2f, M3f
 real :: mu, sigma
 integer :: fit_info, info
 real :: delta_a, abs_da, a_cross, ln_ac
 real :: z0, z1, z2, z3
 real :: f0, f1, f2, f3
 real :: M0_less, M1_less, M2_less, M3_less
 real :: M0_surv, M1_surv, M2_surv, M3_surv
 real :: a_min

 a_min = 10.d0     !(lower grain size limit)**1/3, as in evol_K

 ! Save initial
 M0 = M(0); M1 = M(1); M2 = M(2); M3 = M(3)
 M0i = M0; M1i = M1; M2i = M2; M3i = M3

 ! Quick exit: no grains
 if (M0 <= 0.0d0 .or. M1 <= 0.0d0 .or. M2 <= 0.0d0) then
    M0f = M0i; M1f = M1i; M2f = M2i; M3f = M3i
    Mf(0) = M0f; Mf(1) = M1f; Mf(2) = M2f; Mf(3) = M3f
    info = 0
    return
 end if

 ! Compute shift
 delta_a = adot * dt
 abs_da = abs(delta_a)
 a_cross = a_min + abs_da

 ! Fit lognormal
 call fit_lognormal_from_m012(M0i, M1i, M2i, mu, sigma, fit_info)
 if (fit_info == 0) then
    M0f = M0i; M1f = M1i; M2f = M2i; M3f = M3i
    Mf(0) = M0f; Mf(1) = M1f; Mf(2) = M2f; Mf(3) = M3f
    info = 0
    return
 end if

 ! Small sigma -> delta-like distribution
 if (sigma <= 1.0d-3) then
    if (M1i/M0i <= a_cross) then
       ! all vanish
       M0f = 0.0d0; M1f = 0.0d0; M2f = 0.0d0; M3f = 0.0d0
       Mf(0) = M0f; Mf(1) = M1f; Mf(2) = M2f; Mf(3) = M3f
       info = fit_info
       return
    else
       ! no vanishing, just shift
       M0f = M0i
       M1f = M1i + delta_a*M0i
       M2f = M2i + 2.0d0*delta_a*M1i + delta_a*delta_a*M0i
       M3f = M3i + 3.0d0*delta_a*M2i + 3.0d0*(delta_a**2)*M1i + (delta_a**3)*M0i

       Mf(0) = M0f; Mf(1) = M1f; Mf(2) = M2f; Mf(3) = M3f
       info = fit_info
       if (any(Mf(:) <= 0.0d0)) then
          Mf(:) = 0.0d0
       endif
       return
    end if
 end if

 ! General lognormal case: compute fractions below a_cross
 ln_ac = log(a_cross)
 z0 = (ln_ac - mu - 0.0d0 * sigma*sigma) / sigma
 z1 = (ln_ac - mu - 1.0d0 * sigma*sigma) / sigma
 z2 = (ln_ac - mu - 2.0d0 * sigma*sigma) / sigma
 z3 = (ln_ac - mu - 3.0d0 * sigma*sigma) / sigma

 f0 = phi(z0)
 f1 = phi(z1)
 f2 = phi(z2)
 f3 = phi(z3)

 M0_less = M0i * f0
 M1_less = M1i * f1
 M2_less = M2i * f2
 M3_less = M3i * f3

 M0_surv = M0i - M0_less
 M1_surv = M1i - M1_less
 M2_surv = M2i - M2_less
 M3_surv = M3i - M3_less

 if (M0_surv <= 0.0d0) then
    M0f = 0.0d0; M1f = 0.0d0; M2f = 0.0d0; M3f = 0.0d0
    Mf(0) = M0f; Mf(1) = M1f; Mf(2) = M2f; Mf(3) = M3f
    info = fit_info
    return
 end if

 ! Shift survivors exactly by delta_a
 M0f = M0_surv
 M1f = M1_surv + delta_a*M0_surv
 M2f = M2_surv + 2.0d0*delta_a*M1_surv + (delta_a**2)*M0_surv
 M3f = M3_surv + 3.0d0*delta_a*M2_surv + 3.0d0*(delta_a**2)*M1_surv + (delta_a**3)*M0_surv

 info = fit_info

 M0f = max(M0f, 0.0)
 M1f = max(M1f, 0.0)
 M2f = max(M2f, 0.0)
 M3f = max(M3f, 0.0)

 Mf(0) = M0f
 Mf(1) = M1f
 Mf(2) = M2f
 Mf(3) = M3f

 if (any(Mf(:) <= 0.0d0)) then
    Mf(:) = 0.0d0
 endif

end subroutine evap_shift_remove

end module dust_moments
