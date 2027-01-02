! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_synchrotron
! Description: Thermal relativistic synchrotron emissivity and self-absorption coefficients.

module umbra_synchrotron
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PI, SI_E, SI_ME, SI_C, SI_KB
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS
  implicit none
  private

  public :: compute_synchrotron_emissivity
  public :: compute_synchrotron_absorptivity

contains

  pure subroutine compute_synchrotron_emissivity(ne, b_mag, theta_e, nu, sin_pitch, j_nu, j_q, j_v)
    ! Evaluates relativistic thermal synchrotron emissivity j_nu for electrons in units of erg s^-1 cm^-3 Hz^-1 sr^-1
    ! Based on Leung, Gammie & Noble (2011) fitting formulas
    real(dp), intent(in) :: ne           ! Electron number density [cm^-3]
    real(dp), intent(in) :: b_mag        ! Magnetic field strength [Gauss]
    real(dp), intent(in) :: theta_e      ! Dimensionless electron temperature kB Te / (me c^2)
    real(dp), intent(in) :: nu           ! Observing frequency in fluid frame [Hz]
    real(dp), intent(in) :: sin_pitch    ! Sin of pitch angle between ray momentum and B-field
    real(dp), intent(out) :: j_nu        ! Total unpolarized emissivity j_I
    real(dp), intent(out) :: j_q         ! Linear polarization emissivity
    real(dp), intent(out) :: j_v         ! Circular polarization emissivity

    real(dp) :: nu_c, x_nu, exp_factor, pol_deg
    real(dp) :: log_x, root, log_fit, log_j, log_theta, log_sqrt_x
    real(dp), parameter :: emission_coefficient=sqrt(2.0_dp)*PI*(SI_E**2)/(3.0_dp*SI_C)

    ! Critical synchrotron frequency: nu_c = (3 e B sin(theta_B) / 4 pi m_e c) * theta_e^2
    nu_c = (3.0_dp * SI_E * b_mag * max(sin_pitch, 1.0e-6_dp) / (4.0_dp * PI * SI_ME * SI_C)) * (theta_e * theta_e)
    nu_c = max(nu_c, 1.0e-10_dp)

    ! Evaluate the finite positive fit in log space. In the thermal
    ! tail the exponential can underflow well before the weighted
    ! emissivity does; a large frequency ratio need not be representable
    ! before its cube root and exponential are evaluated.
    if (ieee_is_finite(ne).and.ieee_is_finite(nu).and.ieee_is_finite(nu_c).and. &
        ieee_is_finite(theta_e).and.ieee_is_finite(b_mag).and.ieee_is_finite(sin_pitch).and. &
        ne >= 0.0_dp.and.nu > 0.0_dp.and.nu_c > 0.0_dp) then
      if (ne <= 0.0_dp) then
        j_nu=0.0_dp; j_q=0.0_dp; j_v=0.0_dp
        return
      end if
      log_x=log(nu)-log(nu_c)
      root=exp(log_x/3.0_dp)
      log_sqrt_x=log_x/2.0_dp
      if (log_x < log(1.0e-3_dp)) then
        log_fit=log(4.0505_dp)+0.166666666666667_dp*log_x
      else
        log_fit=2.0_dp*log(exp(log_sqrt_x)+2.0_dp**(11.0_dp/12.0_dp)*exp(log_x/6.0_dp))-root
      end if
      log_theta=2.0_dp*log(max(abs(theta_e),1.0e-6_dp))
      log_j=log(emission_coefficient)+log(ne)+log(nu_c)+log_fit-log_theta
      pol_deg=min(max(1.0_dp-1.3_dp/(root+1.8_dp),0.0_dp),0.75_dp)
      j_nu=exp(log_j)
      j_q=exp(log_j+log(pol_deg))
      j_v=exp(log_j+log(0.02_dp)-log(max(theta_e,1.0e-4_dp))-max(log_sqrt_x,log(1.0e-4_dp)))
      return
    end if

    ! Retain the original convention for nonpositive or nonfinite inputs.
    x_nu = nu / nu_c

    ! Fitting function for thermal synchrotron spectrum (Mahadevan et al. 1996)
    if (x_nu < 1.0e-3_dp) then
      exp_factor = 4.0505_dp * (x_nu**0.166666666666667_dp)
    else
      exp_factor = (sqrt(x_nu) + 2.0_dp**(11.0_dp / 12.0_dp) * (x_nu**(1.0_dp / 6.0_dp)))**2 &
                 * exp(- (x_nu**(1.0_dp / 3.0_dp)))
    end if

    j_nu = (sqrt(2.0_dp) * PI * (SI_E**2) * ne * nu_c / (3.0_dp * SI_C)) * exp_factor / max(theta_e * theta_e, 1.0e-12_dp)
    j_nu = max(j_nu, 0.0_dp)

    ! Fractional linear and circular polarizations
    pol_deg = (x_nu**(1.0_dp / 3.0_dp) + 0.5_dp) / (x_nu**(1.0_dp / 3.0_dp) + 1.8_dp)
    pol_deg = min(max(pol_deg, 0.0_dp), 0.75_dp)

    j_q = pol_deg * j_nu
    j_v = (2.0_dp / max(theta_e, 1.0e-4_dp)) * (1.0_dp / max(sqrt(x_nu), 1.0e-4_dp)) * j_nu * 0.01_dp
  end subroutine compute_synchrotron_emissivity

  pure subroutine compute_synchrotron_absorptivity(j_nu, nu, theta_e, alpha_nu)
    ! Evaluates absorption coefficient alpha_nu via Kirchhoff's law: alpha_nu = j_nu / B_nu(T)
    real(dp), intent(in) :: j_nu, nu, theta_e
    real(dp), intent(out) :: alpha_nu

    real(dp), parameter :: source_floor=1.0e-30_dp
    real(dp), parameter :: coefficient=2.0_dp*SI_ME
    real(dp) :: b_nu, t_e, mantissa
    integer :: power

    ! Rayleigh-Jeans limit: B_nu(T) = 2 nu^2 kB Te / c^2 = 2 nu^2 m_e theta_e.
    t_e = max(theta_e, 1.0e-6_dp)
    if (.not.ieee_is_finite(nu).or..not.ieee_is_finite(theta_e).or..not.ieee_is_finite(j_nu)) then
      ! Retain the existing nonfinite-input arithmetic convention.
      b_nu = (2.0_dp * (nu**2) * SI_ME * (SI_C**2) * t_e) / (SI_C**2)
      alpha_nu = j_nu / max(b_nu, source_floor)
      return
    end if
    if (abs(nu) <= 0.0_dp) then
      alpha_nu = j_nu / source_floor
      return
    end if

    ! Keep the source-function exponent separate until the final ratio.
    ! This also covers a source function outside the representable range
    ! whose quotient with a finite emissivity is representable.
    mantissa=fraction(coefficient)*fraction(nu)**2*fraction(t_e)
    power=exponent(coefficient)+2*exponent(nu)+exponent(t_e)+exponent(mantissa)
    mantissa=fraction(mantissa)
    if (power < exponent(source_floor).or. &
        (power == exponent(source_floor).and.mantissa < fraction(source_floor))) then
      alpha_nu=j_nu/source_floor
    else if (abs(j_nu) <= 0.0_dp) then
      alpha_nu=j_nu
    else
      alpha_nu=scale(fraction(j_nu)/mantissa,exponent(j_nu)-power)
    end if
  end subroutine compute_synchrotron_absorptivity

end module umbra_synchrotron
