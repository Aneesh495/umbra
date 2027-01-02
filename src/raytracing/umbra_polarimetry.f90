! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_polarimetry
! Description: Polarized Stokes vector transport with scalar absorption and Q-U Faraday rotation.

module umbra_polarimetry
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_kinds, only: dp
  use umbra_constants, only: NSTOKES, STOKES_I, STOKES_Q, STOKES_U, STOKES_V
  use umbra_error, only: umbra_error_t, umbra_assert
  implicit none
  private

  type, public :: stokes_vector_t
    real(dp) :: i = 0.0_dp
    real(dp) :: q = 0.0_dp
    real(dp) :: u = 0.0_dp
    real(dp) :: v = 0.0_dp
  contains
    procedure, public :: to_array => stokes_to_array
    procedure, public :: from_array => stokes_from_array
    procedure, public :: linear_polarization_fraction => stokes_m_pol
    procedure, public :: polarization_angle => stokes_chi
  end type stokes_vector_t

  public :: integrate_polarized_transfer_step

contains

  pure function stokes_to_array(this) result(arr)
    class(stokes_vector_t), intent(in) :: this
    real(dp), dimension(NSTOKES) :: arr
    arr(STOKES_I) = this%i
    arr(STOKES_Q) = this%q
    arr(STOKES_U) = this%u
    arr(STOKES_V) = this%v
  end function stokes_to_array

  pure subroutine stokes_from_array(this, arr)
    class(stokes_vector_t), intent(inout) :: this
    real(dp), dimension(NSTOKES), intent(in) :: arr
    this%i = arr(STOKES_I)
    this%q = arr(STOKES_Q)
    this%u = arr(STOKES_U)
    this%v = arr(STOKES_V)
  end subroutine stokes_from_array

  pure function stokes_m_pol(this) result(m_frac)
    class(stokes_vector_t), intent(in) :: this
    real(dp) :: m_frac
    ! The dimensionless polarization fraction is invariant under common
    ! positive intensity scaling. Normalize before forming a norm so
    ! very small/large Stokes components cannot under/overflow on squaring.
    if (this%i <= 0.0_dp) then
      m_frac = 0.0_dp
    else if (abs(this%q) >= this%i .or. abs(this%u) >= this%i) then
      ! Preserve clipping for out-of-cone values without overflowing Q/I.
      m_frac = 1.0_dp
    else
      m_frac = min(hypot(this%q/this%i,this%u/this%i), 1.0_dp)
    end if
  end function stokes_m_pol

  pure function stokes_chi(this) result(angle)
    class(stokes_vector_t), intent(in) :: this
    real(dp) :: angle
    ! Electric vector polarization angle (EVPA): chi = 0.5 * atan2(U, Q)
    angle = 0.5_dp * atan2(this%u, this%q)
  end function stokes_chi

  pure function step_integral(rate, h) result(factor)
    ! Integral from 0 to h of exp(rate*t) dt. Expand exp(z)-1 close
    ! to zero, where direct subtraction would erase significant digits.
    complex(dp), intent(in) :: rate
    real(dp), intent(in) :: h
    complex(dp) :: factor, z
    real(dp) :: x, y, trans, real_delta, sine_half
    z = rate * h
    if (abs(z) < 1.0e-4_dp) then
      factor = h * (1.0_dp + z * (0.5_dp + z * (1.0_dp/6.0_dp + &
                 z * (1.0_dp/24.0_dp + z/120.0_dp))))
    else
      x = real(z,kind=dp)
      y = aimag(z)
      trans = exp(x)
      ! exp(x+i*y)-1 = expm1(x) - 2*exp(x)*sin(y/2)^2
      !                  + i*exp(x)*sin(y).
      ! Near a nonzero full turn, 1-cos(y) can round to zero even
      ! though the integrated polarized source is representable.
      if (abs(x) < 1.0e-4_dp) then
        real_delta = x * (1.0_dp + x * (0.5_dp + x * (1.0_dp/6.0_dp + &
                     x * (1.0_dp/24.0_dp + x/120.0_dp))))
      else
        real_delta = trans - 1.0_dp
      end if
      sine_half = sin(0.5_dp*y)
      factor = cmplx(real_delta - 2.0_dp*trans*sine_half*sine_half, &
                     trans*sin(y),kind=dp) / rate
    end if
  end function step_integral

  subroutine integrate_polarized_transfer_step(s, j_i, j_q, j_u, j_v, alpha_i, rho_v, d_lambda, err)
    ! Exact constant-coefficient affine map for scalar absorption and
    ! Faraday rotation only. Dichroic absorption and conversion are not
    ! represented by this interface.
    type(stokes_vector_t), intent(inout) :: s
    real(dp), intent(in) :: j_i, j_q, j_u, j_v, alpha_i, rho_v, d_lambda
    type(umbra_error_t), intent(inout), optional :: err
    real(dp) :: tau, angle, trans, source_iv, next_i, next_v
    complex(dp) :: rate, rotation, source_qu, next_qu

    if (.not. all(ieee_is_finite([s%i,s%q,s%u,s%v,j_i,j_q,j_u,j_v,alpha_i,rho_v,d_lambda])) .or. &
        alpha_i < 0.0_dp .or. d_lambda < 0.0_dp) then
      call umbra_assert(.false., "Polarized transfer requires finite inputs, nonnegative absorption and step", err)
      return
    end if
    tau = alpha_i * d_lambda
    angle = rho_v * d_lambda
    if (.not. all(ieee_is_finite([tau,angle]))) then
      call umbra_assert(.false., "Optical depth or Faraday angle is not representable", err)
      return
    end if

    trans = exp(-tau)
    source_iv = real(step_integral(cmplx(-alpha_i,0.0_dp,kind=dp),d_lambda),kind=dp)
    next_i = trans*s%i + j_i*source_iv
    next_v = trans*s%v + j_v*source_iv
    rate = cmplx(-alpha_i,rho_v,kind=dp)
    rotation = trans*cmplx(cos(angle),sin(angle),kind=dp)
    source_qu = step_integral(rate,d_lambda)
    next_qu = rotation*cmplx(s%q,s%u,kind=dp) + source_qu*cmplx(j_q,j_u,kind=dp)
    if (.not. all(ieee_is_finite([next_i,real(next_qu,kind=dp),aimag(next_qu),next_v]))) then
      call umbra_assert(.false., "Polarized transfer output is not representable", err)
      return
    end if

    s%i = next_i
    s%q = real(next_qu,kind=dp)
    s%u = aimag(next_qu)
    s%v = next_v
    if (present(err)) call err%clear()
  end subroutine integrate_polarized_transfer_step

end module umbra_polarimetry
