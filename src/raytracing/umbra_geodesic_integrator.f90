! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_geodesic_integrator
! Description: Hamiltonian explicit fourth-order RK null geodesic integrator in Kerr curved spacetime.

module umbra_geodesic_integrator
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: EPSILON_DP
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS, UMBRA_ERR_HORIZON_PENETRATED, &
                         UMBRA_ERR_GEODESIC_STUCK, umbra_forward_error
  use umbra_metric_base, only: spacetime_metric_t, metric_3p1_t
  use umbra_connection, only: compute_metric_derivatives
  implicit none
  private

  type, public :: ray_state_t
    real(dp), dimension(0:3) :: x = 0.0_dp  ! Position (t, r, theta, phi)
    real(dp), dimension(0:3) :: p = 0.0_dp  ! Covariant canonical momentum p_mu = (p_t, p_r, p_theta, p_phi)
    real(dp) :: affine_lambda = 0.0_dp      ! Affine parameter lambda
    logical :: terminated = .false.
    logical :: captured_by_horizon = .false.
    logical :: escaped_to_infinity = .false.
  end type ray_state_t

  public :: geodesic_hamiltonian
  public :: geodesic_equations_of_motion
  public :: integrate_geodesic_step_rk4, integrate_geodesic_step_guarded

contains

  subroutine geodesic_hamiltonian(metric, x, p, h_val, err)
    ! Evaluates Hamiltonian H = 0.5 * g^{mu nu} p_mu p_nu (identically 0 for null geodesics)
    class(spacetime_metric_t), intent(in) :: metric
    real(dp), dimension(0:3), intent(in) :: x, p
    real(dp), intent(out) :: h_val
    type(umbra_error_t), intent(inout), optional :: err

    type(metric_3p1_t) :: m
    integer(i4) :: mu, nu
    type(umbra_error_t) :: status

    h_val = 0.0_dp
    call metric%eval(x, m, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    do nu = 0, 3
      do mu = 0, 3
        h_val = h_val + 0.5_dp * m%g_up(mu, nu) * p(mu) * p(nu)
      end do
    end do
    if (present(err)) call err%clear()
  end subroutine geodesic_hamiltonian

  subroutine geodesic_equations_of_motion(metric, x, p, dx_dlambda, dp_dlambda, err)
    ! Evaluates canonical Hamilton equations:
    ! dx^mu / dlambda =  dH / dp_mu = g^{mu nu} p_nu
    ! dp_mu / dlambda = -dH / dx^mu = -0.5 * (partial_mu g^{alpha beta}) p_alpha p_beta
    class(spacetime_metric_t), intent(in) :: metric
    real(dp), dimension(0:3), intent(in) :: x, p
    real(dp), dimension(0:3), intent(out) :: dx_dlambda, dp_dlambda
    type(umbra_error_t), intent(inout), optional :: err

    type(metric_3p1_t) :: m
    real(dp), dimension(0:3, 0:3, 0:3) :: dg
    integer(i4) :: mu, nu, rho, sig
    type(umbra_error_t) :: status

    dx_dlambda = 0.0_dp
    dp_dlambda = 0.0_dp
    call metric%eval(x, m, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if
    call compute_metric_derivatives(metric, x, dg, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    ! dx^mu / dlambda = g^{mu nu} p_nu
    do mu = 0, 3
      dx_dlambda(mu) = 0.0_dp
      do nu = 0, 3
        dx_dlambda(mu) = dx_dlambda(mu) + m%g_up(mu, nu) * p(nu)
      end do
    end do

    ! Differentiate the inverse identity g^(-1) g = I:
    ! -partial_mu g^{ab} p_a p_b = dx^rho dx^sig partial_mu g_{rho sig}.
    ! Reuse the contravariant momentum already computed above instead of
    ! materializing each inverse-metric derivative contraction.
    do mu = 0, 3
      dp_dlambda(mu) = 0.0_dp
      do rho = 0, 3
        do sig = 0, 3
          dp_dlambda(mu) = dp_dlambda(mu) + 0.5_dp * dg(rho, sig, mu) * dx_dlambda(rho) * dx_dlambda(sig)
        end do
      end do
    end do

    if (present(err)) call err%clear()
  end subroutine geodesic_equations_of_motion

  subroutine integrate_geodesic_step_rk4(metric, ray, d_lambda, r_horizon, r_max, err)
    ! Classical explicit RK4 step; no symplectic projection is performed
    class(spacetime_metric_t), intent(in) :: metric
    type(ray_state_t), intent(inout) :: ray
    real(dp), intent(in) :: d_lambda, r_horizon, r_max
    type(umbra_error_t), intent(inout), optional :: err

    real(dp), dimension(0:3) :: k1_x, k1_p, k2_x, k2_p, k3_x, k3_p, k4_x, k4_p
    real(dp), dimension(0:3) :: x_stage, p_stage
    type(umbra_error_t) :: status

    if (ray%terminated) return

    ! Stage 1
    call geodesic_equations_of_motion(metric, ray%x, ray%p, k1_x, k1_p, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    ! Stage 2
    x_stage = ray%x + 0.5_dp * d_lambda * k1_x
    p_stage = ray%p + 0.5_dp * d_lambda * k1_p
    call geodesic_equations_of_motion(metric, x_stage, p_stage, k2_x, k2_p, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    ! Stage 3
    x_stage = ray%x + 0.5_dp * d_lambda * k2_x
    p_stage = ray%p + 0.5_dp * d_lambda * k2_p
    call geodesic_equations_of_motion(metric, x_stage, p_stage, k3_x, k3_p, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    ! Stage 4
    x_stage = ray%x + d_lambda * k3_x
    p_stage = ray%p + d_lambda * k3_p
    call geodesic_equations_of_motion(metric, x_stage, p_stage, k4_x, k4_p, status)
    if (status%failed()) then
      call umbra_forward_error(status, err)
      return
    end if

    ! Solution update
    ray%x = ray%x + (d_lambda / 6.0_dp) * (k1_x + 2.0_dp * k2_x + 2.0_dp * k3_x + k4_x)
    ray%p = ray%p + (d_lambda / 6.0_dp) * (k1_p + 2.0_dp * k2_p + 2.0_dp * k3_p + k4_p)
    ray%affine_lambda = ray%affine_lambda + d_lambda

    ! All four stages succeeded. Clear any incoming error even if this
    ! successful step reaches a termination boundary.
    if (present(err)) call err%clear()
    ! Check termination boundaries
    if (ray%x(1) <= r_horizon) then
      ray%terminated = .true.
      ray%captured_by_horizon = .true.
      return
    end if

    if (ray%x(1) >= r_max) then
      ray%terminated = .true.
      ray%escaped_to_infinity = .true.
      return
    end if

  end subroutine integrate_geodesic_step_rk4

  ! Recover a usable exterior step when a fixed RK4 trial samples a
  ! forbidden coordinate region. All rejected trials are atomic. A failure
  ! is never a capture flag; only an accepted endpoint reaches the cutoff.
  subroutine integrate_geodesic_step_guarded(metric, ray, requested, r_horizon, r_max, accepted, err, local_tolerance)
    class(spacetime_metric_t), intent(in) :: metric
    type(ray_state_t), intent(inout) :: ray
    real(dp), intent(in) :: requested, r_horizon, r_max
    real(dp), intent(out) :: accepted
    type(umbra_error_t), intent(inout), optional :: err
    real(dp), intent(in), optional :: local_tolerance
    type(umbra_error_t) :: status, first
    real(dp) :: trial
    integer(i4) :: attempt

    accepted = 0.0_dp
    if (ray%terminated) then
      if (present(err)) call err%clear()
      return
    end if
    if (present(local_tolerance)) then
      call integrate_geodesic_step_doubled(metric, ray, requested, r_horizon, r_max, accepted, local_tolerance, err)
      return
    end if
    trial = requested
    do attempt = 0, 20
      call integrate_geodesic_step_rk4(metric, ray, trial, r_horizon, r_max, status)
      if (status%ok()) then
        accepted = trial
        if (present(err)) call err%clear()
        return
      end if
      if (status%code /= UMBRA_ERR_HORIZON_PENETRATED) then
        call umbra_forward_error(status, err)
        return
      end if
      if (attempt == 0) first = status
      trial = 0.5_dp * trial
    end do
    call umbra_forward_error(first, err)
  end subroutine integrate_geodesic_step_guarded

  ! Optional local-error control: compare one RK4 step against two half
  ! steps at the same affine endpoint. All trial states are private copies.
  ! The difference / 15 estimates the fine solution's local error; it is
  ! not a global trajectory or shadow-contour error guarantee.
  subroutine integrate_geodesic_step_doubled(metric, ray, requested, r_horizon, r_max, accepted, tolerance, err)
    class(spacetime_metric_t), intent(in) :: metric
    type(ray_state_t), intent(inout) :: ray
    real(dp), intent(in) :: requested, r_horizon, r_max, tolerance
    real(dp), intent(out) :: accepted
    type(umbra_error_t), intent(inout), optional :: err
    type(ray_state_t) :: coarse, fine
    type(umbra_error_t) :: status
    real(dp) :: trial, error_x, error_p
    integer :: attempt
    accepted=0.0_dp
    if(.not.ieee_is_finite(requested).or..not.ieee_is_finite(tolerance).or. &
        requested<=0.0_dp.or.tolerance<=0.0_dp)then
      call status%set(UMBRA_ERR_GEODESIC_STUCK,"invalid local step control","integrate_geodesic_step_doubled")
      call umbra_forward_error(status,err)
      return
    end if

    trial=requested
    do attempt=0,20
      coarse=ray; fine=ray
      call integrate_geodesic_step_rk4(metric,coarse,trial,r_horizon,r_max,status)
      if(status%failed())then
        if(status%code/=UMBRA_ERR_HORIZON_PENETRATED)then
          call umbra_forward_error(status,err);return
        end if
      else
        call integrate_geodesic_step_rk4(metric,fine,0.5_dp*trial,r_horizon,r_max,status)
        if(status%ok().and..not.fine%terminated)then
          call integrate_geodesic_step_rk4(metric,fine,0.5_dp*trial,r_horizon,r_max,status)
          if(status%ok())then
            if((coarse%terminated.eqv.fine%terminated).and. &
               (coarse%captured_by_horizon.eqv.fine%captured_by_horizon).and. &
               (coarse%escaped_to_infinity.eqv.fine%escaped_to_infinity).and. &
               all(ieee_is_finite(coarse%x)).and.all(ieee_is_finite(coarse%p)).and. &
               all(ieee_is_finite(fine%x)).and.all(ieee_is_finite(fine%p)))then
              error_x=maxval(abs(fine%x-coarse%x)/max(1.0_dp,abs(ray%x),abs(fine%x)))/15.0_dp
              error_p=maxval(abs(fine%p-coarse%p)/max(1.0_dp,abs(ray%p),abs(fine%p)))/15.0_dp
              if(max(error_x,error_p)<=tolerance)then
                ray=fine;accepted=trial
                ray%affine_lambda=coarse%affine_lambda
                if(present(err))call err%clear()
                return
              end if
            end if
          end if
        end if
        if(status%failed().and.status%code/=UMBRA_ERR_HORIZON_PENETRATED)then
          call umbra_forward_error(status,err);return
        end if
      end if
      trial=0.5_dp*trial
    end do
    call status%set(UMBRA_ERR_GEODESIC_STUCK,"local error budget exhausted","integrate_geodesic_step_doubled")
    call umbra_forward_error(status,err)
  end subroutine integrate_geodesic_step_doubled

end module umbra_geodesic_integrator
