!> Kerr black hole shadow benchmark
!> Compares numerical ray-traced shadow silhouettes against Bardeen (1973) analytic bounds
module umbra_bench_kerr_shadow
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PI
  use umbra_camera, only: camera_t
  use umbra_geodesic_integrator, only: ray_state_t, integrate_geodesic_step_guarded
  use umbra_kerr_bl, only: kerr_bl_metric_t
  use umbra_error, only: umbra_error_t
  implicit none
  private

  public :: kerr_shadow_boundary_analytic
  public :: kerr_shadow_radius_schwarzschild
  public :: verify_kerr_shadow_benchmark
  public :: shadow_contour_discrepancy

  real(dp), parameter :: SCHWARZSCHILD_SHADOW_R = 5.196152422706632_dp ! 3 * sqrt(3)

contains

  !> Returns exact Schwarzschild shadow radius in geometric units (M=1)
  pure function kerr_shadow_radius_schwarzschild() result(r_shad)
    real(dp) :: r_shad
    r_shad = SCHWARZSCHILD_SHADOW_R
  end function kerr_shadow_radius_schwarzschild

  !> Computes Bardeen (1973) analytic celestial coordinates (alpha, beta) for Kerr shadow
  !> Given black hole spin parameter a (in [-1, 1]) and observer inclination theta_obs (radians)
  subroutine kerr_shadow_boundary_analytic(a, theta_obs, n_points, alpha_coords, beta_plus, beta_minus)
    real(dp), intent(in) :: a
    real(dp), intent(in) :: theta_obs
    integer(i4), intent(in) :: n_points
    real(dp), intent(out) :: alpha_coords(n_points)
    real(dp), intent(out) :: beta_plus(n_points)
    real(dp), intent(out) :: beta_minus(n_points)

    real(dp) :: r_p_min, r_p_max, dr_p, r_p
    real(dp) :: delta, xi, eta, term_beta, sin_th, cos_th, cot_th
    real(dp) :: a_eff
    integer(i4) :: i

    ! Handle extreme spin limit smoothly
    a_eff = max(min(a, 0.9999_dp), -0.9999_dp)

    if (abs(a_eff) < 1.0e-7_dp) then
      ! Schwarzschild limit: circular profile of radius 3*sqrt(3)
      do i = 1, n_points
        alpha_coords(i) = -SCHWARZSCHILD_SHADOW_R + (2.0_dp * SCHWARZSCHILD_SHADOW_R * real(i - 1, dp)) / real(n_points - 1, dp)
        term_beta = SCHWARZSCHILD_SHADOW_R**2 - alpha_coords(i)**2
        if (term_beta >= 0.0_dp) then
          beta_plus(i) = sqrt(term_beta)
          beta_minus(i) = -beta_plus(i)
        else
          beta_plus(i) = 0.0_dp
          beta_minus(i) = 0.0_dp
        end if
      end do
      return
    end if

    sin_th = sin(theta_obs)
    cos_th = cos(theta_obs)
    cot_th = cos_th / max(abs(sin_th), 1.0e-12_dp)
    if (sin_th < 0.0_dp) cot_th = -cot_th

    ! Equatorial photon orbit boundaries: r_p in [r1, r2]
    r_p_min = 2.0_dp * (1.0_dp + cos(2.0_dp / 3.0_dp * acos(-abs(a_eff))))
    r_p_max = 2.0_dp * (1.0_dp + cos(2.0_dp / 3.0_dp * acos(abs(a_eff))))

    dr_p = (r_p_max - r_p_min) / real(n_points - 1, dp)

    do i = 1, n_points
      r_p = r_p_min + real(i - 1, dp) * dr_p
      delta = r_p**2 - 2.0_dp * r_p + a_eff**2

      ! Conserved orbital parameters xi and eta
      xi = ( (r_p**2 - a_eff**2) - r_p * delta ) / ( a_eff * (r_p - 1.0_dp) )
      eta = ( r_p**3 * (4.0_dp * delta - r_p * (r_p - 1.0_dp)**2) ) / ( a_eff**2 * (r_p - 1.0_dp)**2 )

      ! Impact parameters on observer's sky
      alpha_coords(i) = -xi / sin_th
      term_beta = eta + a_eff**2 * cos_th**2 - xi**2 * cot_th**2

      if (term_beta >= 0.0_dp) then
        beta_plus(i) = sqrt(term_beta)
        beta_minus(i) = -beta_plus(i)
      else
        beta_plus(i) = 0.0_dp
        beta_minus(i) = 0.0_dp
      end if
    end do
  end subroutine kerr_shadow_boundary_analytic

  !> Symmetric discrete Hausdorff distance between adjacent-pixel crossing
  !> midpoints and the analytic critical curve, in the same impact units.
  !> Invalid, empty, full or clipped-to-screen masks have no certified contour.
  real(dp) function shadow_contour_discrepancy(spin, theta, alpha, beta, mask) result(error)
    real(dp), intent(in) :: spin, theta, alpha(:), beta(:)
    integer(i4), intent(in) :: mask(:,:)
    integer(i4), parameter :: n_curve=4097
    real(dp), allocatable :: ac(:),bp(:),bm(:),cx(:),cy(:),ex(:),ey(:)
    real(dp) :: angle, d
    integer :: i,j,n,m,nx,ny,allocation_status

    error=huge(1.0_dp)
    nx=size(alpha); ny=size(beta)
    if(nx<2.or.ny<2.or.nx>512.or.ny>512.or.size(mask,1)/=nx.or.size(mask,2)/=ny) return
    if (.not.ieee_is_finite(spin).or..not.ieee_is_finite(theta)) return
    if (abs(spin)>0.9999_dp.or.theta<=0.0_dp.or.theta>=PI) return
    if (.not.all(ieee_is_finite(alpha)).or..not.all(ieee_is_finite(beta))) return
    if (any(alpha(2:)<=alpha(:nx-1)).or.any(beta(2:)<=beta(:ny-1))) return
    if(any(mask/=0.and.mask/=1).or.all(mask==0).or.all(mask==1)) return
    if(any(mask(1,:)==1).or.any(mask(nx,:)==1).or.any(mask(:,1)==1).or.any(mask(:,ny)==1)) return

    allocate(ex(2*nx*ny),ey(2*nx*ny),ac(n_curve),bp(n_curve),bm(n_curve), &
             cx(2*n_curve),cy(2*n_curve),stat=allocation_status)
    if(allocation_status/=0) return
    n=0
    do j=1,ny
      do i=1,nx-1
        if(mask(i,j)==mask(i+1,j)) cycle
        n=n+1; ex(n)=0.5_dp*(alpha(i)+alpha(i+1)); ey(n)=beta(j)
      end do
    end do
    do j=1,ny-1
      do i=1,nx
        if(mask(i,j)==mask(i,j+1)) cycle
        n=n+1; ex(n)=alpha(i); ey(n)=0.5_dp*(beta(j)+beta(j+1))
      end do
    end do
    if(n==0) return
    m=0
    if(abs(spin)<1.0e-7_dp) then
      do i=1,2*n_curve
        angle=2.0_dp*PI*real(i-1,dp)/real(2*n_curve,dp)
        cx(i)=SCHWARZSCHILD_SHADOW_R*cos(angle); cy(i)=SCHWARZSCHILD_SHADOW_R*sin(angle)
      end do
      m=2*n_curve
    else
      call kerr_shadow_boundary_analytic(spin,theta,n_curve,ac,bp,bm)
      do i=1,n_curve
        ! The existing analytic routine represents invisible spherical
        ! orbits by zero beta; exclude those instead of inventing a chord
        ! across the observer's image plane.
        if(bp(i)<=0.0_dp.or..not.ieee_is_finite(ac(i)).or..not.ieee_is_finite(bp(i))) cycle
        m=m+1; cx(m)=ac(i); cy(m)=bp(i)
        m=m+1; cx(m)=ac(i); cy(m)=bm(i)
      end do
    end if
    if(m<4) return
    error=0.0_dp
    do i=1,n
      d=minval((ex(i)-cx(:m))**2+(ey(i)-cy(:m))**2)
      error=max(error,sqrt(d))
    end do
    do i=1,m
      d=minval((cx(i)-ex(:n))**2+(cy(i)-ey(:n))**2)
      error=max(error,sqrt(d))
    end do
  end function shadow_contour_discrepancy

  !> Evaluates numerical ray-traced Kerr shadow vs analytic boundary
  !> Returns maximum absolute error and logical verification flag
  subroutine verify_kerr_shadow_benchmark(spin, inclination_deg, camera_res, tol, max_error, passed)
    real(dp), intent(in) :: spin
    real(dp), intent(in) :: inclination_deg
    integer(i4), intent(in) :: camera_res
    real(dp), intent(in) :: tol
    real(dp), intent(out) :: max_error
    logical, intent(out) :: passed

    type(camera_t) :: camera
    type(kerr_bl_metric_t) :: metric
    type(ray_state_t) :: ray
    type(umbra_error_t) :: err_status
    integer(i4), allocatable :: shadow_mask(:,:)
    real(dp) :: fov_m, d_obs_m, r_horiz, r_escape, d_lambda, accepted_step
    integer(i4) :: ix, iy, step_idx, max_steps
    max_error=huge(1.0_dp); passed=.false.
    if(.not.ieee_is_finite(spin).or..not.ieee_is_finite(inclination_deg).or..not.ieee_is_finite(tol)) return
    if(abs(spin)>0.9999_dp.or.inclination_deg<=0.0_dp.or.inclination_deg>=180.0_dp.or.tol<0.0_dp) return
    if(camera_res<4.or.camera_res>512) return

    metric%mass = 1.0_dp
    metric%spin = spin
    r_horiz = metric%horizon_outer() + 0.01_dp
    r_escape = 200.0_dp
    fov_m = 16.0_dp
    d_obs_m = 100.0_dp
    d_lambda = 0.1_dp
    ! Allow an escaping ray to travel from r=100 through periapsis to r=200.
    ! An unresolved ray is not evidence of either capture or escape.
    max_steps = 6000

    allocate(shadow_mask(camera_res, camera_res))
    shadow_mask = 0

    call camera%init(d_obs_m, inclination_deg, fov_m, camera_res, camera_res, err_status)

    do iy = 1, camera_res
      do ix = 1, camera_res
        call camera%spawn_ray(ix, iy, metric, ray, err_status)
        if (err_status%failed()) then
          max_error=huge(1.0_dp); passed=.false.
          call camera%free()
          return
        end if
        do step_idx = 1, max_steps
          call integrate_geodesic_step_guarded(metric, ray, d_lambda, r_horiz, r_escape, accepted_step, err_status)
          if (err_status%failed()) then
            max_error=huge(1.0_dp); passed=.false.
            call camera%free()
            return
          end if
          if (ray%terminated) exit
        end do
        if (.not.ray%terminated.or.(.not.ray%captured_by_horizon.and..not.ray%escaped_to_infinity)) then
          call camera%free()
          return
        end if
        if (ray%captured_by_horizon) then
          shadow_mask(ix, iy) = 1
        end if
      end do
    end do

    max_error=shadow_contour_discrepancy(spin,camera%theta_obs,camera%alpha_grid,camera%beta_grid,shadow_mask)
    passed=ieee_is_finite(max_error).and.max_error<huge(1.0_dp).and.max_error<=tol

    call camera%free()
    deallocate(shadow_mask)

    if (max_error > tol) passed = .false.
  end subroutine verify_kerr_shadow_benchmark

end module umbra_bench_kerr_shadow
