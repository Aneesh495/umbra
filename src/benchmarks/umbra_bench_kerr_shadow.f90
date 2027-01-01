!> Kerr black hole shadow benchmark
!> Compares numerical ray-traced shadow silhouettes against Bardeen (1973) analytic bounds
module umbra_bench_kerr_shadow
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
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
  public :: shadow_benchmark_profile_t

  type :: shadow_benchmark_profile_t
    integer(i4) :: captured=0, escaped=0, unresolved=0, failed=0
    integer(i4) :: step_limit=0
    real(dp) :: requested_step=0.0_dp
    integer(kind=8) :: accepted_steps=0
    integer(kind=8) :: reduced_steps=0
  end type

  real(dp), parameter :: SCHWARZSCHILD_SHADOW_R = 5.196152422706632_dp ! 3 * sqrt(3)

contains

  !> Returns exact Schwarzschild shadow radius in geometric units (M=1)
  pure function kerr_shadow_radius_schwarzschild() result(r_shad)
    real(dp) :: r_shad
    r_shad = SCHWARZSCHILD_SHADOW_R
  end function kerr_shadow_radius_schwarzschild

  !> Computes Bardeen (1973) analytic celestial coordinates (alpha, beta) for Kerr shadow
  !> Given black hole spin parameter a (in [-1, 1]) and observer inclination theta_obs (radians)
  pure subroutine critical_impact(a,theta,r,xi,beta2)
    real(dp), intent(in) :: a,theta,r
    real(dp), intent(out) :: xi,beta2
    real(dp) :: delta,eta,cot
    delta=r*r-2.0_dp*r+a*a
    xi=((r*r-a*a)-r*delta)/(a*(r-1.0_dp))
    eta=r**3*(4.0_dp*delta-r*(r-1.0_dp)**2)/(a*a*(r-1.0_dp)**2)
    cot=cos(theta)/sin(theta)
    beta2=eta+a*a*cos(theta)**2-xi*xi*cot*cot
  end subroutine critical_impact

  subroutine kerr_shadow_boundary_analytic(a,theta_obs,n_points,alpha_coords,beta_plus,beta_minus,valid)
    real(dp), intent(in) :: a,theta_obs
    integer(i4), intent(in) :: n_points
    real(dp), intent(out) :: alpha_coords(n_points),beta_plus(n_points),beta_minus(n_points)
    logical, intent(out), optional :: valid
    real(dp) :: r_min,r_max,lo,hi,mid,center,left,right,xi,xi_left,beta2,r,f,invalid
    integer :: i,iter

    if(present(valid))valid=.false.
    invalid=ieee_value(0.0_dp,ieee_quiet_nan)
    alpha_coords=invalid;beta_plus=invalid;beta_minus=invalid
    if(n_points<2.or..not.ieee_is_finite(a).or..not.ieee_is_finite(theta_obs))return
    if(abs(a)>0.9999_dp.or.theta_obs<=0.0_dp.or.theta_obs>=PI)return
    if(abs(a)<1.0e-7_dp)then
      do i=1,n_points
        f=real(i-1,dp)/real(n_points-1,dp)
        alpha_coords(i)=-SCHWARZSCHILD_SHADOW_R*cos(PI*f)
        beta_plus(i)=SCHWARZSCHILD_SHADOW_R*sin(PI*f)
        beta_minus(i)=-beta_plus(i)
      end do
      beta_plus(1)=0.0_dp;beta_plus(n_points)=0.0_dp
      beta_minus(1)=0.0_dp;beta_minus(n_points)=0.0_dp
      if(present(valid))valid=.true.
      return
    end if
    if(abs(sin(theta_obs))<1.0e-8_dp)return

    ! Equatorial prograde/retrograde photon orbits bound the radii.
    ! For an inclined observer only the subinterval with beta^2>=0
    ! appears on screen. Locate an interior xi=0 orbit first, then
    ! bracket the two visible endpoints; do not turn excluded samples
    ! into beta=0 chords.
    r_min=2.0_dp*(1.0_dp+cos(2.0_dp/3.0_dp*acos(-abs(a))))
    r_max=2.0_dp*(1.0_dp+cos(2.0_dp/3.0_dp*acos(abs(a))))
    call critical_impact(a,theta_obs,r_min,xi_left,beta2)
    call critical_impact(a,theta_obs,r_max,xi,beta2)
    if(.not.ieee_is_finite(xi_left).or..not.ieee_is_finite(xi).or.xi_left*xi>=0.0_dp)return
    lo=r_min;hi=r_max
    do iter=1,64
      mid=0.5_dp*(lo+hi)
      call critical_impact(a,theta_obs,mid,xi,beta2)
      if(xi*xi_left>0.0_dp)then
        lo=mid
      else
        hi=mid
      end if
    end do
    center=0.5_dp*(lo+hi)
    call critical_impact(a,theta_obs,center,xi,beta2)
    if(.not.ieee_is_finite(beta2).or.beta2<=0.0_dp)return

    lo=r_min;hi=center
    do iter=1,64
      mid=0.5_dp*(lo+hi)
      call critical_impact(a,theta_obs,mid,xi,beta2)
      if(beta2<0.0_dp)then
        lo=mid
      else
        hi=mid
      end if
    end do
    left=hi
    lo=center;hi=r_max
    do iter=1,64
      mid=0.5_dp*(lo+hi)
      call critical_impact(a,theta_obs,mid,xi,beta2)
      if(beta2>=0.0_dp)then
        lo=mid
      else
        hi=mid
      end if
    end do
    right=lo
    if(right<=left)return

    ! Cosine-spaced radii concentrate samples near both turning points
    ! where beta is approximately proportional to the square root of
    ! distance from the endpoint.
    do i=1,n_points
      f=0.5_dp*(1.0_dp-cos(PI*real(i-1,dp)/real(n_points-1,dp)))
      r=left+(right-left)*f
      call critical_impact(a,theta_obs,r,xi,beta2)
      if(.not.ieee_is_finite(xi).or..not.ieee_is_finite(beta2).or.beta2<-1.0e-8_dp)then
        alpha_coords=invalid;beta_plus=invalid;beta_minus=invalid
        return
      end if
      alpha_coords(i)=-xi/sin(theta_obs)
      beta_plus(i)=sqrt(max(0.0_dp,beta2))
      beta_minus(i)=-beta_plus(i)
    end do
    beta_plus(1)=0.0_dp;beta_plus(n_points)=0.0_dp
    beta_minus(1)=0.0_dp;beta_minus(n_points)=0.0_dp
    if(present(valid))valid=.true.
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
    logical :: curve_valid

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
      call kerr_shadow_boundary_analytic(spin,theta,n_curve,ac,bp,bm,curve_valid)
      if(.not.curve_valid)return
      do i=1,n_curve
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
  subroutine verify_kerr_shadow_benchmark(spin, inclination_deg, camera_res, tol, max_error, passed, &
      profile, step_size, local_tolerance)
    real(dp), intent(in) :: spin
    real(dp), intent(in) :: inclination_deg
    integer(i4), intent(in) :: camera_res
    real(dp), intent(in) :: tol
    real(dp), intent(out) :: max_error
    logical, intent(out) :: passed
    type(shadow_benchmark_profile_t), intent(out), optional :: profile
    real(dp), intent(in), optional :: step_size, local_tolerance

    type(camera_t) :: camera
    type(kerr_bl_metric_t) :: metric
    type(ray_state_t) :: ray
    type(umbra_error_t) :: err_status
    integer(i4), allocatable :: shadow_mask(:,:)
    real(dp) :: fov_m, d_obs_m, r_horiz, r_escape, d_lambda, accepted_step
    integer(i4) :: ix, iy, step_idx, max_steps
    max_error=huge(1.0_dp); passed=.false.
    if(present(profile))profile=shadow_benchmark_profile_t()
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
    if(present(step_size))then
      if(.not.ieee_is_finite(step_size).or.step_size<0.025_dp.or.step_size>0.1_dp)return
      d_lambda=step_size
    end if
    if(present(local_tolerance))then
      if(.not.ieee_is_finite(local_tolerance).or.local_tolerance<=0.0_dp)return
    end if
    ! Allow an escaping ray to travel from r=100 through periapsis to r=200.
    ! An unresolved ray is not evidence of either capture or escape.
    max_steps = ceiling(600.0_dp/d_lambda,kind=i4)
    if(present(profile))then
      profile%step_limit=max_steps;profile%requested_step=d_lambda
    end if

    allocate(shadow_mask(camera_res, camera_res))
    shadow_mask = 0

    call camera%init(d_obs_m, inclination_deg, fov_m, camera_res, camera_res, err_status)
    if(err_status%failed())then
      if(present(profile))profile%failed=1
      call camera%free()
      return
    end if

    do iy = 1, camera_res
      do ix = 1, camera_res
        call camera%spawn_ray(ix, iy, metric, ray, err_status)
        if (err_status%failed()) then
          if(present(profile))profile%failed=profile%failed+1
          max_error=huge(1.0_dp); passed=.false.
          call camera%free()
          return
        end if
        do step_idx = 1, max_steps
          call integrate_geodesic_step_guarded(metric, ray, d_lambda, r_horiz, r_escape, accepted_step, &
              err_status, local_tolerance)
          if (err_status%failed()) then
            if(present(profile))profile%failed=profile%failed+1
            max_error=huge(1.0_dp); passed=.false.
            call camera%free()
            return
          end if
          if(present(profile))then
            profile%accepted_steps=profile%accepted_steps+1
            if(accepted_step<d_lambda)profile%reduced_steps=profile%reduced_steps+1
          end if
          if (ray%terminated) exit
        end do
        if (.not.ray%terminated.or.(.not.ray%captured_by_horizon.and..not.ray%escaped_to_infinity)) then
          if(present(profile))profile%unresolved=profile%unresolved+1
          call camera%free()
          return
        end if
        if (ray%captured_by_horizon) then
          shadow_mask(ix, iy) = 1
          if(present(profile))profile%captured=profile%captured+1
        else
          if(present(profile))profile%escaped=profile%escaped+1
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
