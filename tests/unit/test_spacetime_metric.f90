!> Unit tests for spacetime metrics and 3+1 ADM decompositions
module test_spacetime_metric
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PI
  use umbra_error, only: umbra_error_t, UMBRA_ERR_HORIZON_PENETRATED, UMBRA_ERR_SINGULAR_METRIC
  use umbra_camera, only: camera_t
  use umbra_geodesic_integrator, only: ray_state_t, integrate_geodesic_step_rk4, integrate_geodesic_step_guarded
  use umbra_radiative_transfer, only: render_black_hole_shadow
  use umbra_metric_base, only: metric_3p1_t
  use umbra_connection, only: compute_metric_derivatives
  use umbra_geodesic_integrator, only: geodesic_equations_of_motion, geodesic_hamiltonian
  use umbra_minkowski, only: minkowski_metric_t
  use umbra_schwarzschild, only: schwarzschild_metric_t
  use umbra_kerr_bl, only: kerr_bl_metric_t
  use umbra_kerr_ks, only: kerr_ks_metric_t
  use test_framework, only: test_suite_t, assert_true, assert_close_dp
  implicit none
  private

  public :: run_test_spacetime_metric

contains

  subroutine run_test_spacetime_metric(suite)
    type(test_suite_t), intent(inout) :: suite
    type(minkowski_metric_t) :: mink
    type(schwarzschild_metric_t) :: schw
    type(kerr_bl_metric_t) :: kerr
    type(kerr_ks_metric_t) :: ks
    type(metric_3p1_t) :: m
    real(dp), dimension(0:3) :: x
    real(dp) :: r_plus, r_minus, r_ergo

    ! Test 1: Minkowski flat metric determinant and lapse
    x = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp]
    call mink%eval(x, m)
    call assert_close_dp(suite, m%alpha, 1.0_dp, 1.0e-14_dp, "Minkowski lapse alpha = 1.0")
    call assert_close_dp(suite, m%det_gamma, 1.0_dp, 1.0e-14_dp, "Minkowski det(gamma) = 1.0")
    call assert_close_dp(suite, m%sqrt_det_gamma, 1.0_dp, 1.0e-14_dp, "Minkowski sqrt(det(gamma)) = 1.0")

    ! Test 2: Schwarzschild lapse at r = 4M (alpha = sqrt(1 - 2M/r) = sqrt(0.5) ~ 0.7071)
    schw%mass = 1.0_dp
    x = [0.0_dp, 4.0_dp, 0.5_dp * PI, 0.0_dp]
    call schw%eval(x, m)
    call assert_close_dp(suite, m%alpha, sqrt(0.5_dp), 1.0e-12_dp, "Schwarzschild lapse at r=4M")

    ! Test 3: Kerr BL horizons for a=0.8M (r+ = 1 + sqrt(1 - 0.64) = 1.6, r- = 0.4)
    kerr%mass = 1.0_dp
    kerr%spin = 0.8_dp
    r_plus = kerr%horizon_outer()
    r_minus = kerr%horizon_inner()
    call assert_close_dp(suite, r_plus, 1.6_dp, 1.0e-14_dp, "Kerr outer horizon r+ = 1.6")
    call assert_close_dp(suite, r_minus, 0.4_dp, 1.0e-14_dp, "Kerr inner horizon r- = 0.4")

    ! Test 4: Kerr ergosphere on equator theta=pi/2 (r_E = 2.0 for all spin)
    r_ergo = kerr%ergosphere_radius(0.5_dp * PI)
    call assert_close_dp(suite, r_ergo, 2.0_dp, 1.0e-14_dp, "Kerr equatorial ergosphere r_E = 2.0")

    ! Test 5: Kerr-Schild regularity at horizon r = r+
    ks%mass = 1.0_dp
    ks%spin = 0.8_dp
    x = [0.0_dp, 1.6_dp, 0.0_dp, 0.0_dp] ! On horizon
    call ks%eval(x, m)
    call assert_true(suite, m%alpha > 0.0_dp, "Kerr-Schild horizon lapse > 0")
    call assert_true(suite, m%sqrt_det_gamma > 0.0_dp, "Kerr-Schild horizon sqrt_det_gamma > 0")
    call test_kerr_bl_domain(suite, kerr)
    call test_metric_derivative_scale(suite,schw)
    call test_schwarzschild_domain(suite)
  end subroutine run_test_spacetime_metric

  subroutine test_schwarzschild_domain(suite)
    type(test_suite_t), intent(inout) :: suite
    type(schwarzschild_metric_t) :: schw
    type(umbra_error_t) :: err
    type(metric_3p1_t) :: m
    type(ray_state_t) :: ray,before
    real(dp) :: x(0:3), dg(0:3,0:3,0:3), f
    integer :: i
    real(dp), parameter :: radii(3)=[1.9_dp,2.0_dp,2.0000005_dp]
    real(dp), parameter :: throat(3)=[0.4999995_dp,0.5_dp,0.5000005_dp]
    real(dp), parameter :: sheets(2)=[0.25_dp,1.0_dp]
    schw%mass=1.0_dp
    do i=1,3
      x=[0.0_dp,radii(i),PI/2.0_dp,0.0_dp]
      call schw%eval(x,m,err)
      print *, "Schwarzschild standard domain",x(1),err%code
      call assert_true(suite,err%code==UMBRA_ERR_HORIZON_PENETRATED,"standard interior/horizon/margin rejected")
    end do
    x(1)=4.0_dp;call schw%eval(x,m,err)
    call assert_true(suite,err%ok(),"valid exterior clears prior status")
    call assert_close_dp(suite,m%g_down(1,1)*m%g_up(1,1),1.0_dp,1.0e-13_dp,"exterior radial inverse identity")

    ! Center is valid but the stencil's outer negative sample is forbidden.
    x(1)=2.000015_dp;call compute_metric_derivatives(schw,x,dg,err)
    call assert_true(suite,err%code==UMBRA_ERR_HORIZON_PENETRATED,"failed stencil forwards original horizon error")
    call assert_close_dp(suite,maxval(abs(dg)),0.0_dp,0.0_dp,"failed stencil publishes no partial derivative")

    ! An ingoing E=1 radial null ray must not mutate when an RK4 stage
    ! crosses the standard chart's exterior boundary.
    ray%x=[0.0_dp,2.02_dp,PI/2.0_dp,0.0_dp]
    f=1.0_dp-2.0_dp/ray%x(1);ray%p=[-1.0_dp,-1.0_dp/f,0.0_dp,0.0_dp]
    before=ray
    call integrate_geodesic_step_rk4(schw,ray,0.1_dp,2.01_dp,100.0_dp,err)
    call assert_true(suite,err%code==UMBRA_ERR_HORIZON_PENETRATED,"Schwarzschild RK4 stage rejects horizon crossing")
    call assert_true(suite,maxval(abs(ray%x-before%x))<=0.0_dp.and.maxval(abs(ray%p-before%p))<=0.0_dp.and. &
      abs(ray%affine_lambda-before%affine_lambda)<=0.0_dp.and..not.ray%terminated,"failed RK4 leaves ray unchanged")

    ! Isotropic coordinates cover two exterior sheets separated by the
    ! degenerate throat. Both valid sheets remain usable.
    schw%isotropic_coords=.true.
    do i=1,3
      x(1)=throat(i);call schw%eval(x,m,err)
      print *, "Schwarzschild isotropic throat",x(1),err%code
      call assert_true(suite,err%code==UMBRA_ERR_HORIZON_PENETRATED,"isotropic throat guard rejected")
    end do
    do i=1,2
      x(1)=sheets(i);call schw%eval(x,m,err)
      call assert_true(suite,err%ok(),"valid isotropic exterior sheet")
      call assert_close_dp(suite,m%alpha,1.0_dp/3.0_dp,1.0e-13_dp,"reciprocal isotropic radii have equal lapse")
    end do
    x(1)=0.0_dp;call schw%eval(x,m,err)
    call assert_true(suite,err%code==UMBRA_ERR_SINGULAR_METRIC,"nonpositive isotropic coordinate rejected")
    x(1)=ieee_value(0.0_dp,ieee_quiet_nan);call schw%eval(x,m,err)
    call assert_true(suite,err%code==UMBRA_ERR_SINGULAR_METRIC,"nonfinite coordinate rejected")
  end subroutine test_schwarzschild_domain

  subroutine test_metric_derivative_scale(suite,schw)
    type(test_suite_t), intent(inout) :: suite
    type(schwarzschild_metric_t), intent(in) :: schw
    type(umbra_error_t) :: err
    real(dp) :: dg(0:3,0:3,0:3), x(0:3), p(0:3), dx(0:3), dpdt(0:3), h, r, f
    real(dp), parameter :: radii(4)=[10.0_dp,1.0e6_dp,1.0e12_dp,1.0e16_dp]
    integer :: i
    do i=1,size(radii)
      r=radii(i)
      x=[0.0_dp,r,PI/3.0_dp,0.7_dp]
      call compute_metric_derivatives(schw,x,dg,err)
      print *, "Schwarzschild angular radius derivative",r,dg(2,2,1),2.0_dp*r, maxval(abs(dg(:,:,3)))
      call assert_true(suite,err%ok(),"Schwarzschild exterior derivatives succeed")
      call assert_close_dp(suite,dg(2,2,1)/(2.0_dp*r),1.0_dp,2.0e-7_dp,"angular radius derivative across scales")
      call assert_close_dp(suite,maxval(abs(dg(:,:,3))),0.0_dp,0.0_dp,"axisymmetry has exactly zero phi derivative")
    end do

    ! Ingoing Schwarzschild radial null ray with E=1 and p_phi=0.
    r=10.0_dp; f=1.0_dp-2.0_dp/r
    x=[0.0_dp,r,PI/3.0_dp,0.7_dp]
    p=[-1.0_dp,-1.0_dp/f,0.0_dp,0.0_dp]
    call geodesic_hamiltonian(schw,x,p,h,err)
    call assert_close_dp(suite,h,0.0_dp,1.0e-13_dp,"radial null initial Hamiltonian")
    call geodesic_equations_of_motion(schw,x,p,dx,dpdt,err)
    call assert_close_dp(suite,dx(1),-1.0_dp,1.0e-13_dp,"radial null coordinate velocity")
    call assert_close_dp(suite,dpdt(1),-2.0_dp/(r*r*f*f),1.0e-8_dp,"radial null canonical force")
    call assert_close_dp(suite,dpdt(0),0.0_dp,0.0_dp,"stationary Killing momentum")
    call assert_close_dp(suite,dpdt(3),0.0_dp,0.0_dp,"axisymmetric Killing momentum")
  end subroutine test_metric_derivative_scale

  subroutine test_kerr_bl_domain(suite, kerr)
    type(test_suite_t), intent(inout) :: suite
    type(kerr_bl_metric_t), intent(in) :: kerr
    type(metric_3p1_t) :: m
    type(umbra_error_t) :: err
    type(camera_t) :: camera
    type(ray_state_t) :: ray, before
    real(dp) :: r_plus, offsets(3), x(0:3), accepted_step
    integer(i4) :: i, outcome(3), spawn_outcome, render_outcome, rk_outcome
    logical :: valid_metric, valid_spawn, unchanged, image_preserved, valid_render, recovered

    r_plus = kerr%horizon_outer()
    offsets = [-0.1_dp, 0.0_dp, 1.0e-5_dp]
    do i=1,3
      x = [0.0_dp, r_plus+offsets(i), 0.5_dp*PI, 0.0_dp]
      call kerr%eval(x, m, err)
      outcome(i) = err%code
    end do
    x(1) = r_plus + 0.02_dp
    call kerr%eval(x, m, err)
    valid_metric = err%ok() .and. m%alpha > 0.0_dp

    call camera%init(r_plus-0.1_dp, 90.0_dp, 1.0_dp, 1_i4, 1_i4, err)
    call camera%spawn_ray(1_i4, 1_i4, kerr, ray, err)
    spawn_outcome = err%code
    camera%intensity_map = 7.0_dp
    call render_black_hole_shadow(camera, kerr, 2.3e11_dp, r_plus+0.01_dp, 20.0_dp, 0.001_dp, 1_i4, err)
    render_outcome = err%code
    image_preserved = maxval(abs(camera%intensity_map-7.0_dp)) <= 0.0_dp

    call camera%init(r_plus+0.02_dp, 90.0_dp, 1.0_dp, 1_i4, 1_i4, err)
    call camera%spawn_ray(1_i4, 1_i4, kerr, ray, err)
    valid_spawn = err%ok() .and. ray%p(1) < 0.0_dp
    before = ray
    call integrate_geodesic_step_rk4(kerr, ray, 0.1_dp, r_plus+0.01_dp, 20.0_dp, err)
    rk_outcome = err%code
    unchanged = maxval(abs(ray%x-before%x)) <= 0.0_dp .and. maxval(abs(ray%p-before%p)) <= 0.0_dp .and. &
                abs(ray%affine_lambda-before%affine_lambda) <= 0.0_dp .and. &
                (ray%terminated .eqv. before%terminated)

    ray=before
    recovered=.true.
    do i=1,100
      call integrate_geodesic_step_guarded(kerr, ray, 0.1_dp, r_plus+0.01_dp, 20.0_dp, accepted_step, err)
      if (err%failed() .or. accepted_step <= 0.0_dp .or. accepted_step > 0.1_dp) then
        recovered=.false.
        exit
      end if
      if (ray%terminated) exit
    end do
    recovered=recovered .and. ray%captured_by_horizon .and. ray%x(1) <= r_plus+0.01_dp

    call camera%init(6.0_dp, 90.0_dp, 1.0_dp, 1_i4, 1_i4, err)
    camera%intensity_map = -1.0_dp
    call render_black_hole_shadow(camera, kerr, 2.3e11_dp, r_plus+0.01_dp, 20.0_dp, 0.001_dp, 1_i4, err)
    valid_render = err%ok() .and. minval(camera%intensity_map) >= 0.0_dp
    call camera%free()
    print *, "BL domain outcomes: ", outcome, spawn_outcome, render_outcome, rk_outcome
    print *, "BL error preservation and exterior controls: ", image_preserved, unchanged, valid_metric, valid_spawn, valid_render
    call assert_true(suite, all(outcome == UMBRA_ERR_HORIZON_PENETRATED), "BL rejects interior, horizon and guard margin")
    call assert_true(suite, valid_metric, "BL valid exterior evaluation clears previous error")
    call assert_true(suite, spawn_outcome == UMBRA_ERR_HORIZON_PENETRATED, "camera preserves BL domain error")
    call assert_true(suite, render_outcome == UMBRA_ERR_HORIZON_PENETRATED, "render preserves BL domain error")
    call assert_true(suite, image_preserved, "failed render does not replace prior intensity map")
    call assert_true(suite, valid_spawn, "valid exterior camera spawns inward ray")
    call assert_true(suite, rk_outcome == UMBRA_ERR_HORIZON_PENETRATED, "real BL RK4 stage cannot cross domain")
    call assert_true(suite, unchanged, "failed real BL RK4 stage does not mutate ray")
    call assert_true(suite, valid_render, "valid exterior render replaces previous image")
    call assert_true(suite, recovered, "bounded guarded retry reaches the requested exterior cutoff")
  end subroutine test_kerr_bl_domain

end module test_spacetime_metric
