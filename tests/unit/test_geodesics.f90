!> Unit tests for Kerr null geodesic integration and Carter constant invariant
module test_geodesics
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PI, SI_ME, SI_E, SI_C
  use umbra_synchrotron, only: compute_synchrotron_absorptivity, compute_synchrotron_emissivity
  use umbra_bench_kerr_shadow, only: verify_kerr_shadow_benchmark, shadow_contour_discrepancy, kerr_shadow_boundary_analytic, &
      shadow_benchmark_profile_t
  use umbra_kerr_bl, only: kerr_bl_metric_t
  use umbra_geodesic_integrator, only: ray_state_t, integrate_geodesic_step_rk4, geodesic_hamiltonian, &
                                      geodesic_equations_of_motion, integrate_geodesic_step_guarded
  use umbra_metric_base, only: metric_3p1_t, spacetime_metric_t
  use umbra_connection, only: compute_metric_derivatives
  use umbra_carter_constant, only: compute_carter_constant
  use umbra_error, only: umbra_error_t, UMBRA_ERR_SINGULAR_METRIC
  use umbra_polarimetry, only: stokes_vector_t, integrate_polarized_transfer_step
  use test_framework, only: test_suite_t, assert_true, assert_close_dp, assert_ok
  implicit none
  private

  public :: run_test_geodesics

  ! Deterministic flat geometry with a restricted radial domain. The packet
  ! is initialized even on error so old tests expose the error propagation
  ! defect without relying on uninitialized arithmetic.
  type, extends(spacetime_metric_t) :: bounded_flat_metric_t
    real(dp) :: lower=0.0_dp
  contains
    procedure :: eval => bounded_eval
    procedure :: to_cartesian => bounded_cart
  end type

contains

  subroutine bounded_eval(this,x,m,err)
    class(bounded_flat_metric_t), intent(in) :: this
    real(dp), dimension(0:3), intent(in) :: x
    type(metric_3p1_t), intent(out) :: m
    type(umbra_error_t), intent(inout), optional :: err
    integer :: k
    m%alpha=1.0_dp
    m%beta_up=0.0_dp; m%beta_down=0.0_dp
    m%gamma_down=0.0_dp; m%gamma_up=0.0_dp
    m%g_down=0.0_dp; m%g_up=0.0_dp
    m%g_down(0,0)=-1.0_dp; m%g_up(0,0)=-1.0_dp
    do k=1,3
      m%gamma_down(k,k)=1.0_dp; m%gamma_up(k,k)=1.0_dp
      m%g_down(k,k)=1.0_dp; m%g_up(k,k)=1.0_dp
    end do
    m%det_gamma=1.0_dp; m%sqrt_det_gamma=1.0_dp; m%sqrt_det_g=1.0_dp
    if (present(err)) then
      if (x(1) < this%lower) then
        call err%set(UMBRA_ERR_SINGULAR_METRIC,"outside bounded flat fixture","bounded_eval")
      else
        call err%clear()
      end if
    end if
  end subroutine

  pure subroutine bounded_cart(this,x,x_cart)
    class(bounded_flat_metric_t), intent(in) :: this
    real(dp), dimension(0:3), intent(in) :: x
    real(dp), dimension(0:3), intent(out) :: x_cart
    x_cart=x
  end subroutine


  subroutine run_test_geodesics(suite)
    type(test_suite_t), intent(inout) :: suite
    type(kerr_bl_metric_t) :: metric
    type(ray_state_t) :: ray
    type(umbra_error_t) :: err
    real(dp) :: h_val, q_init, q_now, d_lambda, r_horiz, r_escape
    integer(i4) :: step

    metric%mass = 1.0_dp
    metric%spin = 0.9_dp
    r_horiz = metric%horizon_outer() + 0.01_dp
    r_escape = 200.0_dp
    d_lambda = 0.05_dp

    ! Initial ray at r=20M, inclined at theta=pi/3 (60 deg)
    ray%x = [0.0_dp, 20.0_dp, PI / 3.0_dp, 0.0_dp]
    ray%p = [-1.0_dp, -0.98_dp, 0.15_dp, 3.5_dp]
    ray%affine_lambda = 0.0_dp
    ray%terminated = .false.
    ray%captured_by_horizon = .false.
    ray%escaped_to_infinity = .false.

    ! Evaluate initial Hamiltonian and Carter constant
    call geodesic_hamiltonian(metric, ray%x, ray%p, h_val, err)
    call assert_ok(suite, err, "Geodesic Hamiltonian evaluation status OK")

    q_init = compute_carter_constant(metric%mass, metric%spin, ray%x(1), ray%x(2), &
                                     ray%p(0), ray%p(1), ray%p(2), ray%p(3))

    ! Integrate 20 RK4 steps
    do step = 1, 20
      call integrate_geodesic_step_rk4(metric, ray, d_lambda, r_horiz, r_escape, err)
      if (ray%terminated) exit
    end do

    ! Evaluate final Carter constant
    q_now = compute_carter_constant(metric%mass, metric%spin, ray%x(1), ray%x(2), &
                                    ray%p(0), ray%p(1), ray%p(2), ray%p(3))

    ! Test 1: Carter constant conserved to within RK4 local discretization error (< 5e-4)
    call assert_close_dp(suite, q_now, q_init, 5.0e-4_dp, "Carter constant invariant conservation")

    ! Test 2: Ray propagates inward toward black hole (r decreases initially)
    call assert_true(suite, ray%x(1) < 20.0_dp, "Null ray propagates inward toward black hole")
    call test_polarized_transfer(suite)
    call test_polarization_fraction_scale(suite)
    call test_faraday_near_full_turn(suite)
    call test_absorption_exponent_range(suite)
    call test_emission_tail_range(suite)
    call test_hamiltonian_contraction(suite)
    call test_metric_error_transaction(suite)
    call test_rotating_shadow_measurement(suite)
    call test_visible_shadow_curve(suite)
    call test_rotating_shadow_resolution(suite)
    call test_local_radial_control(suite)
  end subroutine run_test_geodesics

  subroutine test_local_radial_control(suite)
    type(test_suite_t),intent(inout)::suite
    type(kerr_bl_metric_t)::metric
    type(ray_state_t)::ray,before
    type(umbra_error_t)::err
    type(shadow_benchmark_profile_t)::profile
    real(dp)::accepted,expected_r,expected_pr,h,discrepancy
    logical::passed
    metric%mass=1.0_dp;metric%spin=0.0_dp
    ray%x=[0.0_dp,4.0_dp,PI/2,0.0_dp]
    ray%p=[-1.0_dp,-2.0_dp,0.0_dp,0.0_dp]
    before=ray
    ! For an inward radial Schwarzschild photon E=1, dr/dlambda=-1
    ! and p_r=-1/(1-2/r). This oracle does not call the integrator.
    call integrate_geodesic_step_guarded(metric,ray,1.0_dp,2.01_dp,200.0_dp,accepted,err,1.0e-8_dp)
    expected_r=4.0_dp-accepted
    expected_pr=-1.0_dp/(1.0_dp-2.0_dp/expected_r)
    call geodesic_hamiltonian(metric,ray%x,ray%p,h)
    write(*,'(A,ES22.14,A,ES22.14,A,ES22.14)') "controlled radial step=",accepted, &
       " p_r error=",abs(ray%p(1)-expected_pr)," radial error=",abs(ray%x(1)-expected_r)
    call assert_ok(suite,err,"local radial control succeeds")
    call assert_true(suite,accepted>0.0_dp.and.accepted<1.0_dp, &
        "local error budget reduces a large but exterior RK4 trial")
    call assert_true(suite,abs(ray%x(1)-expected_r)<1.0e-6_dp.and. &
        abs(ray%p(1)-expected_pr)<1.0e-6_dp.and.abs(h)<1.0e-6_dp, &
        "controlled radial ray matches independent Schwarzschild null solution")
    ray=before
    call integrate_geodesic_step_guarded(metric,ray,1.0_dp,2.01_dp,200.0_dp,accepted,err,-1.0_dp)
    call assert_true(suite,err%failed().and.abs(accepted)<=tiny(1.0_dp).and. &
        maxval(abs(ray%x-before%x))<=tiny(1.0_dp).and.maxval(abs(ray%p-before%p))<=tiny(1.0_dp).and. &
        abs(ray%affine_lambda-before%affine_lambda)<=tiny(1.0_dp), &
        "invalid local tolerance does not mutate ray")
    ! Exercise the actual camera/trace path with opt-in local error control.
    call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,8_i4,2.0_dp,discrepancy,passed, &
        profile,local_tolerance=1.0e-4_dp)
    write(*,'(A,I0,A,I0,A,ES22.14)') "controlled shadow reduced steps=",profile%reduced_steps, &
        " accepted=",profile%accepted_steps," discrepancy=",discrepancy
    call assert_true(suite,profile%captured+profile%escaped==64.and. &
        profile%unresolved==0.and.profile%failed==0.and.profile%reduced_steps>0.and.passed, &
        "optional local control classifies real shadow rays and records reductions")
  end subroutine test_local_radial_control



  subroutine test_rotating_shadow_measurement(suite)
    type(test_suite_t), intent(inout) :: suite
    real(dp) :: measured, good, shifted, grid(48)
    integer(i4) :: mask(48,48)
    integer :: i,j
    logical :: passed
    ! Very coarse pixels cannot establish a 0.1M bound by fiat.
    call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,8_i4,0.1_dp,measured,passed)
    write(*,'(A,ES22.14,A,L1)') "rotating shadow measured error=",measured," passed=",passed
    call assert_true(suite,.not.passed.and.measured>0.1_dp, &
        "coarse rotating shadow does not certify hardcoded tenth-mass accuracy")
    ! Independent exact circular mask: the known radius is 3*sqrt(3), not
    ! a value generated by the contour comparator itself.
    do i=1,48
      grid(i)=-8.0_dp+(real(i,dp)-0.5_dp)/3.0_dp
    end do
    do j=1,48
      do i=1,48
        mask(i,j)=merge(1_i4,0_i4,grid(i)**2+grid(j)**2<27.0_dp)
      end do
    end do
    good=shadow_contour_discrepancy(0.0_dp,PI/2,grid,grid,mask)
    shifted=shadow_contour_discrepancy(0.7_dp,PI/2,grid,grid,mask)
    call assert_true(suite,good>0.0_dp.and.good<0.4_dp,"resolved circular mask measures pixel-scale discrepancy")
    call assert_true(suite,shifted>good+0.4_dp.and.shifted<huge(1.0_dp), &
        "same circular mask disagrees with rotating analytic contour")
    mask=0
    call assert_true(suite,shadow_contour_discrepancy(0.0_dp,PI/2,grid,grid,mask)>=huge(1.0_dp), &
        "empty contour rejected")
    mask=1
    call assert_true(suite,shadow_contour_discrepancy(0.0_dp,PI/2,grid,grid,mask)>=huge(1.0_dp), &
        "full contour rejected")
  end subroutine

  subroutine test_visible_shadow_curve(suite)
    type(test_suite_t), intent(inout) :: suite
    real(dp) :: a(81),b(81),lower(81),am(81),bm(81),lm(81),measured
    logical :: passed,valid
    call kerr_shadow_boundary_analytic(0.7_dp,PI/3,81_i4,a,b,lower,valid)
    call kerr_shadow_boundary_analytic(-0.7_dp,PI/3,81_i4,am,bm,lm)
    write(*,'(A,I0)') "inclined curve interior zero/negative samples=",count(b(2:80)<=0.0_dp)
    call assert_true(suite,valid.and.all(b(2:80)>0.0_dp), &
        "inclined visible curve excludes invisible photon orbits rather than zero chords")
    call assert_true(suite,abs(b(1))+abs(b(81))<1.0e-7_dp.and.maxval(abs(lower+b))<1.0e-12_dp, &
        "visible curve has two equatorial screen endpoints and mirrored lower arc")
    call assert_true(suite,maxval(abs(a+am))<1.0e-10_dp.and.maxval(abs(b-bm))<1.0e-10_dp, &
        "spin reversal mirrors the visible curve")
    call kerr_shadow_boundary_analytic(0.7_dp,0.0_dp,81_i4,a,b,lower,valid)
    call assert_true(suite,.not.valid,"unsupported polar coordinate singularity is not a valid curve")
    call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,16_i4,1.0_dp,measured,passed)
    write(*,'(A,ES22.14,A,L1)') "rotating 16px measured error=",measured," passed=",passed
    call assert_true(suite,passed.and.measured>0.0_dp.and.measured<=1.0_dp, &
        "rotating native ray contour satisfies measured one-pixel bound")
  end subroutine


  subroutine test_rotating_shadow_resolution(suite)
    type(test_suite_t), intent(inout) :: suite
    type(shadow_benchmark_profile_t) :: profile
    integer(i4), parameter :: resolutions(3)=[16_i4,32_i4,48_i4]
    real(dp) :: discrepancy(3),mirror_error,pitch,refined_error
    integer(i4) :: captured32,escaped32
    integer :: i,n
    logical :: passed
    captured32=-1;escaped32=-1
    do i=1,3
      n=resolutions(i)
      pitch=16.0_dp/real(n,dp)
      call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,n,pitch,discrepancy(i),passed,profile)
      write(*,'(A,I0,A,ES22.14,A,4(I0,1X),A,I0,A,I0,A,L1)') &
        "rotating shadow resolution ",n," error=",discrepancy(i)," classified C/E/U/F=", &
        profile%captured,profile%escaped,profile%unresolved,profile%failed," steps=",profile%accepted_steps, &
        " budget=",profile%step_limit," passed=",passed
      call assert_true(suite,profile%captured>0.and.profile%escaped>0.and. &
          profile%captured+profile%escaped==n*n.and.profile%unresolved==0.and.profile%failed==0, &
          "rotating resolution accounts for every native ray")
      call assert_true(suite,profile%accepted_steps>n*n.and.profile%step_limit==6000, &
          "rotating resolution reports actual integration work and step limit")
      if(n<=32)then
        call assert_true(suite,passed.and.discrepancy(i)>0.0_dp.and.discrepancy(i)<=pitch, &
            "coarse and middle rotating resolutions meet one pixel pitch")
      else
        ! The first experiment falsified convergence at this fixed step:
        ! all rays terminate yet the 48-pixel discrepancy exceeds a pixel.
        call assert_true(suite,.not.passed.and.discrepancy(i)>pitch.and.discrepancy(i)<huge(1.0_dp), &
            "default-step fine-grid discrepancy is measured but does not certify one-pixel accuracy")
      end if
      if(n==32)then
        captured32=profile%captured;escaped32=profile%escaped
      end if
    end do
    call assert_true(suite,discrepancy(2)<discrepancy(1), &
        "middle grid improves over coarse grid under fixed step")
    ! Keep the same physical domain and 600M requested affine budget.
    ! A smaller requested step must not silently loosen the contour criterion.
    call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,48_i4,16.0_dp/48,refined_error,passed,profile,0.05_dp)
    write(*,'(A,ES22.14,A,4(I0,1X),A,I0,A,I0,A,L1)') "rotating fine-grid half-step error=",refined_error, &
        " classified C/E/U/F=",profile%captured,profile%escaped,profile%unresolved,profile%failed, &
        " steps=",profile%accepted_steps," budget=",profile%step_limit," passed=",passed
    call assert_true(suite,profile%captured+profile%escaped==48*48.and.profile%unresolved==0.and.profile%failed==0, &
        "half-step fine-grid classifies all native rays")
    call assert_true(suite,profile%step_limit==12000.and.abs(profile%requested_step-0.05_dp)<1.0e-15_dp, &
        "half-step preserves the requested affine budget")
    call assert_true(suite,refined_error>0.0_dp.and.refined_error<huge(1.0_dp).and. &
        (passed.eqv.(refined_error<=16.0_dp/48)), "half-step reports actual error with unchanged pixel criterion")
    call verify_kerr_shadow_benchmark(-0.5_dp,60.0_dp,32_i4,0.5_dp,mirror_error,passed,profile)
    write(*,'(A,ES22.14,A,4(I0,1X),A,L1)') "negative spin 32px error=",mirror_error, &
        " classified C/E/U/F=",profile%captured,profile%escaped,profile%unresolved,profile%failed," passed=",passed
    call assert_true(suite,passed.and.profile%captured==captured32.and.profile%escaped==escaped32.and. &
        profile%unresolved==0.and.profile%failed==0,"spin reversal preserves ray-classification counts")
    call assert_close_dp(suite,mirror_error,discrepancy(2),1.0e-8_dp, &
        "spin reversal preserves discrete contour distance")
    call verify_kerr_shadow_benchmark(0.5_dp,60.0_dp,2_i4,1.0_dp,mirror_error,passed,profile)
    call assert_true(suite,.not.passed.and.profile%captured==0.and.profile%escaped==0.and. &
        profile%accepted_steps==0.and.profile%step_limit==0,"invalid resolution has no measured ray work")
  end subroutine test_rotating_shadow_resolution

  subroutine test_metric_error_transaction(suite)
    type(test_suite_t), intent(inout) :: suite
    type(bounded_flat_metric_t) :: metric
    type(umbra_error_t) :: err
    type(ray_state_t) :: ray,before
    real(dp) :: x(0:3),p(0:3),dg(0:3,0:3,0:3),dx(0:3),dpm(0:3)
    x=[0.0_dp,1.5e-5_dp,0.5_dp,0.1_dp]
    p=[-1.0_dp,-1.0_dp,0.0_dp,0.0_dp]
    call compute_metric_derivatives(metric,x,dg,err)
    call assert_true(suite,err%code==UMBRA_ERR_SINGULAR_METRIC,"stencil preserves first failed metric sample")
    call geodesic_equations_of_motion(metric,x,p,dx,dpm,err)
    call assert_true(suite,err%code==UMBRA_ERR_SINGULAR_METRIC,"Hamiltonian RHS propagates failed stencil")
    ray%x=[0.0_dp,0.1_dp,0.5_dp,0.1_dp]
    ray%p=p;ray%affine_lambda=2.0_dp
    before=ray
    call integrate_geodesic_step_rk4(metric,ray,0.25_dp,-1.0_dp,10.0_dp,err)
    call assert_true(suite,err%code==UMBRA_ERR_SINGULAR_METRIC,"failed intermediate RK4 stage reports reason")
    call assert_true(suite,maxval(abs(ray%x-before%x))<=0.0_dp.and.maxval(abs(ray%p-before%p))<=0.0_dp.and. &
        abs(ray%affine_lambda-before%affine_lambda)<=0.0_dp.and.(ray%terminated.eqv.before%terminated), &
        "failed RK4 stage leaves original ray unchanged")
    call integrate_geodesic_step_rk4(metric,ray,0.01_dp,-1.0_dp,10.0_dp,err)
    call assert_ok(suite,err,"valid retry after failed stage")
    call assert_close_dp(suite,ray%x(1),0.09_dp,1.0e-14_dp,"valid flat retry has exact radial step")
  end subroutine

  subroutine test_polarized_transfer(suite)
    type(test_suite_t), intent(inout) :: suite
    type(stokes_vector_t) :: s, split
    type(umbra_error_t) :: err
    real(dp) :: attenuation, source

    ! Independent scalar constant-coefficient solution, optical depth 20.
    s = stokes_vector_t(0.0_dp,0.0_dp,0.0_dp,0.0_dp)
    call integrate_polarized_transfer_step(s, 4.0_dp, 2.0_dp, 1.0_dp, 0.5_dp, 2.0_dp, 0.0_dp, 10.0_dp, err)
    attenuation = exp(-20.0_dp)
    source = (1.0_dp - attenuation) / 2.0_dp
    call assert_close_dp(suite,s%i,4.0_dp*source,1.0e-12_dp,"Thick Stokes I saturation")
    call assert_close_dp(suite,s%q,2.0_dp*source,1.0e-12_dp,"Thick Stokes Q saturation")
    call assert_close_dp(suite,s%u,source,1.0e-12_dp,"Thick Stokes U saturation")
    call assert_close_dp(suite,s%v,0.5_dp*source,1.0e-12_dp,"Thick Stokes V saturation")
    call assert_ok(suite,err,"Thick transfer status")

    ! Pure Faraday rotation with continuous emission: integrate sin/cos over a quarter turn.
    s = stokes_vector_t(0.0_dp,0.0_dp,0.0_dp,0.0_dp)
    call integrate_polarized_transfer_step(s, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, PI/2.0_dp)
    call assert_close_dp(suite,s%q,1.0_dp,1.0e-12_dp,"Faraday Q integrated source")
    call assert_close_dp(suite,s%u,1.0_dp,1.0e-12_dp,"Faraday U integrated source")

    ! The autonomous constant-coefficient affine map composes exactly.
    s = stokes_vector_t(3.0_dp,0.4_dp,-0.2_dp,0.1_dp)
    split = s
    call integrate_polarized_transfer_step(s, 0.8_dp, 0.2_dp, 0.1_dp, 0.1_dp, 0.7_dp, 1.3_dp, 0.6_dp)
    call integrate_polarized_transfer_step(split, 0.8_dp, 0.2_dp, 0.1_dp, 0.1_dp, 0.7_dp, 1.3_dp, 0.3_dp)
    call integrate_polarized_transfer_step(split, 0.8_dp, 0.2_dp, 0.1_dp, 0.1_dp, 0.7_dp, 1.3_dp, 0.3_dp)
    call assert_true(suite,maxval(abs(s%to_array()-split%to_array())) < 1.0e-12_dp,"Polarized two-half-step composition")

    s = stokes_vector_t(1.0_dp,0.5_dp,0.3_dp,0.2_dp)
    call integrate_polarized_transfer_step(s,0.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0e-8_dp,0.0_dp,1.0_dp)
    call assert_close_dp(suite,s%i,exp(-1.0e-8_dp),1.0e-14_dp,"Optically thin absorption is not dropped")

    split = s
    call integrate_polarized_transfer_step(s,0.0_dp,0.0_dp,0.0_dp,0.0_dp,-1.0_dp,0.0_dp,1.0_dp,err)
    call assert_true(suite,err%failed(),"Negative scalar absorption rejected by this interface")
    call assert_true(suite,maxval(abs(s%to_array()-split%to_array())) <= tiny(1.0_dp),"Invalid step leaves state unchanged")
  end subroutine test_polarized_transfer


  subroutine test_faraday_near_full_turn(suite)
    type(test_suite_t), intent(inout) :: suite
    type(stokes_vector_t) :: s
    type(umbra_error_t) :: err
    real(dp) :: angle, expected_q, expected_u, alpha, real_n, imag_n
    real(dp), parameter :: offsets(2)=[1.0e-8_dp,1.0e-12_dp]
    integer :: k, direction
    ! Analytic pure rotation: near a full turn the sine remains representable
    ! and 1-cos(angle)=2*sin(angle/2)^2, even when cos(angle) rounds to one.
    do direction=-1,1,2
      do k=1,size(offsets)
        angle=real(direction,dp)*(2.0_dp*PI+offsets(k))
        expected_q=sin(angle)/angle
        expected_u=2.0_dp*sin(angle/2.0_dp)**2/angle
        s=stokes_vector_t(0.0_dp,0.0_dp,0.0_dp,0.0_dp)
        call integrate_polarized_transfer_step(s,0.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,angle,1.0_dp,err)
        call assert_true(suite,.not.err%failed().and.abs(s%q/expected_q-1.0_dp)<1.0e-10_dp.and. &
          abs(s%u/expected_u-1.0_dp)<1.0e-10_dp,"Faraday near-full-turn source retains both components")
      end do
      ! At alpha=1e-18, exp(-alpha)-1 equals -alpha to much better
      ! than double precision; the weak absorption contribution is not zero.
      angle=real(direction,dp)*(2.0_dp*PI+offsets(1))
      alpha=1.0e-18_dp
      real_n=-alpha-2.0_dp*sin(angle/2.0_dp)**2
      imag_n=sin(angle)
      expected_q=(-alpha*real_n+angle*imag_n)/(alpha**2+angle**2)
      expected_u=(-alpha*imag_n-angle*real_n)/(alpha**2+angle**2)
      s=stokes_vector_t(0.0_dp,0.0_dp,0.0_dp,0.0_dp)
      call integrate_polarized_transfer_step(s,0.0_dp,1.0_dp,0.0_dp,0.0_dp,alpha,angle,1.0_dp,err)
      call assert_true(suite,.not.err%failed().and.abs(s%q/expected_q-1.0_dp)<1.0e-10_dp.and. &
        abs(s%u/expected_u-1.0_dp)<1.0e-10_dp,"Weak absorption near a Faraday turn retains source")
    end do
  end subroutine test_faraday_near_full_turn

  subroutine test_polarization_fraction_scale(suite)
    type(test_suite_t), intent(inout) :: suite
    type(stokes_vector_t) :: s
    real(dp), parameter :: scales(5)=[1.0e-300_dp,1.0e-200_dp,1.0_dp,1.0e200_dp,1.0e300_dp]
    real(dp) :: fraction
    integer :: k
    ! A fixed physical Stokes direction and polarization fraction must
    ! not depend on the arbitrary intensity unit or common scale.
    do k=1,size(scales)
      s=stokes_vector_t(10.0_dp*scales(k),3.0_dp*scales(k),-4.0_dp*scales(k),0.0_dp)
      fraction=s%linear_polarization_fraction()
      write(*,'(A,ES22.14,A,ES22.14)') "Stokes scale=",scales(k)," fraction=",fraction
      call assert_close_dp(suite,fraction,0.5_dp,1.0e-14_dp,"Linear fraction scale invariance")
    end do
    s=stokes_vector_t(1.0e300_dp,1.0e-10_dp,0.0_dp,0.0_dp)
    call assert_true(suite,s%linear_polarization_fraction()>0.0_dp,"Representable tiny linear fraction retained")
    s=stokes_vector_t(1.0e-300_dp,1.0e300_dp,0.0_dp,0.0_dp)
    call assert_close_dp(suite,s%linear_polarization_fraction(),1.0_dp,0.0_dp,"Unphysical fraction clipped")
    s=stokes_vector_t(0.0_dp,0.0_dp,0.0_dp,0.0_dp)
    call assert_close_dp(suite,s%linear_polarization_fraction(),0.0_dp,0.0_dp,"Zero intensity fraction convention")
  end subroutine test_polarization_fraction_scale

  ! Independent literal inverse-metric derivative contraction.
  subroutine literal_hamiltonian_rhs(metric,x,p,dx,dpdl)
    type(kerr_bl_metric_t), intent(in) :: metric
    real(dp), intent(in) :: x(0:3),p(0:3)
    real(dp), intent(out) :: dx(0:3),dpdl(0:3)
    type(metric_3p1_t) :: m
    real(dp) :: dg(0:3,0:3,0:3), term
    integer :: mu,a,b,r,s
    call metric%eval(x,m)
    call compute_metric_derivatives(metric,x,dg)
    dx=matmul(m%g_up,p)
    dpdl=0.0_dp
    do mu=0,3
      do a=0,3
        do b=0,3
          term=0.0_dp
          do r=0,3
            do s=0,3
              term=term-m%g_up(a,r)*m%g_up(b,s)*dg(r,s,mu)
            end do
          end do
          dpdl(mu)=dpdl(mu)-0.5_dp*term*p(a)*p(b)
        end do
      end do
    end do
  end subroutine literal_hamiltonian_rhs

  subroutine test_hamiltonian_contraction(suite)
    type(test_suite_t), intent(inout) :: suite
    type(kerr_bl_metric_t) :: metric
    real(dp) :: x(0:3),p(0:3),dx(0:3),dpdl(0:3),refx(0:3),refp(0:3)
    real(dp) :: before,after,elapsed_ref(5),elapsed_native(5),sum_ref,sum_native,swap,f
    integer :: j,k,round
    metric%mass=1.0_dp
    metric%spin=0.9_dp
    do j=1,48
      x=[0.0_dp,2.1_dp+0.4_dp*j,0.4_dp+0.03_dp*j,0.0_dp]
      p=[-1.0_dp,-0.98_dp+0.02_dp*j,0.15_dp,3.5_dp]
      call literal_hamiltonian_rhs(metric,x,p,refx,refp)
      call geodesic_equations_of_motion(metric,x,p,dx,dpdl)
      call assert_true(suite,maxval(abs(dx-refx)) < 1.0e-11_dp*max(1.0_dp,maxval(abs(refx))), &
                       "Contravariant momentum agrees with literal matrix product")
      call assert_true(suite,maxval(abs(dpdl-refp)) < 1.0e-11_dp*max(1.0_dp,maxval(abs(refp))), &
                       "Covariant force agrees with literal inverse-metric derivative")
    end do
    ! Exact Schwarzschild radial null ray: f=1-2/r, p_t=-1, p_r=-1/f.
    metric%spin=0.0_dp
    f=1.0_dp-2.0_dp/10.0_dp
    x=[0.0_dp,10.0_dp,PI/2.0_dp,0.0_dp]; p=[-1.0_dp,-1.0_dp/f,0.0_dp,0.0_dp]
    call geodesic_equations_of_motion(metric,x,p,dx,dpdl)
    call assert_close_dp(suite,dx(1),-1.0_dp,1.0e-12_dp,"Schwarzschild inward radial null velocity")
    call assert_close_dp(suite,dpdl(1),-2.0_dp/(100.0_dp*f*f),1.0e-8_dp,"Schwarzschild covariant radial force")

    ! Matched complete RHS timing, with identical variable states and checksums.
    ! Timing is reported, not a flaky scheduling-dependent pass/fail assertion.
    metric%spin=0.9_dp
    do round=1,5
      sum_ref=0.0_dp; sum_native=0.0_dp
      call cpu_time(before)
      do j=1,2000
        x=[0.0_dp,3.0_dp+0.002_dp*j,0.8_dp,0.0_dp]
        p=[-1.0_dp,-0.9_dp,0.2_dp,3.0_dp]
        call literal_hamiltonian_rhs(metric,x,p,refx,refp)
        sum_ref=sum_ref+sum(refx)+sum(refp)
      end do
      call cpu_time(after); elapsed_ref(round)=after-before
      call cpu_time(before)
      do j=1,2000
        x=[0.0_dp,3.0_dp+0.002_dp*j,0.8_dp,0.0_dp]
        p=[-1.0_dp,-0.9_dp,0.2_dp,3.0_dp]
        call geodesic_equations_of_motion(metric,x,p,dx,dpdl)
        sum_native=sum_native+sum(dx)+sum(dpdl)
      end do
      call cpu_time(after); elapsed_native(round)=after-before
      call assert_true(suite,abs(sum_ref-sum_native)<1.0e-10_dp*max(1.0_dp,abs(sum_ref)), &
                       "Matched full RHS workload checksum")
    end do
    do j=1,4
      do k=j+1,5
        if (elapsed_ref(k)<elapsed_ref(j)) then
          swap=elapsed_ref(j); elapsed_ref(j)=elapsed_ref(k); elapsed_ref(k)=swap
        end if
        if (elapsed_native(k)<elapsed_native(j)) then
          swap=elapsed_native(j); elapsed_native(j)=elapsed_native(k); elapsed_native(k)=swap
        end if
      end do
    end do
    write(*,'(A,F10.6,A,F10.6)') "Hamiltonian RHS median CPU seconds literal=",elapsed_ref(3), &
                                  " native=",elapsed_native(3)
  end subroutine test_hamiltonian_contraction


  subroutine test_absorption_exponent_range(suite)
    type(test_suite_t), intent(inout) :: suite
    real(dp) :: nu, theta, j, alpha, expected
    real(dp), parameter :: frequencies(3)=[1.0e150_dp,1.0e155_dp,1.0e160_dp]
    integer :: k
    j=1.0e300_dp
    do k=1,size(frequencies)
      nu=frequencies(k)
      expected=j/(((2.0_dp*SI_ME)*nu)*nu)
      call compute_synchrotron_absorptivity(j,nu,1.0_dp,alpha)
      write(*,'(A,ES22.14,A,ES22.14,A,ES22.14)') "Absorption nu=",nu," actual=",alpha," expected=",expected
      call assert_true(suite,alpha>0.0_dp.and.abs(alpha/expected-1.0_dp)<1.0e-13_dp, &
                       "Finite high-frequency absorption ratio")
    end do
    ! The denominator itself is larger than huge(), but the ratio is finite.
    theta=1.0e200_dp; nu=1.0e100_dp
    expected=((j/((2.0_dp*SI_ME)*theta))/nu)/nu
    call compute_synchrotron_absorptivity(j,nu,theta,alpha)
    call assert_true(suite,alpha>0.0_dp.and.abs(alpha/expected-1.0_dp)<1.0e-13_dp, &
                     "Finite quotient with unrepresentable source function")
    call compute_synchrotron_absorptivity(1.0e-30_dp,1.0e-200_dp,1.0_dp,alpha)
    call assert_close_dp(suite,alpha,1.0_dp,1.0e-14_dp,"Low-frequency source-function floor")
    call compute_synchrotron_absorptivity(0.0_dp,1.0e160_dp,1.0_dp,alpha)
    call assert_close_dp(suite,alpha,0.0_dp,0.0_dp,"Zero emissivity remains zero")
    nu=1.0e10_dp
    expected=1.0_dp/(((2.0_dp*SI_ME)*nu)*nu)
    call compute_synchrotron_absorptivity(1.0_dp,nu,1.0_dp,alpha)
    call assert_true(suite,abs(alpha/expected-1.0_dp)<1.0e-13_dp,"Ordinary absorption normalization")
    expected=1.0_dp/(((2.0_dp*SI_ME*1.0e-6_dp)*nu)*nu)
    call compute_synchrotron_absorptivity(1.0_dp,nu,0.0_dp,alpha)
    call assert_true(suite,abs(alpha/expected-1.0_dp)<1.0e-13_dp,"Electron temperature floor")
  end subroutine test_absorption_exponent_range


  subroutine test_emission_tail_range(suite)
    type(test_suite_t), intent(inout) :: suite
    real(dp), parameter :: roots(4)=[700.0_dp,750.0_dp,760.0_dp,800.0_dp]
    real(dp) :: nc, ne, r, polynomial, expected, j, q, v, v_ref
    integer :: k
    nc=(3.0_dp*SI_E)/(4.0_dp*PI*SI_ME*SI_C)
    ne=1.0e300_dp
    ! With a fixed controlled critical frequency, r^3 is the exact
    ! analytic ratio. The prefactor can compensate exp(-r) underflow.
    do k=1,size(roots)
      r=roots(k)
      polynomial=r*sqrt(r)+2.0_dp**(11.0_dp/12.0_dp)*sqrt(r)
      expected=exp(log(sqrt(2.0_dp)*PI*SI_E**2/(3.0_dp*SI_C))+log(ne)+log(nc)+2.0_dp*log(polynomial)-r)
      v_ref=(0.02_dp*expected)/(r*sqrt(r))
      call compute_synchrotron_emissivity(ne,1.0_dp,1.0_dp,nc*r**3,1.0_dp,j,q,v)
      write(*,'(A,F8.2,A,ES22.14,A,ES22.14)') "Emission tail r=",r," actual=",j," expected=",expected
      call assert_true(suite,j>0.0_dp.and.abs(j/expected-1.0_dp)<3.0e-10_dp.and. &
                       abs(q/(0.75_dp*expected)-1.0_dp)<3.0e-10_dp.and.abs(v/v_ref-1.0_dp)<3.0e-10_dp, &
                       "Representable thermal Stokes tail with underflowing exponential")
    end do
    call compute_synchrotron_emissivity(ne,0.0_dp,1.0_dp,huge(1.0_dp),1.0_dp,j,q,v)
    call assert_true(suite,ieee_is_finite(j).and.ieee_is_finite(q).and.ieee_is_finite(v).and. &
                     abs(j)<=0.0_dp.and.abs(q)<=0.0_dp.and.abs(v)<=0.0_dp,"Finite zero Stokes tail when frequency ratio overflows")
    ne=1.0e8_dp
    expected=(sqrt(2.0_dp)*PI*SI_E**2*ne*nc/(3.0_dp*SI_C))*4.0505_dp*(1.0e-4_dp**0.166666666666667_dp)
    call compute_synchrotron_emissivity(ne,1.0_dp,1.0_dp,nc*1.0e-4_dp,1.0_dp,j,q,v)
    call assert_true(suite,abs(j/expected-1.0_dp)<1.0e-12_dp,"Ordinary low-frequency fit normalization")
  end subroutine test_emission_tail_range

end module test_geodesics
