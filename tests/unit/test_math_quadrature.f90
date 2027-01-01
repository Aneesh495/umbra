!> Unit tests for numerical quadrature and Legendre polynomials
module test_math_quadrature
  use umbra_kinds, only: dp, i4
  use umbra_math, only: solve_newton_bisection
  use umbra_quadrature, only: gauss_legendre_nodes_weights, gauss_lobatto_nodes_weights
  use umbra_polynomials, only: legendre_poly_and_deriv, nodal_differentiation_matrix
  use umbra_error, only: umbra_error_t, UMBRA_ERR_QUADRATURE_ORDER
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use test_framework, only: test_suite_t, assert_true, assert_close_dp
  implicit none
  private

  public :: run_test_math_quadrature

contains

  subroutine run_test_math_quadrature(suite)
    type(test_suite_t), intent(inout) :: suite
    real(dp), allocatable :: x_nodes(:), w_weights(:)
    real(dp) :: sum_weights, p_val, dp_val
    integer(i4) :: n, degree, rule, checked
    real(dp) :: expected, moment, root, small_root, max_deriv_error
    real(dp), parameter :: endpoint_controls(9) = [1.0_dp-1.0e-8_dp, 1.0_dp-1.0e-10_dp, &
        1.0_dp-1.0e-12_dp, -1.0_dp+1.0e-8_dp, -1.0_dp+1.0e-10_dp, &
        -1.0_dp+1.0e-12_dp, 1.0_dp, -1.0_dp, 0.25_dp]
    real(dp) :: duplicate_nodes(3), duplicate_matrix(3,3)
    real(dp), parameter :: reference20(10) = [ &
      0.152753387130725850698_dp, 0.149172986472603746788_dp, &
      0.142096109318382051329_dp, 0.131688638449176626898_dp, &
      0.118194531961518417312_dp, 0.101930119817240435037_dp, &
      0.083276741576704748725_dp, 0.062672048334109063570_dp, &
      0.040601429800386941331_dp, 0.017614007139152118312_dp]
    logical :: exact_moments, valid_rules, clear_status
    type(umbra_error_t) :: err

    ! Test 1: Gauss-Legendre weights sum to 2.0 exactly
    do n = 2, 8
      allocate(x_nodes(n), w_weights(n))
      call gauss_legendre_nodes_weights(n, x_nodes, w_weights)
      sum_weights = sum(w_weights)
      call assert_close_dp(suite, sum_weights, 2.0_dp, 1.0e-13_dp, "Gauss-Legendre weight sum = 2.0")
      deallocate(x_nodes, w_weights)
    end do

    ! Test 2: Gauss-Lobatto endpoints at -1 and +1
    allocate(x_nodes(4), w_weights(4))
    call gauss_lobatto_nodes_weights(4_i4, x_nodes, w_weights)
    call assert_close_dp(suite, x_nodes(1), -1.0_dp, 1.0e-14_dp, "Gauss-Lobatto left endpoint -1")
    call assert_close_dp(suite, x_nodes(4), 1.0_dp, 1.0e-14_dp, "Gauss-Lobatto right endpoint +1")
    deallocate(x_nodes, w_weights)

    ! Test 3: Legendre polynomial values at x=1 (P_n(1) = 1 for all n)
    do n = 0, 5
      call legendre_poly_and_deriv(n, 1.0_dp, p_val, dp_val)
      call assert_close_dp(suite, p_val, 1.0_dp, 1.0e-14_dp, "Legendre P_n(1) = 1")
    end do

    ! Test 4: Legendre polynomial derivative at x=0 for P_1(x)=x => P'_1(0) = 1
    call legendre_poly_and_deriv(1_i4, 0.0_dp, p_val, dp_val)
    call assert_close_dp(suite, dp_val, 1.0_dp, 1.0e-14_dp, "Legendre P'_1(0) = 1")

    ! Test 5: Legendre polynomial derivative at x=0 for P_2(x)=(3x^2-1)/2 => P'_2(0) = 0
    call legendre_poly_and_deriv(2_i4, 0.0_dp, p_val, dp_val)
    call assert_close_dp(suite, dp_val, 0.0_dp, 1.0e-14_dp, "Legendre P'_2(0) = 0")
    ! The independent finite polynomial expansion is well conditioned at
    ! these low orders. The quotient by (1-x*x) is not near an endpoint.
    max_deriv_error = 0.0_dp
    checked = 0
    do n = 2, 8
      do degree = 1, size(endpoint_controls)
        call legendre_poly_and_deriv(n, endpoint_controls(degree), p_val, dp_val)
        expected = literal_legendre_derivative(n, endpoint_controls(degree))
        max_deriv_error = max(max_deriv_error, abs(dp_val-expected))
        checked = checked + 1
      end do
    end do
    write(*,'(A,ES24.16)') "Legendre endpoint derivative max absolute error=", max_deriv_error
    call assert_true(suite, checked == 63 .and. max_deriv_error < 5.0e-12_dp, &
      "63 independent near-endpoint Legendre derivatives")
    ! Independent moment identities across the supported low and high orders.
    exact_moments = .true.
    valid_rules = .true.
    checked = 0
    do rule = 1, 2
      do n = 2, 16
        allocate(x_nodes(n), w_weights(n))
        if (rule == 1) then
          call gauss_legendre_nodes_weights(n, x_nodes, w_weights)
        else
          call gauss_lobatto_nodes_weights(n, x_nodes, w_weights)
        end if
        valid_rules = valid_rules .and. all(ieee_is_finite(x_nodes)) .and. all(ieee_is_finite(w_weights))
        valid_rules = valid_rules .and. all(w_weights > 0.0_dp) .and. all(x_nodes(2:) > x_nodes(:n-1))
        valid_rules = valid_rules .and. maxval(abs(x_nodes+x_nodes(n:1:-1))) < 1.0e-13_dp
        valid_rules = valid_rules .and. maxval(abs(w_weights-w_weights(n:1:-1))) < 1.0e-13_dp
        do degree = 0, 2*n-1-2*(rule-1)
          expected = 0.0_dp
          if (mod(degree,2) == 0) expected = 2.0_dp / real(degree+1,dp)
          moment = sum(w_weights*x_nodes**degree)
          exact_moments = exact_moments .and. abs(moment-expected) < 2.0e-13_dp
          checked = checked + 1
        end do
        deallocate(x_nodes, w_weights)
      end do
    end do
    call assert_true(suite, exact_moments .and. checked == 510, "all 510 independent polynomial moments")
    call assert_true(suite, valid_rules, "30 positive ordered symmetric quadrature rules")

    ! NIST DLMF Table 3.5.3, positive half of the 20-point rule.
    ! A weight sum alone conceals cancellation and stale Newton derivatives.
    allocate(x_nodes(20), w_weights(20))
    call gauss_legendre_nodes_weights(20_i4, x_nodes, w_weights, err)
    max_deriv_error = maxval(abs(w_weights(11:20)-reference20)/reference20)
    write(*,'(A,ES24.16)') "20-point table max relative weight error=", max_deriv_error
    call assert_true(suite, err%ok() .and. max_deriv_error < 4.0e-14_dp, &
      "20-point Gauss weights agree with independent NIST table")
    deallocate(x_nodes,w_weights)

    allocate(x_nodes(4), w_weights(4))
    clear_status = .true.
    do n = 1, 4
      call err%set(UMBRA_ERR_QUADRATURE_ORDER, "prior failure")
      call gauss_legendre_nodes_weights(n, x_nodes, w_weights, err)
      clear_status = clear_status .and. err%ok()
      if (n < 2) cycle
      call err%set(UMBRA_ERR_QUADRATURE_ORDER, "prior failure")
      call gauss_lobatto_nodes_weights(n, x_nodes, w_weights, err)
      clear_status = clear_status .and. err%ok()
    end do
    deallocate(x_nodes,w_weights)
    call assert_true(suite, clear_status, "precomputed rules clear prior structured errors")

    duplicate_nodes = [-1.0_dp, 0.0_dp, 0.0_dp]
    call err%clear()
    call nodal_differentiation_matrix(duplicate_nodes, duplicate_matrix, err)
    call assert_true(suite, err%code == UMBRA_ERR_QUADRATURE_ORDER, "duplicate spectral abscissae rejected")

    call solve_newton_bisection(normal_root, 0.0_dp, 3.0_dp, root, 100_i4, 1.0e-12_dp, err)
    valid_rules = err%ok() .and. abs(root-sqrt(2.0_dp)) < 2.0e-12_dp
    call solve_newton_bisection(tiny_root, 0.0_dp, 3.0_dp, small_root, 100_i4, 1.0e-12_dp, err)
    write(*,'(A,ES24.16,A,ES24.16)') "Bracket root ordinary=", root, " scaled=", small_root
    valid_rules = valid_rules .and. err%ok() .and. abs(small_root-root) < 2.0e-12_dp
    call assert_true(suite, valid_rules, "bracketed Newton root invariant under residual scaling")

    call solve_newton_bisection(no_root, 0.0_dp, 3.0_dp, root, 100_i4, 1.0e-12_dp, err)
    call assert_true(suite, err%failed(), "same-sign subnormal residual product cannot certify a bracket")
  end subroutine run_test_math_quadrature

  pure function factorial_real(n) result(v)
    integer(i4), intent(in) :: n
    real(dp) :: v
    integer(i4) :: i
    v = 1.0_dp
    do i = 2, n
      v = v*real(i,dp)
    end do
  end function factorial_real

  pure function literal_legendre_derivative(n,x) result(v)
    integer(i4), intent(in) :: n
    real(dp), intent(in) :: x
    real(dp) :: v, coefficient
    integer(i4) :: k, power
    v = 0.0_dp
    do k = 0, (n-1)/2
      power = n-2*k
      coefficient = (-1.0_dp)**k*factorial_real(2*n-2*k)/ &
        (2.0_dp**n*factorial_real(k)*factorial_real(n-k)*factorial_real(power))
      v = v + coefficient*real(power,dp)*x**(power-1)
    end do
  end function literal_legendre_derivative

  subroutine normal_root(x, f, df)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: f, df
    f = x*x-2.0_dp
    df = 2.0_dp*x
  end subroutine normal_root

  subroutine tiny_root(x, f, df)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: f, df
    f = 1.0e-200_dp*(x*x-2.0_dp)
    df = 1.0e-200_dp*2.0_dp*x
  end subroutine tiny_root

  subroutine no_root(x, f, df)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: f, df
    f = 1.0e-200_dp*(x*x+1.0_dp)
    df = 1.0e-200_dp*2.0_dp*x
  end subroutine no_root

end module test_math_quadrature
