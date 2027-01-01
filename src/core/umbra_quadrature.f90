! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_quadrature
! Description: High-order Gauss-Legendre and Gauss-Lobatto-Legendre quadrature rules.

module umbra_quadrature
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PI
  use umbra_polynomials, only: legendre_poly_and_deriv
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS, UMBRA_ERR_QUADRATURE_ORDER
  implicit none
  private

  integer(i4), parameter, public :: MAX_QUAD_ORDER = 8_i4

  public :: gauss_legendre_nodes_weights
  public :: gauss_lobatto_nodes_weights

contains

  subroutine gauss_legendre_nodes_weights(n, nodes, weights, err)
    integer(i4), intent(in) :: n
    real(dp), dimension(:), intent(out) :: nodes
    real(dp), dimension(:), intent(out) :: weights
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: i, j, m
    real(dp) :: z, z1, p1, pp
    real(dp), parameter :: tol = 1.0e-15_dp
    integer(i4), parameter :: max_iter = 100_i4
    logical :: converged

    if (n < 1 .or. n > size(nodes) .or. n > size(weights)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid quadrature order or array dimension", "gauss_legendre_nodes_weights")
      return
    end if

    if (present(err)) call err%clear()

    ! Pre-computed exact values for small N for maximum precision and speed
    select case (n)
      case (1)
        nodes(1) = 0.0_dp
        weights(1) = 2.0_dp
        return

      case (2)
        nodes(1) = -1.0_dp / sqrt(3.0_dp)
        nodes(2) =  1.0_dp / sqrt(3.0_dp)
        weights(1) = 1.0_dp
        weights(2) = 1.0_dp
        return

      case (3)
        nodes(1) = -sqrt(0.6_dp)
        nodes(2) =  0.0_dp
        nodes(3) =  sqrt(0.6_dp)
        weights(1) = 5.0_dp / 9.0_dp
        weights(2) = 8.0_dp / 9.0_dp
        weights(3) = 5.0_dp / 9.0_dp
        return

      case (4)
        nodes(1) = -sqrt((3.0_dp + 2.0_dp * sqrt(6.0_dp / 5.0_dp)) / 7.0_dp)
        nodes(2) = -sqrt((3.0_dp - 2.0_dp * sqrt(6.0_dp / 5.0_dp)) / 7.0_dp)
        nodes(3) = -nodes(2)
        nodes(4) = -nodes(1)
        weights(1) = (18.0_dp - sqrt(30.0_dp)) / 36.0_dp
        weights(2) = (18.0_dp + sqrt(30.0_dp)) / 36.0_dp
        weights(3) = weights(2)
        weights(4) = weights(1)
        return

      case default
        ! High-order Newton-Raphson calculation via Legendre polynomial recurrence
        m = (n + 1) / 2
        do i = 1, m
          ! Initial Chebyshev-Gauss approximation
          z = cos(PI * (real(i, dp) - 0.25_dp) / (real(n, dp) + 0.5_dp))
          converged = .false.
          do j = 1, max_iter
            call legendre_poly_and_deriv(n, z, p1, pp)
            if (.not. ieee_is_finite(pp) .or. abs(pp) <= tiny(1.0_dp)) exit
            z1 = z
            z = z1 - p1 / pp
            if (abs(z - z1) <= tol) then
              converged = .true.
              exit
            end if
          end do

          if (.not. converged .or. .not. ieee_is_finite(z) .or. abs(z) >= 1.0_dp .or. &
              .not. ieee_is_finite(pp) .or. abs(pp) <= tiny(1.0_dp)) then
            if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
              "Gauss-Legendre root iteration did not converge", "gauss_legendre_nodes_weights")
            return
          end if
          ! The loop's last derivative belongs to z1, not the accepted z.
          ! Reevaluate at the actual returned abscissa, including the center.
          if (i == n+1-i) z = 0.0_dp
          call legendre_poly_and_deriv(n, z, p1, pp)
          nodes(i) = -z
          nodes(n + 1 - i) = z
          weights(i) = 2.0_dp / ((1.0_dp-z)*(1.0_dp+z)*pp*pp)
          weights(n + 1 - i) = weights(i)
        end do
    end select

    if (present(err)) call err%clear()
  end subroutine gauss_legendre_nodes_weights

  subroutine gauss_lobatto_nodes_weights(n, nodes, weights, err)
    ! Computes n Gauss-Lobatto-Legendre (LGL) nodes including endpoints -1 and +1
    integer(i4), intent(in) :: n
    real(dp), dimension(:), intent(out) :: nodes
    real(dp), dimension(:), intent(out) :: weights
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: i, j
    real(dp) :: z, z1, p, p_deriv, p_deriv2, denominator, degree_product
    real(dp), parameter :: tol = 1.0e-15_dp
    integer(i4), parameter :: max_iter = 100_i4
    logical :: converged

    if (n < 2 .or. n > size(nodes) .or. n > size(weights)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Gauss-Lobatto requires order N >= 2", "gauss_lobatto_nodes_weights")
      return
    end if

    if (present(err)) call err%clear()

    select case (n)
      case (2)
        nodes(1) = -1.0_dp
        nodes(2) =  1.0_dp
        weights(1) = 1.0_dp
        weights(2) = 1.0_dp
        return

      case (3)
        nodes(1) = -1.0_dp
        nodes(2) =  0.0_dp
        nodes(3) =  1.0_dp
        weights(1) = 1.0_dp / 3.0_dp
        weights(2) = 4.0_dp / 3.0_dp
        weights(3) = 1.0_dp / 3.0_dp
        return

      case (4)
        nodes(1) = -1.0_dp
        nodes(2) = -1.0_dp / sqrt(5.0_dp)
        nodes(3) =  1.0_dp / sqrt(5.0_dp)
        nodes(4) =  1.0_dp
        weights(1) = 1.0_dp / 6.0_dp
        weights(2) = 5.0_dp / 6.0_dp
        weights(3) = 5.0_dp / 6.0_dp
        weights(4) = 1.0_dp / 6.0_dp
        return

      case default
        nodes(1) = -1.0_dp
        nodes(n) =  1.0_dp
        degree_product = real(n,dp)*real(n-1,dp)
        weights(1) = 2.0_dp / degree_product
        weights(n) = weights(1)

        ! Internal nodes are the zeros of P'_{n-1}(x)
        do i = 2, n - 1
          ! Initial guess based on Chebyshev-Lobatto points
          z = -cos(PI * real(i - 1, dp) / real(n - 1, dp))
          p_deriv2 = 0.0_dp
          converged = .false.
          do j = 1, max_iter
            call legendre_poly_and_deriv(n-1, z, p, p_deriv)
            ! Legendre differential equation gives the second derivative.
            denominator = (1.0_dp-z)*(1.0_dp+z)
            if (denominator <= 0.0_dp) exit
            p_deriv2 = (2.0_dp*z*p_deriv-degree_product*p)/denominator
            if (.not. ieee_is_finite(p_deriv2) .or. abs(p_deriv2) <= tiny(1.0_dp)) exit
            z1 = z
            z = z1 - p_deriv/p_deriv2
            if (abs(z - z1) <= tol) then
              converged = .true.
              exit
            end if
          end do
          if (.not. converged .or. .not. ieee_is_finite(z) .or. abs(z) >= 1.0_dp .or. &
              .not. ieee_is_finite(p_deriv2) .or. abs(p_deriv2) <= tiny(1.0_dp)) then
            if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
              "Gauss-Lobatto root iteration did not converge", "gauss_lobatto_nodes_weights")
            return
          end if
          if (i == n+1-i) z = 0.0_dp
          call legendre_poly_and_deriv(n-1, z, p, p_deriv)
          nodes(i) = z
          ! Weight formula evaluated at the actual returned point.
          weights(i) = 2.0_dp / (degree_product*p*p)
        end do
    end select

    if (present(err)) call err%clear()
  end subroutine gauss_lobatto_nodes_weights

end module umbra_quadrature
