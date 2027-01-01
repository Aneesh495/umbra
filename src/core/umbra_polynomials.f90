! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_polynomials
! Description: Legendre polynomials, nodal Vandermonde matrices, and spectral differentiation operators.

module umbra_polynomials
  use umbra_kinds, only: dp, i4
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use umbra_constants, only: EPSILON_DP
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS, UMBRA_ERR_QUADRATURE_ORDER
  implicit none
  private

  public :: legendre_poly_and_deriv
  public :: lagrange_interpolant
  public :: nodal_differentiation_matrix
  public :: modal_to_nodal_vandermonde

contains

  pure subroutine legendre_poly_and_deriv(n, x, p, dp_dx)
    ! Evaluates Legendre polynomial P_n(x) and its derivative P'_n(x)
    integer(i4), intent(in) :: n
    real(dp), intent(in) :: x
    real(dp), intent(out) :: p
    real(dp), intent(out) :: dp_dx

    integer(i4) :: k
    real(dp) :: p_prev, p_curr, p_next
    real(dp) :: deriv_prev, deriv_curr, deriv_next

    if (n == 0) then
      p = 1.0_dp
      dp_dx = 0.0_dp
      return
    else if (n == 1) then
      p = x
      dp_dx = 1.0_dp
      return
    end if

    p_prev = 1.0_dp
    p_curr = x
    deriv_prev = 0.0_dp
    deriv_curr = 1.0_dp

    ! Differentiate Bonnet's recurrence directly. The same recurrence works
    ! at and near either endpoint without (P_{n-1}-x P_n)/(1-x*x).
    do k = 2, n
      p_next = ((2.0_dp * real(k, dp) - 1.0_dp) * x * p_curr - (real(k, dp) - 1.0_dp) * p_prev) / real(k, dp)
      deriv_next = ((2.0_dp*real(k,dp)-1.0_dp)*(p_curr+x*deriv_curr) - &
                    (real(k,dp)-1.0_dp)*deriv_prev)/real(k,dp)
      p_prev = p_curr
      p_curr = p_next
      deriv_prev = deriv_curr
      deriv_curr = deriv_next
    end do

    p = p_curr
    dp_dx = deriv_curr
  end subroutine legendre_poly_and_deriv

  pure function lagrange_interpolant(i, x, nodes) result(val)
    ! Evaluates i-th Lagrange cardinal polynomial ell_i(x) through given nodes
    integer(i4), intent(in) :: i
    real(dp), intent(in) :: x
    real(dp), dimension(:), intent(in) :: nodes
    real(dp) :: val

    integer(i4) :: j, n

    n = size(nodes)
    val = 1.0_dp

    do j = 1, n
      if (j /= i) then
        val = val * (x - nodes(j)) / (nodes(i) - nodes(j))
      end if
    end do
  end function lagrange_interpolant

  subroutine nodal_differentiation_matrix(nodes, d_mat, err)
    ! Computes nodal differentiation matrix D_ij = ell'_j(xi_i)
    real(dp), dimension(:), intent(in) :: nodes
    real(dp), dimension(:,:), intent(out) :: d_mat
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: i, j, k, n
    real(dp) :: products(size(nodes)), distance, sum_val

    n = size(nodes)
    if (n < 1 .or. size(d_mat, 1) /= n .or. size(d_mat, 2) /= n) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Differentiation matrix dimensions must match node count", "nodal_differentiation_matrix")
      return
    end if

    if (.not. all(ieee_is_finite(nodes))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Differentiation nodes must be finite", "nodal_differentiation_matrix")
      return
    end if

    ! Evaluate each denominator product once rather than once per matrix entry.
    ! Preserve the literal product ordering for ordinary spectral nodes.
    do i = 1, n
      products(i) = 1.0_dp
      do k = 1, n
        if (k == i) cycle
        distance = nodes(i) - nodes(k)
        if (.not. ieee_is_finite(distance) .or. abs(distance) <= tiny(1.0_dp)) then
          if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
            "Differentiation nodes must be distinct", "nodal_differentiation_matrix")
          return
        end if
        products(i) = products(i) * distance
      end do
      if (.not. ieee_is_finite(products(i)) .or. abs(products(i)) <= tiny(1.0_dp)) then
        if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
          "Unrepresentable differentiation node product", "nodal_differentiation_matrix")
        return
      end if
    end do

    do i = 1, n
      sum_val = 0.0_dp
      do j = 1, n
        if (i /= j) then
          d_mat(i,j) = (products(i) / products(j)) / (nodes(i) - nodes(j))
          sum_val = sum_val + d_mat(i,j)
        end if
      end do
      ! Negative sum condition ensures constant polynomials have zero derivative
      d_mat(i,i) = -sum_val
    end do
    if (.not. all(ieee_is_finite(d_mat))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Unrepresentable differentiation matrix", "nodal_differentiation_matrix")
      return
    end if

    if (present(err)) call err%clear()
  end subroutine nodal_differentiation_matrix

  subroutine modal_to_nodal_vandermonde(nodes, v_mat, err)
    ! Computes generalized Vandermonde matrix V_ij = P_{j-1}(xi_i)
    real(dp), dimension(:), intent(in) :: nodes
    real(dp), dimension(:,:), intent(out) :: v_mat
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: i, j, n
    real(dp) :: p_val, dp_val

    n = size(nodes)
    if (size(v_mat, 1) /= n .or. size(v_mat, 2) /= n) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Vandermonde matrix dimensions must match node count", "modal_to_nodal_vandermonde")
      return
    end if

    do i = 1, n
      do j = 1, n
        call legendre_poly_and_deriv(j - 1, nodes(i), p_val, dp_val)
        v_mat(i, j) = p_val
      end do
    end do

    if (present(err)) call err%clear()
  end subroutine modal_to_nodal_vandermonde

end module umbra_polynomials
