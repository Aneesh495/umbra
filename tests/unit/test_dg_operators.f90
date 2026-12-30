!> Unit tests for Discontinuous Galerkin basis and differentiation operators
module test_dg_operators
  use umbra_kinds, only: dp, i4
  use umbra_dg_basis, only: dg_basis_t
  use umbra_error, only: umbra_error_t, UMBRA_ERR_QUADRATURE_ORDER
  use test_framework, only: test_suite_t, assert_true, assert_close_dp
  implicit none
  private

  public :: run_test_dg_operators

contains

  subroutine run_test_dg_operators(suite)
    type(test_suite_t), intent(inout) :: suite
    type(dg_basis_t) :: basis
    real(dp), allocatable :: u_nodes(:), du_nodes(:)
    integer(i4) :: i, j, n, order, degree, rule, polys, entries
    real(dp), allocatable :: coefficients(:)
    real(dp) :: points(17), values(17), expected, actual
    logical :: reproduced, sbp, valid_failures
    type(umbra_error_t) :: err

    ! Test 1: DG basis initialization at degree N=3 (4 nodes)
    call basis%init(3_i4, use_lobatto=.true.)
    call assert_true(suite, basis%num_nodes == 4_i4, "DG degree 3 has 4 nodal points")
    call assert_close_dp(suite, basis%b_left(1), 1.0_dp, 1.0e-12_dp, "DG LGL left boundary evaluation")
    call assert_close_dp(suite, basis%b_right(4), 1.0_dp, 1.0e-12_dp, "DG LGL right boundary evaluation")

    ! Test 2: Differentiation of constant field u(xi) = 3.0 gives exactly du/dxi = 0.0
    n = basis%num_nodes
    allocate(u_nodes(n), du_nodes(n))
    u_nodes = 3.0_dp
    du_nodes = 0.0_dp

    do i = 1, n
      do j = 1, n
        du_nodes(i) = du_nodes(i) + basis%d_mat(i, j) * u_nodes(j)
      end do
      call assert_close_dp(suite, du_nodes(i), 0.0_dp, 1.0e-12_dp, "DG constant differentiation = 0")
    end do

    ! Test 3: Differentiation of linear field u(xi) = 2.0 * xi gives exactly du/dxi = 2.0
    do i = 1, n
      u_nodes(i) = 2.0_dp * basis%nodes(i)
    end do
    du_nodes = 0.0_dp

    do i = 1, n
      do j = 1, n
        du_nodes(i) = du_nodes(i) + basis%d_mat(i, j) * u_nodes(j)
      end do
      call assert_close_dp(suite, du_nodes(i), 2.0_dp, 1.0e-12_dp, "DG linear differentiation = 2.0")
    end do

    call basis%init(0_i4, use_lobatto=.true., err=err)
    call assert_true(suite, err%code == UMBRA_ERR_QUADRATURE_ORDER .and. basis%order == 3_i4 .and. &
      basis%num_nodes == 4_i4 .and. size(basis%nodes) == 4, "invalid spectral reinitialization is transactional")

    call basis%free()
    deallocate(u_nodes, du_nodes)

    reproduced = .true.
    sbp = .true.
    polys = 0
    entries = 0
    do i = 1, size(points)
      points(i) = -1.0_dp + real(i-1,dp)/8.0_dp
    end do
    do rule = 1, 2
      do order = rule-1, 12
        call basis%init(order, use_lobatto=rule==2, err=err)
        reproduced = reproduced .and. err%ok()
        if (err%failed()) cycle
        n = basis%num_nodes
        allocate(u_nodes(n),coefficients(n))
        do degree = 0, order
          u_nodes = basis%nodes**degree
          call basis%project(u_nodes,coefficients,err)
          reproduced = reproduced .and. err%ok()
          call basis%evaluate(coefficients,points,values,err)
          reproduced = reproduced .and. err%ok()
          reproduced = reproduced .and. maxval(abs(values-points**degree)) < 2.0e-12_dp
          polys = polys + 1
        end do
        do i = 1, n
          do j = 1, n
            expected = basis%b_right(i)*basis%b_right(j)-basis%b_left(i)*basis%b_left(j)
            actual = basis%weights(i)*basis%d_mat(i,j)+basis%weights(j)*basis%d_mat(j,i)
            sbp = sbp .and. abs(actual-expected) < 2.0e-12_dp
            entries = entries + 1
          end do
        end do
        deallocate(u_nodes,coefficients)
      end do
    end do
    call assert_true(suite,reproduced .and. polys==181,"181 independent monomial projections at 17 points")
    call assert_true(suite,sbp .and. entries==1637,"1637 discrete integration-by-parts matrix entries")
    allocate(coefficients(basis%num_nodes))
    coefficients = 1.0_dp
    call basis%project([1.0_dp],coefficients,err)
    valid_failures = err%failed()
    coefficients = 1.0_dp
    call basis%evaluate(coefficients,[2.0_dp],values(:1),err)
    valid_failures = valid_failures .and. err%failed()
    call basis%free()
    call basis%evaluate(coefficients,points,values,err)
    valid_failures = valid_failures .and. err%failed()
    call assert_true(suite,valid_failures,"invalid spectral projection/evaluation data rejected")
    deallocate(coefficients)
  end subroutine run_test_dg_operators

end module test_dg_operators
