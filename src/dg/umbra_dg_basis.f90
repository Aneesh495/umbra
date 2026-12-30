! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_dg_basis
! Description: Discontinuous Galerkin spectral element polynomial basis and differentiation operators.

module umbra_dg_basis
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: EPSILON_DP
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS, UMBRA_ERR_QUADRATURE_ORDER
  use umbra_quadrature, only: gauss_legendre_nodes_weights, gauss_lobatto_nodes_weights
  use umbra_polynomials, only: nodal_differentiation_matrix, lagrange_interpolant
  implicit none
  private

  type, public :: dg_basis_t
    integer(i4) :: order = 3_i4                ! Polynomial degree N
    integer(i4) :: num_nodes = 4_i4            ! Number of nodal collocation points N + 1
    logical     :: use_lobatto = .true.        ! True for LGL, False for GL nodes

    real(dp), allocatable, dimension(:) :: nodes   ! xi_i in [-1, 1]
    real(dp), allocatable, dimension(:) :: weights ! w_i
    real(dp), allocatable, dimension(:,:) :: d_mat ! D_ij = ell'_j(xi_i)

    ! Boundary evaluations: b_left(j) = ell_j(-1), b_right(j) = ell_j(+1)
    real(dp), allocatable, dimension(:) :: b_left
    real(dp), allocatable, dimension(:) :: b_right
  contains
    procedure, public :: init => dg_basis_init
    procedure, public :: free => dg_basis_free
  end type dg_basis_t

contains

  subroutine dg_basis_init(this, order, use_lobatto, err)
    class(dg_basis_t), intent(inout) :: this
    integer(i4), intent(in) :: order
    logical, intent(in), optional :: use_lobatto
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: n, j, alloc_status
    logical :: lobatto
    real(dp), allocatable :: nodes(:), weights(:), matrix(:,:), left(:), right(:)
    type(umbra_error_t) :: local_error

    lobatto = .true.
    if (present(use_lobatto)) lobatto = use_lobatto
    if (order < 0_i4 .or. order == huge(order) .or. (lobatto .and. order < 1_i4)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid spectral polynomial degree", "dg_basis_init")
      return
    end if

    n = order + 1_i4
    allocate(nodes(n), weights(n), matrix(n,n), left(n), right(n), stat=alloc_status)
    if (alloc_status /= 0) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Unable to allocate spectral basis", "dg_basis_init")
      return
    end if
    if (lobatto) then
      call gauss_lobatto_nodes_weights(n, nodes, weights, local_error)
    else
      call gauss_legendre_nodes_weights(n, nodes, weights, local_error)
    end if
    if (local_error%failed()) then
      if (present(err)) err = local_error
      return
    end if

    call nodal_differentiation_matrix(nodes, matrix, local_error)
    if (local_error%failed()) then
      if (present(err)) err = local_error
      return
    end if

    do j = 1, n
      left(j) = lagrange_interpolant(j, -1.0_dp, nodes)
      right(j) = lagrange_interpolant(j, 1.0_dp, nodes)
    end do

    ! Install the complete valid basis together; on failure retain the prior basis.
    call move_alloc(nodes, this%nodes)
    call move_alloc(weights, this%weights)
    call move_alloc(matrix, this%d_mat)
    call move_alloc(left, this%b_left)
    call move_alloc(right, this%b_right)
    this%order = order
    this%num_nodes = n
    this%use_lobatto = lobatto

    if (present(err)) call err%clear()
  end subroutine dg_basis_init

  subroutine dg_basis_free(this)
    class(dg_basis_t), intent(inout) :: this
    if (allocated(this%nodes)) deallocate(this%nodes)
    if (allocated(this%weights)) deallocate(this%weights)
    if (allocated(this%d_mat)) deallocate(this%d_mat)
    if (allocated(this%b_left)) deallocate(this%b_left)
    if (allocated(this%b_right)) deallocate(this%b_right)
  end subroutine dg_basis_free

end module umbra_dg_basis
