! umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
! Module: umbra_dg_basis
! Description: Discontinuous Galerkin spectral element polynomial basis and differentiation operators.

module umbra_dg_basis
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: EPSILON_DP
  use umbra_error, only: umbra_error_t, UMBRA_SUCCESS, UMBRA_ERR_QUADRATURE_ORDER
  use umbra_quadrature, only: gauss_legendre_nodes_weights, gauss_lobatto_nodes_weights
  use umbra_polynomials, only: nodal_differentiation_matrix, lagrange_interpolant, modal_to_nodal_vandermonde
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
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
    real(dp), allocatable, dimension(:,:) :: modal_matrix ! Legendre modes at collocation nodes
    real(dp), allocatable, dimension(:) :: modal_norm     ! Exact discrete mode norms
  contains
    procedure, public :: init => dg_basis_init
    procedure, public :: free => dg_basis_free
    procedure, public :: project => dg_basis_project
    procedure, public :: evaluate => dg_basis_evaluate
  end type dg_basis_t

contains

  subroutine dg_basis_init(this, order, use_lobatto, err)
    class(dg_basis_t), intent(inout) :: this
    integer(i4), intent(in) :: order
    logical, intent(in), optional :: use_lobatto
    type(umbra_error_t), intent(inout), optional :: err

    integer(i4) :: n, j, alloc_status
    logical :: lobatto
    real(dp), allocatable :: nodes(:), weights(:), matrix(:,:), left(:), right(:), modes(:,:), norms(:)
    type(umbra_error_t) :: local_error

    lobatto = .true.
    if (present(use_lobatto)) lobatto = use_lobatto
    if (order < 0_i4 .or. order == huge(order) .or. (lobatto .and. order < 1_i4)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid spectral polynomial degree", "dg_basis_init")
      return
    end if

    n = order + 1_i4
    allocate(nodes(n), weights(n), matrix(n,n), left(n), right(n), modes(n,n), norms(n), stat=alloc_status)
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

    call modal_to_nodal_vandermonde(nodes, modes, local_error)
    if (local_error%failed()) then
      if (present(err)) err = local_error
      return
    end if
    do j = 1, n
      norms(j) = sum(weights*modes(:,j)**2)
    end do
    if (.not. all(ieee_is_finite(norms)) .or. any(norms <= tiny(1.0_dp))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid discrete spectral norm", "dg_basis_init")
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
    call move_alloc(modes, this%modal_matrix)
    call move_alloc(norms, this%modal_norm)
    this%order = order
    this%num_nodes = n
    this%use_lobatto = lobatto

    if (present(err)) call err%clear()
  end subroutine dg_basis_init

  subroutine dg_basis_project(this, nodal, coefficients, err)
    ! Discrete orthogonal projection. The highest LGL mode uses its actual
    ! discrete norm (2/N), not the continuous Legendre norm (2/(2N+1)).
    class(dg_basis_t), intent(in) :: this
    real(dp), intent(in) :: nodal(:)
    real(dp), intent(out) :: coefficients(:)
    type(umbra_error_t), intent(inout), optional :: err
    integer(i4) :: n, j

    if (.not. allocated(this%modal_matrix) .or. .not. allocated(this%modal_norm)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, "Basis not initialized", "dg_basis_project")
      return
    end if
    n = this%num_nodes
    if (size(nodal) /= n .or. size(coefficients) /= n .or. .not. all(ieee_is_finite(nodal))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid nodal projection data", "dg_basis_project")
      return
    end if
    do j = 1, n
      coefficients(j) = sum(this%weights*this%modal_matrix(:,j)*nodal)/this%modal_norm(j)
    end do
    if (.not. all(ieee_is_finite(coefficients))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Unrepresentable modal coefficient", "dg_basis_project")
      return
    end if
    if (present(err)) call err%clear()
  end subroutine dg_basis_project

  subroutine dg_basis_evaluate(this, coefficients, points, values, err)
    ! Evaluate the projected reference-cell polynomial via one Legendre recurrence.
    class(dg_basis_t), intent(in) :: this
    real(dp), intent(in) :: coefficients(:), points(:)
    real(dp), intent(out) :: values(:)
    type(umbra_error_t), intent(inout), optional :: err
    integer(i4) :: n, i, j
    real(dp) :: previous, current, next, x, total

    if (.not. allocated(this%modal_norm)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, "Basis not initialized", "dg_basis_evaluate")
      return
    end if
    n = this%num_nodes
    if (size(coefficients) /= n .or. size(values) /= size(points) .or. &
        .not. all(ieee_is_finite(coefficients)) .or. .not. all(ieee_is_finite(points))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Invalid modal evaluation data", "dg_basis_evaluate")
      return
    end if
    if (any(abs(points) > 1.0_dp)) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Evaluation point outside reference cell", "dg_basis_evaluate")
      return
    end if
    do i = 1, size(points)
      x = points(i)
      previous = 1.0_dp
      current = x
      total = coefficients(1)
      if (n > 1) total = total + coefficients(2)*x
      do j = 2, n-1
        next = ((2.0_dp*real(j,dp)-1.0_dp)*x*current-real(j-1,dp)*previous)/real(j,dp)
        total = total + coefficients(j+1)*next
        previous = current
        current = next
      end do
      values(i) = total
    end do
    if (.not. all(ieee_is_finite(values))) then
      if (present(err)) call err%set(UMBRA_ERR_QUADRATURE_ORDER, &
        "Unrepresentable modal evaluation", "dg_basis_evaluate")
      return
    end if
    if (present(err)) call err%clear()
  end subroutine dg_basis_evaluate

  subroutine dg_basis_free(this)
    class(dg_basis_t), intent(inout) :: this
    if (allocated(this%nodes)) deallocate(this%nodes)
    if (allocated(this%weights)) deallocate(this%weights)
    if (allocated(this%d_mat)) deallocate(this%d_mat)
    if (allocated(this%b_left)) deallocate(this%b_left)
    if (allocated(this%b_right)) deallocate(this%b_right)
    if (allocated(this%modal_matrix)) deallocate(this%modal_matrix)
    if (allocated(this%modal_norm)) deallocate(this%modal_norm)
  end subroutine dg_basis_free

end module umbra_dg_basis
