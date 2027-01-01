!> umbra: High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer
!> Command-line driver and entrypoint executable
program umbra_main
  use umbra_kinds, only: dp, i4
  use umbra_constants, only: PRIM_RHO, PRIM_P
  use umbra_timer, only: umbra_timer_t
  use umbra_camera, only: camera_t
  use umbra_kerr_bl, only: kerr_bl_metric_t
  use umbra_geodesic_integrator, only: ray_state_t, integrate_geodesic_step_guarded
  use umbra_bench_kerr_shadow, only: kerr_shadow_boundary_analytic, kerr_shadow_radius_schwarzschild, &
                                     verify_kerr_shadow_benchmark
  use umbra_grid1d, only: grid1d_t
  use umbra_grid2d, only: grid2d_t
  use umbra_bench_sod, only: init_bench_sod_1d
  use umbra_bench_briowu, only: init_bench_briowu_1d
  use umbra_bench_orszag_tang, only: init_bench_orszag_tang_2d
  use umbra_io_ascii, only: write_slice_1d_ascii, write_ppm_image
  use umbra_error, only: umbra_error_t
  use umbra_dg_basis, only: dg_basis_t
  implicit none

  integer(i4) :: num_args
  character(len=256) :: subcommand
  type(umbra_timer_t) :: main_timer

  call main_timer%start()

  num_args = command_argument_count()
  if (num_args < 1) then
    call print_usage()
    stop 0
  end if

  call get_command_argument(1, subcommand)

  select case (trim(subcommand))
  case ("--help", "-h", "help")
    call print_usage()
  case ("--version", "-v", "version")
    call print_version()
  case ("raytrace")
    call run_cli_raytrace()
  case ("benchmark")
    call run_cli_benchmark()
  case ("simulate")
    call run_cli_simulate()
  case ("verify")
    call run_cli_verify()
  case ("spectral")
    call run_cli_spectral()
  case default
    write(*, '(A, A)') "umbra: unknown subcommand: ", trim(subcommand)
    write(*, '(A)') "Run 'umbra --help' for available commands."
    stop 1
  end select

  call main_timer%stop()

contains

  subroutine print_version()
    write(*, '(A)') "umbra version 1.0.0"
    write(*, '(A)') "High-Order Discontinuous Galerkin GRMHD Kernel & Kerr Radiative Transfer"
    write(*, '(A)') "Built with modern Fortran (Fortran 2008/2018 standard compliance)"
  end subroutine print_version

  subroutine print_usage()
    write(*, '(A)') "Usage: umbra <subcommand> [options]"
    write(*, '(/, A)') "Subcommands:"
    write(*, '(A)') "  simulate    Initialize the 64x64 Orszag-Tang vortex example"
    write(*, '(A)') "  raytrace    Render Kerr black hole shadow via null geodesic integration"
    write(*, '(A)') "  benchmark   Execute analytical verification benchmarks (Sod, Brio-Wu, Shadow)"
    write(*, '(A)') "  verify      Run the built-in shock state and shadow radius checks"
    write(*, '(A)') "  spectral    Reference-cell polynomial projection and differentiation (CSV)"
    write(*, '(A)') "  version     Display version and architecture information"
    write(*, '(A)') "  help        Display this help message"
    write(*, '(/, A)') "Examples:"
    write(*, '(A)') "  umbra raytrace --spin 0.9375 --inc 60.0 --res 128 --out shadow.ppm"
    write(*, '(A)') "  umbra benchmark --problem sod"
    write(*, '(A)') "  umbra simulate"
    write(*, '(A)') "  umbra verify"
    write(*, '(A)') "  umbra spectral gl 6 4"
  end subroutine print_usage

  subroutine run_cli_spectral()
    ! User-facing, bounded reference-cell algebra diagnostic (no physical state).
    type(dg_basis_t) :: basis
    type(umbra_error_t) :: err
    character(len=64) :: rule, arg
    integer(i4) :: order, power, i, n, status
    logical :: lobatto
    real(dp), allocatable :: nodal(:), coefficients(:), derivative(:)
    real(dp) :: points(17), values(17)

    lobatto = .false.
    order = -1_i4
    power = -1_i4
    if (command_argument_count() /= 4) call spectral_usage_error()
    call get_command_argument(2,rule,status=status)
    if (status /= 0) call spectral_usage_error()
    select case (trim(rule))
    case ("gl")
      lobatto = .false.
    case ("lgl")
      lobatto = .true.
    case default
      call spectral_usage_error()
    end select
    call get_command_argument(3,arg,status=status)
    if (status /= 0 .or. len_trim(arg) == 0 .or. len_trim(arg) > 2) call spectral_usage_error()
    if (verify(trim(arg),"0123456789") /= 0) call spectral_usage_error()
    read(arg,*,iostat=status) order
    if (status /= 0) call spectral_usage_error()
    call get_command_argument(4,arg,status=status)
    if (status /= 0 .or. len_trim(arg) == 0 .or. len_trim(arg) > 2) call spectral_usage_error()
    if (verify(trim(arg),"0123456789") /= 0) call spectral_usage_error()
    read(arg,*,iostat=status) power
    if (status /= 0) call spectral_usage_error()
    if (order < 0 .or. order > 16 .or. power < 0 .or. power > order) call spectral_usage_error()
    if (lobatto .and. order == 0) call spectral_usage_error()

    call basis%init(order,lobatto,err)
    if (err%failed()) then
      call err%print()
      stop 1
    end if
    n = basis%num_nodes
    allocate(nodal(n),coefficients(n),derivative(n))
    nodal = basis%nodes**power
    derivative = matmul(basis%d_mat,nodal)
    call basis%project(nodal,coefficients,err)
    if (err%failed()) then
      call err%print()
      stop 1
    end if
    do i = 1, size(points)
      points(i) = -1.0_dp + real(i-1,dp)/8.0_dp
    end do
    call basis%evaluate(coefficients,points,values,err)
    if (err%failed()) then
      call err%print()
      stop 1
    end if

    write(*,'(A,",",A,",",I0,",",I0)') "spectral-v1", trim(rule), order, power
    do i = 1, n
      write(*,'(A,",",I0,5(",",ES24.16E3))') "node",i-1,basis%nodes(i),basis%weights(i), &
        nodal(i),derivative(i),coefficients(i)
    end do
    do i = 1, size(points)
      write(*,'(A,",",I0,2(",",ES24.16E3))') "eval",i-1,points(i),values(i)
    end do
    call basis%free()
    deallocate(nodal,coefficients,derivative)
  end subroutine run_cli_spectral

  subroutine spectral_usage_error()
    write(0,'(A)') "Usage: umbra spectral gl|lgl ORDER POWER (0 <= POWER <= ORDER <= 16, lgl ORDER >= 1)"
    stop 1
  end subroutine spectral_usage_error

  subroutine run_cli_raytrace()
    real(dp) :: spin, inc_deg, fov_m
    integer(i4) :: res, i
    character(len=256) :: opt, val, out_path
    type(camera_t) :: camera
    type(kerr_bl_metric_t) :: metric
    type(ray_state_t) :: ray
    type(umbra_error_t) :: err
    real(dp), allocatable :: intensity(:,:)
    real(dp) :: r_horiz, r_escape, d_lam, accepted_step
    integer(i4) :: ix, iy, step_idx, max_steps, captured_count

    ! Defaults
    spin = 0.9_dp
    inc_deg = 60.0_dp
    fov_m = 20.0_dp
    res = 64_i4
    out_path = "shadow.ppm"

    i = 2
    do while (i <= command_argument_count())
      call get_command_argument(i, opt)
      if (i + 1 <= command_argument_count()) then
        call get_command_argument(i + 1, val)
        select case (trim(opt))
        case ("--spin")
          read(val, *) spin
        case ("--inc")
          read(val, *) inc_deg
        case ("--res")
          read(val, *) res
        case ("--fov")
          read(val, *) fov_m
        case ("--out")
          out_path = trim(val)
        end select
        i = i + 2
      else
        i = i + 1
      end if
    end do

    write(*, '(A)') "============================================================"
    write(*, '(A)') "umbra: Kerr Black Hole Null Geodesic Raytracer"
    write(*, '(A, F8.4)') "  Spin parameter a/M      : ", spin
    write(*, '(A, F8.2)') "  Observer inclination    : ", inc_deg
    write(*, '(A, F8.2)') "  Field of view (M)       : ", fov_m
    write(*, '(A, I0, A, I0)') "  Camera resolution       : ", res, "x", res
    write(*, '(A, A)')    "  Output destination      : ", trim(out_path)
    write(*, '(A)') "============================================================"

    allocate(intensity(res, res))
    intensity = 1.0_dp ! Background illumination

    metric%mass = 1.0_dp
    metric%spin = spin
    r_horiz = metric%horizon_outer() + 0.01_dp
    r_escape = 200.0_dp
    d_lam = 0.1_dp
    max_steps = 2000
    captured_count = 0

    call camera%init(100.0_dp, inc_deg, fov_m, res, res)

    do iy = 1, res
      do ix = 1, res
        call camera%spawn_ray(ix, iy, metric, ray, err)
        if (err%failed()) then
          call err%print()
          error stop 1
        end if
        do step_idx = 1, max_steps
          call integrate_geodesic_step_guarded(metric, ray, d_lam, r_horiz, r_escape, accepted_step, err)
          if (err%failed()) then
            call err%print()
            error stop 1
          end if
          if (ray%terminated) exit
        end do
        if (ray%captured_by_horizon) then
          intensity(ix, iy) = 0.0_dp ! Shadow interior
          captured_count = captured_count + 1
        end if
      end do
    end do

    call write_ppm_image(trim(out_path), res, res, intensity, err)
    if (err%failed()) then
      call err%print()
      error stop 1
    end if
    call camera%free()
    deallocate(intensity)

    write(*, '(A, I0, A, I0, A, F6.2, A)') "Raytracing complete. Captured ", captured_count, &
                                          " / ", res * res, " rays (", &
                                          100.0_dp * real(captured_count, dp) / real(res * res, dp), "%)."
    write(*, '(A, A)') "Wrote shadow image to: ", trim(out_path)
  end subroutine run_cli_raytrace

  subroutine run_cli_benchmark()
    character(len=64) :: prob_name, option

    prob_name = "all"
    select case (command_argument_count())
    case (1)
      continue
    case (2)
      call get_command_argument(2, prob_name)
      if (prob_name == "--all") prob_name = "all"
    case (3)
      call get_command_argument(2, option)
      if (option /= "--problem") then
        write(*, '(A)') "Usage: umbra benchmark [all | sod | shadow | --problem NAME]"
        stop 1
      end if
      call get_command_argument(3, prob_name)
    case default
      write(*, '(A)') "Usage: umbra benchmark [all | sod | shadow | --problem NAME]"
      stop 1
    end select
    call run_benchmark_cases(trim(prob_name))
  end subroutine run_cli_benchmark

  subroutine run_benchmark_cases(prob_name)
    character(len=*), intent(in) :: prob_name
    logical :: shadow_passed, sod_passed, briowu_passed

    shadow_passed = .true.
    sod_passed = .true.
    briowu_passed = .true.

    write(*, '(A)') "============================================================"
    write(*, '(A)') "umbra: Analytical Verification Benchmarks"
    write(*, '(A)') "============================================================"

    select case (prob_name)
    case ("shadow", "kerr_shadow")
      write(*, '(A)') "Running Kerr Shadow Bardeen analytic verification..."
      call verify_shadow_benchmark(shadow_passed)

    case ("sod")
      write(*, '(A)') "Running Relativistic Sod shock tube initial condition verification..."
      call verify_sod_benchmark(sod_passed)

    case ("all")
      write(*, '(A)') "[1/3] Kerr Shadow Bardeen analytic verification:"
      call verify_shadow_benchmark(shadow_passed)

      write(*, '(/, A)') "[2/3] Relativistic Sod shock tube verification:"
      call verify_sod_benchmark(sod_passed)

      write(*, '(/, A)') "[3/3] Magnetized Brio-Wu shock tube verification:"
      call verify_briowu_benchmark(briowu_passed)

    case default
      write(*, '(A, A)') "Unknown benchmark problem: ", trim(prob_name)
      stop 1
    end select
    if (.not. (shadow_passed .and. sod_passed .and. briowu_passed)) stop 1
  end subroutine run_benchmark_cases

  subroutine verify_shadow_benchmark(passed)
    logical, intent(out) :: passed
    real(dp) :: max_err

    call verify_kerr_shadow_benchmark(0.0_dp, 90.0_dp, 64_i4, 0.25_dp, max_err, passed)
    if (passed) then
      write(*, '(A, E12.4, A)') "  PASS: Schwarzschild shadow radius within tolerance (discrepancy: ", max_err, ")"
    else
      write(*, '(A, E12.4, A)') "  FAIL: Shadow radius outside tolerance (discrepancy: ", max_err, ")"
    end if
  end subroutine verify_shadow_benchmark

  subroutine verify_sod_benchmark(valid)
    logical, intent(out) :: valid
    type(grid1d_t) :: grid
    type(umbra_error_t) :: err

    call grid%init(100_i4, 0.0_dp, 1.0_dp)
    call init_bench_sod_1d(grid, 0.5_dp, err)

    valid = .true.
    if (abs(grid%prim(PRIM_RHO, 1) - 10.0_dp) > 1.0e-12_dp) valid = .false.
    if (abs(grid%prim(PRIM_RHO, 100) - 1.0_dp) > 1.0e-12_dp) valid = .false.

    if (valid) then
      write(*, '(A)') "  PASS: Relativistic Sod states initialized correctly."
    else
      write(*, '(A)') "  FAIL: State mismatch in Sod shock tube."
    end if

    call grid%free()
  end subroutine verify_sod_benchmark

  subroutine verify_briowu_benchmark(valid)
    logical, intent(out) :: valid
    type(grid1d_t) :: grid
    type(umbra_error_t) :: err

    call grid%init(100_i4, 0.0_dp, 1.0_dp)
    call init_bench_briowu_1d(grid, 0.5_dp, err)

    valid = .true.
    if (abs(grid%prim(PRIM_RHO, 1) - 1.0_dp) > 1.0e-12_dp) valid = .false.
    if (abs(grid%prim(PRIM_RHO, 100) - 0.125_dp) > 1.0e-12_dp) valid = .false.

    if (valid) then
      write(*, '(A)') "  PASS: Magnetized Brio-Wu states initialized correctly."
    else
      write(*, '(A)') "  FAIL: State mismatch in Brio-Wu shock tube."
    end if

    call grid%free()
  end subroutine verify_briowu_benchmark

  subroutine run_cli_simulate()
    type(grid2d_t) :: grid
    type(umbra_error_t) :: err
    integer(i4) :: nx, ny

    nx = 64_i4
    ny = 64_i4

    call grid%init(nx, ny, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp)

    write(*, '(A)') "============================================================"
    write(*, '(A)') "umbra: 2D Relativistic Orszag-Tang Simulation Setup"
    write(*, '(A, I0, A, I0)') "  Grid resolution : ", nx, "x", ny
    write(*, '(A)') "============================================================"

    call init_bench_orszag_tang_2d(grid, err)

    write(*, '(A, E12.4)') "  Min density             : ", minval(grid%prim(PRIM_RHO, 1:nx, 1:ny))
    write(*, '(A, E12.4)') "  Max density             : ", maxval(grid%prim(PRIM_RHO, 1:nx, 1:ny))
    write(*, '(A, E12.4)') "  Min gas pressure        : ", minval(grid%prim(PRIM_P, 1:nx, 1:ny))
    write(*, '(A, E12.4)') "  Max gas pressure        : ", maxval(grid%prim(PRIM_P, 1:nx, 1:ny))
    write(*, '(A)') "Simulation grid successfully initialized."

    call grid%free()
  end subroutine run_cli_simulate

  subroutine run_cli_verify()
    call run_benchmark_cases("all")
    write(*, '(A)') "All three built-in benchmark checks passed."
  end subroutine run_cli_verify

end program umbra_main
