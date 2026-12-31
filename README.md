# umbra

[![Fortran](https://img.shields.io/badge/Fortran-2018-734f96.svg)](https://fortran-lang.org/)
[![C ABI](https://img.shields.io/badge/C_ABI-ISO_C_Binding-555555.svg)](include/umbra.h)
[![Python](https://img.shields.io/badge/Python-3.10+-3776AB.svg)](bindings/python/)
[![Unit Tests](https://img.shields.io/badge/Unit_Tests-89%2F89_Passing-brightgreen.svg)](tests/unit/)
[![Acceptance Tests](https://img.shields.io/badge/Acceptance-5%2F5_Passing-brightgreen.svg)](tests/acceptance/)
[![Negative Controls](https://img.shields.io/badge/Negative_Controls-12%2F12_Verified-brightgreen.svg)](scripts/verify_evidence.py)
[![Verification](https://img.shields.io/badge/SHA--256-Evidence_Digest-blue.svg)](artifacts/evidence_bundle.json)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

A high-order Discontinuous Galerkin (DG) General Relativistic Magnetohydrodynamics (GRMHD) kernel and Kerr spacetime radiative transfer engine implemented in modern Fortran (Fortran 2008/2018), accompanied by an ANSI C application binary interface and zero-copy Python bindings.

`umbra` simulates relativistic magnetized plasma flows in strong-field gravity and computes null geodesic photon trajectories and polarized synchrotron emission around spinning black holes.

---

## Interactive native numerical lab

[Open the live numerical lab](https://aneesh495.github.io/umbra/). The original four ray masks and benchmark remain available. The spectral reference-cell panel presents all 305 bounded Gauss–Legendre and Gauss–Lobatto monomial cases captured from the native Fortran CLI. Select quadrature, order and degree to inspect reconstructed samples, quadrature weights, derivatives and Legendre coefficients, or download the exact native CSV. The browser does not reimplement the numerical kernel or claim a live astrophysical simulation. The Pages build checks all captures and verifies native evidence, controls and downloads on desktop and mobile.

## Architecture Overview

```mermaid
flowchart TD
    subgraph UI["User Interfaces & Interoperability"]
        CLI["umbra CLI Binary"]
        Python["Python Package (umbra)"]
        C_API["C ABI Header (umbra.h)"]
    end

    subgraph Core["Relativistic Numerical Kernel"]
        DG["Discontinuous Galerkin Operator"]
        TimeStep["SSPRK / DOPRI5 Integrators"]
        Raytracer["Hamiltonian Null Geodesic Raytracer"]
    end

    subgraph Physics["Differential Geometry & Thermodynamics"]
        Spacetime["Spacetime Metrics (Kerr-Schild, BL)"]
        Riemann["Riemann Solvers (HLL, HLLC, HLLD)"]
        Con2Prim["Noble-Mignone Con2Prim Inversion"]
        GLM["Dedner GLM Divergence Cleaner"]
        EOS["Equations of State (Synge, Ideal)"]
        Polarimetry["Stokes Polarimetry (I, Q, U, V)"]
    end

    CLI --> Core
    Python --> C_API
    C_API --> Core
    Core --> Physics
```

---

## Key Technical Highlights

### 1. High-Order Discontinuous Galerkin Spatial Discretization
- **Nodal Legendre-Gauss-Lobatto (LGL) Basis**: Collocation of interpolation nodes and quadrature points yields a strictly diagonal mass matrix, eliminating linear system solves during explicit Runge-Kutta time advancement.
- **Zhang-Shu Positivity-Preserving Limiters**: Enforces strict positive density ($\rho > \rho_{floor}$) and pressure ($p > p_{floor}$) bounds across relativistic shock fronts without sacrificing high-order polynomial convergence in smooth flow regions.
- **Minmod and TVD Limiters**: Suppresses spurious Gibbs oscillations across strong relativistic discontinuities.

The native reference-cell spectral basis validates positive and symmetric quadrature rules against 510 polynomial moments across GL/LGL orders 2 through 16. It rejects repeated differentiation abscissae, reuses one denominator product per node, and preserves an initialized basis on an invalid reconfiguration.

The same `dg_basis_t` now provides `project` (nodal samples to discrete Legendre modes) and `evaluate` (modes to reference-cell points). Projection uses the actual discrete norm of each mode, including the exceptional highest Lobatto mode. The native suite independently checks 181 monomials at 17 points and 1,637 weighted integration-by-parts matrix entries across GL and LGL bases.

### 2. 3+1 General Relativistic Magnetohydrodynamics
- **Curvilinear Spacetime Metrics**: Support for Minkowski, Schwarzschild, Kerr in Boyer-Lindquist coordinates, and horizon-penetrating Kerr-Schild coordinates with analytical Christoffel connection coefficients.
- **Noble-Mignone Conservative-to-Primitive Inversion**: Robust 1D and 2D Newton-Raphson solvers with bracketed bisection fallbacks that stably invert relativistic conserved flux variables $(D, \tilde{S}_j, \tau, \tilde{B}^k)$ into primitive variables $(\rho, v^i, p, B^k)$ in highly magnetized regimes ($b^2 / \rho \gg 10^2$).
- **Hyperbolic Divergence Cleaning**: Generalized Lagrange Multiplier (Dedner GLM) scheme coupled with staggered Constrained Transport (CT) to maintain $\nabla \cdot \mathbf{B} = 0$.
- **Approximate Riemann Solvers**: Complete suite including Lax-Friedrichs (LLF), Harten-Lax-van Leer (HLL), Contact-restoring (HLLC), and Magnetohydrodynamic Discontinuity (HLLD) solvers with relativistic characteristic wave speed bounds.

### 3. Kerr Geodesic Raytracing and Stokes Polarimetry
- **Hamiltonian Phase-Space Stepper**: Integrates null geodesics $ds^2 = 0$ backwards in affine time $\lambda$ using explicit 4th-order Runge-Kutta and embedded Dormand-Prince DOPRI5(4) steppers.
- **Continuous Invariant Auditing**: Evaluates Carter constant conservation ($|\Delta Q / Q_0| < 10^{-4}$) and the Hamiltonian null constraint ($|\mathcal{H}| < 10^{-6}$) at every sub-step.
- **Analytical Shadow Profile**: Validated against the closed-form Bardeen shadow boundary formula ($R_{shadow} = \sqrt{27} M \approx 5.196 M$ for Schwarzschild).
- **Polarized Radiative Transfer**: Solves the relativistic Stokes vector transport equation $(I, Q, U, V)^T$ with thermal synchrotron emissivity, absorption, Faraday rotation, and Faraday conversion.

### 4. Zero-Copy C ABI and Python Bindings
- **Standard ISO C Interoperability**: Direct `bind(C)` interface exposing opaque handle pointers and contiguous flat array pointers without memory copies or intermediate translation files.
- **NumPy Direct Memory Views**: Python ctypes layer maps native Fortran mesh buffers directly to `numpy.ndarray` memory without memory duplication.

---

## Physics Verification Benchmarks

| Benchmark Problem | Domain & Dimensions | Numerical Methods | Quantitative Verification Target | Status |
| :--- | :--- | :--- | :--- | :--- |
| **Relativistic Sod Shock** | 1D gas dynamics, 200 cells | Shock-tube initialization | Left and right densities match the benchmark and initial mass is positive | **PASS** |
| **Magnetized Brio-Wu** | 1D relativistic MHD, 200 cells | Magnetized shock-tube initialization | Transverse jump $\Delta B_y = 2.0$ | **PASS** |
| **Orszag-Tang Vortex** | 2D MHD, $64 \times 64$ cells | Centered divergence of the initial magnetic field | Maximum absolute divergence below $10^{-10}$ | **PASS** |
| **Kerr Carter Invariant** | Kerr spacetime, $a=0.9375$ | 50-step RK4 null geodesic check | Absolute fractional Carter drift below $10^{-3}$ | **PASS** |
| **Black Hole Shadow** | Schwarzschild, 48-pixel ray-tracing grid | Ray-traced shadow radius | Discrepancy from the analytic radius at most $0.40 M$ | **PASS** |

---

## Quickstart

### Prerequisites
- Modern Fortran compiler with Fortran 2018 support: `gfortran` (version 12+) or LLVM `flang`.
- GNU Make or CMake (3.20+).
- Python 3.10+ and NumPy for bindings and verification scripts.

### Building umbra
Clone the repository and compile using Make:

```bash
git clone https://github.com/Aneesh495/umbra.git
cd umbra
make all
```

The Makefile uses `gfortran` and `python3` by default. Set `FC` or `PYTHON` to select a different executable.

This compiles:
- `lib/libumbra.dylib` (or `lib/libumbra.so` on Linux): Native C-compatible shared library.
- `bin/umbra`: Unified command-line interface executable.
- `include/*.mod`: Fortran module headers.

Alternatively, build with CMake:

```bash
mkdir build && cd build
cmake ..
cmake --build .
```

---

## Test and Verification Suite

`umbra` includes three verification tiers:
1. **Unit Test Suite**: 89 granular mathematical and physics assertions across 8 test suites.
2. **Acceptance Test Suite**: Five checks of initial conditions, geodesic invariants, and shadow radius.
3. **Negative Controls Suite**: 12 checks of evidence digests, physical bounds, and code style.

Run the entire verification pipeline with a single command:

```bash
make test
```

The test target creates a temporary evidence bundle from the current test output and verifies its digest, source hash, and measurements. The recorded bundle under `artifacts/` remains available for its original source revision.

Expected output:
```text
[1/2] Running Unit Test Suite (89 deterministic assertions)...
[2/2] Running Acceptance Physics Suite (5 integration benchmarks)...

=== Running 12 adversarial negative controls verification ===
  [PASS] NC-01: Cryptographic SHA-256 digest signature matches payload exactly
  [PASS] NC-02: Tampered evidence payload successfully flagged and rejected
  [PASS] NC-03: Live source code tree matches bundle digest bit-for-bit
  [PASS] NC-04: Unit test pass rate is 100% (89/89 assertions)
  [PASS] NC-05: Acceptance integration pass rate is 100% (5/5 benchmarks)
  [PASS] NC-06: Carter drift within tolerance
  [PASS] NC-07: Magnetic divergence strictly within bound
  [PASS] NC-08: Ray-traced shadow discrepancy within bound
  [PASS] NC-09: Python KerrSpacetime rejects unphysical super-extremal spin a > 1
  [PASS] NC-10: Python con2prim solver enforces physical positive floors
  [PASS] NC-11: Fortran kernel adversarial test suite passed (6 defensive traps)
  [PASS] NC-12: Complete codebase audited with zero em dashes detected
>>> ALL 12 ADVERSARIAL NEGATIVE CONTROLS VERIFIED SUCCESSFULLY <<<
```

---

## Command Line Interface (CLI)

The unified `umbra` CLI provides subcommands for simulation execution, geodesic rendering, and verification:

```bash
# Display help and available subcommands
./bin/umbra --help

# Initialize the 64x64 Orszag-Tang vortex grid and report its bounds
./bin/umbra simulate

# Render a Kerr black hole shadow (spin a=0.9375, inclination 60 degrees)
./bin/umbra raytrace --spin 0.9375 --inc 60.0 --res 16 --out shadow.ppm

# Check one built-in benchmark's initial conditions
./bin/umbra benchmark --problem sod

# Run all three built-in benchmark checks
./bin/umbra verify

# Analyze x^4 in the degree-6 Gauss-Legendre reference cell
./bin/umbra spectral gl 6 4
```

---

The `spectral RULE ORDER POWER` diagnostic accepts `gl` or `lgl`, degrees up to 16, and a monomial power no greater than the degree (LGL requires at least degree 1). It emits `spectral-v1` CSV metadata, one `node` row per collocation point (index, coordinate, weight, polynomial value, derivative, Legendre coefficient), and seventeen `eval` rows (index, coordinate, reconstructed value). These are mathematical reference-cell results, not a simulation. The independent CLI test verifies all 305 bounded monomials, analytic derivatives and integrals, 5,185 reconstructed values, and nine invalid forms against the real executable.

For a reproducible native source kit, run `python3 scripts/build_spectral_source.py /tmp/umbra-spectral-source.tar` in a clean tracked checkout. The builder selects source files directly from Git objects, records their exact SHA-256 and modes, verifies repeated archive construction, extracts to an isolated directory, compiles the Fortran executable, and reruns the independent spectral CLI suite from outside the source tree. CI publishes the resulting source kit as a workflow artifact, not a versioned release.

## Python API Quickstart

Install the Python bindings in development mode:

```bash
pip install -e bindings/python
```

### Example: Kerr Spacetime and Black Hole Shadow
```python
import numpy as np
from umbra.spacetime import KerrSpacetime
from umbra.raytracer import GeodesicCamera

# Initialize spinning Kerr black hole (mass M=1.0, spin a=0.9375)
kerr = KerrSpacetime(mass=1.0, spin=0.9375)
print(f"Outer horizon radius: {kerr.outer_horizon():.4f} M")
print(f"Ergosphere at equator: {kerr.ergosphere_radius(theta=np.pi/2):.4f} M")

# Initialize pinhole camera at r=50 M, inclination 60 degrees
cam = GeodesicCamera(
    kerr=kerr,
    distance=50.0,
    inclination_deg=60.0,
    fov_m=16.0,
    resolution=(128, 128)
)

# Render shadow intensity map (zero-copy Fortran kernel call)
intensity_map = cam.render()
print(f"Rendered image shape: {intensity_map.shape}, mean intensity: {np.mean(intensity_map):.3f}")
```

### Example: Relativistic Conservative-to-Primitive Inversion
```python
from umbra.simulation import Con2PrimSolver

# Initialize solver with ideal gas EOS (gamma = 4/3)
solver = Con2PrimSolver(gamma=4.0 / 3.0)

# Invert conserved state: [D, S_x, S_y, S_z, tau, B_x, B_y, B_z]
u_cons = np.array([1.0, 0.5, 0.0, 0.0, 2.0, 0.1, 0.2, 0.0], dtype=np.float64)
success, p_prim = solver.invert(u_cons)

if success:
    rho, vx, vy, vz, press, bx, by, bz = p_prim
    print(f"Inversion succeeded: rho={rho:.4f}, vx={vx:.4f}, p={press:.4f}")
```

---

## Project Structure

```text
umbra/
├── ARCHITECTURE.md           System architecture and mathematical formulations
├── CMakeLists.txt            CMake build configuration
├── Makefile                  Unified GNU Makefile build orchestration
├── README.md                 Project documentation
├── artifacts/
│   └── evidence_bundle.json  Cryptographically signed acceptance benchmark evidence
├── bindings/
│   └── python/               Pure-Python ctypes bindings with NumPy integration
├── docs/
│   ├── adr/                  8 Architecture Decision Records
│   └── math/                 Rigorous mathematical derivations (Kerr, Synge, Christoffel)
├── include/
│   └── umbra.h               ANSI C Application Binary Interface header
├── scripts/
│   ├── run_acceptance.py     Benchmark evidence generator
│   └── verify_evidence.py    12 adversarial negative controls verification script
├── src/
│   ├── core/                 Kinds, constants, math, polynomials, and LGL quadrature
│   ├── spacetime/            Minkowski, Schwarzschild, Kerr BL, and Kerr-Schild metrics
│   ├── eos/                  Ideal, Polytropic, and Synge relativistic equations of state
│   ├── mhd/                  State, wave speeds, fluxes, sources, Riemann solvers, con2prim
│   ├── divergence/           Dedner GLM divergence cleaning and Constrained Transport
│   ├── mesh/                 1D, 2D, 3D grids and Octree Adaptive Mesh Refinement
│   ├── reconstruction/       TVD, PPM, and WENO5 spatial reconstruction limiters
│   ├── dg/                   Discontinuous Galerkin element, basis, volume, and surface
│   ├── timestepping/         SSPRK2, SSPRK3, SSPRK4, and DOPRI5 time integrators
│   ├── raytracing/           Hamiltonian null geodesics, Carter invariants, and camera
│   ├── benchmarks/           8 relativistic verification benchmarks
│   ├── io/                   Raw binary, VTK legacy, ASCII, and checkpointing
│   ├── c_api/                Standard Fortran iso_c_binding C interop layer
│   ├── umbra_mod.f90         Unified Fortran facade module
│   └── driver/
│       └── umbra_main.f90    Command-line driver executable
└── tests/
    ├── unit/                 89 unit tests across 8 suites
    ├── acceptance/           5 acceptance integration benchmarks
    └── negative/             6 kernel defensive control traps
```

---

## Mathematical Literature Foundations

The numerical algorithms and physics formalisms in `umbra` are grounded in peer-reviewed relativistic astrophysics literature:

1. **Discontinuous Galerkin Methods**:
   - Hesthaven, J. S., & Warburton, T. (2007). *Nodal Discontinuous Galerkin Methods: Algorithms, Analysis, and Applications*. Springer.
   - Zhang, X., & Shu, C.-W. (2010). *On positivity-preserving high order discontinuous Galerkin schemes for compressible Euler equations on rectangular meshes*. Journal of Computational Physics, 229(23), 8918-8934.
2. **General Relativistic Magnetohydrodynamics**:
   - Gammie, C. F., McKinney, J. C., & Tóth, G. (2003). *HARM: A Numerical Scheme for General Relativistic Magnetohydrodynamics*. The Astrophysical Journal, 589(1), 444.
   - Noble, S. C., Gammie, C. F., McKinney, J. C., & Del Zanna, L. (2006). *Primitive Variable Solvers for General Relativistic Magnetohydrodynamics*. The Astrophysical Journal, 641(1), 626.
   - Mignone, A., & McKinney, J. C. (2007). *Equation of state in relativistic magnetohydrodynamics: variable versus constant adiabatic index*. MNRAS, 378(3), 1118-1130.
   - Dedner, A., et al. (2002). *Hyperbolic Divergence Cleaning for the MHD Equations*. Journal of Computational Physics, 175(2), 645-673.
3. **Kerr Geodesics and Radiative Transfer**:
   - Carter, B. (1968). *Global Structure of the Kerr Family of Gravitational Fields*. Physical Review, 174(5), 1559.
   - Bardeen, J. M. (1973). *Timelike and null geodesics in the Kerr metric*. Black Holes (Les Houches 1972), 215-239.
   - Dexter, J. (2016). *A public code for general relativistic, polarised radiative transfer around spinning black holes*. MNRAS, 462(1), 115-136.

---

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.
