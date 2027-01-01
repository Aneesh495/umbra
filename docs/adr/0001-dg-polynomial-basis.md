# ADR 0001: Nodal Discontinuous Galerkin Polynomial Basis

## Status
Accepted

## Context
General Relativistic Magnetohydrodynamics (GRMHD) in curved spacetimes exhibits steep gradients, relativistic shocks, and turbulent magnetorotational instabilities (MRI). Classical high-order finite difference and finite volume schemes require wide stencils across multiple mesh cells, introducing boundary communication bottlenecks and stencil truncation near coordinate singularities (such as coordinate cutoffs or black hole event horizons).

To achieve high-order accuracy with compact computational stencils, we required a spatial discretization scheme that supports element-local high-order representation and natural mesh refinement.

## Decision
We adopt a Nodal Discontinuous Galerkin (DG) method using Legendre-Gauss-Lobatto (LGL) quadrature nodes and Lagrange interpolating polynomials:

1. Spatial coordinates within each reference element $[-1, 1]^d$ are mapped to physical coordinates using affine or curvilinear geometric Jacobians.
2. Solution states are represented nodally at the tensor-product LGL points.
3. Integration of volume terms and boundary fluxes uses the same LGL quadrature rule. Under LGL quadrature, the Lagrange polynomials are mutually orthogonal, resulting in a diagonal mass matrix (exact collocation property).
4. Boundary inter-element fluxes are mediated by approximate Riemann solvers (such as HLL, HLLC, or HLLD) evaluated at collocated surface quadrature nodes.
5. High-order oscillations near shock discontinuities are controlled via positivity-preserving limiters (such as Zhang-Shu limiter) and minmod slope limiters.

## Consequences
- **Advantages**:
  - The mass matrix is strictly diagonal, eliminating the need to invert dense global or element-level mass matrices at each Runge-Kutta sub-stage.
  - Computational stencils only require immediate nearest-neighbor element face communication, enabling ideal strong scaling on distributed memory architectures.
  - Sub-element resolution enables accurate capture of turbulent eddy cascades without excessive numerical dissipation.
- **Trade-offs**:
  - Severe Courant-Friedrichs-Lewy (CFL) time step restriction proportional to $1 / (2k + 1)$ for polynomial order $k$.
  - Strong shocks can trigger Gibbs phenomena unless bounded by robust limiters and physical entropy floors.

## Endpoint-stable Legendre derivatives

Bonnet's recurrence for degree k is

`k P_k = (2k-1) x P_{k-1} - (k-1) P_{k-2}`.

Differentiating the same recurrence gives

`k P'_k = (2k-1) (P_{k-1} + x P'_{k-1}) - (k-1) P'_{k-2}`,

with P_0=1, P_1=x, P'_0=0 and P'_1=1. The Fortran kernel advances values
and derivatives together, in O(k) time and constant scratch storage.
Unlike the quotient identity involving 1-x², this recurrence does not
subtract nearly equal polynomials and then divide by a vanishing
denominator near either spectral endpoint. It also handles exactly ±1
without a tolerance-based discontinuous branch.

The independent regression evaluates the finite coefficient expansion
of P'_n for orders 2–8 at nine interior and endpoint controls (63
comparisons), retaining the existing quadrature moment and DG tests.
The claim is scoped to these bounded polynomial orders and endpoint
accuracy; it does not establish a bound for arbitrary large degree,
a new quadrature rule, or a speed improvement.

## Quadrature weights at the accepted root

For Gauss-Legendre, Newton advances z with P_n(z)/P'_n(z); the accepted node is the *updated* z. The weight 2/((1-z)(1+z) P'_n(z)^2) requires the derivative at that point. Reusing the derivative from the previous Newton iterate creates inconsistent node/weight pairs even when the Newton step meets the absolute tolerance. For Lobatto, the interior root solves P'_{n-1}(z)=0; the Legendre differential equation yields P'' and the weight is 2/(n(n-1) P_{n-1}(z)^2). Both evaluate the differentiated recurrence at the accepted node; exact odd-order centers are zero and iteration failures are reported through the existing structured error. The product (1-z)(1+z) avoids the extra rounding/cancellation of 1-z² near endpoints.

The 20-point fixture compares the positive-half weights against [NIST DLMF Table 3.5.3](https://dlmf.nist.gov/3.5.T3), independent of the implementation, in addition to existing moment and positivity checks. The old implementation's maximum relative error was 8.75e-14, despite passing aggregate moments. This does not establish accuracy at arbitrarily large quadrature orders or complete GRMHD convergence.
