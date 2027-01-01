# ADR 0004: Hamiltonian Geodesic Integration and Carter Invariant Diagnostics

## Status
Accepted as an architectural direction. The current implemented ray step is explicit classical RK4, not symplectic. The invariant projection and adaptive acceptance portions below describe intended behavior, not verified runtime features.

## Context
Simulating relativistic radiation from accretion disks and black hole shadow boundaries requires tracing null geodesics ($ds^2 = 0$) backwards in time from a distant observer's camera screen to emission surfaces or horizon interception points.

In Kerr spacetime (mass $M$, dimensionless spin $a = J/M \in [0, 1)$), the geodesic equations possess four constants of motion:
1. Rest mass $\mu^2 = -g_{\mu\nu} p^\mu p^\nu$ ($\mu=0$ for photons).
2. Conserved energy at infinity $E = -p_t$.
3. Conserved axial angular momentum $L_z = p_\phi$.
4. Carter constant $Q = p_\theta^2 + \cos^2\theta \left( a^2 (E^2 - \mu^2) + \frac{L_z^2}{\sin^2\theta} \right)$.

Standard explicit Runge-Kutta schemes can cause drift in the Carter constant over millions of ray integration steps, distorting the shadow silhouette and polarimetric polarization angles.

## Decision
We implement a high-order geodesic integration engine using a Hamiltonian formulation in Boyer-Lindquist and Kerr-Schild coordinates:

1. **Hamiltonian System**:
   $$\mathcal{H}(x^\mu, p_\nu) = \frac{1}{2} g^{\mu\nu}(x) p_\mu p_\nu = 0$$
   $$\frac{dx^\mu}{d\lambda} = \frac{\partial \mathcal{H}}{\partial p_\mu} = g^{\mu\nu} p_\nu$$
   $$\frac{dp_\mu}{d\lambda} = -\frac{\partial \mathcal{H}}{\partial x^\mu} = -\frac{1}{2} \left( \partial_\mu g^{\alpha\beta} \right) p_\alpha p_\beta$$
2. **High-Order Integrators**:
   We provide both an embedded Dormand-Prince DOPRI5(4) adaptive stepper for rapid trajectory capture and an explicit 4th-order Runge-Kutta (RK4) stepper.
3. **Continuous Invariant Auditing**:
   The intended audited stepper would evaluate the invariant Hamiltonian condition $|g^{\mu\nu} p_\mu p_\nu| < \epsilon_{null}$ and Carter constant conservation $|\Delta Q / Q_0| < 10^{-4}$ are evaluated.
4. **Adaptive Horizon Boundary Crossing**:
   Integration steps terminate when the radial coordinate passes inside the outer event horizon $r \le r_+ = M + \sqrt{M^2 - a^2}$ or escapes to infinity $r \ge r_{esc}$.

## Consequences
- **Advantages**:
  - The shadow benchmark measures discrepancy against the analytical Bardeen boundary; it is not a proof of exact geometry conservation.
  - Phase-space conservation is a motivation for a future structure-preserving stepper, not a property of the current explicit RK4 implementation.
  - Unified treatment for both Boyer-Lindquist and Horizon-penetrating Kerr-Schild coordinate systems.
- **Trade-offs**:
  - Evaluation of Christoffel connection coefficients or metric derivative tensors $\partial_\mu g^{\alpha\beta}$ increases floating-point operation count per ray step.

The signed historical evidence bundle contains a legacy key named carter_constant_symplectic_conservation. Its numeric Carter drift test is a trajectory diagnostic, not proof of symplectic integration. The historical receipt is preserved unchanged.

## Algebraic contraction of the Hamiltonian right-hand side

With covariant momentum p and symmetric metric g, define v^rho = g^{rho a} p_a. Differentiate g^{-1} g = I to obtain partial_mu g^{ab} = -g^{a rho} (partial_mu g_{rho sigma}) g^{sigma b}. Substituting into the Hamilton equation gives dp_mu/dlambda = (1/2) v^rho v^sigma partial_mu g_{rho sigma}. The position derivative already computes v, so the force contraction can reuse it. In d dimensions this reduces the force's scalar summation terms from d^5 to d^3 (1024 to 64 in four dimensions), without changing the RK4 scheme or metric-derivative stencil. Floating-point association changes; 48 Kerr states compare all components with the literal inverse-metric derivative, and an independent Schwarzschild radial-null solution checks sign and magnitude. Five matched 2,000-state complete-RHS workloads report median CPU time for literal and contracted forms with checksum agreement; timings are not asserted as universal speedups. This does not turn RK4 into a symplectic integrator or establish conservation beyond the tested cases.


### Failure semantics of an explicit RK stage

Metric evaluation and the fourth-order finite-difference stencil form a single derivative observation. If any sampled coordinate is outside the metric's admissible domain, the stencil cannot supply a valid derivative; subsequent successful samples must not erase that failure. The Hamiltonian and connection helpers propagate the original status before using metric data. RK4 computes four temporary stage derivatives before committing any position, momentum or affine parameter. A failed stage returns the original diagnostic and leaves the prior ray unchanged, permitting an explicit smaller-step retry. If no status output is provided, the operation fails closed rather than returning an apparently valid derivative. An initialized, bounded flat metric fixture rejects a known intermediate radial sample and independently checks a subsequent valid step (constant radial derivative \(-1\)). This is atomic failure handling for the numerical step, not proof of physically accurate horizon event location or successful full image rendering.
