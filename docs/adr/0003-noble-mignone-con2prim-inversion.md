# ADR 0003: Noble-Mignone Relativistic Conservative-to-Primitive Inversion

## Status
Accepted

## Context
General Relativistic Magnetohydrodynamics evolves conservative flux balances:

$$\partial_t \mathbf{U} + \partial_i \mathbf{F}^i(\mathbf{P}) = \mathbf{S}(\mathbf{P})$$

where the conserved variables $\mathbf{U} = (\rho^*, \tilde{S}_j, \tau, \tilde{B}^j)$ are defined in terms of primitives $\mathbf{P} = (\rho, v^j, p, B^j)$ via:
$$\rho^* = \alpha \sqrt{\gamma} \rho \Gamma$$
$$\tilde{S}_j = \alpha \sqrt{\gamma} \left( (w + B^2) v_j - (v \cdot B) B_j \right)$$
$$\tau = \alpha \sqrt{\gamma} \left( w \Gamma^2 - p + \frac{1}{2} B^2 (1 + v^2) - \frac{1}{2} (v \cdot B)^2 \right) - \rho^*$$
$$\tilde{B}^j = \alpha \sqrt{\gamma} B^j$$

Because the relativistic Lorentz factor $\Gamma = (1 - v_k v^k)^{-1/2}$ and enthalpy $w = \rho + \frac{\gamma_{eos}}{\gamma_{eos} - 1} p$ couple velocity, pressure, and magnetic energy nonlinearly, no closed-form algebraic inverse $\mathbf{P}(\mathbf{U})$ exists.

In extreme astrophysical regimes (such as black hole magnetospheres where magnetic energy dominates rest-mass energy $b^2/\rho \gg 10^2$), numerical inversion can encounter non-convergence, negative internal energy, or superluminal velocities ($v^2 \ge 1$).

## Decision
We implement a multi-tiered inversion strategy based on Noble et al. (2006) and Mignone & McKinney (2007):

1. **Primary 1D Master Equation Solver**:
   Reduce the 8-dimensional inversion to a single nonlinear scalar root problem for the auxiliary variable $W = w \Gamma^2$ or $z = \Gamma v$:
   $$f(W) = W - \frac{\gamma_{eos}}{\gamma_{eos}-1} p(W) - \rho(W) = 0$$
   The implemented 1D path calls `solve_newton_bisection` with analytical derivative evaluation. A safeguarded Newton proposal is accepted only inside the interior of a sign-consistent bracket.
2. **Robust 2D Newton-Raphson Formulation**:
   For general equations of state where $\partial p / \partial \epsilon$ is arbitrary, we solve simultaneously for $(W, v^2)$ using a $2 \times 2$ exact Jacobian matrix:
   $$\mathbf{J} \begin{pmatrix} \Delta W \\ \Delta v^2 \end{pmatrix} = - \begin{pmatrix} f_1 \\ f_2 \end{pmatrix}$$
3. **Safety Fallbacks and Bracketed Bisection**:
   If a scalar Newton proposal is unsafe, the implemented 1D method bisects the bracket. Physical admissibility and alternative inversion paths are separate checks.
4. **Physical Atmosphere Reset**:
   If the primitive reconstruction fails due to severe numerical depletion near the event horizon, physical floor ceilings are applied ($\rho \leftarrow \max(\rho, \rho_{floor})$, $p \leftarrow \max(p, p_{floor})$, and velocity is projected subluminally along spatial momentum).

## Consequences
- **Advantages**:
  - Newton steps can converge quadratically near a simple root; the bracket safeguards trade local speed for progress when a proposal is unreliable. No measured universal convergence rate is established.
  - The 2D solver accommodates realistic tabulated microphysical equations of state (such as nuclear or Synge relativistic gas models).
  - Explicit physical floors support failure handling; they do not prove stability for arbitrary magnetically dominated flows.
- **Trade-offs**:
  - Inversion costs residual and derivative evaluations; an exact runtime share requires a source-bound benchmark.


## Scalar bracket invariant and residual scaling

Let a finite continuous residual satisfy opposite signs at the endpoints of the interval
$[a,b]$. An exactly zero endpoint is a valid root and is returned before sign comparison.
Otherwise, compare the signs directly: the product $f(a)f(b)$ is unnecessary and may
underflow to zero for two same-sign finite small values. After evaluating an interior
point $x$, replace the endpoint having the same sign as $f(x)$.

The Newton update $q=x-f(x)/f'(x)$ is unchanged by any positive constant rescaling
$g(x)=c f(x)$ as long as both callback outputs remain representable. A finite step
is accepted only in the interior $[a+(b-a)/8, b-(b-a)/8]$; otherwise use the
midpoint. Consequently the remaining interval contracts by at least a factor of
7/8 for an accepted Newton update, and at most 1/2 for bisection. The sign invariant
provides a root enclosure under the continuity assumption; neither a small residual
alone nor exhaustion of the iteration budget is a root certificate.

Termination uses half-width in coordinate units, with a machine-roundoff floor,
or an exactly zero evaluated residual. A nonfinite residual and a finite iteration
cutoff report errors. The method does not prove that a numerical callback preserves
signs through underflow, nor does it certify uniqueness or physical admissibility.

The native regression evaluates $x^2-2$ and the same residual scaled by $10^{-200}$
on [0,3], using the analytic $\sqrt{2}$ root as a control. The earlier implementation
returned 1.4166666666666667 on the scaled residual while its ordinary result was
1.4142135623730949. A second regression tests a strictly positive
$10^{-200}(x^2+1)$ whose endpoint product underflows; it must reject the false bracket.
These are arithmetic controls in the standard native suite, not measurements of
production GRMHD convergence or runtime.
