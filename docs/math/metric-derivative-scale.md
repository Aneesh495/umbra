# Scale-aware metric derivatives

The fourth-order central stencil for a metric component f is
(8(f(x+h)-f(x-h)) - (f(x+2h)-f(x-2h)))/(12h).
This parenthesization first cancels equal values. It therefore gives exactly
zero for a coordinate-invariant component, without accumulating an artificial
derivative from a sum of large identical values. In axisymmetric coordinates,
the resulting zero azimuthal derivative prevents a numerical force on the
canonical azimuthal momentum from this cancellation mechanism.

A fixed 1e-5 coordinate perturbation can round to the original coordinate
once its magnitude is large. The implementation retains that floor and
chooses h = max(1e-5, sqrt(epsilon)*abs(x)) independently per spatial
coordinate, making large-coordinate evaluations distinct. This is a
representability floor rather than an optimal error estimator; the existing
metric domain/error checks still govern stencil samples. It does not promise
uniform relative accuracy of every weak-field component, fourth-order
convergence near singular boundaries or across coordinate charts, or an
exact symplectic trajectory.

The independent Fortran oracle uses Schwarzschild g_theta_theta = r^2,
so its radial derivative is 2r, at r=10, 1e6, 1e12, and 1e16. Its azimuthal
derivative is exactly zero by axisymmetry. A radial null ray with E=1 and
p_r=-1/(1-2M/r) independently checks H=0, dr/dlambda=-1, and
dp_r/dlambda=-2M/(r^2(1-2M/r)^2) at r=10. Existing near-horizon and local
step-control regressions are retained.
