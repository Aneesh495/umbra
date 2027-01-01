# Schwarzschild coordinate-domain error propagation

The static standard Schwarzschild chart is exterior to r_h=2M. Its
lapse squared is f=(r-r_h)/r. At or inside the numerical horizon guard
(r <= r_h + 10^-6), constructing a clamped positive lapse is not an
alternative physical chart. A checked evaluation must terminate with
the horizon-domain error rather than clearing it later; callers that
omit status fail closed. The stable ratio avoids subtracting nearly
equal unit-scale values outside the guard.

The isotropic radius rho>0 has a degenerate throat at rho=M/2; the
regions 0<rho<M/2 and rho>M/2 are two exterior sheets of the static
chart, not the standard chart's interior. Reject either side of the
throat's 10^-6 guard and nonpositive/nonfinite coordinates, preserving
the valid lower and upper sheets. At M=1, rho=1/4 and rho=1 have the
same areal radius 9/4 and lapse magnitude 1/3. The metric packet is
only valid on a successful return. Polar regularization and general
chart coverage are unchanged; this is not horizon-penetrating evolution.

Native assertions check the three standard forbidden points, subsequent
valid inverse metric, original error propagation and cleared derivative
packet when a stencil crosses the chart boundary, and atomic failure of
a radial null RK4 trial. Isotropic throat guards, reciprocal sheet
controls, invalid radius and nonfinite input are separately checked.
The exact acceptance assertion count increases by eighteen, not by
weakening the existing result-count check.
