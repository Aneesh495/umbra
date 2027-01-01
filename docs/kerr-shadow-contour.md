# Measuring the Kerr shadow contour

A ray is classified only after the integration reports capture or escape.
An exhausted step budget is not an escaping ray. The benchmark returns a
failed, unavailable measurement for unresolved rays, invalid inputs or
a mask with no closed interior contour.

The camera's screen coordinates are defined by conserved quantities
(L_z/E=-\alpha\sin\theta_o) and (p_\theta/E=\beta) at launch,
rather than a finite-distance observer's physical angles. For comparison
the critical curve uses these same impact coordinates, with
(\alpha=-\xi/\sin\theta_o) and
(\beta^2=\eta+a^2\cos^2\theta_o-\xi^2\cot^2\theta_o).
See [Perlick and Tsupko, Calculating black hole shadows (2022)](https://arxiv.org/abs/2105.07101).
The comparison concerns the conserved-impact-plane shadow at the given
inclination, not telescope angular size or an arbitrary local tetrad.
The analytic routine first brackets the visible radial subinterval for
which beta squared is nonnegative. An interior xi=0 orbit provides a
positive witness; the two endpoints are bracketed by bisection. Cosine
spacing concentrates radius samples near turning points where beta varies
as a square root. Invisible orbits are not represented as zero-height
points, and both genuine beta=0 endpoints are included. Near-zero spin
uses the circular limit. The supported spin magnitude is at most 0.9999;
nonzero-spin polar coordinate singularities and invalid samples return an
explicit unavailable status, not a spurious curve.

For each horizontal and vertical neighboring pixel-center pair whose
capture states differ, take the midpoint of the segment as a discrete
boundary witness. Compute the maximum of both directed nearest-point
distances between witnesses and the sampled analytic curve. The reverse
direction catches missing pieces of the expected contour. A nonempty
mask touching the raster boundary is rejected instead of reporting a
partial silhouette as complete. This is a sampled Hausdorff discrepancy
in mass units, not a certified continuum error; the pixel pitch and
finite curve sampling limit interpretation. Runtime is O(E A), with E
crossing witnesses and A analytic samples. Resolution and ray step
controls must be reported with the result. The test uses analytic
Schwarzschild mask sampling and a mismatched spinning reference as
independent positive and negative controls. No constant tolerance is
returned as though it were a measurement.

The native tests check all interior samples of an inclined spin-0.7
curve, two zero-height endpoints, mirrored lower arc and spin sign
reversal. The numerical benchmark still measures a discrete discrepancy
and should not be described as a certified continuum error.

A native 16x16 rotating ray benchmark (spin 0.5, inclination 60 degrees)
checks the actual discrepancy against one pixel pitch (1 M), not the
previous hardcoded tenth-mass result.

The native benchmark exposes an optional work profile: captured and escaped
rays, first unresolved or failed ray, total accepted guarded steps and per-ray
step limit. A completed contour has exactly resolution squared classified
rays; on an early error the counts describe only work actually attempted.
The native resolution sweep compares 16, 32 and 48 pixel grids at fixed
spin 0.5 and inclination 60 degrees, plus a sign-reversed 32 pixel control.
The default-step experiment falsified the fine-grid convergence hypothesis:
16/32/48 discrepancies were approximately 0.551/0.340/0.718 M, with zero
unresolved rays in all three grids. The 48-pixel case fails its unchanged
0.333 M criterion; it is a negative control, not a certified measurement.
A separate 48-pixel run halves the requested affine step to 0.05 and doubles
the step count to preserve a 600 M requested budget; it reports actual
classification and discrepancy against the same criterion. No monotonicity
or arbitrary continuum accuracy is assumed.
