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
Invisible spherical-orbit samples are excluded (the analytic routine
encodes them with zero beta). Near-zero spin uses the circular limit.
The existing analytic sampling clamps extreme spin to 0.9999; the
benchmark rejects spins beyond that range instead of certifying the
clamped model.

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
