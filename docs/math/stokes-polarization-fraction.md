# Scale-independent linear Stokes polarization fraction

For finite positive intensity I, the linear fraction is
m = sqrt(Q² + U²) / I. It is dimensionless and unchanged by a common
positive rescaling of I, Q, and U.

The direct formula squares dimensional values before division. At large
scales Q² or U² can overflow even when m is moderate; at small scales both
can underflow, or a hard intensity floor can bias the result. Instead
evaluate hypot(Q/I, U/I). When either component magnitude is already at
least I, the displayed fraction is clipped to one before division, as
in the existing physical-range policy. The zero/nonpositive intensity
case returns zero by convention; this is a diagnostic, not an input
validator or a physical repair of an invalid Stokes vector.

The native 3-4-5 oracle uses I:Q:U = 10:3:-4, exact fraction 1/2,
at intensity scales 1e-300, 1e-200, 1, 1e200, and 1e300. Additional
controls check a representable subnormal fraction, out-of-cone clipping,
and zero intensity. This corrects the diagnostic independently of the
radiative transfer step and does not change the transport coefficients.
