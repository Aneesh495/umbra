# Stable polarized source near complete Faraday rotations

The constant-coefficient transfer integrates the complex polarized source as
`(exp(z)-1)/r`, where `r=-alpha+i*rho`, `z=r*h=x+i*y`. The small-complex-argument series preserves the limit `h` at zero. For nonzero complete rotations, direct subtraction of complex exponentials can instead lose the real numerator even when `y` is large. Use the decomposition

* real numerator = `expm1(x) - 2 exp(x) sin(y/2)^2`;
* imaginary numerator = `exp(x) sin(y)`.

Evaluate the small-real-argument exponential difference by its bounded polynomial, independently of the imaginary phase. For pure rotation with unit Q emission and no absorption, the integrated Q and U equal `sin(y)/rho` and `2 sin(y/2)^2/rho`. The native controls use both rotation signs, two near-turn offsets and weak absorption, without weakening existing transfer composition or optical-depth checks. This corrects the existing constant-coefficient scalar-absorption/Faraday model; it is not a claim of arbitrarily accurate phase reduction or full polarized transfer physics.
