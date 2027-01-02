# Source-function exponent range in thermal absorption

The existing Rayleigh-Jeans approximation uses Bν = 2 mₑ θₑ ν² after cancellation of c²; α = jν / max(Bν, Bfloor). Forming ν² first can overflow before multiplying by the small mass coefficient, and Bν may exceed the numerical format even when α is finite.

For finite nonzero ν, decompose each factor using the Fortran model radix: x = fraction(x) · radix(x)^exponent(x). Form the bounded product of fractions, normalize once, and add exponents. Compare the normalized source-function pair to the floor before evaluating the ratio. Normalize the emissivity separately and restore the exponent only for α. The number of operations and storage are constant. Zero frequency and emissivity retain the floor and zero conventions; nonfinite inputs keep the previous path.

The native geodesics suite exercises the actual absorption routine against independently ordered analytic arithmetic, including a denominator outside binary64 range with a finite positive quotient. It also checks ordinary normalization and both existing floors. These extreme inputs test numerical representation, not the physical validity of the Rayleigh-Jeans approximation at extreme temperatures or frequencies. No change to the emission fit or the units is implied.
