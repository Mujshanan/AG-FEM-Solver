# SP-10-BM12 — validated FEM input enclosures

BM12 constructs the key FEM enclosures rather than accepting spectral and
mass-norm intervals from an external caller.

## Exact-rational construction

- Pi is enclosed using Machin's identity
  `pi = 16 atan(1/5) - 4 atan(1/239)`. Each arctangent is bounded by its
  alternating series and first omitted term.
- Cosine is enclosed using a degree-24 Taylor polynomial and an explicit
  absolute remainder bound from the next term. The argument range is bounded
  by `0 <= theta <= pi < 22/7`.
- Monotonicity of cosine on `[0,pi]` gives endpoint enclosures for the first
  and last discrete sine angles.
- The generalized eigenvalue formulas are evaluated with exact rational
  interval operations.
- The consistent-mass quadratic form is evaluated exactly for decimal-string
  initial data; its square root is rounded upward using integer arithmetic.

The resulting rational upper constants feed the contraction-based BM10
specialization:
`E <= R*T` and `D <= Q*T + C*R*T^2/2`.

## Trust boundary

BM12 uses exact fractions for its arithmetic and explicit series remainder
bounds. The Python implementation and its logic remain trusted; it is not
Lean-verified. The proof that the assembled P1 matrices have the stated
spectrum and that centered advection is skew in the mass inner product remains
a mathematical model assumption in this benchmark. No claim is made for
nonuniform, higher-order, or multidimensional FEM.
