# SP-10-BM11 — interval-certified scalar FEM bounds

BM11 adds an outward-rounded interval layer to the BM07 coupled
state/sensitivity estimate used by BM10.

## Certified interface

The caller supplies enclosing intervals for the generalized spectral extrema
`lambda_min`, `lambda_max`, and the initial mass norm. BM11 propagates these
through the parameter-dependent diffusion bound, reference-trajectory bound,
residual constants, semigroup factors, and coupled state/sensitivity estimates.

For `omega <= 0`:
```
E(T) <= exp(omega*T) E0 + R phi1(omega,T)
D(T) <= exp(omega*T) D0 + Q phi1(omega,T)
        + C (E0*T*exp(omega*T) + R phi2(omega,T))
```
with `phi1 = integral_0^T exp(omega*s) ds` and
`phi2 = integral_0^T s exp(omega*s) ds`. BM11 uses the zero-initial-defect
specialization inherited from BM10.

## Arithmetic and verdict

Scalar arithmetic uses Python Decimal contexts with directed FLOOR/CEILING
rounding for interval operations. Decimal.exp is widened by adjacent
representable values. A PASS is emitted only when both interval upper bounds
are below their respective tolerances; otherwise the result is ABSTAIN.

## Important trust boundary

BM11 does **not** yet prove that the supplied spectral and mass-norm intervals
contain the exact mathematical quantities. In particular, BM10's floating
closed-form trigonometric evaluation is not an interval proof. A future
milestone must construct those input enclosures from validated bounds for
pi/cosine and an interval evaluation of the quadratic mass form. The current
claim is therefore: *conditional interval certification from valid input
enclosures*, not end-to-end certified FEM constants.

The interval layer is not Lean-verified. Decimal arithmetic and its rounding
semantics remain part of the trusted computing base.
