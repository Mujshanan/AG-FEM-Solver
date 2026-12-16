# SP-10-BM07 — coupled logarithmic-norm certificate

BM07 generalizes BM06 from diagonal modal semigroups to coupled linear
operators. It does not require the operator to be diagonalizable or normal.

## Assumptions

For every parameter value in the certified parameter set, suppose the state
and sensitivity defects satisfy
[
\dot e=A(\mu)e+f,\qquad
\dot d=A(\mu)d+G(\mu)e+q,
]
with uniform bounds
[
\mu_2(A(\mu))\le\omega,\quad
\|f(t,\mu)\|\le R,\quad
\|G(t,\mu)\|\le C,\quad
\|q(t,\mu)\|\le Q.
]
Here \(\mu_2(A)=\lambda_{\max}((A+A^*)/2)\) is the Euclidean logarithmic
norm (for real matrices, replace \(A^*\) by \(A^T\)). The constants must
hold uniformly over the full parameter/time domain. In particular, a finite
set of sampled matrices is not by itself a proof of the logarithmic-norm
bound.

## Derived estimates

The logarithmic-norm semigroup estimate gives
\[
\|e(t)\|\le e^{\omega t}E_0+
R\int_0^t e^{\omega(t-s)}\,ds.
\]
Writing
\[
\phi_1(\omega,T)=\int_0^T e^{\omega s}\,ds,
\qquad
\phi_2(\omega,T)=\int_0^T s e^{\omega s}\,ds,
\]
we obtain
\[
E_T\le e^{\omega T}E_0+R\phi_1(\omega,T),
\]
and, by inserting this time-dependent state bound into the sensitivity
variation-of-constants formula,
\[
D_T\le e^{\omega T}D_0+Q\phi_1(\omega,T)
+C\left(T e^{\omega T}E_0+R\phi_2(\omega,T)\right).
\]
The formulas remain valid for positive, zero, or negative \(\omega\).
The implementation evaluates the integral functions with stable series near
\(\omega T=0\).

## Interface

- Implementation: `benchmarks/SP10_BM07/sp10_bm07.py`
- Tests: `tests/test_sp10_bm07.py`
- Public functions: `derive_coupled_bounds` and `certify_coupled_linear`.
- The certificate returns BM04's `Certificate` / `Verdict` shape.
- As in BM04/BM06, no certified lower bound is supplied, so a failed upper
  tolerance check yields `ABSTAIN`, not `FAIL`.

The logarithmic-norm upper bound, residual bounds, and coupling bound are
inputs to the certificate. BM07 does not compute or certify those assumptions
from an arbitrary matrix family. Floating-point evaluation is not interval
arithmetic, and no Lean verification is claimed.

## Scope

BM07 is an abstract finite-dimensional linear evolution estimate. Applying it
to a parametric FEM family requires proving uniform bounds for the assembled
operators, parameter derivatives, residuals, and relevant norms. Nonlinear
PDEs require a separate linearization/stability argument before this
certificate can be applied.
