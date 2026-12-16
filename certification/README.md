# Certification modules

## SP-10-BM01 modal heat certificate

`sp10_heat_tail_certificate.py` independently constructs an a priori
certificate for the omitted (k=4) orthonormal Fourier mode.

For (e(t,mu)=a\exp[-\nu(\mu)k^2t]\phi_k), with
(\nu(\mu)=\nu_0+c\mu>0), the retained-mode full-PDE residual is zero.
The initial representation defect is (|a|), and heat-semigroup contraction
gives the sharp state bound (|a|).

Differentiation gives
[
\|D_\mu e(t,\mu)\|=|a|c k^2t\exp[-\nu(\mu)k^2t].
]
The maximum over the parameter interval occurs at its minimum diffusivity.
The time maximizer is (1/(\nu_{\min}k^2)), clipped to the requested
time horizon. For SP-10-BM01 this yields (0.2) for the state error and
(0.4/e) for the sensitivity error.

### What this certifies

- The linear periodic heat benchmark with orthonormal Fourier modes.
- The exact omitted-mode initial defect and its semigroup propagation.
- The parameter derivative of that omitted mode, uniformly over the
  specified affine-diffusivity interval and finite time horizon.

### What this does not certify

- A nonlinear PDE residual estimator.
- Aliasing, quadrature, floating-point enclosures, or interval arithmetic.
- General Fourier truncations with multiple omitted modes.
- FEM, Navier–Stokes, or a general SP-10 theorem.

The zero primal residual is specific to this diagonal heat equation and the
exact retained modal evolution. The nonzero state error comes from the
initial omitted Fourier tail. This distinction is intentional: a zero
residual without an initial-defect term would not certify the full-state
error.


## Equation-independent residual-to-sensitivity interface

`sp10_residual_sensitivity.py` accepts supplied uniform constants for
initial state/sensitivity errors, primal/differentiated residuals, state and
linearized growth, and state-to-sensitivity coupling. It assumes
\[
\frac{d}{dt}\|e\|\le a\|e\|+R,\qquad
\frac{d}{dt}\|d\|\le b\|d\|+Q+C\|e\|.
\]
Gronwall gives
\[
E_T=e^{aT}E_0+R\int_0^T e^{as}\,ds,
\quad
D_T=e^{bT}D_0+(Q+CE_T)\int_0^T e^{bs}\,ds.
\]
The sensitivity estimate uses the uniform state bound inside its forcing.

Verdicts: PASS when the upper bound is within tolerance; FAIL only when an
independently certified lower bound exceeds tolerance; otherwise ABSTAIN.
The interface does not derive or validate the supplied constants. A PDE
application must prove the differential inequalities and justify all
uniformity, residual norms, operator domains, differentiability, and initial
data. It uses floating-point evaluation, not interval enclosures or Lean
verification, and is not itself a general PDE theorem.
