# SP-10-BM01 — Periodic heat equation and Fourier-tail sensitivity

## Purpose

Establish a reproducible baseline for separating state approximation error from parameter-sensitivity error. This benchmark has an exact solution and an analytically known truncation error. It is a verification case for the benchmark implementation, not evidence that the general certification framework is complete.

## Problem

On the normalized periodic domain, consider
[
\partial_t u-\nu(\mu)\Delta u=0,
\qquad \nu(\mu)=0.5+\mu,
\qquad \mu\in[0,1],\quad t\in[0,1].
]

Use orthonormal modes
[
\phi_k(x)=\sqrt{2}\sin(kx_1),\qquad k\in\{1,2,4\},
]
and initial amplitudes (a_1=1), (a_2=0.4), (a_4=0.2). The exact solution is
[
u(x,t,\mu)=\sum_{k\in\{1,2,4\}}a_k
e^{-\nu(\mu)k^2t}\phi_k(x).
]

The reduced approximation retains (k=1,2) and discards (k=4).

## Exact state error

[
e=u-u_N=0.2e^{-16(0.5+\mu)t}\phi_4,
\qquad
\|e(t,\mu)\|_{L^2}=0.2e^{-16(0.5+\mu)t}.
]

Therefore
[
\sup_{\mu\in[0,1],\,t\in[0,1]}\|e(t,\mu)\|_{L^2}=0.2.
]
The bound is sharp at (t=0).

## Exact parameter-sensitivity error

[
D_\mu e=-3.2t e^{-16(0.5+\mu)t}\phi_4,
\qquad
\|D_\mu e\|_{L^2}=3.2t e^{-16(0.5+\mu)t}.
]

For fixed (mu), the maximum over time occurs at
(t=[16(0.5+\mu)]^{-1}). The global maximum on the parameter-time domain is
[
\sup_{\mu,t}\|D_\mu e\|_{L^2}=\frac{0.4}{e}
\approx 0.1471518,
]
attained at (mu=0), (t=1/8).

## Required implementation checks

1. Evaluate exact state and sensitivity errors on a documented parameter-time grid.
2. Include the exact maximizer (t=1/8,\mu=0) in the sensitivity check.
3. Compare analytic sensitivity with finite differences of the exact and reduced solutions.
4. Assert the computed maxima do not exceed the analytic bounds beyond a stated floating-point tolerance.
5. Record grid resolution, finite-difference step, tolerances, software versions, and results.

## Interpretation and limitations

- The retained Fourier modes solve their projected diagonal equations exactly.
- The full-state error is entirely the discarded initial Fourier tail.
- This benchmark does not test nonlinear convolution, nonlinear residual estimation, aliasing, interval arithmetic, floating-point enclosure, FEM, or Navier–Stokes regularity.
- Passing this benchmark validates only this analytic representation-tail and sensitivity case.
