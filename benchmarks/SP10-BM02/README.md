# SP-10-BM02 — Parameter-frozen reduced heat solution

## Purpose

Test a nonzero primal residual and a nonzero parameter-sensitivity error. The reduced trajectory is frozen at a reference parameter, so it does not track parameter changes.

## Problem

For one orthonormal periodic Fourier mode \\(\\phi_k\\), solve
\\[
\\partial_t u-\\nu(\\mu)\\Delta u=0,\\qquad
\\nu(\\mu)=\\nu_0+c\\mu,\\quad \\mu\\in[\\mu_-,\\mu_+].
\\]
With initial state \\(u(0,\\mu)=a\\phi_k\\), set
\\[
\\lambda(\\mu)=k^2\\nu(\\mu),\\quad
u(t,\\mu)=a e^{-\\lambda(\\mu)t}\\phi_k.
\\]
The approximation is frozen at \\(\\mu_r\\):
\\[
v(t)=a e^{-\\lambda(\\mu_r)t}\\phi_k.
\\]

Its full-equation residual and differentiated residual are
\\[
r=\\partial_tv-\\nu(\\mu)\\Delta v
=(\\lambda(\\mu)-\\lambda(\\mu_r))v,
\\qquad
D_\\mu r=c k^2v.
\\]
The state error \\(e=u-v\\) has zero initial value and satisfies
\\[
\\partial_te+\\lambda(\\mu)e=-r.
\\]
Its sensitivity error \\(d=D_\\mu e\\) satisfies
\\[
\\partial_td+\\lambda(\\mu)d
=-D_\\mu r-\\lambda'(\\mu)e,\\qquad d(0)=0.
\\]
The second forcing term is essential. Here the two terms combine exactly:
\\[
D_\\mu r+\\lambda'e=c k^2u.
\\]

## Uniform a priori bounds

Let \\(\\lambda_{\\min}=k^2(\\nu_0+c\\mu_-)\\) and
\\(\\Delta_\\lambda=\\max_{\\mu\\in[\\mu_-,\\mu_+]}
|\\lambda(\\mu)-\\lambda(\\mu_r)|\\).
The mean-value theorem gives
\\[
\\sup_{\\mu,t\\le T}\\|e(t,\\mu)\\|
\\le |a|\\Delta_\\lambda
\\max_{0\\le t\\le T}t e^{-\\lambda_{\\min}t}.
\\]
For sensitivity,
\\[
\\sup_{\\mu,t\\le T}\\|d(t,\\mu)\\|
\\le |a|c k^2
\\max_{0\\le t\\le T}t e^{-\\lambda_{\\min}t}.
\\]
The scalar maximum occurs at \\(t_* = \\min(T,1/\\lambda_{\\min})\\).

These are conservative, analytically justified uniform bounds. The benchmark also evaluates exact errors and residual identities on a grid; grid evaluation is a diagnostic, not the proof of the bounds.

## Scope

This is a one-mode linear parabolic benchmark. It tests residual propagation and parameter differentiation, not nonlinear PDEs, aliasing, FEM, interval arithmetic, or Navier–Stokes.
