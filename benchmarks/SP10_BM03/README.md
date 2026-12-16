# SP-10-BM03 — Multi-mode heat sensitivity benchmark

This benchmark combines three orthonormal periodic Fourier modes, a nonzero
initial representation defect, a nonzero primal residual, and a nonzero
differentiated residual.

## Model

For modes (k\in\{1,2,4\}), amplitudes (a=(1,0.4,0.2)), and
\(\lambda_k(\mu)=k^2(\nu_0+c\mu)\), the exact coefficient is
\[
u_k(t,\mu)=a_k e^{-\lambda_k(\mu)t}.
\]
The reduced coefficients are frozen at \(\mu_r=0.5\), with
\(b=(0.85,0.5,0)\):
\[
v_k(t)=b_k e^{-\lambda_k(\mu_r)t}.
\]
Thus the retained modes have a deliberate initial coefficient mismatch and
the third mode is omitted.

The coefficient residual and its parameter derivative are
\[
r_k=(\lambda_k(\mu)-\lambda_k(\mu_r))v_k,\qquad
D_\mu r_k=ck^2v_k.
\]
The sensitivity defect forcing includes the state-error coupling:
\[
D_\mu r_k+\lambda_k'(\mu)(u_k-v_k)
=ck^2u_k.
\]
This identity is tested independently of the aggregate sensitivity norm.

## Uniform bounds

Let \(\lambda_{k,\min}=k^2(\nu_0+c\mu_{\min})\),
\(\Delta_k=\max_{\mu\in[\mu_{\min},\mu_{\max}]}
|\lambda_k(\mu)-\lambda_k(\mu_r)|\), and
\[
K_k=\max_{0\le t\le T}te^{-\lambda_{k,\min}t}
=t_ke^{-\lambda_{k,\min}t_k},\quad
t_k=\min(T,1/\lambda_{k,\min}).
\]
For retained modes,
\[
|u_k-v_k|\le |a_k-b_k|+|b_k|\Delta_kK_k;
\]
for the omitted mode, \(|u_k-v_k|\le |a_k|\). Orthogonality gives the
L2 state bound by the square root of the sum of squared modal bounds.
Since the reduced trajectory is parameter-frozen,
\[
|D_\mu(u_k-v_k)|\le |a_k|ck^2K_k,
\]
and the L2 sensitivity bound follows by the same orthogonality argument.

The implementation reports analytic semigroup bounds and a grid diagnostic.
The grid is a diagnostic, not the proof of the bounds.

## Scope and limitations

This is a diagonal linear heat benchmark, not a nonlinear Navier–Stokes or
general FEM certificate. It uses exact real arithmetic identities evaluated
in floating-point Python; it does not provide interval-arithmetic enclosure
of rounding error. The mode-wise bounds are conservative and intentionally
separate initial representation error from residual-driven error.
