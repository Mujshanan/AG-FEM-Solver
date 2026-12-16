# SP-10-BM06 — modewise semigroup-convolution certificate

BM06 sharpens BM05 by preserving the diagonal heat semigroup mode by mode.
It computes continuous-time modal suprema and returns the same
`Certificate` / `Verdict` record shape used by BM04.

## State error: exact modal Duhamel solution

For each mode,
\[
\dot e_k+\lambda_k(\mu)e_k=-r_k,\qquad
e_k(0)=a_k-b_k,
\]
where \(\lambda_k(\mu)=k^2(\nu_0+c\mu)\) and
\(r_k=(\lambda_k(\mu)-\lambda_k(\mu_r))b_k
e^{-\lambda_k(\mu_r)t}\).
The Duhamel formula simplifies exactly to
\[
e_k(t,\mu)=a_k e^{-\lambda_k(\mu)t}
-b_k e^{-\lambda_k(\mu_r)t}.
\]
For fixed \(t>0\), this expression is monotone in \(\lambda_k(\mu)\)
because \(a_k\ge0\). Therefore the maximum of its absolute value over
the parameter interval occurs at one of the two parameter endpoints.
For either endpoint, all time extrema occur at \(t=0\), \(t=T\), or
the interior stationary point
\[
t_*=
\frac{\log(a_k\lambda_k(\mu)/
(b_k\lambda_k(\mu_r)))}
{\lambda_k(\mu)-\lambda_k(\mu_r)},
\]
when the denominator is nonzero and \(0<t_*<T\).
BM06 evaluates these candidates and combines the modal suprema by
orthogonality:
\[
E_T\le\left(\sum_k
\sup_{\mu,t\in[0,T]}|e_k(t,\mu)|^2\right)^{1/2}.
\]
This is a continuous-time bound, not a grid maximum.

## Sensitivity error: semigroup convolution

The reduced trajectory is parameter-frozen. The differentiated defect
equation has forcing identity
\[
D_\mu r_k+\lambda'_k e_k
= c k^2 u_k
= c k^2 a_k e^{-\lambda_k(\mu)t}.
\]
Consequently the semigroup convolution is
\[
d_k(t,\mu)=
-\int_0^t e^{-\lambda_k(\mu)(t-s)}
c k^2a_k e^{-\lambda_k(\mu)s}\,ds
=-c k^2a_k t e^{-\lambda_k(\mu)t}.
\]
Its uniform modal maximum is attained at
\[
t_k^*=\min(T,1/\lambda_k(\mu_{\min})),
\]
so
\[
D_T\le\left(\sum_k
[|a_k|c k^2t_k^*e^{-\lambda_k(\mu_{\min})t_k^*}]^2
\right)^{1/2}.
\]

## Interface and limitations

- Implementation: `benchmarks/SP10_BM06/sp10_bm06.py`
- Tests: `tests/test_sp10_bm06.py`
- The output uses BM04's `Certificate` and `Verdict` data contract.
- It does not call BM04's scalar-Grönwall `certify` function: that function
  assumes time-uniform scalar residual constants and cannot express these
  sharper modewise convolution bounds without losing the semigroup decay.
- The benchmark amplitudes are nonnegative as defined in BM03; the monotonicity
  argument for the parameter-endpoint reduction uses this assumption.
- Orthogonality permits combining per-mode suprema, but those suprema may occur
  at different parameter/time points; this is conservative.
- Floating-point evaluation is not interval arithmetic. The analytic formulas
  establish the mathematical bounds, while Python tests check implementation
  against grid diagnostics. No Lean verification or general nonlinear-PDE
  result is claimed.
