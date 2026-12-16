# SP-10-BM05 — BM03-to-BM04 residual/sensitivity integration

BM05 feeds independently derived uniform modal residual bounds from the
three-mode heat benchmark BM03 into the equation-independent certificate BM04.
It does not pass exact state or sensitivity errors into the certificate.

## Model and independent bounds

BM03 uses orthonormal modes (k\in\{1,2,4\}), exact initial amplitudes
(a=(1,0.4,0.2)), reduced amplitudes (b=(0.85,0.5,0)), and
\[
\lambda_k(\mu)=k^2(\nu_0+c\mu),\qquad
v_k(t)=b_k e^{-\lambda_k(\mu_r)t}.
\]
For \(\mu\in[\mu_{\min},\mu_{\max}]\), define
\[
\Delta_k=\max\{|\lambda_k(\mu_{\min})-\lambda_k(\mu_r)|,
|\lambda_k(\mu_{\max})-\lambda_k(\mu_r)|\}.
\]
Since \(|v_k(t)|\le|b_k|\), the coefficientwise bounds imply
\[
E_0=\Big(\sum_k|a_k-b_k|^2\Big)^{1/2},\quad
R=\Big(\sum_k|b_k|^2\Delta_k^2\Big)^{1/2},\quad
Q=\Big(\sum_k|b_k|^2c^2k^4\Big)^{1/2}.
\]
The parameter derivative of the diagonal generator has operator norm
\[
C=c\max_k k^2.
\]

## Why the BM04 inequalities apply

The state defect obeys the diagonal error equation
\[
\dot e_k+\lambda_k(\mu)e_k=-r_k.
\]
Because every \(\lambda_k(\mu)>0\), the diagonal heat semigroup is
contractive in the orthonormal modal \(\ell^2\) norm. Therefore, almost
everywhere,
\[
\frac{d}{dt}\|e\|\le\|r\|\le R,
\qquad E_T\le E_0+RT.
\]
The reduced trajectory is parameter-frozen, so its sensitivity is zero.
The sensitivity defect satisfies
\[
\dot d_k+\lambda_k(\mu)d_k
=-D_\mu r_k-\lambda'_k(\mu)e_k.
\]
Thus
\[
\frac{d}{dt}\|d\|\le Q+C\|e\|,
\qquad D_T\le D_0+T(Q+CE_T),
\]
with \(D_0=0\). These are BM04 inputs with both growth constants set to
zero. They are conservative because they use time-uniform forcing bounds
and discard additional heat-semigroup decay.

## Integration and tests

- Implementation: `benchmarks/SP10_BM05/sp10_bm05.py`
- Tests: `tests/test_sp10_bm05.py`
- Calls BM03 grid diagnostics and BM04 `certify`.
- Tests independently reconstruct \(E_0,R,Q,C\), check the certificate
  dominates exact grid diagnostics, and cover zero parameter slope and
  invalid inputs.

The exact grid values are diagnostics, not proof inputs or continuum
suprema. The analytic argument above establishes the continuous-time
inequalities in exact arithmetic. Python evaluates the constants in
floating point; this benchmark does not enclose rounding error and is not
Lean-verified. It remains a diagonal linear heat example, not a general
nonlinear PDE or finite-element certificate.
