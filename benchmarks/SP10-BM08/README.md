# SP-10-BM08 — deriving logarithmic-norm certificate inputs

BM08 instantiates BM07 on a two-dimensional, parameter-dependent,
non-normal linear system:
\[
\dot x=A(\mu)x,\qquad
A(\mu)=
\begin{pmatrix}
-2 & \gamma_0+\gamma_1\mu\\
0 & -1
\end{pmatrix}.
\]
The reduced trajectory is frozen at \(\mu_r\):
\[
\dot v=A(\mu_r)v,\qquad v(0)=x(0).
\]
The state error \(e=x-v\) and sensitivity defect \(d=\partial_\mu x\)
therefore satisfy
\[
\dot e=A(\mu)e+(A(\mu)-A(\mu_r))v,
\]
\[
\dot d=A(\mu)d+A_\mu e+A_\mu v.
\]

## Derived constants

For the Euclidean norm,
\[
\mu_2(A(\mu))=
\lambda_{\max}\left(\frac{A+A^T}{2}\right)
=-\frac32+\frac12\sqrt{1+\gamma(\mu)^2}.
\]
Since \(\gamma\) is affine in \(\mu\), the maximum of
\(|\gamma(\mu)|\) on the interval is attained at an endpoint. Thus BM08
uses
\[
\omega=-\frac32+\frac12
\sqrt{1+\max(|\gamma(\mu_{min})|,
|\gamma(\mu_{max})|)^2}.
\]
Also,
\[
\|A_\mu\|_2=\gamma_1.
\]
The reference trajectory obeys
\[
\|v(t)\|\le V_*:=
\|x(0)\|\exp(\max(0,\mu_2(A(\mu_r))T)).
\]
Consequently valid uniform inputs to BM07 are
\[
R=\gamma_1\max_{\mu\in[\mu_{min},\mu_{max}]}
|\mu-\mu_r|\,V_*,
\quad Q=\gamma_1V_*,
\quad C=\gamma_1,
\quad E_0=D_0=0.
\]
These constants are analytic consequences of the stated matrix family and
initial data, rather than values inferred from sampled trajectories.

## Independent diagnostic

The benchmark compares the analytic certificate with an RK4 integration of
the coupled exact-state/sensitivity ODE over a parameter-time grid. The grid
is a diagnostic only; it is not used to construct the certificate.

Implementation: `benchmarks/SP10_BM08/sp10_bm08.py`.
Tests: `tests/test_sp10_bm08.py`.

## Scope and limitations

- This is a finite-dimensional, non-normal matrix benchmark.
- The operator is not claimed to be an assembled finite-element stiffness
  matrix. A genuine FEM extension must derive its mass-matrix-weighted
  logarithmic norm and parameter-derivative bounds.
- The certificate uses floating-point evaluation, not interval arithmetic.
- The RK4 grid is not a proof of the uniform bound.
- No Lean verification is claimed.
