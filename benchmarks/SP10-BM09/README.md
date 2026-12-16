# SP-10-BM09 — mass-weighted P1 finite-element certificate

BM09 applies the BM07 coupled logarithmic-norm estimate to an actually
assembled, parameter-dependent finite-element system.

## Semidiscrete problem

Consider the one-dimensional advection-diffusion equation on a bounded
interval with homogeneous Dirichlet conditions. A uniform three-element
linear P1 mesh has two interior degrees of freedom. Its semidiscrete system is
\[
M\dot u+(\nu(\mu)K+\beta C)u=0,
\qquad \nu(\mu)=\nu_0+\nu_1\mu.
\]
The matrices are assembled from the standard P1 element integrals:
\[
M=\frac h6\begin{pmatrix}4&1\\1&4\end{pmatrix},
\quad
K=\frac1h\begin{pmatrix}2&-1\\-1&2\end{pmatrix},
\quad
C=\frac12\begin{pmatrix}0&1\\-1&0\end{pmatrix},
\quad h=\frac L3.
\]
Here M is symmetric positive definite, K is symmetric positive definite,
and C is skew-symmetric. The reduced trajectory uses a frozen reference
parameter \(\mu_r\).

## Mass-weighted logarithmic norm

Set \(A(\mu)=-M^{-1}(\nu(\mu)K+\beta C)\) and use
\(\|z\|_M^2=z^TMz\). Its logarithmic norm is
\[
\mu_M(A)=\lambda_{\max}\left(
\frac{MA+A^TM}{2},M\right),
\]
where the right-hand side is the largest generalized eigenvalue. Since
\(C^T=-C\),
\[
\frac{MA+A^TM}{2}=-\nu(\mu)K.
\]
Therefore the uniform bound is explicitly
\[
\omega=-\nu(\mu_{min})\lambda_{min}(K,M),
\]
assuming \(\nu_1\ge0\). The parameter derivative satisfies
\[
A_\mu=-\nu_1M^{-1}K,
\qquad
\|A_\mu\|_M=\nu_1\lambda_{max}(K,M).
\]
These are exact generalized-eigenvalue identities for this assembled
two-degree-of-freedom system, not sampled estimates.

## Residual and sensitivity bounds

For \(e=u-v\), with \(v\) evolving at \(\mu_r\),
\[
\dot e=A(\mu)e+(A(\mu)-A(\mu_r))v.
\]
For \(d=\partial_\mu u\),
\[
\dot d=A(\mu)d+A_\mu e+A_\mu v.
\]
Let \(V_* = \|u_0\|_M\exp(\max(0,\omega_rT))\), where
\(\omega_r=-\nu(\mu_r)\lambda_{min}(K,M)\). Then valid uniform BM07
inputs are
\[
R=\nu_1\lambda_{max}(K,M)
\max_{\mu}|\mu-\mu_r|V_*,
\quad Q=\nu_1\lambda_{max}(K,M)V_*,
\quad C=\nu_1\lambda_{max}(K,M),
\quad E_0=D_0=0.
\]
The implementation passes these derived constants to BM07.

## Independent diagnostic and validation

The test suite compares the certificate with RK4 integration of the coupled
semidiscrete state/sensitivity equations over a parameter-time grid. The
numerical grid is a diagnostic only and is not used to establish the
certificate. The assembled matrices and generalized eigenvalues are
computed using closed-form 2x2 formulas, avoiding an extra numerical
linear-algebra dependency.

- Implementation: `benchmarks/SP10_BM09/sp10_bm09.py`
- Tests: `tests/test_sp10_bm09.py`

## Scope and limitations

- This is a genuine assembled P1 FEM semidiscretization, but only on a
  uniform one-dimensional three-element mesh with two interior degrees of
  freedom.
- The advection form is centered and skew-symmetric under homogeneous
  Dirichlet conditions. The mass-weighted logarithmic norm identity relies
  on that structure.
- The generalized eigenvalues are computed in floating-point arithmetic;
  no interval enclosure is yet supplied.
- The RK4 grid is not a proof.
- The result is not a general mesh-independent FEM theorem, a nonlinear PDE
  certificate, or a Lean-verified theorem.
