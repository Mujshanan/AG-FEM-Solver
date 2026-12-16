# SP-10-BM10 — arbitrary-size uniform P1 FEM certificate

BM10 generalizes BM09 from a fixed two-interior-DOF mesh to a uniform
one-dimensional P1 mesh with any positive number \(N\) of interior degrees
of freedom.

## Semidiscrete operator

For \(h=L/(N+1)\), the consistent mass and diffusion stiffness matrices are
tridiagonal Toeplitz:
\[
M=\frac h6\operatorname{tridiag}(1,4,1),
\qquad
K=\frac1h\operatorname{tridiag}(-1,2,-1).
\]
The centered advection matrix is skew-symmetric:
\[
C=\frac12\operatorname{tridiag}(-1,0,1)
\]
(with the corresponding upper/lower off-diagonal signs). The semidiscrete
system is
\[
M\dot u+(\nu_0+\nu_1\mu)Ku+\beta Cu=0.
\]

## Closed-form generalized spectrum

The discrete sine vectors diagonalize both \(M\) and \(K\). For
\(j=1,\ldots,N\), put \(\theta_j=j\pi/(N+1)\). Then
\[
m_j=\frac h3(2+\cos\theta_j),\qquad
k_j=\frac2h(1-\cos\theta_j),
\]
and hence
\[
\lambda_j(K,M)=
\frac{6(1-\cos\theta_j)}
{h^2(2+\cos\theta_j)}.
\]
This expression increases with \(\theta_j\), so the exact extremal
generalized eigenvalues are the first and last members:
\[
\lambda_{min}=\lambda_1(K,M),\qquad
\lambda_{max}=\lambda_N(K,M).
\]
No numerical eigensolver or sampled spectral estimate is used to derive
these values.

## Mass-weighted logarithmic norm and sensitivity constants

For \(A(\mu)=-M^{-1}(\nu(\mu)K+\beta C)\), the skew-symmetry of \(C\)
gives
\[
\mu_M(A(\mu))=-\nu(\mu)\lambda_{min}(K,M).
\]
For \(\nu_1\ge0\), the uniform bound is
\[
\omega=-(\nu_0+\nu_1\mu_{min})\lambda_{min}(K,M).
\]
Also,
\[
\|A_\mu\|_M=\nu_1\lambda_{max}(K,M).
\]
The reference trajectory bound and BM07 inputs are derived from these
quantities exactly as in BM09:
\[
V_*=\|u_0\|_M
\exp(\max(0,\omega_rT)),\quad
R=\nu_1\lambda_{max}\Delta_\mu V_*,
\quad Q=\nu_1\lambda_{max}V_*,
\quad C=\nu_1\lambda_{max}.
\]
The implementation then invokes the BM07 coupled certificate.

## Validation

- Implementation: `benchmarks/SP10_BM10/sp10_bm10.py`
- Tests: `tests/test_sp10_bm10.py`
- Closed-form eigenvalues are checked against BM09's two-DOF result.
- BM10 with \(N=2\) is checked against BM09 for identical initial data.
- Multiple mesh sizes are checked against independent RK4 state/sensitivity
  diagnostics in the mass norm.
- Refinement tests verify the expected movement of the low/high spectral
  extrema.

The RK4 parameter-time grid is a diagnostic, not a proof of the continuous
uniform estimate.

## Scope and limitations

BM10 establishes a scalable analytic spectral formula and certificate
construction for this particular uniform 1D P1 discretization. It is not yet
a general theorem for nonuniform meshes, higher-order elements, multidimensional
FEM, nonskew advection, nonlinear PDEs, or arbitrary parameter-dependent
bilinear forms. Arithmetic is floating point; interval enclosures and Lean
verification remain future work.
