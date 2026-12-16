# SP-10-BM11 — interval-certified uniform P1 FEM bounds

BM11 adds an outward-rounded arithmetic layer to BM10's uniform 1D P1
finite-element benchmark.

## Analytic spectral enclosures

For N interior degrees of freedom, length L, and h=L/(N+1), the exact
generalized eigenvalues are
\[
\lambda_j=\frac{6(1-\cos\theta_j)}{h^2(2+\cos\theta_j)},\quad
\theta_j=\frac{j\pi}{N+1}.
\]
BM11 uses conservative analytic enclosures without floating-point
trigonometric evaluation:
\[
\lambda_{\min}\ge 4/L^2,\qquad
\lambda_{\max}\le 12(N+1)^2/L^2.
\]
The lower bound follows from sin(x)>=2x/pi on [0,pi/2]; the upper bound
uses 1-cos(theta)<=2 and 2+cos(theta)>=1.

## Norm and error bounds

The initial mass norm is bounded above using
\[
x^TMx\le \frac{h}{6}\left(4\sum_i|x_i|^2+
2\sum_i|x_ix_{i+1}|\right).
\]
Because nu(mu)=nu0+nu1*mu, nu0>0, nu1>=0, and centered advection is
skew in the mass inner product, the logarithmic norm is nonpositive.
Thus the semigroup norm is at most one. In BM10's zero-initial-defect case,
\[
E(T)\le RT,\qquad D(T)\le QT+\frac12 CRT^2.
\]

All positive arithmetic operations use Decimal with ROUND_CEILING; the
spectral lower endpoint uses ROUND_FLOOR. The PASS verdict requires both
upper endpoints to be below their tolerances. Otherwise the result is
ABSTAIN; an upper bound alone never establishes FAIL.

## Validation and limitations

Tests compare spectral enclosures with independently evaluated trigonometric
formulas, compare the mass-norm enclosure with high-precision Decimal
arithmetic, test zero-slope behavior, and verify the PASS gate.

Scope: uniform one-dimensional P1, consistent mass, centered skew advection,
affine nondecreasing diffusivity with positive baseline, and zero initial
state/sensitivity defects. Inputs are interpreted as decimal strings. The
Python implementation and analytic inequalities have not yet been formally
verified in Lean.
