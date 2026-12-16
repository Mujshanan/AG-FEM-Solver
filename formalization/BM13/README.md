# SP-10-BM13 — Lean proof contract for BM12

Status: specification only. This directory does not yet contain a compiler-checked Lean proof.
The repository currently has no `lean-toolchain`, `lakefile.lean`, or Mathlib dependency
on the BM12 branch. Do not describe BM13 as Lean-verified until a pinned Lean/Mathlib
project is added and the complete target is built successfully.

## Objective

Replace the mathematical assumptions behind BM12's rational enclosures and coupled
error estimates with a kernel-checked theorem. Keep the Python implementation outside
the trusted proof until a separate data bridge proves that its serialized inputs and
outputs instantiate the Lean theorem.

## Mathematical contract

Let (N\geq 1), (L>0), (h=L/(N+1)), and
\[
  \theta_j=\frac{j\pi}{N+1},\qquad
  \lambda_j=\frac{6(1-\cos\theta_j)}{h^2(2+\cos\theta_j)}.
\]

### S1 — spectrum and ordering

For the uniform one-dimensional P1 finite-element matrices with homogeneous
Dirichlet boundary conditions,
\[
 M=\frac h6\operatorname{tridiag}(1,4,1),\qquad
 K=\frac1h\operatorname{tridiag}(-1,2,-1),
\]
the discrete sine vectors are generalized eigenvectors and have generalized
eigenvalues \(\lambda_j\). Prove
\[
 0<\lambda_1\leq\lambda_j\leq\lambda_N.
\]
The scalar function
\[
 f(c)=\frac{6(1-c)}{h^2(2+c)}
\]
is strictly decreasing on \((-2,1)\), since
\(f'(c)=-18/(h^2(2+c)^2)<0\). This is the endpoint-ordering fact used by
BM12. The matrix eigenvector calculation and the positivity of \(M\) must be
proved, not assumed from the closed-form formula.

### S2 — rational enclosure primitives

Formalize interval containment, addition, multiplication, positive division,
and upward square-root rounding over exact rationals.

For Machin's identity,
\[
 \pi=16\arctan(1/5)-4\arctan(1/239),
\]
prove the alternating-series enclosure with the correct parity of the partial
sum and first omitted term. For the cosine polynomial
\[
 P_{12}(x)=\sum_{k=0}^{12}\frac{(-1)^k x^{2k}}{(2k)!},
\]
prove \(|\cos x-P_{12}(x)|\leq x^{26}/26!\) for
\(0\leq x\leq22/7\). The proof must establish that the alternating tail
starting at the omitted term is decreasing in magnitude; it must not incorrectly
invoke a decreasing alternating series from its first term.

Use \(\pi<22/7\) and monotonicity of cosine on \([0,\pi]\) to transport
the rational \(\pi\)-interval to the first and last discrete angles.

### S3 — consistent mass norm

For \(x\in\mathbb Q^N\), prove the assembled quadratic form identity
\[
 x^TMx=\frac h6\left(4\sum_{i=1}^N x_i^2
       +2\sum_{i=1}^{N-1}x_ix_{i+1}\right),
\]
and prove nonnegativity (strict positivity for nonzero \(x\)) from the
positive definiteness of the P1 mass matrix. If \(q\leq U^2\) and
\(U\geq0\), derive \(\sqrt q\leq U\). BM12's integer square-root routine
must ultimately be related to this rational inequality.

### S4 — coupled contraction estimate

Assume a Hilbert norm, a contractive evolution propagator, zero initial state
and sensitivity defects, and constants \(C,V,\Delta,T\geq0\). Suppose
\[
 E(t)\leq R t,\qquad
 D(t)\leq \int_0^t (Q+C E(s))\,ds,
 \quad R=\Delta C V,\quad Q=CV.
\]
Prove for every \(t\in[0,T]\)
\[
 E(t)\leq Rt,\qquad
 D(t)\leq Qt+\frac{CRt^2}{2}.
\]
The integral comparison must be explicit. This theorem is an abstract estimate;
the FEM model must separately establish contractivity, the operator derivative
bound \(C\), and the initial-defect hypotheses.

## Data-bridge obligations (not part of S1–S4)

A future executable certificate theorem must also prove:

1. The exact decimal-string parser denotes the intended rational inputs.
2. Every serialized lower/upper endpoint encloses the Lean-computed quantity.
3. The rounding-to-decimal functions round outward, including negative values
   where applicable.
4. The JSON verdict is derived from the certified upper bounds and tolerances,
   not independently supplied by the caller.
5. The FEM matrix assembly and centered-advection skew-symmetry assumptions match
   the model instance being certified.

Until these are established, BM12 remains a rational-arithmetic implementation
with mathematical remainder arguments, not a proof-carrying executable.

## Recommended Lean module split

- `BM13/Interval.lean`: rational intervals and containment-preserving operations.
- `BM13/Series.lean`: arctangent and cosine remainder enclosures.
- `BM13/P1Spectrum.lean`: matrix definitions, sine eigenvectors, eigenvalue ordering.
- `BM13/MassNorm.lean`: consistent mass quadratic form and norm enclosure.
- `BM13/CoupledBound.lean`: abstract contraction and sensitivity estimate.
- `BM13/Bridge.lean`: only after the preceding modules compile; parser, serialization,
  outward rounding, and verdict soundness.

## Acceptance criteria

- Pin Lean and Mathlib versions in the repository.
- No `sorry`, custom axioms, or unreviewed `native_decide` in the accepted theorem path.
- Build all modules with `lake build` in CI.
- Record the axiom/dependency audit for the final theorem.
- Add adversarial tests for interval endpoint reversal, denominator positivity,
  series truncation parity, decimal rounding, zero tolerances, and malformed inputs.
- Label each result distinctly: mathematical theorem, Lean-checked theorem,
  executable bridge, and Python diagnostic/test.

## Known BM12 review point

The cosine Taylor remainder is defensible because the tail is decreasing from the
first omitted term at index 13 for \(x\leq22/7\):
\[
 \frac{x^2}{(27)(28)}<1.
\]
The earlier terms need not form a decreasing sequence. This detail must be reflected
in the Lean proof rather than hidden behind an overbroad alternating-series lemma.


## Implementation update — 2026-12-16

A Lean project scaffold has now been added on the BM13 branch:

- `lean-toolchain`: `leanprover/lean4:v4.37.0`.
- `lakefile.toml`: Mathlib pinned to `v4.37.0`.
- `AGFEMSolver.lean`: library root.
- `AGFEMSolver/BM13/CoupledBound.lean`: continuous integral-envelope comparison and coupled state/sensitivity propagation theorem.
- `.github/workflows/lean.yml`: CI build workflow using `leanprover/lean-action@v1` and the Mathlib cache.

The Lean source proves the integral comparison from continuity and the pointwise envelope
`e(s) ≤ R*s` on `[0,T]`, then derives the sensitivity bound from the assumed
integral sensitivity inequality. The state-error bound itself, the evolution inequality,
the FEM logarithmic-norm estimate, and the operator-derivative estimate remain hypotheses
to be connected in later modules.

**Verification status:** source and workflow have been committed to the branch, but no local
Lean executable is available in this execution environment. Therefore no `lake build`
result is claimed. The GitHub Actions workflow must run before this module can be called
compiler-verified. If CI rejects an API name or elaboration detail, fix it from the actual
build log rather than treating this draft as verified.
