# SP-10 — Parametric state and sensitivity certification

## Objective

A small state error does not, by itself, imply a small parameter-sensitivity error. SP-10 treats these as separate certification obligations.

For a parameterized evolution problem
[
\partial_tu+Lu+B(u,\mu)=f(\mu),\qquad u(0,\mu)=u_0(\mu),
]
and an approximation (v_N(\mu)), define the state residual
[
r_N=\partial_tv_N+Lv_N+B(v_N,\mu)-f(\mu).
]

The state certificate must account for the initial representation error, the residual in the appropriate dual norm, coercivity/stability constants, and uniformity over the parameter domain.

## Sensitivity obligation

For a parameter direction (h), let
(s_h=D_\mu u[h]), (s_{N,h}=D_\mu v_N[h]), and
(q_{N,h}=D_\mu r_N[h]).

A sensitivity certificate must separately control:

- the initial sensitivity error;
- the differentiated residual (q_{N,h});
- variation of the linearized state operator between (u) and (v_N);
- explicit parameter dependence of the nonlinear/operator terms;
- uniform bounds on reduced sensitivities and stability constants.

A state-only residual certificate is insufficient to establish sensitivity accuracy.

## Observable sensitivity

For (J(\mu,t)=\mathcal O(u(\mu,t),\mu)), the derivative error has both state and sensitivity contributions. A usable bound therefore needs regularity/Lipschitz bounds for (D_u\mathcal O), its variation with the state, and its explicit parameter derivative.

## Proof status

The estimates in this research programme are conditional on their stated evolution-space, differentiability, coercivity, and stability hypotheses. Exact constants and dual-space pairings must be checked for each PDE class before an implementation treats them as certified.

This document is a research specification, not a machine-checked proof and not a claim of a general-purpose certified PDE solver.
