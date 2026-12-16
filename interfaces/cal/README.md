# CAL integration boundary

AG-FEM-Solver is responsible for constructing numerical approximations, mathematical residuals, and candidate certificates. CAL remains a separate deterministic evidence and assurance layer.

## Contract direction

A future certificate package should bind at least:

- problem/model identifier and canonical model hash;
- parameter domain and evaluated parameter values;
- discretization and solver configuration;
- approximation and residual identifiers;
- assumptions and constants used by the bound;
- certificate result, units, norm, and validity domain;
- software/version metadata and evidence hashes.

CAL should not infer mathematical validity from a solver's PASS string. It should validate the evidence contract and apply the configured PASS / FAIL / ABSTAIN policy.

No runtime integration is implemented in this initial scaffold.
