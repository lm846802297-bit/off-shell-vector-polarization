# PR #1 — SU(2) off-shell vector polarization and selected five-point current baselines

## Scope

This integration preserves the public derivative of the initial SU(2) Yang-Mills-Higgs theory snapshot and adds six hash-locked tree-level sub-baselines for the selected reduced channel `f fbar | W*(q) h h`.

The baseline defines the off-shell transverse/longitudinal projectors, records their contractions and sum identity, and checks the local W-Goldstone-Higgs vertex contraction. It also records the algebraic current ambiguity `J^mu -> J^mu + (q^2-m^2) K^mu` and the corresponding pole-residue invariance.

## Selected-channel five-point work

| Sub-baseline | Primary | Holdout | Reported maximum error |
|---|---:|---:|---:|
| Fermion-pair shift | 8 | 12 | 5.33e-16 / 5.07e-16 |
| Fixed-q Higgs-pair boundary | 8 | 12 | 1.68e-11 / 1.38e-11 |
| Higgs pole residue | 16 | 32 | 3.08e-16 / 5.55e-16 |
| Sewn conserved sources | 8 | 12 | 4.00e-16 / 3.62e-16 |
| Vector pole residue | 24 | 72 | 3.53e-16 / 3.08e-16 |
| Yukawa source | 8 | 12 | 6.02e-16 / 4.77e-16 |

The fixed-q Higgs-pair-shift baseline contains the complete tree-level Lagrangian graph census for this selected reduced channel and its nonzero large-shift boundary. The fermion-pair shift is a complementary shift calculation. The pole and source sub-baselines test the corresponding factorization and source-sewing structures.

Each sub-baseline retains its source script, primary result JSON, holdout result JSON and SHA-256 manifest. All six scripts and twelve result JSON files have been checked against those manifests.

## Current open research questions

- Classify the full allowed local `K^mu` basis for the selected current.
- Extend the calculation to the complete set of relevant five-point channels.
- Establish the boundary polynomial across all shifts and factorization channels.
- Derive a Lagrangian-independent on-shell recursion and compare it with the Lagrangian graph census.
- Verify the complete five-point Slavnov-Taylor identity across the full channel set.
- Extend to loop-level or complex-pole observables.

The selected-channel tree-level calculation is a completed checkpoint. It is not yet an all-channel five-point current or a complete on-shell-recursive construction.

## Reproducibility and merge status

The original local snapshot contains 48 tracked files; the public nested derivative retains 35 and records the omitted/replaced files. The six five-point sub-baselines carry their own primary/holdout provenance and SHA-256 manifests. The original local Git bundle remains the authority for the complete original history.

The 2026-12-09 integration audit verified 36 initial-tree manifest entries
(35 retained files and the derivative README) and 36 checksums across the
six selected-channel baselines. All twelve published-seed primary/holdout
replays passed with the portable sewn-source implementation, and four original
symbolic unit tests passed on Windows. The archived sewn-source script remains
unchanged; the [portable replay](../research-baselines/su2-fivepoint-sewn-sources/portable-validation/README.md)
documents the roundoff issue and its correction without changing tolerances.
These are archive and regression checks, not new all-channel results.
