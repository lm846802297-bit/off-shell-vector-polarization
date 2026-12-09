# Public derivative scope

PR #1 integrates the published initial-tree derivative and six selected-channel
sub-baselines, not the original 48-file source release. No withheld file or
original bundle is imported by this integration. The dated synchronization
record below describes the previous draft state, not current main.


# Remote synchronization record

Repository: https://github.com/lm846802297-bit/off-shell-vector-polarization
Visibility: public

## Local authoritative snapshot

- Local research branch commit: `a48377c055ce4929d67c4d996ab16f844458eb7a`
- Original local snapshot: 48 tracked files.
- Updated Git bundle SHA-256: `67ea578621d4337bda86ce718eb184435026583d7975bfe0e5f0dccb8a6a0dc8`
- Updated source archive SHA-256: `b998750d2b0de59bc28f195a22b928aaae5492b2762c9d8655bdee65af3d0f95`

The bundle contains local refs:
- main: `46855bc5ce90dca69db47cd52cb5f3947b9bd82b`
- research/initial-theory-snapshot: `a48377c055ce4929d67c4d996ab16f844458eb7a`
- tag `initial-theory-snapshot-2026-11-23`
- tag `revalidated-2026-11-23`

## Current remote state

- The public remote `main` remains the research scaffold.
- Draft PR #1 on `research/initial-theory-snapshot` contains 85 changed files.
- The public nested SU(2) initial-tree derivative retains 35 files from the original 48-file snapshot; 13 original files are explicitly listed as omitted or replaced in its manifest.
- The PR branch also contains six selected-channel five-point sub-baselines: fermion shift, fixed-q boundary, Higgs pole, sewn sources, vector pole and Yukawa source. Each has a source script, primary result, holdout result and SHA-256 manifest.
- The six primary and six holdout result JSON files, as well as all six calculation scripts, have been checked against their per-baseline SHA-256 manifests.
- The remote PR branch is substantially more complete than the initial scaffold, while the original 48-file local Git bundle remains the byte-for-byte authority for the complete original history.

The connected GitHub actions do not expose a Git push operation. GitHub Data API-created commits do not reproduce the original local commit metadata byte-for-byte. The original local Git bundle remains the authoritative copy of that history.

## Remaining synchronization decision

After the research review is complete, decide whether to import the full 48-file original bundle as a separate archival branch or to retain the 35-file public derivative plus the six five-point sub-baselines as the public research baseline. Before marking a full-source synchronization complete, fetch the remote tree and compare all intended paths and SHA-256 values.

No GitHub Actions run is currently recorded for the PR head; the local primary/holdout records remain the calculation evidence.
