# Off-Shell Vector Polarization

Research repository for gauge-invariant spin decomposition of unstable vector resonances and off-shell currents in spontaneously broken gauge theories. The initial model is the tree-level minimal SU(2) Yang–Mills–Higgs theory.

## Research baselines

- [Initial SU(2) tree-level snapshot](research-baselines/su2-initial-tree/README.md): model and conventions, off-shell projector identities, current-redefinition ambiguity, and the local W–Goldstone–Higgs contraction check.
- Selected reduced-channel five-point checks: [fermion-pair shift](research-baselines/su2-fivepoint-fermion-shift/README.md), [fixed-q boundary](research-baselines/su2-fivepoint-fixedq-boundary/README.md), [Higgs pole](research-baselines/su2-fivepoint-higgs-pole/README.md), [conserved sources](research-baselines/su2-fivepoint-sewn-sources/README.md), [vector pole](research-baselines/su2-fivepoint-vector-pole/README.md), and [Yukawa source](research-baselines/su2-fivepoint-yukawa-source/README.md).
- [Equal-mass charged five-point reproducibility](research-baselines/five-point-su2-reproducibility/README.md): 18-/30-tree archives, a Windows replay, and an independent precision checkpoint.
- [Five-point boundary manuscript sources](manuscript/five-point-boundary/): the manuscript and figure are separate from the research baselines.

The initial snapshot is a public derivative, not a byte-for-byte import of the original 48-file local repository. The checked reduced channels do not establish an all-channel five-point Slavnov–Taylor identity, and are not the 52-tree split-mass electroweak calculation. See the [synchronization record](provenance/remote-sync.md) and the [research roadmap](docs/roadmap.md).

## Shared research standards

The shared standards revision is pinned in [research/standards-lock.yaml](research/standards-lock.yaml). See the [Central Research Standards Index](https://github.com/lm846802297-bit/high-energy-theory-research/blob/14155487afc075d301fa7f6cf452c7bff137e869/docs/governance/CENTRAL_STANDARDS_INDEX.md). Off-shell current, BRST/Slavnov–Taylor, complex-pole residue, and polarization-density-matrix conventions remain project-specific.

Keep main reviewed and reproducible. Preserve exact source versions, input hashes, runtime, parameters, and native outputs. Require independent physical evidence before promoting a result beyond the tested scope.
