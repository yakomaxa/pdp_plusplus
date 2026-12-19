# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
- `--chain <id> [<id> ...]`: restrict a run to specific chain(s), matched
  against `auth_asym_id` (`gemmi::Chain::name`). Filtering is applied
  identically in both the C-alpha counting pass and the atom-array fill
  pass in `Structure.cpp`, so excluded chains never enter `numResidues` or
  the representative-atom array — no special-casing needed downstream.
  Requesting a chain id that isn't present throws a clean, descriptive
  error (`chain '...' not found (available: ...)`), caught by the
  existing reading-stage `try`/`catch` in `Main.cpp`.
- `--single-chain`: never merge domains across different chains, i.e. the
  classic per-chain domain parsing behavior instead of this
  re-implementation's default oligomer-aware cross-chain merging. Chain
  boundaries already force a per-chain initial split before any de novo
  cutting (`CutDomain.cpp`/`Main.cpp`'s `init_cutsites`), so the only
  change needed is a chain-identity guard in `ClusterDomains::cluster()`'s
  merge-candidate loop (`PDPParameters::SINGLE_CHAIN_MODE`, checked via
  `Atom::getChainId()`) that skips forming any candidate pair whose two
  domains come from different chains. Since both features operate
  upstream of `DomainWriter.cpp`, domain indexing, file naming, and JSON
  schema stay identical across all mode combinations — no per-chain
  re-invocation of the binary or post-hoc renumbering needed.
- JSON output gains two top-level provenance keys alongside
  `"domain_data"`: `"chains_processed"` (the chain list actually used, by
  request or auto-detected from the structure) and `"single_chain_mode"`
  (bool), so a saved JSON is self-describing about which mode produced it.

### Fixed
- `ClusterDomains.cpp`: `ClusterDomains::visibleDomains` (a static vector)
  was only ever appended to, never cleared, across calls to `cluster()`.
  Harmless while `cluster()` was called exactly once per process, but a
  real latent bug for any future caller that invokes it more than once in
  the same process. Now cleared at the top of `cluster()`.
- `DomainWriter.cpp`: guard the mmCIF `label_seq_id` lookup with the existing
  `is_integer()` check before calling `std::stoi` on it. A residue with no
  C-alpha atom never gets `label_seq` backfilled by `Structure.cpp`, so
  `label_seq.str()` stays `"?"` and the unguarded `stoi` would throw
  `std::invalid_argument`, aborting the process.
- `DomainWriter.cpp`: only call `gemmi::Chain::get_polymer()` when
  `out_chain.residues` is non-empty, in both the PDB-path and mmCIF-path
  branches of `filterDomainStructure`. Calling it on an empty chain
  dereferences a past-the-end iterator inside gemmi (UB), which UBSan
  flagged as `reference binding to null pointer of type 'struct Residue'`.
- `GetDistanceMatrix.cpp`: restored the `MAXLEN+5` padding on the `dist`
  contact matrix that was dropped when the matrix was shrunk to exactly
  `MAXLEN x MAXLEN`. The `COND3`/`COND4` boundary checks still index up to
  `j+3`/`j+4`, which lands exactly on `MAXLEN` (one past the last valid
  index) at the loop boundary — an out-of-bounds read without the padding.
  Downstream consumers only ever index within `[0, protein.size())`, so the
  padding cells are inert and restoring them does not change behavior.
- `Main.cpp`: wrap `Structure` construction (reading) and
  `writeDomainFiles` (writing) in `try`/`catch`, reporting a clean,
  stage-tagged error (`error while reading structure '...'` /
  `error while writing output ...`) and exiting with status 1 instead of
  letting an uncaught exception call `std::terminate()`/abort. Previously
  any malformed input file or edge case in output writing crashed the
  process with a raw `terminate called after throwing an instance of ...`
  message.
