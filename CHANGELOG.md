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
- `Cut.cpp`: the `ENDS`/`ENDSEND` cut-site margin (the de-novo search refuses
  to place a boundary within this many residues of a segment's own edge)
  decided which of the two margins to use by comparing a segment's `from`/
  `to` against the absolute start/end of the whole residue array
  (`from==0` / `to==ca.size()-1`). For a multi-chain structure that only
  correctly recognizes the very first and very last chain (by array
  position) as having a genuine terminus — every other chain's own N/C
  terminus looked "internal" purely because of where it happened to sit in
  the concatenated array, giving it the stricter `ENDS` margin while its
  neighbor chain's equivalent position got the looser `ENDSEND` margin.
  Confirmed on `7dns.cif` (a symmetric homodimer): chain A and chain B's
  cuts should land at the same relative position, but chain B's segment
  happened to end at the true end of the whole array, so its looser
  `ENDSEND` margin let a lower-scoring-but-structurally-worse candidate
  (landing inside a helix rather than at the preceding loop) through,
  while chain A's stricter `ENDS` margin correctly excluded it. Extending
  `ENDSEND` to every chain's own terminus (tried first) turned out to be
  the wrong direction — it let chain A's equivalent candidate through too,
  dragging its previously-correct answer down to match chain B's wrong
  one. The actual fix: `ENDSEND` now only ever applies to a genuinely
  single-chain input — the only case the original (single-chain-only) PDP
  algorithm was ever run against, and the only case with validated output
  to defer to. Multi-chain input always uses the stricter `ENDS` margin at
  every chain boundary, regardless of array position. Verified against
  the three `problematic_original_behavior/del_*.pdb` single-chain cases
  (still byte-identical to original PDP, confirming they're unaffected)
  and against `1a41.cif`/`7xpa.cif`/`2x7k.cif` (also unaffected, or still
  clean where previously fixed).
- `CutDomain.cpp`: the "double cut" branch of `CutDomain::cutDomain()`
  indexed `dom2` with `dom1.getNseg()` instead of `dom2.getNseg()` when
  appending a segment lying entirely between the two cut sites — a
  copy/paste slip from the `dom1` branch directly above it, present
  since the project's second commit. `Domain::getSegmentAtPos()`
  auto-grows its backing vector with default-constructed `Segment(0,0)`
  objects for any skipped index, so this wrote the real segment at the
  wrong (too-high) slot and left a zero-initialized filler behind it; as
  `dom2`'s real segment count later caught up, that filler became a
  "legitimate" 1-residue segment pointing at array index 0, silently
  duplicating whichever residue happened to be first in whatever array
  was being processed (confirmed: residue 66 of `7xpa.cif` chain A
  appearing in two domains at once — and, once merging runs, in domains
  from different chains under `--single-chain`, though the duplication
  itself has nothing to do with chain merging). Verified against the
  three `problematic_original_behavior/del_*.pdb` cases that already
  matched the original PDP C program byte-for-byte — still identical
  post-fix, confirming the buggy branch wasn't exercised by those
  simpler cases and nothing regressed.
- `Structure.cpp`: a residue with alternate locations (altloc) had every
  altloc copy of its CA/CB atom matched independently, so it was counted
  and placed into the representative-atom array once per altloc instead
  of once per residue — inflating `numResidues` and corrupting the
  chain-boundary/contiguous-index assumptions used throughout cutting and
  clustering (confirmed on a real structure with whole-chain dual
  conformers: `numResidues` was inflated ~2x). Added `pickAtomByAltloc()`,
  which picks exactly one atom per residue: an atom with no altloc set
  wins outright (the unambiguous case); otherwise the alphabetically
  earliest altloc actually present for that atom wins (`A` before `B`
  before `C`, ...), so a hand-edited file missing `A` for some residues
  still resolves correctly from whichever letter it has. This only
  changes how `Structure.cpp` builds its own internal analysis array; it
  never mutates the shared `gemmi::Structure`, so per-domain CIF/PDB
  output written by `DomainWriter.cpp` continues to retain every altloc
  atom untouched.
- `DomainWriter.cpp` / `Main.cpp`: `writeDomainJson()` was only reachable
  when at least one domain survived `ShortSegmentRemover::cleanup()`
  (`json_flag` was set inside a loop branch skipped for every domain that
  didn't survive), so a too-fragmented structure silently produced no
  JSON at all even when `-f json` was requested. Whether JSON is wanted is
  now derived from `OutFormats` directly, independent of per-domain
  survival, so JSON is always written — listing every naive domain with
  `"survived_cleanup": "False"` when nothing survives cleanup, or
  `"domain_data": []` when the input is too small to even attempt cutting
  (`Main.cpp` now skips only the numeric pipeline for that case, not
  output writing, and returns exit 0 since finding zero domains isn't an
  error).
- `DomainWriter.cpp`: fixed a real segfault found while testing the above:
  PDB input missing `TER` records leaves every residue's `entity_type`
  unset, so `gemmi::Chain::get_polymer()` returns an empty span and
  `filterDomainStructure()` silently skipped pushing a JSON entry for
  that segment — breaking the 1:1 correspondence between
  `dom.getNseg()` and `data_for_json[di]` that `writeDomainJson()`
  assumes, causing an out-of-bounds read. Swapped `get_polymer()` for
  `whole()` (the chain is already our own pre-filtered subset, so the
  extra entity-type filtering was redundant in the normal case and lossy
  in this one) — recovers the real sequence instead of needing a
  placeholder. Unaffected on the mmCIF side, where `entity_type` is
  always filled via a fallback heuristic regardless of optional metadata.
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
