# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Fixed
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
