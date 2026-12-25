# JSON output schema change: per-segment numbering fields

**This is a breaking change for anything that parses `seq_id` or `asym_id`
in pdp++'s JSON output.** If your tool reads either of those keys, it will
break on the new output. Everything else (`segment_id`, `chain`, `from`,
`to`, `sequence`, top-level `domain_data`/`chains_processed`/
`single_chain_mode`) keeps the same key names, and for the common case
(no `--use-auth` flag, no gaps in the structure) keeps the same values too.

## What changed and why

pdp++ used to report domain boundaries in *one* numbering scheme only --
`label_seq_id` for `.cif` input, `auth_seq_id` for `.pdb` input -- with no
way to see the other one without going back to the source file. For mmCIF
files where the two schemes diverge (missing-density gaps, renumbered
constructs, insertion codes), this was a real source of confusion:
tracking down which scheme a given boundary number belonged to, by hand,
is exactly the kind of mistake that's easy to make and easy to miss.
`1a41` (PDB entry) is a concrete example -- its domain boundaries read
very differently depending on which scheme you assume.

Now both schemes are reported explicitly, always, when both exist.

## Segment object: before / after

**Before:**
```json
{
  "segment_id": 0,
  "chain": "A",
  "from": 1,
  "to": 40,
  "sequence": "...",
  "seq_id": {"type": "label_seq_id", "from": 1, "to": 40},
  "asym_id": {"type": "label_asym_id", "id": "A"}
}
```

**After** (`.cif` input):
```json
{
  "segment_id": 0,
  "chain": "A",
  "from": 1,
  "to": 40,
  "n_residue": 40,
  "sequence": "...",
  "auth_asym_id": "A",
  "auth_seq_id": {"from": 101, "to": 140},
  "label_asym_id": "A",
  "label_seq_id": {"from": 1, "to": 40}
}
```

**After** (`.pdb` input -- no label scheme exists for this format at all):
```json
{
  "segment_id": 0,
  "chain": "A",
  "from": 1,
  "to": 40,
  "n_residue": 40,
  "sequence": "...",
  "auth_asym_id": "A",
  "auth_seq_id": {"from": 1, "to": 40}
}
```

### Removed
- `seq_id` (the `{"type": ..., "from": ..., "to": ...}` wrapper)
- `asym_id` (the `{"type": ..., "id": ...}` wrapper)

Anything reading `seq_id.type`/`seq_id.from`/`seq_id.to` or
`asym_id.type`/`asym_id.id` needs to switch to the new fields below.

### Added
- `auth_seq_id`: `{"from": int, "to": int}` -- always present.
- `auth_asym_id`: string -- always present.
- `label_seq_id`: `{"from": int, "to": int}` -- present only for `.cif`
  input where a usable label scheme actually exists; **absent** (key not
  present at all, not `null`) for `.pdb` input.
- `label_asym_id`: string -- same conditional presence as `label_seq_id`.
- `n_residue` (segment-level; new in this position -- see below for the
  pre-existing domain-level field of the same name).

### Unchanged in name, but read this if you use them
- `from` / `to` / `chain`: same keys, and by default (no `--use-auth`
  flag) the same *values* as before -- these three now explicitly mean
  "whichever scheme is primary," default `label_seq_id` for `.cif`
  (matching old behavior exactly) or `auth_seq_id` for `.pdb` (the only
  option there, also matching old behavior). If a run used the new
  `--use-auth` CLI flag, these three switch to the auth scheme instead --
  check for that flag if you care about which scheme is driving them, or
  just read `label_seq_id`/`auth_seq_id` directly instead of relying on
  `from`/`to` at all, since those are now unambiguous regardless of flags.
- `sequence`: unchanged format, but can now contain a `-` gap character
  for missing/disordered residues inside a segment (via gemmi's
  `make_one_letter_sequence`) -- not new behavior introduced by this
  change, just more visible now that `n_residue` correctly reflects the
  true residue count alongside it.

### Domain-level `n_residue`: same key, value can now differ
The domain-level `n_residue` field already existed and keeps its name,
but its value was previously computed as `to - from + 1` over the
exported (possibly gapped) boundary numbers -- silently wrong whenever a
segment spanned a missing-density gap (e.g. reporting 50 for a segment
that actually has 45 residues, because 5 were missing from the middle).
It's now the true count of residues present. If nothing in your input
has internal gaps, this value is identical to before; if something does,
it will now be smaller than before. The same fix applies to the new
segment-level `n_residue` added above.

## Not affected

- The domain partition itself (which residues end up in which domain) --
  this is decided from 0-based array positions before either numbering
  scheme is ever consulted, so cutting/merging behavior is bit-for-bit
  identical to before this change.
- Top-level JSON shape: `chains_processed`, `single_chain_mode`,
  `parameters`, `domain_data` are all unchanged.
- `files` (the per-domain output-file-path block) and `survived_cleanup`:
  unchanged.
