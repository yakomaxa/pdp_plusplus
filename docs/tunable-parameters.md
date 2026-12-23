# Tuning pdp++'s algorithm parameters

pdp++ used to hardcode every constant that drives the domain-cutting and
domain-merging decisions. They're now CLI-settable. This doc explains what
each one does, how to change it, and walks through a real case where
tuning one of them fixes a bad result.

## Quick reference

Run `pdp++ --helpfull` for the authoritative, always-up-to-date list. The
summary:

| Flag | Default | Meaning | Original PDP flag |
|---|---|---|---|
| `--cut-off-value <v>` | 0.50 | threshold to accept *any* cut | `-CUT` |
| `--cut-off-value1 <v>` | 0.29 | threshold to merge two domains | `-CUT1` |
| `--cut-off-value2 <v>` | 0.44 | threshold for a double cut to beat a single cut | `-CUT2` |
| `--cut-off-value1s <v>` | 0.19 | threshold to merge small domains (`size1<52`) | `-CUT1S` |
| `--cut-off-value1m <v>` | 0.21 | threshold to merge medium domains (`size1<70`) | `-CUT1M` |
| `--ends-margin <n>` | 12 | min. residues a cut site must clear from a non-terminal segment boundary | — |
| `--endsend-margin <n>` | 9 | same, but at the true chain terminus (single-chain input only) | — |
| `--rg <v>` | 0.0 | size-scaling additive constant, de novo cut scoring | — |
| `--rg1 <v>` | 1.0 | size-scaling additive constant, domain-merge scoring | — |
| `--td <v>` | 25.0 | size-scaling constant, de novo cut scoring | — |
| `--td1 <v>` | 40.0 | size-scaling constant, domain-merge scoring | — |
| `--double-cut-bias <v>` | 0.05 | margin a double cut must beat the best single cut by | — |
| `--max-size <n>` | 350 | cap on domain size used in the max-contacts normalization | — |
| `--min-domain-length <n>` | 35 | domains shorter than this are discarded | — |
| `--min-chain-length <n>` | 3 | chains shorter than this are excluded entirely | — |
| `--min-struct-size <n>` | 3 | structures with this few C-alpha atoms are skipped entirely | — |

None of these have short forms in pdp++ itself. The `-CUT*` names in the
table are the *original* PDP's own flags, listed only so anyone coming
from that tool knows which long flag replaces which.

Every run's effective values (defaults or overridden) are recorded in the
JSON output under `"parameters"`, so a result is self-describing without
needing the command line that produced it:

```json
{
  "chains_processed": ["A"],
  "single_chain_mode": false,
  "parameters": {
    "cut_off_value": 0.5, "cut_off_value1": 0.29, "cut_off_value2": 0.44,
    "cut_off_value1s": 0.19, "cut_off_value1m": 0.21,
    "ends_margin": 12, "endsend_margin": 9,
    "rg": 0, "rg1": 1, "td": 25, "td1": 40,
    "double_cut_bias": 0.05, "max_size": 350,
    "min_domain_length": 35, "min_chain_length": 3, "min_struct_size": 3
  },
  "domain_data": [ ... ]
}
```

Validation is intentionally minimal: each value must be a finite,
non-negative number, and that's it. There's no cross-checking (e.g. that
`cut_off_value1s < cut_off_value1m < cut_off_value1`) -- these are tuning
knobs for a power-user tool, not a public-facing form.

## `--cut-off-value`: which direction to turn the dial

This is the one most worth understanding, because the direction is easy
to get backwards. The decision rule in `Cut.cpp` is:

```cpp
if (val.s_min > PDPParameters::CUT_OFF_VALUE) return -1;  // don't cut
```

`s_min` is the *best* (lowest) normalized contact-density score found
among all the candidate cut sites in a domain -- low density between two
halves means "these two halves don't look like they belong together,"
which is what makes a site a good place to cut.

So: **raising `--cut-off-value` makes cutting *more* permissive** (more
candidate scores fall under the bar), and **lowering it makes cutting
*less* permissive** (only a very confident, very low-density site gets
accepted). If a structure is getting cut into too many pieces, turn this
value *down*, not up.

## Worked example: a leucine-rich-repeat domain

`G1JSI4_515-1133.pdb` (an AF2-predicted LRR domain, 619 residues) gets
parsed into three domains at the default cutoff:

```
domain 1: 515-740
domain 2: 741-1002
domain 3: 1003-1133
```

LRR (and other repeat/solenoid) folds have periodic dips in local contact
density at each repeat unit -- that's just what the repeating structure
looks like to a density-based cut detector, independent of whether it's
"really" one domain or several. Tracing the recursion showed exactly
that: the two accepted cuts scored `s_min = 0.4675` and `0.4016`, each
just under the default `0.50`.

For comparison, `2bnh.cif` (456 residues, correctly parsed as one domain)
has the *same* kind of candidate site, scoring `0.5170` -- just over the
cutoff. Same signal shape, opposite side of the same threshold by a few
hundredths.

Lowering the threshold resolves it without touching either structure's
geometry:

```
$ pdp++ G1JSI4_515-1133.pdb --cut-off-value 0.46 -f json
-> one domain, 515-1133

$ pdp++ 2bnh.cif --cut-off-value 0.46 -f json
-> still one domain, unaffected (its own candidate, 0.517, isn't close)
```

This is a real, general trade-off, not a free fix: lowering
`--cut-off-value` globally makes *every* structure harder to cut, so a
value chosen to fix one borderline repeat-protein case could cause a
genuinely two-domain protein that currently sits just under the default
threshold to stop being split. There's no way around checking any chosen
value against a broader regression set before relying on it -- this flag
makes that experiment cheap to run, it doesn't make the judgment call for
you.

**The isolated fragment above is the easy case -- the real structure is
worse.** `G1JSI4_515-1133.pdb` was cut out of a larger multidomain AF2
model, `G1JSI4_AF-F1-model_v6.cif` (1133 residues, 9 domains at default).
Running the *full* model, the LRR region never gets evaluated as a clean
standalone 619-residue domain the way the isolated fragment did -- the
recursion first groups it together with part of the *preceding* domain
(416-512) into one 718-residue candidate, and cuts that at `s_min =
0.417286`, a score that doesn't appear anywhere in the isolated-fragment
trace. Getting that cut to stop requires dropping `--cut-off-value` below
`0.40`, not `0.46` -- and even then, the result is `domain 6 = [416,
1133]`, which swallows the preceding domain along with the LRR rather
than cleanly isolating 513-1133. Dropping further to `0.35` cascades into
merging yet another neighboring domain (`[151, 1133]`). In context, "lower
the global cutoff" and "start merging whatever's structurally next door"
turn out to be the same knob -- the isolated fragment's clean fix doesn't
transfer to the structure it came from.
