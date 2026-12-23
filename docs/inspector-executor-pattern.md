# The inspector-executor pattern in pdp++

## The idea, borrowed from molecular dynamics

Molecular dynamics codes face a recurring problem: computing pairwise forces
naively is O(n²) per timestep, but almost all pairs are too far apart to
interact. The standard fix is the **neighbor list** (Verlet list / cell
list): spend one pass ("inspector") scanning all positions to record which
pairs are actually close enough to matter, then spend many cheap passes
("executor") that only ever touch pairs from that precomputed list.

This is a specific case of the general **inspector-executor** pattern used
throughout sparse and irregular scientific computing: separate the work of
*discovering structure* in the data from the work of *repeatedly exploiting*
that structure, so the (relatively expensive) discovery cost is paid once
and amortized over many (cheap) uses.

In MD, the catch is that the neighbor list goes stale as atoms move — it has
to be periodically rebuilt, usually with a skin buffer and a staleness
check, to balance rebuild cost against the risk of missing a newly-close
pair.

**pdp++'s structures don't move.** A protein's coordinates are fixed for the
entire lifetime of one run, so the inspector's output is valid for the whole
computation, start to finish — no rebuild, no skin buffer, no staleness
tracking. It's the same pattern with the one hard part (invalidation)
removed entirely.

## Where it lives in this codebase

**Inspector — `GetDistanceMatrix.cpp:79-105`**

One pass over all residue pairs, done once per structure, builds the sparse
contact lists:

```cpp
int nclose_raw=0;
int nclose=0;
...
if(d<dt1){
  iclose_raw[nclose_raw]=i;
  jclose_raw[nclose_raw]=j;
  nclose_raw++;
}
```

`iclose_raw`/`jclose_raw`/`nclose_raw` (threshold `dt1`, the close-contact
cutoff) and the tighter `iclose`/`jclose`/`nclose` (used for double-cut
candidates) are stored on `PDPDistanceMatrix` and handed to every later
stage. The dense `dist[i][j]` matrix underlying both is mostly zero — only
pairs that clear the distance threshold get a nonzero value — so these
lists are exactly "the nonzero entries," nothing more.

**Executor #1 — single/double-cut scoring, `Cut.cpp`**

The original algorithm (and the direct Java port) compute a candidate cut
site's contact count by looping over every residue pair in the relevant
ranges and summing `dist[i][j]`, even though almost every pair contributes
zero. `Cut.cpp:87-178` instead walks `nclose_raw` once and buckets each
already-known-nonzero pair into whichever geometric region it falls in:

```cpp
for (int n = 0; n < nclose_raw; n++){
  i=iclose_raw[n];
  j=jclose_raw[n];
  if(abs(i-j)>4){
    if(from<=i && i<=k){ ... }
    else if(from<=j && j<=k){ ... }
    ...
```

Cost drops from "scan every pair in the range, mostly adding zero" to "scan
only pairs that can possibly contribute."

**Executor #2 — domain merge scoring, `ClusterDomains.cpp`**

This is the pattern applied twice over, compounding the benefit:

1. *Pre-filtering candidate domain pairs.* Before spending any effort
   counting contacts between two domains, `isContacting()`
   (`ClusterDomains.cpp:26-48`) checks the same close-contact list to see if
   the two domains could possibly touch at all. Domain pairs that can't are
   never scored:

   ```cpp
   if (ClusterDomains::isContacting(d1,d2,iclose_raw,jclose_raw,nclose_raw)){
     i_can_contact[n_can]=i;
     j_can_contact[n_can]=j;
     n_can++;
   }
   ```

2. *Caching instead of recomputing.* The Java reference recomputes full
   pairwise domain contact counts from scratch on *every* iteration of the
   merge loop — after every single merge, for all O(ndom²) domain pairs,
   for the rest of the clustering process. `ClusterDomains.cpp` instead
   builds `contacts_list[i][j]` exactly once (lines 143-184), then updates
   it **incrementally** inside `combine()` (line ~72-73):

   ```cpp
   contacts[Si][k] += contacts[Sj][k];
   contacts[k][Si] += contacts[k][Sj];
   ```

   This is valid because merging two domains with disjoint segments makes
   their contact counts with everything else simply additive — no need to
   re-walk any residues to get the merged domain's correct contact count
   against the rest.

## Net effect

Where the naive (original/Java) formulation is roughly:

```
O(merges × domains² × residues²)
```

for the clustering stage alone, the inspector-executor version is roughly:

```
O(residues²)                     -- inspector, once
  + O(domains²)                  -- pre-filter, using the inspector's list
  + O(close_contacts)            -- initial contacts_list build
  + O(merges × domains)          -- incremental updates during combine()
```

The first term is unavoidable (something has to look at the whole distance
matrix once), but everything downstream of it is cheap and non-repeating.
The difference is invisible on small test structures and increasingly
significant as domain count and structure size grow.
