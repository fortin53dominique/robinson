# Experiments

Exploratory scripts on `compatible_ordering` with missing entries and on
distance ties in the p-proximity order ⪯. They are not part of the test
suite.

`compatible_ordering` now keeps each side sorted by rank in ⪯. The
algorithm before this fix, which appended elements in processing order, is
kept in `variants.jl` (`insertion = :append`) so that the comparisons below
can still be reproduced. Run each script from the repository root:

```bash
julia --project=. experiments/<script>.jl
```

| Script | What it shows |
|---|---|
| `variants.jl` | `compatible_ordering_variant` and `repairable_variant` with `insertion = :append` (before the fix), `:rank` (package version) or `:distance` |
| `missing_entries_demo.jl` | which functions accept `missing` entries (the draft algorithm and `proximity_order` with a missing entry in row p do not) |
| `missing_repairable.jl` | with about 30 % missing entries, `repairable` failed in 116 of 500 instances before the fix (although the natural order is compatible), and in none with the package version |
| `missing_counterexample.jl` | smallest failure before the fix (n = 4, one missing entry): an element left undecided by the tripartition was appended after a nearer one |
| `sorted_insertion.jl` | appending (before the fix) versus sorting each side by rank in ⪯ (the fix) or by distance to p, and with ⪯ whose ties are broken at random |
| `ties_counterexample.jl` | without missing entries, a ⪯ whose ties are not broken according to a compatible order makes the package version fail |
| `ccnp_bipartition.jl` | Algorithm 6.2 (`sortByBipartition`) of Carmona, Chepoi, Naves and Préa (arXiv:2203.12386v3), checked on their worked example (Figure 6.1) and compared with `compatible_ordering`: with random arbitrary choices it always returns a compatible order (3000 of 3000), while `compatible_ordering` with the default orientation does on 2970 |
| `missing_vs_ccnp.jl` | with missing entries (0 % to 50 %, 2000 instances per rate), `sortByBipartition` treating a missing distance as a tie, or keeping such points undecided, versus `compatible_ordering` with and without Lemma 6.11 on ties: instances solved with random choices and with the best orientation, number of arbitrary choices; compatibility in the pairwise sense of Aracena and Thraves Caro |
| `greedoid_properties.jl` | greedoid / antimatroid properties around p: the p-proximity orders for one compatible order (S1) always form an antimatroid, whose feasible sets are the intervals of the compatible order containing p that are down-closed for d(p, .); orders by d(p, .) with any tie-breaking (S3) form an antimatroid too; the union over all compatible orders (S2) does not always (smallest counterexample n = 4); the sets placed by successive iterations of `compatible_ordering` (S4) lack augmentation |
| `sfs_sweeps.jl` | SFS and SFS+ sweeps of Laurent and Seminaroti (the multisweep finds a Robinson ordering on 400 of 400 instances, 1.66 sweeps on average); a single SFS sweep from p is a p-proximity order on 356 of 400 only, failing inside ties of d(p, .); breaking ties by proximity to p in a compatible order τ (the interior-point form of the SFS+ rule "last in τ") gives a p-proximity order for τ itself on 400 of 400; with missing entries read as zero similarity, it fails on 5 % of the instances |
| `asymmetric.jl` | asymmetric (directed) dissimilarities: symmetrizing by the upper and lower triangular parts of the given indexing loses the compatible orders on 107 of 300 instances, symmetrizing by max and min of d(x,y), d(y,x) keeps exactly them on 300 of 300 Robinson instances but is only a relaxation (76 of 3000 adversarial instances accept an order incompatible with D); the directed tripartition always finds a compatible order for some orientation (2000 of 2000, with 0 %, 10 % and 30 % missing entries); running time near-linear on random instances and quadratic when all side relations are undecided |
| `pq_representability.jl` | is the set of compatible orders the frontier of a PQ-tree? Always for complete symmetric and complete asymmetric dissimilarities (400 of 400), the asymmetric case being characterized by in- and out-balls being intervals; not always with missing entries (383 of 400 at 10 %, 261 at 30 %), the compatible orders then being a union of few PQ-trees, one per completion class (mean 1.11 to 1.38, at most 4, for 1 to 3 missing entries); asymmetric known entries with symmetric missing entries behave the same (388 of 400 at 10 %, 304 at 30 %; union of at most 3 PQ-trees, mean 1.06 to 1.3, for 1 or 2 holes) |
| `free_pivots_pq.jl` | outputs of `compatible_ordering` over all orientations of the free pivots versus the PQ-trees of the completion classes (n = 4 or 5, 100 instances per variant: symmetric with 1 or 2 holes, asymmetric with 1 symmetric hole, asymmetric with 1 or 2 one-way holes): on every instance some p-proximity order reaches every PQ-tree through its orientations; with several PQ-trees (14, 5 and 2 instances), no ⪯ is confined to a single one, but some ⪯ reach only part of them (e.g. 9 of 43 with two PQ-trees in the symmetric case); 2 compatible outputs lie outside every completion class (pairwise compatible but not completable) |
| `free_pivot_separation.jl` | which orientations of a free pivot succeed: pairwise consistency with a Robinson completion is not enough (4 of 8 later free-pivot sides wrong), nor the existence of a compatible order of a completion respecting the placed sides (2 of 8 wrong), whereas requiring also ⪯ to be a p-proximity order of that order agrees on 88 of 88; exact form: for a fixed ⪯, the compatible outputs over all orientations are exactly the orders compatible with the known entries for which ⪯ is a p-proximity order, each from a single orientation (900 of 900 instances, symmetric and asymmetric, with and without missing entries) |

## Results (`sorted_insertion.jl`, 2000 instances per row, n from 3 to 7)

Number of instances where some orientation of the free pivots gives a
compatible order (`repairable`):

| ⪯ ties | Insertion | 0 % missing | 10 % | 30 % | 50 % |
|---|---|---|---|---|---|
| compatible | append (before the fix) | 2000 | 1779 | 1547 | 1542 |
| compatible | sorted by rank in ⪯ (package) | **2000** | **2000** | **2000** | **2000** |
| compatible | sorted by distance to p | 2000 | 1964 | 1936 | 1953 |
| random | append (before the fix) | 1582 | 1453 | 1383 | 1443 |
| random | sorted by rank in ⪯ | 1546 | 1575 | 1660 | 1791 |

Since ⪯ is required to break distance ties according to a Robinson
compatible order, the relevant rows are the first three: sorting each side by
rank in ⪯ repaired every instance, hence its adoption in `compatible_ordering`.
Without missing entries, the default orientation of the free pivots is
compatible slightly less often than before (1972 against 1990 of 2000), but
some orientation always is.

## PQ-tree experiments (`experiments/pqtree`)

Scripts using the PC-tree library go in `experiments/pqtree`, a separate Julia
environment so that `Antimatroid` keeps `Random` as its only dependency. It
needs the submodule `deps/pc-tree` and its CxxWrap library `libPQTree`, built
as explained in `deps/pc-tree/README.md`. Its `Project.toml` is versioned, not
its `Manifest.toml`; after cloning, declare the two local packages once, from
the repository root:

```bash
git submodule update --init deps/pc-tree
julia --project=experiments/pqtree -e 'using Pkg; Pkg.develop([PackageSpec(path="."), PackageSpec(path="deps/pc-tree/pq_tree")]); Pkg.instantiate()'
```

A script then starts with `using Antimatroid, pq_tree` and runs with
`julia --project=experiments/pqtree experiments/pqtree/<script>.jl`.

| Script | What it does |
|---|---|
| `pqtrees.jl` | helpers included by the scripts: generators with plateaus and ultrametrics (P-nodes, exponentially many compatible orders), `ball_tree(D)` (PQ-tree of the compatible orders of a complete, possibly asymmetric, dissimilarity, from its balls), `completion_union(D)` (maximal PQ-trees of the completion classes, built unknown by unknown with exact representatives and pruning), `completable(order, D)` (whether an order admits a compatible completion, decided on the inequalities, independently of the PQ-trees) |
| `runtests.jl` | PQ-trees versus brute force (n ≤ 7), for random, plateau, ultrametric and asymmetric dissimilarities: complete ones, non-Robinson ones (no tree), and with 1 to 3 missing pairs the union of the PQ-trees of the completion classes equals the set of orders admitting a compatible completion |
| `scaling.jl` | n up to 200 without enumeration: number of balls, time, P- and C-nodes, largest P-node degree and number of compatible orders (`orders_big`, exact); with missing entries, branches explored versus candidates, PQ-trees in the union, time |
| `free_pivots.jl` | `free_pivots_pq.jl` beyond n = 5: outputs of `compatible_ordering` over all orientations of the free pivots, located in the PQ-trees of the union with `isadmitted` |

The continuous integration of the repository builds `libPQTree` and runs these three scripts.
