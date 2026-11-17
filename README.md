# Antimatroid.jl

Julia companion package to the draft `lexfs_greedoid.tex` (D. Fortin):
graph searches, four points conditions, antimatroids, and the tripartition
and compatible ordering algorithms for Robinson spaces, including asymmetric
dissimilarities and missing entries.

| Folder | Content |
|---|---|
| `src/` | the package |
| `test/` | the test suite |
| `experiments/` | scripts supporting the results below ([`experiments/README.md`](experiments/README.md)) |
| `paper/` | the paper source, figures, bibliography and compiled PDF |

The functions on searches, languages and set families work by exhaustive
enumeration: they are meant for checking statements on small instances (about
ten vertices at most). `compatible_ordering` itself runs in O(|E|²) time for a
given orientation of its free pivots (0.3 ms for 1600 points on random
instances).

## Installation

Requires Julia 1.6 or later; the only dependency is the standard library
`Random`.

```julia
using Pkg
Pkg.add(url = "https://github.com/fortin53dominique/robinson")
```

Or, from a local clone of the repository:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Contents

### Helpers (`src/combinatorics.jl`)

| Function | Purpose |
|---|---|
| `allperms(v)` | all permutations of a vector |
| `random_graph(n, p, rng)` | adjacency matrix of a G(n, p) random graph |
| `is_connected_subset(A, S)` | whether the subgraph induced by `S` is connected |

### Searches and antimatroids (`src/searches.jl`)

The four points conditions (Corneil and Krueger, 2008) are written with the
ternary predicate `i ? k : l` of Fortin (2017): (v_i, v_k) is an edge and
(v_i, v_l) is not.

| Function | Purpose |
|---|---|
| `SEARCHES` | `(:GS, :BFS, :DFS, :MNS, :LBFS, :LDFS)` |
| `fourpoint(σ, A, kind)` | whether the ordering `σ` satisfies the four points condition of `kind` |
| `traces_condition(σ, A, kind)` | trace reformulation (GS, MNS, LBFS, LDFS) |
| `search_orderings(A, kind, root)` | all `kind` search orderings starting at `root` |
| `nodesearch_basic_words(A, root)` | basic words of the node-search antimatroid |
| `language(ords)` | prefix closure of a set of orderings |
| `greedoid_violation(L, n)` | `nothing`, or a witness if `L` is not a greedoid language |
| `prefix_family(ords)` | family of the underlying sets of the prefixes |
| `union_closed(F)`, `greedoid_augmentation(F)` | closure under union, augmentation property |

### Robinson spaces (`src/robinson.jl`)

Dissimilarities are square matrices, possibly asymmetric; entries may be
`missing` (the relation is then undecided).

| Function | Purpose |
|---|---|
| `random_robinson(n, maxinc, rng)` | random integer Robinson dissimilarity, compatible with 1 < 2 < … < n |
| `random_robinson_directed(n, maxinc, rng)` | random asymmetric one: independent Robinson upper (forward) and lower (backward) parts |
| `is_compatible(order, D)` | x < y < z ⇒ d(x, z) ≥ max(d(x, y), d(y, z)) and, if D is asymmetric, d(z, x) ≥ max(d(z, y), d(y, x)); with missing entries, each inequality is checked when both of its entries are known |
| `proximity_order(p, D, rng)` | a p-proximity order |
| `side_relation(p, D, x, y)` | `:same`, `:opposite` or `:undecided`, from the paths x → p → y and y → p → x (one test when D is symmetric) |
| `tripartition(p, q, u, D)` | tripartition algorithm (corrected version) |
| `compatible_ordering(p, U, D; choices)` | compatible ordering and number of free pivots; each side is kept sorted by rank in ⪯, which must break distance ties according to a compatible order |
| `repairable(p, U, D, k)` | whether some orientation of the `k` free pivots gives a compatible order |
| `draft_tripartition`, `draft_compatible_ordering` | versions from the first draft of the paper |

### Rank correction in `compatible_ordering`

The p-proximity order ⪯ (the argument `U`) lists the elements by
non-decreasing distance to p, and must break distance ties according to a
Robinson compatible order.

`compatible_ordering` builds the two sides L and R of p. Each side is kept
sorted by decreasing rank in ⪯, farthest from p first. When the tripartition
cannot decide the side of an element x relative to the pivot
(`side_relation` returns `:undecided`, after a tie or a missing distance), x is placed
later, by a subsequent pivot, and is then inserted at its rank in ⪯.

Earlier versions appended such an element after the elements already on its
side. When entries are missing, it could then end up nearer to p than
elements that are actually closer, and no orientation of the free pivots gave
a compatible order. Smallest example (p = 1, ⪯ = [2, 3, 4], d(3, 4) missing):

```julia
D = Matrix{Union{Int,Missing}}([0 1 4 5; 1 0 2 4; 4 2 0 0; 5 4 0 0])
D[3, 4] = D[4, 3] = missing
order, k = compatible_ordering(1, [2, 3, 4], D)  # ([1, 2, 3, 4], 1)
is_compatible(order, D)                          # true
```

Appending gave `[1, 3, 2, 4]`, which is not compatible because
d(1, 2) = 1 < d(1, 3) = 4.

On random Robinson dissimilarities with 10 % to 50 % missing entries, some
orientation of the free pivots now always gives a compatible order (8000 of
8000 instances), against 1542 to 1779 of 2000 per rate before. Without missing
entries both versions always succeed, but the default orientation (no
`choices`) is compatible slightly less often than before (1972 against 1990 of
2000), so the output of `compatible_ordering` may differ on some instances.
The scripts and full results are in [`experiments/`](experiments/README.md).

## Main results

Statements of the paper and the experiments that check them (brute force on
small random instances; details in [`experiments/README.md`](experiments/README.md)).

| Result | Paper | Experiment |
|---|---|---|
| The p-proximity orders of a compatible order `<` are the basic words of an antimatroid: the intervals of `<` containing p and closed downwards for d(p, ·). The union over all compatible orders is not an antimatroid (4-point counterexample). | `prop:proximityantimatroid` | `greedoid_properties.jl` |
| Orienting the free pivots by a compatible order `<` returns `<` itself, in O(\|E\|²) time; hence some orientation always works. | `lem:tripartition`, `prop:compatibleOrdering`, `cor:freepivots` | `sorted_insertion.jl` |
| For ⪯ sorted by d(p, ·), the compatible outputs over all orientations of the free pivots are exactly the orders compatible with the known entries having ⪯ as p-proximity order, each from a single orientation. | `prop:freepivotsenumeration` | `free_pivot_separation.jl` |
| Asymmetric dissimilarities: directed side relation; an order is compatible iff all out- and in-balls are intervals, hence a PQ-tree. Symmetrizing does not work: the upper and lower triangular parts may lose every compatible order, max and min may accept a non-Robinson dissimilarity. | `lem:siderelationdirected`, `prop:directedballs`, `rem:undirected` | `asymmetric.jl`, `pq_representability.jl` |
| Missing entries: the compatible orders are not a single PQ-tree in general, but a union of few PQ-trees, one per completion class (1.1 to 1.4 on average, at most 4, for 1 to 3 missing entries). | section 9.4 | `pq_representability.jl`, `free_pivots_pq.jl` |
| Comparison with `sortByBipartition` of Carmona, Chepoi, Naves and Préa: with missing entries it needs the undecided status and insertion at rank of the tripartition, and then more arbitrary choices. | section 9.3 | `ccnp_bipartition.jl`, `missing_vs_ccnp.jl` |
| SFS sweeps from p give p-proximity orders when ties are broken by proximity to p in a compatible order (the interior-point form of the SFS+ rule), not with missing entries read as zero similarities. | section 9.5 | `sfs_sweeps.jl` |

Asymmetric example (p = 3; the tests through p decide the sides):

```julia
D = [0 2 2 3 4; 1 0 2 3 4; 2 1 0 2 4; 3 3 1 0 1; 4 4 3 2 0]
side_relation(3, D, 1, 5)                          # :opposite
side_relation(3, D, 4, 5)                          # :same
order, k = compatible_ordering(3, [2, 4, 1, 5], D) # ([1, 2, 3, 4, 5], 1)
is_compatible(order, D)                            # true
is_compatible([1, 2, 4, 3, 5], D)                  # false
```

## Example

```julia
using Antimatroid, Random
rng = MersenneTwister(42)

# Searches in a random graph on 5 vertices
A  = random_graph(5, 0.6, rng)
σs = search_orderings(A, :LBFS, 1)
length(σs)                               # 6
traces_condition(first(σs), A, :LBFS)    # true

# Node search defines an antimatroid
W = nodesearch_basic_words(A, 1)
greedoid_violation(language(W), 5)       # nothing
union_closed(prefix_family(W))           # true

# Compatible ordering of a Robinson dissimilarity
D = random_robinson(6, 2, rng)
p = 3
U = proximity_order(p, D, rng)
order, k = compatible_ordering(p, U, D)  # ([1, 2, 3, 4, 5, 6], 1)
is_compatible(order, D)                  # true
```

## Tests

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

The suite (`test/runtests.jl`) checks, on random instances with fixed seeds:

- that `fourpoint` and `traces_condition` agree;
- that node search on a connected graph gives a greedoid language whose
  prefix family is closed under union;
- that `compatible_ordering` returns a permutation and that `repairable`
  always holds on random Robinson dissimilarities, with or without missing
  entries (as `cor:freepivots` states);
- that `is_compatible` checks each inequality whose two entries are known, and
  that the example above is handled by the rank correction;
- on asymmetric dissimilarities, that every side relation decided by
  `side_relation` agrees with the compatible order, that `is_compatible` checks
  the backward inequalities, and that `repairable` always holds.
