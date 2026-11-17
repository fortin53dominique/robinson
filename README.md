# Antimatroid.jl

Julia companion package to the draft `lexfs_greedoid.tex` (D. Fortin):
graph searches, four points conditions, antimatroids, and the tripartition
and compatible ordering algorithms for Robinson spaces.

All functions work by exhaustive enumeration: they are meant for checking
statements on small instances (about ten vertices at most), not for
processing large graphs.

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

Dissimilarities are square matrices; entries may be `missing` (the relation
is then undecided).

| Function | Purpose |
|---|---|
| `random_robinson(n, maxinc, rng)` | random integer Robinson dissimilarity, compatible with 1 < 2 < … < n |
| `is_compatible(order, D)` | x < y < z ⇒ d(x, z) ≥ max(d(x, y), d(y, z)), on the known entries only |
| `proximity_order(p, D, rng)` | a p-proximity order |
| `side_relation(p, D, x, y)` | `:same`, `:opposite` or `:undecided` |
| `tripartition(p, q, u, D)` | tripartition algorithm (corrected version) |
| `compatible_ordering(p, U, D; choices)` | compatible ordering and number of free pivots; each side is kept sorted by rank in ⪯, which must break distance ties according to a compatible order |
| `repairable(p, U, D, k)` | whether some orientation of the `k` free pivots gives a compatible order |
| `draft_tripartition`, `draft_compatible_ordering` | versions from the first draft of the paper |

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
  always holds on random Robinson dissimilarities (which supports the
  free pivots conjecture without proving it).
