# Antimatroid.jl

Paquet Julia accompagnant le brouillon `lexfs_greedoid.tex` (D. Fortin) :
recherches de graphes, conditions des quatre points, antimatroïdes, et
algorithmes de tripartition et d'ordre compatible pour les espaces de Robinson.

Toutes les fonctions procèdent par énumération exhaustive : elles servent à
vérifier des énoncés sur de petites instances (une dizaine de sommets au plus),
pas à traiter de grands graphes.

## Installation

Julia 1.6 ou plus récent ; seule dépendance : la bibliothèque standard `Random`.

```julia
using Pkg
Pkg.add(url = "https://github.com/fortin53dominique/robinson")
```

Ou, depuis une copie locale du dépôt :

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Contenu

### Utilitaires (`src/combinatorics.jl`)

| Fonction | Rôle |
|---|---|
| `allperms(v)` | toutes les permutations d'un vecteur |
| `random_graph(n, p, rng)` | matrice d'adjacence d'un graphe aléatoire G(n, p) |
| `is_connected_subset(A, S)` | connexité du sous-graphe induit par `S` |

### Recherches et antimatroïdes (`src/searches.jl`)

Les conditions des quatre points (Corneil et Krueger, 2008) sont écrites avec
le prédicat ternaire `i ? k : l` de Fortin (2017) : (v_i, v_k) est une arête et
(v_i, v_l) n'en est pas une.

| Fonction | Rôle |
|---|---|
| `SEARCHES` | `(:GS, :BFS, :DFS, :MNS, :LBFS, :LDFS)` |
| `fourpoint(σ, A, kind)` | l'ordre `σ` satisfait-il la condition des quatre points de `kind` ? |
| `traces_condition(σ, A, kind)` | reformulation par les traces (GS, MNS, LBFS, LDFS) |
| `search_orderings(A, kind, root)` | tous les ordres de recherche `kind` partant de `root` |
| `nodesearch_basic_words(A, root)` | mots basiques de l'antimatroïde de recherche de nœuds |
| `language(ords)` | clôture par préfixes d'un ensemble d'ordres |
| `greedoid_violation(L, n)` | `nothing`, ou un témoin si `L` n'est pas un langage de greedoïde |
| `prefix_family(ords)` | famille des ensembles sous-jacents aux préfixes |
| `union_closed(F)`, `greedoid_augmentation(F)` | stabilité par union, propriété d'augmentation |

### Espaces de Robinson (`src/robinson.jl`)

Les dissimilarités sont des matrices carrées ; les entrées peuvent valoir
`missing` (relation alors indécidée).

| Fonction | Rôle |
|---|---|
| `random_robinson(n, maxinc, rng)` | dissimilarité de Robinson entière aléatoire, compatible avec 1 < 2 < … < n |
| `is_compatible(order, D)` | x < y < z ⇒ d(x, z) ≥ max(d(x, y), d(y, z)) |
| `proximity_order(p, D, rng)` | un ordre de p-proximité |
| `side_relation(p, D, x, y)` | `:same`, `:opposite` ou `:undecided` |
| `tripartition(p, q, u, D)` | algorithme de tripartition (version corrigée) |
| `compatible_ordering(p, U, D; choices)` | ordre compatible et nombre de pivots libres |
| `repairable(p, U, D, k)` | une orientation des `k` pivots libres donne-t-elle un ordre compatible ? |
| `draft_tripartition`, `draft_compatible_ordering` | versions du premier brouillon de l'article |

## Exemple

```julia
using Antimatroid, Random
rng = MersenneTwister(42)

# Recherches dans un graphe aléatoire à 5 sommets
A  = random_graph(5, 0.6, rng)
σs = search_orderings(A, :LBFS, 1)
length(σs)                               # 6
traces_condition(first(σs), A, :LBFS)    # true

# La recherche de nœuds définit un antimatroïde
W = nodesearch_basic_words(A, 1)
greedoid_violation(language(W), 5)       # nothing
union_closed(prefix_family(W))           # true

# Ordre compatible d'une dissimilarité de Robinson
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

La suite (`test/runtests.jl`) vérifie sur des instances aléatoires à graines
fixes :

- l'équivalence entre `fourpoint` et `traces_condition` ;
- que la recherche de nœuds sur un graphe connexe donne un langage de
  greedoïde dont la famille des préfixes est stable par union ;
- que `compatible_ordering` renvoie une permutation et que `repairable` est
  toujours vrai sur des dissimilarités de Robinson aléatoires (ce qui soutient
  la conjecture sur les pivots libres sans la démontrer).
