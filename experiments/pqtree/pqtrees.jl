# PQ-trees of Robinson dissimilarities through the PC-tree library (pq_tree).
# Included by the scripts of experiments/pqtree; needs the environment
#   julia --project=experiments/pqtree
# (see experiments/README.md).
#
# The compatible orders of a complete dissimilarity are the orders in which
# every ball is an interval (Mirkin and Rodin 1984; out- and in-balls for an
# asymmetric one, prop:directedballs): they are the orders of the PQ-tree
# obtained by making each ball consecutive. With missing entries, the orders
# admitting a compatible completion are the union, over the completion
# classes, of such PQ-trees (section sec:pqtrees of the paper).

using Antimatroid, pq_tree, Random

setVerbose(false)

knownsymmetric(D) = all(isequal(D[i, j], D[j, i]) for i in axes(D, 1), j in axes(D, 2))

"""
    balls(D)

The balls {y : d(x,y) ≤ r} for each x and each value r of row x, and the
in-balls {y : d(y,x) ≤ r} when `D` is asymmetric; only those with 2 to n-1
elements constrain the order. `D` must be complete.
"""
function balls(D)
    n = size(D, 1)
    B = Set{Vector{Int}}()
    for x in 1:n, r in unique(D[x, :])
        S = [y for y in 1:n if D[x, y] <= r]
        2 <= length(S) < n && push!(B, S)
    end
    if !knownsymmetric(D)
        for x in 1:n, r in unique(D[:, x])
            S = [y for y in 1:n if D[y, x] <= r]
            2 <= length(S) < n && push!(B, S)
        end
    end
    return collect(B)
end

"""
    ball_tree(D)

PQ-tree whose orders are the compatible orders of the complete dissimilarity
`D`, or `nothing` when `D` has no compatible order (not Robinson).
"""
function ball_tree(D)
    t = PQTree(size(D, 1))
    for S in balls(D)
        makeConsecutive(t, vec32(S)) || return nothing
    end
    return t
end

"""
    completion_values(D)

One representative of each class of values for a missing entry: each known
value, a value strictly between two consecutive known values, and one below
all of them (only comparisons with the known values matter).
"""
function completion_values(D)
    known = sort(unique(collect(skipmissing(D))))
    return sort(unique(vcat(Float64.(known), known[1:end-1] .+ diff(known) ./ 2,
                            [known[1] - 1, known[end] + 1])))
end

"""
    missing_cells(D)

The missing entries to complete: pairs i < j when the known part of `D` is
symmetric (completed symmetrically), all cells (i, j), i ≠ j, otherwise.
"""
missing_cells(D) = knownsymmetric(D) ?
    [(i, j) for i in axes(D, 1) for j in axes(D, 2) if i < j && ismissing(D[i, j])] :
    [(i, j) for i in axes(D, 1) for j in axes(D, 2) if i != j && ismissing(D[i, j])]

"""
    completions(D)

Iterator over the completions of `D`, one per combination of completion
values for its missing cells.
"""
function completions(D)
    n = size(D, 1); cells = missing_cells(D); sym = knownsymmetric(D)
    vals = completion_values(D)
    base = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        base[i, j] = ismissing(D[i, j]) ? NaN : D[i, j]
    end
    return (begin
                E = copy(base)
                for ((i, j), v) in zip(cells, vs)
                    E[i, j] = v
                    sym && (E[j, i] = v)
                end
                E
            end for vs in Iterators.product(ntuple(_ -> vals, length(cells))...))
end

"""
    completion_union(D)

The maximal PQ-trees among those of the completions of `D` having a compatible
order: their union is the set of the orders admitting a compatible completion.
Equal trees are merged (`sametree`), included ones dropped (`issubtree`).
"""
function completion_union(D)
    trees = Dict{String, Any}()
    for E in completions(D)
        t = ball_tree(E)
        t === nothing || get!(trees, String(canonicalID(t)), t)
    end
    ts = collect(values(trees))
    return [t for t in ts if !any(u -> u !== t && issubtree(t, u), ts)]
end

"""
    frontier(t)

The set of the orders of `t` (enumeration: small trees only).
"""
frontier(t) = Set(Vector{Int}(p) for p in t)

"""
    incomplete_robinson(n, holes, rng; directed = false, avoid = 0)

Random Robinson dissimilarity compatible with 1 < … < n, with `holes`
missing symmetric pairs (both directions) outside row and column `avoid`.
"""
function incomplete_robinson(n, holes, rng; directed = false, avoid = 0)
    D = Matrix{Union{Int, Missing}}(directed ? random_robinson_directed(n, rand(rng, 1:3), rng) :
                                               random_robinson(n, rand(rng, 1:3), rng))
    pairs = shuffle(rng, [(i, j) for i in 1:n for j in i+1:n if i != avoid && j != avoid])
    for (i, j) in pairs[1:min(holes, length(pairs))]
        D[i, j] = D[j, i] = missing
    end
    return D
end
