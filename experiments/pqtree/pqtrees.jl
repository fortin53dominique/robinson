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

# ---------------------------------------------------------------- generators

"""
    random_robinson_plateau(n, rng; p0 = 0.6, maxinc = 2)

Random integer Robinson dissimilarity compatible with 1 < … < n, with plateaus:
each entry exceeds the larger of its two inner neighbours by 0 with
probability `p0` (also between consecutive elements), so that the PQ-tree has
P-nodes and many compatible orders.
"""
function random_robinson_plateau(n, rng; p0 = 0.6, maxinc = 2)
    D = zeros(Int, n, n)
    for k in 1:n-1, i in 1:n-k
        j = i + k
        base = k > 1 ? max(D[i, j-1], D[i+1, j]) : 1
        D[i, j] = D[j, i] = base + (rand(rng) < p0 ? 0 : rand(rng, 1:maxinc))
    end
    return D
end

"""
    random_ultrametric(n, rng; maxchildren = 4)

Random integer ultrametric on 1:n from a hierarchy of nested intervals: the
distance of two elements is the height of the smallest interval containing
both. It is Robinson for 1 < … < n, and its PQ-tree has one P-node per
cluster of the hierarchy, hence an exponential number of compatible orders.
"""
function random_ultrametric(n, rng; maxchildren = 4)
    D = zeros(Int, n, n)
    function split!(lo, hi, h)
        hi > lo || return
        k = rand(rng, 2:min(maxchildren, hi - lo + 1))
        cuts = sort(randperm(rng, hi - lo)[1:k-1]) .+ (lo - 1)
        first = [lo; cuts .+ 1]; last = [cuts; hi]
        for a in 1:k, b in 1:k
            a == b || (D[first[a]:last[a], first[b]:last[b]] .= h)
        end
        for a in 1:k
            split!(first[a], last[a], h - rand(rng, 1:2))
        end
    end
    split!(1, n, 2n)
    return D
end

"""
    random_dissimilarity(kind, n, rng)

Robinson dissimilarity compatible with 1 < … < n of the given kind:
`:robinson` (`random_robinson`, almost always a single order and its
reversal), `:plateau`, `:ultrametric`, or `:directed` (asymmetric).
"""
function random_dissimilarity(kind, n, rng)
    kind == :robinson && return random_robinson(n, rand(rng, 1:3), rng)
    kind == :plateau && return random_robinson_plateau(n, rng)
    kind == :ultrametric && return random_ultrametric(n, rng)
    kind == :directed && return random_robinson_directed(n, rand(rng, 1:2), rng)
    error("unknown kind $kind")
end

"""
    incomplete_robinson(n, holes, rng; kind = :plateau, avoid = 0)

Random Robinson dissimilarity of the given kind with `holes` missing pairs
(both directions), outside row and column `avoid`. Pairs may share an element.
"""
function incomplete_robinson(n, holes, rng; kind = :plateau, avoid = 0)
    D = Matrix{Union{Int, Missing}}(random_dissimilarity(kind, n, rng))
    pairs = shuffle(rng, [(i, j) for i in 1:n for j in i+1:n if i != avoid && j != avoid])
    for (i, j) in pairs[1:min(holes, length(pairs))]
        D[i, j] = D[j, i] = missing
    end
    return D
end

# ---------------------------------------------------------- complete case

"""
    row_balls(E, x; incoming = false)

The balls {y : E[x,y] ≤ r} (or {y : E[y,x] ≤ r} if `incoming`) with 2 to n-1
elements, for the values r of row (column) x.
"""
function row_balls(E, x; incoming = false)
    n = size(E, 1)
    v = incoming ? E[:, x] : E[x, :]
    B = Vector{Vector{Int}}()
    for r in unique(v)
        S = [y for y in 1:n if v[y] <= r]
        2 <= length(S) < n && push!(B, S)
    end
    return B
end

"""
    balls(D)

The out-balls of all rows and, when `D` is asymmetric, the in-balls of all
columns. `D` must be complete.
"""
function balls(D)
    n = size(D, 1)
    B = Set{Vector{Int}}()
    for x in 1:n
        union!(B, row_balls(D, x))
        knownsymmetric(D) || union!(B, row_balls(D, x; incoming = true))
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

# --------------------------------------------------------- missing entries

"""
    missing_variables(D)

The unknown values of `D`, each as the list of the cells it fills: a pair
{(i,j), (j,i)} when the known part of `D` is symmetric, a single cell otherwise.
"""
function missing_variables(D)
    n = size(D, 1)
    if knownsymmetric(D)
        return [[(i, j), (j, i)] for i in 1:n for j in i+1:n if ismissing(D[i, j])]
    end
    return [[(i, j)] for i in 1:n for j in 1:n if i != j && ismissing(D[i, j])]
end

"""
    candidate_values(D, vars, v)

Exact representatives of the values of the unknown `vars[v]`. Every
inequality of compatibility involves two entries of a same row or column, so
an unknown only needs to be compared with the known entries of the rows and
columns of its component (unknowns linked by a shared element) and with the
other unknowns of the component: the known values of these rows and columns,
and, in each gap between them and beyond, as many points as the component has
unknowns, represent every way of comparing the unknowns with them and with
each other.
"""
function candidate_values(D, vars, v)
    idx(w) = Set(i for c in vars[w] for i in c)
    comp = Set([v]); grew = true
    while grew
        grew = false
        for w in eachindex(vars)
            if !(w in comp) && any(!isempty(intersect(idx(w), idx(u))) for u in comp)
                push!(comp, w); grew = true
            end
        end
    end
    rows = union((idx(w) for w in comp)...)
    known = sort(unique(Float64[D[x, y] for x in rows for y in axes(D, 2) if !ismissing(D[x, y])] ∪
                        Float64[D[y, x] for x in rows for y in axes(D, 1) if !ismissing(D[y, x])]))
    b = length(comp)
    edges = [known[1] - 1; known; known[end] + 1]
    gaps = [edges[g] + (edges[g+1] - edges[g]) * s / (b + 1) for g in 1:length(edges)-1 for s in 1:b]
    return sort(unique([known; gaps]))
end

"""
    completion_union(D; stats = nothing)

The maximal PQ-trees of the completion classes of `D`: their union is the set
of the orders admitting a compatible completion. The unknowns are assigned
one after the other among their `candidate_values`; the balls of a row (or
column) are added as soon as it is complete, so that a branch stops as soon as
its PQ-tree becomes empty, and equal trees are merged (`sametree`), included
ones dropped (`issubtree`). If `stats` is a `Dict`, the number of branches
explored and the size of the full product of candidates are recorded.
"""
function completion_union(D; stats = nothing)
    n = size(D, 1); sym = knownsymmetric(D)
    vars = missing_variables(D)
    if stats !== nothing
        stats[:branches] = 0; stats[:product] = big(1)
    end
    E = [ismissing(D[i, j]) ? NaN : Float64(D[i, j]) for i in 1:n, j in 1:n]
    nv = length(vars)
    # last unknown completing each row (out-balls) and each column (in-balls)
    lastrow = zeros(Int, n); lastcol = zeros(Int, n)
    for (k, cells) in enumerate(vars), (i, j) in cells
        lastrow[i] = max(lastrow[i], k); lastcol[j] = max(lastcol[j], k)
    end
    base = PQTree(n)
    for x in 1:n
        for S in (lastrow[x] == 0 ? row_balls(E, x) : Vector{Int}[])
            makeConsecutive(base, vec32(S)) || return []
        end
        if !sym && lastcol[x] == 0
            for S in row_balls(E, x; incoming = true)
                makeConsecutive(base, vec32(S)) || return []
            end
        end
    end
    cands = [candidate_values(D, vars, v) for v in 1:nv]
    trees = Dict{String, Any}(); branches = Ref(0)
    function explore(k, t)
        if k > nv
            get!(trees, String(canonicalID(t)), t)
            return
        end
        for a in cands[k]
            branches[] += 1
            for (i, j) in vars[k]; E[i, j] = a; end
            c = copy(t); ok = true
            for x in 1:n
                ok || break
                if lastrow[x] == k
                    ok = all(S -> makeConsecutive(c, vec32(S)), row_balls(E, x))
                end
                if ok && !sym && lastcol[x] == k
                    ok = all(S -> makeConsecutive(c, vec32(S)), row_balls(E, x; incoming = true))
                end
            end
            ok && explore(k + 1, c)
        end
        for (i, j) in vars[k]; E[i, j] = NaN; end
    end
    explore(1, base)
    if stats !== nothing
        stats[:branches] = branches[]
        stats[:product] = prod(big(length(c)) for c in cands; init = big(1))
    end
    ts = collect(values(trees))
    return [t for t in ts if !any(u -> u !== t && issubtree(t, u), ts)]
end

"""
    completable(order, D)

Whether `order` admits a compatible completion of `D`, decided without
completing: the inequalities of compatibility d(x,z) ≥ d(x,y), d(x,z) ≥ d(y,z)
(and backwards) form a system of non-strict inequalities between entries,
which has a solution iff no chain of them forces a known value to be at least
a larger known value. Independent of `completion_union`, for the tests.
"""
function completable(order, D)
    n = size(D, 1); sym = knownsymmetric(D)
    id(i, j) = sym && i > j ? (j, i) : (i, j)
    geq = Dict{Tuple{Int, Int}, Vector{Tuple{Int, Int}}}()
    add(u, w) = push!(get!(geq, id(u...), Tuple{Int, Int}[]), id(w...))
    for a in 1:n, b in a+1:n, c in b+1:n
        x, y, z = order[a], order[b], order[c]
        add((x, z), (x, y)); add((x, z), (y, z))
        add((z, x), (z, y)); add((z, x), (y, x))
    end
    val(c) = D[c[1], c[2]]
    for s in keys(geq)
        ismissing(val(s)) && continue
        seen = Set([s]); stack = [s]
        while !isempty(stack)
            u = pop!(stack)
            for w in get(geq, u, Tuple{Int, Int}[])
                w in seen && continue
                push!(seen, w); push!(stack, w)
                !ismissing(val(w)) && val(w) > val(s) && return false
            end
        end
    end
    return true
end

"""
    frontier(t)

The set of the orders of `t` (enumeration: small trees only).
"""
frontier(t) = Set(Vector{Int}(p) for p in t)
