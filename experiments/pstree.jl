# Prototype of a PSTree: a PC-tree extended with S-nodes (sector nodes) that
# keep the tripartition left / right / undecided of the elements around a
# pivot p, for Robinson dissimilarities with missing entries.
#
# S-node of pivot p (row p complete):
#   - its children are sectors; a sector is a set of elements whose sides are
#     tied by the decided side relation (Lemma `lem:siderelation`), with a
#     parity: same side or opposite sides (union-find with parity), so that a
#     sector is flipped as a whole; an undecided element is a one-element
#     sector;
#   - the order read on its frontier puts each element on the side given by
#     its sector's orientation and merges each side by rank: d(p,·) non
#     decreasing away from p, elements of equal d(p,·) on the same side
#     being free (tie groups);
#   - an S-node with a single sector and no tie group is a C-node.
# Rows are inserted one at a time: inserting row q adds the side relations
# of q with every other element (q as a pivot of the tripartition), merging
# sectors; an odd cycle proves that D is not Robinson.
#
# Over-approximation: besides the sectors, the PSTree only keeps the
# constraints a PC-tree can represent, the balls of the complete rows, which
# must be intervals. Its frontier therefore contains every compatible order
# and possibly others, to be checked at the end (at most 2^(sectors - 1)
# orientations).
#
# Used by experiments/pstree_experiment.jl.

using Antimatroid

mutable struct PSTree
    p::Int
    n::Int
    parent::Vector{Int}
    parity::Vector{Int}       # side of x relative to parent[x]: 0 same, 1 opposite
    inserted::Vector{Int}     # rows inserted so far
    contradiction::Bool
end

PSTree(p::Int, n::Int) = PSTree(p, n, collect(1:n), zeros(Int, n), Int[], false)

"""Root of x and side of x relative to its root (path compression)."""
function find!(T::PSTree, x::Int)
    T.parent[x] == x && return x, 0
    r, s = find!(T, T.parent[x])
    T.parity[x] = xor(T.parity[x], s)
    T.parent[x] = r
    return r, T.parity[x]
end

"""Ties x and y with parity `rel` (0 same side, 1 opposite); false if this
contradicts the sectors already built."""
function union!(T::PSTree, x::Int, y::Int, rel::Int)
    rx, sx = find!(T, x); ry, sy = find!(T, y)
    rx == ry && return xor(sx, sy) == rel
    T.parent[ry] = rx
    T.parity[ry] = xor(xor(sx, sy), rel)
    return true
end

"""Inserts row q: side relations of q with every other element w.r.t. p."""
function insert_row!(T::PSTree, q::Int, D::AbstractMatrix)
    q == T.p && return T
    for x in 1:T.n
        (x == T.p || x == q) && continue
        t = side_relation(T.p, D, q, x)
        t == :undecided && continue
        union!(T, q, x, t == :same ? 0 : 1) || (T.contradiction = true)
    end
    push!(T.inserted, q)
    return T
end

"""Sectors: root => [(x, side of x relative to the root)]."""
function sectors(T::PSTree)
    S = Dict{Int, Vector{Tuple{Int,Int}}}()
    for x in 1:T.n
        x == T.p && continue
        r, s = find!(T, x)
        push!(get!(S, r, Tuple{Int,Int}[]), (x, s))
    end
    return S
end

perms(v) = length(v) <= 1 ? [copy(v)] : [[x; q] for x in v for q in perms(setdiff(v, [x]))]

"""Orders of one side, nearest to p first: by d(p,·), each tie group in any order."""
function side_orders(side::Vector{Int}, d)
    groups = [sort([x for x in side if d[x] == v]) for v in sort(unique(d[x] for x in side))]
    out = [Int[]]
    for g in groups
        out = [[o; π] for o in out for π in perms(g)]
    end
    return out
end

"""Whether every ball of every complete row is an interval of σ."""
function balls_ok(σ, D, rows)
    n = length(σ)
    for q in rows, i in 1:n, k in i+2:n
        m = max(D[q, σ[i]], D[q, σ[k]])
        for j in i+1:k-1
            D[q, σ[j]] > m && return false
        end
    end
    return true
end

canon(σ) = min(σ, reverse(σ))

"""Frontier of the PSTree, up to reversal: orientations of the sectors
(the first one fixed), merge by rank on each side, tie groups free, then the
balls of the complete rows (`balls = false` to skip them). Also returns the
number of sectors and the number of orientations kept."""
function frontier(T::PSTree, D::AbstractMatrix; balls::Bool = true)
    p = T.p; d = [x == p ? 0 : D[p, x] for x in 1:T.n]
    S = collect(values(sectors(T)))
    complete = [q for q in 1:T.n if all(!ismissing, D[q, :])]
    F = Set{Vector{Int}}(); kept = 0
    for bits in 0:(2^(length(S) - 1) - 1)
        L = Int[]; R = Int[]
        for (i, sec) in enumerate(S)
            o = i == 1 ? 0 : (bits >> (i - 2)) & 1
            for (x, s) in sec
                xor(s, o) == 0 ? push!(R, x) : push!(L, x)
            end
        end
        any_kept = false
        for l in side_orders(L, d), r in side_orders(R, d)
            σ = [reverse(l); p; r]
            (!balls || balls_ok(σ, D, complete)) || continue
            push!(F, canon(σ)); any_kept = true
        end
        kept += any_kept
    end
    return F, length(S), kept
end

"""Exact set of compatible orders, up to reversal (brute force)."""
compatible_set(D) = Set(canon(σ) for σ in perms(collect(1:size(D, 1))) if is_compatible(σ, D))

# --- Normalization ------------------------------------------------------------
#
# Layers: layer(x) = rank of d(p,x) among the distinct values of row p.
# Span of a sector: [lowest layer, highest layer] of its elements. Sectors
# whose spans overlap (sharing a layer counts) interact through the merge by
# rank; they form a cluster. The spans of the clusters are disjoint, so the
# clusters are nested around p, the nearest one innermost.
#
# Rules, applied from p outwards (the inner block being p, then the node
# built for the previous cluster):
#  (N1) a cluster made of a single sector is a C-node
#       [G(L,h) … G(L,l), inner, G(R,l) … G(R,h)], G(side,i) being the
#       elements of the sector on that side in layer i, a P-node if there are
#       several of them (a leaf otherwise), empty groups omitted;
#  (N2) a cluster of one-element sectors all in one layer is a P-node
#       (inner, x₁, …, x_k);
#  (N3) any other cluster stays an S-node (inner; its sectors);
#  (N5) a one-element sector {y} adjacent to the inner block in every order of
#       the S-node compatible with the balls of the complete rows joins the
#       inner block: P-node (inner, y), the other sectors being clustered again;
#  (N6) a one-element sector {y} at an end of the S-node's block in every such
#       order goes outside: P-node (rest, y);
#  (N4) before N1–N3: two sectors of a cluster whose relative orientation is
#       the same in every orientation keeping an order compatible with the
#       balls of the complete rows are merged with that parity (orientation
#       inferred from the balls); repeated until no change.
# A one-child or two-child C-node is printed as it is (a two-child C-node is
# also a two-child P-node).

struct PSNode
    kind::Symbol                    # :leaf, :P, :C, :S
    leaf::Int
    children::Vector{PSNode}        # P, C: children; S: [inner]
    elems::Vector{NTuple{3,Int}}    # S: (x, sector id, side relative to sector)
end
PSNode(x::Int) = PSNode(:leaf, x, PSNode[], NTuple{3,Int}[])
PSNode(kind::Symbol, ch::Vector{PSNode}) = PSNode(kind, 0, ch, NTuple{3,Int}[])

layers(T::PSTree, D) = (vals = sort(unique(D[T.p, x] for x in 1:T.n if x != T.p));
    Dict(x => searchsortedfirst(vals, D[T.p, x]) for x in 1:T.n if x != T.p))

"""N4: merges sectors whose relative orientation is forced by the balls of the
complete rows. Returns the number of merges."""
function infer_orientations!(T::PSTree, D::AbstractMatrix)
    merges = 0
    while true
        S = sectors(T); roots = collect(keys(S)); length(roots) <= 1 && return merges
        p = T.p; d = [x == p ? 0 : D[p, x] for x in 1:T.n]
        complete = [q for q in 1:T.n if all(!ismissing, D[q, :])]
        seen = Set{Vector{Int}}()                   # orientation patterns kept
        for bits in 0:(2^(length(roots) - 1) - 1)
            o = [i == 1 ? 0 : (bits >> (i - 2)) & 1 for i in 1:length(roots)]
            L = Int[]; R = Int[]
            for (i, r) in enumerate(roots), (x, s) in S[r]
                xor(s, o[i]) == 0 ? push!(R, x) : push!(L, x)
            end
            if any(balls_ok([reverse(l); p; r], D, complete)
                   for l in side_orders(L, d) for r in side_orders(R, d))
                push!(seen, o)
            end
        end
        isempty(seen) && return merges              # no order at all: leave it
        found = false
        for i in 1:length(roots), j in i+1:length(roots)
            rel = unique(xor(o[i], o[j]) for o in seen)
            if length(rel) == 1
                union!(T, roots[i], roots[j], rel[1]); merges += 1; found = true
                break
            end
        end
        found || return merges
    end
end

"""Balls of the complete rows: {x : d(q,x) ≤ r} for each value r of row q."""
balls(D, complete) = [Set(x for x in axes(D, 1) if D[q, x] <= r)
                      for q in complete for r in unique(D[q, :])]

"""Closure of a family of consecutive sets under the overlap rule: for A and
B overlapping (neither contains the other, A ∩ B ≠ ∅), A ∩ B, A ∖ B, B ∖ A
and A ∪ B are consecutive too (the sets a PQ-tree represents)."""
function overlap_closure(F)
    C = Set(A for A in F if length(A) >= 2)
    while true
        new = Set{Set{Int}}()
        for A in C, B in C
            (isempty(intersect(A, B)) || issubset(A, B) || issubset(B, A)) && continue
            for X in (intersect(A, B), setdiff(A, B), union(A, B))
                (length(X) >= 2 && X ∉ C) && push!(new, X)
            end
        end
        isempty(new) && return C
        Base.union!(C, new)
    end
end

"""Local N4: parity constraints from each ball B of a complete row, one at a
time, no enumeration (λ = layer of d(p,·)).
 (A) p ∉ B: B lies on one side of p, so its elements are on the same side,
     and an element outside B whose layer is strictly between the lowest and
     the highest layer of B is on the other side;
 (B) p ∈ B: for x ∈ B and y ∉ B with λ(y) < λ(x), y would lie between p and
     x on the same side, so x and y are on opposite sides.
Returns the number of sector merges."""
function infer_local!(T::PSTree, D::AbstractMatrix)
    p = T.p; lay = layers(T, D)
    complete = [q for q in 1:T.n if all(!ismissing, D[q, :])]
    merges = 0
    tie!(x, y, rel) = (rx = find!(T, x)[1]; ry = find!(T, y)[1];
                       union!(T, x, y, rel) || (T.contradiction = true);
                       merges += (rx != ry))
    for B in balls(D, complete)
        X = [x for x in B if x != p]
        (isempty(X) || length(B) == T.n) && continue
        if p ∉ B                                                     # (A)
            lo, hi = extrema(lay[x] for x in X)
            for x in X[2:end]; tie!(X[1], x, 0); end
            for y in 1:T.n
                (y == p || y in B) && continue
                lo < lay[y] < hi && tie!(X[1], y, 1)
            end
        else                                                         # (B)
            for x in X, y in 1:T.n
                (y == p || y in B) && continue
                lay[y] < lay[x] && tie!(x, y, 1)
            end
        end
    end
    return merges
end

"""Normalized tree of the PSTree: rules N1–N3, and N5–N6 when `n5` is `true`
(decided on the orders of the S-node) or `:local` (local templates, one ball
at a time, no enumeration) (call
infer_orientations! first for N4)."""
function normalize(T::PSTree, D::AbstractMatrix; n5::Union{Bool,Symbol} = false)
    lay = layers(T, D); S = sectors(T)
    complete = [q for q in 1:T.n if all(!ismissing, D[q, :])]
    secs = [S[r] for r in keys(S)]
    return build_clusters(PSNode(T.p), secs, lay, D, complete, n5)
end

"""Clusters the sectors around `inner` and builds them from the inside out."""
function build_clusters(inner, secs, lay, D, complete, n5)
    span(sec) = (minimum(lay[x] for (x, _) in sec), maximum(lay[x] for (x, _) in sec))
    secs = sort(secs; by = span)
    clusters = Vector{Vector{Vector{Tuple{Int,Int}}}}(); hi = -1
    for sec in secs
        lo, h = span(sec)
        if isempty(clusters) || lo > hi
            push!(clusters, [sec]); hi = h
        else
            push!(clusters[end], sec); hi = max(hi, h)
        end
    end
    for (j, cl) in enumerate(clusters)
        inner = build_cluster(inner, cl, lay, D, complete, n5)
    end
    return inner
end

function build_cluster(inner, cl, lay, D, complete, n5)
    if length(cl) == 1                                               # N1
        sec = cl[1]
        grp(side, i) = [x for (x, s) in sec if s == side && lay[x] == i]
        ls = sort(unique(lay[x] for (x, _) in sec))
        mk(g) = length(g) == 1 ? PSNode(g[1]) : PSNode(:P, PSNode.(g))
        left = [mk(grp(1, i)) for i in reverse(ls) if !isempty(grp(1, i))]
        right = [mk(grp(0, i)) for i in ls if !isempty(grp(0, i))]
        return PSNode(:C, [left; inner; right])
    elseif all(length(sec) == 1 for sec in cl) &&
           length(unique(lay[sec[1][1]] for sec in cl)) == 1         # N2
        return PSNode(:P, [inner; [PSNode(sec[1][1]) for sec in cl]])
    end
    v = PSNode(:S, 0, [inner], [(x, i, s) for (i, sec) in enumerate(cl) for (x, s) in sec])
    n5 === false && return v                                         # N3
    if n5 === :local
        # Templates N5 and N6: I ∪ {y}, or all leaves but y, is a consecutive
        # set implied by the balls of the complete rows restricted to the
        # leaves of the S-node (closure under overlap, as in a PQ-tree).
        I = Set(leaves(inner)); Lv = Set(leaves(v))
        C = overlap_closure([intersect(B, Lv) for B in balls(D, complete)])
        for i in singletons_by_label(cl)
            y = cl[i][1][1]
            rest = [c for (j, c) in enumerate(cl) if j != i]
            if union(I, Set(y)) in C
                return build_clusters(PSNode(:P, [inner, PSNode(y)]), rest, lay, D, complete, n5)
            end
        end
        for i in singletons_by_label(cl)
            sec = cl[i]
            y = sec[1][1]
            rest = [c for (j, c) in enumerate(cl) if j != i]
            if setdiff(Lv, Set(y)) in C
                return PSNode(:P, [build_clusters(inner, rest, lay, D, complete, n5), PSNode(y)])
            end
        end
        return v                                                     # N3
    end
    # N5: a one-element sector {y} adjacent to the inner block in every order
    # of the S-node compatible with the balls joins the inner block (P-node).
    I = Set(leaves(inner))
    valid = [σ for σ in node_orders(v, lay) if balls_ok(σ, D, complete)]
    for i in singletons_by_label(cl)
        sec = cl[i]
        y = sec[1][1]
        if !isempty(valid) && all(adjacent_block(σ, I, y) for σ in valid)
            rest = [c for (j, c) in enumerate(cl) if j != i]
            return build_clusters(PSNode(:P, [inner, PSNode(y)]), rest, lay, D, complete, n5)
        end
    end
    # N6: a one-element sector {y} at an end of the S-node's block in every
    # such order is put outside it, in a P-node with the rest.
    for i in singletons_by_label(cl)
        sec = cl[i]
        y = sec[1][1]
        if !isempty(valid) && all(σ[1] == y || σ[end] == y for σ in valid)
            rest = [c for (j, c) in enumerate(cl) if j != i]
            return PSNode(:P, [build_clusters(inner, rest, lay, D, complete, n5), PSNode(y)])
        end
    end
    return v                                                         # N3
end

"""Indices of the one-element sectors of a cluster, by increasing element
(N5 and N6 try the smallest element first, so that the tree is deterministic)."""
singletons_by_label(cl) = sort([i for (i, sec) in enumerate(cl) if length(sec) == 1]; by = i -> cl[i][1][1])

"""Canonical form of a normalized tree, shared with the C++ PSTree: leaves by
label, P-node children sorted, C-node read in its smaller direction, S-node
sectors with their smallest element on side +, sectors sorted."""
function canonical(v::PSNode)
    v.kind == :leaf && return string(v.leaf)
    v.kind == :P && return "(" * join(sort(canonical.(v.children)), ",") * ")"
    if v.kind == :C
        a = canonical.(v.children)
        return "[" * min(join(a, ","), join(reverse(a), ",")) * "]"
    end
    secs = Dict{Int, Vector{Tuple{Int,Int}}}()
    for (x, i, s) in v.elems; push!(get!(secs, i, Tuple{Int,Int}[]), (x, s)); end
    strs = String[]
    for sec in values(secs)
        sort!(sec); f = sec[1][2]
        push!(strs, "{" * join([string(x, xor(s, f) == 0 ? "+" : "-") for (x, s) in sec], ",") * "}")
    end
    return "S{" * canonical(v.children[1]) * ";" * join(sort(strs), ",") * "}"
end

leaves(v::PSNode) = v.kind == :leaf ? [v.leaf] :
    [reduce(vcat, (leaves(c) for c in v.children); init = Int[]); [e[1] for e in v.elems]]

"""Whether the elements of I are consecutive in σ with y next to them."""
function adjacent_block(σ, I, y)
    pos = [i for (i, x) in enumerate(σ) if x in I]
    (maximum(pos) - minimum(pos) == length(pos) - 1) || return false
    py = findfirst(==(y), σ)
    return py == minimum(pos) - 1 || py == maximum(pos) + 1
end

"""Whether a set of orders (up to reversal) is the frontier of a PQ-tree: it
is the set of all orders in which its common intervals are intervals."""
function is_pq_frontier(F::Set{Vector{Int}}, n::Int)
    isempty(F) && return true
    isint(σ, A) = (pos = [i for (i, x) in enumerate(σ) if x in A];
                   maximum(pos) - minimum(pos) == length(pos) - 1)
    common = [A for m in 1:(2^n - 2) for A in (Set(x for x in 1:n if (m >> (x - 1)) & 1 == 1),)
              if 2 <= length(A) <= n - 1 && all(isint(σ, A) for σ in F)]
    G = Set(canon(σ) for σ in perms(collect(1:n)) if all(isint(σ, A) for A in common))
    return G == F
end

"""Frontier of a node: all its orders, in both directions."""
function node_orders(v::PSNode, lay)
    v.kind == :leaf && return [[v.leaf]]
    if v.kind == :P
        out = Vector{Vector{Int}}()
        for π in perms(collect(1:length(v.children)))
            acc = [Int[]]
            for c in π
                acc = [[a; o] for a in acc for o in node_orders(v.children[c], lay)]
            end
            append!(out, acc)
        end
        return out
    elseif v.kind == :C
        acc = [Int[]]
        for c in v.children
            acc = [[a; o] for a in acc for o in node_orders(c, lay)]
        end
        return [acc; reverse.(acc)]
    else                                                             # :S
        ids = unique(e[2] for e in v.elems); out = Vector{Vector{Int}}()
        for inn in node_orders(v.children[1], lay), bits in 0:(2^length(ids) - 1)
            L = Int[]; R = Int[]
            for (x, i, s) in v.elems
                o = (bits >> (findfirst(==(i), ids) - 1)) & 1
                xor(s, o) == 0 ? push!(R, x) : push!(L, x)
            end
            d = Dict(x => lay[x] for x in [L; R])
            for l in side_orders(L, d), r in side_orders(R, d)
                push!(out, [reverse(l); inn; r])
            end
        end
        return out
    end
end

count_kind(v::PSNode, k) = (v.kind == k) + sum((count_kind(c, k) for c in v.children); init = 0)

function show_node(v::PSNode)
    v.kind == :leaf && return string(v.leaf)
    v.kind == :P && return "(" * join(show_node.(v.children), " ") * ")"
    v.kind == :C && return "[" * join(show_node.(v.children), " ") * "]"
    secs = Dict{Int, Vector{String}}()
    for (x, i, s) in v.elems; push!(get!(secs, i, String[]), string(x, s == 0 ? "⁺" : "⁻")); end
    return "S{" * show_node(v.children[1]) * "; " *
           join(["{" * join(secs[i], ",") * "}" for i in sort(collect(keys(secs)))], " ") * "}"
end
