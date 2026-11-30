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
using Random

"""Random integer ultrametric on 1:n from a hierarchy of nested intervals (as in
experiments/pqtree/pqtrees.jl): Robinson for 1 < … < n, with many ties."""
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
#  (N7) a cluster in a single layer whose sectors of several elements are each
#       on one side and consecutive is a P-node of the inner block, the
#       one-element sectors and a PQ-subtree per such sector (tried before N5);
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
time, no enumeration (λ = layer of d(p,·)). With `incomplete = true`, also from
the balls of the incomplete rows restricted to their known entries,
B = {z : d(q,z) known, d(q,z) ≤ r}: by the corner lemma (the known entries of
row q do not decrease away from q on each side, its maxima lying in the corners
farthest from the diagonal), B is an interval of the order restricted to the
known entries of row q, which contain p (row p is complete); templates A and B
then hold with y ranging over the elements of known d(q,y) only.
 (A) p ∉ B: B lies on one side of p, so its elements are on the same side,
     and an element outside B whose layer is strictly between the lowest and
     the highest layer of B is on the other side;
 (B) p ∈ B: for x ∈ B and y ∉ B with λ(y) < λ(x), y would lie between p and
     x on the same side, so x and y are on opposite sides.
Returns the number of sector merges."""
function infer_local!(T::PSTree, D::AbstractMatrix; incomplete::Bool = false)
    p = T.p; lay = layers(T, D)
    rows = incomplete ? collect(1:T.n) : [q for q in 1:T.n if all(!ismissing, D[q, :])]
    merges = 0
    tie!(x, y, rel) = (rx = find!(T, x)[1]; ry = find!(T, y)[1];
                       union!(T, x, y, rel) || (T.contradiction = true);
                       merges += (rx != ry))
    for q in rows
        K = Set(z for z in 1:T.n if !ismissing(D[q, z]))     # p ∈ K: row p is complete
        for r in unique(D[q, z] for z in K)
            B = Set(z for z in K if D[q, z] <= r)
            X = [x for x in B if x != p]
            (isempty(X) || B == K) && continue
            if p ∉ B                                                 # (A)
                lo, hi = extrema(lay[x] for x in X)
                for x in X[2:end]; tie!(X[1], x, 0); end
                for y in K
                    (y == p || y in B) && continue
                    lo < lay[y] < hi && tie!(X[1], y, 1)
                end
            else                                                     # (B)
                for x in X, y in K
                    (y == p || y in B) && continue
                    lay[y] < lay[x] && tie!(x, y, 1)
                end
            end
        end
    end
    return merges
end

"""Normalized tree of the PSTree: rules N1–N3, and N5–N7 when `n5` is `true`
(decided on the orders of the S-node), `:local` (local templates, one ball
at a time, no enumeration) or `:blocks` (local templates with the balls of the
rows complete on the leaves of each S-node, not only the complete rows) (call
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
    # N7: a cluster in a single layer whose sectors of several elements are each
    # on one side and consecutive (implied by the balls) is a P-node of the inner
    # block, the one-element sectors, and a PQ-subtree per such sector.
    Lv = Set(leaves(v))
    if length(unique(lay[x] for sec in cl for (x, _) in sec)) == 1 &&
       all(length(sec) == 1 || (length(unique(s for (_, s) in sec)) == 1 &&
                                consecutive_implied(Set(x for (x, _) in sec), Lv, inner, lay, D, complete, n5))
           for sec in cl)
        ch = [inner]
        for sec in cl
            X = sort([x for (x, _) in sec])
            push!(ch, length(X) == 1 ? PSNode(X[1]) : block_subtree(X, D, rows_on(D, X, complete, n5)))
        end
        return PSNode(:P, ch)
    end
    if n5 === :local || n5 === :blocks
        # Templates N5 and N6: I ∪ {y}, or all leaves but y, is a consecutive
        # set implied by the balls of the complete rows restricted to the
        # leaves of the S-node (closure under overlap, as in a PQ-tree);
        # with :blocks, the balls of the rows complete on these leaves.
        I = Set(leaves(inner)); Lv = Set(leaves(v))
        C = overlap_closure(block_balls(D, Lv, complete, n5))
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

"""Whether X is consecutive in every order: for `:local`, X is in the closure
under overlap of the balls restricted to the leaves Lv of the S-node; for
`true` (semantic), X is consecutive in every order of the S-node made of
`inner` and the elements of Lv that respects the balls."""
function consecutive_implied(X, Lv, inner, lay, D, complete, n5)
    if n5 === :local || n5 === :blocks
        return X in overlap_closure(block_balls(D, Lv, complete, n5))
    end
    isint(σ) = (pos = [i for (i, x) in enumerate(σ) if x in X];
                maximum(pos) - minimum(pos) == length(pos) - 1)
    return all(isint(σ) for σ in perms(collect(Lv)) if balls_ok(σ, D, complete))
end

"""Rows whose balls are used on the set S of leaves: the complete rows, or, with
`:blocks`, every row whose entries are known on all of S. S being an interval
of the order (the block of an S-node, or a sector made consecutive), the corner
lemma makes the balls of such a row, restricted to S, intervals of the order
restricted to S."""
rows_on(D, S, complete, n5) =
    n5 === :blocks ? [q for q in axes(D, 1) if all(!ismissing(D[q, z]) for z in S)] : complete

"""Balls of these rows restricted to S."""
block_balls(D, S, complete, n5) =
    [Set(z for z in S if D[q, z] <= r) for q in rows_on(D, S, complete, n5)
     for r in unique(D[q, z] for z in S)]

"""PQ-subtree of the orders of X that respect the balls restricted to X."""
function block_subtree(X, D, complete)
    F = [σ for σ in perms(X) if balls_ok(σ, D, complete)]
    return pq_node(F, X)
end

"""PQ-tree of a set F of orders of `elems` closed as a PQ frontier, by strong
intervals: the children of the root are its maximal proper strong intervals;
the root is a C-node if their quotient orders are one order and its reverse,
a P-node otherwise."""
function pq_node(F, elems)
    length(elems) == 1 && return PSNode(elems[1])
    isint(σ, A) = (pos = [i for (i, x) in enumerate(σ) if x in A];
                   maximum(pos) - minimum(pos) == length(pos) - 1)
    n = length(elems)
    common = [Set(elems[k] for k in 1:n if (m >> (k - 1)) & 1 == 1) for m in 1:(2^n - 2)]
    common = [A for A in common if length(A) >= 2 && all(isint(σ, A) for σ in F)]
    overl(A, B) = !isempty(intersect(A, B)) && !issubset(A, B) && !issubset(B, A)
    strong = [A for A in common if !any(overl(A, B) for B in common)]
    maximal = [A for A in strong if !any(A != B && issubset(A, B) for B in strong)]
    covered = reduce(union, maximal; init = Set{Int}())
    blocks = [maximal; [Set([x]) for x in elems if x ∉ covered]]
    blk(x) = findfirst(B -> x in B, blocks)
    quot = unique([unique(blk.(σ)) for σ in F])
    sub = [sort(collect(B)) for B in blocks]
    kids = [pq_node(unique([[x for x in σ if x in B] for σ in F]), b) for (B, b) in zip(blocks, sub)]
    if length(blocks) > 2 && length(quot) == 2
        return PSNode(:C, kids[quot[1]])
    end
    return PSNode(:P, kids)
end

"""Indices of the one-element sectors of a cluster, by increasing element
(N5 and N6 try the smallest element first, so that the tree is deterministic)."""
singletons_by_label(cl) = sort([i for (i, sec) in enumerate(cl) if length(sec) == 1]; by = i -> cl[i][1][1])

"""Canonical form of a normalized tree, shared with the C++ PSTree, written
(...) for a P-node, C[...] for a C-node and S{inner;{x+,...},...} for an
S-node: leaves by label, P-node children sorted (a node with two children is written as a
P-node), C-node read in its smaller direction, S-node
sectors with their smallest element on side +, sectors sorted."""
function canonical(v::PSNode)
    v.kind == :leaf && return string(v.leaf)
    (v.kind == :P || (v.kind == :C && length(v.children) == 2)) &&
        return "(" * join(sort(canonical.(v.children)), ",") * ")"
    if v.kind == :C
        a = canonical.(v.children)
        return "C[" * min(join(a, ","), join(reverse(a), ",")) * "]"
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

# --- Recursive calls ----------------------------------------------------------
#
# The leaves Lv of an S-node form an interval of every compatible order, and
# the restriction of a compatible order to Lv is compatible with D[Lv, Lv]: a
# PSTree of the submatrix, around a pivot p′ ∈ Lv other than p (always a
# candidate, its row being complete, but giving the same tree) whose row is
# known on Lv, is
# therefore a sound replacement of the S-node. Choice of p′:
#  - :complete — the first element whose row is known on Lv;
#  - :corner — among them, one whose row reaches the largest value on Lv (by
#    the corner lemma, a candidate end of the block: around an end, every
#    element is on the same side, a single sector, a C-node).
# The S-node is replaced when the recursive tree has fewer elements in
# S-nodes; the recursion goes on in the S-nodes of the recursive tree.

relabel(v::PSNode, lab) = PSNode(v.kind, v.kind == :leaf ? lab[v.leaf] : 0,
    [relabel(c, lab) for c in v.children], [(lab[x], i, s) for (x, i, s) in v.elems])

s_elems(v::PSNode) = (v.kind == :S ? length(v.elems) : 0) + sum((s_elems(c) for c in v.children); init = 0)

"""Replaces the S-nodes of `v` (tree of pivot p) by recursive PSTrees around a
pivot other than p; `lay` maps each element of an S-node to its layer for the
pivot of that S-node (updated)."""
function recurse(v::PSNode, D, lay, p::Int; pivot::Symbol = :corner, depth::Int = 5)
    ch = [recurse(c, D, lay, p; pivot, depth) for c in v.children]
    w = PSNode(v.kind, v.leaf, ch, v.elems)
    (v.kind == :S && depth > 0) || return w
    Lv = sort(leaves(w))
    cand = [q for q in Lv if q != p && all(!ismissing(D[q, z]) for z in Lv)]
    isempty(cand) && return w
    q = pivot === :corner ? cand[argmax([maximum(D[c, z] for z in Lv) for c in cand])] : cand[1]
    sub = D[Lv, Lv]; m = length(Lv); pl = findfirst(==(q), Lv)
    T = PSTree(pl, m)
    for r in setdiff(1:m, pl); insert_row!(T, r, sub); end
    infer_local!(T, sub; incomplete = true)
    sublay = layers(T, sub)
    u = normalize(T, sub; n5 = :blocks)
    u = recurse(u, sub, sublay, pl; pivot, depth = depth - 1)
    s_elems(u) < s_elems(w) || return w
    for (x, l) in sublay; lay[Lv[x]] = l; end
    return relabel(u, Lv)
end
