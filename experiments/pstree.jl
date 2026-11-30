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
