# Four points conditions (Corneil & Krueger 2008) written with the ternary
# predicate i ? k : l of Fortin (2017): (v_i,v_k) is an edge and (v_i,v_l) is not.

const SEARCHES = (:GS, :BFS, :DFS, :MNS, :LBFS, :LDFS)

tern(A, i, k, l) = A[i, k] && !A[i, l]

"""
    fourpoint(σ, A, kind)

Whether the ordering `σ` (vector of vertices) satisfies the four points
condition `kind` ∈ `SEARCHES`: for positions j < k < l,
`j ? l : k` implies a witness i with
- GS:   i < k,      (v_i, v_k) edge
- BFS:  i < j,      (v_i, v_k) edge
- DFS:  j < i < k,  (v_i, v_k) edge
- MNS:  i < k,      i ? k : l
- LBFS: i < j,      i ? k : l
- LDFS: j < i < k,  i ? k : l
"""
function fourpoint(σ::AbstractVector{Int}, A::AbstractMatrix{Bool}, kind::Symbol)
    kind in SEARCHES || throw(ArgumentError("unknown search $kind"))
    ternary = kind in (:MNS, :LBFS, :LDFS)
    n = length(σ)
    for jb in 1:n, kb in jb+1:n, lb in kb+1:n
        j, k, l = σ[jb], σ[kb], σ[lb]
        tern(A, j, l, k) || continue
        lo, hi = kind in (:BFS, :LBFS) ? (1, jb - 1) :
                 kind in (:DFS, :LDFS) ? (jb + 1, kb - 1) : (1, kb - 1)
        found = false
        for ib in lo:hi
            i = σ[ib]
            if ternary ? tern(A, i, k, l) : A[i, k]
                found = true
                break
            end
        end
        found || return false
    end
    return true
end

"""
    traces_condition(σ, A, kind)

Trace reformulation (Proposition `prop:traces`): with T(v) the set of
positions before k adjacent to v and Δ = T(v_k) Δ T(v_l),
- GS:   T(v_l) ≠ ∅ ⇒ T(v_k) ≠ ∅
- MNS:  T(v_k) ⊄ T(v_l) strictly
- LBFS: Δ ≠ ∅ ⇒ min Δ ∈ T(v_k)
- LDFS: Δ ≠ ∅ ⇒ max Δ ∈ T(v_k)
"""
function traces_condition(σ::AbstractVector{Int}, A::AbstractMatrix{Bool}, kind::Symbol)
    n = length(σ)
    for kb in 2:n, lb in kb+1:n
        k, l = σ[kb], σ[lb]
        Tk = BitSet(ib for ib in 1:kb-1 if A[σ[ib], k])
        Tl = BitSet(ib for ib in 1:kb-1 if A[σ[ib], l])
        Δ = symdiff(Tk, Tl)
        if kind == :GS
            (!isempty(Tl) && isempty(Tk)) && return false
        elseif kind == :MNS
            (issubset(Tk, Tl) && Tk != Tl) && return false
        elseif kind == :LBFS
            (!isempty(Δ) && !(minimum(Δ) in Tk)) && return false
        elseif kind == :LDFS
            (!isempty(Δ) && !(maximum(Δ) in Tk)) && return false
        else
            throw(ArgumentError("no trace form for $kind"))
        end
    end
    return true
end

"""
    search_orderings(A, kind, root)

All orderings starting at `root` satisfying the four points condition `kind`.
"""
search_orderings(A::AbstractMatrix{Bool}, kind::Symbol, root::Int) =
    [σ for σ in allperms(collect(1:size(A, 1))) if σ[1] == root && fourpoint(σ, A, kind)]

"""
    nodesearch_basic_words(A, root)

Basic words of the node-search antimatroid A(G, root): orderings starting
at `root` whose prefixes all induce connected subgraphs.
"""
nodesearch_basic_words(A::AbstractMatrix{Bool}, root::Int) =
    [σ for σ in allperms(collect(1:size(A, 1)))
     if σ[1] == root && all(k -> is_connected_subset(A, σ[1:k]), 1:length(σ))]

"""
    language(ords)

Prefix closure of a set of orderings (the empty word included).
"""
function language(ords)
    L = Set{Vector{Int}}()
    for σ in ords, k in 0:length(σ)
        push!(L, σ[1:k])
    end
    return L
end

"""
    greedoid_violation(L, n)

`nothing` if the prefix-closed language `L` over 1:n passes the two tests
below, otherwise a witness `(reason, word1, word2)`:
- continuations only depend on the underlying set (true of every greedoid language);
- exchange (L2): |α| > |β| ⇒ βx ∈ L for some letter x of α.
"""
function greedoid_violation(L::Set{Vector{Int}}, n::Int)
    cont = Dict{BitSet, Tuple{Vector{Int}, BitSet}}()
    for w in L
        S = BitSet(w)
        nxt = BitSet(x for x in 1:n if !(x in S) && vcat(w, x) in L)
        if haskey(cont, S)
            cont[S][2] != nxt && return (:not_set_determined, cont[S][1], w)
        else
            cont[S] = (w, nxt)
        end
    end
    for a in L, b in L
        if length(a) > length(b) && !any(x -> !(x in b) && vcat(b, x) in L, a)
            return (:exchange_fails, a, b)
        end
    end
    return nothing
end

"""
    prefix_family(ords)

Family of the underlying sets of the prefixes of the orderings.
"""
function prefix_family(ords)
    F = Set{BitSet}()
    for σ in ords, k in 0:length(σ)
        push!(F, BitSet(σ[1:k]))
    end
    return F
end

union_closed(F::Set{BitSet}) = all(union(A, B) in F for A in F for B in F)

greedoid_augmentation(F::Set{BitSet}) =
    all(any(x -> union(B, BitSet(x)) in F, setdiff(A, B))
        for A in F for B in F if length(A) > length(B))
