# Robinson spaces: side relation, tripartition and compatible ordering
# (Section "Robinson spaces" of lexfs_greedoid.tex).
# Dissimilarities are square matrices; entries may be `missing`.

"""
    random_robinson(n, maxinc, rng)

Random integer Robinson dissimilarity, compatible with the natural order
1 < 2 < ... < n: entries are non decreasing away from the diagonal.
Small `maxinc` gives many ties.
"""
function random_robinson(n::Int, maxinc::Int, rng::AbstractRNG)
    D = zeros(Int, n, n)
    for k in 1:n-1, i in 1:n-k
        j = i + k
        base = k > 1 ? max(D[i, j-1], D[i+1, j]) : 0
        D[i, j] = D[j, i] = base + rand(rng, (k > 1 ? 0 : 1):maxinc)
    end
    return D
end

"""
    is_compatible(order, D)

Whether `order` is compatible: x < y < z ⇒ d(x,z) ≥ max(d(x,y), d(y,z))
and, for an asymmetric D, d(z,x) ≥ max(d(z,y), d(y,x)) (Definition
`def:robinson`). With `missing` entries, each inequality is checked whenever
both of its entries are known (incomplete Robinson matrices in the sense of
Aracena and Thraves Caro).
"""
function is_compatible(order::AbstractVector{Int}, D::AbstractMatrix)
    n = length(order)
    for a in 1:n, b in a+1:n, c in b+1:n
        x, y, z = order[a], order[b], order[c]
        _violates(D[x, z], D[x, y], D[y, z]) && return false
        _violates(D[z, x], D[z, y], D[y, x]) && return false
    end
    return true
end

_violates(far, a, b) = !ismissing(far) &&
    ((!ismissing(a) && far < a) || (!ismissing(b) && far < b))

"""
    random_robinson_directed(n, maxinc, rng)

Random asymmetric integer Robinson dissimilarity, compatible with the
natural order 1 < 2 < ... < n: its upper (forward) and lower (backward)
parts are two independent Robinson dissimilarities.
"""
function random_robinson_directed(n::Int, maxinc::Int, rng::AbstractRNG)
    F = random_robinson(n, maxinc, rng); B = random_robinson(n, maxinc, rng)
    D = zeros(Int, n, n)
    for i in 1:n, j in i+1:n
        D[i, j] = F[i, j]; D[j, i] = B[i, j]
    end
    return D
end

"""
    proximity_order(p, D, rng)

A p-proximity order ⪯ (increasing distance to p) consistent with the
natural compatible order of `D` on each side of p; ties between the two
sides are broken at random.
"""
function proximity_order(p::Int, D::AbstractMatrix, rng::AbstractRNG)
    n = size(D, 1)
    Ls = collect(p-1:-1:1); Rs = collect(p+1:n); out = Int[]
    while !isempty(Ls) || !isempty(Rs)
        takeL = isempty(Rs) || (!isempty(Ls) &&
                (D[p, Ls[1]] < D[p, Rs[1]] ||
                 (D[p, Ls[1]] == D[p, Rs[1]] && rand(rng) < 0.5)))
        push!(out, takeL ? popfirst!(Ls) : popfirst!(Rs))
    end
    return out
end

"""
    side_relation(p, D, x, y)

Side relation of Lemma `lem:siderelation`, for a possibly asymmetric
dissimilarity. For the path x → p → y, with m = max(d(x,p), d(p,y)):
d(x,y) < m implies that x and y lie on the same side of p, d(x,y) > m that
they lie on opposite sides; likewise for y → p → x. Returns `:same`,
`:opposite`, or `:undecided` when neither test decides (equality or a
missing entry) or when the two tests contradict each other (then D is not
Robinson). For a symmetric D, both tests coincide with m = max(d(p,x), d(p,y)).
"""
function side_relation(p::Int, D::AbstractMatrix, x::Int, y::Int)
    t1 = _side_test(D[x, y], D[x, p], D[p, y])
    t2 = _side_test(D[y, x], D[y, p], D[p, x])
    t1 == t2 && return t1
    t1 == :undecided && return t2
    t2 == :undecided && return t1
    return :undecided
end

function _side_test(c, a, b)
    (ismissing(a) || ismissing(b) || ismissing(c)) && return :undecided
    m = max(a, b)
    return c < m ? :same : c > m ? :opposite : :undecided
end

"""
    tripartition(p, q, u, D)

Algorithm `algo:tripartition` (corrected). `u` holds the unassigned
elements in ⪯ order. Returns `l` (opposite side of q) and `r` (same side
as q) in decreasing ⪯ order, and the undecided elements in ⪯ order.
"""
function tripartition(p::Int, q::Int, u::AbstractVector{Int}, D::AbstractMatrix)
    l = Int[]; r = Int[]; s = Int[]
    for x in reverse(u)
        t = side_relation(p, D, q, x)
        if t == :same
            push!(r, x)
        elseif t == :opposite
            push!(l, x)
        else
            push!(s, x)
        end
    end
    return l, r, reverse(s)
end

"""
    compatible_ordering(p, U, D; choices = Symbol[])

Algorithm `algo:compatibleOrdering` (corrected). `U` = all elements but p
in ⪯ order. Each pivot q is oriented by the first placed element y with a
decided side relation; otherwise q is a free pivot oriented by the next
entry of `choices` (`:L` or `:R`, default `:R`).
Each side is kept sorted by decreasing rank in ⪯ (farthest from p first):
an element left undecided by a tripartition and placed later is inserted at
its rank instead of being appended, which matters when entries are missing.
⪯ must break distance ties according to a Robinson compatible order.
Returns the ordering [L; p; reverse(R)] and the number of free pivots.
"""
function compatible_ordering(p::Int, U::AbstractVector{Int}, D::AbstractMatrix;
                             choices::AbstractVector{Symbol} = Symbol[])
    rank = Dict(x => i for (i, x) in enumerate(U))
    place!(S, x) = insert!(S, searchsortedfirst(S, x; by = y -> -rank[y]), x)
    L = Int[]; R = Int[]; u = collect(U); onR = Dict{Int, Bool}(); k = 0
    while !isempty(u)
        q = pop!(u)
        side = nothing                       # true: q goes to the right side R
        for y in Iterators.flatten((L, R))
            t = side_relation(p, D, q, y)
            if t != :undecided
                side = (t == :same) == onR[y]
                break
            end
        end
        if side === nothing                  # free pivot
            k += 1
            side = k <= length(choices) ? choices[k] == :R : true
        end
        l, r, u = tripartition(p, q, u, D)
        near, far = side ? (R, L) : (L, R)   # q's side, opposite side
        for x in [q; r]; place!(near, x); end
        for x in l; place!(far, x); end
        onR[q] = side
        for x in r; onR[x] = side; end
        for x in l; onR[x] = !side; end
    end
    return [L; p; reverse(R)], k
end

"""
    repairable(p, U, D, k)

Whether some orientation of the `k` free pivots makes
`compatible_ordering` return a compatible order (Conjecture `conj:freepivots`).
"""
function repairable(p::Int, U::AbstractVector{Int}, D::AbstractMatrix, k::Int)
    k == 0 && return is_compatible(first(compatible_ordering(p, U, D)), D)
    for bits in 0:(2^k - 1)
        ch = [((bits >> i) & 1) == 1 ? :L : :R for i in 0:k-1]
        is_compatible(first(compatible_ordering(p, U, D; choices = ch)), D) && return true
    end
    return false
end

# --- draft versions, as written in the first version of the paper ----------

"""
    draft_tripartition(p, q, u, D)

Draft pseudo-code: s is reset at each iteration and pending ties are sent
to the side opposite to the next decided element.
"""
function draft_tripartition(p::Int, q::Int, u::AbstractVector{Int}, D::AbstractMatrix)
    s = Int[]; l = Int[]; r = Int[]
    for x in reverse(u)
        if D[q, x] == D[p, q]
            push!(s, x)
        elseif D[q, x] < D[p, q]
            push!(r, x); append!(l, s)
        else
            push!(l, x); append!(r, s)
        end
        s = Int[]
    end
    return l, r, reverse(s)
end

"""
    draft_compatible_ordering(p, U, D)

Draft pseudo-code: the pivot q is never assigned.
"""
function draft_compatible_ordering(p::Int, U::AbstractVector{Int}, D::AbstractMatrix)
    L = Int[]; R = Int[]; u = collect(U)
    while !isempty(u)
        q = pop!(u)
        l, r, u = draft_tripartition(p, q, u, D)
        append!(L, l); append!(R, r)
    end
    return [L; p; reverse(R)]
end
