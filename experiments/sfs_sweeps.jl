# Similarity-First Search (SFS) and SFS+ sweeps of Laurent and Seminaroti
# (SIAM J. Discrete Math. 31(3), 2017, Algorithms 1 and 2, Section 4.1),
# compared with p-proximity orders. Run from the repository root:
#   julia --project=. experiments/sfs_sweeps.jl

using Antimatroid, Random
include("greedoid_properties.jl")   # compatible_orders, is_proximity_order

# Similarity from a dissimilarity: A = c - D with c = max(D) + 1, so that all
# off-diagonal similarities are positive; a missing entry gets similarity 0
# (no edge), the only notion of absence in SFS.
function similarity(D)
    c = maximum(skipmissing(D)) + 1
    return [i == j ? 0 : (ismissing(D[i, j]) ? 0 : c - D[i, j]) for i in axes(D, 1), j in axes(D, 2)]
end

# SFS(A): the first class of the queue is the slice; the pivot is chosen in
# the slice by `tiebreak(slice)`; the queue is refined by the similarity
# partition of the pivot's unvisited neighbours (decreasing similarity), then
# its non-neighbours.
function sfs(A; first = nothing, tiebreak = S -> S[1])
    n = size(A, 1)
    queue = [collect(1:n)]
    σ = Int[]
    while !isempty(queue)
        S = queue[1]
        p = (isempty(σ) && first !== nothing) ? first : tiebreak(S)
        push!(σ, p)
        newq = Vector{Vector{Int}}()
        for B in queue
            B = filter(!=(p), B)
            isempty(B) && continue
            vals = sort(unique(A[p, y] for y in B if A[p, y] > 0), rev = true)
            for v in vals
                C = [y for y in B if A[p, y] == v]
                isempty(C) || push!(newq, C)
            end
            C = [y for y in B if A[p, y] == 0]
            isempty(C) || push!(newq, C)
        end
        queue = newq
    end
    return σ
end

# SFS+(A, τ): ties broken by choosing the vertex of the slice appearing last in τ
function sfs_plus(A, τ; first = nothing)
    pos = Dict(x => i for (i, x) in enumerate(τ))
    return sfs(A; first, tiebreak = S -> S[argmax([pos[x] for x in S])])
end

is_robinson_order(σ, A) = is_compatible(σ, -A)   # similarity: reversed inequalities

# Algorithm 2 (multisweep): number of sweeps until a Robinson ordering
function multisweep(A, rng)
    σ = sfs(A; tiebreak = S -> rand(rng, S))
    is_robinson_order(σ, A) && return σ, 1
    for i in 1:size(A, 1) - 2
        σ = sfs_plus(A, σ)
        is_robinson_order(σ, A) && return σ, i + 1
    end
    return σ, 0
end

proximity_for_some(w, p, D, orders) =
    any(o -> is_proximity_order(w, p, D, Dict(x => i for (i, x) in enumerate(o))), orders)

function main(; trials = 400, frac = 0.0, seed = 17)
    rng = MersenneTwister(seed)
    N = 0; ms_ok = 0; ms_sweeps = 0
    sfs_prox = 0; plus_prox = 0; plus_rob_prox = 0; co_default = 0; co_rep = 0
    for _ in 1:trials
        n = rand(rng, 4:7); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, 1:3), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        A = similarity(D)
        orders = compatible_orders(D)
        N += 1
        if frac == 0
            π, k = multisweep(A, rng)
            ms_ok += k > 0; ms_sweeps += k
        end
        # (b) one SFS sweep starting at p, random ties
        σ = sfs(A; first = p, tiebreak = S -> rand(rng, S))
        sfs_prox += proximity_for_some(σ, p, D, orders)
        # (c) SFS+ starting at p, ties broken by a previous random SFS sweep
        τ = sfs(A; tiebreak = S -> rand(rng, S))
        σp = sfs_plus(A, τ; first = p)
        plus_prox += proximity_for_some(σp, p, D, orders)
        # (c') SFS+ starting at p, ties broken by a compatible order
        o = rand(rng, orders)
        σr = sfs_plus(A, o; first = p)
        plus_rob_prox += proximity_for_some(σr, p, D, orders)
        # compatible_ordering fed with the SFS sweep from p
        U = σ[2:end]
        oo, k = compatible_ordering(p, U, D)
        co_default += is_compatible(oo, D)
        co_rep += repairable(p, U, D, k)
    end
    println("missing ≈ $(Int(100frac)) %, $N instances (n from 4 to 7)")
    frac == 0 && println("  multisweep (Algorithm 2) found a Robinson ordering: $ms_ok, mean sweeps $(round(ms_sweeps / max(ms_ok, 1), digits = 2))")
    println("  SFS from p, random ties, is a p-proximity order for some compatible order: $sfs_prox")
    println("  SFS+ from p, ties by a previous SFS sweep: $plus_prox")
    println("  SFS+ from p, ties by a compatible order: $plus_rob_prox")
    println("  compatible_ordering on the SFS sweep from p: default orientation $co_default, some orientation $co_rep")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(frac = 0.0)
    main(frac = 0.2)
end

# Tie-breaking relative to an interior point p: among the slice, the vertex
# closest to p in the reference order τ (anchors are the end points of τ).
sfs_from(A, p, τ) = (pos = Dict(x => i for (i, x) in enumerate(τ));
                     sfs(A; first = p, tiebreak = S -> S[argmin([abs(pos[x] - pos[p]) for x in S])]))

function anchors_and_centre(; trials = 400, frac = 0.0, seed = 23)
    rng = MersenneTwister(seed)
    tally = Dict(k => [0, 0] for k in (:sfs, :plus_last, :closest))   # [anchor p, interior p]
    count = [0, 0]
    for _ in 1:trials
        n = rand(rng, 4:7); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, 1:3), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        A = similarity(D); orders = compatible_orders(D)
        anchor = any(o -> o[1] == p || o[end] == p, orders)
        c = anchor ? 1 : 2; count[c] += 1
        o = rand(rng, orders)
        tally[:sfs][c]       += proximity_for_some(sfs(A; first = p, tiebreak = S -> rand(rng, S)), p, D, orders)
        tally[:plus_last][c] += proximity_for_some(sfs_plus(A, o; first = p), p, D, orders)
        tally[:closest][c]   += proximity_for_some(sfs_from(A, p, o), p, D, orders)
    end
    println("missing ≈ $(Int(100frac)) %: p is an anchor in $(count[1]) instances, interior in $(count[2])")
    println("  [anchor, interior] sweeps from p that are p-proximity orders for some compatible order:")
    println("  SFS, random ties:                       ", tally[:sfs])
    println("  SFS+, ties: last in a compatible order: ", tally[:plus_last])
    println("  SFS, ties: closest to p in that order:  ", tally[:closest])
end

if abspath(PROGRAM_FILE) == @__FILE__
    anchors_and_centre(frac = 0.0)
    anchors_and_centre(frac = 0.2)
end

# Is the sweep from p with ties "closest to p in τ" a basic word of A_p(τ)
# for that very compatible order τ?
function same_order(; trials = 400, seed = 29)
    rng = MersenneTwister(seed); ok = 0
    for _ in 1:trials
        n = rand(rng, 4:7); p = rand(rng, 1:n)
        D = random_robinson(n, rand(rng, 1:3), rng)
        A = similarity(D); τ = rand(rng, compatible_orders(D))
        w = sfs_from(A, p, τ)
        ok += is_proximity_order(w, p, D, Dict(x => i for (i, x) in enumerate(τ)))
    end
    println("sweep from p, ties closest to p in τ, is a p-proximity order for τ itself: $ok / $trials")
end

if abspath(PROGRAM_FILE) == @__FILE__
    same_order()
end
