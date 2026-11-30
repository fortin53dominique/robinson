# Open question of the paper: a p-proximity order when entries of row p are
# missing. Three ways of handling the elements M = {x : d(p,x) missing},
# entries removed at random everywhere, row p included:
#
# (a) restrict and insert: run compatibleOrdering on K = E \ M (row p is
#     complete on K, and ⪯ restricted to K is a p-proximity order of the
#     restriction of a compatible order), then insert the elements of M one
#     by one at every position keeping the order compatible (depth-first);
# (b) estimate: ⪯ on K, then x ∈ M inserted at the rank of
#     d̂(p,x) = min_y max(d(p,y), d(y,x)), the estimate being used for ⪯ only,
#     never for the side relation;
# (c) last: put the elements of M at the end of ⪯ (farthest from p).
#
# Ties of d(p,·) are broken by the natural compatible order, as in the other
# experiments; success = some orientation of the free pivots (and, for (a),
# some insertion) gives an order compatible with the known entries.
#
# Run from the repository root:  julia --project=. experiments/missing_row_p.jl

using Antimatroid
using Random

"""Proximity order of the elements of `S` (row p known on S): increasing
d(p,·), ties broken by the natural order on each side, at random across."""
function proximity_on(p, S, dist, rng)
    Ls = sort([x for x in S if x < p]; rev = true); Rs = sort([x for x in S if x > p])
    out = Int[]
    while !isempty(Ls) || !isempty(Rs)
        takeL = isempty(Rs) || (!isempty(Ls) &&
                (dist(Ls[1]) < dist(Rs[1]) ||
                 (dist(Ls[1]) == dist(Rs[1]) && rand(rng) < 0.5)))
        push!(out, takeL ? popfirst!(Ls) : popfirst!(Rs))
    end
    return out
end

"""Whether inserting x at position i of σ keeps every triple containing x
compatible with the known entries (the other triples are unchanged)."""
function fits(σ, i, x, D)
    τ = copy(σ); insert!(τ, i, x); j = i; n = length(τ)
    for a in 1:n, b in a+1:n
        (a == j || b == j) && continue
        t = sort([a, b, j]); u, v, w = τ[t[1]], τ[t[2]], τ[t[3]]
        Antimatroid._violates(D[u, w], D[u, v], D[v, w]) && return false
        Antimatroid._violates(D[w, u], D[w, v], D[v, u]) && return false
    end
    return true
end

"""Depth-first insertion of the elements of M into σ; returns the number of
complete compatible orders reached and the number of nodes visited."""
function insert_all(σ, M, D; stop_first = true)
    found = 0; nodes = 0
    function rec(σ, k)
        nodes += 1
        k > length(M) && (found += 1; return stop_first)
        x = M[k]
        for i in 1:length(σ)+1
            fits(σ, i, x, D) || continue
            τ = copy(σ); insert!(τ, i, x)
            rec(τ, k + 1) && return true
        end
        return false
    end
    rec(σ, 1)
    return found, nodes
end

orientations(k) = (k == 0 ? [Symbol[]] :
    [[((b >> i) & 1) == 1 ? :L : :R for i in 0:k-1] for b in 0:(2^k - 1)])

function solve_a(p, K, M, D, rng)
    U = proximity_on(p, K, x -> D[p, x], rng)
    _, k = compatible_ordering(p, U, D)
    nodes = 0
    for ch in orientations(k)
        σ, _ = compatible_ordering(p, U, D; choices = ch)
        is_compatible(σ, D) || continue
        f, nd = insert_all(σ, M, D); nodes += nd
        f > 0 && return true, k, nodes
    end
    return false, k, nodes
end

"""Greedy (a): first orientation giving a compatible order on K, first
valid position for each x ∈ M, no backtracking. Also returns the number of
valid positions met at each insertion."""
function greedy_a(p, K, M, D, rng)
    U = proximity_on(p, K, x -> D[p, x], rng)
    _, k = compatible_ordering(p, U, D)
    for ch in orientations(k)
        σ, _ = compatible_ordering(p, U, D; choices = ch)
        is_compatible(σ, D) || continue
        npos = Int[]
        for x in M
            pos = [i for i in 1:length(σ)+1 if fits(σ, i, x, D)]
            push!(npos, length(pos))
            isempty(pos) && return false, npos
            insert!(σ, pos[1], x)
        end
        return true, npos
    end
    return false, Int[]
end

function estimate(p, x, D)
    best = typemax(Int)
    for y in axes(D, 1)
        (y == p || y == x || ismissing(D[p, y]) || ismissing(D[y, x])) && continue
        best = min(best, max(D[p, y], D[y, x]))
    end
    return best
end

"""⪯ on K, then each x ∈ M inserted at the rank of its estimate d̂(p,x):
after the elements y with d(p,y) < d̂, before those with d(p,y) > d̂, at a
random place among those with d(p,y) = d̂ (nothing tells x's side)."""
function estimated_order(p, K, M, D, rng)
    U = proximity_on(p, K, x -> D[p, x], rng)
    key = Dict{Int,Int}(x => D[p, x] for x in K)
    for x in shuffle(rng, M)
        e = estimate(p, x, D)
        lo = count(y -> key[y] < e, U); hi = count(y -> key[y] <= e, U)
        insert!(U, rand(rng, lo+1:hi+1), x); key[x] = e
    end
    return U
end

function solve_rank(p, U, D)
    _, k = compatible_ordering(p, U, D)
    return repairable(p, U, D, k), k
end

function main()
    rng = MersenneTwister(2026)
    println("rate  inst |M|avg | (a) solved  k  nodes | greedy (a) positions | (b) solved  k | (c) solved  k")
    for rate in (0.1, 0.3, 0.5)
        inst = 0; mtot = 0
        a_ok = 0; a_k = 0; a_nodes = 0; b_ok = 0; b_k = 0; c_ok = 0; c_k = 0
        g_ok = 0; npos = Int[]
        while inst < 2000
            n = rand(rng, 4:8); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
            for i in 1:n, j in i+1:n
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            M = [x for x in 1:n if x != p && ismissing(D[p, x])]
            isempty(M) && continue          # complete row p: already covered
            K = [x for x in 1:n if x != p && !ismissing(D[p, x])]
            inst += 1; mtot += length(M)
            ok, k, nd = solve_a(p, K, shuffle(rng, M), D, rng)
            a_ok += ok; a_k += k; a_nodes += nd
            ok, np = greedy_a(p, K, shuffle(rng, M), D, rng)
            g_ok += ok; append!(npos, np)
            ok, k = solve_rank(p, estimated_order(p, K, M, D, rng), D)
            b_ok += ok; b_k += k
            last = [proximity_on(p, K, x -> D[p, x], rng); shuffle(rng, M)]
            ok, k = solve_rank(p, last, D)
            c_ok += ok; c_k += k
        end
        println(rpad(rate, 5), lpad(inst, 5), lpad(round(mtot / inst; digits = 2), 6),
                " | ", lpad(a_ok, 9), lpad(a_k, 6), lpad(a_nodes, 7),
                " | ", lpad(g_ok, 10), lpad(round(sum(npos) / length(npos); digits = 2), 10),
                " | ", lpad(b_ok, 9), lpad(b_k, 6), " | ", lpad(c_ok, 9), lpad(c_k, 6))
    end
end

main()
