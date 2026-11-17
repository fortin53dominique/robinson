# Is the set of compatible orders representable by a PQ-tree?
# A set S of permutations of 1:n is the frontier set of a PQ-tree iff
# S = Cons(F), the permutations in which every set of F is consecutive,
# where F is the family of the sets that are intervals of every order of S
# (if S = Cons(G) for some G, then G ⊆ F, hence Cons(F) ⊆ Cons(G) = S ⊆ Cons(F)).
# Run from the repository root:  julia --project=. experiments/pq_representability.jl

using Antimatroid, Random

is_interval(o, S) = (pos = sort([findfirst(==(x), o) for x in S]); pos[end] - pos[1] == length(S) - 1)

function common_intervals(orders, n)
    F = Vector{Vector{Int}}()
    for mask in 1:(2^n - 2)
        S = [i for i in 1:n if (mask >> (i - 1)) & 1 == 1]
        2 <= length(S) <= n - 1 || continue
        all(o -> is_interval(o, S), orders) && push!(F, S)
    end
    return F
end

function pq_representable(orders, n)
    isempty(orders) && return true
    F = common_intervals(orders, n)
    cons = Set(o for o in allperms(collect(1:n)) if all(S -> is_interval(o, S), F))
    return cons == Set(orders), cons
end

function instance(rng, n, kind, frac)
    D = kind in (:directed, :directed_symmissing) ? random_robinson_directed(n, rand(rng, 1:3), rng) :
                            random_robinson(n, rand(rng, 1:3), rng)
    π = randperm(rng, n); D = Matrix{Union{Int,Missing}}(D[π, π])
    for i in 1:n, j in 1:n
        i == j && continue
        if kind == :directed
            rand(rng) < frac && (D[i, j] = missing)
        elseif kind == :directed_symmissing
            i < j && rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        elseif i < j && rand(rng) < frac
            D[i, j] = D[j, i] = missing
        end
    end
    return D
end

function main(; trials = 400, seed = 1)
    for (kind, frac) in ((:symmetric, 0.0), (:directed, 0.0), (:symmetric, 0.1),
                         (:symmetric, 0.3), (:directed, 0.1), (:directed, 0.3))
        rng = MersenneTwister(seed); ok = 0; extra = 0; ex = nothing
        for _ in 1:trials
            n = rand(rng, 4:7)
            D = instance(rng, n, kind, frac)
            orders = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
            r, cons = pq_representable(orders, n)
            ok += r
            if !r
                extra += length(cons) - length(orders)
                (ex === nothing || n < size(ex[1], 1)) && (ex = (D, orders, cons))
            end
        end
        println("$kind, missing ≈ $(Int(100frac)) %: PQ-representable $ok / $trials")
        if ex !== nothing
            D, orders, cons = ex
            println("    smallest counterexample (n = $(size(D, 1))): ",
                    join([join(map(v -> ismissing(v) ? "*" : string(v), D[i, :]), " ") for i in 1:size(D, 1)], " ; "))
            println("    compatible orders: $(length(orders)), orders of the smallest PQ-tree containing them: $(length(cons))")
            println("    e.g. ", first(sort(collect(setdiff(cons, Set(orders))))), " is admitted by the PQ-tree but not compatible")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end


# Representative values of a missing entry: the known values, a point strictly
# between two consecutive ones, and a point beyond each end (only the
# comparisons with the known values matter).
function completion_values(D)
    known = sort(unique(collect(skipmissing(D))))
    return sort(unique(vcat(Float64.(known), known .+ 0.5, [known[1] - 0.5])))
end

# Complete directed case: compatible orders = orders in which every out-ball
# {y : d(x,y) ≤ r} and every in-ball {y : d(y,x) ≤ r} is an interval.
function balls_characterization(; trials = 400, seed = 2)
    rng = MersenneTwister(seed); ok = 0
    for _ in 1:trials
        n = rand(rng, 4:7)
        D = instance(rng, n, :directed, 0.0)
        balls = Vector{Vector{Int}}()
        for x in 1:n, r in unique(D[x, :]); push!(balls, [y for y in 1:n if D[x, y] <= r]); end
        for x in 1:n, r in unique(D[:, x]); push!(balls, [y for y in 1:n if D[y, x] <= r]); end
        C = Set(o for o in allperms(collect(1:n)) if is_compatible(o, D))
        B = Set(o for o in allperms(collect(1:n)) if all(S -> is_interval(o, S), balls))
        ok += C == B
    end
    println("complete directed: compatible orders = orders making all in- and out-balls intervals: $ok / $trials")
end

# Missing entries, "completable" variant: an order is admitted if some values
# of the missing entries make it compatible (searched in 0:max+1, symmetric).
function completable(o, D, holes, vals)
    for vs in Iterators.product(ntuple(_ -> vals, length(holes))...)
        E = Matrix{Union{Float64,Missing}}(D)
        for ((i, j), v) in zip(holes, vs); E[i, j] = E[j, i] = v; end
        is_compatible(o, E) && return true
    end
    return false
end
function completable_variant(; trials = 300, seed = 3)
    rng = MersenneTwister(seed); ok = 0; differs = 0; N = 0
    while N < trials
        n = rand(rng, 4:6)
        D = instance(rng, n, :symmetric, 0.15)
        holes = [(i, j) for i in 1:n for j in i+1:n if ismissing(D[i, j])]
        (1 <= length(holes) <= 3) || continue
        N += 1
        vals = completion_values(D)
        cand = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
        orders = [o for o in cand if completable(o, D, holes, vals)]
        ok += first(pq_representable(orders, n))
        differs += Set(orders) != Set(o for o in allperms(collect(1:n)) if is_compatible(o, D))
    end
    println("symmetric with 1 to 3 missing entries, completable orders: PQ-representable $ok / $N (differ from the pairwise definition on $differs)")
end

if abspath(PROGRAM_FILE) == @__FILE__
    balls_characterization(); completable_variant()
end

# With b missing entries, the completable orders are the union, over the
# completions, of the compatible orders of complete Robinson dissimilarities,
# each a PQ-tree. Number of PQ-trees needed: maximal sets among the completions.
function union_of_pqtrees(; trials = 300, seed = 4)
    rng = MersenneTwister(seed); stats = Dict{Int,Vector{Int}}(); N = 0
    while N < trials
        n = rand(rng, 4:6)
        D = instance(rng, n, :symmetric, 0.15)
        holes = [(i, j) for i in 1:n for j in i+1:n if ismissing(D[i, j])]
        (1 <= length(holes) <= 3) || continue
        N += 1
        vals = completion_values(D)
        cand = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
        sets = Set{Set{Vector{Int}}}()
        for vs in Iterators.product(ntuple(_ -> vals, length(holes))...)
            E = Matrix{Union{Float64,Missing}}(D)
            for ((i, j), v) in zip(holes, vs); E[i, j] = E[j, i] = v; end
            S = Set(o for o in cand if is_compatible(o, E))
            isempty(S) || push!(sets, S)
        end
        maximal = [S for S in sets if !any(T -> T != S && issubset(S, T), sets)]
        push!(get!(stats, length(holes), Int[]), length(maximal))
    end
    for b in sort(collect(keys(stats)))
        v = stats[b]
        println("b = $b missing entries ($(length(v)) instances): PQ-trees in the union, max $(maximum(v)), mean $(round(sum(v) / length(v), digits = 2))")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    union_of_pqtrees()
end

# Asymmetric known entries, missing entries symmetric (d(i,j) and d(j,i)
# missing together): representability with the pairwise definition, and
# union over completions (both directions of each hole filled independently).
function symmetric_holes(; trials = 400, seed = 5)
    for frac in (0.1, 0.3)
        rng = MersenneTwister(seed); ok = 0; ex = nothing
        for _ in 1:trials
            n = rand(rng, 4:7)
            D = instance(rng, n, :directed_symmissing, frac)
            orders = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
            r, cons = pq_representable(orders, n); ok += r
            !r && (ex === nothing || n < size(ex[1], 1)) && (ex = (D, orders, cons))
        end
        println("asymmetric, symmetric missing entries ≈ $(Int(100frac)) %: PQ-representable $ok / $trials")
        if ex !== nothing
            D, orders, cons = ex
            println("    smallest counterexample (n = $(size(D, 1))): ",
                    join([join(map(v -> ismissing(v) ? "*" : string(v), D[i, :]), " ") for i in 1:size(D, 1)], " ; "),
                    ", compatible orders $(length(orders)), smallest PQ-tree $(length(cons))")
        end
    end
    rng = MersenneTwister(seed + 1); stats = Dict{Int,Vector{Int}}(); rep = Dict{Int,Int}(); N = 0
    while N < 200
        n = rand(rng, 4:5)
        D = instance(rng, n, :directed_symmissing, 0.15)
        holes = [(i, j) for i in 1:n for j in i+1:n if ismissing(D[i, j])]
        (1 <= length(holes) <= 2) || continue
        N += 1
        vals = completion_values(D)
        cand = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
        cells = vcat([[(i, j), (j, i)] for (i, j) in holes]...)
        sets = Set{Set{Vector{Int}}}()
        for vs in Iterators.product(ntuple(_ -> vals, length(cells))...)
            E = Matrix{Union{Float64,Missing}}(D)
            for ((i, j), v) in zip(cells, vs); E[i, j] = v; end
            S = Set(o for o in cand if is_compatible(o, E))
            isempty(S) || push!(sets, S)
        end
        union_orders = collect(reduce(union, sets; init = Set{Vector{Int}}()))
        maximal = [S for S in sets if !any(T -> T != S && issubset(S, T), sets)]
        b = length(holes)
        push!(get!(stats, b, Int[]), length(maximal))
        rep[b] = get(rep, b, 0) + first(pq_representable(union_orders, n))
    end
    for b in sort(collect(keys(stats)))
        v = stats[b]
        println("    b = $b symmetric holes ($(length(v)) instances, n 4-5): completable orders PQ-representable $(rep[b]) / $(length(v)); PQ-trees in the union max $(maximum(v)), mean $(round(sum(v) / length(v), digits = 2))")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    symmetric_holes()
end
