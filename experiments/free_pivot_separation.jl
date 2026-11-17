# Free pivots and completions, at moderate size (no PQ-tree needed).
# For a free pivot q met with sides L, R already placed, and a side s for q:
#   succ(s): some orientation of the later free pivots yields an order
#            compatible with D (pairwise, missing entries undecided);
#   sep(s):  some Robinson completion E of D is consistent with the state,
#            i.e. every side relation decided by E between placed points
#            (q included, on side s) agrees with the sides assigned.
# Hypothesis: succ(s) ⇔ sep(s). Symmetric dissimilarities; Robinson
# completions recognized by the SFS multisweep.
# Run from the repository root:  julia --project=. experiments/free_pivot_separation.jl

using Antimatroid, Random
include("sfs_sweeps.jl")             # similarity, multisweep
include("pq_representability.jl")    # completion_values
include("greedoid_properties.jl")     # is_proximity_order

# compatible_ordering with the orientations `prefix` for the first free
# pivots; stops at the next free pivot and returns its state, or the order.
function run_until(p, U, D, prefix)
    rank = Dict(x => i for (i, x) in enumerate(U))
    place!(S, x) = insert!(S, searchsortedfirst(S, x; by = y -> -rank[y]), x)
    L = Int[]; R = Int[]; u = collect(U); onR = Dict{Int,Bool}(); k = 0
    while !isempty(u)
        q = pop!(u); side = nothing
        for y in Iterators.flatten((L, R))
            t = side_relation(p, D, q, y)
            t != :undecided && (side = (t == :same) == onR[y]; break)
        end
        if side === nothing
            k += 1
            k > length(prefix) && return (:free, q, copy(onR))
            side = prefix[k] == :R
        end
        l, r, u = tripartition(p, q, u, D)
        near, far = side ? (R, L) : (L, R)
        for x in [q; r]; place!(near, x); onR[x] = side; end
        for x in l; place!(far, x); onR[x] = !side; end
    end
    return (:done, [L; p; reverse(R)], nothing)
end

succeeds(p, U, D, prefix) = begin
    st = run_until(p, U, D, prefix)
    st[1] == :done ? is_compatible(st[2], D) :
        succeeds(p, U, D, [prefix; :L]) || succeeds(p, U, D, [prefix; :R])
end

function consistent(p, E, onR)
    pts = collect(keys(onR))
    for i in eachindex(pts), j in i+1:length(pts)
        x, y = pts[i], pts[j]
        t = side_relation(p, E, x, y)
        t == :undecided && continue
        ((t == :same) == (onR[x] == onR[y])) || return false
    end
    return true
end

function robinson_completions(D, holes, rng)
    vals = completion_values(D); out = Matrix{Float64}[]
    for vs in Iterators.product(ntuple(_ -> vals, length(holes))...)
        E = Matrix{Float64}(coalesce.(D, 0.0))
        for ((i, j), v) in zip(holes, vs); E[i, j] = E[j, i] = v; end
        _, sweeps = multisweep(similarity(E), rng)
        sweeps > 0 && push!(out, E)
    end
    return out
end

function test_hypothesis(; trials = 200, nrange = 10:14, holes_range = 1:2, frac = 0.05, seed = 31, maxinc = 1:2)
    rng = MersenneTwister(seed)
    agree = 0; total = 0; succ_not_sep = 0; sep_not_succ = 0; N = 0; withfree = 0; ex = nothing
    later = 0; later_agree = 0; onesided = 0; onesided_agree = 0
    while N < trials
        n = rand(rng, nrange); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, maxinc), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        holes = [(i, j) for i in 1:n for j in i+1:n if ismissing(D[i, j])]
        length(holes) in holes_range || continue
        N += 1
        U = proximity_order(p, D, rng)
        comps = robinson_completions(D, holes, rng)
        stack = [Symbol[]]; anyfree = false
        while !isempty(stack)
            prefix = pop!(stack)
            st = run_until(p, U, D, prefix)
            st[1] == :done && continue
            anyfree = true
            _, q, onR = st
            res = Dict{Symbol,Tuple{Bool,Bool}}()
            for s in (:L, :R)
                state = copy(onR); state[q] = s == :R
                su = succeeds(p, U, D, [prefix; s])
                se = any(E -> consistent(p, E, state), comps)
                res[s] = (su, se)
                total += 1; agree += su == se
                if !isempty(prefix)
                    later += 1; later_agree += su == se
                end
                su && !se && (succ_not_sep += 1)
                se && !su && (sep_not_succ += 1)
                su != se && ex === nothing && (ex = (D, p, U, prefix, q, s, su, se))
                push!(stack, [prefix; s])
            end
            if res[:L][1] != res[:R][1]          # exactly one side succeeds
                onesided += 1
                onesided_agree += all(v -> v[1] == v[2], values(res))
            end
        end
        withfree += anyfree
    end
    println("n in $nrange, $(first(holes_range)) to $(last(holes_range)) missing pairs: $N instances, $withfree with free pivots")
    println("  free-pivot sides tested: $total; succ ⇔ sep on $agree; succ but not sep $succ_not_sep; sep but not succ $sep_not_succ")
    println("  sides of later free pivots (not the first, which only reverses the order): $later, agreeing $later_agree")
    println("  free pivots with exactly one successful side: $onesided, both sides predicted by sep: $onesided_agree")
    ex === nothing || println("  first disagreement: n = $(size(ex[1], 1)), p = $(ex[2]), free pivot $(ex[5]) on side $(ex[6]): succ = $(ex[7]), sep = $(ex[8])")
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    test_hypothesis(nrange = 8:10, trials = 150, maxinc = 1:1, frac = 0.1, holes_range = 1:3)
    test_hypothesis(nrange = 12:16, trials = 100, maxinc = 1:1, frac = 0.05, holes_range = 1:2)
end

# Strong form, by brute force (small n): sep2(s) = some Robinson completion E
# has a compatible order placing every placed point on its assigned side.
function test_strong(; trials = 60, nrange = 7:8, holes_range = 1:3, frac = 0.1, seed = 37, maxinc = 1:1)
    rng = MersenneTwister(seed)
    total = 0; agree = 0; later = 0; later_agree = 0; onesided = 0; onesided_agree = 0
    weak_wrong = 0; N = 0; dir = Dict(:succ_only => 0, :sep2_only => 0)
    agree3 = 0; later_agree3 = 0; onesided_agree3 = 0
    while N < trials
        n = rand(rng, nrange); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, maxinc), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        holes = [(i, j) for i in 1:n for j in i+1:n if ismissing(D[i, j])]
        length(holes) in holes_range || continue
        N += 1
        U = proximity_order(p, D, rng)
        comps = robinson_completions(D, holes, rng)
        cand = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
        compat = [[o for o in cand if is_compatible(o, E)] for E in comps]
        word = [p; U]
        proxok(o) = is_proximity_order(word, p, D, Dict(x => i for (i, x) in enumerate(o)))
        stack = [Symbol[]]
        while !isempty(stack)
            prefix = pop!(stack)
            st = run_until(p, U, D, prefix)
            st[1] == :done && continue
            _, q, onR = st
            res = Dict{Symbol,Tuple{Bool,Bool}}(); res3 = Dict{Symbol,Tuple{Bool,Bool}}()
            for s in (:L, :R)
                state = copy(onR); state[q] = s == :R
                su = succeeds(p, U, D, [prefix; s])
                respects(o) = (pp = findfirst(==(p), o);
                               all(x -> (findfirst(==(x), o) > pp) == state[x], keys(state)))
                se2 = any(os -> any(respects, os), compat)
                se3 = any(os -> any(o -> respects(o) && proxok(o), os), compat)
                res3[s] = (su, se3); agree3 += su == se3
                !isempty(prefix) && (later_agree3 += su == se3)
                su && !se2 && (dir[:succ_only] += 1); se2 && !su && (dir[:sep2_only] += 1)
                se1 = any(E -> consistent(p, E, state), comps)
                res[s] = (su, se2)
                total += 1; agree += su == se2
                se1 != se2 && (weak_wrong += 1)
                if !isempty(prefix)
                    later += 1; later_agree += su == se2
                end
                push!(stack, [prefix; s])
            end
            if res[:L][1] != res[:R][1]
                onesided += 1; onesided_agree += all(v -> v[1] == v[2], values(res))
                onesided_agree3 += all(v -> v[1] == v[2], values(res3))
            end
        end
    end
    println("strong form, n in $nrange, $(first(holes_range)) to $(last(holes_range)) missing pairs: $N instances")
    println("  free-pivot sides tested: $total, succ ⇔ sep2 on $agree; later free pivots $later, agreeing $later_agree")
    println("  free pivots with exactly one successful side: $onesided, predicted by sep2: $onesided_agree")
    println("  weak form (pairwise consistency) differs from the strong form on $weak_wrong sides")
    println("  disagreements of the strong form: succ but not sep2 $(dir[:succ_only]), sep2 but not succ $(dir[:sep2_only])")
    println("  strong form with ⪯ a p-proximity order of the separating order (sep3): agree $agree3 / $total, later $later_agree3 / $later, one-sided $onesided_agree3 / $onesided")
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    test_strong()
end

# Exact form: for a fixed ⪯, the compatible outputs over all orientations of
# the free pivots are exactly the orders < compatible with the known entries
# for which ⪯ is a p-proximity order, each obtained from a single orientation.
function outputs(p, U, D, prefix = Symbol[])
    st = run_until(p, U, D, prefix)
    st[1] == :done && return [(prefix, st[2])]
    return vcat(outputs(p, U, D, [prefix; :L]), outputs(p, U, D, [prefix; :R]))
end

function test_bijection(; trials = 300, nrange = 5:8, frac = 0.15, seed = 41, maxinc = 1:2, directed = false)
    rng = MersenneTwister(seed); equal = 0; injective = 0; N = 0; multi = 0
    while N < trials
        n = rand(rng, nrange); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(directed ? random_robinson_directed(n, rand(rng, maxinc), rng) :
                                                  random_robinson(n, rand(rng, maxinc), rng))
        for i in 1:n, j in 1:n
            (i == j || i == p || j == p) && continue
            if directed
                rand(rng) < frac && (D[i, j] = missing)
            elseif i < j && rand(rng) < frac
                D[i, j] = D[j, i] = missing
            end
        end
        N += 1
        U = proximity_order(p, D, rng); word = [p; U]
        outs = [(c, o) for (c, o) in outputs(p, U, D) if is_compatible(o, D)]
        target = Set(o for o in allperms(collect(1:n)) if is_compatible(o, D) &&
                     is_proximity_order(word, p, D, Dict(x => i for (i, x) in enumerate(o))))
        got = [o for (_, o) in outs]
        equal += Set(got) == target
        injective += length(got) == length(Set(got))
        length(target) > 2 && (multi += 1)
    end
    println("$(directed ? "asymmetric" : "symmetric"), n in $nrange, missing ≈ $(Int(100frac)) %: $N instances ($multi with more than one pair of reversed orders)")
    println("  compatible outputs = orders compatible with the known entries having ⪯ as p-proximity order: $equal / $N; one orientation per output: $injective / $N")
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    test_bijection(); test_bijection(directed = true, seed = 43)
end
