# Greedoid / antimatroid properties of the languages and set families built
# around a point p of a Robinson space. Run from the repository root:
#   julia --project=. experiments/greedoid_properties.jl
#
#   S1  p-proximity orders for one compatible order <
#   S2  p-proximity orders for all compatible orders of (E, d)
#   S3  orders of E \ {p} by non-decreasing d(p, .), ties broken in any way
#   S4  sets {p} ∪ L ∪ R after each iteration of compatible_ordering, over all
#       ⪯ of S2 and all orientations of the free pivots returning a compatible order
#
# Words start with p; `greedoid_violation` checks that the prefix-closed
# language is a greedoid language, `union_closed` and `greedoid_augmentation`
# check the family of prefix sets (antimatroid = accessible + union-closed).

using Antimatroid, Random

compatible_orders(D) = [o for o in allperms(collect(1:size(D, 1))) if is_compatible(o, D)]

# PO1 and PO2 of the definition of a p-proximity order for <
function is_proximity_order(w, p, D, pos)
    for i in 2:length(w), j in i+1:length(w)
        x, y = w[i], w[j]
        D[p, x] > D[p, y] && return false
        between = (pos[p] < pos[y] < pos[x]) || (pos[x] < pos[y] < pos[p])
        between && return false
    end
    return true
end

function proximity_words(p, D, order)
    pos = Dict(x => i for (i, x) in enumerate(order))
    rest = setdiff(1:size(D, 1), p)
    return [[p; w] for w in allperms(rest) if is_proximity_order([p; w], p, D, pos)]
end

sorted_words(p, D) = [[p; w] for w in allperms(setdiff(1:size(D, 1), p))
                      if issorted(w, by = x -> D[p, x])]

function placement_family(p, D, words)
    F = Set{BitSet}()
    for w in words
        U = w[2:end]
        _, k = compatible_ordering(p, U, D)
        for bits in 0:(2^k - 1)
            ch = [((bits >> i) & 1) == 1 ? :L : :R for i in 0:k-1]
            o, _ = compatible_ordering(p, U, D; choices = ch)
            is_compatible(o, D) || continue
            # replay to record {p} ∪ L ∪ R after each iteration
            placed = BitSet([p]); push!(F, copy(placed))
            L = Int[]; R = Int[]; u = collect(U)
            for x in o  # final order; rebuild iteration sets via a traced run
            end
            for S in traced_sets(p, U, D, ch)
                push!(F, S)
            end
        end
    end
    return F
end

# {p} ∪ L ∪ R after each iteration, by running the algorithm step by step
function traced_sets(p, U, D, choices)
    rank = Dict(x => i for (i, x) in enumerate(U))
    sets = BitSet[BitSet([p])]
    L = Int[]; R = Int[]; u = collect(U); onR = Dict{Int,Bool}(); k = 0
    while !isempty(u)
        q = pop!(u); side = nothing
        for y in Iterators.flatten((L, R))
            t = side_relation(p, D, q, y)
            t != :undecided && (side = (t == :same) == onR[y]; break)
        end
        if side === nothing
            k += 1; side = k <= length(choices) ? choices[k] == :R : true
        end
        l, r, u = tripartition(p, q, u, D)
        near, far = side ? (R, L) : (L, R)
        append!(near, [q; r]); append!(far, l)
        onR[q] = side; for x in r; onR[x] = side; end; for x in l; onR[x] = !side; end
        push!(sets, BitSet([p; L; R]))
    end
    return sets
end

function check(words, n)
    isempty(words) && return (:none, false, false)
    g = greedoid_violation(language(words), n) === nothing
    F = prefix_family(words)
    return (g, union_closed(F), greedoid_augmentation(F))
end

function main(; trials = 300, frac = 0.0, seed = 3)
    rng = MersenneTwister(seed)
    tally = Dict(s => [0, 0, 0] for s in (:S1, :S2, :S3, :S4))
    aug4 = 0; uc4 = 0; N = 0; nS2gtS1 = 0
    example = nothing
    for _ in 1:trials
        n = rand(rng, 4:6); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, 1:2), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        orders = compatible_orders(D)
        N += 1
        W1 = proximity_words(p, D, collect(1:n))
        W2 = unique(vcat([proximity_words(p, D, o) for o in orders]...))
        W3 = sorted_words(p, D)
        length(W2) > length(W1) && (nS2gtS1 += 1)
        for (s, W) in ((:S1, W1), (:S2, W2), (:S3, W3))
            g, uc, au = check(W, n)
            tally[s] .+= [g == true, uc, au]
            if s == :S2 && !(g == true && uc) && example === nothing
                example = (n, p, D, W2)
            end
        end
        F4 = placement_family(p, D, W2)
        uc4 += union_closed(F4); aug4 += greedoid_augmentation(F4)
    end
    println("missing ≈ $(Int(100frac)) %, $N instances (n from 4 to 6)")
    println("  [greedoid language, union-closed, augmentation] of the prefix families:")
    for s in (:S1, :S2, :S3)
        println("  $s: ", tally[s])
    end
    println("  S2 strictly larger than S1 on $nS2gtS1 instances")
    println("  S4 (iteration sets of compatible_ordering): union-closed $uc4, augmentation $aug4")
    return example
end

if abspath(PROGRAM_FILE) == @__FILE__
for frac in (0.0, 0.2)
    ex = main(frac = frac)
    if ex !== nothing
        n, p, D, W = ex
        println("  first S2 instance that is not an antimatroid: n = $n, p = $p")
        display(D); println()
    end
end

# Characterization of S1: its prefix sets are exactly the intervals of <
# containing p that are down-closed for d(p, .) (d(p,x) < d(p,y), y ∈ I ⇒ x ∈ I).
function s1_characterization(; trials = 200, seed = 9)
    rng = MersenneTwister(seed); ok = 0; anti = 0
    for _ in 1:trials
        n = rand(rng, 4:7); p = rand(rng, 1:n)
        D = random_robinson(n, rand(rng, 1:3), rng)
        order = collect(1:n)   # random_robinson is compatible with 1 < ... < n
        F = prefix_family(proximity_words(p, D, order))
        G = Set{BitSet}([BitSet()])   # the empty word
        for a in 1:p, b in p:n
            I = BitSet(a:b)
            all(!(y in I) || all(x in I for x in 1:n if D[p, x] < D[p, y]) for y in 1:n) && push!(G, I)
        end
        ok += F == G
        anti += union_closed(F) && greedoid_augmentation(F)
    end
    println("S1 prefix sets = down-closed intervals containing p: $ok / $trials; antimatroid: $anti / $trials (n from 4 to 7)")
end
s1_characterization()
end
