# Free pivots of compatible_ordering versus the PQ-trees whose union is the
# set of completable orders (one PQ-tree per maximal completion class).
# Run from the repository root:  julia --project=. experiments/free_pivots_pq.jl

using Antimatroid, Random
include("pq_representability.jl")      # instance, pq_representable
include("greedoid_properties.jl")      # is_proximity_order

# maximal completion classes: each a set of compatible orders of a completion
function completion_trees(D, cells)
    n = size(D, 1); vals = completion_values(D)
    cand = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
    sets = Set{Set{Vector{Int}}}()
    for vs in Iterators.product(ntuple(_ -> vals, length(cells))...)
        E = Matrix{Union{Float64,Missing}}(D)
        for ((i, j), v) in zip(cells, vs); E[i, j] = v; end
        S = Set(o for o in cand if is_compatible(o, E))
        isempty(S) || push!(sets, S)
    end
    return [S for S in sets if !any(T -> T != S && issubset(S, T), sets)]
end

function study(kind; trials = 150, seed = 11, nrange = 4:5, maxholes = 2, frac = 0.2)
    rng = MersenneTwister(seed)
    N = 0; multi = 0
    one_prox_all = 0; all_prox_all = 0; hit_one_only = 0
    corr = Dict{Tuple{Int,Int},Int}()       # (trees, distinct trees hit by one ⪯) counts
    notcompletable = 0
    while N < trials
        n = rand(rng, nrange)
        D = instance(rng, n, kind, frac)
        cells = [(i, j) for i in 1:n for j in 1:n if i != j && ismissing(D[i, j])]
        holes = kind == :directed ? length(cells) : length(cells) ÷ 2
        (1 <= holes <= maxholes) || continue
        ps = [p for p in 1:n if all(!ismissing(D[p, x]) && !ismissing(D[x, p]) for x in 1:n)]
        isempty(ps) && continue
        trees = completion_trees(D, cells)
        length(trees) >= 1 || continue
        N += 1; T = length(trees); T > 1 && (multi += 1)
        p = rand(rng, ps)
        orders = [o for o in allperms(collect(1:n)) if is_compatible(o, D)]
        words = unique(vcat([[w for w in allperms(setdiff(1:n, p))
                              if is_proximity_order([p; w], p, D, Dict(x => i for (i, x) in enumerate(o)))]
                             for o in orders]...))
        reached_all = Set{Int}(); best = 0
        for U in words
            _, k = compatible_ordering(p, U, D)
            hit = Set{Int}()
            for bits in 0:(2^k - 1)
                ch = [((bits >> i) & 1) == 1 ? :L : :R for i in 0:k-1]
                o, _ = compatible_ordering(p, U, D; choices = ch)
                is_compatible(o, D) || continue
                ts = [t for t in 1:T if o in trees[t]]
                isempty(ts) && (notcompletable += 1)
                union!(hit, ts)
            end
            union!(reached_all, hit); best = max(best, length(hit))
            corr[(T, length(hit))] = get(corr, (T, length(hit)), 0) + 1
        end
        one_prox_all += best == T
        all_prox_all += length(reached_all) == T
        T > 1 && best == 1 && (hit_one_only += 1)
    end
    println("== $kind, 1 to $maxholes holes, n in $nrange: $N instances, $multi with several PQ-trees")
    println("   some single ⪯ reaches every PQ-tree through its free-pivot orientations: $one_prox_all / $N")
    println("   all ⪯ together reach every PQ-tree: $all_prox_all / $N")
    println("   several PQ-trees but every ⪯ stays in one of them: $hit_one_only / $multi")
    println("   compatible outputs outside every completion class: $notcompletable")
    println("   (PQ-trees, PQ-trees reached by one ⪯) => number of ⪯: ",
            join(["$(k[1])→$(k[2]): $v" for (k, v) in sort(collect(corr))], ", "))
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    study(:symmetric; trials = 100, maxholes = 2, nrange = 4:5, frac = 0.15)
    study(:directed_symmissing; trials = 100, maxholes = 1)
    study(:directed; trials = 100, maxholes = 2)
end
