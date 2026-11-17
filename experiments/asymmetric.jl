# Asymmetric (directed) Robinson dissimilarities: tripartition versus the two
# symmetrizations that a PQ-tree approach would intersect. Run from the
# repository root:  julia --project=. experiments/asymmetric.jl

using Antimatroid, Random

# (a) Symmetrizations. Compatible orders of D versus the intersection of the
# compatible orders of two symmetric dissimilarities, D presented in a random
# indexing: upper/lower triangular parts of that indexing, and max/min of
# d(x,y), d(y,x).
function symmetrizations(; trials = 300, seed = 1)
    rng = MersenneTwister(seed)
    ul_sub = 0; ul_eq = 0; mm_sub = 0; mm_eq = 0
    for _ in 1:trials
        n = rand(rng, 4:6)
        π = randperm(rng, n)
        D = random_robinson_directed(n, rand(rng, 1:3), rng)[π, π]
        U = [i < j ? D[i, j] : (i > j ? D[j, i] : 0) for i in 1:n, j in 1:n]
        L = [i > j ? D[i, j] : (i < j ? D[j, i] : 0) for i in 1:n, j in 1:n]
        Mx = max.(D, D'); Mn = min.(D, D')
        perms = allperms(collect(1:n))
        C  = Set(o for o in perms if is_compatible(o, D))
        CU = Set(o for o in perms if is_compatible(o, U) && is_compatible(o, L))
        CM = Set(o for o in perms if is_compatible(o, Mx) && is_compatible(o, Mn))
        ul_sub += issubset(C, CU); ul_eq += C == CU
        mm_sub += issubset(C, CM); mm_eq += C == CM
    end
    println("(a) $trials directed Robinson dissimilarities in a random indexing (n from 4 to 6)")
    println("    upper/lower symmetrization: compatible(D) ⊆ intersection $ul_sub, equal $ul_eq")
    println("    max/min symmetrization:     compatible(D) ⊆ intersection $mm_sub, equal $mm_eq")
end

# (a') max/min is only a relaxation: forward and backward parts Robinson
# along two different orders
function maxmin_relaxation(; trials = 3000, seed = 2)
    rng = MersenneTwister(seed); bad = 0; ex = nothing
    for _ in 1:trials
        n = rand(rng, 4:6)
        F = random_robinson(n, rand(rng, 1:4), rng); B = random_robinson(n, rand(rng, 1:4), rng)
        σ = rand(rng) < 0.5 ? collect(1:n) : randperm(rng, n); B = B[σ, σ]
        D = zeros(Int, n, n)
        for i in 1:n, j in i+1:n; D[i, j] = F[i, j]; D[j, i] = B[i, j]; end
        π = randperm(rng, n); D = D[π, π]
        Mx = max.(D, D'); Mn = min.(D, D')
        perms = allperms(collect(1:n))
        extra = [o for o in perms if is_compatible(o, Mx) && is_compatible(o, Mn) && !is_compatible(o, D)]
        if !isempty(extra)
            bad += 1; ex === nothing && (ex = (D, extra[1]))
        end
    end
    println("(a') max/min accepts orders that are not compatible with D on $bad / $trials adversarial instances")
    ex === nothing || println("     e.g. D = ", join([join(ex[1][i, :], " ") for i in 1:size(ex[1], 1)], " ; "), ", order ", ex[2])
end

# (b) Tripartition on directed dissimilarities, with missing entries outside row p
function directed_tripartition(; trials = 2000, seed = 3)
    for frac in (0.0, 0.1, 0.3)
        rng = MersenneTwister(seed); dflt = 0; some = 0; free = 0
        for _ in 1:trials
            n = rand(rng, 3:8); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson_directed(n, rand(rng, 1:3), rng))
            for i in 1:n, j in 1:n
                (i == j || i == p || j == p) && continue
                rand(rng) < frac && (D[i, j] = missing)
            end
            U = proximity_order(p, D, rng)
            o, k = compatible_ordering(p, U, D)
            dflt += is_compatible(o, D); some += repairable(p, U, D, k); free += k
        end
        println("(b) directed, missing ≈ $(Int(100frac)) %: default orientation $dflt, some orientation $some / $trials, free pivots $free")
    end
end

# (c) Running time of compatible_ordering (default orientation) on complete
# directed and symmetric dissimilarities
function timing(; sizes = (100, 200, 400, 800), seed = 4)
    rng = MersenneTwister(seed)
    compatible_ordering(1, [2, 3], random_robinson_directed(3, 2, rng))   # compile
    println("(c) running time of compatible_ordering (median of 5 runs, complete matrices)")
    for n in sizes
        for (name, gen) in (("directed", random_robinson_directed), ("symmetric", random_robinson)), maxinc in (3, 1)
            D = gen(n, maxinc, rng); p = rand(rng, 1:n); U = proximity_order(p, D, rng)
            ts = [(@elapsed compatible_ordering(p, U, D)) for _ in 1:5]
            _, k = compatible_ordering(p, U, D)
            println("    n = $n, $name, increments ≤ $maxinc: $(round(1000 * sort(ts)[3], digits = 2)) ms, free pivots $k")
        end
    end
end

# (c') Worst case: all side relations undecided (constant off-diagonal
# entries, every order compatible): every point is a free pivot and each
# iteration scans the placed and unplaced points, hence Θ(n²) tests.
function timing_flat(; sizes = (100, 200, 400, 800, 1600))
    println("(c') constant dissimilarity (all side relations undecided)")
    for n in sizes
        D = [i == j ? 0 : 1 for i in 1:n, j in 1:n]; p = 1; U = collect(2:n)
        compatible_ordering(p, U[1:2], D)
        ts = [(@elapsed compatible_ordering(p, U, D)) for _ in 1:3]
        _, k = compatible_ordering(p, U, D)
        println("    n = $n: $(round(1000 * sort(ts)[2], digits = 1)) ms, free pivots $k")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    symmetrizations(); maxmin_relaxation(); directed_tripartition(); timing(); timing_flat()
end
