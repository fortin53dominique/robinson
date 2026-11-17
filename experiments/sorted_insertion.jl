# Compares the algorithm before the fix (elements appended in processing
# order, "old") with a variant in which each side (L, R) is kept sorted ("new").
#
#   insertion = :rank      sort by decreasing rank in ⪯ (now in the package)
#   insertion = :distance  sort by decreasing d(p, x), ties in append order
#   ties = :compatible     ⪯ from `proximity_order` (ties broken according to
#                          the natural compatible order, as ⪯ requires)
#   ties = :random         ⪯ with distance ties broken at random
#
# Run from the repository root:  julia --project=. experiments/sorted_insertion.jl

include("variants.jl")

function run(; frac, insertion = :rank, ties = :compatible, trials = 2000, seed = 11, nmax = 7)
    rng = MersenneTwister(seed)
    st = Dict(:same => 0, :old_comp => 0, :new_comp => 0, :old_rep => 0, :new_rep => 0)
    fails = Any[]
    for _ in 1:trials
        n = rand(rng, 3:nmax); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, 1:3), rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < frac && (D[i, j] = D[j, i] = missing)
        end
        U = ties == :compatible ? proximity_order(p, D, rng) :
            sort(shuffle(rng, setdiff(1:n, p)), by = x -> D[p, x])
        o1, k1 = compatible_ordering_variant(p, U, D; insertion = :append)
        o2, k2 = compatible_ordering_variant(p, U, D; insertion)
        st[:same] += o1 == o2
        st[:old_comp] += is_compatible(o1, D)
        st[:new_comp] += is_compatible(o2, D)
        st[:old_rep] += repairable_variant(p, U, D, k1; insertion = :append)
        r2 = repairable_variant(p, U, D, k2; insertion)
        st[:new_rep] += r2
        r2 || push!(fails, (n = n, nm = count(ismissing, D) ÷ 2, p = p, U = U, D = D, k = k2))
    end
    return st, fails
end

for (insertion, ties) in ((:rank, :compatible), (:distance, :compatible), (:rank, :random))
    println("== insertion = $insertion, ties = $ties ==")
    for frac in (0.0, 0.1, 0.3, 0.5)
        st, fails = run(; frac, insertion, ties)
        println("missing ≈ $frac : ", sort(collect(st)), "  new version failures = ", length(fails))
        if !isempty(fails)
            f = sort(fails, by = x -> (x.n, x.nm))[1]
            println("  smallest failure: n=$(f.n) missing=$(f.nm) p=$(f.p) U=$(f.U) k=$(f.k)")
            display(f.D); println()
        end
    end
end
