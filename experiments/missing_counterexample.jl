# Smallest instance on which the algorithm before the fix (elements appended
# in processing order) cannot be repaired; the package version handles it.
#
# Run from the repository root:  julia --project=. experiments/missing_counterexample.jl

include("variants.jl")
function main()
    rng = MersenneTwister(11)
    best = nothing
    for _ in 1:5000
        n = rand(rng, 3:5); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < 0.3 && (D[i,j] = D[j,i] = missing)
        end
        U = proximity_order(p, D, rng)
        o, k = compatible_ordering_variant(p, U, D; insertion = :append)
        if !repairable_variant(p, U, D, k; insertion = :append)
            nm = count(ismissing, D) ÷ 2
            if best === nothing || (n, nm) < (best[1], best[2])
                best = (n, nm, p, U, D, o, k)
            end
        end
    end
    n, nm, p, U, D, o, k = best
    @show n nm p U o k
    display(D); println()
    o_new, k_new = compatible_ordering(p, U, D)
    println("package version: ", o_new, ", compatible = ", is_compatible(o_new, D))
end
main()
