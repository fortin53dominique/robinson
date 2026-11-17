# Run from the repository root:  julia --project=. experiments/ties_counterexample.jl

using Antimatroid, Random
function main()
    rng = MersenneTwister(5); best = nothing
    for _ in 1:20000
        n = rand(rng, 3:5); p = rand(rng, 1:n)
        D = random_robinson(n, rand(rng, 1:3), rng)
        U = sort(shuffle(rng, setdiff(1:n, p)), by = x -> D[p, x])
        o, k = compatible_ordering(p, U, D)
        if !repairable(p, U, D, k) && (best === nothing || n < best[1])
            best = (n, p, U, D, o, k)
        end
    end
    n, p, U, D, o, k = best
    @show n p U o k
    display(D); println()
    # U is a valid proximity order (non decreasing distance to p)
    println("issorted(U, by = x -> D[p, x]) = ", issorted(U, by = x -> D[p, x]))
end
main()
