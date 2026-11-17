# Run from the repository root:  julia --project=. experiments/missing_repairable.jl

using Antimatroid, Random
function main()
    rng = MersenneTwister(11); tot=0; nat=0; comp=0; rep=0
    for _ in 1:500
        n = rand(rng, 3:7); p = rand(rng, 1:n)
        D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
        for i in 1:n, j in i+1:n
            (i == p || j == p) && continue
            rand(rng) < 0.3 && (D[i,j] = D[j,i] = missing)
        end
        tot += 1
        is_compatible(collect(1:n), D) && (nat += 1)
        U = proximity_order(p, D, rng)
        o, k = compatible_ordering(p, U, D)
        is_compatible(o, D) && (comp += 1)
        repairable(p, U, D, k) && (rep += 1)
    end
    @show tot nat comp rep
end
main()
