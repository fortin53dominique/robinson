# Algorithm before the fix (elements appended in processing order) versus
# the package version (sorted by rank in ⪯), with about 30 % missing entries.
#
# Run from the repository root:  julia --project=. experiments/missing_repairable.jl

include("variants.jl")
function main()
    rng = MersenneTwister(11); tot=0; nat=0; comp=0; rep=0; comp_new=0; rep_new=0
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
        o, k = compatible_ordering_variant(p, U, D; insertion = :append)
        is_compatible(o, D) && (comp += 1)
        repairable_variant(p, U, D, k; insertion = :append) && (rep += 1)
        o, k = compatible_ordering(p, U, D)
        is_compatible(o, D) && (comp_new += 1)
        repairable(p, U, D, k) && (rep_new += 1)
    end
    @show tot nat comp rep comp_new rep_new
end
main()
