# Algorithm 6.2 (sortByBipartition) of Carmona, Chepoi, Naves, Préa,
# "Modules in Robinson spaces", arXiv:2203.12386v3, compared with
# `compatible_ordering` (Antimatroid.jl). Run from the repository root:
#   julia --project=. experiments/ccnp_bipartition.jl

using Antimatroid, Random

# U: X \ {p} in increasing p-proximity order. `choose(q)` returns :L or :R for
# a point q still undecided when it becomes the pivot (Line 4).
function sort_by_bipartition(p, U, D; choose = q -> :R)
    L = Int[]; R = Int[]; undecided = reverse(collect(U)); arbitrary = 0
    for q in reverse(U)                                  # decreasing order
        if q in undecided
            arbitrary += 1
            choose(q) == :R ? pushfirst!(R, q) : pushfirst!(L, q)
            filter!(!=(q), undecided)
        end
        qL = q in L
        skipped = Int[]
        for x in copy(undecided)                         # first to last
            filter!(!=(x), undecided)
            if D[x, q] == D[p, q]
                pushfirst!(skipped, x)
            else
                if (D[x, q] < D[p, q] && qL) || (D[x, q] > D[p, q] && !qL)
                    pushfirst!(L, x); prepend!(R, skipped)
                else
                    pushfirst!(R, x); prepend!(L, skipped)
                end
                skipped = Int[]
            end
        end
        undecided = reverse(skipped)
    end
    return [reverse(L); p; R], arbitrary
end

function main()
    rng = MersenneTwister(5)
    N = 0; ccnp_ok = 0; ccnp_arb = 0; ours_default = 0; ours_free = 0; ours_rep = 0
    for _ in 1:3000
        n = rand(rng, 3:8); p = rand(rng, 1:n)
        D = random_robinson(n, rand(rng, 1:3), rng)
        U = proximity_order(p, D, rng)
        N += 1
        # Sorting by bipartition with random arbitrary choices
        o, a = sort_by_bipartition(p, U, D; choose = q -> rand(rng, (:L, :R)))
        ccnp_ok += is_compatible(o, D); ccnp_arb += a
        o2, k = compatible_ordering(p, U, D)
        ours_default += is_compatible(o2, D); ours_free += k
        ours_rep += repairable(p, U, D, k)
    end
    println("instances: $N")
    println("sortByBipartition, random arbitrary choices: compatible $ccnp_ok, arbitrary choices $ccnp_arb")
    println("compatible_ordering, default orientation: compatible $ours_default, free pivots $ours_free, repairable $ours_rep")
end
main()

# Worked example of the paper (Figure 6.1, left), points relabelled 1..9 in
# the 1-proximity order 1 ≺ 17 ≺ 9 ≺ 10 ≺ 6 ≺ 4 ≺ 13 ≺ 7 ≺ 19.
function paper_example()
    labels = [1, 17, 9, 10, 6, 4, 13, 7, 19]
    up = [0 4 4 8 8 9 9 9 10;
          0 0 6 7 8 9 9 9 10;
          0 0 0 8 9 9 9 9 10;
          0 0 0 0 7 9 9 9 10;
          0 0 0 0 0 9 9 9 10;
          0 0 0 0 0 0 6 9 8;
          0 0 0 0 0 0 0 9 5;
          0 0 0 0 0 0 0 0 11;
          0 0 0 0 0 0 0 0 0]
    D = up + up'
    choice = Dict(9 => :L, 5 => :R)            # 19 ∈ L, 6 ∈ R as in the paper
    o, _ = sort_by_bipartition(1, collect(2:9), D; choose = q -> choice[q])
    println("paper example: ", labels[o], ", compatible = ", is_compatible(o, D))
end
paper_example()
