# PSTree prototype (experiments/pstree.jl) against the exact set of
# compatible orders, on random integer Robinson dissimilarities with missing
# entries outside row p (4 ≤ |E| ≤ 7, brute force).
#
# For each rate: soundness (every compatible order is on the frontier),
# exactness (frontier = compatible orders), with and without the balls of the
# complete rows, the mean ratio |frontier| / |compatible|, the mean number
# of sectors after inserting all rows, and the mean number of orientations
# of the sectors that keep at least one order.
#
# Run from the repository root:  julia --project=. experiments/pstree_experiment.jl

using Random
include("pstree.jl")

function check_counterexample()
    D = Matrix{Union{Int,Missing}}([0 1 2 1; 1 0 0 1; 2 0 0 1; 1 1 1 0])
    D[2, 3] = D[3, 2] = missing
    T = PSTree(1, 4)
    for q in 2:4; insert_row!(T, q, D); end
    F, c, _ = frontier(T, D)
    println("paper's counterexample, p = 1: sectors ", c, ", frontier ",
            sort(join.(collect(F))), ", exact ", F == compatible_set(D))
end

function main()
    check_counterexample()
    rng = MersenneTwister(30)
    println("rate  inst | sound exact exact(no balls) | ratio  sectors kept/orient | non-Robinson")
    for rate in (0.0, 0.1, 0.3, 0.5)
        inst = 0; sound = 0; exact = 0; exact_nb = 0; ratio = 0.0
        nsec = 0; kept = 0; orient = 0; contra = 0
        while inst < 1000
            n = rand(rng, 4:7); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            inst += 1
            T = PSTree(p, n)
            for q in shuffle(rng, setdiff(1:n, p)); insert_row!(T, q, D); end
            contra += T.contradiction
            C = compatible_set(D)
            F, c, k = frontier(T, D)
            Fnb, _, _ = frontier(T, D; balls = false)
            sound += issubset(C, F); exact += (F == C); exact_nb += (Fnb == C)
            ratio += length(F) / length(C)
            nsec += c; kept += k; orient += 2^(c - 1)
        end
        println(rpad(rate, 5), lpad(inst, 5), " | ", lpad(sound, 5), lpad(exact, 6),
                lpad(exact_nb, 16), " | ", lpad(round(ratio / inst; digits = 3), 6),
                lpad(round(nsec / inst; digits = 2), 8),
                lpad(string(round(kept / inst; digits = 2), "/", round(orient / inst; digits = 2)), 15),
                " | ", lpad(contra, 5))
    end
end

main()
