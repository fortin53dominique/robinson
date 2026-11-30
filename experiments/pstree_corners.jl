# Incomplete rows in the PSTree (experiments/pstree.jl), justified by the corner
# lemma (the known entries of a row do not decrease away from it on each side):
#  (1) complete rows only;
#  (2) templates A and B on the balls of every row restricted to its known entries;
#  (3) (2) and N5–N7 with the balls of the rows complete on the leaves of each
#      S-node (`:blocks`). Random Robinson and ultrametric
# instances, entries removed at random outside row p, 4 ≤ |E| ≤ 7.
#
# For each generator and rate: soundness (every compatible order is an order of
# the normalized tree, brute force), exactness, trees without S-node, mean
# number of sectors and of S-nodes, with complete rows only / with all rows.
#
# Run from the repository root:  julia --project=. experiments/pstree_corners.jl

using Random
include("pstree.jl")

function main()
    rng = MersenneTwister(35)
    println("generator    rate | sound          exact          PC-tree        S-nodes            ((1) / (2) / (3))")
    for kind in (:random, :ultrametric), rate in (0.1, 0.3, 0.5)
        N = 500; st = zeros(Int, 3, 3); sn = zeros(3)
        for _ in 1:N
            n = rand(rng, 4:7); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(kind == :random ? random_robinson(n, 2, rng) :
                                           random_ultrametric(n, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            C = compatible_set(D)
            for (k, (inc, mode)) in enumerate(((false, :local), (true, :local), (true, :blocks)))
                T = PSTree(p, n); for q in setdiff(1:n, p); insert_row!(T, q, D); end
                infer_local!(T, D; incomplete = inc)
                v = normalize(T, D; n5 = mode)
                F = Set(canon(σ) for σ in node_orders(v, layers(T, D)))
                st[k, 1] += issubset(C, F); st[k, 2] += (C == F); st[k, 3] += count_kind(v, :S) == 0
                sn[k] += count_kind(v, :S)
            end
        end
        f(c) = join(st[:, c], "/")
        println(rpad(kind, 12), lpad(rate, 5), " | ", rpad(f(1), 15), rpad(f(2), 15), rpad(f(3), 15),
                join(round.(sn ./ N; digits = 3), "/"))
    end
end

main()
