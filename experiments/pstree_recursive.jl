# Recursive PSTrees (experiments/pstree.jl): every S-node is replaced by the
# PSTree of the submatrix of its block, around a pivot whose row is known on the
# block, chosen arbitrarily (:complete) or as a corner (largest value, :corner).
# Random Robinson and ultrametric instances, entries removed at random outside
# row p, 4 ≤ |E| ≤ 7; incomplete rows and rows known on blocks are used
# (infer_local! incomplete, n5 = :blocks).
#
# For each generator and rate, without recursion / :complete / :corner:
# soundness (brute force), exactness, trees without S-node, mean number of
# elements in S-nodes.
#
# Run from the repository root:  julia --project=. experiments/pstree_recursive.jl

using Random
include("pstree.jl")

function main()
    rng = MersenneTwister(36)
    println("generator    rate | sound          exact          PC-tree        S-elements      (none / complete / corner)")
    for kind in (:random, :ultrametric), rate in (0.1, 0.3, 0.5)
        N = 500; st = zeros(Int, 3, 3); se = zeros(3)
        for _ in 1:N
            n = rand(rng, 4:7); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(kind == :random ? random_robinson(n, 2, rng) :
                                           random_ultrametric(n, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            C = compatible_set(D)
            T = PSTree(p, n); for q in setdiff(1:n, p); insert_row!(T, q, D); end
            infer_local!(T, D; incomplete = true)
            v0 = normalize(T, D; n5 = :blocks)
            for (k, piv) in enumerate((:none, :complete, :corner))
                lay = layers(T, D)
                v = piv === :none ? v0 : recurse(v0, D, lay, p; pivot = piv)
                F = Set(canon(σ) for σ in node_orders(v, lay))
                st[k, 1] += issubset(C, F); st[k, 2] += (C == F); st[k, 3] += count_kind(v, :S) == 0
                se[k] += s_elems(v)
            end
        end
        f(c) = join(st[:, c], "/")
        println(rpad(kind, 12), lpad(rate, 5), " | ", rpad(f(1), 15), rpad(f(2), 15), rpad(f(3), 15),
                join(round.(se ./ N; digits = 3), "/"))
    end
end

main()
