# Exports instances (random Robinson and ultrametric) and their normalized PSTree (local templates, canonical
# form) for the C++ PSTree tests of the pc-tree repository.
#
# Run from the repository root:
#   julia --project=. experiments/pstree_export.jl ../pc-tree/test/data/pstree_cases.txt
#
# Format: per instance, a line "n p" (p is 1-based), n lines of row entries
# ("*" for a missing entry), then a line with the canonical tree.

using Random
include("pstree.jl")

function main(path)
    rng = MersenneTwister(33)
    open(path, "w") do io
        for kind in (:random, :ultrametric), rate in (0.0, 0.1, 0.3, 0.5), _ in 1:300
            n = rand(rng, 4:8); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(kind == :random ? random_robinson(n, 2, rng) :
                                           random_ultrametric(n, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            T = PSTree(p, n)
            for q in setdiff(1:n, p); insert_row!(T, q, D); end
            infer_local!(T, D)
            println(io, n, " ", p)
            for i in 1:n
                println(io, join([ismissing(D[i, j]) ? "*" : string(D[i, j]) for j in 1:n], " "))
            end
            println(io, canonical(normalize(T, D; n5 = :local)))
        end
    end
end

main(ARGS[1])
