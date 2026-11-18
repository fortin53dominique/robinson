# Size of the PQ-trees and number of compatible orders beyond brute force.
# The orders are never enumerated: orders_big reads their number on the tree
# (2^#C-nodes times the factorials of the P-node degrees, rem:overdetermined).
# Run from the repository root:
#   julia --project=experiments/pqtree experiments/pqtree/scaling.jl
include(joinpath(@__DIR__, "pqtrees.jl"))

maxpdegree(t) = (c = collect(Int, pnodeChildCounts(t)); isempty(c) ? 0 : maximum(c))

function complete_scaling(; seed = 1, ns = (20, 50, 100, 200), trials = 5)
    rng = MersenneTwister(seed)
    println("== complete dissimilarities (", trials, " instances per row)")
    println("kind        n  maxinc  balls  time(s)  P-nodes  C-nodes  max P-degree  log10(#orders)")
    for kind in (:symmetric, :directed), n in ns, maxinc in (1, 3)
        nb = 0; tm = 0.0; np = 0; nc = 0; mp = 0; lo = 0.0
        for _ in 1:trials
            D0 = kind == :directed ? random_robinson_directed(n, maxinc, rng) : random_robinson(n, maxinc, rng)
            π = randperm(rng, n); D = D0[π, π]
            nb += length(balls(D))
            tm += @elapsed (t = ball_tree(D))
            t === nothing && error("a Robinson dissimilarity gave no tree")
            np += PNodeCount(t); nc += CNodeCount(t); mp = max(mp, maxpdegree(t))
            lo += Float64(log10(BigFloat(orders_big(t))))
        end
        println(rpad(kind, 10), lpad(n, 4), lpad(maxinc, 8), lpad(nb ÷ trials, 7),
                lpad(round(tm / trials, digits = 4), 9), lpad(round(np / trials, digits = 1), 9),
                lpad(round(nc / trials, digits = 1), 9), lpad(mp, 14), lpad(round(lo / trials, digits = 1), 16))
    end
end

function missing_scaling(; seed = 2, ns = (8, 12, 16), trials = 20)
    rng = MersenneTwister(seed)
    println("== missing entries: union of the PQ-trees of the completion classes (", trials, " instances per row)")
    println("  n  holes  completions  PQ-trees (mean, max)  time(s)")
    for n in ns, holes in 1:3
        nt = Int[]; tm = 0.0; nc = 0
        for _ in 1:trials
            D = incomplete_robinson(n, holes, rng)
            nc += length(collect(completions(D)))
            tm += @elapsed (U = completion_union(D))
            push!(nt, length(U))
        end
        println(lpad(n, 3), lpad(holes, 7), lpad(nc ÷ trials, 13),
                lpad("$(round(sum(nt) / trials, digits = 2)), $(maximum(nt))", 22),
                lpad(round(tm / trials, digits = 3), 9))
    end
end

complete_scaling()
missing_scaling()
