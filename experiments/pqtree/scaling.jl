# Size of the PQ-trees and number of compatible orders beyond brute force.
# The orders are never enumerated: orders_big reads their number on the tree
# (2^#C-nodes times the factorials of the P-node degrees, rem:overdetermined).
# Run from the repository root:
#   julia --project=experiments/pqtree experiments/pqtree/scaling.jl
include(joinpath(@__DIR__, "pqtrees.jl"))

maxpdegree(t) = (c = collect(Int, pnodeChildCounts(t)); isempty(c) ? 0 : maximum(c))
log10big(x) = Float64(log10(BigFloat(x)))
fmt(x; d = 1) = string(round(x, digits = d))

function complete_scaling(; seed = 1, ns = (20, 50, 100, 200), trials = 5)
    rng = MersenneTwister(seed)
    println("== complete dissimilarities (mean over ", trials, " instances)")
    println("kind           n  balls  time(s)  P-nodes  C-nodes  max P-degree  log10(#orders)")
    for kind in (:robinson, :plateau, :ultrametric, :directed), n in ns
        nb = 0; tm = 0.0; np = 0; nc = 0; mp = 0; lo = 0.0
        for _ in 1:trials
            π = randperm(rng, n)
            D = random_dissimilarity(kind, n, rng)[π, π]
            nb += length(balls(D))
            tm += @elapsed (t = ball_tree(D))
            t === nothing && error("a Robinson dissimilarity gave no tree")
            np += PNodeCount(t); nc += CNodeCount(t); mp = max(mp, maxpdegree(t))
            lo += log10big(orders_big(t))
        end
        println(rpad(kind, 12), lpad(n, 5), lpad(nb ÷ trials, 7), lpad(fmt(tm / trials; d = 4), 9),
                lpad(fmt(np / trials), 9), lpad(fmt(nc / trials), 9), lpad(mp, 14), lpad(fmt(lo / trials), 16))
    end
end

function missing_scaling(; seed = 2, ns = (8, 16, 24, 32), trials = 10)
    rng = MersenneTwister(seed)
    println("== missing entries: union of the PQ-trees of the completion classes (mean over ", trials, " instances)")
    println("kind           n  holes  log10(candidates)  branches  PQ-trees (mean, max)  log10(#orders)  time(s)")
    for kind in (:plateau, :ultrametric), n in ns, holes in 1:3
        nt = Int[]; tm = 0.0; br = 0; lp = 0.0; lo = 0.0
        for _ in 1:trials
            D = incomplete_robinson(n, holes, rng; kind)
            st = Dict{Symbol, Any}()
            tm += @elapsed (U = completion_union(D; stats = st))
            push!(nt, length(U)); br += st[:branches]; lp += log10big(st[:product])
            lo += log10big(sum(orders_big, U; init = big(0)))
        end
        println(rpad(kind, 12), lpad(n, 5), lpad(holes, 7), lpad(fmt(lp / trials), 19), lpad(br ÷ trials, 10),
                lpad("$(fmt(sum(nt) / trials; d = 2)), $(maximum(nt))", 22), lpad(fmt(lo / trials), 16),
                lpad(fmt(tm / trials; d = 3), 9))
    end
    println("(log10(#orders): of the sum of the orders of the trees, an upper bound of the union)")
end

complete_scaling()
missing_scaling()
