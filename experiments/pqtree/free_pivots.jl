# Free pivots of compatible_ordering versus the PQ-trees of the completion
# classes, beyond the sizes reachable by brute force (free_pivots_pq.jl uses
# n = 4 or 5). For each instance (row p complete, ⪯ breaking ties according
# to the natural compatible order), all orientations of the free pivots are
# run; each output compatible with the known entries is located in the PQ-trees
# of the union with isadmitted, without enumerating their orders. An output
# outside every PQ-tree is compatible with the known entries without admitting
# a compatible completion.
# Run from the repository root:
#   julia --project=experiments/pqtree experiments/pqtree/free_pivots.jl
include(joinpath(@__DIR__, "pqtrees.jl"))

function free_pivots_vs_pqtrees(; seed = 3, ns = (6, 8, 10, 12), trials = 50, holes = 1:2, maxfree = 12)
    rng = MersenneTwister(seed)
    println("== free pivots versus PQ-trees (", trials, " instances per row)")
    println("kind           n  holes  free pivots  PQ-trees  outputs  in a PQ-tree  outside  all PQ-trees reached  skipped")
    for kind in (:plateau, :ultrametric), n in ns, h in holes
        T = 0; K = 0; outs = 0; inside = 0; outside = 0; reached = 0; skipped = 0
        for _ in 1:trials
            p = rand(rng, 1:n)
            D = incomplete_robinson(n, h, rng; kind, avoid = p)
            U = proximity_order(p, D, rng)
            _, k = compatible_ordering(p, U, D)
            if k > maxfree
                skipped += 1; continue
            end
            trees = completion_union(D)
            T += length(trees); K += k; hit = Set{Int}()
            for bits in 0:(2^k - 1)
                ch = [((bits >> i) & 1) == 1 ? :L : :R for i in 0:k-1]
                o, _ = compatible_ordering(p, U, D; choices = ch)
                is_compatible(o, D) || continue
                outs += 1
                ts = [i for (i, t) in enumerate(trees) if isadmitted(t, o)]
                isempty(ts) ? (outside += 1) : (inside += 1)
                union!(hit, ts)
            end
            reached += length(hit) == length(trees)
        end
        done = trials - skipped
        println(rpad(kind, 12), lpad(n, 5), lpad(h, 7), lpad(string(round(K / max(done, 1), digits = 1)), 13),
                lpad(T, 10), lpad(outs, 9), lpad(inside, 14), lpad(outside, 9),
                lpad("$reached / $done", 22), lpad(skipped, 9))
    end
end

free_pivots_vs_pqtrees()
