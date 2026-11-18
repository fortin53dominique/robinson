# PQ-trees from pq_tree versus brute force on small instances.
# Run from the repository root:
#   julia --project=experiments/pqtree experiments/pqtree/runtests.jl
using Test
include(joinpath(@__DIR__, "pqtrees.jl"))

brute(D) = Set(o for o in allperms(collect(1:size(D, 1))) if is_compatible(o, D))
permuted(D, π) = D[π, π]
const KINDS = (:robinson, :plateau, :ultrametric, :directed)

@testset "PQ-trees of Robinson dissimilarities" begin
    rng = MersenneTwister(1)

    @testset "complete, $kind" for kind in KINDS
        many = 0
        for _ in 1:60
            n = rand(rng, 3:7)
            D = permuted(random_dissimilarity(kind, n, rng), randperm(rng, n))
            t = ball_tree(D)
            S = brute(D)
            @test t !== nothing
            @test frontier(t) == S
            @test orders_big(t) == length(S)
            @test all(o -> isadmitted(t, o), S)
            many += length(S) > 2
        end
        kind in (:plateau, :ultrametric) && @test many >= 15   # P-nodes: more than one order and its reversal
        println("complete $kind: $many of 60 instances with more than 2 compatible orders")
        flush(stdout)
    end

    @testset "not Robinson: no tree" begin
        for _ in 1:200
            n = rand(rng, 4:6)
            M = rand(rng, 1:4, n, n); D = M + M'
            for i in 1:n; D[i, i] = 0; end
            t = ball_tree(D); S = brute(D)
            @test (t === nothing) == isempty(S)
            t === nothing || @test frontier(t) == S
        end
    end

    @testset "completable is is_compatible on complete dissimilarities" begin
        for _ in 1:30
            n = rand(rng, 4:6)
            D = permuted(random_dissimilarity(rand(rng, KINDS), n, rng), randperm(rng, n))
            @test all(o -> completable(o, D) == is_compatible(o, D), allperms(collect(1:n)))
        end
    end

    @testset "missing entries, $kind: union of the PQ-trees of the completion classes" for kind in KINDS
        ntrees = Int[]
        for _ in 1:40
            # an asymmetric missing pair is two independent unknowns: one pair only
            n = rand(rng, 4:6); holes = kind == :directed ? 1 : rand(rng, 1:3)
            D = permuted(incomplete_robinson(n, holes, rng; kind), randperm(rng, n))
            U = completion_union(D)
            push!(ntrees, length(U))
            expected = Set(o for o in allperms(collect(1:n)) if completable(o, D))
            @test reduce(union!, (frontier(t) for t in U); init = Set{Vector{Int}}()) == expected
            @test !any(issubtree(a, b) for a in U, b in U if a !== b)        # maximal trees
        end
        flush(stdout)
        println("missing entries $kind: PQ-trees in the union, mean $(round(sum(ntrees) / length(ntrees), digits = 2)), max $(maximum(ntrees))")
    end
end
