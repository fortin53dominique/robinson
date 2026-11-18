# PQ-trees from pq_tree versus brute force on small instances.
# Run from the repository root:
#   julia --project=experiments/pqtree experiments/pqtree/runtests.jl
using Test
include(joinpath(@__DIR__, "pqtrees.jl"))

brute(D) = Set(o for o in allperms(collect(1:size(D, 1))) if is_compatible(o, D))
completable(D) = reduce(union!, (brute(E) for E in completions(D)); init = Set{Vector{Int}}())
permuted(D, π) = D[π, π]

@testset "PQ-trees of Robinson dissimilarities" begin
    rng = MersenneTwister(1)

    @testset "complete symmetric" begin
        for _ in 1:200
            n = rand(rng, 3:7)
            D = permuted(random_robinson(n, rand(rng, 1:3), rng), randperm(rng, n))
            t = ball_tree(D)
            S = brute(D)
            @test t !== nothing
            @test frontier(t) == S
            @test orders_big(t) == length(S)
            @test all(o -> isadmitted(t, o), S)
        end
    end

    @testset "complete asymmetric (prop:directedballs)" begin
        for _ in 1:200
            n = rand(rng, 3:7)
            D = permuted(random_robinson_directed(n, rand(rng, 1:3), rng), randperm(rng, n))
            t = ball_tree(D)
            @test t !== nothing && frontier(t) == brute(D)
        end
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

    @testset "missing entries: union over completion classes" begin
        ntrees = Int[]
        for _ in 1:150
            n = rand(rng, 4:6); holes = rand(rng, 1:2)
            D = incomplete_robinson(n, holes, rng)
            D = permuted(D, randperm(rng, n))
            U = completion_union(D)
            push!(ntrees, length(U))
            @test reduce(union!, (frontier(t) for t in U); init = Set{Vector{Int}}()) == completable(D)
            # maximal: no tree of the union is included in another one
            @test !any(issubtree(a, b) for a in U, b in U if a !== b)
        end
        println("missing entries: PQ-trees in the union, mean $(round(sum(ntrees) / length(ntrees), digits = 2)), max $(maximum(ntrees))")
    end
end
