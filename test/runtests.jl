using Antimatroid
using Random
using Test

@testset "Antimatroid" begin
    @testset "combinatorics" begin
        @test length(allperms([1, 2, 3, 4])) == 24
        @test length(unique(allperms([1, 2, 3, 4]))) == 24
        A = falses(4, 4)
        for (i, j) in ((1, 2), (2, 3))
            A[i, j] = A[j, i] = true
        end
        @test is_connected_subset(A, [1, 2, 3])
        @test !is_connected_subset(A, [1, 3])
        @test !is_connected_subset(A, 1:4)
    end

    @testset "four points vs traces" begin
        rng = MersenneTwister(1)
        for _ in 1:20
            n = rand(rng, 3:5)
            A = random_graph(n, 0.5, rng)
            for σ in allperms(collect(1:n)), k in (:GS, :MNS, :LBFS, :LDFS)
                @test fourpoint(σ, A, k) == traces_condition(σ, A, k)
            end
        end
        @test_throws ArgumentError fourpoint([1, 2, 3], falses(3, 3), :FOO)
    end

    @testset "node search antimatroid" begin
        rng = MersenneTwister(2)
        tested = 0
        while tested < 10
            n = rand(rng, 3:6)
            A = random_graph(n, 0.5, rng)
            is_connected_subset(A, 1:n) || continue
            tested += 1
            W = nodesearch_basic_words(A, 1)
            @test greedoid_violation(language(W), n) === nothing
            F = prefix_family(W)
            @test union_closed(F)
            @test greedoid_augmentation(F)
        end
    end

    @testset "Robinson compatible ordering" begin
        rng = MersenneTwister(3)
        for _ in 1:50
            n = rand(rng, 3:7)
            D = random_robinson(n, 2, rng)
            @test is_compatible(collect(1:n), D)
            p = rand(rng, 1:n)
            U = proximity_order(p, D, rng)
            @test sort(U) == setdiff(1:n, p)
            o, k = compatible_ordering(p, U, D)
            @test sort(o) == collect(1:n)
            @test repairable(p, U, D, k)
        end
    end
end
