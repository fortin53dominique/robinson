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

    @testset "missing entries" begin
        D = Matrix{Union{Int,Missing}}([0 1 4 5; 1 0 2 4; 4 2 0 9; 5 4 9 0])
        @test !is_compatible([1, 2, 3, 4], D)       # d(2,4)=4 < d(3,4)=9
        D[3, 4] = D[4, 3] = missing
        @test is_compatible([1, 2, 3, 4], D)        # the faulty inequalities are unknown
        # one missing entry of a triple leaves the other inequality checked:
        # 1 < 2 < 3 with d(2,3) missing still requires d(1,3) ≥ d(1,2)
        E = Matrix{Union{Int,Missing}}([0 3 1; 3 0 missing; 1 missing 0])
        @test !is_compatible([1, 2, 3], E)          # d(1,3)=1 < d(1,2)=3
        @test is_compatible([2, 1, 3], E)
        @test !is_compatible([1, 3, 2, 4], D)       # d(1,2)=1 < d(1,3)=4
        @test side_relation(1, D, 3, 4) == :undecided

        rng = MersenneTwister(4)
        for _ in 1:50
            n = rand(rng, 3:7)
            p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < 0.3 && (D[i, j] = D[j, i] = missing)
            end
            @test is_compatible(collect(1:n), D)
            U = proximity_order(p, D, rng)
            o, k = compatible_ordering(p, U, D)
            @test sort(o) == collect(1:n)
            @test repairable(p, U, D, k)
        end

        # An element left undecided by the tripartition (d(3,4) missing) must
        # be inserted at its rank, not appended after a nearer one.
        D = Matrix{Union{Int,Missing}}([0 1 4 5; 1 0 2 4; 4 2 0 0; 5 4 0 0])
        D[3, 4] = D[4, 3] = missing
        o, k = compatible_ordering(1, [2, 3, 4], D)
        @test o == [1, 2, 3, 4] || o == [4, 3, 2, 1]
        @test is_compatible(o, D)
    end

    @testset "asymmetric dissimilarities" begin
        rng = MersenneTwister(5)
        for _ in 1:50
            n = rand(rng, 3:7)
            D = random_robinson_directed(n, 3, rng)
            @test is_compatible(collect(1:n), D)
            @test is_compatible(collect(n:-1:1), D)
            # decided side relations agree with the natural order
            for p in 1:n, x in 1:n, y in 1:n
                (p == x || p == y || x == y) && continue
                t = side_relation(p, D, x, y)
                t == :undecided && continue
                @test (t == :same) == ((x < p) == (y < p))
            end
            p = rand(rng, 1:n)
            U = proximity_order(p, D, rng)
            o, k = compatible_ordering(p, U, D)
            @test sort(o) == collect(1:n)
            @test repairable(p, U, D, k)
        end
        # the backward inequality is checked
        D = [0 1 2; 1 0 1; 1 2 0]          # d(3,1)=1 < d(3,2)=2
        @test !is_compatible([1, 2, 3], D)
    end
end
