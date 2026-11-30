# Normalization of the S-nodes of the PSTree prototype (experiments/pstree.jl):
# rules N1 (single sector → C-node), N2 (undecided elements of one layer →
# P-node), N3 (other clusters stay S-nodes), N4 (relative orientation of
# two sectors inferred from the balls of the complete rows), N5 (an
# undecided element always next to the inner block joins it in a P-node) and
# N6 (an undecided element always at an end goes outside in a P-node).
#
# Checks, on random integer Robinson dissimilarities (4 ≤ |E| ≤ 7, entries
# removed at random outside row p):
#  - faithfulness: the normalized tree (N1–N3) has the same frontier as the
#    S-node of pivot p before normalization;
#  - N4 keeps every order compatible with the balls of the complete rows;
#  - N5–N6 keep every such order;
#  - how often the normalized tree has no S-node (it is then a PC-tree), after
#    N1–N3, N4 and N5–N6, and the mean number of S-nodes left;
#  - when S-nodes are left, whether the orders compatible with the balls form
#    the frontier of a PQ-tree (then a further rule could remove them) or not
#    (a single PQ-tree cannot represent them: the S-node is needed).
#
# Run from the repository root:  julia --project=. experiments/pstree_normalize.jl

using Random
include("pstree.jl")

function build(p, n, D, rng)
    T = PSTree(p, n)
    for q in shuffle(rng, setdiff(1:n, p)); insert_row!(T, q, D); end
    return T
end

tree_frontier(v, T, D) = Set(canon(σ) for σ in node_orders(v, layers(T, D)))

function examples()
    D = Matrix{Union{Int,Missing}}([0 1 2 1; 1 0 0 1; 2 0 0 1; 1 1 1 0])
    D[2, 3] = D[3, 2] = missing
    T = build(1, 4, D, MersenneTwister(0)); infer_orientations!(T, D)
    println("paper's counterexample (p = 1): ", show_node(normalize(T, D; n5 = true)))
    D = Matrix{Union{Int,Missing}}([0 1 2 3; 1 0 1 2; 2 1 0 1; 3 2 1 0])
    T = build(2, 4, D, MersenneTwister(0)); infer_orientations!(T, D)
    println("path metric 1-2-3-4 (p = 2):    ", show_node(normalize(T, D; n5 = true)))
    D = Matrix{Union{Int,Missing}}(fill(1, 4, 4)); for i in 1:4; D[i, i] = 0; end
    T = build(1, 4, D, MersenneTwister(0)); infer_orientations!(T, D)
    println("all distances equal (p = 1):    ", show_node(normalize(T, D; n5 = true)))
    D = Matrix{Union{Int,Missing}}([0 1 2 2; 1 0 1 1; 2 1 0 1; 2 1 1 0])
    T = build(4, 4, D, MersenneTwister(0)); infer_orientations!(T, D)
    println("N5 example (p = 4):             ", show_node(normalize(T, D)), "  →  ",
            show_node(normalize(T, D; n5 = true)))
end

function main()
    examples()
    rng = MersenneTwister(31)
    println("rate  inst | faithful N4 sound N5-6 sound | PC-tree N1-N3  +N4 +N5-6 | S-nodes  left: PQ-able / needed")
    stuck = Tuple{Matrix{Union{Int,Missing}},Int}[]
    for rate in (0.0, 0.1, 0.3, 0.5)
        inst = 0; faithful = 0; sound4 = 0; sound5 = 0; pc0 = 0; pc1 = 0; pc2 = 0
        nS = 0; pqable = 0; needed = 0
        while inst < 1000
            n = rand(rng, 4:7); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            inst += 1
            complete = [q for q in 1:n if all(!ismissing, D[q, :])]
            withballs(F) = Set(σ for σ in F if balls_ok(σ, D, complete))
            T = build(p, n, D, rng)
            v0 = normalize(T, D)
            F0, _, _ = frontier(T, D; balls = false)
            faithful += (tree_frontier(v0, T, D) == F0)
            Fb = withballs(F0)
            infer_orientations!(T, D)
            v1 = normalize(T, D)
            sound4 += (withballs(tree_frontier(v1, T, D)) == Fb)
            v2 = normalize(T, D; n5 = true)
            sound5 += issubset(Fb, withballs(tree_frontier(v2, T, D)))
            pc0 += (count_kind(v0, :S) == 0); pc1 += (count_kind(v1, :S) == 0)
            s2 = count_kind(v2, :S); pc2 += (s2 == 0); nS += s2
            if s2 > 0
                if is_pq_frontier(Fb, n)
                    pqable += 1
                    rate == 0.0 && length(stuck) < 3 && push!(stuck, (D, p))
                else
                    needed += 1
                end
            end
        end
        println(rpad(rate, 5), lpad(inst, 5), " | ", lpad(faithful, 8), lpad(sound4, 9),
                lpad(sound5, 9), " | ", lpad(pc0, 13), lpad(pc1, 5), lpad(pc2, 5), " | ",
                lpad(round(nS / inst; digits = 3), 7), lpad(pqable, 15), lpad(needed, 9))
    end
    for (D, p) in stuck
        T = build(p, size(D, 1), D, MersenneTwister(0)); infer_orientations!(T, D)
        println("complete, S-node left: p = $p, D = ", Matrix{Int}(D), "\n   ",
                show_node(normalize(T, D; n5 = true)))
    end
end

main()
