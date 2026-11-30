# Local templates of the S-node reductions (experiments/pstree.jl) against
# the rules decided on the orders of the S-node (experiments/pstree_normalize.jl):
#  - N4 local: parity constraints of each ball of a complete row, one at a
#    time (templates A: p ∉ B, and B: p ∈ B), versus N4 decided on the
#    orientations of the sectors that keep an order compatible with all balls;
#  - N5, N6 local: I ∪ {y}, or all leaves of the S-node but y, in the
#    closure under overlap of the balls restricted to the leaves of the S-node,
#    versus y next to I / at an end in every order of the S-node compatible
#    with all balls.
# For each rate: same tree (same frontier), same number of S-nodes, local tree
# keeping every order compatible with the balls, local tree with fewer S-nodes
# (stronger) or more (weaker) than the semantic one.
#
# Run from the repository root:  julia --project=. experiments/pstree_templates.jl

using Random
include("pstree.jl")

function main()
    rng = MersenneTwister(32)
    println("rate  inst | N4: same sectors | tree: same frontier  same #S  sound | local fewer/more S")
    diffs = Tuple{Float64,Matrix{Union{Int,Missing}},Int}[]
    for rate in (0.0, 0.1, 0.3, 0.5)
        inst = 0; same4 = 0; samef = 0; sameS = 0; sound = 0; fewer = 0; more = 0
        while inst < 1000
            n = rand(rng, 4:7); p = rand(rng, 1:n)
            D = Matrix{Union{Int,Missing}}(random_robinson(n, 2, rng))
            for i in 1:n, j in i+1:n
                (i == p || j == p) && continue
                rand(rng) < rate && (D[i, j] = D[j, i] = missing)
            end
            inst += 1
            complete = [q for q in 1:n if all(!ismissing, D[q, :])]
            T0 = PSTree(p, n)
            for q in shuffle(rng, setdiff(1:n, p)); insert_row!(T0, q, D); end
            Ts = deepcopy(T0); infer_orientations!(Ts, D)
            Tl = deepcopy(T0); infer_local!(Tl, D)
            part(T) = Set(Set(x for (x, _) in sec) for sec in values(sectors(T)))
            same4 += (part(Ts) == part(Tl))
            vs = normalize(Ts, D; n5 = true); vl = normalize(Tl, D; n5 = :local)
            lay = layers(T0, D)
            Fs = Set(canon(σ) for σ in node_orders(vs, lay))
            Fl = Set(canon(σ) for σ in node_orders(vl, lay))
            Fb = Set(σ for σ in first(frontier(T0, D; balls = false)) if balls_ok(σ, D, complete))
            samef += (Fs == Fl); sound += issubset(Fb, Fl)
            ss = count_kind(vs, :S); sl = count_kind(vl, :S)
            sameS += (ss == sl); fewer += (sl < ss); more += (sl > ss)
            Fs != Fl && length(diffs) < 4 && push!(diffs, (rate, D, p))
        end
        println(rpad(rate, 5), lpad(inst, 5), " | ", lpad(same4, 16), " | ", lpad(samef, 19),
                lpad(sameS, 9), lpad(sound, 7), " | ", lpad(fewer, 9), "/", more)
    end
    for (rate, D, p) in diffs
        T0 = PSTree(p, size(D, 1))
        for q in setdiff(1:size(D, 1), p); insert_row!(T0, q, D); end
        Ts = deepcopy(T0); infer_orientations!(Ts, D); Tl = deepcopy(T0); infer_local!(Tl, D)
        println("rate $rate, p = $p, D = ", replace(string(D), "missing" => "*"))
        println("   semantic ", show_node(normalize(Ts, D; n5 = true)),
                "   local ", show_node(normalize(Tl, D; n5 = :local)))
    end
end

main()
