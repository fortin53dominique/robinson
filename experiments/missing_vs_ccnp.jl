# Missing entries: Algorithm 6.2 (sortByBipartition) of Carmona et al.
# (arXiv:2203.12386v3) versus `compatible_ordering`, with and without the
# Lemma 6.11 rule for skipped points. Run from the repository root:
#   julia --project=. experiments/missing_vs_ccnp.jl

using Antimatroid, Random
include("variants.jl")

known(a, b) = !ismissing(a) && !ismissing(b)

# Incomplete Robinson in the sense of Aracena and Thraves Caro: for
# x < y < z, d(x,z) ≥ d(x,y) and d(x,z) ≥ d(y,z) whenever both entries are known.
function is_compatible_pairwise(o, D)
    n = length(o)
    for a in 1:n, b in a+1:n, c in b+1:n
        x, y, z = o[a], o[b], o[c]
        known(D[x, z], D[x, y]) && D[x, z] < D[x, y] && return false
        known(D[x, z], D[y, z]) && D[x, z] < D[y, z] && return false
    end
    return true
end

# Algorithm 6.2, with a policy for missing entries: :tie skips x as for an
# equality (then Lemma 6.11 applies to it), :hold keeps x undecided without
# applying Lemma 6.11 to it.
function sort_by_bipartition(p, U, D; choose = q -> :R, policy = :tie)
    L = Int[]; R = Int[]; undecided = reverse(collect(U))
    for q in reverse(U)
        if q in undecided
            choose(q) == :R ? pushfirst!(R, q) : pushfirst!(L, q)
            filter!(!=(q), undecided)
        end
        qL = q in L
        skipped = Int[]; held = Int[]
        for x in copy(undecided)
            filter!(!=(x), undecided)
            if ismissing(D[x, q])
                policy == :tie ? pushfirst!(skipped, x) : push!(held, x)
            elseif D[x, q] == D[p, q]
                pushfirst!(skipped, x)
            else
                if (D[x, q] < D[p, q] && qL) || (D[x, q] > D[p, q] && !qL)
                    pushfirst!(L, x); prepend!(R, skipped)
                else
                    pushfirst!(R, x); prepend!(L, skipped)
                end
                skipped = Int[]
            end
        end
        # held points stay undecided, in decreasing ⪯ order
        undecided = sort([reverse(skipped); held], by = y -> -findfirst(==(y), U))
    end
    # prepending keeps the sides sorted only if no held point was placed late
    rank = Dict(x => i for (i, x) in enumerate(U))
    sort!(L, by = y -> rank[y]); sort!(R, by = y -> rank[y])
    return [reverse(L); p; R]
end

# compatible_ordering with the Lemma 6.11 rule for genuine ties only
function trip611(p, q, u, D)
    l = Int[]; r = Int[]; s = Int[]; h = Int[]
    for x in reverse(u)
        if ismissing(D[q, x]) || ismissing(D[p, x])
            push!(h, x)
        elseif D[q, x] == D[p, q]
            push!(s, x)
        else
            if D[q, x] < D[p, q]; push!(r, x); append!(l, s) else push!(l, x); append!(r, s) end
            s = Int[]
        end
    end
    rest = [s; h]
    rank = Dict(x => i for (i, x) in enumerate(u))
    return l, r, sort(rest, by = y -> rank[y])
end
function co611(p, U, D; choose = q -> :R)
    rank = Dict(x => i for (i, x) in enumerate(U))
    place!(S, x) = insert!(S, searchsortedfirst(S, x; by = y -> -rank[y]), x)
    L = Int[]; R = Int[]; u = collect(U); onR = Dict{Int,Bool}()
    while !isempty(u)
        q = pop!(u); side = nothing
        for y in Iterators.flatten((L, R))
            t = side_relation(p, D, q, y)
            t != :undecided && (side = (t == :same) == onR[y]; break)
        end
        side === nothing && (side = choose(q) == :R)
        l, r, u = trip611(p, q, u, D)
        near, far = side ? (R, L) : (L, R)
        for x in [q; r]; place!(near, x); onR[x] = side; end
        for x in l; place!(far, x); onR[x] = !side; end
    end
    return [L; p; reverse(R)]
end

# Runs `alg(choose)` for random choices and for every orientation of the
# arbitrary choices (exhaustive), with the pairwise definition of compatibility.
function evaluate(alg, D, rng)
    k = Ref(0)
    o = alg(q -> (k[] += 1; rand(rng, (:L, :R))))
    random_ok = is_compatible_pairwise(o, D)
    kk = k[]; some_ok = random_ok
    for bits in 0:(2^min(kk, 12) - 1)
        some_ok && break
        i = Ref(0)
        o = alg(q -> (i[] += 1; ((bits >> (i[] - 1)) & 1) == 1 ? :L : :R))
        some_ok = is_compatible_pairwise(o, D)
    end
    return random_ok, some_ok, kk
end

function main()
    methods = [
        "sortByBipartition, missing as a tie" =>
            (p, U, D) -> ch -> sort_by_bipartition(p, U, D; choose = ch, policy = :tie),
        "sortByBipartition, missing held undecided" =>
            (p, U, D) -> ch -> sort_by_bipartition(p, U, D; choose = ch, policy = :hold),
        "compatible_ordering" =>
            (p, U, D) -> ch -> begin
                k = 0; ws = Symbol[]
                # replay `ch` lazily: compatible_ordering takes a list, so grow it
                o = nothing
                while true
                    o, kk = compatible_ordering(p, U, D; choices = ws)
                    kk <= length(ws) && break
                    push!(ws, ch(nothing))
                end
                o
            end,
        "compatible_ordering + Lemma 6.11" =>
            (p, U, D) -> ch -> co611(p, U, D; choose = ch),
    ]
    for frac in (0.0, 0.1, 0.3, 0.5)
        println("== missing ≈ $(Int(100frac)) % (2000 instances): random choices ok / some orientation ok / choices")
        for (name, mk) in methods
            rng = MersenneTwister(7); rngc = MersenneTwister(99)
            r = 0; s = 0; c = 0
            for _ in 1:2000
                n = rand(rng, 3:8); p = rand(rng, 1:n)
                D = Matrix{Union{Int,Missing}}(random_robinson(n, rand(rng, 1:3), rng))
                for i in 1:n, j in i+1:n
                    (i == p || j == p) && continue
                    rand(rng) < frac && (D[i, j] = D[j, i] = missing)
                end
                U = proximity_order(p, D, rng)
                a, b, k = evaluate(mk(p, U, D), D, rngc)
                r += a; s += b; c += k
            end
            println("  $name: $r / $s / $c")
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
