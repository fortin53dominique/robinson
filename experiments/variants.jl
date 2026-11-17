# Variants of `compatible_ordering`, differing only in how elements are placed
# on each side (L, R):
#
#   insertion = :append    in processing order (the algorithm before the fix)
#   insertion = :rank      sorted by decreasing rank in ⪯ (the package version)
#   insertion = :distance  sorted by decreasing d(p, x), ties in append order

using Antimatroid, Random

function compatible_ordering_variant(p, U, D; insertion = :append, choices = Symbol[])
    rank = Dict(x => i for (i, x) in enumerate(U))
    place! = insertion == :append ? push! :
             insertion == :rank ?
        ((S, x) -> insert!(S, searchsortedfirst(S, x; by = y -> -rank[y]), x)) :
        ((S, x) -> insert!(S, searchsortedlast(S, x; by = y -> -D[p, y]) + 1, x))
    L = Int[]; R = Int[]; u = collect(U); onR = Dict{Int, Bool}(); k = 0
    while !isempty(u)
        q = pop!(u)
        side = nothing
        for y in Iterators.flatten((L, R))
            t = side_relation(p, D, q, y)
            if t != :undecided
                side = (t == :same) == onR[y]
                break
            end
        end
        if side === nothing
            k += 1
            side = k <= length(choices) ? choices[k] == :R : true
        end
        l, r, u = tripartition(p, q, u, D)
        near, far = side ? (R, L) : (L, R)
        for x in [q; r]; place!(near, x); end
        for x in l; place!(far, x); end
        onR[q] = side
        for x in r; onR[x] = side; end
        for x in l; onR[x] = !side; end
    end
    return [L; p; reverse(R)], k
end

function repairable_variant(p, U, D, k; insertion = :append)
    for bits in 0:(2^k - 1)
        ch = [((bits >> i) & 1) == 1 ? :L : :R for i in 0:k-1]
        o, _ = compatible_ordering_variant(p, U, D; insertion, choices = ch)
        is_compatible(o, D) && return true
    end
    return false
end
