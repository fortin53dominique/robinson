# Small combinatorial helpers (exhaustive enumeration on small instances).

"""
    allperms(v)

All permutations of the vector `v` (for small `v` only).
"""
function allperms(v::Vector{Int})
    length(v) <= 1 && return [copy(v)]
    out = Vector{Vector{Int}}()
    for i in eachindex(v)
        rest = [v[1:i-1]; v[i+1:end]]
        for p in allperms(rest)
            push!(out, [v[i]; p])
        end
    end
    return out
end

"""
    random_graph(n, p, rng)

Adjacency matrix of a G(n,p) random simple undirected graph.
"""
function random_graph(n::Int, p::Real, rng::AbstractRNG)
    A = falses(n, n)
    for i in 1:n, j in i+1:n
        if rand(rng) < p
            A[i, j] = A[j, i] = true
        end
    end
    return A
end

"""
    is_connected_subset(A, S)

Whether the subgraph of `A` induced by the vertex set `S` is connected.
"""
function is_connected_subset(A::AbstractMatrix{Bool}, S)
    S = collect(S)
    isempty(S) && return true
    n = size(A, 1)
    inS = falses(n); inS[S] .= true
    seen = falses(n); seen[S[1]] = true
    stack = [S[1]]; count = 1
    while !isempty(stack)
        v = pop!(stack)
        for w in 1:n
            if A[v, w] && inS[w] && !seen[w]
                seen[w] = true; count += 1; push!(stack, w)
            end
        end
    end
    return count == length(S)
end
