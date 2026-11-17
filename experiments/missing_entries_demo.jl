# Run from the repository root:  julia --project=. experiments/missing_entries_demo.jl

using Antimatroid, Random
rng = MersenneTwister(7)
D0 = random_robinson(6, 2, rng)
D = Matrix{Union{Int,Missing}}(D0)
D[2,5] = D[5,2] = missing
D[1,6] = D[6,1] = missing
p = 3
for (name, f) in [
    ("side_relation", () -> side_relation(p, D, 2, 5)),
    ("proximity_order", () -> proximity_order(p, D, rng)),
    ("compatible_ordering", () -> compatible_ordering(p, proximity_order(p, D, rng), D)),
    ("is_compatible", () -> is_compatible(collect(1:6), D)),
    ("draft_compatible_ordering", () -> draft_compatible_ordering(p, proximity_order(p, D, rng), D)),
]
    try
        println(name, " => ", f())
    catch e
        println(name, " => ERROR ", sprint(showerror, e))
    end
end
D[3,4] = D[4,3] = missing
try proximity_order(p, D, rng) catch e; println("proximity_order (missing entry in row p) => ERROR ", sprint(showerror, e)) end
