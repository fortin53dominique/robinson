"""
    Antimatroid

Graph searches, four points conditions and antimatroids, and the
tripartition / compatible ordering algorithms for Robinson spaces
(draft `lexfs_greedoid.tex`, D. Fortin).
"""
module Antimatroid

using Random

include("combinatorics.jl")
include("searches.jl")
include("robinson.jl")

export allperms, random_graph, is_connected_subset
export SEARCHES, fourpoint, traces_condition, search_orderings,
       nodesearch_basic_words, language, greedoid_violation,
       prefix_family, union_closed, greedoid_augmentation
export random_robinson, random_robinson_directed, is_compatible, proximity_order, side_relation,
       tripartition, compatible_ordering, draft_tripartition,
       draft_compatible_ordering, repairable

end
