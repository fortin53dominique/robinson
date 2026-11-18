#!/usr/bin/env bash
# Sets up the PQ-tree experiments from a clone of robinson, then runs their tests:
#   bash experiments/pqtree/setup.sh
# - updates the submodule deps/pc-tree and removes its untracked files;
# - builds libPQTree in deps/pc-tree/pq_tree/build;
# - resolves the Julia environment experiments/pqtree.
# Julia runs without startup file and without the variables PQTree/PCTree,
# which would make pq_tree load another libPQTree.
set -euo pipefail
cd "$(dirname "$0")/../.."
unset PQTree PCTree
jl() { julia --startup-file=no "$@"; }

echo "== submodule deps/pc-tree"
git checkout -- experiments/pqtree/Project.toml 2>/dev/null || true
git submodule update --init deps/pc-tree
git -C deps/pc-tree clean -fdx
git -C deps/pc-tree log --oneline -1

echo "== build libPQTree"
cd deps/pc-tree
jl --project=pq_tree/test -e 'using Pkg; Pkg.instantiate()'
prefix=$(jl --project=pq_tree/test -e 'using CxxWrap; print(CxxWrap.prefix_path())')
cmake -S pq_tree -B pq_tree/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix"
cmake --build pq_tree/build --parallel --target PQTree
cd ../..

echo "== Julia environment experiments/pqtree"
jl --project=experiments/pqtree -e 'using Pkg
    Pkg.develop([PackageSpec(path="."), PackageSpec(path="deps/pc-tree/pq_tree")])
    Pkg.resolve(); Pkg.instantiate()
    using pq_tree; println("pq_tree: ", pathof(pq_tree), "\nlibPQTree: ", pq_tree.libpq())'

echo "== tests"
jl --project=experiments/pqtree experiments/pqtree/runtests.jl
