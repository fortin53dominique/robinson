# Experiments

Exploratory scripts on `compatible_ordering` with missing entries and on
distance ties in the p-proximity order ⪯. They are not part of the test
suite. Run each from the repository root:

```bash
julia --project=. experiments/<script>.jl
```

| Script | What it shows |
|---|---|
| `missing_entries_demo.jl` | which functions accept `missing` entries (the draft algorithm and `proximity_order` with a missing entry in row p do not) |
| `missing_repairable.jl` | with about 30 % missing entries, `repairable` fails in 98 of 500 instances although the natural order is compatible |
| `missing_counterexample.jl` | smallest such failure (n = 4, one missing entry): an element left undecided by the tripartition is appended after a nearer one |
| `sorted_insertion.jl` | proposed fix: keep each side sorted by rank in ⪯; compared with sorting by distance to p, and with ⪯ whose ties are broken at random |
| `ties_counterexample.jl` | without missing entries, a ⪯ whose ties are not broken according to a compatible order makes the algorithm fail |

## Results (`sorted_insertion.jl`, 2000 instances per row, n from 3 to 7)

Number of instances where some orientation of the free pivots gives a
compatible order (`repairable`):

| ⪯ ties | Insertion | 0 % missing | 10 % | 30 % | 50 % |
|---|---|---|---|---|---|
| compatible | current (append) | 2000 | 1794 | 1612 | 1665 |
| compatible | sorted by rank in ⪯ | **2000** | **2000** | **2000** | **2000** |
| compatible | sorted by distance to p | 2000 | 1964 | 1952 | 1976 |
| random | current (append) | 1582 | 1481 | 1477 | 1585 |
| random | sorted by rank in ⪯ | 1546 | 1616 | 1759 | 1890 |

Since ⪯ is required to break distance ties according to a Robinson
compatible order, the relevant rows are the first three: sorting each side by
rank in ⪯ repaired every instance.
