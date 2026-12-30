# sml-hungarian

[![CI](https://github.com/sjqtentacles/sml-hungarian/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-hungarian/actions/workflows/ci.yml)

The assignment problem and bipartite matching in pure Standard ML, using only
integer arithmetic — the Hungarian (Kuhn-Munkres) algorithm for min/max cost
perfect assignment, and Hopcroft-Karp for maximum-cardinality bipartite
matching.

No dependencies, no FFI, no threads, no clock, no randomness: the same inputs
always produce the same outputs under **MLton** and **Poly/ML**. All vertex
and index labels are 0-based.

- **`minCostAssignment` / `maxCostAssignment`** — O(n³) Hungarian algorithm on
  a square integer cost matrix; returns the column chosen for each row (a
  permutation) and the total cost. Costs may be negative and of any size;
  `Overflow` is raised only if the total itself does not fit an `int`.
- **`maxBipartiteMatching`** — Hopcroft-Karp maximum matching of an unweighted
  bipartite graph, returning the matched pairs.

## API

```sml
structure Hungarian : sig
  exception NotSquare
  val minCostAssignment : int list list -> int list * int   (* (assignment, cost) *)
  val maxCostAssignment : int list list -> int list * int
  val maxBipartiteMatching :
      { left : int, right : int, edges : (int * int) list } -> (int * int) list
end
```

`assignment[r]` is the column assigned to row `r`. `maxBipartiteMatching`
returns `(leftVertex, rightVertex)` pairs sorted ascending by left vertex; its
length is the maximum matching size, and out-of-range edges are ignored.

## Example

```sml
val cost = [[4,1,3],[2,0,5],[3,2,2]]
val ([1,0,2], 5)  = Hungarian.minCostAssignment cost   (* 1 + 2 + 2 = 5 *)
val ([0,2,1], 11) = Hungarian.maxCostAssignment cost   (* 4 + 5 + 2 = 11 *)

val m = Hungarian.maxBipartiteMatching
          { left = 4, right = 4,
            edges = [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3)] }
val 4 = List.length m
```

Running [`examples/demo.sml`](examples/demo.sml) with `make example` prints:

```
Assignment problem, cost matrix [[4,1,3],[2,0,5],[3,2,2]]:
  min cost = 5, assignment (col per row) = [1,0,2]
  max cost = 11, assignment (col per row) = [0,2,1]

Maximum bipartite matching (left=4, right=4):
  edges   = [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3)]
  matching = [(0,0),(1,1),(2,2),(3,3)] (size 4)
```

## Build & test

Requires [MLton](http://mlton.org/) and/or [Poly/ML](https://polyml.org/).

```sh
make test        # build + run the suite under MLton
make test-poly   # run the suite under Poly/ML
make all-tests   # both
make example     # build + run the demo
make clean
```

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-hungarian
smlpkg sync
```

Reference `lib/github.com/sjqtentacles/sml-hungarian/hungarian.mlb` from your
own `.mlb` (MLton / MLKit), or feed `sources.mlb` to `tools/polybuild`
(Poly/ML).

## Layout

```
sml.pkg                                       smlpkg manifest
Makefile                                      MLton + Poly/ML targets
.github/workflows/ci.yml                      CI: MLton + Poly/ML
lib/github.com/sjqtentacles/sml-hungarian/
  hungarian.sig   HUNGARIAN signature
  hungarian.sml   Kuhn-Munkres assignment + Hopcroft-Karp matching
  sources.mlb     ordered source list
  hungarian.mlb   public basis
examples/
  demo.sml        assignment + matching walkthrough
test/
  harness.sml     shared assertion harness
  test.sml        hand-verified optima + matching validity (65 checks)
  entry.sml / main.sml
tools/polybuild   Poly/ML build wrapper
```

## Tests

65 deterministic checks (integer arithmetic only). The cost matrix
`[[4,1,3],[2,0,5],[3,2,2]]` has a unique min assignment `[1,0,2]` of cost 5 and
a unique max assignment `[0,2,1]` of value 11; further hand-verified optima
cover 1×1, 2×2, negative costs, a unique-optimum 3×3, and the non-square
`NotSquare` exception. On larger instances the returned assignment is checked
to be a permutation whose entry-sum equals the reported cost. Hopcroft-Karp is
checked on complete, chain, star, rectangular, empty, and out-of-range-edge
graphs for matching size and validity (every pair an edge, distinct endpoints).
Run `make all-tests` to verify identical output under both compilers.

## License

MIT. See [LICENSE](LICENSE).
