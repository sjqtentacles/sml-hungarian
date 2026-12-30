(* hungarian.sig

   The assignment problem and bipartite matching, in pure Standard ML using
   only integer arithmetic.

   `minCostAssignment` / `maxCostAssignment` solve the square assignment
   problem with the Hungarian (Kuhn-Munkres) algorithm in O(n^3); costs are
   arbitrary `int`s (may be negative). `maxBipartiteMatching` finds a maximum
   cardinality matching in an unweighted bipartite graph with Hopcroft-Karp.

   Pure and deterministic: no FFI, threads, clock or randomness, so the same
   inputs always produce the same outputs under MLton and Poly/ML. All vertex
   and index labels are 0-based. *)

signature HUNGARIAN =
sig
  (* Raised by the assignment functions when the cost matrix is not square. *)
  exception NotSquare

  (* Minimum-cost perfect assignment of an n x n cost matrix (given as a list
     of n rows of n ints). Returns (assignment, totalCost) where assignment is
     a list of length n: assignment[r] is the column assigned to row r (a
     permutation of 0..n-1), and totalCost is the sum of the chosen entries.
     The empty matrix yields ([], 0). Any `int` costs are accepted; Overflow
     is raised only when totalCost itself does not fit an `int`. *)
  val minCostAssignment : int list list -> int list * int

  (* As above but maximizing the total cost. *)
  val maxCostAssignment : int list list -> int list * int

  (* Maximum-cardinality bipartite matching via Hopcroft-Karp. `left`/`right`
     are the vertex counts of the two sides (left vertices 0..left-1, right
     vertices 0..right-1); `edges` are (leftVertex, rightVertex) pairs.
     Out-of-range edges are ignored. Returns the matched pairs
     (leftVertex, rightVertex), sorted ascending by leftVertex; its length is
     the maximum matching size. *)
  val maxBipartiteMatching :
      { left : int, right : int, edges : (int * int) list } -> (int * int) list
end
