(* Tests for sml-hungarian: the Hungarian (Kuhn-Munkres) assignment algorithm
   for min/max cost perfect assignment, and Hopcroft-Karp maximum bipartite
   matching. Reference vectors are computed by hand (the small 3x3 instances
   have unique optimal permutations). *)

structure Tests =
struct
  open Harness
  structure H = Hungarian

  fun isPermutation (xs, n) =
    let val seen = Array.array (n, false)
        fun go [] = true
          | go (x :: rest) =
              x >= 0 andalso x < n andalso not (Array.sub (seen, x))
              andalso (Array.update (seen, x, true); go rest)
    in List.length xs = n andalso go xs end

  fun assignmentCost (rows, assign) =
    let val rv = Vector.fromList (List.map Vector.fromList rows)
    in List.foldl (fn (r, acc) => acc + Vector.sub (Vector.sub (rv, r), List.nth (assign, r)))
                  0 (List.tabulate (List.length assign, fn i => i))
    end

  (* matching validity: every pair is an edge, lefts distinct, rights distinct *)
  fun validMatching (edges, pairs) =
    let
      fun mem p = List.exists (fn e => e = p) edges
      val ls = List.map #1 pairs and rs = List.map #2 pairs
      fun distinct [] = true
        | distinct (x :: xs) = not (List.exists (fn y => y = x) xs) andalso distinct xs
    in List.all mem pairs andalso distinct ls andalso distinct rs end

  fun runAll () =
    let
      val () = section "minCostAssignment: reference vector"
      val refM = [[4,1,3],[2,0,5],[3,2,2]]
      val (a1, c1) = H.minCostAssignment refM
      val () = checkIntList "min assignment = [1,0,2]" ([1,0,2], a1)
      val () = checkInt "min cost = 5" (5, c1)

      val () = section "minCostAssignment: edges + properties"
      val () = checkIntList "empty assignment" ([], #1 (H.minCostAssignment []))
      val () = checkInt "empty cost" (0, #2 (H.minCostAssignment []))
      val (sa, sc) = H.minCostAssignment [[7]]
      val () = checkIntList "single assignment" ([0], sa)
      val () = checkInt "single cost" (7, sc)
      val (a2, c2) = H.minCostAssignment [[1,2],[2,1]]
      val () = checkIntList "2x2 diagonal" ([0,1], a2)
      val () = checkInt "2x2 cost = 2" (2, c2)
      val () = checkInt "uniform 3x3 cost = 15"
                 (15, #2 (H.minCostAssignment [[1,2,3],[4,5,6],[7,8,9]]))
      val (an, cn) = H.minCostAssignment [[~1,~2],[~3,~4]]
      val () = checkInt "negative costs min = -5" (~5, cn)
      val () = check "negative assignment is permutation" (isPermutation (an, 2))
      val () = checkRaises "non-square raises" (fn () => H.minCostAssignment [[1,2],[3]])

      val () = section "minCostAssignment: validity over instances"
      val instances =
        [ [[4,1,3],[2,0,5],[3,2,2]],
          [[10,19,8,15],[10,18,7,17],[13,16,9,14],[12,19,8,18]],
          [[5,5,5],[5,5,5],[5,5,5]],
          [[90,75,75,80],[35,85,55,65],[125,95,90,105],[45,110,95,115]] ]
      val () =
        List.app
          (fn m =>
             let val (a, c) = H.minCostAssignment m
             in check "assignment is permutation" (isPermutation (a, List.length m));
                checkInt "reported cost matches sum" (assignmentCost (m, a), c)
             end)
          instances
      (* hand-verified 3x3 with a unique optimum: 0->1,1->2,2->0 = 2+2+2 = 6 *)
      val (a6, c6) = H.minCostAssignment [[3,2,3],[3,3,2],[2,3,3]]
      val () = checkIntList "unique-opt assignment = [1,2,0]" ([1,2,0], a6)
      val () = checkInt "unique-opt cost = 6" (6, c6)

      val () = section "maxCostAssignment"
      val (ma, mc) = H.maxCostAssignment refM
      val () = checkIntList "max assignment = [0,2,1]" ([0,2,1], ma)
      val () = checkInt "max cost = 11" (11, mc)
      val () = checkInt "max single = 7" (7, #2 (H.maxCostAssignment [[7]]))
      val () = checkInt "max uniform 3x3 = 15"
                 (15, #2 (H.maxCostAssignment [[1,2,3],[4,5,6],[7,8,9]]))
      val () =
        List.app
          (fn m =>
             let val (a, c) = H.maxCostAssignment m
             in check "max assignment is permutation" (isPermutation (a, List.length m));
                checkInt "max cost matches sum" (assignmentCost (m, a), c)
             end)
          instances

      val () = section "large costs"
      fun checkSolve name (expA, expC) f m =
        let val (a, c) = f m handle _ => ([], ~1)
        in checkIntList (name ^ ": assignment") (expA, a);
           checkInt (name ^ ": cost") (expC, c)
        end
      val minInt32 = ~2147483647 - 1
      val () = checkSolve "10^9 single" ([0], 1000000000)
                 H.minCostAssignment [[1000000000]]
      val () = checkSolve "reduced cost of 10^9" ([1,0], 1000000000)
                 H.minCostAssignment [[0,1],[999999999,1000000001]]
      val tied = [[500000000,~500000000],[500000000,~500000000]]
      val (at, ct) = H.minCostAssignment tied handle _ => ([], ~1)
      val () = check "equal rows: permutation" (isPermutation (at, 2))
      val () = checkInt "equal rows: cost" (0, ct)
      val deep = [[0,0,~900000000],[0,~900000000,0],[0,0,~900000000]]
      val (ad, cd) = H.minCostAssignment deep handle _ => ([], ~1)
      val () = check "deep potentials: permutation" (isPermutation (ad, 3))
      val () = checkInt "deep potentials: cost" (~1800000000, cd)
      val () = checkSolve "32-bit extremes, min" ([1,0], 0)
                 H.minCostAssignment [[2147483647,0],[0,2147483647]]
      val () = checkSolve "32-bit extremes, max" ([0,1], ~1)
                 H.maxCostAssignment [[2147483647,minInt32],[minInt32,minInt32]]
      val () = checkSolve "max of the least 32-bit int" ([0], minInt32)
                 H.maxCostAssignment [[minInt32]]
      (* partial sums pass 2^31, the total does not *)
      val () = checkSolve "large partial sums" ([0,1,2], 2147483647)
                 H.minCostAssignment
                   [[2147483647,2147483647,2147483647],
                    [2147483647,2147483647,2147483647],
                    [2147483647,2147483647,~2147483647]]

      val () = section "maxBipartiteMatching: sizes + validity"
      val e1 = [(0,0),(0,1),(1,0),(2,2)]
      val m1 = H.maxBipartiteMatching { left = 3, right = 3, edges = e1 }
      val () = checkInt "graph1 matching size = 3" (3, List.length m1)
      val () = check "graph1 valid" (validMatching (e1, m1))

      val e2 = [(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0),(2,1),(2,2)]
      val m2 = H.maxBipartiteMatching { left = 3, right = 3, edges = e2 }
      val () = checkInt "complete K3,3 size = 3" (3, List.length m2)
      val () = check "complete valid" (validMatching (e2, m2))

      val e3 = [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3)]
      val m3 = H.maxBipartiteMatching { left = 4, right = 4, edges = e3 }
      val () = checkInt "chain graph size = 4" (4, List.length m3)
      val () = check "chain valid" (validMatching (e3, m3))

      val m4 = H.maxBipartiteMatching { left = 3, right = 3, edges = [] }
      val () = checkInt "no edges size = 0" (0, List.length m4)

      val e5 = [(0,0),(0,1),(1,0)]
      val m5 = H.maxBipartiteMatching { left = 2, right = 3, edges = e5 }
      val () = checkInt "rectangular size = 2" (2, List.length m5)
      val () = check "rectangular valid" (validMatching (e5, m5))

      val e6 = [(0,0),(1,0),(2,0)]
      val m6 = H.maxBipartiteMatching { left = 3, right = 1, edges = e6 }
      val () = checkInt "star size = 1" (1, List.length m6)
      val () = check "star valid" (validMatching (e6, m6))

      val e7 = [(0,0),(5,5),(1,1),(0,9)]   (* out-of-range edges ignored *)
      val m7 = H.maxBipartiteMatching { left = 2, right = 2, edges = e7 }
      val () = checkInt "out-of-range ignored, size = 2" (2, List.length m7)
      val () = check "in-range pairs only"
                 (List.all (fn (u, v) => u < 2 andalso v < 2) m7)

      val () = section "maxBipartiteMatching: sorted-by-left output"
      fun ascending [] = true
        | ascending [_] = true
        | ascending (x :: y :: rest) = x < y andalso ascending (y :: rest)
      val () = check "chain pairs sorted ascending by left" (ascending (List.map #1 m3))
      val () = check "complete pairs sorted ascending by left" (ascending (List.map #1 m2))
    in
      Harness.run ()
    end

  val run = runAll
end
