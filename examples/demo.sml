(* demo.sml - the assignment problem (min and max cost) via the Hungarian
   algorithm, and maximum bipartite matching via Hopcroft-Karp. Deterministic:
   identical output on every run and both compilers. *)

structure H = Hungarian

fun ints xs = "[" ^ String.concatWith "," (List.map Int.toString xs) ^ "]"
fun pairs xs =
  "[" ^ String.concatWith ","
          (List.map (fn (a, b) => "(" ^ Int.toString a ^ "," ^ Int.toString b ^ ")") xs)
      ^ "]"

val cost = [[4,1,3],[2,0,5],[3,2,2]]
val () = print "Assignment problem, cost matrix [[4,1,3],[2,0,5],[3,2,2]]:\n"
val (aMin, cMin) = H.minCostAssignment cost
val () = print ("  min cost = " ^ Int.toString cMin
                ^ ", assignment (col per row) = " ^ ints aMin ^ "\n")
val (aMax, cMax) = H.maxCostAssignment cost
val () = print ("  max cost = " ^ Int.toString cMax
                ^ ", assignment (col per row) = " ^ ints aMax ^ "\n")

val () = print "\nMaximum bipartite matching (left=4, right=4):\n"
val edges = [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3)]
val () = print ("  edges   = " ^ pairs edges ^ "\n")
val m = H.maxBipartiteMatching { left = 4, right = 4, edges = edges }
val () = print ("  matching = " ^ pairs m ^ " (size " ^ Int.toString (List.length m) ^ ")\n")
