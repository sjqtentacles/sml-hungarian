(* hungarian.sml - Hungarian (Kuhn-Munkres) assignment + Hopcroft-Karp
   bipartite matching, integer arithmetic only.

   Internally array-backed; everything is hidden behind the sealed structure so
   each public function is a pure value producing byte-identical results on
   MLton and Poly/ML. *)

structure Hungarian :> HUNGARIAN =
struct

  exception NotSquare

  (* ---------------------------------------------------------------- *)
  (* Hungarian algorithm (e-maxx style, 1-indexed potentials).         *)
  (* Minimum-cost perfect matching of a square matrix.                 *)
  (* ---------------------------------------------------------------- *)
  fun minCostAssignment rows =
    let
      val n = List.length rows
    in
      if n = 0 then ([], 0)
      else if not (List.all (fn r => List.length r = n) rows) then raise NotSquare
      else
        let
          val INF = 1000000000
          (* a is 1-indexed with a dummy 0 column/row; a[i][j], i,j in 1..n *)
          val a = Array.fromList
                    (Array.array (n + 1, 0)
                     :: List.map (fn r => Array.fromList (0 :: r)) rows)
          fun aij (i, j) = Array.sub (Array.sub (a, i), j)

          val u = Array.array (n + 1, 0)   (* row potentials *)
          val v = Array.array (n + 1, 0)   (* column potentials *)
          val p = Array.array (n + 1, 0)   (* p[j] = row matched to column j *)
          val way = Array.array (n + 1, 0)

          fun solveRow i =
            let
              val () = Array.update (p, 0, i)
              val minv = Array.array (n + 1, INF)
              val used = Array.array (n + 1, false)
              fun loop j0 =
                let
                  val () = Array.update (used, j0, true)
                  val i0 = Array.sub (p, j0)
                  val delta = ref INF
                  val j1 = ref ~1
                  fun scan j =
                    if j > n then ()
                    else
                      (if not (Array.sub (used, j)) then
                         let val cur = aij (i0, j) - Array.sub (u, i0) - Array.sub (v, j)
                         in
                           if cur < Array.sub (minv, j)
                           then (Array.update (minv, j, cur); Array.update (way, j, j0))
                           else ();
                           if Array.sub (minv, j) < !delta
                           then (delta := Array.sub (minv, j); j1 := j)
                           else ()
                         end
                       else ();
                       scan (j + 1))
                  val () = scan 1
                  fun upd j =
                    if j > n then ()
                    else
                      (if Array.sub (used, j)
                       then (Array.update (u, Array.sub (p, j),
                               Array.sub (u, Array.sub (p, j)) + !delta);
                             Array.update (v, j, Array.sub (v, j) - !delta))
                       else Array.update (minv, j, Array.sub (minv, j) - !delta);
                       upd (j + 1))
                  val () = upd 0
                in
                  if Array.sub (p, !j1) = 0 then !j1 else loop (!j1)
                end
              val jend = loop 0
              fun aug j0 =
                let val j1 = Array.sub (way, j0)
                in Array.update (p, j0, Array.sub (p, j1));
                   if j1 <> 0 then aug j1 else ()
                end
            in aug jend end

          fun rowsLoop i = if i > n then () else (solveRow i; rowsLoop (i + 1))
          val () = rowsLoop 1

          val assign = Array.array (n, 0)
          fun build j =
            if j > n then ()
            else (Array.update (assign, Array.sub (p, j) - 1, j - 1); build (j + 1))
          val () = build 1
          val assignList = Array.foldr (op ::) [] assign
          val cost =
            List.foldl (fn (r, acc) => acc + aij (r + 1, Array.sub (assign, r) + 1)) 0
                       (List.tabulate (n, fn i => i))
        in (assignList, cost) end
    end

  fun maxCostAssignment rows =
    let
      val (assign, _) = minCostAssignment (List.map (List.map (fn x => ~x)) rows)
      val rowVec = Vector.fromList (List.map Vector.fromList rows)
      val cost =
        List.foldl (fn (r, acc) => acc + Vector.sub (Vector.sub (rowVec, r), List.nth (assign, r)))
                   0 (List.tabulate (List.length assign, fn i => i))
    in (assign, cost) end

  (* ---------------------------------------------------------------- *)
  (* Hopcroft-Karp maximum bipartite matching.                         *)
  (* ---------------------------------------------------------------- *)
  fun maxBipartiteMatching { left, right, edges } =
    if left <= 0 orelse right <= 0 then []
    else
      let
        val INF = valOf Int.maxInt
        val NIL = ~1
        val adj = Array.array (left, [] : int list)
        val () =
          List.app
            (fn (uu, vv) =>
               if uu >= 0 andalso uu < left andalso vv >= 0 andalso vv < right
               then Array.update (adj, uu, vv :: Array.sub (adj, uu)) else ())
            edges
        val () = Array.modify List.rev adj   (* restore input order, deterministic *)

        val matchL = Array.array (left, NIL)
        val matchR = Array.array (right, NIL)
        val dist = Array.array (left, 0)

        fun bfs () =
          let
            val found = ref false
            val q = ref ([] : int list)
            val () =
              Array.appi
                (fn (uu, _) =>
                   if Array.sub (matchL, uu) = NIL
                   then (Array.update (dist, uu, 0); q := !q @ [uu])
                   else Array.update (dist, uu, INF))
                matchL
            fun loop () =
              case !q of
                [] => ()
              | uu :: rest =>
                  (q := rest;
                   List.app
                     (fn vv =>
                        let val w = Array.sub (matchR, vv)
                        in
                          if w = NIL then found := true
                          else if Array.sub (dist, w) = INF
                          then (Array.update (dist, w, Array.sub (dist, uu) + 1); q := !q @ [w])
                          else ()
                        end)
                     (Array.sub (adj, uu));
                   loop ())
          in loop (); !found end

        fun dfs uu =
          let
            fun tryV [] = (Array.update (dist, uu, INF); false)
              | tryV (vv :: vs) =
                  let val w = Array.sub (matchR, vv)
                  in
                    if w = NIL
                       orelse (Array.sub (dist, w) = Array.sub (dist, uu) + 1 andalso dfs w)
                    then (Array.update (matchL, uu, vv); Array.update (matchR, vv, uu); true)
                    else tryV vs
                  end
          in tryV (Array.sub (adj, uu)) end

        fun phase () =
          if bfs ()
          then (Array.appi (fn (uu, _) => if Array.sub (matchL, uu) = NIL
                                          then ignore (dfs uu) else ()) matchL;
                phase ())
          else ()
        val () = phase ()

        val pairs =
          List.mapPartial
            (fn uu => case Array.sub (matchL, uu) of ~1 => NONE | vv => SOME (uu, vv))
            (List.tabulate (left, fn i => i))
      in pairs end
end
