(* test_table.sml -- periodic-table data set.

   The atomic-weight table is pinned (the library's own constants), so every
   molar mass downstream is deterministic and these lookups are exact. *)

structure TableTests =
struct
  open Support
  structure C = Chem

  fun run () =
    let
      val () = Harness.section "element lookup"
      val () = Harness.checkBool "table is non-empty"
                 (true, not (null C.elements))
      val () = Harness.checkBool "H present"
                 (true, Option.isSome (C.findBySymbol "H"))
      val () = Harness.checkBool "Fe present"
                 (true, Option.isSome (C.findBySymbol "Fe"))
      val () = Harness.checkBool "Xx absent"
                 (false, Option.isSome (C.findBySymbol "Xx"))

      val () = Harness.section "atomic numbers"
      val () = Harness.checkInt "H is Z=1"
                 (1, #number (valOf (C.findBySymbol "H")))
      val () = Harness.checkInt "O is Z=8"
                 (8, #number (valOf (C.findBySymbol "O")))
      val () = Harness.checkInt "Fe is Z=26"
                 (26, #number (valOf (C.findBySymbol "Fe")))
      val () = Harness.checkString "Z=20 is Ca"
                 ("Ca", #symbol (valOf (C.findByNumber 20)))
      val () = Harness.checkString "Z=79 is Au"
                 ("Au", #symbol (valOf (C.findByNumber 79)))

      val () = Harness.section "standard atomic weights"
      val () = checkApprox "weight H = 1.008"  (1.008, C.weightOf "H")
      val () = checkApprox "weight C = 12.011" (12.011, C.weightOf "C")
      val () = checkApprox "weight O = 15.999" (15.999, C.weightOf "O")
      val () = checkApprox "weight Fe = 55.845" (55.845, C.weightOf "Fe")
      val () = Harness.checkRaises "weightOf unknown raises"
                 (fn () => C.weightOf "Xx")

      val () = Harness.section "ascending atomic-number order"
      val () =
        let
          val nums = List.map #number C.elements
          fun ascending (a :: b :: rest) = a < b andalso ascending (b :: rest)
            | ascending _ = true
        in
          Harness.checkBool "numbers strictly ascending" (true, ascending nums)
        end
    in
      ()
    end
end
