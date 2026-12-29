(* test_balance.sml -- equation parsing and stoichiometric balancing.

   Coefficients are the smallest positive integers, found via the exact
   rational null space of the element-conservation matrix. Reference balances
   are hand-derived:
     H2 + O2 = H2O            -> 2, 1, 2
     CH4 + O2 = CO2 + H2O     -> 1, 2, 1, 2
     Fe + O2 = Fe2O3          -> 4, 3, 2
     C6H12O6 + O2 = CO2 + H2O -> 1, 6, 6, 6  (combustion of glucose) *)

structure BalanceTests =
struct
  open Support
  structure C = Chem

  fun run () =
    let
      val () = Harness.section "parse equation"
      val eq = C.parseEquation "H2 + O2 = H2O"
      val () = Harness.checkStringList "reactants" (["H2", "O2"], #reactants eq)
      val () = Harness.checkStringList "products"  (["H2O"], #products eq)
      val eq2 = C.parseEquation "N2 + H2 -> NH3"
      val () = Harness.checkStringList "arrow reactants"
                 (["N2", "H2"], #reactants eq2)
      val () = Harness.checkStringList "arrow products" (["NH3"], #products eq2)

      val () = Harness.section "balance reference equations"
      val () = Harness.checkIntList "2 H2 + O2 = 2 H2O"
                 ([2, 1, 2], C.balance "H2 + O2 = H2O")
      val () = Harness.checkIntList "CH4 + 2 O2 = CO2 + 2 H2O"
                 ([1, 2, 1, 2], C.balance "CH4 + O2 = CO2 + H2O")
      val () = Harness.checkIntList "4 Fe + 3 O2 = 2 Fe2O3"
                 ([4, 3, 2], C.balance "Fe + O2 = Fe2O3")
      val () = Harness.checkIntList "glucose combustion"
                 ([1, 6, 6, 6], C.balance "C6H12O6 + O2 = CO2 + H2O")
      val () = Harness.checkIntList "ammonia synthesis"
                 ([1, 3, 2], C.balance "N2 + H2 = NH3")
      val () = Harness.checkIntList "Al + O2 = Al2O3"
                 ([4, 3, 2], C.balance "Al + O2 = Al2O3")
      val () = Harness.checkIntList "Fe2O3 + C = Fe + CO2"
                 ([2, 3, 4, 3], C.balance "Fe2O3 + C = Fe + CO2")

      val () = Harness.section "render balanced"
      val () = Harness.checkString "render H2 + O2 = H2O"
                 ("2 H2 + 1 O2 = 2 H2O", C.renderBalanced "H2 + O2 = H2O")

      val () = Harness.section "conservation matrix (via Matrix)"
      val rows = C.conservationMatrix "H2 + O2 = H2O"
      (* rows: element H = [2,0,-2], element O = [0,2,-1] *)
      val () = Harness.checkInt "two element rows" (2, List.length rows)
      val hRow = List.nth (rows, 0)
      val oRow = List.nth (rows, 1)
      val () = checkApprox "H row col0 = 2"  (2.0, List.nth (hRow, 0))
      val () = checkApprox "H row col2 = -2" (~2.0, List.nth (hRow, 2))
      val () = checkApprox "O row col1 = 2"  (2.0, List.nth (oRow, 1))
      val () = checkApprox "O row col2 = -1" (~1.0, List.nth (oRow, 2))

      val () = Harness.section "balance errors"
      val () = Harness.checkRaises "no '=' raises"
                 (fn () => C.balance "H2 + O2")
      fun raisesParse name f =
        Harness.checkBool name
          (true, (ignore (f ()); false) handle C.Parse _ => true | _ => false)
      val () = List.app
                 (fn e => raisesParse ("rejects \"" ^ e ^ "\"")
                            (fn () => C.parseEquation e))
                 [ "H2 == O2", "H2 + O2 = H2O =", "= H2 + O2 = H2O"
                 , "H2 => = O2", "H2 ++ O2 = H2O", "H2 + + O2 = H2O"
                 , "+ H2 + O2 = H2O", "H2 + O2 + = H2O", "H2 + O2 = H2O +"
                 , "= H2O", "H2 + O2 =", " = ", "+ = +", "" ]
      val () = Harness.checkIntList "no spaces around separators"
                 ([2, 1, 2], C.balance "H2+O2=>H2O")
      val () = raisesParse "conservation matrix of empty groups"
                 (fn () => C.conservationMatrix "() = ()")
      val () = Harness.checkBool "coefficients past the limit raise Balance"
                 (true, (ignore (C.balance
                          "H1000000000 + O999999999 = H999999999O1000000000"); false)
                        handle C.Balance _ => true | _ => false)
    in
      ()
    end
end
