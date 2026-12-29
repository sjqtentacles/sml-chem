(* test_formula.sml -- formula parsing and molar mass.

   Counts are exact integers; molar masses are asserted against the library's
   own pinned weight table (so the closed-form expressions below use the same
   constants) and, with a looser tolerance, against the conventional reference
   values (H2O 18.015, CO2 44.009, glucose 180.156). *)

structure FormulaTests =
struct
  open Support
  structure C = Chem

  fun run () =
    let
      val () = Harness.section "parse: counts and order"
      val () = Harness.checkString "render H2O" ("H2 O1",
                 C.renderCounts (C.parseFormula "H2O"))
      val () = Harness.checkString "render CO2" ("C1 O2",
                 C.renderCounts (C.parseFormula "CO2"))
      val () = Harness.checkString "render C6H12O6" ("C6 H12 O6",
                 C.renderCounts (C.parseFormula "C6H12O6"))
      val () = Harness.checkString "render Ca(OH)2" ("Ca1 O2 H2",
                 C.renderCounts (C.parseFormula "Ca(OH)2"))
      val () = Harness.checkString "render Fe2(SO4)3" ("Fe2 S3 O12",
                 C.renderCounts (C.parseFormula "Fe2(SO4)3"))

      val () = Harness.section "parse: individual counts"
      val () = Harness.checkInt "Fe2(SO4)3 has Fe2" (2, C.countOf "Fe" "Fe2(SO4)3")
      val () = Harness.checkInt "Fe2(SO4)3 has S3"  (3, C.countOf "S"  "Fe2(SO4)3")
      val () = Harness.checkInt "Fe2(SO4)3 has O12" (12, C.countOf "O" "Fe2(SO4)3")
      val () = Harness.checkInt "Fe2(SO4)3 has no C" (0, C.countOf "C" "Fe2(SO4)3")
      val () = Harness.checkInt "C6H12O6 atom count = 24" (24, C.atomCount "C6H12O6")
      val () = Harness.checkInt "Ca(OH)2 atom count = 5" (5, C.atomCount "Ca(OH)2")

      val () = Harness.section "parse: errors"
      val () = Harness.checkRaises "empty formula raises"
                 (fn () => C.parseFormula "")
      val () = Harness.checkRaises "unbalanced paren raises"
                 (fn () => C.parseFormula "Ca(OH2")
      val () = Harness.checkRaises "unknown element raises"
                 (fn () => C.parseFormula "Xy2")
      val () = Harness.checkRaises "lowercase start raises"
                 (fn () => C.parseFormula "h2o")

      fun raisesParse name f =
        Harness.checkBool name
          (true, (ignore (f ()); false) handle C.Parse _ => true | _ => false)
      val () = raisesParse "empty group" (fn () => C.parseFormula "()")
      val () = raisesParse "empty group after an element"
                 (fn () => C.parseFormula "H2()")
      val () = raisesParse "nested empty group" (fn () => C.parseFormula "(())3")
      val () = raisesParse "zero count" (fn () => C.parseFormula "H0")
      val () = raisesParse "zero count, two digits" (fn () => C.parseFormula "H00")
      val () = raisesParse "zero group count" (fn () => C.parseFormula "(OH)0")
      val () = raisesParse "molar mass of a zero count" (fn () => C.molarMass "H0")
      val () = Harness.checkString "leading zero still accepted" ("H2 O10",
                 C.renderCounts (C.parseFormula "H02O10"))

      val () = Harness.section "parse: count limit (10^9)"
      val () = Harness.checkInt "10^9 accepted"
                 (1000000000, C.countOf "H" "H1000000000")
      val () = raisesParse "10^9 + 1" (fn () => C.parseFormula "H1000000001")
      val () = raisesParse "2^31" (fn () => C.parseFormula "H2147483648")
      val () = raisesParse "30 digits"
                 (fn () => C.parseFormula "H100000000000000000000000000000")
      val () = Harness.checkInt "group product 10^9 accepted"
                 (1000000000, C.countOf "H" "(H50000)20000")
      val () = raisesParse "group product too large"
                 (fn () => C.parseFormula "(H50000)50000")
      val () = raisesParse "group product just too large"
                 (fn () => C.parseFormula "(H50000)20001")
      val () = Harness.checkInt "merged count 10^9 accepted"
                 (1000000000, C.countOf "H" "H999999999OH")
      val () = raisesParse "merged count too large"
                 (fn () => C.parseFormula "H1000000000OH")
      val () = Harness.checkInt "atom count 10^9 accepted"
                 (1000000000, C.atomCount "H999999999O")
      val () = raisesParse "atom count too large"
                 (fn () => C.atomCount "H1000000000O1000000000")

      val () = Harness.section "molar mass (pinned table)"
      val () = checkApprox "H2O = 2H + O"
                 (2.0 * 1.008 + 15.999, C.molarMass "H2O")
      val () = checkApprox "CO2 = C + 2O"
                 (12.011 + 2.0 * 15.999, C.molarMass "CO2")
      val () = checkApprox "C6H12O6 = 6C + 12H + 6O"
                 (6.0 * 12.011 + 12.0 * 1.008 + 6.0 * 15.999,
                  C.molarMass "C6H12O6")
      val () = checkApprox "Ca(OH)2 = Ca + 2O + 2H"
                 (40.078 + 2.0 * 15.999 + 2.0 * 1.008, C.molarMass "Ca(OH)2")
      val () = checkApprox "Fe2(SO4)3 = 2Fe + 3S + 12O"
                 (2.0 * 55.845 + 3.0 * 32.06 + 12.0 * 15.999,
                  C.molarMass "Fe2(SO4)3")

      val () = Harness.section "molar mass (reference values)"
      val () = checkApproxTol 1E~3 "H2O approx 18.015" (18.015, C.molarMass "H2O")
      val () = checkApproxTol 1E~3 "CO2 approx 44.009" (44.009, C.molarMass "CO2")
      val () = checkApproxTol 1E~3 "glucose approx 180.156"
                 (180.156, C.molarMass "C6H12O6")
    in
      ()
    end
end
