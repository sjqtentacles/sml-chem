(* demo.sml

   A deterministic tour of `sml-chem`: a slice of the periodic table, a table
   of parsed formulas with their compositions and molar masses, and a set of
   balanced equations. The output is byte-identical across MLton and Poly/ML
   (no floating-point formatting that differs between compilers).

   Build and run with `make example`. *)

structure C = Chem

fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end
fun line s = print (s ^ "\n")

fun padR n s = StringCvt.padRight #" " n s
fun padL n s = StringCvt.padLeft  #" " n s

val () = line "=== sml-chem demo ============================================="
val () = line ""

(* ---- periodic-table slice ---- *)
val () = line "Periodic table (first 10 elements)"
val () = line ("  " ^ padL 3 "Z" ^ "  " ^ padR 4 "Sym" ^ padR 12 "Name"
               ^ padL 9 "Weight")
val () =
  List.app
    (fn e =>
       line ("  " ^ padL 3 (Int.toString (#number e)) ^ "  "
             ^ padR 4 (#symbol e) ^ padR 12 (#name e)
             ^ padL 9 (fmt 3 (#weight e))))
    (List.filter (fn e => #number e <= 10) C.elements)
val () = line ""

(* ---- formula parsing & molar mass ---- *)
val formulas = ["H2O", "CO2", "C6H12O6", "Ca(OH)2", "Fe2(SO4)3", "NaCl",
                "H2SO4", "NH3"]
val () = line "Formula parsing and molar mass"
val () = line ("  " ^ padR 12 "Formula" ^ padR 18 "Composition"
               ^ padL 11 "Mass g/mol")
val () =
  List.app
    (fn f =>
       line ("  " ^ padR 12 f
             ^ padR 18 (C.renderCounts (C.parseFormula f))
             ^ padL 11 (fmt 3 (C.molarMass f))))
    formulas
val () = line ""

(* ---- balanced equations ---- *)
val equations =
  [ "H2 + O2 = H2O"
  , "CH4 + O2 = CO2 + H2O"
  , "Fe + O2 = Fe2O3"
  , "N2 + H2 = NH3"
  , "C6H12O6 + O2 = CO2 + H2O"
  , "Fe2O3 + C = Fe + CO2"
  ]
val () = line "Balanced equations"
val () =
  List.app
    (fn e =>
       let
         val coeffs = C.balance e
         val cstr = "[" ^ String.concatWith ","
                            (List.map Int.toString coeffs) ^ "]"
       in
         line ("  " ^ padR 28 e ^ "->  " ^ padR 13 cstr
               ^ "  " ^ C.renderBalanced e)
       end)
    equations
val () = line ""
val () = line "==============================================================="
