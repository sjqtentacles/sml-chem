(* chem.sml

   Implementation of `CHEM`.

   The periodic-table weights are a fixed, pinned table (IUPAC conventional
   standard atomic weights, 3-5 significant figures) so molar masses are
   deterministic; tests assert against THIS table.

   Equation balancing builds the element-conservation matrix (rows = elements,
   columns = species, reactants positive and products negative) and finds its
   one-dimensional integer null space by exact rational Gaussian elimination
   over `IntInf`, then scales to the smallest positive integers. *)

structure Chem :> CHEM =
struct
  type element = { symbol : string, name : string, number : int, weight : real }

  exception Unknown of string
  exception Parse   of string
  exception Balance of string

  (* ---- periodic table (pinned standard atomic weights) ---- *)

  val elements : element list =
    [ { symbol = "H",  name = "Hydrogen",   number = 1,  weight = 1.008 }
    , { symbol = "He", name = "Helium",     number = 2,  weight = 4.003 }
    , { symbol = "Li", name = "Lithium",    number = 3,  weight = 6.94 }
    , { symbol = "Be", name = "Beryllium",  number = 4,  weight = 9.012 }
    , { symbol = "B",  name = "Boron",      number = 5,  weight = 10.81 }
    , { symbol = "C",  name = "Carbon",     number = 6,  weight = 12.011 }
    , { symbol = "N",  name = "Nitrogen",   number = 7,  weight = 14.007 }
    , { symbol = "O",  name = "Oxygen",     number = 8,  weight = 15.999 }
    , { symbol = "F",  name = "Fluorine",   number = 9,  weight = 18.998 }
    , { symbol = "Ne", name = "Neon",       number = 10, weight = 20.180 }
    , { symbol = "Na", name = "Sodium",     number = 11, weight = 22.990 }
    , { symbol = "Mg", name = "Magnesium",  number = 12, weight = 24.305 }
    , { symbol = "Al", name = "Aluminium",  number = 13, weight = 26.982 }
    , { symbol = "Si", name = "Silicon",    number = 14, weight = 28.085 }
    , { symbol = "P",  name = "Phosphorus", number = 15, weight = 30.974 }
    , { symbol = "S",  name = "Sulfur",     number = 16, weight = 32.06 }
    , { symbol = "Cl", name = "Chlorine",   number = 17, weight = 35.45 }
    , { symbol = "Ar", name = "Argon",      number = 18, weight = 39.948 }
    , { symbol = "K",  name = "Potassium",  number = 19, weight = 39.098 }
    , { symbol = "Ca", name = "Calcium",    number = 20, weight = 40.078 }
    , { symbol = "Sc", name = "Scandium",   number = 21, weight = 44.956 }
    , { symbol = "Ti", name = "Titanium",   number = 22, weight = 47.867 }
    , { symbol = "V",  name = "Vanadium",   number = 23, weight = 50.942 }
    , { symbol = "Cr", name = "Chromium",   number = 24, weight = 51.996 }
    , { symbol = "Mn", name = "Manganese",  number = 25, weight = 54.938 }
    , { symbol = "Fe", name = "Iron",       number = 26, weight = 55.845 }
    , { symbol = "Co", name = "Cobalt",     number = 27, weight = 58.933 }
    , { symbol = "Ni", name = "Nickel",     number = 28, weight = 58.693 }
    , { symbol = "Cu", name = "Copper",     number = 29, weight = 63.546 }
    , { symbol = "Zn", name = "Zinc",       number = 30, weight = 65.38 }
    , { symbol = "Ga", name = "Gallium",    number = 31, weight = 69.723 }
    , { symbol = "Ge", name = "Germanium",  number = 32, weight = 72.630 }
    , { symbol = "As", name = "Arsenic",    number = 33, weight = 74.922 }
    , { symbol = "Se", name = "Selenium",   number = 34, weight = 78.971 }
    , { symbol = "Br", name = "Bromine",    number = 35, weight = 79.904 }
    , { symbol = "Kr", name = "Krypton",    number = 36, weight = 83.798 }
    , { symbol = "Ag", name = "Silver",     number = 47, weight = 107.868 }
    , { symbol = "Sn", name = "Tin",        number = 50, weight = 118.710 }
    , { symbol = "I",  name = "Iodine",     number = 53, weight = 126.904 }
    , { symbol = "Ba", name = "Barium",     number = 56, weight = 137.327 }
    , { symbol = "Pt", name = "Platinum",   number = 78, weight = 195.084 }
    , { symbol = "Au", name = "Gold",       number = 79, weight = 196.967 }
    , { symbol = "Hg", name = "Mercury",    number = 80, weight = 200.592 }
    , { symbol = "Pb", name = "Lead",       number = 82, weight = 207.2 }
    , { symbol = "U",  name = "Uranium",    number = 92, weight = 238.029 }
    ]

  fun findBySymbol s = List.find (fn e => #symbol e = s) elements
  fun findByNumber n = List.find (fn e => #number e = n) elements

  fun weightOf s =
    case findBySymbol s of
      SOME e => #weight e
    | NONE   => raise Unknown s

  (* ---- formula parsing ----

     Grammar:
       formula := group+
       group   := ( element | '(' formula ')' ) count?
       element := upper lower*
       count   := digit+   (absent => 1; at least 1)

     A count, also after multiplying out groups and merging duplicates, may
     be at most `maxCount`. That keeps every sum and product below within a
     32-bit int, so both compilers accept the same formulas.

     We parse into a flat list of (symbol, count) in appearance order, then
     merge duplicates while preserving first-appearance order. *)

  fun isUpper c = Char.isUpper c
  fun isLower c = Char.isLower c
  fun isDigit c = Char.isDigit c

  val maxCount = 1000000000

  fun tooLarge () =
    raise Parse ("count larger than " ^ Int.toString maxCount)

  (* Sum and product of counts in [0, maxCount]. *)
  fun addCount (a, b) =
    if a > maxCount - b then tooLarge () else a + b
  fun mulCount (a, b) =
    if b > 0 andalso a > maxCount div b then tooLarge () else a * b

  (* Merge (symbol, count) pairs, summing counts, keeping first-seen order. *)
  fun merge pairs =
    let
      fun add ([], s, n) = [(s, n)]
        | add ((s', n') :: rest, s, n) =
            if s' = s then (s', addCount (n', n)) :: rest
            else (s', n') :: add (rest, s, n)
    in
      List.foldl (fn ((s, n), acc) => add (acc, s, n)) [] pairs
    end

  fun parseFormula formula =
    let
      val cs = String.explode formula
      val n  = List.length cs
      val arr = Vector.fromList cs
      fun at i = Vector.sub (arr, i)

      (* read a count starting at i (>= 0 digits); default 1. *)
      fun readCount i =
        let
          fun loop (j, acc, seen) =
            if j < n andalso isDigit (at j)
            then loop (j + 1, addCount (mulCount (acc, 10),
                                        Char.ord (at j) - Char.ord #"0"), true)
            else if seen andalso acc = 0 then raise Parse "count of zero"
            else (if seen then acc else 1, j)
        in
          loop (i, 0, false)
        end

      (* read an element symbol (uppercase then lowercase letters) at i;
         returns (symbol, j). *)
      fun readSymbol i =
        if i < n andalso isUpper (at i) then
          let
            fun loop j =
              if j < n andalso isLower (at j) then loop (j + 1) else j
            val j = loop (i + 1)
          in
            (String.implode (List.tabulate (j - i, fn k => at (i + k))), j)
          end
        else raise Parse ("expected element symbol at position " ^ Int.toString i)

      (* parse a sequence of groups until end or a matching ')'. Returns the
         accumulated (symbol,count) list (in appearance order) and next index. *)
      fun parseSeq i acc =
        if i >= n then (List.rev acc, i)
        else
          case at i of
            #")" => (List.rev acc, i)
          | #"(" =>
              let
                val (inner, j) = parseSeq (i + 1) []
                val j2 =
                  if j < n andalso at j = #")" then j + 1
                  else raise Parse "unbalanced parenthesis"
                val () = if null inner then raise Parse "empty group" else ()
                val (mult, k) = readCount j2
                val scaled = List.map (fn (s, c) => (s, mulCount (c, mult))) inner
              in
                parseSeq k (List.revAppend (scaled, acc))
              end
          | c =>
              if isUpper c then
                let
                  val (sym, j) = readSymbol i
                  val ()  = if Option.isSome (findBySymbol sym) then ()
                            else raise Unknown sym
                  val (cnt, k) = readCount j
                in
                  parseSeq k ((sym, cnt) :: acc)
                end
              else raise Parse ("unexpected character '" ^ String.str c
                                ^ "' in formula")

      val () = if formula = "" then raise Parse "empty formula" else ()
      val (pairs, j) = parseSeq 0 []
      val () = if j <> n then raise Parse "trailing characters in formula"
               else ()
    in
      merge pairs
    end

  fun countOf elem formula =
    case List.find (fn (s, _) => s = elem) (parseFormula formula) of
      SOME (_, c) => c
    | NONE        => 0

  fun atomCount formula =
    List.foldl (fn ((_, c), acc) => addCount (acc, c)) 0 (parseFormula formula)

  fun molarMass formula =
    List.foldl (fn ((s, c), acc) => acc + real c * weightOf s) 0.0
      (parseFormula formula)

  fun renderCounts pairs =
    String.concatWith " "
      (List.map (fn (s, c) => s ^ Int.toString c) pairs)

  (* ---- equation parsing ---- *)

  type equation = { reactants : string list, products : string list }

  fun trim s =
    let
      fun isWs c = c = #" " orelse c = #"\t" orelse c = #"\n" orelse c = #"\r"
      fun dropWhile p [] = []
        | dropWhile p (x :: xs) = if p x then dropWhile p xs else x :: xs
      val cs = dropWhile isWs (String.explode s)
      val cs = List.rev (dropWhile isWs (List.rev cs))
    in
      String.implode cs
    end

  (* split a string on a single-character delimiter, keeping empty fields *)
  fun splitOn delim s =
    String.fields (fn c => c = delim) s

  fun parseSide s =
    let
      val parts = List.map trim (splitOn #"+" s)
    in
      if parts = [""]
      then raise Parse "equation needs reactants and products"
      else if List.exists (fn p => p = "") parts
      then raise Parse "missing species next to '+'"
      else parts
    end

  (* find the index of the yields separator: "=", "->" or "=>". *)
  fun parseEquation eqn =
    let
      (* normalise "->" and "=>" to "=" by replacing first occurrence. *)
      fun replaceArrow str =
        let
          val cs = String.explode str
          fun go [] = []
            | go (#"-" :: #">" :: rest) = #"=" :: rest
            | go (#"=" :: #">" :: rest) = #"=" :: rest
            | go (c :: rest) = c :: go rest
        in
          String.implode (go cs)
        end
      val normalised = replaceArrow eqn
      val sides = splitOn #"=" normalised
    in
      case sides of
        [lhs, rhs] =>
          { reactants = parseSide lhs, products = parseSide rhs }
      | _ => raise Parse "equation must contain exactly one '=' (or '->')"
    end

  (* ---- exact rationals over IntInf ---- *)

  structure Rat =
  struct
    type t = IntInf.int * IntInf.int   (* (num, den), den > 0, gcd = 1 *)

    fun gcd (a : IntInf.int, b) =
      if b = 0 then (if a < 0 then ~a else a) else gcd (b, a mod b)

    fun norm (nm, dn) =
      if dn = 0 then raise Div
      else
        let
          val s  = if dn < 0 then ~1 else 1
          val nm = nm * s
          val dn = dn * s
          val g  = gcd (nm, dn)
        in
          if g = 0 then (0, 1) else (nm div g, dn div g)
        end

    val zero : t = (0, 1)
    fun fromInt (i : int) : t = (IntInf.fromInt i, 1)
    fun add ((a, b), (c, d)) = norm (a * d + c * b, b * d)
    fun sub ((a, b), (c, d)) = norm (a * d - c * b, b * d)
    fun mul ((a, b), (c, d)) = norm (a * c, b * d)
    fun divide ((a, b), (c, d)) = norm (a * d, b * c)
    fun neg (a, b) : t = (~a, b)
    fun isZero ((a, _) : t) = a = 0
  end

  (* Reduced row-echelon form of an m x n matrix of rationals (mutating a
     2-D array). Returns the RREF rows. *)
  fun rref (rowsIn : Rat.t list list) =
    let
      val m = List.length rowsIn
      val n = case rowsIn of [] => 0 | r :: _ => List.length r
      val a = Array.fromList (List.map Array.fromList rowsIn)
      fun get (i, j) = Array.sub (Array.sub (a, i), j)
      fun set (i, j, v) = Array.update (Array.sub (a, i), j, v)
      fun swapRows (i, k) =
        let val ri = Array.sub (a, i) val rk = Array.sub (a, k)
        in Array.update (a, i, rk); Array.update (a, k, ri) end

      val lead = ref 0
      fun rowLoop r =
        if r >= m then ()
        else if !lead >= n then ()
        else
          let
            (* find a pivot row at column !lead at or below r *)
            fun findPivot i =
              if i >= m then NONE
              else if not (Rat.isZero (get (i, !lead))) then SOME i
              else findPivot (i + 1)
          in
            case findPivot r of
              NONE => (lead := !lead + 1; rowLoop r)
            | SOME piv =>
                let
                  val () = if piv <> r then swapRows (piv, r) else ()
                  val pivVal = get (r, !lead)
                  (* normalise pivot row so the pivot becomes 1 *)
                  val () =
                    let fun col j = if j < n
                                    then ( set (r, j, Rat.divide (get (r, j), pivVal))
                                         ; col (j + 1) )
                                    else ()
                    in col 0 end
                  (* eliminate the pivot column from every other row *)
                  val () =
                    let
                      fun elim i =
                        if i >= m then ()
                        else
                          ( if i <> r then
                              let val factor = get (i, !lead)
                                  fun col j =
                                    if j < n
                                    then ( set (i, j,
                                             Rat.sub (get (i, j),
                                               Rat.mul (factor, get (r, j))))
                                         ; col (j + 1) )
                                    else ()
                              in col 0 end
                            else ()
                          ; elim (i + 1) )
                    in elim 0 end
                in
                  lead := !lead + 1;
                  rowLoop (r + 1)
                end
          end
      val () = rowLoop 0
    in
      List.tabulate (m, fn i =>
        List.tabulate (n, fn j => get (i, j)))
    end

  (* one-dimensional integer null-space vector of the m x n rational matrix,
     scaled to smallest positive integers. NONE if the null space is not
     exactly one-dimensional. *)
  fun nullSpaceInt (rowsIn : Rat.t list list) =
    let
      val n = case rowsIn of [] => 0 | r :: _ => List.length r
      val r = rref rowsIn
      val rowArr = Array.fromList (List.map Array.fromList r)
      val m = Array.length rowArr
      fun get (i, j) = Array.sub (Array.sub (rowArr, i), j)
      (* pivot column of a row = first nonzero column, else NONE *)
      fun pivotCol i =
        let
          fun loop j =
            if j >= n then NONE
            else if not (Rat.isZero (get (i, j))) then SOME j
            else loop (j + 1)
        in loop 0 end
      (* pivot column -> its row *)
      val pivots =
        List.mapPartial (fn i => Option.map (fn c => (c, i)) (pivotCol i))
          (List.tabulate (m, fn i => i))
      val pivotCols = List.map #1 pivots
      val freeCols  = List.filter (fn c => not (List.exists (fn p => p = c) pivotCols))
                        (List.tabulate (n, fn j => j))
    in
      case freeCols of
        [f] =>
          let
            (* x[f] = 1; for each pivot (c, row): x[c] = -A[row][f] *)
            val x = Array.array (n, Rat.zero)
            val () = Array.update (x, f, Rat.fromInt 1)
            val () = List.app
                       (fn (c, row) =>
                          Array.update (x, c, Rat.neg (get (row, f))))
                       pivots
            (* clear denominators: multiply by lcm of denominators *)
            fun lcm (a, b) = (a * b) div Rat.gcd (a, b)
            val dens = List.tabulate (n, fn j => #2 (Array.sub (x, j)))
            val l = List.foldl (fn (d, acc) => lcm (acc, d)) 1 dens
            val ints = List.tabulate (n, fn j =>
              let val (nm, dn) = Array.sub (x, j)
              in (nm * l) div dn end)
            (* divide by gcd of all entries *)
            val g = List.foldl (fn (v, acc) => Rat.gcd (acc, v)) 0 ints
            val g = if g = 0 then 1 else g
            val reduced = List.map (fn v => v div g) ints
            (* make positive: if first nonzero is negative, negate all *)
            val firstSign =
              case List.find (fn v => v <> 0) reduced of
                SOME v => if v < 0 then ~1 else 1
              | NONE   => 1
            val signed = List.map (fn v => v * firstSign) reduced
          in
            if List.exists (fn v => IntInf.abs v > IntInf.fromInt maxCount) signed
            then raise Balance ("coefficient larger than "
                                ^ Int.toString maxCount)
            else SOME (List.map IntInf.toInt signed)
          end
      | _ => NONE
    end

  (* ---- balancing ---- *)

  (* Shared system builder: returns the element symbols (appearance order),
     the species list, the reactant count, and the signed integer conservation
     entries as rows-by-element. *)
  fun buildSystem eqn =
    let
      val { reactants, products } = parseEquation eqn
      val species = reactants @ products
      val nR = List.length reactants
      val comps = List.map parseFormula species
      val allElems =
        let
          fun add ([], acc) = acc
            | add ((s, _) :: rest, acc) =
                if List.exists (fn e => e = s) acc
                then add (rest, acc)
                else add (rest, acc @ [s])
        in
          List.foldl (fn (comp, acc) => add (comp, acc)) [] comps
        end
      fun countIn (comp, sym) =
        case List.find (fn (s, _) => s = sym) comp of
          SOME (_, c) => c
        | NONE        => 0
      (* signed integer entries, row per element *)
      val intRows =
        List.map
          (fn elem =>
             List.tabulate (List.length species, fn j =>
               let
                 val comp = List.nth (comps, j)
                 val c = countIn (comp, elem)
               in
                 if j < nR then c else ~c
               end))
          allElems
    in
      { elems = allElems, species = species, nR = nR, intRows = intRows }
    end

  fun conservationMatrix eqn =
    let
      val { intRows, ... } = buildSystem eqn
      (* route through the vendored Matrix to materialise the real matrix *)
      val m = Matrix.fromRows
                (List.map (fn row => List.map Real.fromInt row) intRows)
    in
      Matrix.toRows m
    end

  fun balance eqn =
    let
      val { intRows, species, ... } = buildSystem eqn
      val matrix = List.map (fn row => List.map Rat.fromInt row) intRows
    in
      case nullSpaceInt matrix of
        SOME coeffs =>
          if not (List.all (fn c => c > 0) coeffs) then
            raise Balance "no positive integer balance exists"
          else
            let
              (* verify conservation via the vendored Matrix: A · x = 0 *)
              val a = Matrix.fromRows
                        (List.map (fn row => List.map Real.fromInt row) intRows)
              val x = Matrix.fromRows
                        (List.map (fn c => [Real.fromInt c]) coeffs)
              val prod = Matrix.mul (a, x)
              val ok = List.all (fn row =>
                         List.all (fn v => Real.abs v <= 1E~6) row)
                         (Matrix.toRows prod)
            in
              if ok then coeffs
              else raise Balance "internal: balance failed verification"
            end
      | NONE => raise Balance "equation is not uniquely balanceable"
    end

  fun renderBalanced eqn =
    let
      val { reactants, products } = parseEquation eqn
      val coeffs = balance eqn
      val nR = List.length reactants
      val rCoeffs = List.take (coeffs, nR)
      val pCoeffs = List.drop (coeffs, nR)
      fun term (c, f) = Int.toString c ^ " " ^ f
      fun side (cs, fs) =
        String.concatWith " + " (ListPair.map term (cs, fs))
    in
      side (rCoeffs, reactants) ^ " = " ^ side (pCoeffs, products)
    end
end
