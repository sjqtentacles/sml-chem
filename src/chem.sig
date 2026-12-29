(* chem.sig

   A small chemistry toolkit in pure Standard ML: a curated periodic-table
   data set, a chemical-formula parser (with nested parentheses), molar-mass
   computation, and stoichiometric equation balancing via the integer null
   space of the element-conservation matrix.

   Everything is deterministic Basis-library arithmetic, byte-identical under
   MLton and Poly/ML. Equation balancing is solved exactly over the rationals
   (arbitrary-precision `IntInf`), so the returned coefficients are always the
   smallest positive integers. *)

signature CHEM =
sig
  (* A periodic-table entry: element symbol ("H", "Fe"), full name, atomic
     number Z, and standard atomic weight (g/mol). *)
  type element = { symbol : string, name : string, number : int, weight : real }

  exception Unknown of string   (* unknown element symbol / number *)
  exception Parse   of string   (* malformed chemical formula or equation *)
  exception Balance of string   (* an equation that cannot be balanced *)

  (* --- periodic table --- *)

  (* All tabulated elements, in ascending atomic-number order. *)
  val elements     : element list
  (* Look up an element by symbol / by atomic number. *)
  val findBySymbol : string -> element option
  val findByNumber : int -> element option
  (* Standard atomic weight of a symbol; raises `Unknown` if untabulated. *)
  val weightOf     : string -> real

  (* --- formula parsing --- *)

  (* Parse a chemical formula into an element -> count association list, in
     first-appearance order, with repeated/parenthesised groups merged.
       parseFormula "Fe2(SO4)3"  =>  [("Fe",2),("S",3),("O",12)]
     Raises `Parse` on malformed input (including an empty group "()", a count
     of 0, and any count, multiplied out and merged, above 10^9), `Unknown` on
     an untabulated element. *)
  val parseFormula : string -> (string * int) list
  (* Count of one element within a formula (0 if absent). *)
  val countOf      : string -> string -> int
  (* Total atom count across all elements; raises `Parse` above 10^9. *)
  val atomCount    : string -> int
  (* Molar mass (g/mol) = Σ count · standard-atomic-weight. *)
  val molarMass    : string -> real
  (* Render a composition list, e.g. [("Fe",2),("S",3),("O",12)] -> "Fe2 S3 O12"
     (the count is always shown, including 1). *)
  val renderCounts : (string * int) list -> string

  (* --- equation balancing --- *)

  type equation = { reactants : string list, products : string list }

  (* Parse "H2 + O2 = H2O" into reactant / product formula lists. Accepts
     '=', "->", or "=>" as the yields separator (exactly one) and '+' between species.
     Whitespace around a species is dropped. Raises `Parse` if a side or a
     species is empty; the species themselves are not checked here. *)
  val parseEquation : string -> equation

  (* The element-conservation matrix as a list of rows (one per element, in
     appearance order) and columns (one per species, reactants then products;
     product counts are negated). Built through the vendored `Matrix` so that
     `Σ_species coeff · column = 0` expresses conservation. *)
  val conservationMatrix : string -> real list list

  (* Balance an equation, returning the smallest positive integer coefficients
     in reactant-then-product order (matching `parseEquation`'s lists).
       balance "H2 + O2 = H2O"  =>  [2,1,2]
     Raises `Balance` if the equation has no positive integer balance, or one
     with a coefficient above 10^9. *)
  val balance       : string -> int list

  (* Render a balanced equation as a string, e.g.
     "2 H2 + 1 O2 = 2 H2O" (coefficients always shown). *)
  val renderBalanced : string -> string
end
