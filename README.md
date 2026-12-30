# sml-chem

[![CI](https://github.com/sjqtentacles/sml-chem/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-chem/actions/workflows/ci.yml)

A chemistry toolkit in pure Standard ML — a curated periodic table, a
chemical-formula parser (with nested parentheses), molar-mass computation, and
stoichiometric **equation balancing** via the integer null space of the
element-conservation matrix. Built on
[`sml-matrix`](https://github.com/sjqtentacles/sml-matrix) for the dense linear
algebra. No FFI, no external dependencies, and **deterministic**,
byte-identically under both [MLton](http://mlton.org/) and
[Poly/ML](https://www.polyml.org/).

## Status

- 92 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-matrix` only; deterministic across compilers.
- Balancing is solved **exactly over the rationals** (arbitrary-precision
  `IntInf`), so the coefficients returned are always the smallest positive
  integers; the conservation `A·x = 0` is then re-verified through the vendored
  `Matrix`.
- Vendors `sml-matrix` (Layout B), so the repo builds standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-chem
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-matrix`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-chem/... (via smlpkg)
in
  ...
end
```

This brings `structure Chem` (and the vendored `Matrix`) into scope.

## Quick start

```sml
(* periodic table *)
val w  = Chem.weightOf "Fe"                  (* 55.845 *)
val fe = Chem.findByNumber 26                (* SOME { symbol = "Fe", ... } *)

(* formula parsing -> element/count list (first-appearance order, merged) *)
val c  = Chem.parseFormula "Fe2(SO4)3"       (* [("Fe",2),("S",3),("O",12)] *)
val n  = Chem.countOf "O" "Fe2(SO4)3"        (* 12 *)
val m1 = Chem.molarMass "H2O"                (* 18.015 *)
val m2 = Chem.molarMass "C6H12O6"            (* 180.156 *)

(* equation balancing -> smallest positive integer coefficients *)
val cs = Chem.balance "H2 + O2 = H2O"            (* [2, 1, 2] *)
val cm = Chem.balance "CH4 + O2 = CO2 + H2O"     (* [1, 2, 1, 2] *)
val cf = Chem.balance "Fe + O2 = Fe2O3"          (* [4, 3, 2] *)
val s  = Chem.renderBalanced "H2 + O2 = H2O"     (* "2 H2 + 1 O2 = 2 H2O" *)
```

## API (`signature CHEM`)

```sml
type element = { symbol : string, name : string, number : int, weight : real }

exception Unknown of string   (* unknown element symbol / number *)
exception Parse   of string   (* malformed chemical formula or equation *)
exception Balance of string   (* an equation that cannot be balanced *)

(* periodic table *)
val elements     : element list
val findBySymbol : string -> element option
val findByNumber : int -> element option
val weightOf     : string -> real

(* formula parsing *)
val parseFormula : string -> (string * int) list   (* first-appearance order *)
val countOf      : string -> string -> int
val atomCount    : string -> int
val molarMass    : string -> real
val renderCounts : (string * int) list -> string

(* equations *)
type equation = { reactants : string list, products : string list }
val parseEquation      : string -> equation
val conservationMatrix : string -> real list list   (* rows = elements *)
val balance            : string -> int list
val renderBalanced     : string -> string
```

### Conventions

- The atomic-weight table is **pinned** (IUPAC conventional standard atomic
  weights, 3–5 significant figures); molar masses are therefore deterministic
  and the test suite asserts against *this* table. `H 1.008`, `C 12.011`,
  `O 15.999` give `H2O = 18.015`, `CO2 = 44.009`, `C6H12O6 = 180.156`.
- `parseFormula` returns counts in **first-appearance** order, merging repeated
  and parenthesised groups: `Fe2(SO4)3 -> [("Fe",2),("S",3),("O",12)]`.
  Counts run from 1 to 10^9 (`H0`, `()` and larger counts raise `Parse`).
  `renderCounts` always shows the count (so `"Fe2 S3 O12"`, `"H2 O1"`).
- `parseEquation` accepts `=`, `->`, or `=>` as the yields arrow and `+`
  between species; whitespace around a species is ignored, but not inside one
  (`H2 O`). A repeated or dangling `=` or `+` raises `Parse`.
- `balance` builds the element-conservation matrix (rows = elements, columns =
  species with product counts negated), finds its one-dimensional null space by
  exact rational Gaussian elimination, and scales to the **smallest positive
  integers**. The result is in reactant-then-product order, matching
  `parseEquation`. Conservation is then re-verified via `Matrix.mul`.
- Real comparisons (molar masses) use an explicit epsilon; the integer results
  (counts, coefficients) are exact.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite, seeded with hand-derived vectors:
element lookups and pinned atomic weights, parser counts for
`H2O`/`CO2`/`C6H12O6`/`Ca(OH)2`/`Fe2(SO4)3`, molar masses against both the
pinned table and the conventional reference values, and balances for
`H2 + O2 = H2O -> 2,1,2`, `CH4 + O2 = CO2 + H2O -> 1,2,1,2`,
`Fe + O2 = Fe2O3 -> 4,3,2`, glucose combustion, ammonia synthesis, and an
iron-ore reduction.

## Example

`make example` prints a periodic-table slice, a formula/molar-mass table, and a
set of balanced equations (output is byte-identical under MLton and Poly/ML):

```
=== sml-chem demo =============================================

Periodic table (first 10 elements)
    Z  Sym Name           Weight
    1  H   Hydrogen        1.008
    2  He  Helium          4.003
    3  Li  Lithium         6.940
    4  Be  Beryllium       9.012
    5  B   Boron          10.810
    6  C   Carbon         12.011
    7  N   Nitrogen       14.007
    8  O   Oxygen         15.999
    9  F   Fluorine       18.998
   10  Ne  Neon           20.180

Formula parsing and molar mass
  Formula     Composition        Mass g/mol
  H2O         H2 O1                  18.015
  CO2         C1 O2                  44.009
  C6H12O6     C6 H12 O6             180.156
  Ca(OH)2     Ca1 O2 H2              74.092
  Fe2(SO4)3   Fe2 S3 O12            399.858
  NaCl        Na1 Cl1                58.440
  H2SO4       H2 S1 O4               98.072
  NH3         N1 H3                  17.031

Balanced equations
  H2 + O2 = H2O               ->  [2,1,2]        2 H2 + 1 O2 = 2 H2O
  CH4 + O2 = CO2 + H2O        ->  [1,2,1,2]      1 CH4 + 2 O2 = 1 CO2 + 2 H2O
  Fe + O2 = Fe2O3             ->  [4,3,2]        4 Fe + 3 O2 = 2 Fe2O3
  N2 + H2 = NH3               ->  [1,3,2]        1 N2 + 3 H2 = 2 NH3
  C6H12O6 + O2 = CO2 + H2O    ->  [1,6,6,6]      1 C6H12O6 + 6 O2 = 6 CO2 + 6 H2O
  Fe2O3 + C = Fe + CO2        ->  [2,3,4,3]      2 Fe2O3 + 3 C = 4 Fe + 3 CO2

===============================================================
```

The committed asset is [`assets/demo.txt`](assets/demo.txt).

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
