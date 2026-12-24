# MirrorWorld objects: the base

The full account of each object of this group whose account is longer than a line of the README's table, in the words it had as a row of that table. The index, one line per object, is [What is here](../README.md#what-is-here); each object's own head comment sits in its `.cs` file.

## ModP

[`ModP.cs`](../ModP.cs)

the world's **exact arithmetic**, in one place: `Mod`, `AddMod`, `MulMod`, `ModPow`, `ModInverse`, `SqrtMinusOne`, `IsPrime`, `PrimeFactors`, `RootOfOrder`, `Rank`, `SparseRank` (the rank of rows given as column maps, taken on a [`SparseTable`](#sparsetable)), `CyclotomicPrime`, and `Word`, the product at the first of the list's primes (`WordPrime`) in one 64-bit word, for loops that keep their residues reduced. Seven objects walk past the wall by refusing floating point (Seed, LevelCollision, BlindSeat, Divisor, Crack, CollisionGap, EndCount) and this is the arithmetic all seven are written in, EndCount's two counts and their lift on `SparseTable`. `CyclotomicPrime(order, above)` (2026-09-08) is: the first prime ≡ 1 mod `order` above a floor usable by the bounded x<500 root search, which is the field a comb is read in since 2cos(mπ/n) = ζ^m + ζ^−m. It was private inside `LevelCollision` until `CollisionGap` needed the same search, and moving it rather than copying it is the whole point of this file. ONE prime list, `{998244353, 1004535809}` (EndCount's upper bounds and lift read ten, these two first, as plain integer ranks), and the choice is forced rather than preferred: both are 1 mod 4, so −1 is a square at each and Divisor's GAUSSIAN ranks can share the list with the plain integer ranks; a list headed by 2³¹−1, which is 3 mod 4, cannot do that at both of its primes, and a shared list is exactly one that must serve at both. The int-before-widening trap is guarded here, in one place (`SparseTable`'s words have tests of their own), together with a refusal of a non-positive modulus and of a ragged row set. Not a GameObject: it states no physics, prints nothing and appears in no Own or Inherited bucket, the shape `Formulas` and `Topology` already have here. Gated by `ModPTests`, every gate against a route independent of the one it judges

## SparseTable

[`SparseTable.cs`](../SparseTable.cs)

the **elimination the end count runs on**, like `ModP` no GameObject: a sparse integer matrix laid out once and taken apart modulo as many primes as asked, for its `Rank` and for the `Relations` among its rows, each row that depends on the rows before it given by the independent ones among them. Neither answer depends on the order the columns are taken in, and the work does: the columns are numbered by how many rows reach them, the fewest first, so that a pivot row, which starts at the first of its columns, is as a rule subtracted from few rows. A residue is a 32-bit word and each place of the row in hand one 64-bit sum of products, divided by the prime only when the place is read; that holds for primes up to 2³¹ − 1, and the rank modulo a larger one goes through `WideRank`, on `ModP.MulMod`. `EndCount` ranks its spans and lifts its kernels on it, and `ModP.SparseRank`, which the sextant's intertwining reads, is its rank with the modulus checked. Gated by `SparseTableTests`: the rank against the dense `ModP.Rank`, an elimination written apart from it, and every relation multiplied out in BigInteger

## Binomials

[`Binomials.cs`](../Binomials.cs)

the theodolite's **binomial machinery**, like `ModP` no GameObject: equations ∏ u^e = Num/Den with integer exponents and Gaussian-integer constants (`GaussBig`), kept as equations and never as numbers; `Solve` decides a system by Euclid on the exponent columns (unimodular row operations, the constants carried multiplicatively and cancelled by their Gaussian common divisor), consistent exactly when every emptied row reads Num = Den, an exponent past an int throwing; an elimination of the same system runs first, row by row, with the constants modulo `ModP.WordPrime` in 64-bit words, where an emptied row with Num ≠ Den is a no for the system itself and anything else decides nothing, so only what passes there is eliminated exactly; `RationalSolution` gives a point only where no irrational root is needed (`SquareRoot`, exact or absent).

## Formulas

[`Formulas.cs`](../Formulas.cs)

the adopted F-registry closed forms (112 members over 65 distinct F/D ids, plus the two helpers `OmegaMem` and `Qstar`, so 114 public members; F161's five integer faces are the newest, 2026-09-08), each verbatim and tier-tagged. The ids are NOT contiguous: 33 of F1..F71 are absent, so this file is a chosen subset of the registry and not a prefix of it. Count them by scanning every `public` line for an `F<n>_`/`D<n>_` identifier; a regex keyed on the return type misses the four tuple-returning members (F3, F7, F8, F63) and undercounts by ten members and four ids (102/61 against the 112/65 above; it read 98/60 against 102/63 on 2026-08-24, when the gap was four and three)
