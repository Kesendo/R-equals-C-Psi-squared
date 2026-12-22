# The Letter Cube

**The question it answers.** Where a Pauli string sits with respect to the three kinds of light, dephasing along X, Y or Z, what each light charges it, and what turns it into other strings. A Pauli string on N sites is a product of the letters I, X, Y and Z, one per site, written site 0 first. The 4^N strings are a basis of the operators on the N sites, so a state is a sum of them, and the generator L of the motion, dρ/dt = L(ρ), is a matrix on that basis: L(ρ) = −i[H, ρ] plus one term for each jump, an operator through which the surroundings act on the sites. These pages call dephasing along a letter P light along P. At rate γ on a site it is the term γ·(PρP − ρ), which leaves a string alone where the string's letter on that site commutes with P and charges it 2γ where the two anticommute.

So each letter answers three questions, one for each light: I anticommutes with none of Z, X and Y, and each other letter with exactly two of them. Counting, for each P, the sites whose letter anticommutes with P gives the string's point (k_Z, k_X, k_Y). The four letters sit on four corners of the unit cube, every two of them differing in two coordinates, and the strings of N sites sit on the lattice points of a tetrahedron inside the cube of side N, those whose coordinates add up to an even number: the letter cube. Light charges a string a rate, its height, and turns no string into another; where the light along each letter has the same rate on every site, the height is read off the point. A term of the Hamiltonian H carries a string it anticommutes with to one other string, a step. A jump on one site that is no Pauli letter can also send one letter toward another, an arrow, as the loss σ⁻ = |0⟩⟨1| does. And the maps of one site that seven generators reach, each sending every letter to a letter times a unit, 192 of them up to a global phase, are the cube's moves; [the sextant](SEXTANT.md) tries them, the same map on every site, on a setting, its word for a Hamiltonian with its jumps and their rates.

The cube decides nothing about a spectrum, such as whether it pairs, its eigenvalues, counted with multiplicity, unchanged under λ ↦ −λ − c for some c. The sextant and [the theodolite](THEODOLITE.md) read in its letters, the sextant asks its moves, and the cube is a figure on which to read a question by hand before computing it ([below](#reading-a-string-by-hand)). Its figure, its sources and its proofs are §7 to §9 of [The One Square](../../../docs/THE_ONE_SQUARE.md#7-the-cube-three-squares-at-once).

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the letter cube, and what they returned.
compute/MirrorWorld/LetterCube.cs: the head comment (coordinates, heights, steps, arrows, moves, a state read as
words, what stays outside, the words fenced) and every member; Own lists coordinates, height, step, arrow and moves,
not a state's words. compute/MirrorWorld/Program.cs: the run mode lettercube (N from 1 to 8, 4 when left out, the
refusal, anything after N ignored, the steps read on min(N, 4) sites, the heights and arrows printed as the real
part of 4T over four). RunModes.cs: its help line. compute/MirrorWorld/objects/INSTRUMENTS.md: the LetterCube section. compute/MirrorWorld/README.md: the LetterCube line, the Run block
line, Start here. compute/MirrorWorld.Tests: LetterCubeTests (29 tests, 41 cases: the letters' points, the strings
filling the even points of the tetrahedron as sets at N = 1 to 6, the centre counted at N = 2, 4, 6 and 8, the heights
against the dense dissipator, the half-turns over every rate triple from 0 to 3, R against a table of letters and
MirrorGroup's R, the parity cube against Hardness.Cube, the steps, the edges, the transfer matrices of seven jumps
against the dense dissipator, the closure of 192 holding the fourteen named uniform moves, a state's words against dense
products), RunModesTests (this door's step lines at N = 1, 3 and 8 and its refusals), CarrierTests, SextantTests,
SandwichSumTests, TheodoliteTests, SextantFluxAreaTests, HardnessTests, SieveTests and StitchTests, among others, where
they touch the cube. Its readers in MirrorWorld: the Sextant (Strings,
CommutatorCoefficient, TransferTimesFour, LetterIndex, WithLetter, ChainTerms, Closure, Move, SiteMove, FromSandwich,
LetterMatrix, Lowering and Raising), the
Theodolite (the Gaussian integers and the letter matrices; its sandwiches are its own), SandwichSum, the Carrier (the
Point type; it reads the point off the masks itself), the Sieve and the Stitch (the Gaussian integers and the letter
matrices), TiltedAxes and Binomials (the Gaussian integers); nothing outside LetterCube.cs and its
tests calls HeightWeights, RightShift, Transpose, Parities, Edges, Height, HalfTurn or TetrahedronPoints.
docs/THE_ONE_SQUARE.md: §7 (the coordinates, the tetrahedron, the heights as the absorption theorem's rate law, the
half-turn criterion for the dissipator alone, the centre, the polarity cube read mod 2), §8 (one term, one step; the
two ends as two edges; the picture, with the artifact), §9 (the table of moves, the damping's arrow, the element S_XY,
where the cube is silent), §12 (what is Python only, what stays open). simulations/framework/letter_cube.py: the Python
twin, seventeen public functions, of which the port leaves out the coordinate table and the centroid; simulations/framework/
cube_tables.py holds the transfer matrices and the 192 moves in exact sympy arithmetic. simulations/mirror/diagonal_square_gate.py
(S8, S9) and simulations/mirror/cube_moves_gate.py (the moves; M8 and M9 on the arrows): the gates. The artifact The Letter
Cube, linked from §8: a start string on 3 to 6 sites under bonds of the XYZ family, fields along X and Z and light along
Z, walked in time in the browser; the page points to it for input of one's own. reflections/ON_THE_ONE_SQUARE.md: the
telling in plain words. experiments/mirror/THE_CUBE_SITE_BY_SITE.md: the theodolite's road.
ClaudeTasks/2026-10-14-cube-instrument: the plan named the object and its run mode, tables for standard systems; the
navigation device it planned became the Sextant; no door for input of one's own was planned.
docs/ANALYTICAL_FORMULAS.md: no entry has the cube as its subject; readings on it stand in F43, F49e, F63, F98, F137,
F167 and F170 among others, and F168 is minted for a result found on it; the rate law is the absorption theorem's; the
half-turn criterion is experiments/mirror/DEPOLARIZING_PALINDROME.md's, which F138 cites as a rate-pairing on one site's four
rates. The OpenArcs registry: no arc on the cube by name;
f138_clause_two_sweep and mirrorworld_what_is_missing are adjacent. fw.Confirmations: nothing. docs/GLOSSARY.md: the
entry letter cube, which names LetterCube and the Sextant; no headword for height, edge, half-turn or arrow. The typed
layer: no claim or witness has the cube's coordinates, steps or arrows as its subject; ThreeDephasingDiagonalsOrbitClaim,
DiagonalWitness (inspect root diagonal), PolarityCubeMap and KleinEightCellClaim hold parts of it without naming it,
and several claims read results on the cube by name, PolarityLayerOriginClaim, F63LCommutesPi2Pi2Inheritance and
MirrorLocalityBoundClaim among them; the Diagnostics witness SodiumExperimentInStringsWitness (root sodium) gates the
strings of a cell at the cube's k_Z and names, without running it, what LetterCube reads for a one-site jump. docs/CAUGHT_ERRORS.md, among the entries on the cube: 2026-09-28 (the closure's
order), 2026-10-04 (a move's coordinate change reversed), 2026-10-07 and 2026-10-08 (the moves of §9), 2026-10-18 (the
arrow read as lowering p and q), 2026-11-07 (letter_cube.py credited with the closure),
2026-11-14 (the artifact's budget), 2026-11-18 (arrow and half-turn used against LetterCube's senses), 2026-11-29
(TransferTimesFour in unchecked 64-bit arithmetic, the sextant's ceiling; jump strings pointed at sextant N),
2026-11-30 (the cube's moves taken for the theodolite's), 2026-12-02 (this door: a step list printed empty where no
term fits).
Adjacency: the end count's two ends under light along Z on every site sit on the cube's two edges, joined in §8's
subsection on the two ends and in neither object's code; PauliMode's Klein cells, (n_Y, n_Z) mod 2, are a function of
the point, and neither names the other; Hardness.Cube and the Carrier are docked in the tests; LetterCube cites the character of
MirrorGroup.AdZ, and MirrorGroup cites LetterCube for the closure. Copies to keep in step: the LetterCube and Sextant sections of objects/INSTRUMENTS.md, the README's lines for both, its Run block and Start
here, the help line, the comments of LetterCube.cs on non-Pauli jumps and on the uniform moves, LetterCubeTests' comment on the
closure, docs/THE_ONE_SQUARE.md (its Status line, §9's paragraph on where the answers already stood, and §12, on the
uniform moves) and SEXTANT.md (reader 3).
The outputs below are real runs, made on 2026-12-02.
-->

## What goes in

`dotnet run --project compute/MirrorWorld -- lettercube [N]`, run from the repository root, with N from 1 to 8, and 4 when left out. Nothing else goes in: the run prints fixed examples at that N. A number outside 1 to 8, or a word, is refused on the error stream with the exit code 2, nothing going to the output stream,

```
lettercube N: N from 1 to 8
```

and anything after N is ignored.

Input of one's own goes elsewhere. A start string walked in time under a chain of one's own: [The Letter Cube](https://claude.ai/artifact/HZuKEPuP1uTSbXC62rKDXL) in the browser, any start string on 3 to 6 sites, bonds J_x·XX + J_y·YY + J_z·ZZ, fields along X and Z and light along Z at a rate from 0 to 0.5, each the same on every bond or site unless the bonds are steered one by one while time runs, outside MirrorWorld ([One Square, The picture](../../../docs/THE_ONE_SQUARE.md#the-picture)). The cube's moves asked of a setting of one's own: `sextant decide` ([the sextant's page](SEXTANT.md)). A string, a term, a jump or a state of one's own: from code ([below](#from-code)).

## What comes out

At N = 4; the list under the block reads it line by line:

```
=== the letter cube, N = 4 (docs/THE_ONE_SQUARE.md §7) ===
  the letters: I (0,0,0), X (1,0,1), Y (1,1,0), Z (0,1,1) in (k_Z, k_X, k_Y), k_P = letters anticommuting with P
  256 strings on 35 lattice points, the even points of the tetrahedron, C(N+3, 3) = 35
  the centre (N/2, N/2, N/2): 24 strings (only when 4 | N)
  the edges R exchanges, (k_Z, k_X, k_Y) -> (N - k_Z, k_X, N - k_Y):
    R applied letter by letter lands on (N - k_Z, k_X, N - k_Y) for 256 of 256 strings;
    it carries all 16 populations {I, Z}^N (k_Z = 0) onto the far edge k_Z = N
  the height of a string under dephasing at one rate per letter, 2(g_Z k_Z + g_X k_X + g_Y k_Y); which half-turns pair the rates:
    (g_Z, g_X, g_Y) = (1, 0, 0): half-turns about [X, Y]
    (g_Z, g_X, g_Y) = (0, 1, 1): half-turns about [Z]
    (g_Z, g_X, g_Y) = (1, 1, 1): half-turns about []
    (g_Z, g_X, g_Y) = (2, 0, 1): half-turns about [X]
  the Hamiltonian's steps (§8) on the chain, every step (dk_Z, dk_X, dk_Y) the placed terms make:
    Heisenberg XX + YY + ZZ (N = 4): (-2, 0, 0) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (2, 0, 0)
    XY XX + YY (N = 4): (-2, 0, 0) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (2, 0, 0)
    Ising ZZ (N = 4): (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0)
    Heisenberg + an X field (N = 4): (-2, 0, 0) (-1, 0, 1) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (1, 0, -1) (2, 0, 0)
    a bond steps w by one; P (x) P steps +-2 along one axis other than P; a field P steps on a face diagonal of k_P = const
  the arrows of a jump (§9): heights (rates of I, X, Y, Z) and arrows (moves between letters), from its Pauli-transfer matrix:
    dephasing Z at 1: heights [0, 2, 2, 0], arrows []
    loss sigma^- at 4: heights [0, 2, 2, 4], arrows [I -> Z (4)]
    gain sigma^+ at 4: heights [0, 2, 2, 4], arrows [I -> Z (-4)]
    thermal: loss 3, gain 1: heights [0, 2, 2, 4], arrows [I -> Z (2)]
    infinite temperature: loss 2, gain 2: heights [0, 2, 2, 4], arrows []

  the moves (§9): the one-site closure of the generators, 192 maps modulo a global phase; asked of a setting: run mode `sextant N`

  WHAT THE TWO BUCKETS SAY. The axes are 'anticommutes with the frame's z, x, y': the frame is inherited,
  the coordinates, the heights, the steps, the arrows and the moves are the cube's own.
    own       (left) : coordinates, height, step, arrow, moves
    inherited (right): x, y, z
```

- **The letters.** Each letter's point, one coordinate for each light: X anticommutes with Z and with Y, so it sits at (1, 0, 1). A string's point is the sum of its letters' points, k_Z = n_X + n_Y, k_X = n_Y + n_Z and k_Y = n_X + n_Z, with n_P the number of sites carrying the letter P, and w = n_X + n_Y + n_Z = (k_Z + k_X + k_Y)/2 is the number of letters other than I.
- **The strings and the points.** The 4^N strings, the number of distinct points they reach, counted, and C(N + 3, 3), the number of lattice points of the tetrahedron with corners I^N = (0, 0, 0), X^N = (N, 0, N), Y^N = (N, N, 0) and Z^N = (0, N, N) whose coordinates add up to an even number. The run prints the two counts. Every point a string reaches is one of those even points, since n_X, n_Y and n_Z are counts adding up to at most N, so where the two counts agree, as they do at every N the run takes, the two sets agree; the sets themselves are compared at N = 1 to 6 (`The_Strings_Fill_The_Even_Lattice_Points_Of_The_Tetrahedron`).
- **The centre**, the point (N/2, N/2, N/2): N!/((N/4)!)⁴ strings where 4 divides N and none otherwise, from the formula, which `The_Centre_Holds_Strings_Only_When_Four_Divides_N` holds against a count of the strings at N = 2, 4, 6 and 8; at odd N the centre is no lattice point, and the test holds the formula's 0.
- **R's edges.** R multiplies from the right by X^N, ρ ↦ ρ·X^N, which on every site sends I and X to each other and Y and Z to each other, each up to a unit. The run applies it to every string and counts those that land at (N − k_Z, k_X, N − k_Y); then it counts the strings of I and Z alone that land on the strings of X and Y alone, 2^N of them. The strings of I and Z alone are the edge k_Z = 0 of the tetrahedron and carry the populations, the entries whose ket and bra agree at every site; the strings of X and Y alone are the opposite edge k_Z = N and carry the entries whose ket and bra disagree at every site. Under light along Z at one rate γ on every site the first fade at rate 0 and the second at 2Nγ, the most any string pays ([One Square, The two ends as two edges](../../../docs/THE_ONE_SQUARE.md#the-two-ends-as-two-edges)). The end count does not read the cube, but under that light its near end is counted among the strings of I and Z alone and its far end among those of X and Y alone ([its page](ENDCOUNT.md)).
- **Heights and half-turns.** g_P, the run's name for γ_P, is the rate of light along P, the same on every site, and 2(g_Z k_Z + g_X k_X + g_Y k_Y) is the rate at which the dissipator alone makes a string fade, its height; with rates that change from site to site the height is the sum over the sites of each site's share (`Height`, with a rate triple per site; `Pauli_Dephasing_Charges_Each_String_Its_Height` holds it against the dense dissipator, and the formula against it). The half-turn about the k_P axis, the turn of the unit cube by π about its line through the centre parallel to that axis, flips the two coordinates other than k_P, k ↦ 1 − k; on one site's letters it sends I to P and the other two letters to each other. It pairs the rates when each letter's height on that site plus its image's is one number for all four letters, so that the site's rates are symmetric in pairs about their middle, and it does exactly when g_P = 0 (`A_HalfTurn_Pairs_The_Rates_Exactly_When_Its_Letter_Is_Free`, every triple of rates from 0 to 3); the run lists those that do in the order Z, X, Y. That is the dissipator alone: with H on, whether the spectrum pairs is asked of the sextant, the end count or the sieve. Under light along Z alone, (1, 0, 0), the half-turn about X exchanges I with X and Y with Z, as R does ([One Square, The dissipator's palindrome as a half-turn](../../../docs/THE_ONE_SQUARE.md#the-dissipators-palindrome-as-a-half-turn)).
- **The steps.** Four families of terms, each template laid on every run of consecutive sites of an open chain, a one-letter template on every site, on min(N, 4) sites. A placed term T and a string σ either commute, and then T gives σ no step, or anticommute, and then [T, σ] = 2·i^k·τ for one string τ, the product T·σ with its phase taken off; the step is τ's point minus σ's. A step depends only on the letters under the term, so a template makes the same steps on every chain it fits on, and the steps read on at most four sites are those of every longer chain; on one site no two-site term fits, and the step lines say so ([Other lengths](#other-lengths)). The last of the step lines, `a bond steps w by one; …`, is printed text, which tests hold: a two-site term with two letters other than I changes w by exactly one (`A_Bond_Steps_To_The_Adjacent_Plane_And_P_P_Along_One_Axis`), a bond P⊗P steps ±2 along one of the two axes other than P, and a field P, one letter on one site, keeps w and steps on a diagonal of a face k_P = const (`A_Field_Steps_On_A_Face_Diagonal`). A Pauli dissipator moves no string: every step a string takes under Pauli light is the Hamiltonian's.
- **The arrows.** A jump J on one site at rate r acts there as D(ρ) = r·(JρJ† − ½{J†J, ρ}). Read on the four letters through its Pauli-transfer matrix T[a, b] = Tr(P_a·D(P_b))/2, its diagonal is minus the letters' heights, listed for I, X, Y and Z, and each other entry that is not zero is an arrow from the letter b to the letter a with the coefficient T[a, b] (the run's heading calls arrows moves between letters; on this page a move is one of the maps below). Light along Z at rate 1 charges X and Y 2 each and draws no arrow, and no Pauli jump draws one (`A_Pauli_Jump_Is_A_Height_Alone`). The loss σ⁻ at rate r charges X and Y r/2 each and Z r, as light along X and along Y at r/4 each would, and draws one arrow, I → Z with +r: with Z|0⟩ = |0⟩, it feeds Z from the identity, which carries the trace, and that is the decay toward |0⟩ (`Damping_Is_A_Height_And_One_Arrow`). The gain σ⁺ = |1⟩⟨0| turns the arrow's sign; loss and gain together leave it the loss rate minus the gain rate, and at equal rates none (`Gain_Turns_The_Arrow_And_Equal_Rates_Cancel_It`). The transfer matrices of seven single jumps, at rates 1 and 3, are held against the dense dissipator (`The_Transfer_Matrix_Is_The_Dense_Dissipator_Read_On_The_Letters`); sums of a loss and a gain on one site, at the rates (3, 1), (2, 5) and (4, 4), are held against their heights and arrows by `Gain_Turns_The_Arrow_And_Equal_Rates_Cancel_It`. The run prints whole numbers because its rates are chosen so; the code holds 4T, in Gaussian integers.
- **The moves.** The run counts the maps of one site that seven generators reach: the multiplications by X and by Z from either side (X·ρ, Z·ρ, ρ·X, ρ·Z), the conjugations by X + Z, which swaps X and Z, and by S = diag(1, i), the quarter-turn about Z, and the transpose. Every map they reach sends each letter to a letter times one of 1, i, −1 and −i, and up to a global phase there are 192 (`The_Closure_Holds_Every_Named_Move`). Applied site by site they make the moves of N sites, fourteen uniform ones named in the code (`TableMoves`, [below](#from-code)). Asking them of a setting is the sextant's: `sextant N` shows it on three settings, `sextant decide` on a setting of one's own, where the closure's maps, the same map on every site, are its third reader ([its page](SEXTANT.md#who-decides-in-this-order)).
- **The two buckets.** MirrorWorld sorts what an object outputs into two buckets ([its README](../README.md)): what it produces itself, its own, and what comes from its parent, inherited. The cube's parent is the world, and what it inherits is the frame's three axes, since k_P asks which letters anticommute with the frame's P.

## Other lengths

What changes with N is the title, the counts of strings, points and strings at the centre (the line on the centre reads `0 strings` where 4 does not divide N), R's two counts and the chain the steps are read on; the letters, the heights, the half-turns, the arrows and the 192 are the same at every N, and the steps themselves at every N from 2. At N = 1 no two-site term fits on the chain: the three bond families say so, and the field family lists the field's steps alone:

```
    Heisenberg XX + YY + ZZ (N = 1): none, no term fits on one site
    XY XX + YY (N = 1): none, no term fits on one site
    Ising ZZ (N = 1): none, no term fits on one site
    Heisenberg + an X field (N = 1): (-1, 0, 1) (1, 0, -1), from the field alone: no bond fits on one site
```

At N = 8 the counts grow and the centre holds strings, as at N = 4, while the steps are read on four sites, their lines saying N = 4; the counts and the centre:

```
  65536 strings on 165 lattice points, the even points of the tetrahedron, C(N+3, 3) = 165
  the centre (N/2, N/2, N/2): 2520 strings (only when 4 | N)
```

## Reading a string by hand

Take two sites under light along Z at rate γ on each, and the string XZ. Its point is X's plus Z's, (1, 0, 1) + (0, 1, 1) = (1, 1, 2), and w = 2. Its height is 2γ·k_Z = 2γ: on site 0 the X anticommutes with Z and pays 2γ, on site 1 the Z pays nothing. The bond XX anticommutes with XZ, since their letters anticommute on exactly one site (X with Z, on site 1). XX·XZ = (X·X)⊗(X·Z) = −i·IY, so [XX, XZ] = −2i·IY, and the step runs from (1, 1, 2) to IY's point (1, 1, 0): (0, 0, −2), −2 along k_Y, an axis other than X, with w down to 1 and the height unchanged. From code:

```csharp
var s = PauliString.Parse("XZ");
LetterCube.Coordinates(s);                                    // (1, 1, 2)
LetterCube.Height(s, new[] { (1L, 0L, 0L), (1L, 0L, 0L) });   // 2: light along Z at rate 1 on both sites
LetterCube.Step(PauliString.Parse("XX"), s);                  // Target IY, Step (0, 0, -2)
LetterCube.CommutatorCoefficient(PauliString.Parse("XX"), s); // Target IY, PhasePower 3: [XX, XZ] = 2·i³·IY
```

## From code

The members of `compute/MirrorWorld/LetterCube.cs`, by what the cube owns:

- **Coordinates.** `Coordinates` of a `PauliString` or of its letters, `Weight`, `Strings(n)` (all 4^n strings, 1 to 12 sites), `Points(n)` (each point reached, with its number of strings), `TetrahedronPoints(n)`, `TetrahedronCount(n)`, `CentreCount(n)`, and `Parities`, the parity cube of `Hardness.Cube`: k_Z and k_X mod 2 and (k_Z + k_X − k_Y)/2 mod 2, held against it in the tests.
- **Heights.** `Height` of a string under a rate triple (γ_Z, γ_X, γ_Y) for each site, up to 32 sites, or of a point under one triple for every site; `HalfTurn(letter, axis)`; `PairingHalfTurns(γ_Z, γ_X, γ_Y)`.
- **Steps.** `Step(term, string)`, null where the two commute; `CommutatorCoefficient`, [T, σ] = 2·i^k·τ, enough to rebuild every entry of the commutator with H in the string basis; `Moves(terms, n)`, the set of steps, §8's, despite its name; `Edges(terms, n)`, the pairs of distinct points the terms join; `ChainTerms(templates, n)`, the templates placed on an open chain.
- **Arrows.** `LetterMatrix`, `Lowering` (σ⁻ = |0⟩⟨1|) and `Raising`; `TransferTimesFour`, 4T of one jump or of several on one site; `HeightsTimesFour`; `Arrows`.
- **Moves.** `SiteMove`, each letter's image and unit; `FromSandwich`, which reads a sandwich ρ ↦ A·ρ·B or A·ρᵀ·B as a `SiteMove` where it is one; `Generators`; `Closure`, the 192; `Move`, a map of one site on each site, `Move.Uniform` for the same map on all; `TableMoves(n)`, fourteen named uniform moves: the multiplications from the right by X^N (R), Y^N and Z^N, the conjugations by X^N, Y^N and Z^N, which turn signs and move no letter, the quarter-turns about Z, X and Y, the transpose, the letter swaps X ↔ Z, X ↔ Y and Y ↔ Z, and S_XY: ρ ↦ X^N·ρ·Y^N; `RightByXN`; `RAsPoint`.
- **A state's words**, the code's word for the strings a state is written in, which `Own`, the run and the help list leave out. A state is held as its amounts a[σ] = Tr(ρσ), in Gaussian integers at any common scale. `HeightWeights` gives the sum of |a|² over the words at each k_Z, which is 2^N times the sum of |ρ_ij|² over the entries whose indices differ in that many bits; `RightShift`, ρ ↦ ρ·P^N word by word with its unit, R for P = X; `Transpose` and `TransposeSign`: the transpose moves no word and turns the sign of those with an odd number of Y letters.

The letters come in the order I, X, Y, Z, the coordinates as (k_Z, k_X, k_Y), the rates as (γ_Z, γ_X, γ_Y); site 0 is the lowest bit of the two bit masks a `PauliString` keeps, its X bits and its Z bits, and the string's first letter. The arithmetic is exact, in 64-bit integers and Gaussian integers, the centre's count in big integers, and checks no ceiling: an overflow can wrap without notice. The sextant bounds a setting before it builds its generator from these ([its page](SEXTANT.md#inputs-from-measurements)).

## Who uses it

In MirrorWorld the cube is the parent of the sextant and of the theodolite. The sextant builds its generator in the string basis, for H and the jumps on one site, from `CommutatorCoefficient` and `TransferTimesFour`, and asks the closure's maps, the same on every site. The theodolite reads its mirrors site by site in the cube's letters, with maps of its own: a diagonal or anti-diagonal factor on each site, turns about Z by any angle and thermal weights, which the 192 hold only in part ([its page](THEODOLITE.md)). The carrier, asked through `carrier` with a setting line ([the end count's page](ENDCOUNT.md#other-doors)), prints the point of each string of the far element it holds.

## What it cannot do

- **Decide a spectrum.** Whether the spectrum pairs is asked of the sextant, the end count or the sieve; the half-turn line speaks of the dissipator alone.
- **Follow time.** Spectra, and the motion in time, a centroid's path or a state's weights on the planes k_Z fading, stay outside the object; the artifact above, which shares the cube's name, walks a start string in time, outside MirrorWorld.
- **Read jumps on several sites.** Its heights and arrows are those of jumps on one site, written with whole-number Gaussian entries and rates. A Pauli string as a jump on several sites, such as ZZ on two sites, goes to `sextant decide`, whose line takes such jumps in its fifth field ([its page](SEXTANT.md#what-goes-in)).
- **Move sites.** Its moves send letters to letters on each site; a permutation of the sites is none of them. Where the cube is silent, site by site, is the last part of [One Square §9](../../../docs/THE_ONE_SQUARE.md#where-the-cube-is-silent).
- **Walk far.** What runs over all 4^N strings (`Strings`, `Points`, `Moves`, `Edges`) stops at 12 sites, the readings of one string at 32, and the run at 8.

## Where it comes from

The cube was adopted on 2026-10-14 from §7 and §8 of [The One Square](../../../docs/THE_ONE_SQUARE.md), the one-site closure from its §7 and the moves asked of a setting from its §9; [On the One Square](../../../reflections/ON_THE_ONE_SQUARE.md) tells it in plain words. Its Python twin, [`simulations/framework/letter_cube.py`](../../../simulations/framework/letter_cube.py), holds the coordinates, the heights, the steps and a state's words, and two things the port leaves out, the coordinates as a table over the basis and a state's centroid; [`simulations/framework/cube_tables.py`](../../../simulations/framework/cube_tables.py) holds the transfer matrices and the 192 moves in exact arithmetic. The Python checks of §7 and §8 are [`simulations/mirror/diagonal_square_gate.py`](../../../simulations/mirror/diagonal_square_gate.py) (S8, S9), those of §9's moves [`simulations/mirror/cube_moves_gate.py`](../../../simulations/mirror/cube_moves_gate.py). [The Cube, Site by Site](../../../experiments/mirror/THE_CUBE_SITE_BY_SITE.md) takes the cube site by site, the theodolite's road; the glossary's entry is [letter cube](../../../docs/GLOSSARY.md).

Terms, as this page uses them: "cube" is this integer cube, not `Hardness.Cube`'s parity cube, MirrorGroup's characters or `EndCount.CubeRotations`; "height" is the rate a string is charged on the diagonal, all that Pauli light does, not a level of H, while `HeightWeights` and the carrier's printed heights mean the plane k_Z and One Square calls the three coordinates themselves heights; "edge" is an edge of the tetrahedron, while `Edges` returns pairs of points a term joins and the sieve's page calls a pair x ≠ y with H_xy ≠ 0 an edge; a "half-turn" sends I to P and exchanges the other two letters, where `EndCount.HalfTurnAxis` and the sextant's page mean a rotation of the frame by π, and the quarter-turns are rotations of the frame by π/2, the one about Z the conjugation by S = diag(1, i); the "centre" is the point (N/2, N/2, N/2), not the centre a spectrum or a sector pairs about on the sextant's page; a "move" is one of the closure's maps of one site, or such maps applied site by site, while `Moves(terms, n)` returns §8's steps, the run calls arrows moves between letters, and the code's comments call steps and arrows moves.
