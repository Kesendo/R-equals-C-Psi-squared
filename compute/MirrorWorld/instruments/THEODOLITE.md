# The Theodolite

**The question it answers.** You give it a setting, written as for [the sextant](SEXTANT.md): a Hamiltonian in Pauli strings, jumps on single sites and jump strings on several, integer coefficients and rates. It looks for maps of one form, a sandwich ρ ↦ A·ρ·B or ρ ↦ A·ρᵀ·B, with A and B products over the sites and every one-site factor diagonal, diag(1, x), or anti-diagonal, [[0, x], [1, 0]]; the entries x are the factors' turns, nonzero complex numbers x = e^(iθ): a turn about Z where θ is real, a thermal weight where it is imaginary, and in general both. It asks such a sandwich site-local, after a relabelling of the sites, in a frame turned on each site, and conditioned on the bits of unwatched sites where H uses exactly one letter other than I: the four ways below. It asks three relations of the map E and the setting's Lindblad generator L: E·L·E⁻¹ = −L − c (a Π-reflection) and E·L·E⁻¹ = −L† − c (a reflection), either of which pairs the spectrum about −c/2, and E·L = L·E (a copy, an invertible map commuting with L; the plain all-diagonal copies, which hold the identity, are left out in three of the four ways, as below). A map that meets one of the three is an element. The answer is not a map but the equations the turns must meet, each a product of turns equal to a constant read off the rates and the couplings, reduced and never solved for a number. A reading of either reflection shows that the spectrum pairs. Where nothing reads, it says so, and the silence leaves the pairing open: whether the spectrum pairs is then the sextant's question, on up to six sites, and the sextant asks the theodolite as one of its readers.

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the theodolite, and what they returned.
compute/MirrorWorld/objects/INSTRUMENTS.md: the Theodolite section (the object's full account). compute/MirrorWorld/README.md:
the Theodolite line and the Run block, which
lists theodolite 3 and theodolite read 3 XX:1,YY:1,ZZ:1 1,1,1 Z. compute/MirrorWorld/Theodolite.cs: the head comment
(what it reads, Relabelled, Sectors, what is deliberately outside, the words fenced at the door), the comments on
Read, ReadRotated, ReadSectors, ReadBetween, ReadRelabelled, EveryN and the closed traverse, and the comment on
Setting (every equation homogeneous in one site's table or one support's terms; the integer ceiling and its
derivation). compute/MirrorWorld/Binomials.cs, its head: a system has a solution in nonzero complex numbers exactly
when every row the elimination empties reads Num = Den, the answer is the reduced system, x^2 = 3 and not a root, and
a free unknown is one without a pivot; Solve keeps the pivot rows alone. compute/MirrorWorld/Program.cs: the setting
line shared with sextant decide, endcount read and carrier; theodolite read asks the four ways for the three relations
and prints the first reading of each (Between searches the kinds site by site, the plain branch before the
transposed); the demo theodolite N. compute/MirrorWorld/RunModes.cs, the help lines.
compute/MirrorWorld.Tests/TheodoliteTests.cs: readings checked on the full generator at a rational point, a sweep of
random settings at three sites, the five settings read as at one close to the ceiling, the class lines against the
unknowns of their systems, a turned frame's sandwich carried back onto the setting itself; RunModesTests runs
theodolite read through the program's entry point (a jump string leaving every way silent, a reading site-local, the
body near the ceiling as at one, the refusal past it). A check of the families beside the code, in a scratchpad: the
site-local readings of this page's Heisenberg chain under Z light (at x = 2, y = 3i) and of its chain cooled and
heated at the ratio 4 hold on the full generator and fail at turns the rows exclude; the cooled chain's reading holds
with the relabelling and fails without it; with a splitting alone the sodium nucleus's line prints a plain
Pi-reflection first, and with the splitting and the offset the transposed block below, which holds S; a turned frame's
sandwich E holds on the turned generator, and on the setting itself Ad_U^-1 E Ad_U does while E Ad_U does not, nor in
a Y frame Ad_U E Ad_U^-1. Setting refuses more than twelve sites, so Read decides a ring only up to twelve.
docs/proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md: Pi_Z(rho) = rho^T times X on every site, the first block's point x = y =
1. experiments/mirror/THE_CUBE_SITE_BY_SITE.md, The instrument: the instrument in words, the Python twin
simulations/framework/diagnostics/cube_letters.py, which takes roots, and cube_reflector.py, which decides a silence
at one length by its pre-check, cube search and general solve, the last able to run out of time; What this is about:
with cooling and heating on every site, XXZ bonds commuting with Z^N and no light, where the ratio of cooling to
heating changes along a hopping bond no tensor product of site maps is a Pi-reflection (derived without light), which
decides this page's ratio example; What it found: F137's S_XY carries L onto the reflection for XXZ bonds without DM
terms and without fields, with no light or light along X or Y on each site, at any rates.
experiments/nmr/ONE_NUCLEUS_TWO_BASES.md, the count read by the Theodolite (75 of 124 settings, S on the transposed
branch). experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md, The answer: the cooled chain carried by its reversal, this
page's second example; Which setting this is: loss alone on a bond that does not keep the excitation number is F137's
formal setting at zero splitting. experiments/mirror/SCAR_COHERENCES_AND_THEIR_PARTNERS.md: a run of theodolite read on a
ring of six sites. experiments/mirror/THE_SIEVE_AND_THE_STITCH.md, compute/MirrorWorld/Sieve.cs and a run of sieve cells: the
sieve asks the every-N reading for the two reflections after the stitch's quick no and prints the letter E.
instruments/SEXTANT.md: its line grammar and its section on measured inputs, to which this page points, and its row 7,
the four ways asked one after the other. docs/THE_ONE_SQUARE.md, Where the cube is silent, and
docs/proofs/PROOF_ONE_DEPHASED_SEAT.md, the carriers' locality: the lemma that decides a silence from outside where
the far end holds one element, naming the theodolite's sandwiches, relabellings and sectors, the proof's clause
sending the identity to a product under a frame change, a transposition or a relabelling by conjugation, and to a
product times a permutation only under a one-sided site permutation; Theodolite.cs and THE_CUBE_SITE_BY_SITE do not
cite it back, and this page names it under What it cannot do. docs/GLOSSARY.md: nothing on the theodolite (the letter
cube has an entry). The OpenArcs registry: nothing by name; adjacent f138_converse_failures, whose monomial search
keeps the site permutation site-local, and mirrorworld_what_is_missing, nothing on pages. The typed layer: no claim
and no witness by name, SodiumExperimentInStringsWitness in Diagnostics naming it; by mechanism
MirrorLocalityBoundClaim (inspect root locality), the Pi-reflection's least rank across a temperature gradient, and
ConditionedFieldPairingClaim, a pairing conditioned on a watched bit, outside the sectors way. fw.Confirmations:
nothing. docs/ANALYTICAL_FORMULAS.md: F137's record names ReadSectors, F137 itself holds S_XY (light along aX + bY
only where ab = 0), F167 names the theodolite's echo reading. docs/proofs: PROOF_PALINDROME_COMPLEMENT_CONNECTION
names its closed-traverse moduli, and its Theorem 4 is the sectors way's; PROOF_RING_FROZEN_BAND names its per-site
turns about Z; the records of PROOF_SIGNED_MASK_BALANCE and the pages beside it and PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE name it;
PROOF_CEILING_GOLDEN_ROUTER, the soft set on rings in section 8: for t1 XZX + t2 XZY + t3 YZX under Z dephasing at
positive rates, the golden window (1, 1, 1) pairs on the ring exactly at 4 | N. Adjacent and not taken up here:
EndCount.SectorConnection reads the same Theorem 4 as ReadSectors and neither cites the other; the copy U = Sigma
rho^T Sigma and the row K with the transpose of docs/SYMMETRY_FAMILY_INVENTORY.md. docs/CAUGHT_ERRORS.md, among the
entries naming it: 2026-11-07 (the odd ring), 2026-11-18 (jump strings, and S a mirror only without the ZZ jump),
2026-11-19 (The Cube, Site by Site, S_XY without its conditions on the light), 2026-11-29 (the sextant page's row 7,
right only in the source's words, a control's letter other than I), 2026-11-30 (the theodolite's integer ceiling);
and, naming the sodium page instead, 2026-11-30, the sodium nucleus stated without its model.
The outputs below are real runs, made on 2026-11-30.
-->

## What goes in

One line, `N BONDS RATES [JUMP [STRINGS]]`, after `dotnet run --project compute/MirrorWorld -- theodolite read`, run from the repository root. The grammar is [the sextant's line](SEXTANT.md#what-goes-in), which `help` prints too:

- `N`, the number of sites, 1 to 12.
- `BONDS`, terms `TEMPLATE:COEFFICIENT` joined by commas. Each template sits on every window of the open chain: one letter is a field on every site, and a template of N letters is that one string: at N = 3, `ZII:1` is a field on site 0 alone and `ZI:1` a field on sites 0 and 1, and a ring's wrap bond goes in as a template of N letters, such as `XIIX:1` at N = 4.
- `RATES`, one entry per site, site 0 first: one integer per jump kind, joined by `/` in the order of `JUMP`, and 0 where a site has no jump of that kind; a negative rate is read as a formal setting.
- `JUMP`, one of `loss`, `gain`, `X`, `Y`, `Z`, or several joined by `+`, each kind once, each acting on every site where its rate is not 0. Left out, it is `Z`, where the sextant's line takes `loss`.
- `STRINGS`, jump strings `TEMPLATE:RATE` joined by commas: Pauli strings other than the identity, placed like the bonds, each window a jump of its own acting on at most 8 sites (those where its letter is not I); a template of one letter is a one-site jump on every site. `JUMP` comes before it, so a line with jump strings alone writes its rates as 0.

The generator is L(ρ) = −i[H, ρ] + Σ r·(KρK† − ½{K†K, ρ}) over the jumps K at their rates r (ħ = 1), with H the sum of the `BONDS` terms as products of Pauli matrices, Z|0⟩ = |0⟩, `loss` = |0⟩⟨1| and `gain` = |1⟩⟨0|; a jump string K enters as r·(KρK − ρ). The input sum may reach 2⁵² here, against the sextant's 2⁴⁶ (Inputs from measurements, below). Several settings at once: `@FILE`, one line each, `#` for a comment line; in PowerShell, quote it: `'@settings.txt'`. A line the theodolite refuses goes to the error stream with the exit code 2, and the lines after it are still read.

## What comes out

The setting, then the Π-reflection, the reflection and the copy in turn. For each relation, every one of four ways of asking (below) that reads prints a block, and where a way stays silent, one line names the silent ways, or says `silent in every way`. A block has:

- a head naming the relation and the way;
- a line naming the form, the plain branch `rho -> A·rho·B` or the transposed one `rho -> A·rho^T·B`, with A = ⊗A_l and B = ⊗B_l, and the relabelling or the frame where the way uses one;
- a line per site naming the kinds of its two factors, A_l on the left with the turn x_l and B_l on the right with the turn y_l (the sectors way writes its form as a sum over the controls' bits, gives each control a line of its own and a turn for each value of those bits, below);
- the reduced equations, one per line, each a product of turns equal to a ratio of Gaussian integers, such as `x1·y0 = (-1+2i)/(1+2i)`.

A block is printed only where its equations have a solution in nonzero complex numbers. Each row fixes one turn, the first it holds in the order x0, y0, x1, y1, … (in the sectors way with one control x_l.0, y_l.0, x_l.1, y_l.1, … site by site), whatever order the row prints them in, and fixes it up to a root that the theodolite does not take: x² = 3 stays an equation. The turns no row fixes are free, any nonzero complex numbers, as many as the turns less the rows; solved from the last row up, every choice of the free turns gives the others. On the site-local way every choice of turns that meets the rows gives a map of the kinds printed that meets the relation asked; the other ways read the same sandwich with a relabelling, a frame or the bits of the controls around it, as below.

Only the first reading of each way is printed: relabelling by relabelling and frame by frame, and within each the plain branch before the transposed and the kinds tried site by site. It prints no c; for the two reflections −c/2 is the mean eigenvalue Tr L / 4^N, as on [the sextant's page](SEXTANT.md).

## One call

```
dotnet run --project compute/MirrorWorld -- theodolite read 3 XX:1,YY:1,ZZ:1 1,1,1 Z
```

Its first lines:

```
3 XX:1,YY:1,ZZ:1 1,1,1 Z
  the Pi-reflection -L - c, site-local:
    rho -> A·rho^T·B with A = ⊗A_l, B = ⊗B_l
    site 0: A_0 diag(1, x0), B_0 [[0, y0], [1, 0]]
    site 1: A_1 diag(1, x1), B_1 [[0, y1], [1, 0]]
    site 2: A_2 diag(1, x2), B_2 [[0, y2], [1, 0]]
      x0·x1^-1 = 1
      y0·y1^-1 = 1
      x1·x2^-1 = 1
      y1·y2^-1 = 1
```

The Heisenberg chain of three sites under Z light, dephasing along Z as on the sextant's page, at rate 1. Its Π-reflection is read site-local and transposed: on every site A is diagonal and B anti-diagonal, and the four rows say that the turns x are one number on every site and the turns y another, so of the six turns two are free. At x = y = 1, A is the identity and B is X on every site, E(ρ) = ρᵀ·X⊗X⊗X, F1's Π ([Π = R·D](../../../docs/proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md)). Other x and y follow it with ρ ↦ diag(1, x)^⊗3·ρ·diag(1, y)^⊗3, a copy of this chain, since H keeps the number of excitations and Z light multiplies each |a⟩⟨b| by a number. The sextant prints c = 6 for this setting, so its spectrum pairs about −3. The output goes on in the same form, nine blocks and three lines of silence in all. The relabelled and the turned-frame ways read each relation as well, the first word of axes that reads being ZZX, the frame that turns site 2 alone, so a frame can read where the light already lies along Z; no site is unwatched, so the sectors way, which needs one, is silent for all three.

A setting where only one way reads, the whole output:

```
3 XX:1,XY:2,ZZ:1 1,2,1 loss
  the Pi-reflection -L - c: silent in every way
  the reflection -L^dagger - c, relabelled:
    rho -> A·rho·B with A = ⊗A_l, B = ⊗B_l, after the sites are relabelled l -> [2, 1, 0]
    site 0: A_0 [[0, x0], [1, 0]], B_0 [[0, y0], [1, 0]]
    site 1: A_1 [[0, x1], [1, 0]], B_1 [[0, y1], [1, 0]]
    site 2: A_2 [[0, x2], [1, 0]], B_2 [[0, y2], [1, 0]]
      x0·y0^-1 = -1
      x1·y0 = (-1+2i)/(1+2i)
      x1·y1^-1 = -1
      x2·y1 = (-1+2i)/(1+2i)
      x2·y2^-1 = -1
      y2^2 = (1-2i)/(1+2i)
  the reflection -L^dagger - c: silent site-local, turned frame, sectors
  the copy L: silent in every way
```

Three sites under loss at the rates 1, 2 and 1, every bond XX + 2XY + ZZ, a setting of [which bonds pair under cooling](../../../experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md#the-answer), where the chain's reversal carries the element. The bond does not keep the number of excitations, so no rotating frame removes the qubits' frequency, and loss alone on it is F137's formal setting at zero splitting, the generator read as written: the physical bath at zero splitting has equal cooling and heating rates, and there every H commuting with Z⊗N pairs (that page, after F137). Nothing site-local reads. The reflection reads after the sites are relabelled end to end, l → [2, 1, 0]: the element is the sandwich applied after that relabelling. Six turns and six rows leave no turn free, and the last row is kept as an equation. `sextant decide` reads this setting through this block ([its page](SEXTANT.md#one-call), the first of the other answers).

## Four ways of asking

Each way is asked for each relation and prints the first reading it finds, whether or not another way has found the same element. After [the theodolite's source](../Theodolite.cs), its head comment and the comments on the four readers:

- **site-local** (`Read`): the sandwich itself.
- **relabelled** (`ReadRelabelled`): the sandwich after a permutation π of the sites, E·P_π, for every π other than the identity that carries the supports of H's terms on two or more sites, and those of the jump strings, onto themselves (on a chain the reversal, on a ring its rotations and reflections); the first that reads is printed, its list `l -> [...]` giving π(l) for l = 0, 1, …, P_π moving site l to site π(l).
- **turned frame** (`ReadRotated`): per site one axis, X, Y or Z, is carried onto Z by a one-site Clifford U_l (the Hadamard (X + Z)/√2 for X, the quarter turn (1 − iX)/√2 about X for Y), and the sandwich E is read on the setting carried into that frame, whose generator is Ad_U·L·Ad_U⁻¹ with Ad_U(ρ) = U·ρ·U† and U = ⊗U_l; on the setting itself the element is Ad_U⁻¹·E·Ad_U. Light along X read on its own axis becomes light along Z, and a field in the YZ plane a field in the XY plane. The word of axes names site 0 first; a site's axis is tried only where that site's own fields and jumps, carried into the frame, admit a factor of the two kinds; the word with Z on every site is the site-local way and is not asked, and the first word that reads is printed.
- **sectors** (`ReadSectors`): an unwatched site where H uses exactly one letter other than I is a control. Turned onto Z, its bit is a number H never changes, and a bond to it is a field on its neighbour whose sign the bit sets. The sandwich may then depend on the controls' bits, each site's kind the same in every sector, the controls kept or flipped. It is asked in the plain frame of the other sites first and then in every turned one. With no control, or with every site a control, it is silent. A site is watched when a jump at a nonzero rate acts on it, a jump string on every site of its support.

A Heisenberg pair with the field −2Y + Z on both sites, under X dephasing (`theodolite read 2 XX:1,YY:1,ZZ:1,Y:-2,Z:1 1,1 X`): nothing site-local reads, and in the frame where X is carried onto Z on both sites the Π-reflection reads, no turn free. Its lines:

```
  the Pi-reflection -L - c, turned frame:
    rho -> A·rho^T·B with A = ⊗A_l, B = ⊗B_l, in the frame where site l's axis XX (letter l of the word) is Z
    site 0: A_0 diag(1, x0), B_0 [[0, y0], [1, 0]]
    site 1: A_1 diag(1, x1), B_1 [[0, y1], [1, 0]]
      x0 = (-2+1i)/(2+1i)
      y0 = 1
      x1 = (-2+1i)/(2+1i)
      y1 = 1
  the Pi-reflection -L - c: silent site-local, relabelled, sectors
```

The bond −3XY with the field −2X on both sites, Z light at rate 3 on site 1 and none on site 0 (`theodolite read 2 XY:-3,X:-2 0,3 Z`): site 0 is unwatched and H uses only X there, so it is a control, its X turned onto Z (the frame's word XZ). `x1.sigma` and `y1.tau` each name one turn for each value of the control's bit, `x1.0` and `x1.1` in the rows, so the block has four turns and four rows, none free: the turn on site 1 follows the sector. On the plain branch the map, in the frame of the block's word, carries |σ⟩⟨τ| ⊗ ρ′, with σ the control's bit on the ket, τ its bit on the bra and ρ′ an operator on the other sites, to |σ′⟩⟨τ′| ⊗ A_σ·ρ′·B_τ, where σ′ and τ′ are σ and τ kept or flipped as the control's line says; on the transposed branch A takes the bra's bit and B the ket's. Bit 0 is where the control's letter, turned onto Z, is +1, and with k controls each name carries k bits, control 0 first. The Π-reflection's lines:

```
  the Pi-reflection -L - c, sectors:
    rho -> A·rho·B with A = sum over the bits sigma of the controls [0] of their kept or flipped bits ⊗ A_sigma, B likewise, in the frame where site l's axis XZ (letter l of the word) is Z
    site 0: a control, its bit flipped by A, flipped by B
    site 1: A_1 diag(1, x1.sigma), B_1 [[0, y1.tau], [1, 0]]
      x1.0 = (-2+3i)/(2+3i)
      y1.0 = -1
      x1.1 = (3-2i)/(3+2i)
      y1.1 = -1
  the Pi-reflection -L - c: silent site-local, relabelled, turned frame
```

Jump strings go in as on the sextant's line. Each set of sites a jump string acts on adds its own equations, the left and the right turns in one equation, since ρ ↦ J·ρ·J acts from both sides on every site of its support, where a term of H acts from one. The sodium nucleus, in the model of [the sextant's page](SEXTANT.md#what-goes-in), a single isolated spin 3/2 at infinite temperature in the Redfield picture, secular in the Larmor frequency with the static splitting kept whole, relaxes by five jumps on two sites, its four levels written as two qubits ([One Nucleus, Two Bases](../../../experiments/nmr/ONE_NUCLEUS_TWO_BASES.md#the-two-bases)), and that page records which of 124 settings, 31 sets of its jumps under four Hamiltonians, the theodolite reads ([the count read by the Theodolite](../../../experiments/nmr/ONE_NUCLEUS_TWO_BASES.md#the-ties-as-counts)). With the splitting term 2·ZZ (q = 2, the coefficient One Nucleus, Two Bases relates to a measured splitting), the offset 6·(ZI + ½IZ) and the jump ZZ off, the Π-reflection's first lines from `theodolite read 2 ZZ:2,ZI:6,IZ:3 1/1,0/0 X+Y ZX:3,ZY:3` (the splitting and the offset in `BONDS`, the jumps XI and YI at rate 1 through `RATES` and `JUMP`, the jump strings ZX and ZY at rate 3):

```
  the Pi-reflection -L - c, site-local:
    rho -> A·rho^T·B with A = ⊗A_l, B = ⊗B_l
    site 0: A_0 diag(1, x0), B_0 diag(1, y0)
    site 1: A_1 diag(1, x1), B_1 diag(1, y1)
      x0·y0 = -1
      x1·y1 = -1
```

At x0 = x1 = −1 and y0 = y1 = 1 this is the sodium page's map S(ρ) = ZZ·ρᵀ ([one map for both mirrors](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#why-spin-32-five-dirac-matrices)). With the jump ZZ on as well (the jump strings `ZZ:9,ZX:3,ZY:3`), all three relations are silent in every way.

## Every N

`dotnet run --project compute/MirrorWorld -- theodolite N`, N from 2 to 6 and 3 when left out, makes five readings of four settings and reads the XY chain's two copies at that N, and then reads the Π-reflection at every N at once, on seven chains with both branches asked and on five rings with the plain branch alone, each built from one repeated cell. On a chain of one cell the same equations are read with a step per site, the turns x_l = X0·r^l and y_l = Y0·s^l; a chain one site longer than the cell's span holds its terms at two neighbouring positions, which fixes the step (for a period p, a chain of p + span − 1 sites holds every window at every residue mod p), so a reading holds on every open chain built from the cell. It comes in four shapes, each class line naming the turns its sites share: uniform (one map on every site, turns X0 and Y0), turned (the map turned about Z from site to site by z, |z| = 1, which fixes the steps r and s), periodic (kinds and turns repeating with a period p from 2 to 4, fewer for a cell wider than nine sites, the turns Pc and Qc on the sites l with l mod p = c), stepped (the turns step, but no turn of the map carries one site onto the next). A setting holds twelve sites, so the uniform, turned and stepped readings, on a chain of span + 1 sites, can refuse a cell of twelve sites or more. The bonds 2·(XX + YY + ZZ) + XY − YX, Heisenberg with a Dzyaloshinskii-Moriya term along Z at D/J = 1/2, under Z light at rate 1:

```
  Heisenberg + DM, D/J = 1/2:
    turned: rho -> A·rho^T·B, the map turned about Z from site to site by z with z^2 = (-1+2i)/(1+2i)
      class 0: A diag(1, X0·r^l), B [[0, Y0·s^l], [1, 0]]
      r = (-1+2i)/(1+2i)
      s = 1
      z^2 = (-1+2i)/(1+2i)
```

z² = (3 + 4i)/5, so the map turns by arctan(D/J) from site to site; r = z² and s = 1, the left factors turning and the right ones not, while X0 and Y0 stay free. Round a ring the turns must come back to themselves after one round, and the reading for every N is a set of moduli from the routes it reads, a route being kinds repeating with a period and the turns stepping from one period to the next, and a modulus that is a multiple of another dropped; the ring of N sites closes at least when one of them divides N, from the smallest ring the cell allows. Only that direction is argued, and only periods up to 4 are tried (fewer for a cell wider than five sites), so a missing N is not decided; `Read` on that ring decides whether a sandwich of this form holds there, up to the twelve sites a setting holds, the ring entering the line with its wrap terms as templates of N letters. The golden window, the three-site terms XZX + XZY + YZX under Z light at rate 1, whose ring pairs exactly where 4 divides N ([the soft set on rings](../../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md#the-soft-set-on-rings) in the golden router's proof), so that the modulus read here is the whole answer:

```
  the golden window (F116's router on the ring):
    closed: a ring of N >= 3 sites closes at least when 4 | N
      4 | N: rho -> A·rho·B, period 2, the turns stepping by r and s from one period to the next, r^(N/2) = s^(N/2) = 1
        class 0: A diag(1, P0·r^b), B [[0, Q0·s^b], [1, 0]]
        class 1: A diag(1, P1·r^b), B [[0, Q1·s^b], [1, 0]]
        P0^2·r = -1
        Q0^2·s = (1-2i)/(1+2i)
        P1^2·r = -1
        Q1^2·s = (1-2i)/(1+2i)
        r = -1
        s = 1
```

Here b counts the periods round the ring. On the ring of Heisenberg + DM the demo prints `no route closes a ring`: no route closes on the plain branch it asks, and the transposed route turned by z above closes none either, its step r = (3 + 4i)/5 being no root of unity (the tests read both branches). A cell of one's own is read for every N from code (`Theodolite.EveryN`). `sieve cells` asks the same reading for the two reflections, where the stitch's quick no has not decided first, and prints the letter E where it reads, not the reading ([the sieve](SIEVE.md#what-comes-out)).

## What it cannot do

- **Decide a silence.** Where nothing reads, no map of the forms the four ways ask meets the relation (for the copy, none outside the copies left out, below), and whether a map of another form does, or none, the theodolite does not decide. At one length the Python instrument that [The Cube, Site by Site](../../../experiments/mirror/THE_CUBE_SITE_BY_SITE.md#the-instrument) also calls the Theodolite decides more within its reach, by a pre-check, a search over the cube's moves and a general solve that can run out of time. Some cases are decided from outside. Under Pauli jumps at positive rates, where the setting pairs through one far element (by F158, the near end ker L and the far end ker(L + c) one-dimensional each, the far end spanned by that element, and the far ends of L and L† agree), every Π-reflection and every reflection carries the identity onto that element's line. The theodolite's sandwiches carry it onto a product of one-site operators, in any frame and after any relabelling of the sites, which acts by conjugation and keeps the identity, and no control exists there, its letter being a second element of ker L; so where the far element is no such product, none of them is a mirror ([where the cube is silent](../../../docs/THE_ONE_SQUARE.md#where-the-cube-is-silent), [the carriers' locality](../../../docs/proofs/PROOF_ONE_DEPHASED_SEAT.md#blind-dephased-seats-and-palindromes-beyond-colourings-and-site-symmetries)). Another stands in [two pairs beside one dephased seat](../../../docs/proofs/PROOF_ONE_DEPHASED_SEAT_TWO_PAIRS.md#4-the-ends-the-cube-the-seat-and-where-it-breaks), at rows where each end holds five operators.
- **Numbers.** It takes no root and picks no solution.
- **Other maps.** Site maps that are no such sandwich, bits a sandwich depends on other than a control's, kinds that change with a control's bit, frames other than one Clifford axis per site, a relabelling together with a turned frame or with the bits of a control.
- **Other jumps on several sites.** A jump on several sites goes in only as a Pauli string, in code too.
- **Every reading.** Only the first of each way is printed, as above. Site-local and in a turned frame the plain all-diagonal copies, a group holding the identity, are left out, so a silence of the copy there means no copy outside that group, not no symmetry; in a turned frame the group can show with anti-diagonal factors. The sectors way leaves out that group and its per-sector scalars as well, turns about a control's letter where that letter is X or Y. After a relabelling the group is not left out.
- **c.** It prints none.
- **From the line.** Readings between two settings (`ReadBetween`, E·L(from)·E⁻¹ = T(L(to)) − c, T the relation's −L, −L† or L), the every-N reading of a cell of one's own (`sieve cells` prints only whether it reads), and one-site jumps other than `loss`, `gain`, `X`, `Y` and `Z` (in code, `Theodolite.Setting` takes any 2×2 Gaussian-integer jump) are reached from code. The cells of `EveryN` take no jump strings and are read site-local only, with no relabelling, frame or sectors.
- **A cheap silence.** A silence in a turned frame costs a reading for every word of axes tried, and k sites with no field and no jump, which admit every axis, multiply the words by 3^k (for the copy every site admits every axis, so its silence costs 3^N − 1 words); the sectors way asks 3^k frames for k sites that are not controls.

## Inputs from measurements

The integers can come from measurements, converted as on [the sextant's page](SEXTANT.md#inputs-from-measurements), which also holds its notes on rounding rates. Three points, shown on the theodolite's own readings.

- **A common factor.** Every equation the theodolite reads is homogeneous in one site's table or one support's terms (the comment on `Setting`), so a common factor on every coefficient and rate changes none of them: the tests read five settings, one that reads in each way and a sodium one, in every way, scaled close to the ceiling, as at one (`Below_The_Ceiling_Every_Way_Reads_As_At_One`). A setting's input sum, in [the sextant's measure](SEXTANT.md#inputs-from-measurements), the sum of |coefficient| over the terms of H as placed on the chain and of |rate|·|K|² over the jumps K (|K|² the sum of the squared moduli of a jump's entries: 2 for a Pauli letter, 1 for `loss` or `gain`, 2ᵏ for a jump string on k sites), may not pass 2⁵² = 4503599627370496, `Theodolite.Setting.MaxInputSum`; a setting past it is refused, on the error stream, with its sum:

  ```
  2 XX:1,YY:1,ZZ:1 2251799813685248,1 Z: the sum of |coefficient| over the terms of H and of |rate|·|K|² over the jumps K passes 4503599627370496
  Actual value was 4503599627370501. (theodolite read N BONDS RATES [JUMP [STRINGS]], e.g. theodolite read 3 XX:1,YY:1,ZZ:1 1,1,1 Z)
  ```

- **Ratios.** A reading rests on equalities and ratios among the inputs, and rounding each input on its own can make one or lose one: give two inputs the same integer, or two pairs of rates the same ratio, only where the model makes them so, as [the sextant's page](SEXTANT.md#inputs-from-measurements) advises. A Heisenberg chain of three sites under cooling (`loss`) and heating (`gain`), local baths on each site (a model valid, F137 says, while the baths cannot resolve the splittings H makes), each site at the ratio 4, at three pairs of rates, the first lines of its output:

  ```
  3 XX:1,YY:1,ZZ:1 4/1,8/2,12/3 loss+gain
    the Pi-reflection -L - c, site-local:
      rho -> A·rho^T·B with A = ⊗A_l, B = ⊗B_l
      site 0: A_0 [[0, x0], [1, 0]], B_0 [[0, y0], [1, 0]]
      site 1: A_1 [[0, x1], [1, 0]], B_1 [[0, y1], [1, 0]]
      site 2: A_2 [[0, x2], [1, 0]], B_2 [[0, y2], [1, 0]]
        x0·y0^-1 = -4
        x1^-1·y0 = (-1)/(4)
        x1·y1^-1 = -4
        x2^-1·y1 = (-1)/(4)
        x2·y2^-1 = -4
  ```

  The rows x_l/y_l = −4 carry the ratio of cooling to heating. With site 2 at 13 and 3 instead, the ratio 13/3, the first lines:

  ```
  3 XX:1,YY:1,ZZ:1 4/1,8/2,13/3 loss+gain
    the Pi-reflection -L - c: silent in every way
    the reflection -L^dagger - c, site-local:
      rho -> A·rho·B with A = ⊗A_l, B = ⊗B_l
      site 0: A_0 [[0, x0], [1, 0]], B_0 [[0, y0], [1, 0]]
      site 1: A_1 [[0, x1], [1, 0]], B_1 [[0, y1], [1, 0]]
      site 2: A_2 [[0, x2], [1, 0]], B_2 [[0, y2], [1, 0]]
        x0·y0^-1 = -1
        x1^-1·y0 = -1
        x1·y1^-1 = -1
        x2^-1·y1 = -1
        x2·y2^-1 = -1
  ```

  This chain has cooling and heating on every site, XXZ bonds, which commute with Z⊗N, and no light, and here the ratio changes along a hopping bond: there no tensor product of site maps is a Π-reflection at all ([The Cube, Site by Site](../../../experiments/mirror/THE_CUBE_SITE_BY_SITE.md#what-this-is-about), on how many product terms a Π-reflection needs, derived without light). The reflection reads at both sets of rates: its rows hold no rate, and at y = −1 (the rows make every y_l = y and every x_l = −y) it is F137's S_XY, ρ ↦ X⊗N·ρ·Y⊗N up to a phase, which carries L onto −L† − c for XXZ bonds without DM terms and without fields, with no light or light along X or Y on each site, at any rates ([the same page](../../../experiments/mirror/THE_CUBE_SITE_BY_SITE.md#what-it-found)). The Π-reflection's reading is lost, and the pairing is not.
- **A zero rate.** A jump at rate zero drops out, and a site with no other jump is unwatched and can become a control. The sectors example above pairs with site 0 unwatched; at rate 1 on site 0, `sextant decide 2 XY:-3,X:-2 1,3 Z` answers Obstructed by F158's count (BrokenByCount), and the spectrum does not pair.

## Where it comes from

The object in full: [its section of the instrument objects](../objects/INSTRUMENTS.md#theodolite), and the head comment of `compute/MirrorWorld/Theodolite.cs`, which names what it reads, what it leaves outside and the words it fences; the equations' solver, `compute/MirrorWorld/Binomials.cs`. The instrument in words, its Python twin and what it found: [The Cube, Site by Site](../../../experiments/mirror/THE_CUBE_SITE_BY_SITE.md#the-instrument). Its tests: `compute/MirrorWorld.Tests/TheodoliteTests.cs`. The sextant, which asks it as one of its readers: [its page](SEXTANT.md). Every run mode with one line: `dotnet run --project compute/MirrorWorld -- help`.
