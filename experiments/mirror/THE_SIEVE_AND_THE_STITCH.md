# The Sieve and the Stitch

<!-- Keywords: sieve, stitch, every N, every length, family census, residue, far element, flat section, quadratic
phase, binomial system, local holonomy, free chain, ring law, F158 end count, complement connection Theorem 2,
F173, MirrorWorld instrument, how to run the sieve -->

**Status:** two instruments of [MirrorWorld](../../compute/MirrorWorld/README.md), `Sieve.cs` and `Stitch.cs`, built
2026-11-10 (the stitch's free chain 2026-11-11), pinned from below in `compute/MirrorWorld.Tests/SieveTests.cs` and
`StitchTests.cs`. The family runs quoted here were made on 2026-11-20 with the commands shown beside them and again on
2026-12-24, with the same counts; the times are those the runs of the second day print, the cells of a family read on
all 24 cores of the processor at once. The read ring cells a law decides are printed by the family runs, and which of
the rest have no law comes from calling `Stitch.RingLaw` on each listed cell in code, on 2026-11-20. The first census's
counts and several letter lines are also pinned in the tests.

## What this is about

Take a chain of qubits, or a ring, and let every qubit stand in light: the repository's word, here, for dephasing along Z ([what the light does](../../docs/quantum/DEPHASING_TRANSLATED.md)). The qubits are coupled by a Hamiltonian built from one small pattern, a **cell**: a few Pauli strings, such as XZ + ZY (X on one site and Z on the next, plus Z on one site and Y on the next), laid on every pair of neighbouring sites, or on every run of sites as long as the pattern. Every way the state can fade, an eigenmode of the generator built from H and the light together, has a rate and a frequency, and the whole spectrum can be mirror-symmetric about one centre, the sum of the light's rates over the sites: for each way of fading there is a partner that oscillates at the same frequency and fades as much faster than the centre as the first fades slower. That is the palindrome. [F158](../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) decides it at one length by a count at the two ends of the spectrum (the stitch's paragraph below says what is counted), with 2^N Pauli strings at each end, a number that doubles with every site. The question one wants answered is different: does this cell keep the palindrome at **every** length, on the chain and on the ring?

**The sieve** takes a whole family of cells, for instance every cell of one to three of the nine two-letter bond terms with signs ± (417 cells), and sorts each one, on the chain and on the ring, with the cheapest exact tests first. First the stitch's fast no (below). Then the readers, tests whose yes covers many lengths at once: a map of operators built one site at a time, the mirror [the Theodolite](THE_CUBE_SITE_BY_SITE.md) builds from the Pauli letters, and the stitch. Only the lengths that no yes covers and no no breaks go to F158's count, one length at a time, up to ten sites, and on the ring, laws in N, three from [F173](../../docs/proofs/PROOF_SIGNED_MASK_BALANCE.md) and three from the complement connection, are held against the answers. Each cell ends, on each geometry, with one of six verdicts, read, broken, mixed, decided by a law, residue, or undecided, defined exactly further down. A residue is a cell with lengths examined that no reader covers, pairing at every one of them (the free chain's tail aside, below): something carries the palindrome there that the instruments do not yet know. Every residue these families have shown has, once understood, become a new reader.

**The stitch** is the reader the first residue taught. F158 counts two kinds of operators: those that never change at all, and those that fade at exactly twice the centre without oscillating. The palindrome holds exactly when there are as many independent operators of the one kind as of the other, and one operator of the second kind that has an inverse, a carrier in the complement connection's sense, makes it hold. Under light along Z the second kind are the operators X^⊗N·D, where X^⊗N flips every bit and D is diagonal, that commute with H. Write H_xy for the entry of H between bitstrings x and y, x̄ for x with every bit flipped, and d_x for the entries of D. Theorem 2 of [the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) then asks H_x̄ȳ·d_y = d_x·H_xy for every pair x, y. Where such a D exists with no zero entry the palindrome holds; where every such D must vanish somewhere it is broken. A [colouring](THE_PALINDROME_AS_A_COLOURING.md) is the case where the entries of D are signs set by the parity of chosen bits, a linear rule. The stitch tries a rule one order up: D a product of one-site phases and of two-site phases on the pairs of sites a cell reaches, the same factors on every site (quadratic where the factors are ±1 and ±i). Each equation then reads "a product of the unknown factors equals a ratio of Gaussian integers" (numbers a + bi with whole a and b; the cell's coefficients are whole numbers), and such equations are solved exactly. Each equation looks only at a few sites around the bits it flips, so from a fixed length on, the stitch's window, the set of distinct equations no longer changes. The window is 3·span sites on the ring and 2·(3·span − 2), at least 4, on the chain, span being the number of sites the pattern covers. A solution at the window reads every longer chain or ring; an edge (a pair x, y with H_xy ≠ 0) whose two entries H_xy and H_x̄ȳ differ in size, or a diagonal entry unequal to its complement's, breaks them all; a system with no solution of this form leaves them silent. Below the window each length is solved on its own. The fast no needs no solving: an edge whose two entries differ in size, or a loop of bitstrings around which the ratios H_xy/H_x̄ȳ do not multiply to 1, found inside a stretch of up to twelve sites. Such a stretch recurs on every longer chain, and in the bulk on every long enough ring, so the palindrome breaks at every length from there on.

**What they found.** On the 417 bond cells the chain splits cleanly from three sites on: 149 read at every length, 268 broken at every length, nothing between. On the ring the other tests and F158's count leave a residue, XZ ± ZY and its twin YZ ± ZX, with or without ZZ: broken on every chain examined, paired on every ring examined. The stitch reads it on every ring, and F173's Corollary E2 decides all twelve cells there too (`Stitch.RingLaw` returns it for each). For XZ + ZY a carrier is the Clifford operator W = X^⊗N·S^⊗N·∏ CZ, CZ on every bond of the ring (S† in place of S for XZ − ZY): it turns each XZ term into the ZY term one bond back and each ZY term into the XZ term one bond forward, a reshuffling of the ring's terms that the chain's two ends cut. CZ on every bond carries the twin onto this family, up to the sign of H. With the stitch the ring's residue is empty. A second family, cells of one or two three-site patterns with a letter at each end, left a residue on the chain, X·(X ± Y)·X with its relatives, and the stitch's second reader, the free chain, was built from it (for cells whose flipping terms all flip translates of one set of bits, no edge vanishing; it checks Theorem 2's conditions on the sizes and the diagonal, and that every square of two flips closes). The cell pairs on every chain: the stitch reads three sites, and the free chain every length from three on, since both patterns are three sites wide with a flipping letter at each end and so every flip set carries the same strings at the chain's ends as in its middle. On the ring F173's Corollary E2 decides it from five sites on, pairing exactly where 3 does not divide the length, and the rings of three and four pair as well.

**Where the reading stops.** A yes of a reader that speaks for many lengths holds at every length it covers, on the chain usually all of them, on the ring sometimes only some, by an argument written beside that reader ([the sieve's page](../../compute/MirrorWorld/instruments/SIEVE.md#who-answers-in-this-order)); a law decides every length from its start on; a no holds for every length only where the output says so. Everything else holds at the lengths examined and says nothing past them, and a silence, where no test answers, is not a no. The stitch, its fast no, its free chain and the ring laws read light along Z on every site, and the sieve turns light along one other letter on every site to Z for them; it reads only jumps that are single Pauli letters. F158's count and Theorem 2 do not depend on the light's rates as long as all are positive, and the command line sets every rate to 1.

*Where the arc goes on: this page is step 5 of [Story 10](../../docs/READING_GUIDE.md#story-10-what-carries-the-palindrome-september-to-november-2026) of the reading guide, where its two roads meet: the sieve's readers come from [the Theodolite](THE_CUBE_SITE_BY_SITE.md) (step 4) and from Theorem 2 of [the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) (step 2); step 6 is [F173](../../docs/proofs/PROOF_SIGNED_MASK_BALANCE.md), whose ring laws the sieve asks.*

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

What the repo already held (sweep, 2026-11-20). The instruments themselves: compute/MirrorWorld/Sieve.cs and
Stitch.cs with their header comments, their sections in compute/MirrorWorld/objects/INSTRUMENTS.md, the run modes in Program.cs (sieve, sieve cells),
SieveTests.cs and StitchTests.cs. The pages they read: PROOF_PALINDROME_COMPLEMENT_CONNECTION (Theorem 2, the base of
the stitch; Theorem 8, the absent edges, live as PalindromeComplementConnectionClaim.PlanarHoppingPalindrome with PlanarHoppingWitness at the inspect root planarhopping, and read by the sieve as a ring law on a
uniform cell), PROOF_SIGNED_MASK_BALANCE (F173: Theorem D, Corollary E2 and Corollary A′ adopted as
Stitch.RingLaw, beside the complement connection's Theorems 8, 9 and 10, the hopping ring, the pairing bond and the pairing bond under a control of its outer neighbours, its hop and pairing under the same control or opposite ones; Corollary E1 and Theorem E name the free chain; Corollary E2 decides XZ ± ZY on every ring and Theorem
E names its carrier; its 24 law cells and 864 two-template cells of the window family; its record names two gaps,
SOFTNESS_IS_N_DEPENDENT against Stitch.FreeEveryN, cited in the body here, and Corollary E3 against the sieve's field
family, left open here), THE_CUBE_SITE_BY_SITE (the Theodolite's every-N reading, the sieve's first yes),
PROOF_PALINDROME_TWO_END_COUNT (F158, the end count asked on the rest). docs/READING_GUIDE.md Story 10 item 5
describes the pair and links this page. docs/ANALYTICAL_FORMULAS.md: F173's entry names the sieve's law cells, its
field family and Stitch.FreeEveryN, with SOFTNESS_IS_N_DEPENDENT and F116's golden router adjacent; its line on the 8
Corollary E2 cells has them break at every multiple of 3 from N = 6 on, the ring of three pairing;
no F-number belongs to the sieve or the stitch. OpenArcs registry: no arc names the sieve or the stitch; an arc that asks an
every-N question about another object is f138_converse_failures (whether a palindrome without a colouring needs a
blind dephased seat at every N), and the settled f115_valuation_gate_width (verdicts on windowed pairs, its window
floor settled by F173 Theorem B). fw.Confirmations: nothing (no hardware reading). docs/GLOSSARY.md: no
entry for either word. Typed layer: no Claim or witness for the sieve or the stitch; SignedMaskBalanceClaim holds
second implementations of what the sieve asks (RingBreaks for Theorem D, RingOneShape for Corollary E2) and of what it
does not (Chain for Theorems B and B′, DecideCharacter for Theorem E, ChainTwoShapes and ChainShapes for Corollaries
E3 and E3′), and SignedMaskBalanceWitness walks the same 36 three-site templates as the window family; the two never
meet. The word "the stitch" is taken elsewhere for another object: SecondClockRegimeClaim and SecondClockRegimeWitness
(TheStitch, two regimes of the second clock), KnowledgeRegistryFactory's comment on it,
SecondClockRegimeClaimRegistration in Runtime, BlockSpectrumWitness, the
secondclock root's description in Cli's InspectCommand, and FOLD_SHADOW_IN_EXISTING_HARDWARE's cross-run stitch (reused in
ABSORPTION_RUNG_LADDER_HARDWARE_PREDICTION);
MirrorWorld's Stitch section (compute/MirrorWorld/objects/INSTRUMENTS.md) calls its stitch a working name, and neither word is in check_spent_words. docs/CAUGHT_ERRORS.md:
entries on F173's sweep naming the stitch, one on Sieve.Count and negative rates (fixed in the code: a negative rate is
refused), and one on the golden window's certificate said to hold on any topology (the router exists on the ring only
at 4 | N). experiments/: no other page on the instruments; experiments/mirror/SYMMETRY_CENSUS.md is another census
(symmetries of the Heisenberg Liouvillian), not this one.

Adjacency asked: SOFTNESS_IS_N_DEPENDENT argues by hand what the free chain checks (components are cubes, their
cycles generated by squares), and its crossing XXXX + XYYY + YYYX is pinned in SieveTests.cs as a Mixed chain cell;
cited in the body. NON_HEISENBERG_PALINDROME and TWO_TERM_PALINDROME_KLEIN_ROUTING read the 36 all-plus two-term cells
of the bond family on the chain (TWO_TERM at N = 3, 4, 5; NON_HEISENBERG's counts), and V_EFFECT_FINE_STRUCTURE ("Longer chains") holds the line at every
N ≥ 3 by F158's two certificates; the sieve's 22/14 split on that slice agrees (checked 2026-11-20, cited in the
body). The F87 / F115 classifier line (Diagnostics PalindromeMaskClassifier, WindowedHardnessClaim,
WindowedObstructionScan, THE_PALINDROME_CLASSIFIER, MirrorWorld's Hardness) decides the same object at fixed N or
above a window floor, not every N on the ring. EndCount.CliffordSymmetry and THE_PALINDROME_AS_A_COLOURING's "A
Clifford that permutes the bonds" search at one N the Cliffords that permute H's terms, of which the stitch's W for
XZ + ZY is one read at every N (Stitch.cs's header says so; linked in the body). SieveTests.cs holds the sieve against
Theorem 1 and F138's clause 2 on hopping bonds with fields (128 agreements; all 64 cells inside Theorem 8). F116's golden window XZX + XZY + YZX: palindromic on the open
chain at every N ≥ 3, on the ring only at 4 | N (PROOF_CEILING_GOLDEN_ROUTER §6 and its soft set on rings, §8), read on
the ring from N = 5 by the complement connection's Theorem 9 with a Z between. F169
decides Heisenberg with a field on every connected graph, the control in the paragraph on light along X or Y.
-->

## How to run them

The sieve's own page, [compute/MirrorWorld/instruments/SIEVE.md](../../compute/MirrorWorld/instruments/SIEVE.md), holds the
door's grammar and refusals, the letters, the verdicts and the readers in the order they are asked. Both run from the
repository root. The first `dotnet run` builds; later runs can skip the build with `--no-build` placed before the `--`,
as in `dotnet run --project compute/MirrorWorld -c Release --no-build -- sieve 3 6 Z`.
The grammar: `sieve [terms 1..9] [maxN 3..10] [jumps] [bonds | fields | windows]` for a family (bonds by default),
`sieve cells MAXN TEMPLATES [JUMPS] [NAME]` for one cell, and `sieve cells MAXN @FILE` for a list.

| What | Command | Time on 2026-12-24 |
|------|---------|--------------------|
| the first census: every cell of one to three bond terms, signs ±, Z light, N up to 6 | `dotnet run --project compute/MirrorWorld -c Release -- sieve 3 6 Z` | 0.2 s |
| the window family: cells of one or two three-site templates with letters at both ends | `... -- sieve 2 6 Z windows` | 0.8 s |
| the field family: bond cells of one or two terms with every uniform field from X, Y, Z | `... -- sieve 2 6 Z fields` | 0.2 s |
| one cell of one's own | `... -- sieve cells 9 XXX:1,XYX:1 Z` | seconds |
| a list of cells, one per line (a line starting with `#` is skipped) | `... -- sieve cells 9 @cells.txt` | |

A family run prints, per geometry, the count of each verdict, how many broken cells are broken for every N and how
many mixed ones are broken past their last pairing, one line for each Mixed, Residue, Law or Undecided cell (a Law line with the law's text),
and, where there are any, the count of read ring cells with broken letters whose every N a ring law decides, with one
`Read+law` line each (letters and the law's text), and the count of cells decided only at the lengths examined (read
with broken letters, or broken, with neither a law nor the stitch's every-N no), one `Read-open` or `Brok-open` line
each; its tail "broken from N = b on" is the cells mode's "broken for every N from b". Family names such as
`+XZ-ZY` or `+XZ-ZY|+X-Z` (bond terms, then fields) are the cells mode's `XZ:1,ZY:-1` and `XZ:1,ZY:-1,X:1,Z:-1`.

A cell is written as templates with whole-number coefficients, `XZ:1,ZY:-1`, each template laid on every run of
consecutive sites as long as itself, on the chain and on the ring; a one-letter template is a field on every site,
and an inner `I` is a site the template skips (`XIY:1` reaches three sites). A template padded with `I` at an end is
read without the padding, so on the chain its end placements differ from the padded template's; the program prints a
note when that happens. Each letter after the cell is a jump on every site at rate 1 (`Z`, light along Z, by default;
`XZ` would put two jumps on every site); text after the jumps names the cell. In code, `Sieve.Run(name, cell, maxN)`
returns one `Entry` with a `Pass` per geometry, or refuses a cell whose smallest chain and ring pass maxN, and `Stitch.EveryN(cell, ring)`, `Stitch.Decide(cell, n, ring)`,
`Stitch.LocalHolonomy(cell)`, `Stitch.FreeEveryN(cell, ring)` and `Stitch.RingLaw(cell)` ask the stitch's readers one
by one; these read light along Z only, and `Sieve.TurnedToZ(cell)` gives the turned cell that `Sieve.Run` hands them
under X or Y light.

## Reading a line

Each geometry prints a verdict and one letter per length, the chain from max(3, the cell's span) sites, the ring from
the smallest ring the cell fits on:

| Letter | Who answered | Holds |
|--------|--------------|-------|
| E | the Theodolite's every-N reading (a map built one site at a time) | at every length its construction covers |
| S | the stitch reads this length, and its solve at the window reads every length from the window on (below the window, by a solve at this length) | as said |
| s | the stitch's solve at this length, with no reading at the window | at this length |
| F | the free chain | from its first length on (on the ring, where no listed modulus divides N) |
| C | the stitch's no: a condition of Theorem 2 fails | exact; with "broken for every N from" it holds from there on |
| P / B | F158's count, palindromic / broken, exact | at this length |
| p / b | F158's count by its ranks: none of its exact readings applied, and the far bound read at most the near one | at this length, as evidence at most ([the end count's page](../../compute/MirrorWorld/instruments/ENDCOUNT.md#what-comes-out), readings 7 and 8) |
| u | F158's count by its ranks, the far end's upper bound above the near end's | nothing at this length ([the end count's page](../../compute/MirrorWorld/instruments/ENDCOUNT.md#what-comes-out), reading 9) |

E, S and F count as covered. Among the uncovered letters s, P and p count as palindromic, B, b and C as broken, and u as neither.
The suffix ", theodolite" says that the Theodolite's reading exists for the cell, "free from n" gives the free chain's
first length and "off d | N" the lengths it leaves out on the ring; on the ring the text of a ring law (F173's or the complement connection's), where one
exists, follows, with "every N decided" where it decides every length and "not every N decided" where it does not (`Pass.DecidedByLaw`: its guard lies among the
lengths examined or one past them, and every letter below the guard is exact).

The verdicts, each about the lengths examined. **Read**: a reader covers some length and every uncovered length is
broken; or the free chain covers every length from its first on and every length below it is P or s.
**Broken**: nothing covers and every length is broken. **Mixed**: some uncovered lengths palindromic, others broken. **Undecided**: some uncovered length carries a u, and the cell is not Mixed.
**Residue**: some length uncovered, every uncovered length palindromic (and not read by the free chain's tail). **Law**: a ring cell that would be Mixed, a Residue or Undecided, whose tail
the stitch's no has not already decided (otherwise it keeps its verdict), and whose every length from the law's guard
on is decided by a ring law (F173's Theorem D, Corollary E2 or Corollary A′, or the complement connection's Theorem 8, 9 or 10), every length
below the guard examined exactly. Wherever a law exists the sieve
checks every exact letter from its guard on against it, and a disagreement throws. Past the lengths examined a verdict
says only what its readers and laws say.

One line decoded, the cell X·(X + Y)·X, that is `XXX:1,XYX:1` under Z light, N up to 9:

```
  XXX:1,XYX:1 (Z)
    chain Read     N from 3: sFFFFFF, free from 3
    ring  Law      N from 3: PssBPFB, free from 8 off 3 | N, F173 Corollary E2: one flip shape, read through gcd(f, x^N + 1), f = 1 + x + x^2, from N = 5, every N decided
```

On the chain the stitch solves N = 3 alone (s), and the free chain covers every length from 3 on (F), both templates
being three sites wide with a flipping letter at each end, so that every flip set carries the same two strings at the
ends of the chain as in its middle: the cell is read at every length. On the ring:
N = 3 palindromic by the count, 4 and 5 by the stitch at that length, 6 broken, 7 palindromic, 8 covered by the free
chain (from 8 on, except where 3 divides N), 9 broken. The verdict Law comes from F173's Corollary E2, which
`Stitch.RingLaw` returns for this cell: one flip shape, f = 1 + x + x², read through gcd(f, x^N + 1), from N = 5 on,
and it pairs exactly where 3 does not divide N. The free chain's argument, that every component is a cube of flips
whose cycles are generated by squares, is the one [SOFTNESS_IS_N_DEPENDENT](SOFTNESS_IS_N_DEPENDENT.md) makes by hand
for its crossing.

## What the censuses hold

**The first census** (`sieve 3 6 Z`, 417 cells, all pinned in `SieveTests.cs`). Chain: Read 149, Broken 268, every
broken cell broken for every N from 3, nothing between. Below three sites the sieve does not look, and there a cell
can differ: XX + XY pairs on two sites (its two components are single edges of equal moduli), though it is broken
from three on. Ring: Read 161, Broken 224, all broken for every N, Mixed 32, no residue. The 32 mixed ring cells pair
on the triangle alone (letters `PCCC` and `sCCC`, 16 each) and are broken for every N from 4. Without the stitch as
second pass (`Sieve.Run(..., stitch: false)` in `SieveTests.cs`) the ring's residue is XZ ± ZY and YZ ± ZX with or
without ZZ, twelve cells: broken on every chain examined, paired on every ring examined by a far element that is no
product (pinned for all twelve at N = 3 to 5 and for +XZ+ZY at 6 too; XXX + YYY at three sites for +XZ+ZY), the two
families carried onto each other by CZ on every ring bond up to the sign of H. With the stitch they read `SSSS`. The
carrier W is one of the term-permuting Cliffords that [the colouring hub](THE_PALINDROME_AS_A_COLOURING.md) searches
for at one length (`EndCount.CliffordSymmetry`), read here at every length.
For XZ + ZY, e^(iπN/4)·W is Hermitian and squares to 1, a sum of Pauli strings with X or Y on every site;
on the ring under Z light, a state it returns up to a sign has a self-overlap Tr(ρ·e^(tL)ρ) equal to
e^(−2σt) times its value at −t, σ the sum of the rates ([On the Wave Recognizing That It Is Not Alone](../../reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md),
section "How far the look at itself reaches"). On the 36 two-term cells with both signs +
the chain splits 22 read and 14 broken, the counts of [NON_HEISENBERG_PALINDROME](NON_HEISENBERG_PALINDROME.md), the split that
[TWO_TERM_PALINDROME_KLEIN_ROUTING](TWO_TERM_PALINDROME_KLEIN_ROUTING.md) reads at N = 3, 4, 5 and
[V_EFFECT_FINE_STRUCTURE](V_EFFECT_FINE_STRUCTURE.md#longer-chains) holds at every N ≥ 3 by F158's two certificates.

Of the 161 read ring cells, 13 are read on even rings only and broken at the odd lengths examined, N = 3 and 5,
without "broken for every N" (all 417 cells through `sieve cells 6`): XY, YX, XY ± ZZ, YX ± ZZ, XY − YX,
XY − YX ± ZZ, XX ± XY − YY and XX ± YX − YY. A ring law decides all thirteen from N = 3 on, and every odd ring breaks:
for the six with a single string per flip set `Stitch.RingLaw` returns F173's Theorem D, and for XX ± XY − YY and
XX ± YX − YY Theorem 9 of [the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md), the
pairing bond: a bond of XX, YY, XY and YX terms whose pairing amplitude h is nonzero pairs on the ring exactly when its
hop amplitude g is real, or imaginary at even N (here g = ±i, h = 2 ± i); laid between sites d apart, the same law reads N/gcd(N, d) in place of N on the ring of N > 2d sites. The verdict stays Read and the pass says so
(`DecidedByLaw`), and the family mode counts these cells and lists each as `Read+law`. For the three pure
Dzyaloshinskii-Moriya cells XY − YX (± ZZ) it returns Theorem 8 of the complement connection (h = 0), read on a
uniform cell: hopping bonds J·(XX + YY) + D·(XY − YX) between sites d apart split the ring of N > 2d sites into gcd(N, d) cycles of
length N/gcd(N, d), each of product t^(N/gcd(N, d)) for t = 2(J − iD), and the ring pairs exactly where that product
is real; pure DM (J = 0) pairs exactly where the cycles are even. With a uniform field in the XY plane beside the bonds
it pairs exactly where D = 0, again for N > 2d (the law's guard). Theorem 8 is live in the typed layer as `PlanarHoppingWitness` (the inspect root
`planarhopping`); the sieve reads its ring form in `Stitch.RingLaw`.

**The window family** (`sieve 2 6 Z windows`, 1296 cells: one or two of the 36 three-site templates with a letter at
each end and any middle, signs ±). Chain: Read 673, Broken 95, Mixed 528, no residue; every broken cell is broken for
every N from 3, and every mixed cell pairs at N = 3, or at N = 3 and 4, and is broken for every N past its last
pairing. Of the 673 read, 8 are X·(X ± Y)·X and its relatives, read by the free chain (pinned in `SieveTests.cs` as
`sFFF`). Ring: Read 657, Broken 567, Mixed 48, Law 24, no residue; the broken and the 48 mixed past their last pairing
are broken for every N. The 24 law cells are decided by F173: 16 with one string per flip set by Theorem D (pairing
exactly at even N), 8 relatives of X·(X ± Y)·X by Corollary E2 (from N = 5 on breaking exactly where 3 divides N; all
8 pair on the ring of three).

As in the first census, 56 of the 657 read ring cells carry broken letters at lengths no reader covers, without
"broken for every N" (all 1296 cells through `sieve cells 6`). `Stitch.RingLaw` returns a law for 48 of them (Theorem D
for 40, Corollary E2 with f = 1 + x² for 8), each from N = 5 on, which decides those lengths from 5 on, and the family
mode lists them as `Read+law`; N = 3 and 4 are decided by their exact letters. One more, XIY − YIX, is pure DM on the graph of
bonds two sites apart, and Theorem 8 decides it: it pairs exactly where 4 divides N (at N = 4 its two placements on
each pair cancel and H vanishes), the letters reading `BEBB` at N = 3 to 6. The other seven, XZX + YZY and the six pairs with sign + of XXZ, YYZ, ZXX
and ZYY, bonds with a Z beside them or between their sites, F173's Corollary A′ decides: the strings on each flip set
share one sign, (−1)^(#Y + #Z), so wherever an entry does not vanish its ratio to the entry between the complements is
that sign, and the balance of the signed masks, read on the ring by Theorem D's rule, decides every N, exactly so
because a lone excitation hops across each flip set (XZX + YZY pairing where 4 divides N, the six pairs at even N). No
read ring cell of the family stays decided at the lengths examined alone.

**The field family** (`sieve 2 6 Z fields`, 2187 cells: every bond cell of one or two terms with every uniform field
pattern from X, Y and Z, coefficients 0 and ±1). Chain: Read 173, Broken 2014, nothing between, every broken cell
broken for every N from 3. Ring: Read 177, Broken 2010, nothing between, every broken cell broken for every N. Of the
177 read ring cells, 7 carry broken letters (all 2187 cells through `sieve cells 6`), and they are the field-free
cells XY, YX, XY ± ZZ, YX ± ZZ and XY − YX of the first census's list, with the same laws (six by Theorem D, XY − YX by
Theorem 8); no cell with a field is among them.

**Light along X or Y** (`sieve 2 6 X` and `sieve 2 6 Y`, 81 cells each: every bond cell of one or two terms). Light
along one letter other than Z on every site is turned to Z for the stitch's readers by a proper rotation of the
letters (`Sieve.TurnedToZ`: X ↔ Z with Y → −Y, or Y ↔ Z with X → −X, a rotation by π that leaves the spectrum as it
is), while the Theodolite and F158's count read the cell as it is. Under either light: chain Read 53, Broken 28; ring
Read 57, Broken 24; no residue, every broken cell broken for every N, and every read ring cell with broken letters decided
at every N by a ring law (seven: six by Theorem D, one by Theorem 8). Every cell answers at every length up to N = 5 as its turned cell under Z (pinned in `SieveTests.cs` for both
lights). Among them, ten cells the Theodolite reads only turned (XY ± XZ, YX ± ZX and YZ + ZY under X light, and their
five images under Y light); the sieve reads them through the stitch on the turned cell, and with the stitch's readers left out each
is a residue on the chain or the ring. XZ + ZY under X light, which is ZX − XY under Z, reads `CCCCCCC` on chain and ring up to N = 9
(`sieve cells 9 XZ:1,ZY:1 X`), broken for every N from 3.

**Wider families** (Z light, N up to 6). Bond cells of one to four terms (`sieve 4 6 Z`, 1425 cells, 0.3 s): chain Read
273, Broken 1152; ring Read 289, Broken 1016, Mixed 120, every mixed cell broken for every N past its last pairing.
One to five terms (`sieve 5 6 Z`, 3441 cells, 0.3 s): chain Read 361, Broken 3080; ring Read 385, Broken 2808, Mixed
248, likewise. Bond cells of one to three terms with every uniform field pattern (`sieve 3 6 Z fields`, 11259 cells,
0.5 s): chain Read 461, Broken 10798; ring Read 473, Broken 10754, Mixed 32, likewise. Every broken cell of these
three is broken for every N, no residue occurs, and every read ring cell with broken letters is decided at every N
by a ring law (25 and 33 in the four- and five-term bond families, 13 in the field family); among them, by Theorem 8,
XX + YY ± (XY − YX) with or without ZZ, the twist at D = J, pairing exactly where 4 divides N. Nothing in these three
families, as in the first census, stays decided at the lengths examined alone. Cells of one to
three of the 36 three-site templates (`sieve 3 6 Z windows`, 29856 cells, 5 s): chain Read 7285, Broken 7707,
Mixed 14864, every mixed cell broken for every N past its last pairing; ring Read 7217, Broken 20631, Mixed 1916,
Law 92, no residue, every mixed cell broken for every N past its last pairing; a ring law decides every N of all 340
read cells with broken letters, XIX ± XIY − YIY and XIX ± YIX − YIY among them by Theorem 9 two sites apart (pairing
exactly where 4 divides N, from N = 5). Seventy-six ring cells of the family, 44 of these read cells and 32 mixed
ones, are decided by two readings named below and by no other law. In 64 the strings on each flip set share one sign, one shape carries
a single string whose entry vanishes nowhere, and the other's entries vanish somewhere, the hop of a lone excitation included: F173's Corollary A′ reads them
through the shape whose entry vanishes nowhere (its solid shape) (XIX − XXZ + ZXX, XIX + XXZ − YIY, XXZ + XZY + YZX and their relatives), and every one pairs
exactly at even N from the guard on (the 32 of them that are mixed pair on the ring of three as well); those 32 (letters `sEBE` or `sEBP` at N = 3 to 6) take the verdict `Law`. In
the other 12, strings of both signs share a flip set beside or between a Z letter, and the complement connection's
Theorem 9 with Z letters reads them from the guard on: XXZ + XYZ + YXZ and its relatives pair exactly at even N, and XZX ± (XZY + YZX), F116's golden
window among them, and XZY + YZX ± YZY exactly where 4 divides N. The same two readings give a law to 5142 more cells of
the family, already broken for every N, broken past their last pairing, or read (18 of them pure pairing bonds beside
or between Z letters, XXZ − YYZ among them, pairing at every N); Theorem 2 on the bitstrings agrees with every one of the 5218
laws on the rings of 7 to 13 sites (in a scout, 36526 readings). No ring cell of the family stays decided at the lengths examined
alone.

## Where the reading stops

- The stitch, its fast no, the free chain and the ring laws read light along Z on every site; light along one other
  letter on every site is turned to Z for them first. Under jumps of several letters on every site the sieve asks only
  the Theodolite and F158's count, so a cell broken there is broken at the lengths examined and nothing more.
- The sieve reads jumps that are single Pauli letters (X, Y or Z) at rates of zero or more; F158's count does not
  depend on positive rates, a rate of zero drops the jump, and a negative rate is refused where F158's count is asked.
- F158's count is asked up to ten sites (`maxN` from 3 to 10), and the chain from three sites on. The stitch's window
  and one site more must fit in 16 sites (spans up to 3 on the chain, up to 5 on the ring); past that the window's solve and
  the solves below it are not asked, while the fast no (up to span 9), the free chain (up to span 7) and the ring laws still are. The fast no reads two of Theorem 2's three conditions, the sizes and the loops (the diagonal condition is
  read in the window's equations), on stretches of up to 12 sites, carrying the ratios modulo a prime, so a loop it
  misses is a silence, never a yes. A ring law holds from its guard on; the code evaluates Corollary E2 up to N = 63
  and Theorem D, Corollary A′ and Theorems 8, 9 and 10 at any N.
- A cycle running round the whole ring is not local, and neither the fast no nor the window's solve sees it; the
  ring laws read those where they apply.
- A ring cell marked Read is a yes at the lengths its reader covers; at the other lengths it is what the letters say,
  and past them what its law says where the pass says every N decided.
- A silence is not a no, and a residue is not yet a statement about every length.

## Where they can grow

None of these is built.

1. **The Theodolite on the turned cell.** Under X or Y light the Theodolite reads the cell as it is, and ten cells of
   the two-term family it reads only turned to Z; the stitch reads them instead. Asking the Theodolite on the turned
   cell as well would let its every-length reading cover them.
2. **F173's chain laws.** Theorems B and B′ of F173 decide cells with one string per flip set on the open chain at
   every length, three templates and more included; `SignedMaskBalanceClaim` holds them and second implementations of
   Theorem D and Corollary E2 beside `Stitch.RingLaw`, as `PalindromeComplementConnectionClaim` does of Theorem 8.
   The sieve asks none of the chain laws.
