# The Sieve

**The question it answers.** You give it a cell: a few Pauli-string templates with integer coefficients, each laid on every run of consecutive sites as long as itself, once on an open chain and once on a ring, and one or more jump letters, each acting on every site at rate 1 as dephasing along that letter, which these pages call light (light along Z is dephasing along Z). For each length N from the cell's span, the number of sites its widest template reaches and three at least, up to a largest N of at most 10, it answers on both geometries whether the spectrum of the cell's Lindblad generator on N sites pairs, as [the end count's page](ENDCOUNT.md) puts it: its eigenvalues, counted with multiplicity, unchanged under λ ↦ −λ − c, with c twice the rates summed over every jump on every site. The answers come from several readers, tests each with a reach of its own. Some answer for many lengths at once: a yes on every open chain, a yes from some length on, a yes on rings of certain lengths, or a no from some length on. At each length they leave, the stitch's solve at that length or the end count answers, the end count ([F158](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md), the spectrum's two ends counted at one N) exactly where one of its exact readings applies and otherwise from ranks, as evidence at most. On the ring a law in N can decide every length, beyond the lengths read too, checked against those answers. Each geometry ends with a verdict over the lengths read and with what holds past them. One family of its readers, the stitch, reads [Theorem 2 of the complement connection](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-2-the-complement-connection) under light along Z, where the spectrum pairs exactly when an invertible operator X^⊗N·D, D diagonal, commutes with H, which the theorem reads off the entries of H; its solve looks for D among products of one-site and two-site phases and can be silent where the cell pairs. It has no command of its own and is asked through the sieve or from code. How the two were built and what their censuses found is told in [The Sieve and the Stitch](../../../experiments/mirror/THE_SIEVE_AND_THE_STITCH.md).

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the sieve and the stitch, and what they returned.
compute/MirrorWorld/objects/INSTRUMENTS.md: the Sieve section (the readers, the verdicts, the ring laws with their conditions, the
families and their counts) and the Stitch section (Theorem 2 as a binomial system, the local no, the window, the free
chain). compute/MirrorWorld.Tests/README.md: the test inventory. compute/MirrorWorld/README.md: the two lines, the Run block (sieve 3 6 Z and sieve cells 9 XXX:1,XYX:1 Z), and Start here, which linked three pages before
this one. compute/MirrorWorld/Sieve.cs: the head comment (the verdicts, the order, what holds past the N read), Run (the
order the readers are asked, the ring law computed before the letters, the refusal of a cell whose smallest chain and
ring pass maxN), RunAll (a family on every core, the entries in its order), Through (the letter at each N by LetterOf, the verdict by Classify and WithLaw, BrokenFrom with its reader
past maxN, the ring law checked against every exact letter from its guard on, DecidedByLaw by DecidedBelowGuard), TurnedToZ, Count (Pauli letters, a negative rate refused), the three
families. compute/MirrorWorld/Stitch.cs: the head comment (Theorem 2 read as a binomial system on one-site and two-site
phases, the no on the way, every N by locality, the first reading W = X^N S^N times CZ on every ring bond), EveryN,
Decide and At, LocalHolonomy (conditions (i) and (iii) on runs of up to MaxHolonomySites 12 sites, silent past span 9
or a coefficient sum of 20000), the window and MaxSites 16, FreeEveryN (one flip shape, spans up to 7, MaxSquareBits 16,
the moduli compared exactly, its first length on the chain and on the ring), RingLaw (its guards and printed texts).
compute/MirrorWorld/Program.cs: the doors sieve cells (through FileLines for @FILE) and sieve, their title and legend
lines; RunModes.cs: their lines. compute/MirrorWorld/Theodolite.cs: Cell (MaxInputSum 2^48 on the coefficients and
max(|rate|, 1) times the squared norm of each jump, Normalized, Span, SmallestRing max(3, span)), EveryN (the open
traverse's periods up to the smaller of 4 and 13 minus the span, its uniform, turned and stepped readings on span plus
one sites, the closed traverse's periods up to the smaller of 4 and half of 13 minus the span) and Closes. compute/MirrorWorld.Tests: SieveTests (the first census
pinned with and without the stitch, the window family's law cells, X(X + Y)X and its relatives read on the chain, the
ring laws against the end count and against Theorem 2, a cell wider than the largest N refused, a cell of ten sites read
at ten), StitchTests (881 yeses and 1508 noes of the first census held against the end count, the free chain, the local
no, unequal moduli as the stitch's no, the free chain at 2^40), RunModesTests (two blocks of sieve cells pinned through
the entry point, XXX:1,XYX:1 at MAXN 9 and XX:1,YY:1,ZZ:1 read from a file at MAXN 4, the refusals of a cell wider than
MAXN, a missing @FILE, a cell past its ceiling and a coefficient past 64 bits, the family mode's refusals), HardnessTests (the sieve without the stitch as the second route of the window floor).
docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md: Theorem 2 (a Hermitian H that is a real combination of Pauli
strings, one Pauli jump on every site at positive rates; the conditions (i) moduli, (ii) diagonal, (iii) holonomy),
Theorems 8, 9 and 10 with their ring clauses, which the sieve reads, and their chain clauses, which it does not.
docs/proofs/PROOF_SIGNED_MASK_BALANCE.md (F173): Theorem D, Corollary E2 and Corollary A′ adopted as ring laws;
Corollary E1, under its own conditions the free chain's case of a character ratio; Theorems B and B′ and Corollaries E3
and E3′, chain laws the sieve does not ask. The code's guards are never earlier than the theorems' and later in places
(A′'s solid case, Theorem 10, a law beside a wider diagonal template).
docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md: F158, the end count, read through its page.
docs/ANALYTICAL_FORMULAS.md: F173 (its law cells, the field family, FreeEveryN) and the entries of Theorems 8 to 10; no
F-number belongs to the sieve or the stitch. experiments/mirror/THE_SIEVE_AND_THE_STITCH.md: the account, How to run them,
Reading a line, the censuses, Where the reading stops. experiments/mirror/SOFTNESS_IS_N_DEPENDENT.md: the free chain's
argument made by hand for its crossing. experiments/mirror/THE_CUBE_SITE_BY_SITE.md and THEODOLITE.md, Every N: the
theodolite's every-N reading, the sieve's first yes. docs/READING_GUIDE.md: Story 10, step 5. The OpenArcs registry:
nothing on the sieve or the stitch; f138_converse_failures asks an every-N question of another object, and the retired
f115_valuation_gate_width was settled by Theorem 2 of the complement connection (its y-parity gate), the theorem the
stitch reads, and by F173's Theorem B (its window floor, which HardnessTests read with the sieve as a second route). fw.Confirmations: nothing names them; palindrome_trichotomy holds three cells of the first census
(XX + YY, XY + YX, XX + XY at N = 3, on Marrakesh). docs/GLOSSARY.md: no headword for the sieve, the stitch or a residue;
cell and window carry other senses there. check_spent_words: neither word, and the hook does not scan compute/. The
typed layer: no claim or witness for either; Theorem 2's typed home is PalindromeComplementConnectionClaim with
ComplementConnectionWitness (inspect root complement), whose comment names EndCount.ComplementConnection, the reader the
sieve asks past its largest N; SignedMaskBalanceClaim holds second implementations of Theorem D (RingBreaks) and of
Corollary E2 (RingOneShape) beside chain laws the sieve does not ask, SignedMaskBalanceWitness walks the same 36
three-site templates as the window family, PlanarHoppingWitness (inspect root planarhopping) reads Theorem 8, and
PalindromeSoftCertifier.DecideAtN reads Theorem 2 at one N on the open chain; the second clock's TheStitch
(SecondClockRegimeClaim, SecondClockRegimeWitness) is another object.
docs/CAUGHT_ERRORS.md, among the entries on these instruments: 2026-10-29 (the golden window's certificate said to hold
on any topology; a pairing test read on the templates, not the placed H), 2026-11-12 (Theorem E searched by words;
copies of Corollary E3′), 2026-11-18 (Sieve.Count at negative rates), 2026-11-22 (the softness page, whose argument
the free chain checks), 2026-11-26 (Corollary A′ and Theorem 9 with Z letters; Theorem 10's ring written from the
sieve's guard), 2026-11-30 (sieve cells crashing on a coefficient past 64 bits; sieve cells credited without its two
reflections and the quick no), 2026-12-01 (a missing @FILE; BrokenByRank called evidence where a far bound above the
near one cannot be right; the end count's hardening; its typed twin; the sieve's doors: a verdict over no lengths, a
crash on a word, the free chain's moduli in 64 bits; the theodolite's open traverse: a period read past the twelve sites
a setting holds; this page: verdicts defined wider than the code, a reader called second that is asked first). Adjacency: SignedMaskBalanceClaim's Theorem D and Corollary E2
beside Stitch.RingLaw, the same laws implemented twice and never held against each other; PlanarHoppingWitness beside
the sieve's Theorem 8 law; the three Marrakesh cells beside the first census. Copies to keep in step: the Sieve and Stitch sections of objects/INSTRUMENTS.md, the README's two
lines, Start here and Run block, the RunModes lines, SEXTANT.md (every N, and its record's sentence on the sieve), THEODOLITE.md
(its record, Every N), ENDCOUNT.md (Other doors, What it cannot do), the experiment page, experiments/README.md's row,
and the record of PROOF_SIGNED_MASK_BALANCE_CHARACTERS.md (the sieve's first yes).
The outputs below are real runs, made on 2026-12-01; the first was run again on 2026-12-22.
-->

## What goes in

One line, `MAXN TEMPLATES [JUMPS] [NAME]`, after `dotnet run --project compute/MirrorWorld -- sieve cells`, run from the repository root:

- `MAXN`, the largest N read, 3 to 10.
- `TEMPLATES`, terms `TEMPLATE:COEFFICIENT` joined by commas, in the letters I, X, Y and Z, each coefficient an integer. Each template is laid on every run of consecutive sites as long as itself, on the chain and on the ring: a template of one letter is a field on every site, and an inner I is a site the template skips, so `XIY:1` reaches three sites. An I at either end is dropped, so `IXZX:1` is read as `XZX:1`, whose placements on the chain differ from the padded template's; the output adds a note saying so.
- `JUMPS`, jump letters X, Y and Z written together, each a jump on every site at rate 1; left out, `Z`. `XZ` puts two jumps on every site.
- `NAME`, the rest of the line, names the cell; it needs `JUMPS` before it.

The generator is the sextant's ([its page](SEXTANT.md#what-goes-in)), L(ρ) = −i[H, ρ] + Σ (KρK − ρ) over the jumps K, every rate 1 (ħ = 1), with H the sum of the placed templates as products of Pauli matrices.

Several cells at once: `sieve cells MAXN @FILE`, one cell per line written as above without MAXN, blank lines and lines starting with `#` skipped. A line the sieve refuses goes to the error stream with the exit code 2, and the lines after it are still read: a template with another letter or without its coefficient, a jump letter other than X, Y or Z, a coefficient that is no integer or passes the 64-bit integers, a cell past its ceiling (under "Inputs from measurements"), and a cell whose smallest chain and ring pass MAXN, which no length would read:

```
XIIIX:1 Z: the cell's smallest chain and ring have 5 sites (it spans 5), past the largest N asked (4)
```

A file that cannot be read is refused the same way.

Whole families: `sieve [TERMS] [MAXN] [JUMPS] [bonds | fields | windows]`, by default 3, 6, Z and bonds. `bonds` is every cell of one to TERMS of the nine two-letter bond terms XX, XY, …, ZZ on neighbouring sites, the first coefficient +1 and the others ±1; `fields` adds to the bond cells every uniform field pattern from X, Y and Z, coefficients 0 and ±1; `windows` takes every cell of one to TERMS of the 36 three-site templates with a letter X, Y or Z at each end and any letter or I between, signed alike. TERMS runs from 1 to 9 and MAXN from 3 to 10; a value outside these, or one that is no integer, is refused with the usage line and the exit code 2.

## What comes out

A title line naming MAXN, four lines of legend, then for each cell its name with its jumps, and one line for the chain and one for the ring:

```
=== the sieve on cells of one's own, N up to 6 ===
  letters per N from the smallest: E theodolite, S/s stitch (with / without a reading at its window), F free chain, C the stitch's no,
  P/B the end count exactly (p/b by its ranks, u where they decide nothing); a ring law (F173's or the complement connection's), where one exists, is named, and 'every N decided'
  says every N is decided: below its guard by the letters, from it on by the law; light along X or Y is turned to Z
  for the stitch's readers
  XZ:1,ZY:1 (Z)
    chain Broken   N from 3: CCCC, broken for every N from 3
    ring  Read     N from 3: SSSS, F173 Corollary E2: one flip shape, read through gcd(f, x^N + 1), f = 1, from N = 3, every N decided
```

- **The verdict** over the lengths read, below.
- **N from**, the first length read, the cell's span and three at least, the same on the chain and on the ring.
- **The letters**, one per length up to MAXN: the sieve's answers, not the jump letters of the input. At each length the letter is the first that applies, in this order:

| Letter | Who answered | Holds |
|---|---|---|
| E | the theodolite's every-N reading, a map built site by site that carries L to −L − c or to −L† − c | at every length its reading covers: every open chain; on the ring, the rings its closed traverse (its reading round the ring) names |
| S | the stitch at this length, with a reading at its window: a yes for every length from the window on | at this length, and every length from the window on |
| s | the stitch's solve at this length, with no such reading at the window | at this length |
| F | the free chain, the stitch's reader for a cell whose flipping terms all flip translates of one set of sites | from its first length on, on the ring where no listed modulus divides N |
| C | the stitch's no: a condition of Theorem 2 fails, at this length or on a run of sites that this chain or ring contains | exactly; with "broken for every N from", from there on |
| P, B | the end count, palindromic or broken by one of its exact readings | at this length |
| p, b | the end count's readings from ranks taken modulo primes | at this length, as evidence at most ([its page](ENDCOUNT.md#what-comes-out), readings 7 and 8) |
| u | the end count's ranks read the far end's upper bound above the near end's | nothing at this length ([its page](ENDCOUNT.md#what-comes-out), reading 9) |

E, S and F count as covered; among the other letters s, P and p count as palindromic, B, b and C as broken, and u as neither.

- **What follows the letters.** `broken for every N from` a length: every length from that one on is broken exactly, at the lengths read by a letter B or C, past them by the stitch's no or, up to ten sites, by Theorem 2 checked on every bitstring of that length; on a Mixed, a Residue or an Undecided line the cell pairs at no length from there on, which can lie past the lengths read. `theodolite`: the theodolite's every-N reading exists for the cell; on the ring it can cover only some lengths, and which ones past the lengths read is not printed. `free from n`, with `off d | N` on the ring: the free chain from n sites on, on the ring except where d divides N; on the chain n is max(2·span, 3·span − 3), or the span where there is no field and every template is as wide as the cell with a flipping letter at each end, and on the ring 3·span − 1, three at least. On the ring, the text of a ring law where one exists, in its theorem's notation (f the sites a template flips, written as a polynomial over GF(2); v₂(N) the exponent of 2 in N), its guard given, and for some laws its rule (where the text gives none, as for Corollary E2, the rule is the theorem's, and the code evaluates Corollary E2's up to N = 63), then `every N decided` where every length is decided, below the guard by exact letters and from the guard on by the law (the guard among the lengths read or one past them), and `not every N decided` where a length below the guard lies past MAXN or carries a rank letter or a u.

The verdicts, each about the lengths read:

- **Read**: a reader covers some length and every uncovered length is broken; or the free chain's tail holds: its reading holds from some length on with no modulus, and every length below that one lies among the lengths read and is P or s. Read says what the readers did, not that the cell pairs at every length: XY's ring below is Read, its odd rings broken.
- **Broken**: no length covered, and every length broken.
- **Mixed**: the uncovered lengths palindromic at some lengths and broken at others.
- **Undecided**: some uncovered length carries a u, and the cell is not Mixed.
- **Residue**: some length uncovered, every uncovered length palindromic, and the free chain's tail not holding: an element carries the palindrome at those lengths (at a p, as evidence only) that no reader reads for every length.
- **Law**: on the ring, a cell that would be Mixed, a Residue or Undecided, with no "broken for every N from", whose every length is decided, below the law's guard by exact letters and from it on by the law.

A family run prints, after a title and a legend, for each geometry how many cells took each verdict, how many broken cells are broken for every N and how many mixed ones past their last pairing, then three lists, and at the end the number of cells and the time: each read ring cell with broken letters whose every length a law decides (`Read+law`); each cell read with broken letters, or broken, that no law decides at every length and that carries no "broken for every N from" (`Read-open`, `Brok-open`); each Mixed, Residue, Law and Undecided cell. The families' commands are under [How to run them](../../../experiments/mirror/THE_SIEVE_AND_THE_STITCH.md#how-to-run-them) on the experiment page, and their counts under [What the censuses hold](../../../experiments/mirror/THE_SIEVE_AND_THE_STITCH.md#what-the-censuses-hold).

## One call

```
dotnet run --project compute/MirrorWorld -- sieve cells 6 XZ:1,ZY:1 Z
```

prints the lines above. The cell XZ + ZY under light along Z at rate 1 on every site: on the chain the stitch's local no breaks every length from three sites on, a condition of Theorem 2 failing at the chain's end on a run of three sites, which every longer chain holds; on the ring the stitch reads at every length, by its solve at the window (six sites) from there on and by a solve at each length below it, and F173's Corollary E2 decides every ring as well. An operator it finds on the ring, which the sieve does not print, is the Clifford W = X^⊗N·S^⊗N·∏ CZ, CZ on every bond, which turns each XZ term into the ZY term one bond back and each ZY term into the XZ term one bond forward, a reshuffling of the ring's terms that the chain's two ends cut ([the experiment page](../../../experiments/mirror/THE_SIEVE_AND_THE_STITCH.md#what-this-is-about)).

The other lines, each a real run:

```
  XXX:1,XYX:1 (Z)
    chain Read     N from 3: sFFFFFF, free from 3
    ring  Law      N from 3: PssBPFB, free from 8 off 3 | N, F173 Corollary E2: one flip shape, read through gcd(f, x^N + 1), f = 1 + x + x^2, from N = 5, every N decided
  XX:1,YY:1,ZZ:1 (Z)
    chain Read     N from 3: EEEE, theodolite
    ring  Read     N from 3: EEEE, theodolite, complement connection Theorem 8 (hopping): pairs on every ring, from N = 3, every N decided
  XY:1 (Z)
    chain Read     N from 3: EEEE, theodolite
    ring  Read     N from 3: BEBE, theodolite, F173 Theorem D: pairs exactly where 2^v₂(N) > 1, from N = 3, every N decided
  XIX:1,XIY:1 (Z)
    chain Mixed    N from 3: ssCCC, broken for every N from 5
    ring  Mixed    N from 3: BsCCC, broken for every N from 5, F173 Corollary E2: one flip shape, read through gcd(f, x^N + 1), f = 1 + x^2, from N = 5, every N decided
  X:3,XZ:1,ZX:1 (Z)
    chain Broken   N from 3: CCCC, broken for every N from 3
    ring  Broken   N from 3: CCCC, broken for every N from 3
  XZ:1,ZY:1 (X)
    chain Broken   N from 3: CCCC, broken for every N from 3
    ring  Broken   N from 3: CCCC, broken for every N from 3, F173 Theorem D: breaks on every ring of N ≥ 3, every N decided
```

X·(X + Y)·X up to N = 9 (`sieve cells 9 XXX:1,XYX:1 Z`): on the chain the stitch solves three sites, and the free chain covers every length from three on; on the ring the end count pairs three and seven sites and breaks six and nine, the stitch solves four and five, the free chain covers eight, and Corollary E2 decides every length from five on, pairing exactly where 3 does not divide N, so the cell takes the verdict Law. The Heisenberg chain (`sieve cells 6 XX:1,YY:1,ZZ:1 Z`): the theodolite reads every chain and every ring, and Theorem 8 of the complement connection says the same of the rings. XY (`sieve cells 6 XY:1 Z`): every chain read, and on the ring only the even ones; the odd rings are broken at the lengths read, and Theorem D decides every ring, the odd ones broken past the lengths read as well. X·I·(X + Y) (`sieve cells 7 XIX:1,XIY:1 Z`): the chain pairs at three and four sites and the ring at four, both are broken for every length from five on, and so they stay Mixed, the ring's law deciding every length besides. An X field of 3 beside XZ + ZX (`sieve cells 6 X:3,XZ:1,ZX:1 Z`): an edge whose two entries differ in modulus, condition (i) of Theorem 2, breaks every length on both geometries. XZ + ZY under light along X (`sieve cells 6 XZ:1,ZY:1 X`): turned to light along Z for the stitch's readers, it is ZX − XY there, broken on every chain and ring.

## Who answers, in this order

`Sieve.Run` asks its readers in this order, the ring law computed before the letters and checked against them after; the end count is asked last, at each length no other reader answered.

| | reader | asked | it says | rests on |
|---|---|---|---|---|
| 1 | the stitch's local no, `Stitch.LocalHolonomy` | first, under light along one letter on every site (turned to Z); spans up to 9, the coefficients' absolute sum up to 20000 | a no on every chain or ring from a threshold on (C) | conditions (i) and (iii) of [Theorem 2](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-2-the-complement-connection) on runs of up to 12 sites; a run recurs on every longer chain, and in the bulk on every long enough ring |
| 2 | the theodolite's every-N reading, `Theodolite.EveryN`, for a Π-reflection (L to −L − c) and, where that gives no reading, a reflection (L to −L† − c) | on a geometry whose every length the local no has not decided; the cell as given | a yes on every open chain, and on the rings its closed traverse names (E) | [the theodolite's page](THEODOLITE.md#every-n): on the open chain, one site past the span fixes the steps of the uniform, turned and stepped shapes, and p + span − 1 sites those of a period p; on the ring only the sufficient direction is argued, with periods up to 4, fewer for a cell wider than five sites |
| 3 | the stitch at its window, `Stitch.EveryN` | where the theodolite does not cover every length (on the ring, where its closed traverse misses some ring), under light along one letter; the window is 3·span sites on the ring and 2·(3·span − 2), four at least, on the chain, and it and one site more must fit in 16 sites, so spans up to 3 on the chain and 5 on the ring | a yes or a no for every length from the window on (S, C), and below it at each length (s, S, C) | Theorem 2 read as a binomial system on a product of one-site and two-site phases; past the window the equations no longer change, which is checked at the window and one site further |
| 4 | the free chain, `Stitch.FreeEveryN` | where the theodolite does not cover every length and the window gives no yes for every length; one flip shape, spans up to 7 | a yes from its first length on, on the ring except at the lengths a listed modulus divides (F) | no edge vanishing, conditions (i) and (ii), and every square of two flips closing exactly; F173's [Corollary E1](../../../docs/proofs/PROOF_SIGNED_MASK_BALANCE_CHARACTERS.md#theorem-e-the-character-connection) proves a case of it, a character ratio under E1's own conditions |
| 5 | the ring laws, `Stitch.RingLaw` | on the ring, under light along one letter | a law in N from its guard on, printed with its theorem; every exact letter from the guard on is checked against it, and a disagreement stops the run | F173's [Theorem D](../../../docs/proofs/PROOF_SIGNED_MASK_BALANCE_CHAIN_AND_RING.md#theorem-d-any-number-of-templates-on-the-ring), Corollary E2 and Corollary A′, and Theorems [8](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-8-hopping-with-phases-and-planar-fields-real-up-to-a-turn-about-z), [9](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-9-a-pairing-beside-the-hop-the-ring-reads-the-hops-phase-alone) and [10](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md#theorem-10-a-pairing-bond-under-a-control-of-its-outer-neighbours) of the complement connection; each law's conditions are its theorem's, and its guard is the code's, at times later than the theorem's |
| 6 | [the end count](ENDCOUNT.md) (F158) | at each length no reader above answered | P or B by an exact reading, p or b from its ranks, u where they decide nothing | its page |

Theorem 2's three conditions are its page's, x̄ being x with every bit flipped: (i) |H_xy| = |H_x̄ȳ| on every edge (x ≠ y with H_xy ≠ 0); (ii) H_xx = H_x̄x̄ on every bitstring; (iii) the ratios H_xy / H_x̄ȳ round every loop multiplying to 1. Light along one letter other than Z on every site is turned to Z for the stitch's readers by a rotation of the letters that leaves the spectrum as it is (`Sieve.TurnedToZ`); the theodolite and the end count read the cell as given. Under several letters on every site the stitch's readers are silent, and only the theodolite and the end count are asked.

What a yes is worth. A yes for many lengths, E, S or F, holds at every length its reader covers by an argument written beside that reader: for E on [the theodolite's page](THEODOLITE.md#every-n), for S and F in the comments of `compute/MirrorWorld/Stitch.cs`, the free chain's case of a character ratio proven, under its own conditions, as F173's Corollary E1. A C read at its own length, below the window or at it, is Theorem 2 read exactly there; a C carried from a run of sites, by the local no or from the window on, rests on locality, argued in the same comments. A law is the theorem its row links, held against every exact letter from its guard on.

## From code

`Sieve.Run(name, cell, maxN)` returns an `Entry` with a `Pass` for the chain and one for the ring (the letters, the verdict, `BrokenFrom`, the free chain, the law, `DecidedByLaw`), and refuses a cell whose smallest chain and ring pass maxN; `stitch: false` leaves the stitch's readers out. `Sieve.RunAll(family, maxN)` reads every cell of a family so, on every core at once, and returns the entries in the family's order; one cell refused, and it throws and returns none. The door reads a list on every core as well, a refused line named on the error stream as said above. `Stitch.EveryN(cell, ring)`, `Stitch.Decide(cell, n, ring)`, `Stitch.LocalHolonomy(cell)`, `Stitch.FreeEveryN(cell, ring)` and `Stitch.RingLaw(cell)` ask the stitch's readers one by one, under light along Z only; `Sieve.TurnedToZ(cell)` gives the turned cell. `Sieve.LetterOf`, `Classify`, `DecidedBelowGuard` and `WithLaw` give the letter at one length, the verdict over the letters, a law's reach below its guard and the verdict a law turns into Law, as functions of what they read. `Sieve.BondFamily`, `FieldFamily` and `WindowFamily` build the families. A cell in code may carry rates other than 1; the end count refuses a negative rate where it is asked, and a cell left with no jump, every rate 0.

## What it cannot do

- **Other jumps.** Only single Pauli letters, each on every site: no loss or gain, no jump string, no jump on some sites only, and the stitch's readers only under one letter.
- **Every length, where nothing reaches.** The answers hold at the lengths read; a silence is not a no, and a Residue does not say that the cell pairs at every length. YZYZXY:3 + ZZYYYZ:−1 under Z light pairs on every chain of 6 to 10 sites, by a colouring the end count finds at each (a Pauli string that commutes with H and anticommutes with every jump), and on none from 11 sites on: `sieve cells 10 YZYZXY:3,ZZYYYZ:-1 Z` prints `chain Residue  N from 6: PPPPP, broken for every N from 11`, and `endcount read` breaks the chain of eleven exactly.
- **A cycle round the whole ring.** It is not local: neither the local no nor the window sees it, and the ring laws read some of those cases.
- **Chain laws.** F173's Theorems B and B′ and Corollaries E3 and E3′, and the chain clauses of Theorems 8, 9 and 10, are not asked.
- **Past its sizes.** N up to 10, the chain from three sites; the theodolite's settings hold twelve sites, so on the open chain it tries periods up to 4 and at most 13 − span, on the ring at most (13 − span)/2; the stitch's window and one site more within 16 sites; the local no on runs of up to 12 sites, spans up to 9 and coefficient sums up to 20000; the free chain up to span 7 and squares of up to 16 bits. Past a size the reader is silent, and the end count still answers at each length.
- **Proof from ranks.** p and b are evidence at most, and u is none; the verdicts count p and b, and a u makes the cell Undecided unless it is Mixed or becomes Law under the condition above, while "broken for every N from", the free chain's tail, "every N decided" and the check of a law leave all three out. The first census holds no u (pinned in `SieveTests`), and no cell of the sieve is known that reaches one.
- **An element, or c.** It prints neither; the end count's door prints an element where one of its readings has one.

## Inputs from measurements

The integers can come from measurements, converted as on [the sextant's page](SEXTANT.md#inputs-from-measurements); the sieve takes coefficients only, every rate being 1. Three points.

- **The integer ceiling.** The sum of |coefficient| over the templates, plus 2 for each jump letter (a Pauli letter at rate 1 counts its |K|² = 2), may not pass 2⁴⁸ = 281474976710656 (`Theodolite.Cell.MaxInputSum`); a coefficient past the 64-bit integers is refused before that. XX at 2⁴⁸ − 2 under Z light prints the same lines as XX at 1, its name aside; one more is refused, the message's fields and windows being the templates of one letter and of more:

  ```
  XX:281474976710655 Z: the sum of |coefficient| over the fields and windows and of max(|rate|, 1)·|K|² over the jumps passes 281474976710656
  Actual value was 281474976710657.
  ```

- **Large coefficients.** The local no reads its ratios modulo a prime and is silent where the coefficients' absolute sum passes 20000; the window's equations still read conditions (i) and (ii) exactly where the window fits. A rank letter or a u of the end count can come from large coefficients ([its page](ENDCOUNT.md#inputs-from-measurements), under "Large coefficients").
- **Rates and ratios.** Every jump acts at rate 1. An answer about the pairing holds at any positive rates of the same jump letters, a rate of its own on each site included, since the dimensions of the spectrum's two ends do not change with the rates while they are positive, only the place −c of the far one ([§(f3) of F158's proof](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)); the theodolite's maps are read at the rates given, all equal here. Ratios among the coefficients count, as on the sextant's page under "Equal inputs".

## Where it comes from

The objects in full: the [Sieve](../objects/INSTRUMENTS.md#sieve) and [Stitch](../objects/INSTRUMENTS.md#stitch) sections of the instrument objects and the head comments of `compute/MirrorWorld/Sieve.cs` and `compute/MirrorWorld/Stitch.cs`. How they were built, the censuses and the residues: [The Sieve and the Stitch](../../../experiments/mirror/THE_SIEVE_AND_THE_STITCH.md). The theorems: [the complement connection](../../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) (Theorem 2, the stitch; Theorems 8, 9 and 10, ring laws), [the signed balance of the flip masks](../../../docs/proofs/PROOF_SIGNED_MASK_BALANCE.md) (F173 in [the registry](../../../docs/ANALYTICAL_FORMULAS.md#f173): Theorem D and Corollaries E2 and A′, ring laws; Corollary E1, under its own conditions the free chain's case of a character ratio), and the end count's [F158](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) on [its page](ENDCOUNT.md); the theodolite's every-N reading on [its page](THEODOLITE.md#every-n). Its tests: `compute/MirrorWorld.Tests/SieveTests.cs`, `StitchTests.cs`, and `RunModesTests.cs` for the two doors. The stitch here is MirrorWorld's reader; the second clock's stitch in the main repository's typed layer is another object. Every run mode with one line: `dotnet run --project compute/MirrorWorld -- help`.
