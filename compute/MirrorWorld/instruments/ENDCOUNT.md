# The End Count

**The question it answers.** You give it a setting written as for [the sextant](SEXTANT.md), every jump a Pauli string: a Hamiltonian in Pauli strings with integer coefficients, one-site jumps X, Y or Z and jump strings on several sites, each at a positive rate. It answers whether the spectrum of the setting's Lindblad generator L pairs, its eigenvalues counted with multiplicity unchanged under λ ↦ −λ − c, where c = 2σ is twice the sum of the rates; the centre −σ is the mean eigenvalue, Tr L / 4^N. Before it searches for any element, it counts the spectrum's two ends: the near end, the eigenvectors of L at 0, and the far end, its eigenvectors at −c itself (a mode that oscillates on the line Re λ = −c is not one of them). By [F158](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) the spectrum pairs exactly when the two ends have the same dimension, and the far end then holds an invertible operator W that commutes with H and anticommutes with every jump, so that ρ ↦ W·ρ carries L to −L† − c; the spectrum of L is closed under conjugation, so this pairs λ with −λ − c. Neither end changes with the rates while every rate is positive, only the place −c of the far one, so the count reads H and which jumps act, and no rate. Where one of its exact readings applies (the table below), the answer is exact; elsewhere it compares ranks of the commutator with H taken modulo primes, and says so, and where those ranks read the far end larger than the near one, which the true dimensions cannot be, it says that they decide nothing.

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the end count, and what they returned. compute/MirrorWorld/objects/INSTRUMENTS.md:
the EndCount section (the object's full account: its run modes, the readers past the verdict, the families swept).
compute/MirrorWorld/README.md: the EndCount line and the Run block, which lists endcount sweep, endcount 12 and endcount read; its Start here paragraph links this page.
compute/MirrorWorld/EndCount.cs: the head comment (Lemma 1 on Pauli strings, the dark and lit spans as GF(2) solution
sets, every matrix entry plus or minus one coefficient of H, the counts as upper bounds and the single strings as
exact lower bounds, the colouring, the odd word of F158 section (f5) ported from fw.odd_word_obstruction with one jump
factor by default, the rates never entering, the words fenced at the door), Verdict and its order, the exact readings
before the ranks, the upper bounds read by default at ModP's two primes first and at the ten LiftPrimes only where the
two decide nothing exactly or would read the element at a bound above 1, the grammar's element read after the lifted
readings with the lift on and at N ≤ 10 (GrammarElement, PalindromeByGrammar, its check exact, by the square and
otherwise by full rank at a prime, the element not returned where neither certifies), the reading by count holding the far end's lifted lower
bound against the near end's upper bound (Lemma 3), a certifying lifted far vector read at any bound
(CertifyingFarElement, ReadLifted), the square of one that does not certify counted at the near end (NearWithSquares),
the lifted kernels (MaxLiftColumns 1024), the span cap MaxSpanBits 16 on the
free columns, 2N less the rank of the jumps, and MaxCoefficient 2^62 on each coefficient after merging and on the
integers of a lifted vector.
compute/MirrorWorld/Program.cs: the run modes endcount N, endcount sweep and endcount f138; endcount read reads the
setting line through the conversion carrier uses and prints the demo's counts line, and the carrier modes read the
count as well. compute/MirrorWorld/Sextant.cs: EndCountReading asks the count after the closure search, with the
default word budget, and takes only exact readings; Sieve.Count in Sieve.cs and Carrier.Of in Carrier.cs read it too.
compute/MirrorWorld.Tests/EndCountTests.cs: the three-site Heisenberg family of 4,032 rows with no rank reading, and
other families read exactly row by row (ZZ and XY bonds at three sites, one undephased site at N = 3 and 4, every site
dephased against the complement connection, hopping bonds under Z up to N = 6), where the sweeps of the whole family
at N = 4 and of parts of it at N = 5 that the EndCount section of compute/MirrorWorld/objects/INSTRUMENTS.md names are the run mode's and not committed; the
canonical chain to N = 10, 32 sites under X and Z light on every site, a span of exactly 2^16 accepted and of 2^17
refused, F138's 78 rows as 72 by element and 6 by count, the router chains read by count, the readings with the
lifted kernels on bounds as ReadLifted receives them, class S of the proof for one dephased seat, whose far vector's
square is the near end's second direction, the default verdict reading the full budget's count where two primes read
the near end too large, and the rank readings
asserted with the lift off, and with it on at a smaller budget of primes in the tests of settings misread at two
primes and of every prime of a budget reading a bound too large, the random draws skipping any row whose reading is not
exact; Undecided asserted in the test of the primes reading the far end larger than the near one (with the lift off, and
at two primes on a row that breaks) and on four blocks of two sites, each of the ten primes misreading one of them, a row that pairs; the grammar's sum whose
square both of ModP's primes divide, certified by its square; a conditioned element whose square is not a multiple of the identity and which those primes cannot certify, not
returned; the grammar stopped by its node budget; a sector past MaxCoefficient not read; the verdict reading the grammar's element on the ZZ chain
of six with the fields Y, X, Z on sites 0 to 2 and X light on site 0, which the lift does not reach, held on dense matrices; a product past MaxCoefficient left to the ranks; RunModesTests
runs endcount read; SextantTests reaches the six exact readings through the decision.
docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md: section (a), H Hermitian, the jumps Hermitian and squaring to one,
every rate positive, sigma the sum of the rates; the multiset counted with multiplicity, about minus sigma; Lemma 1,
the two ends as its two spaces, for Pauli-string jumps the commutator on the dark and lit spans; Lemma 3, the far end
never larger than the near one and holding an invertible element exactly when the two dimensions agree (its blockwise
step argued, its conclusion gated); section (e), left multiplication by that element; (f1), the far end as the
non-oscillating modes at the left edge, not the fastest modes; (f2), N + 1 at both ends of the canonical chain; (f3),
the rates unseen inside the open orthant, gate 10b at a zero rate; (f5), the odd words and their sufficiency over
every word; (f11), parts that pair where no invertible far element exists. docs/ANALYTICAL_FORMULAS.md: F158 (its step
(3), Lemma 3, and what the counts decide, the multiset); F138 (b), the 78 rows with U = SWAP02 times (n.sigma) on
every site, read by endcount f138; F137, which meets F158's shortest odd word as a moment in one case.
experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md: the colouring, a letter per site lit there, any letter or I on a site
without light, commuting with H term by term, its H a sum of distinct strings, so a Pauli string in the far end; stage
E; the census and its grammar. experiments/mirror/THE_PALINDROME_WITHOUT_A_CARRIER.md: cooling, outside F158's class, no
contradiction. The typed layer: PalindromeTwoEndCountClaim (Tier1Derived, parent F1PalindromeIdentity) and two live
witnesses, PalindromeTwoEndCountWitness (inspect root twoend, L ranked on its 4^N columns up to N = 4) and
PalindromeStringSpanWitness (inspect root twoendstrings, the string spans up to N = 12 for its own families of bonds,
readings of eight of this object's nine names, all but the grammar's, its kernels lifted as this object lifts them). simulations/framework: fw.odd_word_obstruction,
three jump factors by default; f158_end_count.py, the exact sibling at small N. fw.Confirmations: nothing on F158.
docs/GLOSSARY.md: no headword for the end count, the odd word, the near or the far end, or lit; Colouring per site;
far end in two senses, one the long-lived end of a mode's lifetime, which EndCount fences. The OpenArcs registry:
mirrorworld_what_is_missing (F158 at home as EndCount), f138_converse_failures (its item (b) read by endcount f138),
f138_clause_two_sweep (colours sufficient, not necessary); nothing on pages for the instruments.
docs/CAUGHT_ERRORS.md, among the entries on the end count and its words: 2026-11-04 (lit used against its meaning),
three of 2026-11-18 (One Nucleus, Two Bases on what EndCount calls a colouring; Colour Filters of Light, a colouring
widened past the colouring page's letter per site without saying so; the theodolite's jump strings, Sieve.Count at
negative rates), two of 2026-11-25 (a z part on the dephased seat left open beside the odd word that decides it;
section (f11)), 2026-11-29 (the sextant's printed lines: an odd number of jump factors, not each jump an odd number of
times; every Pauli string of H, not every term, since entries can cancel; the jumps at nonzero rates), 2026-11-29 (a
wrapped coefficient read as Witnessed where the end count reads the odd word) and 2026-12-01 four times (this door:
the span cap and a missing @FILE passing the catch, the catch narrowed to the cap; this page: a hazard of the ranks
written as the instance that showed it, and the verdict's three weaknesses left to a landing of their own; the
verdict's hardening, 78e4b8f7: a rank hazard named by one construction that meets it, and a bound used as evidence;
and the end count's typed twin twoendstrings brought to the verdict's order) and 2026-12-02 twice (the certificates
the lifted kernels hold, read in both objects, and a default reading renamed by its two-prime stage; the twin's lift
brought to this object's ten primes, a copied anchor rule pinned only where the copy's rows reach, and a widened skip
rule keeping its narrow reason). Adjacency:
EndCount.SectorConnection and Theodolite.ReadSectors read one theorem and cite neither the other (named in
THEODOLITE.md's record); the odd word beside F117's odd power sums of the centred generator, which the sextant's odd
traces read (Hardness.OddPowerSums), their relation to the word called not worked out in EndCount's head comment;
docs/proofs/PROOF_ANTILINEAR_TRIANGLE.md, an identity on the flow for an invertible U that commutes with H and
anticommutes with every jump (an invertible element of the far end), not cited by F158;
experiments/nmr/ONE_NUCLEUS_TWO_BASES.md, The centre as a count, and F167, where this page's example with jump strings is
the sodium nucleus's jump set without the jump ZZ under a splitting, read by the same count;
docs/proofs/PROOF_ONE_DEPHASED_SEAT.md, the proposition on the triangle's palindromic locus at N = 3 (live at inspect
root trianglelocus), which decides this page's chain of three exactly, and, in its section on the triangle with a
planar field on d, class S, whose near end outside A holds 1 and 1_d ⊗ P_s; section (f11) of F158's proof puts the range
projector of a singular Hermitian far element at the near end (its step 1) and names S's near end, and there the far
element's square is a positive multiple of that projector, the square NearWithSquares counts; the colouring page's frame
theorem (Beyond the colouring: the same string in another frame), whose proof squares a Hermitian far element into
the near end (K² ∈ 𝒩), the same step; EndCount's Invertible, an exact
one-sided test of invertibility (full rank modulo a prime) that GrammarElement asks where its element's square is
not a multiple of the identity, beside the lifted far element, which is read by its square only (an invertible far vector can square to an operator that is not a multiple of the identity,
as XYY + YXY + YYX does on the Heisenberg chain of three under Z light on every site), and
experiments/mirror/THE_PAIRING_CONDITION.md, which decides invertibility inside the far end by random draws, a route the
count does not take; section (g) of F158's proof, a prime inflating
both ends at once (the proof's three-prime blocks reduce that residue), which a test's scaled setting constructs at
two primes, where its congruent setting inflates the far end alone; F165 and F169, which the F158 entry names, the
first read by ComplementConnection; the ledger entry of 2026-10-16, a left multiplication remembered as a right one.
For the bounds: Lemma 3's inequality is a check in simulations/f138_rank_criterion.py (gate 6, on 3,600 rows), and in
compute/ and simulations/ a minimum of the far and near counts is taken by this object and by the live witness
twoendstrings alone, the witness reading its upper bounds at two primes and its readings in this object's order without
the grammar, with
Lemma 3 in the same two places; twoend ranks L at two primes, and f158_end_count.py names an element whatever the far
dimension, the verdict one only where neither a colouring nor, at a bound above 1, the count comes first. Copies of the primes the verdict's hardening (78e4b8f7) touched, beside the EndCount section of objects/INSTRUMENTS.md and two
sentences of F158's proof:
ModP.cs's head comment and the ModP section of objects/BASE.md (one prime list, which EndCount's ten extend), and the gates of
docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, which hold the local system's two primes against the end
count's counts. The ten are derived once more, by the same rule, as LiftPrimes in the twin twoendstrings
(PalindromeStringSpanWitness), whose tests pin the list.
The outputs below are real runs, made on 2026-12-01, the one at the lifted vectors' bound on 2026-12-03, the grammar's on
2026-12-21.
-->

## What goes in

One line, `N BONDS RATES [JUMP [STRINGS]]`, after `dotnet run --project compute/MirrorWorld -- endcount read`, run from the repository root. It is [the sextant's line](SEXTANT.md#what-goes-in), whose jump kinds this door narrows to the Pauli letters, as `carrier` does, which reads the line the same way on up to ten sites:

- `N`, the number of sites, 1 to 32.
- `BONDS`, terms `TEMPLATE:COEFFICIENT` joined by commas. Each template sits on every window of the open chain: one letter is a field on every site, and a template of N letters is that one string: at N = 3, `ZII:1` is a field on site 0 alone and `ZI:1` a field on sites 0 and 1, and a ring's wrap bond goes in as a template of N letters, such as `XIIX:1` at N = 4.
- `RATES`, one entry per site, site 0 first: one integer per jump kind, joined by `/` in the order of `JUMP`, and 0 where a site has no jump of that kind. A rate of 0 removes its jump; a positive rate enters only as being there; a negative rate is refused.
- `JUMP`, `X`, `Y` or `Z`, or several joined by `+`, each kind once, each acting on every site where its rate is not 0. Left out, it is `Z`. `loss` and `gain`, which the sextant's line takes, are refused here at any rate. F158 holds for jumps that are Hermitian and square to the identity, a tilted axis n·σ at a unit direction among them; the count reads it on spans of Pauli strings, which needs every jump to send every Pauli string to plus or minus itself, as Pauli strings do (the second corollary to F158's Lemma 1).
- `STRINGS`, jump strings `TEMPLATE:RATE` joined by commas: Pauli strings other than the identity, placed like the bonds, each window a jump of its own; a template of one letter is a one-site jump on every site. `JUMP` comes before it, so a line with jump strings alone writes its rates as 0.

The generator is the sextant's, L(ρ) = −i[H, ρ] + Σ r·(KρK − ρ) over the jumps K at their rates r (ħ = 1), with H the sum of the `BONDS` terms as products of Pauli matrices and Z|0⟩ = |0⟩. `Z` at rate r is dephasing along Z, which these pages call Z light, and damps a coherence at 2r; c, printed, is twice the summed rates.

Each end is counted on a span of strings: the dark span, the strings that commute with every jump, holds 2^k of them, and the lit span, those that anticommute with every jump, as many or none, where k = 2N − m and m is the rank of the jumps (the largest number of them none of which is, up to a phase, a product of some of the others). A span past 2^16 strings is refused (`EndCount.MaxSpanBits`): one letter on every site gives k = N, so up to 16 sites; one jump in all gives k = 2N − 1, so up to eight; X and Z on every site give k = 0.

Several settings at once: `@FILE`, as on the sextant's line. A line the count refuses goes to the error stream with the exit code 2, and the lines after it are still read; a file that cannot be read is refused the same way.

## What comes out

The setting, two lines, and for four of the readings a third:

```
3 XX:1,YY:1,ZZ:1 1,1,1 Z
  jumps ZII, IZI, IIZ (c = 6): 8 dark strings, 8 lit strings
  near 4, far 4 (upper bounds; exact lower bounds 2, 2 from single strings, 4, 4 with the lifted kernels); PalindromeByColour (exact)
  colourings: XXX, YYY
```

- **The jumps**, as the Pauli strings the count takes (`jump` where there is one), the one-site jumps site by site and then the jump strings, with c, and the sizes of the two spans. Conjugation by a jump sends every Pauli string to plus or minus itself, so the near end lies in the span of the dark strings and the far end in that of the lit ones, each the kernel of the commutator with H on its span (the second corollary to [F158's Lemma 1](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)). There can be no lit string at all, and then the far end is empty. Dark and lit name strings here, and the far end is the spectrum's end at −c, not the glossary's far end of a mode's lifetime, where a dark mode lasts longest.
- **The counts**: near, the dimension of the near end, and far, that of the far end. First upper bounds, ranks taken modulo ten primes, 998244353, 1004535809 and the eight primes just below the first, the smallest count kept (a rank modulo a prime can only drop, so a count read there can only rise); then two exact lower bounds, from single strings (a dark or lit string that commutes with every Pauli string of H is an eigenvector on its own) and with the lifted kernels (a basis of each kernel read at the primes and carried to the integers by rational reconstruction over up to ten of them, each vector kept only where its integers, taken coprime, stay within the integer ceiling (under "Inputs from measurements") and it commutes with H exactly, and at the near end at least 2 where a kept far vector squares to an operator that is not a multiple of the identity, since the square of an element of the far end lies in the near end, there beside the identity; a span past 1024 strings is not lifted, so readings 4 and 5 below need a span of at most 1024). Then the reading, and whether it is exact, a rank reading, or one where the ranks decide nothing.
- **The certificate**, for four readings: the colourings, up to eight of them, for PalindromeByColour; the odd word and its trace for BrokenByWord; a far element W and its square for PalindromeByElement; the grammar's element W, its kind, and its square, or that its matrix has full rank modulo a prime, for PalindromeByGrammar.

The readings, in the order the count tries them (`EndCount.Verdict`); the first that applies is the reading, except that where the smaller of the two upper bounds is not 1, reading 4 is tried after reading 5. By [F158's Lemma 3](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) the far end is never the larger of the two, so the near end's upper bound bounds the far end too: reading 5 asks the far end's lower bound with the lifted kernel to meet the near end's upper bound, which pins both ends to that number. The vector W of reading 4 is an invertible element of the far end whatever the bounds read; where the smaller of the two bounds is 1, the far end is the multiples of W. Reading 6 reads no bound: the grammar of anticommuting sums ([the colouring page](../../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md), under "The grammar, in the end count") builds an element of the far end from the row's terms and checks it, which reaches rows whose spans the lift does not. It builds one of three kinds: a sum, a combination of a maximal set of pairwise anticommuting lit strings that commutes with H; a product, one element per component where H splits into parts on disjoint sites; or a conditioned element, built sector by sector over the letter of a site no jump acts on that every term of H carries there or leaves out. It is asked on up to ten sites, the sum among at most 256 lit strings, its search over sets of anticommuting strings stops after 2,000,000 steps on one row, a sector whose merged coefficients pass the ceiling is not read, and an element whose integers pass the ceiling is not kept; where it returns nothing, the ranks read the row. The ranks compare the two bounds as the primes read them, a rank reading where they agree or the far one is the smaller, Undecided where it is the larger:

| | reading | when | it says |
|---|---|---|---|
| 1 | PalindromeByColour | some lit string commutes with every Pauli string of H, a colouring | pairs, exact |
| 2 | BrokenByWord | the trace of one of the words H^k·A, k up to 4 and A a jump, is not zero | does not pair, exact |
| 3 | BrokenByCount | the far end's upper bound lies below a lower bound of the near end's | does not pair, exact |
| 4 | PalindromeByElement | a lifted far vector W is lit, commutes with H and squares to a nonzero multiple of the identity | pairs, exact |
| 5 | PalindromeByCount | the far end's lower bound with the lifted kernel meets the near end's upper bound | pairs, exact |
| 6 | PalindromeByGrammar | the grammar's element W is lit, commutes with H and is invertible: W·W a nonzero multiple of the identity, or its matrix of full rank modulo a prime | pairs, exact |
| 7 | BrokenByRank | the far end's upper bound lies below the near end's | evidence that it does not pair |
| 8 | PalindromeByRank | the two upper bounds agree | evidence that it pairs |
| 9 | Undecided | the far end's upper bound lies above the near end's | nothing: Lemma 3 rules that out for the true dimensions, so every prime the verdict read misread the far end, and the ranks decide nothing |

A colouring G is an invertible element of the far end, so ρ ↦ G·ρ carries L to −L† − c; so does W. A palindrome read by count names no element, though by F158's Lemma 3 the far end then holds an invertible one. Under one-site jumps the colourings are those of [the palindrome as a colouring](../../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md#the-colouring), a letter on each site that anticommutes with every jump there, any letter or I on a site without one, commuting with every Pauli string of H; with jump strings, lit means anticommuting with each jump as a whole string, which a string can do while one of its letters commutes with the jump's letter on that site (an example below). Where the spectrum pairs, every word in H and the jumps (a product of them in any order) with an odd number of jump factors is traceless, since an invertible element of the far end commutes with H and anticommutes with every jump ([§(f5) of F158's proof](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)); a nonzero trace, exact over the Gaussian integers, is a no at every positive rate. The count reads the words H^k·A for k up to 4 and every jump A, one jump factor each. Over every word the condition is also sufficient; a finite budget decides only where it fires. The rank readings are evidence at most (under "Inputs from measurements", the point on large coefficients).

## One call

```
dotnet run --project compute/MirrorWorld -- endcount read 3 XX:1,YY:1,ZZ:1 1,1,1 Z
```

prints the four lines above. The Heisenberg chain of three sites under Z light, dephasing along Z, at rate 1 on every site. The dark strings are the eight made of I and Z, the lit ones the eight made of X and Y. Each end has dimension 4, F158's N + 1 for this chain under Z light on every site. The single strings find two at each end, the identity and ZZZ at the near end and XXX and YYY at the far end, and the lifted kernels all four. XXX and YYY are colourings, so the spectrum pairs about −3, and ρ ↦ XXX·ρ carries L to −L† − 6, the answer the sextant prints for this setting ([its page](SEXTANT.md#one-call)).

The other exact readings, each a real run:

```
2 XX:1,YY:1,ZZ:1,Z:-5 1,1 Z
  jumps ZI, IZ (c = 4): 4 dark strings, 4 lit strings
  near 3, far 1 (upper bounds; exact lower bounds 2, 0 from single strings, 3, 1 with the lifted kernels); BrokenByWord (exact)
  odd word: Tr(H·ZI) = -20
2 XX:1,YY:1,ZZ:1 1/1/1,1/1/1 X+Y+Z
  jumps XI, YI, ZI, IX, IY, IZ (c = 12): 1 dark string, 0 lit strings
  near 1, far 0 (upper bounds; exact lower bounds 1, 0 from single strings, 1, 0 with the lifted kernels); BrokenByCount (exact)
3 XX:1,YY:1,ZZ:1,XII:1,IIY:1 0,1,0 Z
  jump IZI (c = 2): 32 dark strings, 32 lit strings
  near 1, far 1 (upper bounds; exact lower bounds 1, 0 from single strings, 1, 1 with the lifted kernels); PalindromeByElement (exact)
  far element: W = IXI + YXX + YYX + IYI + XYY - ZYZ - ZXZ + XXY, W·W = 8·I
4 XZX:1,XZY:1,YZX:1 1,1,1,1 Z
  jumps ZIII, IZII, IIZI, IIIZ (c = 8): 16 dark strings, 16 lit strings
  near 4, far 4 (upper bounds; exact lower bounds 4, 0 from single strings, 4, 4 with the lifted kernels); PalindromeByCount (exact)
6 ZZ:10,YIIIII:3,IXIIII:3,IIZIII:3 1,0,0,0,0,0 X
  jump XIIIII (c = 2): 2048 dark strings, 2048 lit strings
  near 40, far 40 (upper bounds; exact lower bounds 16, 0 from single strings, 16, 0 with the lifted kernels); PalindromeByGrammar (exact)
  grammar element (conditioned): W = 100ZIIIII + 9YXZIII + 30YZIIII, W·W = 10981·I
```

A Heisenberg pair with the field −5 along Z on both sites: the first odd word with a nonzero trace in the count's order, H times the jump on site 0, has the trace 2²·(−5), the field's coefficient on a site with Z light ([F158, §(f5)](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)). The decay rates alone, the real parts, still pair here, as that section notes for Heisenberg under a uniform field; the count answers for the complex spectrum. A field along a site's own jump letter breaks the pairing so, by the same word, which makes the answer depend on the frame H is written in ([the sextant's page](SEXTANT.md#inputs-from-measurements), under "Frequencies"). The pair under X, Y and Z light on both sites: only the identity commutes with all six jumps, and no string anticommutes with them all, so the far end is empty. The Heisenberg chain of three sites with Z light on the middle site and the fields X on site 0 and Y on site 2: one eigenvector at each end, the far one W, eight strings found and checked exactly, the element the sextant prints for this setting ([its page](SEXTANT.md#inputs-from-measurements), under "Equal inputs"). The golden window's chain, the terms XZX + XZY + YZX on every three neighbouring sites of the open chain under Z light: no Pauli string is a colouring, and four vectors lifted and checked at each end meet the upper bounds; the far end's four meet the near end's upper bound, so the count decides and prints no element. [The golden router](../../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md) (F116) holds one, the operator its map makes of the identity, a product over the sites of a = φ·X + Y and b = X − φ·Y in the rhythm a, a, b, b down the chain, φ the golden ratio; each factor squares to (1 + φ²) times the identity, so the column is invertible, and it is no integer sum of strings (the tests check its two integer parts, lit and commuting with H). The colouring page reads it as a colouring with colours on a circle ([colours on the circle](../../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md#colours-on-the-circle-the-golden-router)), letters n·σ that are not Pauli letters; the count looks for colourings among the Pauli strings only. The ZZ chain of six sites at bonds 10, with the fields Y, X and Z of 3 on sites 0, 1 and 2 and X light on site 0 (the full-length templates place each field once): each span holds 2048 strings, past what the lift takes, so nothing is lifted and both upper bounds read 40, which the ranks would read as a pairing. The grammar, which skips its sum stage past 256 lit strings, builds W as a conditioned element; W is three lit strings that anticommute in pairs, so W·W = (100² + 9² + 30²)·I. On the letter cube W commutes with H by two cancellations: the field Y on site 0 acting on 100·Z₀ and the bond Z₀Z₁ acting on 30·Y₀Z₁ both land on X₀, with 3·100 = 10·30, and the field X on site 1 acting on 30·Y₀Z₁ and the bond Z₁Z₂ acting on 9·Y₀X₁Z₂ both land on Y₀Y₁, with 3·30 = 10·9; every other term of H commutes with all three strings. An element, exact, where the lift reaches nothing.

Jump strings go in as on the sextant's line. H = ZZ with X light at rate 7 and Y light at rate 11 on site 0 and the jump strings ZX and ZY at the rates 3 and 5, and the same without the strings:

```
2 ZZ:1 7/11,0/0 X+Y ZX:3,ZY:5
  jumps XI, YI, ZX, ZY (c = 52): 1 dark string, 1 lit string
  near 1, far 1 (upper bounds; exact lower bounds 1, 1 from single strings, 1, 1 with the lifted kernels); PalindromeByColour (exact)
  colourings: ZZ
2 ZZ:1 7/11,0/0 X+Y
  jumps XI, YI (c = 36): 4 dark strings, 4 lit strings
  near 2, far 2 (upper bounds; exact lower bounds 2, 2 from single strings, 2, 2 with the lifted kernels); PalindromeByColour (exact)
  colourings: ZI, ZZ
```

ZZ anticommutes with ZX and with ZY as whole strings, though its letter Z on site 0 commutes with theirs; without the strings ZI is a colouring too.

## Other doors

- `sextant decide` asks the count as its fourth reader, on up to six sites, and prints its exact readings in words, no rank reading and no undecided one; it asks the search over the closure first, so where that finds an element, the count is not asked ([the sextant's page](SEXTANT.md#who-decides-in-this-order)).
- `carrier` reads the same line on up to ten sites, refusing what this door refuses, among it a span past 2^16 strings (under "What goes in") and a coefficient past the integer ceiling (under "Inputs from measurements"), and prints the two upper bounds and, where both are 1 and the far element is read, that element, the carrier, with its heights and points on the letter cube, its turns and its sheets.
- `endcount N`, N from 3 to 16, 10 when left out, reads the Heisenberg chain under Z light on every site at N, the same chain with a field along Z on site 0, stage E of the colouring page (an element that is a sum of two strings), the golden router's chain (on at most eight sites) and a pair with one site under X, Y and Z light.
- `endcount sweep [N] [TOPOLOGY] [OUT.csv] [OPTIONS]` reads, by default on Heisenberg bonds, every pattern of one dephasing letter or none and one field letter or none per site with at least one site dephased, on a chain, ring, star or complete graph, one CSV row each, and `endcount f138 M0 M1 M2 [OUT.csv] [chain | complete]` F138's grid on three sites at three field magnitudes; the sweep's options (`dephased`, `free=k`, `bonds=`, `weight=`, `mags=`) are in the README's Run block.
- `sieve` asks the count last, at each N its other readers leave, and prints P or B for an exact reading, p or b for a rank reading and u where the ranks decide nothing ([the sieve](SIEVE.md)).
- From code: `CheckElement` for an element found elsewhere, `Word` with up to three jump factors, as `fw.odd_word_obstruction` reads by default, `GrammarElement`, the grammar's element with its kind, which reading 6 reads, and readers past the verdict (`SymmetryElement`, `CliffordSymmetry`, `ComplementConnection` for F165, `SectorConnection`, `ChargeSectors`, `LocalSystem`), each with its conditions in the comments of `compute/MirrorWorld/EndCount.cs`.

## What it cannot do

- **Other jumps.** Only Pauli strings: no loss or gain, no light along a tilted axis n·σ, no other jump on several sites, the dephasing of a field the sites share among them (its jumps Σ_k b_k·Z_k lie outside F158, by its §(h), and the jump string ZZ is another channel); the sextant reads some of these by other readers, and cooling and heating at one rate r are X and Y light at r/2 each ([the sextant's page](SEXTANT.md#inputs-from-measurements), under "Loss or gain").
- **A negative rate.** It is refused. A rate of 0 is no refusal but another setting, with its jump gone (the sextant's page, under "A zero rate is another setting"), and a setting with no jump left is refused, where the sextant witnesses it with c = 0.
- **A part.** A spectrum that pairs only in part reads as not pairing ([§(f11) of F158's proof](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)).
- **An element, every time.** A palindrome read by count, or by the ranks, comes without one.
- **Every invertible element.** A lifted far vector qualifies as an element only where it squares to a nonzero multiple of the identity; the grammar's element, reading 6, is built invertible and checked by its square or by full rank modulo a prime, and one that neither shows is not read, as on the three-site row of the tests whose conditioned element squares to Π₊·P + Π₋·5, with P = 998244353·1004535809 the product of the first two of the ten primes and Π± the projectors onto Z = ±1 on site 2, nonzero on each sector and so invertible, while both primes divide its determinant (that row pairs by the count). A lifted vector that is invertible with another square is not read as one, nor is an invertible combination of lifted vectors: on the Heisenberg chain of three under Z light on every site, XYY + YXY + YYX lies in the far end with determinant 9 and a square that is not a multiple of the identity (that row pairs by its colourings XXX and YYY). [The pairing condition](../../../experiments/mirror/THE_PAIRING_CONDITION.md) decides invertibility inside a subspace by random draws; the count does not.
- **Proof from ranks.** PalindromeByRank and BrokenByRank are evidence at most, and Undecided is none. Four blocks of two sites side by side, each the pair x·XX + 2·ZX + b·YX − ZZ under Z light on its first site, with x and b chosen so that each of the ten primes misreads one block, pair exactly, every block read by its element (the row's spans of 4096 strings pass the lift's 1024, and the grammar's product passes the integer ceiling, so no exact reading applies to the row), yet every prime reads the far end at 2 or more and the primes ≡ 1 mod 4 the near end at 1, so the upper bounds are (1, 2), and the row reads Undecided; the same bounds come back at two primes on a pair that breaks (the pair x = 938286716, b = 349843161 with the product of the first two primes times XY added), so they say nothing either way (`A_Far_Bound_Above_The_Near_One_Is_Undecided` and, for the pair that breaks, `Where_The_Primes_Read_The_Far_End_Larger_Lemma_3_Holds_It_At_The_Near_Bound` in the tests).
- **Eigenvalues, and the real parts alone.** It computes no eigenvalue, and every answer is about the complex spectrum.
- **How far from pairing.** A no gives no distance: it says nothing about how near the spectrum comes to pairing.
- **Every N.** Every answer holds at the N asked; for a cell of templates under Pauli-letter jumps on every site, at every length as far as its readers reach, [the sieve](SIEVE.md).

## Inputs from measurements

The integers can come from measurements, converted as on [the sextant's page](SEXTANT.md#inputs-from-measurements), which also holds its notes on rounding. Of its conversions this door takes those that give Pauli letters, cooling and heating only at infinite temperature, where they are X and Y light (the sextant's page, under "Loss or gain", which also says what Z light beside them does); at a finite temperature the sextant reads them. Three points.

- **Rates.** While every rate is positive, only which jumps act enters ([§(f3) of F158's proof](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)), so a rate can be rounded freely, but not to zero. That is no robustness: which rates are zero decides, a channel the model leaves out is a jump at rate zero, and a rate whose error bar holds zero is two settings to ask (the sextant's page, under "A zero rate is another setting").
- **The integer ceiling.** Each coefficient of H, after the terms on one string are summed, may not pass 2⁶² = 4611686018427387904 (`EndCount.MaxCoefficient`), here and at `carrier`:

  ```
  2 XX:3000000000000000000,XX:2000000000000000000 1,1 Z: |coefficient| exceeds 4611686018427387904 (Parameter 'terms')
  Actual value was 5000000000000000000. (endcount read N BONDS RATES [JUMP [STRINGS]], e.g. endcount read 3 XX:1,YY:1,ZZ:1 1,1,1 Z)
  ```

  There is no input sum to bound, since no rate enters, and a rate as large as the 64-bit integers allow is read like any other. The same bound holds the integers of a lifted kernel vector at either end, taken coprime: a vector past it is not kept and adds nothing to its end's lower bound, so a row whose H lies far below the ceiling can still be left to the ranks, and `carrier` then reads no carrier. The grammar's element is held to the same bound: one whose integers pass it is not kept, which can leave the row to the ranks, as on three copies side by side of the two-site row x·XX + 2·ZX + b·YX − ZZ under Z light on its first site, x = 938286716 and b = 349843161 (`A_Product_Past_The_Coefficient_Bound_Leaves_The_Row_To_The_Ranks` in the tests) (the triangle below is left to the ranks by the lift's bound alone: its far element is no element the grammar builds). The triangle of Heisenberg bonds with Z light on site 0, the fields X on site 1 and Y on site 2 of one size, and the bonds p(p + q) from site 0 to site 1, q(p + q) from site 0 to site 2 and −pq from site 1 to site 2, with p, q and p + q not zero, lies on the reciprocal locus of [the proof for one dephased seat](../../../docs/proofs/PROOF_ONE_DEPHASED_SEAT.md), where it pairs. Its far element is that proof's W(s, t) at s = p(p + q) and t = q(p + q), divided by (p + q)³: eight strings with the integers p³ and q³ once each and p²q and pq² three times each, up to sign, which for coprime p and q is the vector the doors print. At p = 1, q = 2 and at p = 2²⁰ + 1, q = 2²⁰ − 1 both doors read it, near 2⁶⁰ at the second; at p = 2²¹ − 1, q = 2²¹ − 3, where no coefficient of H reaches 2⁴³ and the four integers all lie between 2⁶² and 2⁶³, the count reads the row by rank:

  ```
  3 XXI:8796080439300,YYI:8796080439300,ZZI:8796080439300,XIX:8796072050700,YIY:8796072050700,ZIZ:8796072050700,IXX:-4398038122499,IYY:-4398038122499,IZZ:-4398038122499,IXI:1,IIY:1 1,0,0 Z
    jump ZII (c = 2): 32 dark strings, 32 lit strings
    near 1, far 1 (upper bounds; exact lower bounds 1, 0 from single strings, 1, 0 with the lifted kernels); PalindromeByRank (a rank reading)
  ```

- **Large coefficients.** The upper bounds are nullities read modulo ten primes. A nullity modulo a prime exceeds the rational one exactly where the prime divides every minor of the commutator's matrix of the size of its rational rank, a polynomial condition on the coefficients of H, met in the example below near the primes' size; the count does not check which coefficients are small enough to rule it out. The Heisenberg chain of three with Z light in the middle and the fields X 1001390081 on site 0 and Y 3145728 on site 2, whose difference is the first prime and whose sum the second: its far end is empty, yet each of those two primes reads one vector there; the third reads none, and the count reads the chain broken, exactly:

  ```
  3 XX:1,YY:1,ZZ:1,XII:1001390081,IIY:3145728 0,1,0 Z
    jump IZI (c = 2): 32 dark strings, 32 lit strings
    near 1, far 0 (upper bounds; exact lower bounds 1, 0 from single strings, 1, 0 with the lifted kernels); BrokenByCount (exact)
  ```

  Several primes can read a bound too large on one input, the first three at fields near 5·10¹⁷ on the same chain (both in `EndCountTests`), so a rank reading stays evidence at most, however many primes it rests on. No prime makes an exact reading wrong: its lower bounds are vectors checked exactly, and its upper bounds stay upper bounds at every prime. Where a rank reading or Undecided comes back, `end_count(n, h_terms, jumps)` in `simulations/framework/diagnostics/f158_end_count.py`, H given as a map from full strings to coefficients and the jumps as full strings, counts both ends exactly, by ranks over the Gaussian rationals, at small N.

Ratios among the coefficients of H count, as on the sextant's page under "Equal inputs": the chain of three above pairs with the fields 1 and 1 and not with 1 and 2, by the proposition on the triangle's palindromic locus at N = 3 in [the proof for one dephased seat](../../../docs/proofs/PROOF_ONE_DEPHASED_SEAT.md).

## Where it comes from

The object in full: [its section of the instrument objects](../objects/INSTRUMENTS.md#endcount), and the head comment of `compute/MirrorWorld/EndCount.cs`. The theorem: [the two-end count](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) (F158 in [the registry](../../../docs/ANALYTICAL_FORMULAS.md#f158)), and its string face, [the palindrome as a colouring](../../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md). Its tests: `compute/MirrorWorld.Tests/EndCountTests.cs`. In the main repository's typed layer, `dotnet run --project compute/RCPsiSquared.Cli -- inspect --root twoend` ranks L itself on its 4^N columns up to N = 4, and `inspect --root twoendstrings` counts on the string spans as here, for its own families of bonds, its upper bounds read at two primes and its kernels lifted as here. Every run mode with one line: `dotnet run --project compute/MirrorWorld -- help`.
