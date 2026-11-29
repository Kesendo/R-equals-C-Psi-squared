# The Sextant

**The question it answers.** You give it a setting: a Hamiltonian in Pauli strings, jumps on single sites, integer coefficients and rates, one to six sites. It answers whether the spectrum of the setting's Lindblad generator L pairs, that is, whether its eigenvalues, counted with multiplicity, are unchanged under λ ↦ −λ − c, and it names the reader, one of the eight tests below, that decided. A pairing can only be centred at the mean eigenvalue, −c/2 = Tr L / 4^N, so the setting fixes c.

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the sextant, and what they returned. compute/MirrorWorld/README.md:
the Sextant row of the table (about 8,600 characters, the object's full account) and the Run block, which lists
sextant decide with two examples; no page of its own. CLAUDE.md: the Sextant paragraph of the MirrorWorld section,
the source of the reader order below, checked line by line against Sextant.Decide in compute/MirrorWorld/Sextant.cs
and its header comment. compute/MirrorWorld.Tests/SextantTests.cs: the setting that ends SymmetricModP (the "unseen"
chain, written here as one line). compute/MirrorWorld.Tests/TheodoliteTests.cs, the sodium block: the nucleus enters
the theodolite through Theodolite.Setting.Of with jump strings and the end count through Sieve.Count of that
setting; one nucleus's map S is read by Theodolite.Read on the setting without the ZZ jump, the two-nucleus chain
between the setting and its twin with the J0 rates reversed (ReadBetween), and with the ZZ jump and a splitting
nothing pairs. The rule for one centre is that of experiments/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md, its theorem and, with
the dynamic frequency shift, its moved exceptions; this is the second limit below. docs/THE_ONE_SQUARE.md section 9:
the moves the search asks. docs/GLOSSARY.md: entries for the letter cube and the blind seat, none for the sextant. The
OpenArcs registry: no arc on pages for the instruments; nearest stranger_door (retired 2026-06-29, the house dialect
without a doormat, its doors in the Cli) and mirrorworld_what_is_missing (open, the extension backlog). Adjacency:
experiments/THE_SIEVE_AND_THE_STITCH.md, How to run them, is the nearest page that tells how to run an instrument, and
experiments/THE_CUBE_SITE_BY_SITE.md, The instrument, describes the theodolite without a call; neither cites this
object's decision as an entry. The outputs below are real runs, made on 2026-11-29.
-->

## What goes in

One line, `N BONDS RATES [JUMP]`, after `dotnet run --project compute/MirrorWorld -- sextant decide`:

- `N`, the number of sites, 1 to 6.
- `BONDS`, terms `TEMPLATE:COEFFICIENT` joined by commas. Each template sits on every window of the open chain: one letter is a field on every site, a template of N letters is that one string. At N = 3, `XXI:1,IXX:1,XIX:1` is a triangle and `ZII:1` a field on site 0 alone.
- `RATES`, one entry per site, site 0 first. With several kinds of jump, one integer per kind joined by `/`, in the order of `JUMP`, and 0 where a site has no jump of that kind.
- `JUMP`, one of `loss`, `gain`, `X`, `Y`, `Z`, or several joined by `+`. Each acts on every site where its rate is not 0. Left out, it is `loss`.

The generator is L(ρ) = −i[H, ρ] + Σ r·(KρK† − ½{K†K, ρ}), summed over the jumps K at their rates r, with H the sum of the BONDS terms as products of Pauli matrices (ħ = 1, so a bond J·S·S between two spins ½ enters as XX, YY and ZZ at J/4) and Z|0⟩ = |0⟩. `Z` at rate r is then r·(ZρZ − ρ), dephasing along Z, which this page also calls Z light; `loss` is K = |0⟩⟨1| and `gain` is K = |1⟩⟨0|.

Several settings at once: `@FILE`, one line each, `#` for a comment line. In PowerShell, quote it: `'@settings.txt'`.

## What comes out

The setting, then one of four answers and its detail.

- **Witnessed**, exact: an invertible element S carries L to −L† − c or to −L − c (the search of row 3 below names the two relations Reflection and PiReflection). Either pairs the spectrum about −c/2. For −L† − c the partner of λ is −λ̄ − c; L keeps Hermiticity, so its spectrum is closed under conjugation, and −λ − c is then an eigenvalue of the same multiplicity. The detail names the element or the reader that found it, and c.
- **Obstructed**, exact: the spectrum does not pair, so no element of any kind exists. The detail names why: F158's end count (its count or an odd word), F169's colour law, or an odd power of M = L + c/2, the generator centred at its mean, whose trace is not zero.
- **SymmetricModP**, evidence that the spectrum pairs, not proof: every odd trace of M up to the dimension 4^N vanishes modulo two primes, where the integers could be multiples of both, and no reader found an element. A pairing need not have an element when L has Jordan blocks; where L is diagonalizable and the spectrum does pair, an element exists that none of the readers found.
- **Open**, no answer: from five sites on the traces are read only up to the 64th power, none of them obstructs, and no reader found an element.

## One call

```
dotnet run --project compute/MirrorWorld -- sextant decide 3 XX:1,YY:1,ZZ:1 1,1,1 Z
3 XX:1,YY:1,ZZ:1 1,1,1 Z  ->  Witnessed: Reflection: I -> X, X -> I, Y -> iZ, Z -> -iY (c = 6)
```

The Heisenberg chain of three sites, each site under Z light at rate 1. The detail gives the element letter by letter: it multiplies every site by X from the left, ρ ↦ X⊗X⊗X·ρ, and carries L to −L† − 6. So every eigenvalue λ has the partner −λ − 6, and the spectrum pairs about −3.

The other answers, each a real line:

```
3 XX:1,XY:2,ZZ:1 1,2,1 loss  ->  Witnessed: the theodolite: after the sites are relabelled l -> [2, 1, 0], a sandwich A·rho·B carries L to -L^dagger - c, kinds [aa aa aa] (d diagonal, a anti-diagonal; outside the closure; c = 4)
2 XX:1,YY:1,ZZ:1 1/1/1,1/1/1 X+Y+Z  ->  Obstructed: F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 12)
4 XX:1,YY:1,ZZ:2,X:1 1,0,0,0 loss  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
2 YZ:1,Z:-3 1/0,0/3 X+gain  ->  SymmetricModP: every odd trace up to m = 16 vanishes modulo two primes (evidence, not proof); no element of the closure reflects
```

A chain under loss whose element lies outside the closure, found after the sites are turned end to end. Two sites, each under X, Y and Z light at once, which F158's count rules out. A chain with a field along X on every site and loss on its first site, ruled out by the third power of M. And a setting where the traces see nothing and no reader finds an element.

## Who decides, in this order

| | reader | asked when | it can say |
|---|---|---|---|
| 1 | none needed | there are no jumps | yes, c = 0 |
| 2 | the fifth trace off the triangles ([F137](../../../docs/ANALYTICAL_FORMULAS.md#f137)) | only loss and gain, on bonds a·(XX + YY) + b·(XY − YX) + Δ·ZZ, no fields | no, when it is not zero |
| 3 | the search over the letter cube's one-site closure (192 maps of one site, up to a phase), the same map on every site | always | yes |
| 4 | the end count ([F158](../../../docs/ANALYTICAL_FORMULAS.md#f158)) | every jump at a nonzero rate is a Pauli letter at a positive rate | yes or no, where its verdict is exact |
| 5 | a colour on the circle | every jump at a nonzero rate lies along an integer axis n·σ, at a positive rate | yes |
| 6 | the colour law ([F169](../../../docs/ANALYTICAL_FORMULAS.md#f169)) | Heisenberg bonds and fields on a connected graph, every site under exactly one jump, along an integer axis n·σ at a positive rate | yes or no |
| 7 | the theodolite's sandwich A·ρ·B or A·ρᵀ·B, its one-site factors diagonal or anti-diagonal, read site by site; asked in four ways one after the other: site-local, after a relabelling of the sites that keeps the supports of H's terms on two or more sites, in a frame turning one of X, Y or Z onto Z on each site, and conditioned on the bits of unwatched sites where H uses exactly one letter other than I, that letter turned onto Z, this last also in turned frames of the other sites; the conditions under which each reads are in [the theodolite's source](../Theodolite.cs), its head comment first | always | yes |
| 8 | the odd traces of M = L + c/2, modulo two primes | always | no; all zero leaves SymmetricModP or Open |

A site is watched when it has a jump.

## What it cannot do

- **Jumps on several sites.** A jump that is a string on two or more sites, such as ZZ, ZX or ZY, goes in neither through the line nor through `Sextant.Setting`. The sodium nucleus has such jumps. From code, the theodolite takes it through `Theodolite.Setting.Of` with jump strings, and the end count through its own constructor, which takes any Pauli strings as jumps; its count needs every rate positive and does not use their size.
- **Two centres, or a part.** It asks whether the whole spectrum pairs about one centre. A spectrum that pairs only within invariant sectors, about different centres, or [only in part](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md), reads as not pairing. The sodium nucleus is such a spectrum: under its quadrupolar relaxation, with any splitting and offset, it pairs within two sectors about two centres 3J₀ apart ([the two mirrors](../../../experiments/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-two-mirrors)), and its whole spectrum has one centre only in the cases [its page lists](../../../experiments/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#when-the-whole-spectrum-has-one-centre).
- **Every N.** Every answer holds at the N asked. For a family of cells, a bond template read at every length, the [sieve](../../../experiments/THE_SIEVE_AND_THE_STITCH.md).
- **Eigenvalues.** It computes none. A yes says that the spectrum pairs and that an element exists, not what the eigenvalues are.
- **The real parts alone.** Every answer is about the complex spectrum. Whether the real parts alone pair is another question.
- **A failed search.** No element found is never a no. Only Obstructed is.

Inputs are integers. A negative rate goes in as a formal setting, and readers 4 to 6 then step aside. Through the line the jumps are the five kinds above; `Sextant.Setting` in code takes any one-site jump with Gaussian-integer entries.

## Where it comes from

The object in full: the Sextant row of the [MirrorWorld README](../README.md), and the header of `compute/MirrorWorld/Sextant.cs`, which names every reader it calls. The moves it searches: [the one square, §9](../../../docs/THE_ONE_SQUARE.md#9-the-moves-and-the-two-questions). Its tests: `compute/MirrorWorld.Tests/SextantTests.cs`. Every run mode with one line: `dotnet run --project compute/MirrorWorld -- help`.
