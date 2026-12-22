# The Sextant

**The question it answers.** You give it a setting: a Hamiltonian in Pauli strings, jumps on single sites and jump strings on several, integer coefficients and rates, one to six sites. It answers whether the spectrum of the setting's Lindblad generator L pairs, that is, whether its eigenvalues, counted with multiplicity, are unchanged under λ ↦ −λ − c, and it names the reader, one of the eight tests below, that decided. A pairing can only be centred at the mean eigenvalue, −c/2 = Tr L / 4^N, so the setting fixes c. Below the answer, a line can name sectors whose spectra pair each about a centre of its own, and below a yes another can name inputs at every value of which it still holds, read for one element.

<!-- STAGE 0 SWEEP RECORD
Stores searched for a page that tells how to use the sextant, and what they returned. compute/MirrorWorld/objects/INSTRUMENTS.md:
the Sextant section (about 12,000 characters, the object's full account). compute/MirrorWorld/README.md: the Sextant line and the Run block, which lists
sextant decide with two examples. compute/MirrorWorld/Sextant.cs: Sextant.Decide and its header comment, against
which the reader order below is checked line by line. compute/MirrorWorld.Tests/SextantTests.cs: the setting that ends SymmetricModP (the "unseen"
chain, written here as one line). compute/MirrorWorld.Tests/TheodoliteTests.cs, the sodium block: the nucleus enters
the theodolite through Theodolite.Setting.Of with jump strings and the end count through Sieve.Count of that
setting; one nucleus's map S is read by Theodolite.Read on the setting without the ZZ jump, the two-nucleus chain
between the setting and its twin with the J0 rates reversed (ReadBetween), and with the ZZ jump and a splitting
nothing pairs. The rule for one centre is that of experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md, its theorem and its
rule with the dynamic frequency shift (J0 = 0 as before, the cases at zero splitting moved to the offsets 6K1 and
3K2); the sodium paragraph under What goes in points to both. For the jump strings: compute/MirrorWorld/Theodolite.cs, its Setting with jump
strings (one letter a one-site jump, a zero rate dropped), its jump-support equations, and ReadSectors and
Automorphisms with them (a site in a jump string's support is no control, a relabelling keeps the jump supports);
EndCount takes its jumps as strings; experiments/nmr/ONE_NUCLEUS_TWO_BASES.md, The two bases (the five jumps at 3J0/2,
3J1/2 and 3J2/2) and its paragraph on the count read by the Sextant;
compute/RCPsiSquared.Core/Quadrupolar/Spin32Strings.cs, the same jumps and H in strings. docs/THE_ONE_SQUARE.md section 9:
the moves the search asks. docs/GLOSSARY.md: entries for the letter cube and the blind seat, none for the sextant. The
OpenArcs registry: no arc on pages for the instruments; nearest stranger_door (retired 2026-06-29, the house dialect
without a doormat, its doors in the Cli) and mirrorworld_what_is_missing (open, the extension backlog). Adjacency:
experiments/mirror/THE_SIEVE_AND_THE_STITCH.md, How to run them, tells how to run the sieve and points to its page here, and
experiments/mirror/THE_CUBE_SITE_BY_SITE.md, The instrument, describes the theodolite without a call; neither cites this
object's decision as an entry.
For the inputs from measurements: docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md, section (f3) (the criterion cannot
see the rates inside the open orthant) and its condition that every rate be positive with gate 10b;
docs/proofs/PROOF_ONE_DEPHASED_SEAT.md, the proposition on the triangle's palindromic locus at N = 3 (classes A, B
and C; Heisenberg bonds of which at most one is zero, the jump Z on one site alone, single-letter fields; live at
inspect root trianglelocus), which decides that path of three sites with two nonzero bonds exactly, with F138 (b) in
docs/ANALYTICAL_FORMULAS.md, whose 78 rows on the path are its class B once their jump is turned to Z, and the end
count's proof, which holds the same construction as its bisector row at N = 5. docs/ANALYTICAL_FORMULAS.md, F137:
its frame convention (an H that keeps the excitation number, jumps that keep the coherence order, the qubits' mean
frequency, the detunings kept in H, the lab frame keeping the decay rates and not the one centre), its co-axial row
(dephasing along the damping's axis, Tr((L + c/2)³) = 36 at its one point at N = 3, which is the lone qubit's
(3/2)·a²·b times 4^(N − 1) summed over the three sites), |1⟩ the excited level beside cooling σ⁻ = |0⟩⟨1|, the fifth
trace as |t|³·sin Φ times the area with compute/MirrorWorld.Tests/SextantFluxAreaTests.cs, whose decision test reads
three of the triangle's sets of rates, and its law for the triangle with hops of one modulus and one ZZ coefficient
(EqualTrianglePairingClaim, live at inspect root equaltriangle), which adds the shared rate point; F137 also writes
1/T₁ as the sum of the cooling and heating rates, after experiments/hardware/F81_VIOLATION_HARDWARE_BRIDGE.md, the source of
the temperature split, of z∞ = 1 − 2p and of the heating rate read off the rise from |0⟩ (fw.Confirmations
f84_heating_leg_attribution_kingston_july2026), and its one-ratio carrier holding one temperature only for qubits of
one frequency, the ratios at one temperature differing by e^(−β·δω) across a detuning. Cooling and heating at one
rate r as X and Y light at r/2 each: the identity σ⁻ρσ⁺ + σ⁺ρσ⁻ = (XρX + YρY)/2, compared entry by entry in the
sextant's tests. docs/proofs/MIRROR_SYMMETRY_PROOF.md and experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md: under Z
light a uniform field, for an H that keeps the popcount and commutes with X⊗N, pairs each block with its Π image
about a centre moved off the real axis, a change of frame; experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md: no
rotating frame for bonds that do not keep the excitation number. docs/GLOSSARY.md, The T₂ → γ conversion: the home
of the Z rate, T₂ above 2T₁ as a broken record, echo and Ramsey times against a Markovian γ;
compute/RCPsiSquared.Core/Calibration/IbmCalibration.cs clamps coherence at min(T2, 2·T1). The heights of loss in
compute/MirrorWorld.Tests/LetterCubeTests.cs, and section (3) of experiments/hardware/F113_T1_EXTRACTION_KINGSTON.md, which
writes the same Z rate for hardware times. The OpenArcs registry: the_forced_and_the_met (open) asks which laws a
perturbation dissolves, over the model's knobs, and holds nothing on rounding or measured inputs.
docs/CAUGHT_ERRORS.md: a grid reports only genericity, and where the condition is one equation it is solved
(2026-08-30, the forced and the met); BlindSeat's ceiling of the same day, this ceiling's sibling. docs/GLOSSARY.md
otherwise: fragile and robust classify modes (Spectral filter), the Fragile Bridge is a gain and loss pair, and
weight is the Pauli weight and the XY weight, so none of the three names anything here; ceiling there is the bound
at minus twice the summed rates, so this one is the integer ceiling. compute/MirrorWorld: EndCount.MaxCoefficient
and the MaxCoupling of BlindSeat and GreyRoom beside Sextant.Setting.MaxInputSum.
For the sectors: experiments/nmr/THE_SODIUM_CHAIN.md, its lemma (a jump that commutes with the element kept, one that
anticommutes reflected), its ladder, and its open question whether one statement holds that ladder, F137's kept
jump, GammaFold's gain turn, One Square section 9's corner shift and the shared field's blockwise centres, which the
line on sectors does not decide; F167 in docs/ANALYTICAL_FORMULAS.md with Spin32QuadrupolarMirrorsClaim and the live
SodiumTwoMirrorsWitness (inspect root sodium), which checks the map exactly in the cell basis, finds the left
multiplication without the transpose breaking the form −L − C, and reads each 8 × 8 sector's characteristic polynomial
against its reflection about the closed form's centre; SodiumChainMirrorLadderClaim and SodiumChainWitness (inspect
root sodiumchain), the ladder at two nuclei, whose rungs the line on sectors reads (SextantTests); F158 section (f11) in
docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md, the corner shift with a far element that has a kernel, a part pairing
about −σ inside a broken spectrum, its record naming F167's hulls as parts no far element reaches; One Square section 9, the corner shift's row (a string commuting with H, dark to every jump a
copy, lit to every jump a reflection); experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md, the centre line, and the grey
rooms of docs/THE_GREY_GLASS.md (F171, MirrorWorld's GreyRoom, F153's boundary blocks among them), which a sector on
its centre line is under Pauli-string jumps; DirectSumDecompositionClaim (F61, refined by F63), whose two parity sectors at N = 2 are the strings commuting
and anticommuting with ZZ, there each pairing about one centre under Z dephasing, not cited by the sodium pages nor
they by it; F166 and MirrorWorld's Atmosphere, blocks paired with their images about block centres;
PROOF_R90_FROZEN_DIVISOR, a relation of the form −L − C whose C is not kept by L; docs/CAUGHT_ERRORS.md, the block
spectrum's sector pairing of 2026-10-04 (a verification routed through the identity it verifies) and the stale maps
of 2026-11-01 (the two sodium centres written as coinciding where only the whole spectrum has one), One Nucleus, Two
Bases of 2026-11-18 (S a mirror of the whole generator only at J0 = 0), and this page's entries of 2026-11-28 and
2026-11-29 (its sodium sentence, the conditions copied from a source and wrong anew at each repair). The sodium page's
Open list asks Qubit Necessity's question of which other dissipators split a palindrome into centres; the line on sectors
reads instances on qubit encodings and settles nothing there. The OpenArcs
registry and fw.Confirmations: nothing on sector centres.
For the line at every value (2026-12-03), the stores and what they returned. The code: Sextant.Decide keeps no
element; Search's maps apply through LetterCube.Move.Uniform; Ask labels a map that keeps L_H a copy at no jumps;
the end count's colourings and certifying far element, CircleColour and the colour law's colour are elements; the
theodolite's reading holds no number; Theodolite.EveryN's rateFree reads each channel at rate 1; ParseSettingLine drops
a zero one-site rate (a zero-rate string Setting drops). docs/proofs/MIRROR_SYMMETRY_PROOF.md (each term anticommuting
with Pi separately) and PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, the proof of Theorem 3, step (e) (a string that
commutes with H commutes with each term separately): the reading term by term. experiments/nmr/THE_SODIUM_CHAIN_SHARP_SUBSPACES.md: L linear in its parameters and spaces invariant under each piece alone, a
closed algebraic set. experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md: p_k homogeneous of degree k in couplings and
rates. docs/ANALYTICAL_FORMULAS.md: F138's palindrome as a polynomial identity, F116's router failing term by term on
its locus, F158's rate blindness inside the open orthant. OpenArcs: the_forced_and_the_met (forced by a symmetry or a
coincidence a perturbation dissolves), whose input side this line reads, and gamma_book_enforcement_boundary.
docs/CAUGHT_ERRORS.md: a random point reports genericity, a grid finds no isolated point, a category with no slot for
the true result, a verdict from a fall-through. docs/GLOSSARY.md: robust fenced; no entry for locus, generic or
stratum. The words stratum (many owners), locus (Divisor's among them), generic (Witness.Kind.Generic) and fine-tuned
(BlindSeat) are kept out of the line. No store states the closed set of pairing inputs as a whole; the pieces are
joined on this page.
The outputs below are real runs, made on 2026-11-30, the lines at every value on 2026-12-03.
-->

## What goes in

One line, `N BONDS RATES [JUMP [STRINGS]]`, after `dotnet run --project compute/MirrorWorld -- sextant decide`:

- `N`, the number of sites, 1 to 6.
- `BONDS`, terms `TEMPLATE:COEFFICIENT` joined by commas. Each template sits on every window of the open chain: one letter is a field on every site, a template of N letters is that one string. At N = 3, `XXI:1,IXX:1,XIX:1` is a triangle and `ZII:1` a field on site 0 alone.
- `RATES`, one entry per site, site 0 first. With several kinds of jump, one integer per kind joined by `/`, in the order of `JUMP`, and 0 where a site has no jump of that kind.
- `JUMP`, one of `loss`, `gain`, `X`, `Y`, `Z`, or several joined by `+`. Each acts on every site where its rate is not 0. Left out, it is `loss`.
- `STRINGS`, jump strings `TEMPLATE:RATE` joined by commas: jumps that are Pauli strings, acting on several sites at once. Each template sits on every window of the open chain, as in `BONDS`; a template of N letters is that one string, and a template of one letter is a one-site jump on every site. `JUMP` comes before it; rates of 0 in `RATES` leave the one-site jumps out.

The generator is L(ρ) = −i[H, ρ] + Σ r·(KρK† − ½{K†K, ρ}), summed over the jumps K at their rates r, with H the sum of the BONDS terms as products of Pauli matrices (ħ = 1, so a bond J·S·S between two spins ½ enters as XX, YY and ZZ at J/4) and Z|0⟩ = |0⟩. `Z` at rate r is then r·(ZρZ − ρ), dephasing along Z, which this page also calls Z light; `loss` is K = |0⟩⟨1| and `gain` is K = |1⟩⟨0|. A jump string is such a K on several sites, a Pauli string other than the identity, and since K·K = 1 it enters as r·(KρK − ρ).

The sodium nucleus has jump strings. [One Nucleus, Two Bases](../../../experiments/nmr/ONE_NUCLEUS_TWO_BASES.md#the-two-bases) reads it on two qubits, the levels |3/2⟩, |1/2⟩, |−1/2⟩, |−3/2⟩ labelled |00⟩, |01⟩, |10⟩, |11⟩ as Souza et al. do, the first letter on site 0, and there its relaxation is dephasing by five strings, the jumps ZZ at the rate 3J₀/2, ZX and ZY at 3J₁/2, XI and YI at 3J₂/2. The model, that of [the sodium page](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md), is a single isolated spin 3/2 at infinite temperature in the Redfield picture, secular in the Larmor frequency with the static splitting kept whole, and J₀, J₁ and J₂ are the spectral densities in the normalization of that page's conventions, so they are rates; the sodium page and [One Nucleus, Two Bases](../../../experiments/nmr/ONE_NUCLEUS_TWO_BASES.md#the-ties-among-the-rates) relate them to the rates the papers they read print, and a J₀ inverted from equations at zero splitting needs care in a split sample ([One Nucleus, Two Bases, on those equations](../../../experiments/nmr/ONE_NUCLEUS_TWO_BASES.md#their-satellite-and-double-quantum-equations-read-from-here)). A static splitting enters H as q·ZZ, with q the coefficient One Nucleus, Two Bases relates to a measured splitting, and an offset ω as ω·(ZI + ½IZ), on the two sites apart (`ZI:2,IZ:1` at ω = 2), not as the one-letter `Z`; `Spin32Strings` in Core writes these terms in strings with the dynamic frequency shift beside them. Under "Inputs from measurements" below, the conversions from relaxation times and temperature are a qubit's; its notes on rounding rates hold for the nucleus too. XI and YI have one letter each, so they can go in through `RATES` and `JUMP`, as X and Y on site 0. At the rates 9, 3, 3, 1 and 1 (J₀ = 6, J₁ = 2 and J₂ = 2/3), with q = 2 and with no Hamiltonian (`Z:0`, the zero term):

```
2 ZZ:2 1/1,0/0 X+Y ZZ:9,ZX:3,ZY:3  ->  Obstructed: F158, the end count: Tr(H·ZZ) is not zero, ZZ a jump on sites 0 and 1; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 34)
    within sectors: rho -> ZZ·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings commuting with ZZ pairs about -8, on the 8 anticommuting with ZZ about -26
2 Z:0 1/1,0/0 X+Y ZZ:9,ZX:3,ZY:3  ->  Obstructed: F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 34)
    within sectors: rho -> ZZ·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings commuting with ZZ pairs about -8, on the 8 anticommuting with ZZ about -26
```

When the whole spectrum of the nucleus has one centre is the theorem of [its page](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#when-the-whole-spectrum-has-one-centre), and with the dynamic frequency shift the rule of [its section on the shift](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-dynamic-frequency-shift); both put a density at zero. Here the whole spectrum has no one centre, and the line below each answer reads two sectors: left multiplication by ZZ carries L to −L† − C with C one number on the strings that commute with ZZ and another on those that anticommute with it, so the spectrum of L on each pairs about its own centre, −8 and −26. They are [the two mirrors](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#the-two-mirrors) of the sodium page: its dark cells, untouched by the jump ZZ (the populations, the central transition and the triple quantum), about −c₁ = −3(J₁ + J₂), and its bright cells (the satellites and the double quanta) about −c₂ = −3(J₀ + J₁ + J₂). That page's c₁ and c₂ are the centres' distances from zero, and the sextant's c is twice a centre's distance: the answer's c = 34 = c₁ + c₂ puts −c/2 = −17, the mean of all sixteen eigenvalues, at the mean of −8 and −26, each sector holding 8 strings. The sodium page writes the map as S(ρ) = Γ₀·ρᵀ with Γ₀ = ZZ ([One map for both mirrors](../../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md#why-spin-32-five-dirac-matrices)), which reads the same sectors in the form −L − C where H is real and commutes with ZZ; the left multiplication, in the form −L† − C, needs only that ZZ commute with H. Why an element keeps the jump it commutes with and reflects the others, and the ladder of centres that several nuclei carry, is the lemma and the ladder of [The Sodium Chain](../../../experiments/nmr/THE_SODIUM_CHAIN.md), written there for S; at two nuclei under the Ising coupling d·I_z⊗I_z, each jump string written at full length (ZZII, IIZZ and so on), the line on sectors reads the ladder's rungs. With other jumps or another Hamiltonian the line on sectors can name other sectors, or none; without the jump ZZ the two centres coincide.

Several settings at once: `@FILE`, one line each, `#` for a comment line. In PowerShell, quote it: `'@settings.txt'`.

## What comes out

The setting, then one of four answers and its detail, about the whole spectrum; below a Witnessed answer, a line naming inputs at every value of which it still holds, or saying that nothing is decided at other values; where the sextant reads sectors, a line on them follows.

- **Witnessed**, exact: an invertible element S carries L to −L† − c or to −L − c (the search of row 3 below names the two relations Reflection and PiReflection). Either pairs the spectrum about −c/2. For −L† − c the partner of λ is −λ̄ − c; L keeps Hermiticity, so its spectrum is closed under conjugation, and −λ − c is then an eigenvalue of the same multiplicity. The detail names the element or the reader that found it, and c.
- **Obstructed**, exact: the spectrum does not pair, so no element of any kind carries L to −L† − c or −L − c with one number c. The detail names why: F158's end count (its count or an odd word), F169's colour law, or an odd power of M = L + c/2, the generator centred at its mean, whose trace is not zero.
- **SymmetricModP**, evidence that the spectrum pairs, not proof: every odd trace of M up to the dimension 4^N vanishes modulo two primes, where the integers could be multiples of both, and no reader found an element for the whole spectrum. A pairing need not have an element when L has Jordan blocks; where L is diagonalizable and the spectrum does pair, an element exists that none of the readers found.
- **Open**, no answer: from five sites on the traces are read only up to the 64th power, none of them obstructs, and no reader found an element for the whole spectrum.

**At every value**, the line below a Witnessed answer, exact. The generator is linear in the inputs of the setting line: each Pauli string the `BONDS` place on the chain is one input, its coefficients summed over the templates that place it, each integer of `RATES`, one site's rate for one kind, is one more, and so is each string the `STRINGS` place, its rates summed, those typed as 0 included. An input is named by its placed string (`XI`, `IIY`), a rate by its kind and site (`X light on site 0`, `loss on site 2`) and a string as a jump (`ZZ as a jump`). The part of an input is the setting with that input at 1 and every other at 0. An element that carries L, and carries the part of an input alone in the same form, carries L whatever value that input takes; so where it carries the parts of a set of inputs alone, the spectrum pairs at every value of those inputs with every other input as typed, about a centre −c/2 that moves with the rates among them, every value meaning every real value, 0 and negative included, a negative rate a formal setting. That an element carrying each part on its own carries every value is F1's reading term by term ([its proof](../../../docs/proofs/MIRROR_SYMMETRY_PROOF.md): each term of H anticommutes with Π separately, so that no cancellation between terms does the work, and each site's dissipator is reflected about its own rate). A value is fixed in time: an input that fluctuates, a coupling with noise on it, is a jump the line does not type, and can break the pairing (the Heisenberg pair under Z light, which the line frees in every input, does not pair with the jump string XX beside it). At a negative rate readers 4 to 6 step aside, so the spectrum can pair there, as the line says, without the sextant witnessing that setting. The sextant asks the identity, every map of row 3's closure in both forms, the end count's colourings and its lifted far element where row 4 applies (not the element of its grammar, which the answer's detail can name), and the elements of rows 5 and 6 where those readers apply, and prints the element that carries L and the most inputs alone, the first met among them, with the inputs it frees or those it holds, whichever list is shorter (the inputs it frees where the two are as long); it need not be the element the answer's detail names. The line speaks for that element: another element can carry an input it holds, an input held is not thereby one that breaks the pairing, and the free inputs of two elements do not combine, each element freeing its own with every other input as typed. It reads single inputs: an element can carry a combination of parts and neither alone, two fields moved together at one magnitude, and the line then holds both as typed (the swap class under "Equal inputs" below). Its converse does not hold: an element that changes with the inputs can pair the spectrum at every value without any one element carrying every part (H = aX + bY on one site under Z light pairs at every a and b not both zero through W = aX + bY, and at a = 2, b = 3 the line frees the light alone), and where no element read here carries L and the part of an input alone, the line says that nothing is decided at other values. Below the other answers there is no such line. The inputs at which the spectrum pairs form a closed set, the odd traces of M being polynomials in them ([which bonds pair under cooling](../../../experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md)), so an exact no holds on a neighbourhood of the inputs read, of a size not computed here; a no read from rounded inputs can be a yes at the true values where those lie on a set where it holds (under "Equal inputs" below).

**Within sectors**, the line on sectors, exact and under any of the four answers: an element that carries L to −L† − C or to −L − C, with C one number on each of several sectors, sets of strings that L and the element both keep. The spectrum of L on each sector then pairs about that sector's own centre, −c/2 for its value c of C, and the line prints the element and the centres. The first line still answers for the whole spectrum: Obstructed above a line on sectors means that the whole spectrum does not pair about one centre while each sector pairs about its own, and Witnessed above one that the whole spectrum pairs about −c/2 and each sector about its own centre as well, which need not be −c/2. The sextant asks left multiplication by every Pauli string that commutes with H, and every map of row 3's closure. It keeps a reading only where some sector has more than two strings and is off its centre line, L + L† ≠ −c there: on a block of one or two strings the spectrum of L pairs about its mean whatever the element, and where L + L† = −c every eigenvalue lies on the line Re λ = −c/2, which pairs about −c/2 of itself ([the centre line](../../../experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md)). The rule looks at sectors, not at the blocks L splits them into, so a sector made of copies of one small block, such as a qubit's beside an idle site, is kept although it says no more than that block. Of the readings it keeps it prints the one with the fewest sectors, the first it meets in a fixed order, the strings first and then the closure; other readings can exist. A missing line on sectors rules nothing out.

## One call

```
dotnet run --project compute/MirrorWorld -- sextant decide 3 XX:1,YY:1,ZZ:1 1,1,1 Z
3 XX:1,YY:1,ZZ:1 1,1,1 Z  ->  Witnessed: Reflection: I -> X, X -> I, Y -> iZ, Z -> -iY (c = 6)
    at every value: the map I -> X, X -> I, Y -> iZ, Z -> -iY on every site carries L to -L^dagger - c and the part of every input on the line alone, so the spectrum pairs at every value of these inputs
```

The Heisenberg chain of three sites, each site under Z light at rate 1. The detail gives the element letter by letter: it multiplies every site by X from the left, ρ ↦ X⊗X⊗X·ρ, and carries L to −L† − 6. So every eigenvalue λ has the partner −λ − 6, and the spectrum pairs about −3. The line below names that map again: it carries the part of each of the nine inputs alone, the six bond terms the three templates place and the three rates, so the spectrum pairs at every value of them, each bond's letters at strengths of their own and each rate at any value, about a centre −c/2 that moves with the rates.

The other answers, each a real line:

```
3 XX:1,XY:2,ZZ:1 1,2,1 loss  ->  Witnessed: the theodolite: after the sites are relabelled l -> [2, 1, 0], a sandwich A·rho·B carries L to -L^dagger - c, kinds [aa aa aa] (d diagonal, a anti-diagonal; outside the closure; c = 4)
    at other values: not decided here
2 XX:1,YY:1,ZZ:1 1/1/1,1/1/1 X+Y+Z  ->  Obstructed: F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 12)
4 XX:1,YY:1,ZZ:2,X:1 1,0,0,0 loss  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
2 YZ:1,Z:-3 1/0,0/3 X+gain  ->  SymmetricModP: every odd trace up to m = 16 vanishes modulo two primes (evidence, not proof); no element of the closure reflects
```

A chain under loss whose element lies outside the closure, found after the sites are turned end to end; its bond XX + 2XY + ZZ does not keep the number of excitations, so loss alone on it is F137's formal setting at zero splitting: the physical bath there has equal cooling and heating rates, and at those every H commuting with Z⊗N pairs ([which bonds pair under cooling](../../../experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md)); no element the line at every value reads carries this chain, so that line decides nothing at other values. Two sites, each under X, Y and Z light at once, which F158's count rules out. A chain with a field along X on every site and loss on its first site, ruled out by the third power of M. And a setting where the traces see nothing and no reader finds an element.

## Who decides, in this order

| | reader | asked when | it can say |
|---|---|---|---|
| 1 | none needed | there are no jumps | yes, c = 0 |
| 2 | the fifth trace off the triangles ([F137](../../../docs/ANALYTICAL_FORMULAS.md#f137)) | only loss and gain, on bonds a·(XX + YY) + b·(XY − YX) + Δ·ZZ, no fields | no, when it is not zero |
| 3 | the search over the [letter cube](LETTERCUBE.md)'s one-site closure (192 maps of one site, up to a phase), the same map on every site | always | yes |
| 4 | the end count ([F158](../../../docs/ANALYTICAL_FORMULAS.md#f158); [its page](ENDCOUNT.md)) | every jump at a nonzero rate is a Pauli letter or a jump string at a positive rate | yes or no, where its verdict is exact |
| 5 | a colour on the circle | no jump strings, and every jump at a nonzero rate lies along an integer axis n·σ, at a positive rate | yes |
| 6 | the colour law ([F169](../../../docs/ANALYTICAL_FORMULAS.md#f169)) | Heisenberg bonds and fields on a connected graph, no jump strings, every site under exactly one jump, along an integer axis n·σ at a positive rate | yes or no |
| 7 | the theodolite's sandwich A·ρ·B or A·ρᵀ·B, its one-site factors diagonal or anti-diagonal, read site by site; asked in four ways one after the other: site-local, after a relabelling of the sites that keeps the supports of H's terms on two or more sites and those of the jump strings, in a frame turning one of X, Y or Z onto Z on each site, and conditioned on the bits of unwatched sites where H uses exactly one letter other than I, that letter turned onto Z, this last also in turned frames of the other sites; the conditions under which each reads are on [the theodolite's page](THEODOLITE.md) and in [its source](../Theodolite.cs), its head comment first | always | yes |
| 8 | the odd traces of M = L + c/2, modulo two primes | always | no; all zero leaves SymmetricModP or Open |

A site is watched when a jump at a nonzero rate acts on it: a one-site jump on its own site, a jump string on every site where its letter is not I.

## What it cannot do

- **Jumps on several sites other than Pauli strings.** A jump on several sites goes in only as a Pauli string K, ρ ↦ KρK at its rate.
- **A part, and sectors outside its two kinds of element.** On the first line a spectrum that pairs [only in part](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) (its §(f11)) reads as not pairing. The line on sectors reads parts only where they are sectors that left multiplication by a Pauli string commuting with H, or a map of the closure, reaches; sectors that pair through another element are not read, and of several readings only the one with the fewest sectors is printed.
- **Every N.** Every answer holds at the N asked. For a cell of templates under Pauli-letter jumps on every site, at every length as far as its readers reach, [the sieve](SIEVE.md).
- **Eigenvalues.** It computes none. A yes says that the spectrum pairs and that an element exists, not what the eigenvalues are.
- **The real parts alone.** Every answer is about the complex spectrum. Whether the real parts alone pair is another question.
- **A failed search.** No element found is never a no. Only Obstructed is.

Inputs are integers. A negative rate goes in as a formal setting, and readers 4 to 6 then step aside. Through the line the one-site jumps are the five kinds above and a jump string is any Pauli string other than the identity; `Sextant.Setting` in code takes any one-site jump with Gaussian-integer entries beside its jump strings.

## Inputs from measurements

The integers can come from a measurement: a rate from a relaxation time, a coupling from a spectrum. Four conventions come first.

- **Units.** H is in angular units with ħ = 1, and a rate is an inverse time. With Z|0⟩ = |0⟩ and |0⟩ the level that `loss` fills, a qubit whose levels are split by the frequency f is the term −(2πf/2)·Z, coefficient −πf, and an offset ν from the frame's frequency, with its sign, is the term −πν·Z; a bond J·S·S enters as XX, YY and ZZ at J/4 (above), and a flip-flop coupling g(σ⁺₁σ⁻₂ + σ⁻₁σ⁺₂) as XX and YY at g/2.
- **Frequencies.** Which frame H is written in, and what a frequency typed into H does, is F137's frame convention ([F137](../../../docs/ANALYTICAL_FORMULAS.md#f137)): for an H that keeps the number of excitations, under jumps that keep the coherence order, the frame rotates with the qubits' mean frequency, and their detunings from it stay in H as fields along Z, so offsets measured from a carrier are moved to their mean first. With every jump a Pauli letter, a field along Z on a site under Z light breaks the pairing, by F158's odd word Tr(H·Z_l), whether it is a common frequency typed in or a detuning. The Heisenberg pair under Z light, as it is, with a common frequency typed in, and with its two qubits detuned by the angular frequencies −6 and +6, the fields 3 and −3 along Z:

  ```
  2 XX:1,YY:1,ZZ:1 1,1 Z  ->  Witnessed: Reflection: I -> X, X -> I, Y -> iZ, Z -> -iY (c = 4)
      at every value: the map I -> X, X -> I, Y -> iZ, Z -> -iY on every site carries L to -L^dagger - c and the part of every input on the line alone, so the spectrum pairs at every value of these inputs
  2 XX:1,YY:1,ZZ:1,Z:-5 1,1 Z  ->  Obstructed: F158, the end count: Tr(H·ZI) is not zero, ZI a jump on site 0; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 4)
  2 XX:1,YY:1,ZZ:1,ZI:3,IZ:-3 1,1 Z  ->  Obstructed: F158, the end count: Tr(H·ZI) is not zero, ZI a jump on site 0; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 4)
  ```

  The line below the first answer pairs the pair at every value of its five inputs. A field along Z is no input of that line: a term or a jump the line does not type is another setting, about which the line says nothing.

- **Relaxation times.** A qubit relaxing toward |0⟩ with the times T₁ and T₂ enters as `loss` at rate 1/T₁ and Z light at rate (1/T₂ − 1/(2T₁))/2: loss empties |1⟩ at its rate and damps a coherence at half of it, and Z light damps a coherence at twice its rate. This conversion's home is the section "The T₂ → γ conversion" of [the glossary](../../../docs/GLOSSARY.md), which holds its limits: an echo or a Ramsey T₂ maps onto it only under white dephasing noise, and a T₂ above 2T₁, which makes the Z rate negative, is a broken record rather than a rate to type in.
- **Temperature.** With an excited population p at rest, the qubit relaxes to the polarization z∞ = 1 − 2p, and T₁ splits into `loss` at (1 + z∞)/(2T₁) and `gain` at (1 − z∞)/(2T₁), the Z rate as above; [the F81 hardware bridge](../../../experiments/hardware/F81_VIOLATION_HARDWARE_BRIDGE.md) writes γ↓ − γ↑ = z∞/T₁ and γ↓ + γ↑ = 1/T₁, from which the split follows, and how the heating rate is measured.

A Heisenberg pair at T₁ = 87.3 µs, T₂ = 61.0 µs, p = 1 % (z∞ = 0.98) and J/2π = 100 kHz, in inverse seconds:

```
2 XX:157080,YY:157080,ZZ:157080 11340/115/5333,11340/115/5333 loss+gain+Z  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
```

The line is in inverse seconds. In another unit, every coefficient and every rate is scaled by one common positive factor and then rounded. The factor does not change whether the spectrum pairs, since the spectrum of kL is that of L stretched by k. A larger factor keeps more digits through the rounding and leaves less room under the integer ceiling. Choose it so that the smallest rate keeps the digits the measurement has: a rate that rounds to zero drops its jump, and the setting becomes another one, down to one with no jumps at all, which row 1 witnesses with c = 0. The sextant holds its generator and its sums in 64-bit integers, so a setting's input sum may not pass 2⁴⁶ = 70368744177664, `Sextant.Setting.MaxInputSum`. The input sum is the sum of |coefficient| over the terms of H as placed on the chain and of |rate|·|K|² over the jumps K, where |K|² is the sum of the squared moduli of a jump's entries: 2 for a Pauli letter, 1 for `loss` or `gain`, and 2ᵏ for a jump string on k sites, its matrix on those sites. A setting past the ceiling is refused, on the error stream, with its sum:

```
2 XX:1,YY:1,ZZ:1 40000000000000,1 Z: the sum of |coefficient| over the terms of H and of |rate|·|K|² over the jumps K passes 70368744177664
Actual value was 80000000000005. (sextant decide N BONDS RATES [JUMP [STRINGS]], e.g. sextant decide 3 XX:1,XY:2,ZZ:1 1,2,1 loss or sextant decide 2 XX:1,YY:1 3/1,2/1 loss+gain)
```

Below the ceiling, the colour readers of rows 5 and 6 multiply inputs with each other; where a product would pass 64 bits they step aside, and a later reader answers, at times only with SymmetricModP or Open.

What the rounding can move depends on the jumps and on H.

- **Loss or gain.** The end count steps aside, and the answer can depend on how large the rates are. A qubit under `loss` at a rate a > 0 and Z light at rate b pairs on its own only where b = 0: its eigenvalues are 0, −a/2 − 2b twice and −a, and the third trace of M is (3/2)·a²·b. F137's co-axial row reads the same break on the Heisenberg chain of three sites, at one point of its rates. A Z rate computed from T₁ and T₂ whose error bar holds zero is then two settings for this qubit, by that trace. At z∞ = 0, cooling and heating at one rate r are exactly X and Y light at r/2 each, so they can be typed as letters and the end count reads them; with every jump a Pauli letter, a site that also has Z light carries all three letters, no string anticommutes with every jump, and the spectrum does not pair at any H, as in the X + Y + Z line under "One call". With no Hamiltonian, write the zero term `Z:0`. The zero term is an input like any other, so the line below a yes asks whether the yes survives that term at any strength: here the field along Z is free, and with `X:0` in its place the same generator holds the field. The line names another map than the first line, X → −iY in place of X → iY, since the first line's map carries L but not the term Z alone:

  ```
  1 Z:0 1/0 loss+Z  ->  Witnessed: Reflection: I -> Z, X -> iY, Y -> iX, Z -> -I (c = 1)
      at every value of every input but Z light on site 0: the map I -> Z, X -> -iY, Y -> iX, Z -> -I on every site carries L to -L^dagger - c and the part of each other input alone, so the spectrum pairs at every value of those, Z light on site 0 as typed
  1 Z:0 1/1 loss+Z  ->  Obstructed: Tr(M^3) is not zero modulo 998244353
  ```

  Under cooling (`loss`) and heating (`gain`), a triangle of sites with XX + YY on two of its bonds and XY − YX on the third (read from site 2 to site 0), its three hops t of one modulus and a flux Φ of a quarter turn, at five sets of rates:

  ```
  3 XXI:1,YYI:1,IXX:1,IYY:1,YIX:1,XIY:-1 2/1,1/3,3/1 loss+gain  ->  Obstructed: Tr((2L + c)^5) = -245760, flux times the area of the rate triangle (F137), exact
  3 XXI:1,YYI:1,IXX:1,IYY:1,YIX:1,XIY:-1 2/1,4/2,6/3 loss+gain  ->  Witnessed: the theodolite: a site-local A·rho·B carries L to -L - c, kinds [aa aa aa] (d diagonal, a anti-diagonal; outside the closure; c = 18)
      at other values: not decided here
  3 XXI:1,YYI:1,IXX:1,IYY:1,YIX:1,XIY:-1 4/2,6/4,8/6 loss+gain  ->  Obstructed: Tr(M^7) is not zero modulo 998244353
  3 XXI:1,YYI:1,IXX:1,IYY:1,YIX:1,XIY:-1 2/1,3/1,5/1 loss+gain  ->  Obstructed: Tr(M^7) is not zero modulo 998244353
  3 XXI:1,YYI:1,IXX:1,IYY:1,YIX:1,XIY:-1 2/1,2/1,5/1 loss+gain  ->  Witnessed: the theodolite: after the sites are relabelled l -> [1, 0, 2], a sandwich A·rho·B carries L to -L^dagger - c, kinds [aa aa aa] (d diagonal, a anti-diagonal; outside the closure; c = 12)
      at other values: not decided here
  ```

  Each site's rates are a point (cooling, heating). Where the three points span a triangle, the fifth trace, proportional to |t|³·sin Φ times the area of that rate triangle ([F137](../../../docs/ANALYTICAL_FORMULAS.md#f137)), rules the pairing out: the first set. On this triangle F137's law is exact: at a flux other than 0 and π the spectrum pairs exactly at one ratio of cooling to heating on every site with a jump, the second set, whose points lie on a line through the origin, or where two sites share one rate point, the last set. The third set is a temperature gradient at one coupling, whose points lie on a line (F137), one that misses the origin; the fifth trace says nothing there, and the seventh power rules the pairing out. The fourth set and the last differ only in site 1's cooling rate, 3 against 2. Below each yes the line at every value decides nothing at other values: no element it reads carries the setting.
- **Pauli letters and jump strings at positive rates.** With every jump one of `X`, `Y` and `Z` or a jump string, whether the spectrum pairs does not depend on how large the rates are, only on H and on which jumps act: the two ends of F158 do not see the rates while every one of them is positive ([§(f3) of its proof](../../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md)). The end count is handed the jumps as strings and not the rates, so where it decides, it decides alike at every positive rate. A rate can be rounded freely, but not to zero, unless the line at every value frees it. This holds for the first line; the line on sectors can depend on coincidences among the rates, equal rates or equal steps: one qubit under X light at the rate 1 and Z light at 2 reads its three strings X, Y and Z about −4, and at 1 and 3 nothing.
- **A zero rate is another setting.** A jump at rate zero drops out, a site with no other jump is no longer watched, and the answer can turn. A ZZ bond with a field along X on site 0, under X light on both sites, and the same with site 0 unwatched, the example of F158's proof for its condition that every rate be positive:

  ```
  2 ZZ:1,XI:1 3,5 X  ->  Obstructed: F158, the end count: Tr(H·XI) is not zero, XI a jump on site 0; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 16)
  2 ZZ:1,XI:1 0,5 X  ->  Witnessed: F158, the end count: the Pauli string IZ commutes with every Pauli string of H and anticommutes with every jump at a nonzero rate, so rho -> IZ·rho carries L to -L^dagger - c (PalindromeByColour; c = 10; no element of the closure reflects, the element sits outside it)
      at every value of every input but X light on site 0: rho -> IZ·rho carries L to -L^dagger - c and the part of each other input alone, so the spectrum pairs at every value of those, X light on site 0 as typed
  ```

  The line below the second answer holds the rate on site 0 as typed: the colouring IZ commutes with X light there and carries every other input alone. Where every jump is a Pauli letter or a jump string, a rate whose error bar holds zero is two settings, unless the line at every value frees that rate. Ask both; where the two answers differ, the measurement does not decide the question.
- **Equal inputs.** An answer that holds only where two inputs are equal, or where one of them is zero, can be made or broken by rounding. The Heisenberg chain of three sites with two nonzero bonds J₁ and J₂, Z light on the middle site, a field along X on site 0 and one along Y on site 2, pairs exactly where one of the two fields is zero, or where the two have one magnitude and J₁ = J₂, by the proposition on the triangle's palindromic locus at N = 3 in [the proof for one dephased seat](../../../docs/proofs/PROOF_ONE_DEPHASED_SEAT.md). There the element is the swap of the two end sites times (X ± Y) on every site, the half-turn about a bisector of X and Y that carries the one field onto the other; with one field zero it is X or Y on every site, a colouring like the string IZ above. A bond rounded to zero leaves the proposition: with J₁ = 0 the fields 1 and 2 pair, through the colouring XYY. Equal fields with J₁ = J₂ = 1, unequal fields, equal fields with J₁ = 1 and J₂ = 2, one field zero, and J₁ = 0:

  ```
  3 XX:1,YY:1,ZZ:1,XII:1,IIY:1 0,1,0 Z  ->  Witnessed: F158, the end count: the eigenvectors of L at -c are the multiples of one operator W = IXI + YXX + YYX + IYI + XYY - ZYZ - ZXZ + XXY, found and checked exactly, which commutes with H, anticommutes with every jump at a nonzero rate and squares to a nonzero multiple of the identity, so rho -> W·rho carries L to -L^dagger - c (PalindromeByElement; c = 2; no element of the closure reflects, the element sits outside it)
      at every value of Z light on site 1: rho -> W·rho, W = IXI + YXX + YYX + IYI + XYY - ZYZ - ZXZ + XXY carries L to -L^dagger - c and that input's part alone, so the spectrum pairs at every value of it, every other input as typed
  3 XX:1,YY:1,ZZ:1,XII:1,IIY:2 0,1,0 Z  ->  Obstructed: F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 2)
  3 XXI:1,YYI:1,ZZI:1,IXX:2,IYY:2,IZZ:2,XII:1,IIY:1 0,1,0 Z  ->  Obstructed: F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 2)
  3 XX:1,YY:1,ZZ:1,XII:1,IIY:0 0,1,0 Z  ->  Witnessed: Reflection: I -> X, X -> I, Y -> iZ, Z -> -iY (c = 2)
      at every value of every input but IIY: the map I -> X, X -> I, Y -> iZ, Z -> -iY on every site carries L to -L^dagger - c and the part of each other input alone, so the spectrum pairs at every value of those, IIY as typed
  3 XXI:0,YYI:0,ZZI:0,IXX:1,IYY:1,IZZ:1,XII:1,IIY:2 0,1,0 Z  ->  Witnessed: F158, the end count: the Pauli string XYY commutes with every Pauli string of H and anticommutes with every jump at a nonzero rate, so rho -> XYY·rho carries L to -L^dagger - c (PalindromeByColour; c = 2; no element of the closure reflects, the element sits outside it)
      at every value of every input but XXI and YYI: rho -> XYY·rho carries L to -L^dagger - c and the part of each other input alone, so the spectrum pairs at every value of those, XXI and YYI as typed
  ```

  The lines at every value read the three yeses, and an input held is not thereby one that breaks the pairing: the field on site 2 that the fourth answer holds pairs again at the strength of the field on site 0, the first answer, and breaks at twice it, the second. The swap's element carries the light in the middle alone and no placed term of H on its own; with the field on site 2 typed as 0, the map X on every site carries every other input alone and not that field; with the first bond's letters typed as 0, the colouring XYY carries every input but that bond's XX and YY, with which it does not commute. A measurement can bring two values close but never shows them equal, nor a small one to be zero, and two couplings measured alike are two inputs as much as two fields. Ratios count too: for qubits of one frequency, one temperature on every site makes the ratio of cooling to heating one number, one of the two loci on which the triangle above pairs, and rounding each rate on its own can break it; qubits of different frequencies at one temperature have ratios of heating to cooling that differ by e^(−β·δω) ([F137](../../../docs/ANALYTICAL_FORMULAS.md#f137)). Give two inputs the same integer, two pairs of rates the same ratio, or an input zero, only where the model makes them so, by a symmetry or by a common origin.

## Where it comes from

The object in full: [its section of the instrument objects](../objects/INSTRUMENTS.md#sextant), and the header of `compute/MirrorWorld/Sextant.cs`, which names every reader it calls. The moves it searches: [the one square, §9](../../../docs/THE_ONE_SQUARE.md#9-the-moves-and-the-two-questions). Its tests: `compute/MirrorWorld.Tests/SextantTests.cs`. Every run mode with one line: `dotnet run --project compute/MirrorWorld -- help`.
