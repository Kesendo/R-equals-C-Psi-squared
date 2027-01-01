# Two-Term Palindrome: the Klein Routing of the Hidden Symmetry Q

**Status:** Computed (Tier 2); the routing rule is bit-exact across N=3,4,5. 2026-06-01.
**Authors:** Thomas Wicht, Claude (Opus 4.8)
**Answers:** [The Other Side](../../hypotheses/THE_OTHER_SIDE.md) Q6 (the hidden symmetry Q) and Q7
(the second condition).
**Builds on:** [Non-Heisenberg Palindrome](NON_HEISENBERG_PALINDROME.md) (the Q-families),
[PTF under palindrome-breaking](PTF_PALINDROME_BREAKING_PERTURBATIONS.md) (the bit_a/bit_b axes).
**Scripts:** [`simulations/q6_klein_routing_two_term.py`](../../simulations/q6_klein_routing_two_term.py)
(classification + routing rule + Q7), [`simulations/q6_hidden_q_construction.py`](../../simulations/q6_hidden_q_construction.py)
(the explicit hidden Q). Reuses `fw.classify_pauli_pair` (the F87 trichotomy); adds the
primitive `fw.classify_two_term_palindrome`.

<!-- STAGE 0 SWEEP RECORD for the section "Which mirrors are Π in a turned frame" (2026-11-23).
Question: which of the 19 soft pairs are truly in a frame of one-site unitaries that keep the Z-dephasing.
docs/ANALYTICAL_FORMULAS.md: F85 and F87 give the truly rule (every string #Y and #Z even) and the per-string residual norm; no frame remark.
docs/proofs/: PROOF_PALINDROME_COMPLEMENT_CONNECTION Theorem 9 turns the pairing of XY+YX real by one common angle (XY+ZZ and YX+ZZ covered, not named); PROOF_CROSSOVER_MIRROR_SQRT_NINETY writes XZ+YZ as the one-term bond √2·XZ carried by R_z(π/4); PROOF_F103 §8 moves the truly/soft line with a uniform quarter turn about the dephasing letter.
experiments/: MARRAKESH_THREE_LAYERS holds V = (X+Y)/√2 on the middle site mapping XX+YY onto XY+YX, carried through its whole table; SOFTNESS_IS_N_DEPENDENT names the line a choice of mirror for three-term sets; THE_PALINDROME_AS_A_COLOURING has a diagonal, nonlocal gauge for all 22; V_EFFECT_FINE_STRUCTURE has period-two product colourings for all 22; nothing names the split of the 19 by Z count.
OpenArcs registry: nothing on frames for these pairs. fw.Confirmations: palindrome_trichotomy and d_zero_sector_trichotomy_marrakesh flew XY+YX (read in MARRAKESH_THREE_LAYERS); lebensader_skeleton_trace_decoupling flew it as well; f83_pi2_class_signature_marrakesh and regime_uniformity_kingston_uniform_quantum flew it too (read in data/ibm_f83_signature_april2026/README.md and in the F88b entry of docs/ANALYTICAL_FORMULAS.md). GLOSSARY: the Π row notes that XY/YX terms need alternating operators, the case this section explains. CAUGHT_ERRORS: the 2026-10-04 entry on Patterns B and C records the truly/soft line as a mirror convention; F87 soft is defined spectrally.
Typed layer: CrossoverMirrorSqrtNinetyClaim (Core) and the planar-hopping reading of PalindromeComplementConnectionClaim (Theorem 8, one turn about Z per site makes H real) are the frame claims for H; StationaryManifold (Diagnostics/Ptf) and PTF_PALINDROME_BREAKING_PERTURBATIONS hold a sublattice X-flip of XY+YX that conserves Z₀ − Z₁ + Z₂ (a hidden U(1), not a truly frame); TwoTermPalindromeRouting (Diagnostics/F87) holds the families only. MirrorWorld's Theodolite reads site-local mirrors with a turn about Z per site, which include Π in a frame of such turns, and the Sieve runs it over two-term cells; neither asks for the split of the 19 by Z count.
Adjacency: Theorem 9, the crossover proof, the PTF hidden U(1), MARRAKESH_THREE_LAYERS and this page each held one piece of the frame and none cited another for it; joined here.
-->

---

## The question

[The Other Side](../../hypotheses/THE_OTHER_SIDE.md) left a sharp loose end. Of the 36 two-term spin
Hamiltonians it surveyed, 26 break the X-parity, and 14 of those break the eigenvalue palindrome.
That leaves 12 that break the parity yet keep the mirror: they must carry a hidden symmetry Q that
is not the usual mirror operator Π, and the question was, what is it, and why do exactly these 12
survive while 14 do not? The Q-families were already known from
[Non-Heisenberg Palindrome](NON_HEISENBERG_PALINDROME.md): a uniform per-site map, an alternating
odd/even map, and (for the two same-site crossover pairs) a continuous per-site rotation. What was
never built was the explicit map from each
surviving Hamiltonian onto its family, and the structural reason for the 14 that die. This note builds
both, and finds that the answer is written in the same two-bit alphabet that runs through the rest of
the framework.

## The setup

The 36 combinations are exactly the C(9,2) unordered pairs of the nine traceless bond bilinears
{XX, XY, XZ, YX, YY, YZ, ZX, ZY, ZZ}. Each pair {t1, t2} becomes a Hamiltonian H = Σ_bonds (t1 + t2)
on an open chain under uniform Z-dephasing. The fate of each is read by the existing trichotomy
classifier (`fw.classify_pauli_pair`, which is exactly the F87 reading): **truly** if the canonical Π
already pairs the spectrum, **soft** if a hidden Q ≠ Π does, **hard** if nothing does. Each bilinear
also carries its Klein-Vierergruppe index (`fw.klein_index`): with M = (0,0) = {XX,YY,ZZ},
F_a = (0,1) = {XY,YX}, C = (1,0) = {YZ,ZY}, F_b = (1,1) = {XZ,ZX}.

The classification is N-invariant: the entire fate table, the Klein indices, and the parity flags are
bit-identical at N = 3, 4, 5, and the line between palindromic and hard holds at every N ≥ 3
([V-Effect fine structure, longer chains](V_EFFECT_FINE_STRUCTURE.md#longer-chains)). N=3 is not a small-N
accident; it is representative. (That
representativeness is specific to these two-term bilinears: for k≥3 or multi-term Hamiltonians the
soft/hard verdict can itself be N-dependent, see [Softness Is N-Dependent](SOFTNESS_IS_N_DEPENDENT.md).)

| fate | count | meaning |
|------|:---:|---|
| truly | 3 | canonical Π (P1) pairs the spectrum |
| soft | 19 | a hidden Q ≠ Π pairs it (the benign ones) |
| hard | 14 | no Q; the palindrome is broken |

(26 break X-parity; the 14 hard are a strict subset, so 12 of the parity-breakers are benign, matching
The Other Side. The other 7 soft are parity-preserving.)

## Q6 answered: the explicit hidden Q

Constructing the actual conjugation operator for every palindromic combination and verifying
Q·L·Q⁻¹ = −L − 2Σγ·I to ‖·‖ ≤ 10⁻¹¹, the 19 soft split cleanly into the three families,
identically at N = 3, 4, 5:

| family | count | combinations |
|--------|:---:|---|
| uniform (a single per-site Q, not the canonical P1) | 14 | XX+XZ, XX+YZ, XX+ZX, XX+ZY, XZ+YY, XZ+ZX, XZ+ZZ, YY+YZ, YY+ZX, YY+ZY, YZ+ZY, YZ+ZZ, ZX+ZZ, ZY+ZZ |
| alternating (odd/even site map) | 3 | XY+YX, XY+ZZ, YX+ZZ |
| continuous (local per-site rotation) | 2 | XZ+YZ, ZX+ZY |
| (truly, via canonical P1) | 3 | XX+YY, XX+ZZ, YY+ZZ |

([Non-Heisenberg Palindrome](NON_HEISENBERG_PALINDROME.md) counts 17 uniform; those 17 are these 14
plus the 3 truly, which also close via a uniform per-site Q, the canonical P1, so the counts agree.)

So the 12 benign parity-breakers, and the 7 parity-preserving soft, all have a named, explicitly
constructed Q. The two continuous-crossover cases are exactly XZ+YZ and ZX+ZY, the pairs that force an
X and a Y onto the same qubit over a shared Z, the place where no discrete per-site crossover works but
a single continuous per-site rotation does (the local closed-form M of
[Pi Operator Entanglement](PI_OPERATOR_ENTANGLEMENT.md); once read as an entangled mirror, corrected
2026-06-02).

## Which mirrors are Π in a turned frame

A one-site unitary that keeps the Z-dephasing is a turn about Z, or X times such a turn. It leaves I in place,
sends Z to ±Z and mixes X with Y, so a product of them carries every Pauli string into strings with
the same sites holding I, holding Z and holding X or Y, and keeps the number of Z letters in each.
The truly rule asks every string of H for an even number of Y and an even number of Z
([F85](../../docs/ANALYTICAL_FORMULAS.md)). A turn can change the first parity, never the second.

So the 19 soft pairs split by one letter count. The three alternating ones carry no string with an
odd number of Z, and with every odd site turned they are truly. By (X + Y)/√2, which exchanges X and
Y and sends Z to −Z, XY+YX becomes XX+YY itself, XY+ZZ becomes XX on the bonds from an even site,
YY on the bonds from an odd one and −ZZ on all, and YX+ZZ the same with XX and YY exchanged; the
quarter turn S, which keeps σ⁻ up to a phase, turns XY+YX into YY − XX. Their alternating mirror is
Π turned by that frame.

The fourteen uniform and the two continuous pairs each carry an XZ, ZX, YZ or ZY term, a string with
one Z, and no product of one-site turns that keep the Z-dephasing makes them truly, at any N. The
residual norm is a sum over the strings of H, since Π acts on the letters as a translation: each
string P of H sends a basis string S only to P·S, so different strings of H fill different entries
of M; F85 gives the weights, a Π²-odd string costing 4·4^N times its squared
coefficient and a Π²-even non-truly one 8·4^N; the turn keeps c², the summed squared coefficients of the odd-Z strings, so
‖M‖² ≥ 4·4^N·c² in every such frame. The floor is reached (512 at N = 3 for one odd-Z term per
bond, 1024 for two, in `palindrome_residual`'s normalisation): in the frame as given where the lit
letter of every odd-Z term is X, after the quarter turn S on every site for the pairs where it is
Y, and after R_z(−π/4) on every site for the two continuous pairs. For XZ+YZ that last frame is
[the crossover proof](../../docs/proofs/PROOF_CROSSOVER_MIRROR_SQRT_NINETY.md)'s, which writes the pair
as the one-term bond √2·XZ carried by R_z(π/4). Their mirrors are products of one-site maps too,
but not Π seen from a frame of one-site turns that keep the Z-dephasing.

Wider frames go further. A diagonal unitary commutes with every Z_l, so it keeps the Z-dephasing
exactly, and a two-site phase such as CZ changes the number of Z: the star CZ(0, 2)·CZ(1, 2) carries
XZ+ZZ at N = 3 onto a truly Hamiltonian, X₀Z₁ becoming X₀Z₁Z₂ and X₁Z₂ becoming X₁. And Π
palindromizes Y-dephasing as it does Z-dephasing, so a one-site frame that turns the light from Z to
Y on some sites keeps Π a mirror while changing how the light is written: R_x(π/2) on the middle
site carries YZ+ZY at N = 3, a pair flown on Marrakesh and Kingston, onto Σ(ZZ − YY) under
Y-dephasing there, with Π an exact mirror of the turned generator.

Such one-site frames carry eight of the sixteen, at every N. Clifford frames of period two that turn
the light on alternate sites do it for XX+YZ, XX+ZY, XZ+YY, XZ+ZX, YY+ZX and YZ+ZY. For XZ+YZ and
ZX+ZY the turn is by an eighth: the bond is (X + Y)Z or Z(X + Y), and with (X + Y)/√2 sent to Y and
Z kept on the even sites, (X + Y)/√2 sent to Z and Z to Y on the odd ones, the bonds become √2·YY
and √2·ZZ in turn. These frames are products of one-site unitaries and carry local preparations and
readouts to local ones, so for a measurement the eight stand where XY+YX does; a frame that couples
sites does not carry them so, and does not by itself say what a measurement on product states sees.

The other eight, XX+XZ, XX+ZX, YY+YZ, YY+ZY, XZ+ZZ, ZX+ZZ, YZ+ZZ and ZY+ZZ, no frame of one-site
unitaries carries, at any N. In such a frame the Hamiltonian's part of M moves a string by two letters
and the light's part changes at most one, so the two fill different entries and both have to vanish.
The light's part is a sum of traceless one-site maps, so each of them vanishes: a light turned to the
axis n leaves 2γ·n_x² on I and X, and 4γ·n_y·n_z between Y and Z, so it stands along Z or along Y. The
Hamiltonian's part vanishes only when every turned word is XX, YY or ZZ. Each of the eight is a
product of two one-site factors, one of them X + Z or Y + Z. Its turned words are all of those three
kinds only when both factors point along one of the axes X, Y, Z; and then the light's letter Z, at 45°
to the factor X + Z or Y + Z, points along none.

A frame that joins neighbours carries all eight, at every N. For XZ+ZZ it is one layer of CZ on the pairs
(0, 1), (2, 3), … counted from the left end: X_lZ_{l+1} becomes X_l inside a pair and Z_{l−1}X_lZ_{l+1}
between two, ZZ stays as it is, and so does a last site left over at odd N. For XX+XZ the pairs count from
the right end: X_lX_{l+1} becomes Y_lY_{l+1} inside a pair and Z_{l−1}X_lX_{l+1}Z_{l+2} between two, and at odd N
the site 0 left over is turned by X → Z, Z → Y, its light with it. The other six are these two read from
the other end, after the quarter turn S on every site, or both. So every soft pair is, at every N, a chain
Π mirrors seen in a turned frame, and no hard pair is, since a frame leaves the spectrum as it is. That a
diagonal frame can do this much belongs to a general theorem: under uniform Z-dephasing the spectrum pairs
exactly when some diagonal frame makes H commute with X^⊗N
([The Palindrome as a Colouring](THE_PALINDROME_AS_A_COLOURING.md#beyond-the-colouring-the-same-string-in-another-frame)). A layer of CZ joins
neighbours, so it does not carry product states to product states.

On the operator side the line between truly and soft is a choice of palindromizer
([F103 §8](../../docs/proofs/PROOF_F103_F87_Z2_CUBED_REFINEMENT.md), [Softness Is N-Dependent](SOFTNESS_IS_N_DEPENDENT.md));
here a product of one-site turns that keep the Z-dephasing makes exactly three of the 19 soft pairs truly.
[Theorem 9 of the complement connection](../../docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md) turns
the pairing of XY+YX real with one common angle, a second route for the first of them. One of the
three was flown: the soft Hamiltonian of [Marrakesh Three Layers](../hardware/MARRAKESH_THREE_LAYERS.md) is
XY+YX, so in the Z-dephasing model that run compares one dynamics at two middle-qubit states. Gate:
[`simulations/soft_frame_turn_gate.py`](../../simulations/soft_frame_turn_gate.py).

## The Klein routing (the viewpoint)

The fate is not a property the Hamiltonian wears on the outside; it is decided by the two bilinears'
letters alone, with no eigensolve, through how each routes the dephasing-damped channels. Z-dephasing
splits every site into a settled half {I, Z} and a humming half {X, Y}, the framework's near and far
banks. The mirror operator routes the humming half, and per site it comes in two crossovers: one
routes the X-channel, the other the Y-channel. A single uniform mirror has to serve both bond terms at
once, so the chain is palindromic whenever its two terms admit a common crossover. Reading off each
term's admissible set,

    XX, YY  →  {X-router, Y-router}      ZZ  →  every valid router (it is dephasing-aligned)
    YZ, ZY  →  {X-router} only           XZ, ZX  →  {Y-router} only
    XY, YX  →  { }  (no single uniform router serves a bare X·Y)

the whole table falls out of one decision: the two terms share a router (truly if both are diagonal
Mother terms, soft-uniform otherwise); failing that, an XY/YX term with an XY/YX or ZZ partner closes
via the alternating router; failing that, the two same-site collisions XZ+YZ and ZX+ZY close
via a continuous per-site rotation; failing that, it is hard. This reproduces the trichotomy classifier with zero
exceptions over all 36 combinations at N = 3, 4, 5.

Read in the framework's two bits, neither bit alone sorts the pairs. **Truly is the all-Mother corner**,
both terms in Klein cell (0,0) (the F38/F88a palindrome leg, where the mirror is already exact); it needs
both bits zero on both terms, not bit_b by itself. The split between soft and hard is the cell-pair rule
below, and the two cells alone do not settle it either: XY+YY and XY+ZZ are both Y-Father + Mother, yet
XY+YY is hard and XY+ZZ is soft. The
difference is whether the Mother term is lit (YY carries a Y) or dark (ZZ is pure Z): a lit Mother adds
a conflicting routing demand on the qubit already carrying the Father's channel; a dark Mother is
dephasing-aligned and adds none.

## Q7 answered: the second condition

Breaking the X-parity is necessary (a term must be Π²-odd) but not sufficient. The second condition is
an **irreducible, unroutable same-qubit X/Y demand**: the palindrome breaks exactly when the two terms
force both an X-channel and a Y-channel onto one qubit in a way no router can reconcile and no continuous
crossover rotation can rescue. Through the Klein cells the discriminator is a cell-pair rule with one refinement per
split cell: the two-Father cells {F_a, F_b} and the Child-plus-Y-Father cell {C, F_a} are always hard;
{F_a, M} is hard only when the Mother is lit; {C, F_b} is hard only when the two lit letters sit on
different sites. That flags exactly the 14, bit-exact at N = 3, 4, 5.

The continuous-rotation escape (the 2 crossover cases) is the boundary of the second condition: when the
same-qubit X/Y collision sits over a shared dark Z port, the conflict is clean enough that a single
continuous per-site rotation absorbs it (still a local product Q, just turned off the permutation
lattice); when the conflicting demands are spread across both sites, nothing closes it. And the
frustration is genuinely many-body: at N = 2, with a single bond, all 36 are palindromic; the hardness
appears only at N ≥ 3, when the second bond's mirror must agree with the first on the shared middle
qubit. This is the V-Effect in its bare algebraic form, the coupling of two locally palindromic bonds
breaking the shared mirror.

## The routing rotates with the dephasing axis

Everything above is Z-dephasing, where the lit (damped) axis is {X, Y} and the dark axis is {I, Z}.
The three single-axis dephasing letters are related by local Clifford turns, the Hadamard for X ↔ Z and the
quarter turn about X for Y ↔ Z. The Hadamard's operator-space form, Q_zx, belongs to the framework's Klein
four-group on the palindromizers
([`Pi2KleinV4DephaseSwapGroup`](../../compute/RCPsiSquared.Core/Symmetry/Pi2KleinV4DephaseSwapGroup.cs),
[the Klein V4 proof](../../docs/proofs/PROOF_KLEIN_V4_DEPHASE_SWAPS_OPERATOR_SPACE.md)); the quarter
turn lies outside it. So the routing should rotate rather than being a Z-accident. It does, exactly. Classifying all 36
combinations under X- and Y-dephasing and relabelling the bilinears by the matching swap, the
X-dephasing fate table is the Z table relabelled X↔Z and the Y table is the Z table relabelled Y↔Z,
with zero mismatches at N=3 and N=4; the counts {3, 19, 14} are dephasing-invariant; and the Z-only
routing rule reproduces every X- and Y-dephasing fate once the combo is relabelled. So the hidden-Q
routing rides on whichever axis the dephasing makes lit, not on Z in particular. The same Hamiltonian
can change fate with the noise axis: XY+YY is hard under Z-dephasing but soft under X-dephasing, its
lit and dark channels having rotated.

Both legs are Hilbert-space turns. The X↔Z swap is the Hadamard U_H^⊗N, whose operator-space form is
Q_zx ([the bit-a twin via Hadamard proof](../../docs/proofs/PROOF_BIT_A_TWIN_VIA_HADAMARD.md)); it carries the
Z-dephased Lindbladian to the X-dephased one. The Y↔Z swap is the quarter turn about X on every site, which
exchanges Y and Z up to one sign and carries the Z-dephased Lindbladian to the Y-dephased one
([the F112 cross-dephase proof](../../docs/proofs/PROOF_F112_CROSS_DEPHASE_VIA_KLEIN_V4.md)). Each turn also puts
signs on single terms, which the relabelled tables leave out; since the turned table must agree with the Z
table, the zero-mismatch match shows the fates do not depend on those signs. What has no Hilbert-space lift is the
operator-space D (Y → −Y with X and Z fixed), which pairs Π_Z with Π_Y and keeps every dissipator on its
letter.

This is the explicit k=2 face of the dissipator-resonance law
([the polarity layer](../../hypotheses/THE_POLARITY_LAYER.md), typed as
[`DissipatorResonanceLaw`](../../compute/RCPsiSquared.Diagnostics/F87/DissipatorResonanceLaw.cs)), which
states the same axis-equivalence for the hard verdicts at k = 3: the F87-hardness of Klein-homogeneous pairs lives in the Klein cell
matching the dephasing letter's index (Z → (0,1), X → (1,0), Y → (1,1)). One disambiguation: the SU(2) here is the discrete
local Clifford group acting on the dephasing axis, not the Heisenberg chain's spin-rotation SU(2) (the
total-S² Casimir), which Z-dephasing breaks and which the Star / Schur-Weyl results use only as a tool
on H alone (see the note on SU(2) in [the star spread](../spectral/STAR_CONFOCAL_LIMIT.md)). Script:
[`simulations/q6_dephase_axis_rotation.py`](../../simulations/q6_dephase_axis_rotation.py).

## What this is, and the tie to the rest

The routing rule is a viewpoint rotation on structure the framework already holds: the trichotomy
([F87](../../docs/ANALYTICAL_FORMULAS.md)), the Klein cells ([F88a](../../docs/ANALYTICAL_FORMULAS.md)), and
the Π²-even-always-palindromic result ([F108](../../docs/ANALYTICAL_FORMULAS.md)). The mathematics falls
out exactly, which is the signature of a viewpoint, not new content; the contribution is the explicit
Q per combination (closing Q6) and the second condition (closing Q7).

The [PTF result](PTF_PALINDROME_BREAKING_PERTURBATIONS.md) is another statement. There, a field on one site
whose letter has bit_a = 1 changes the excitation number and so moves the value at which a site's purity ends,
unless it ends at ½ already, whatever the spectral palindrome does; it is about a trajectory. Here the question is whether a spectral symmetry operator exists, and bit_a alone does not decide it.

No new typed claim is warranted. The two axes are already typed (F87/F88a/F108 and the trichotomy
classifier), and the result is a reading of them plus an explicit construction; like the PTF finding it
sharpens a Tier-2/3 hypothesis rather than anchoring a Tier-1 statement. The reusable piece is the
cockpit primitive `fw.classify_two_term_palindrome`, which returns the fate, the Q-family, and the
structural reason for any two-term bilinear pair.

## Cross-references

- [The Other Side](../../hypotheses/THE_OTHER_SIDE.md): Q6/Q7, the X-parity vs palindrome containment.
- [Non-Heisenberg Palindrome](NON_HEISENBERG_PALINDROME.md): the Q-families and the all-36 resolution.
- [PTF under palindrome-breaking](PTF_PALINDROME_BREAKING_PERTURBATIONS.md): the bit_a/bit_b dissociation.
- [F87](../../docs/ANALYTICAL_FORMULAS.md), [F88a](../../docs/ANALYTICAL_FORMULAS.md),
  [F108](../../docs/ANALYTICAL_FORMULAS.md), [F38](../../docs/ANALYTICAL_FORMULAS.md): the typed structure the rule reads.
- `fw.classify_two_term_palindrome` (`simulations/framework/diagnostics/q_family_routing.py`), and the
  two probes above.
