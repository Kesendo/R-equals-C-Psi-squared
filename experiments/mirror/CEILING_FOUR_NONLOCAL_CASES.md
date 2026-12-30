# The Four Non-Local Cases of the palindrome ceiling

**Date:** 2026-06-06 (updated 2026-06-07: the 4 → 2 step, two more turned out local; updated 2026-06-10:
the 2 → 0 step, the last two route after all)
**Status:** the routing is constructively verified; the arc is closed at zero. The pair this writeup
narrowed the ceiling to turned out local on 2026-06-10: the period-4 golden router palindromizes both
Z-middle cases ([the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md), F116).
**Scripts:** [`simulations/mirror/ceiling_6to4_verification.py`](../../simulations/mirror/ceiling_6to4_verification.py)
(the 6 → 4 step), [`simulations/mirror/ceiling_4to2_iheavy_local.py`](../../simulations/mirror/ceiling_4to2_iheavy_local.py)
(the 4 → 2 step), [`simulations/ceiling_golden_router.py`](../../simulations/ceiling_golden_router.py)
(the 2 → 0 step)

> **Update, the arc is 6 → 4 → 2.** This writeup keeps its title (the historical four), but the count has
> moved on twice. The first correction found two of an original six were local (XIX+XIY+YIX, YIY+XIY+YIX,
> routed by a continuous-uniform per-site map). The second correction, recorded here, finds two of the four
> are local as well, in exactly the same spirit: the I-heavy pair IXI+IIY+YII and IYI+IIX+XII palindromize
> through a constructive single-site-field route. That leaves the two genuine non-local cases, the Z-middle
> pair XZX+XZY+YZX and YZY+XZY+YZX. So the real ceiling as of 2026-06-07 was two, and the sections below
> carry both corrections in order.

> **Update, the arc is 6 → 4 → 2 → 0 (2026-06-10).** A third correction closes the arc, in exactly the
> spirit of the first two. The Z-middle pair, called the genuine non-local ceiling throughout this writeup,
> is palindromized by a per-site product after all: the period-4 **golden router**, per-site class-swap maps
> built in the golden frame a = φX + Y, b = X − φY (X and Y exchanged for the sibling case YZY+XZY+YZX), pattern
> [a, a, b, b] down the chain, satisfying
> W L W⁻¹ = −L − 2σ exactly on the open chain at every N ≥ 3 with arbitrary site-dependent rates. The mechanism is a
> window-summed cancellation (the three templates cancel against each other inside each window; per term
> they do not), which is precisely what the per-term, uniform-continuous, and discrete-Klein lenses below
> could not see. The proof, with the exclusion side that vindicates the old evidence (at positive rates no uniform router, no
> period-2 router, the Klein candidates locus-excluded, all now theorems), is
> [the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md); the anchor is
> [`simulations/ceiling_golden_router.py`](../../simulations/ceiling_golden_router.py). The sections below keep
> their historical wording where it reads as dated narrative, with in-place corrections where a sentence
> asserted the non-locality as a present fact. The count is of the six named cases: other soft three-letter
> sums do need a non-local mirror under light on every site, IXI + ZYZ at every N ≥ 3 (§6 of the same proof).

> **The golden point is a line.** Weight the three templates t₁·XZX + t₂·XZY + t₃·YZX
> and on the open chain the line t₂ = t₃ is soft (the plane t₁ = 0 is too, by X^⊗N); along the line the same period-4 router runs with the **metallic
> mean** r(c) = (c + √(c²+4))/2 of c = t₁/t₂ in place of φ, derived for every real c (golden c = 1, silver
> c = 2, the 45° diagonal at c = 0, where the frame gains four free complex angles). The isolated-soft-point
> tilt recorded below tilted the *angle*, which leaves the line; the weights tilt *along* it. See
> [the golden router ceiling proof §8](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md) and the committed verifier
> [`simulations/metallic_router_family.py`](../../simulations/metallic_router_family.py).

## The correction: six were really four

We had a ceiling, and the ceiling was too high. For a while the certifier's story ended with six k-body
term-sets that no per-site product Q could palindromize, the cases where the mirror is only ever an
entangled, non-local Π. Six "non-local" sets, neatly named XZX+XZY+YZX and its siblings. The trouble is
that the count was read off the wrong test. Two of the six were never given the chance the others got.

So we gave all six the same chance, under one reliable test: the complete uniform-continuous per-site map
family. Concretely, a 16-real-parameter palindrome objective, Q = M^⊗N built from a single site map M that
exchanges {I, Z} with {X, Y}, as the dephasing asks (eight complex entries), scored by the residual ‖Q L Q⁻¹ −(−L−2σ)‖ relative to its target, and minimized over many restarts. Run
against all six candidate sets, the verdict splits 2 and 4. Two route: their residual falls to ≈8×10⁻¹⁴
with an invertible M, and it stays there at N=3, 4, 5. Four resist: the best the optimizer can manage is
bounded well away from zero (at N = 3 and γ = 0.05, 0.576 of the target norm for the Z-middle pair and
0.814 for the I-heavy one).

The reason the split is trustworthy is that the optimizer is demonstrably capable of finding the routers
when they exist. It found the two. The same search, run on the four, simply cannot drive the residual
down; the floor is the structure pushing back, not the optimizer giving up. At this step the ceiling stood
at four, not six. (That four would later drop again to two, once a second, non-uniform route was tried on
the I-heavy pair; the uniform search here cannot see it. See "The four, on a second look" below.)

## The two that are local: XIX+XIY+YIX, YIY+XIY+YIX

What hid these two from the earlier count is that they route in a way the per-term test could not see. The
per-term routing strategy (Stufe B) asks for a single per-site Q that palindromizes every term on its own.
These two do not satisfy that; no fixed Klein router works term by term. They satisfy something weaker and
quieter: the continuous-sum cancellation {M^⊗k, Σ_terms [T, ·]_k} = 0. The router only has to balance the
whole sum of commutators, not each one, and a continuous map can thread that needle where a per-term map
cannot. This is why they also fail the discrete {P1, P4, M2} routers outright (residual ≈1.15): the
discrete Klein elements act per term, and per term there is nothing clean to grab.

So these are local, with no caveat: a per-site product Q palindromizes them, verified at N=3, 4, and 5.
But they are local in an awkward register. The routers the optimizer lands on are arbitrary continuous
maps; they are not order-4, and they differ from case to case. That makes them poor citizens for a clean
"addable" certifier, which wants a small fixed alphabet of routers, not a bespoke continuous map per
Hamiltonian. For XIX+XIY+YIX a closed form exists, one map of order four: its next-nearest bonds carry the
golden letter table [[1, 1], [1, 0]], ρ ↦ X·(g·ρ)ᵀ·X with g = φX + Y on every site routes it, and every uniform
router of it has its identity column in that golden frame ([THE_CUBE_SITE_BY_SITE](THE_CUBE_SITE_BY_SITE.md)). The honest reading is that their absence from the earlier list was a coverage gap, not a
discovery about them: the per-term lens was blind to continuous-sum routing. Fill the gap and they fall
out of the non-local class. They were never non-local; they were unseen.

## The four, on a second look: two local, two genuinely not

The original list of four was XZX+XZY+YZX, YZY+XZY+YZX, IXI+IIY+YII, IYI+IIX+XII. A closer look splits it
again. Two of the four, the I-heavy pair IXI+IIY+YII and IYI+IIX+XII, turned out LOCAL, by a constructive
route the first pass missed; the next subsection makes that explicit and corrects the obstruction reading
it had picked up. The other two, the Z-middle pair XZX+XZY+YZX and YZY+XZY+YZX, looked like the genuine
non-local cases: no per-site product Q in any family we could reliably close at the time. (Superseded
2026-06-10: they admit one after all, the period-4 golden router, outside every family tested here; see
[the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md).) The
uniform-continuous search leaves them bounded away from a palindrome, and the discrete-periodic Klein
routers miss them too; both exclusions are now theorems. What is interesting is not only that they resist
these families but how they resist; the obstruction has a clean mechanism, described after the I-heavy
correction.

### The two that are local after all: IXI+IIY+YII, IYI+IIX+XII (the 4 → 2 step)

The first pass read the I-heavy pair as non-local, from the floor of the uniform search above, where a
single such site map M is repeated on every site. That floor is real: one M on every site sends the identity
to one lit letter on every site, and that letter would have to commute with each site's own field. But the
I-heavy pair does not need a uniform map. It needs a SITE-VARYING per-site product, and that exists in
closed form.

Here is why. Summed over the windows of an N-chain, each I-heavy term-set is a sum of weight-1 transverse
fields: the chain Hamiltonian is H = Σ_i (a_i X_i + b_i Y_i), a little transverse field a_i X_i + b_i Y_i
sitting on each site. Single-site Pauli operators on different sites commute, so the Liouvillian splits as
a sum L = Σ_i L_i over commuting single-site pieces, one per site. Now each single-site transverse field is
something we already know how to palindromize: rotate it about the Z axis until it points along X (an
R_z-rotation, which leaves the Z-dephasing untouched because R_z commutes with Z), and it becomes a plain
single-site X-field, whose Liouvillian spectrum, {0, −2γ, −γ ± i√(4 − γ²)} at unit field, is a clean palindrome about the centre
−γ. Call the resulting per-site map M_i (it carries its own rotation angle θ_i = atan2(b_i, a_i), so it is
site-varying). The product Q = ⊗_i M_i then palindromizes the whole
chain at once, because the chain is just the commuting sum of pieces each M_i handles. The construction is
explicit, it is N-independent, and it checks to machine precision (residual ~1e-14) at N=4, 5, and 6
([`simulations/mirror/ceiling_4to2_iheavy_local.py`](../../simulations/mirror/ceiling_4to2_iheavy_local.py)). In C# the
`SingleSiteField` strategy carries exactly this certificate.

That floor was therefore the floor of the wrong family. One M repeated everywhere cannot follow fields that
point along Y at the two ends and along another direction inside; a product of single-site crossover maps
follows each site's own. This is the same shape of
correction as the 6 → 4 step: a coverage gap, not a fact about the Hamiltonians. The per-term and uniform
lenses were blind to the site-varying single-site route, and once it is supplied the I-heavy pair falls out
of the non-local class. They were local all along.

One guardrail is worth stating, because it is what makes the certificate sound rather than greedy. The
locality is specific to TRANSVERSE fields. A single-site X or Y field is soft, its spectrum
{0, −2γ, −γ ± i√(4 − γ²)} palindromic about −γ; but a single-site Z (longitudinal) field is HARD, its spectrum
{0, 0, −2γ ± 2i} leaving the 0 eigenvalue with no partner about −γ. So the route certifies a sum of
transverse single-site fields and pointedly excludes Z. The I-heavy pair is all-transverse, which is
exactly why it qualifies.

### The two that are not: XZX+XZY+YZX, YZY+XZY+YZX

The Z-middle pair was the last ceiling standing: no per-site product Q in any family we could reliably
close, and the way it resists those families has a clean mechanism. (Superseded 2026-06-10: a per-site
product Q does exist, the period-4 golden router of
[the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md). What this section
establishes remains true of the families it tested.)

The obstruction splits along Π². XZX is the Π²-odd half of the sum (YZY in the sibling case), XZY + YZX the
Π²-even one. Under one map repeated on every site the even half has a router and the odd half has none, at any
N ≥ 3: a router sends the identity to g^⊗N with one lit letter g = aX + bY, which has to commute with H, and an
XZX window leaves a²·II − b²·ZZ on its two end sites, zero only for g = 0. That the uniform family is empty is a theorem
([the golden router ceiling proof §4](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md)).

So for the Z-middle pair the uniform-lens conclusion stands as a statement about the uniform family. The
further claim this section first drew, that their palindrome exists only as an entangled, non-local Π, fell on
2026-06-10: the period-4 golden router puts two perpendicular letters on the ends of every window, where one
repeated letter cannot serve ([the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md)).

### The obstruction is in the joining, not the part (2026-06-08)

Under one repeated map the hard half is the Π²-odd one. Over all per-site products, which of the two is it? We
split the ceiling set along that seam and certified each half on its own, and the answer was neither.

The Π²-odd half is the single term XZX. On its own it is local: a per-site product palindromizes it,
certified by the linear site-colouring route. The Π²-even half is the pair XZY+YZX. On its own it is local
too: a per-site product palindromizes it, certified by the excitation-pairing route (the per-part certifier
verdicts are tabled in [ceiling_parts_certify.md](../../simulations/results/ceiling_parts_certify.md)). Each half, alone, is
per-site routable with no caveat. It is only their sum, the full XZX+XZY+YZX, that resisted; at the time we
read that as "admits no per-site product at all" (superseded 2026-06-10: the period-4 golden router routes
the sum, while routing neither half alone). (Every piece stays spectrally soft throughout; the split is a
statement about the routing operator, not the spectrum, which mirrors cleanly in each part.)

So over all per-site products the hardness is not hiding in one half; it is born in the joining. Each half routes, but
by a different per-site rule: the Π²-odd half wants a site-colouring map, the Π²-even half wants an
excitation-pairing map, and those are different per-site structures. A product Q is one per-site rule run
down the chain; we concluded it can be one of the two routers, not both. That inference died on 2026-06-10:
a product is one per-site rule, but the rule does not have to serve either half. The period-4 golden router
serves the sum while routing neither half alone, by cross-template cancellation inside each window
([the golden router ceiling proof §2](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md)). Read as a colouring, the
joined sum is a single linear colouring, ⊗[I, I, Z, Z]; what F = X^⊗N lacks beside it is the lit chiral, and the
golden a^⊗N supplies it ([the windowed converse §7](../../docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md#7-any-lit-chiral-serves)).

This sharpened the banked all-Q question without closing it. "The floor holds for every Q" became a
statement about two sets: the per-site Q's that route the Π²-odd half and the per-site Q's that route the
Π²-even half have empty intersection.
(Answered 2026-06-10: the intersection IS empty for those two families, the golden router itself routes
neither half alone, but emptiness of the intersection never implied non-locality of the sum. A third
per-site structure, the period-4 golden router, routes the whole directly, so the inference from
conflicting per-half routers to a whole-chain-only mirror died, and with it the banked all-Q obstruction:
there is no obstruction. See [the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md).)
The shape of the conflict stays plain and true: the Z-middle pair is two individually-routable structures
whose per-site routers conflict; the mirror they share simply turned out to be a per-site product neither
half asks for.

One honest note on the instrument. The soft-certifier is one-sided: a certificate proves local, but its
silence proves nothing. It returns NotCertified for the known-local XIX+XIY+YIX, whose continuous-uniform
router its strategies do not carry; its per-term routing declines the Z-middle pair in the same way, and its
window-summed routing, with the golden router, certifies that pair. So the load-bearing result here is the
positive one, that the two halves certify. (The uniform-continuous floor above bounds only the uniform family,
now provably, since the uniform emptiness is a theorem in
[the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md).)

### The same two sectors, read in Frobenius: F81 and F83 (2026-06-08)

The joining is one lens on the two sectors, the routing one: each wants a different per-site map. There is a
second lens on exactly the same pair, one the framework already typed.
[F81](../../docs/proofs/PROOF_F81_PI_CONJUGATION_OF_M.md) decomposes the canonical residual M = Π·L·Π⁻¹ + L + 2σ
into a Π-symmetric and a Π-antisymmetric part with ‖M‖² = ‖M_sym‖² + ‖M_anti‖² (under Z-dephasing the two are orthogonal, [F112](../../docs/proofs/PROOF_F112_LINDBLAD_BIT_B_PI_BALANCE.md)). The
antisymmetric part is exactly the Π²-odd Hamiltonian commutator, M_anti = L_{H_odd}, and for the ceiling H_odd
is the single Π²-odd term, XZX (or YZY for the sibling case). The symmetric part holds the two Π²-even terms and,
with the same norm as M_anti, the mirror image Π·L_{H_odd}·Π⁻¹ of that commutator; the dissipator leaves nothing
in M.

Computed in C# from the built tools (PalindromeResidual and PiOperator) for the k=3 ceiling at N = 4, both cases give
the same numbers: ‖M‖² = 10240, ‖M_sym‖² = 9216, ‖M_anti‖² = 1024. M_anti is
exactly one tenth of M. That is the F83 anti-fraction ‖M_anti‖²/‖M‖² = 1/10, sitting on F83's closed form
anti-fraction = 1/(2 + 4r) at r = ‖H_even_nontruly‖²/‖H_odd‖² = 2 (the ceiling carries one Π²-odd term against
two Π²-even ones). On that ladder r = 0 gives 1/2 (pure Π²-odd), r = 1 gives 1/6, r → ∞ gives 0; the ceiling
sits at r = 2, one tenth. The Π²-odd term, the floor-carrier, holds twice that, one fifth of M (1024 in M_anti and
1024 in M_sym), and the two Π²-even terms the other four fifths, all of it symmetric.

This is a recognition, not a new mechanism. The two-sector structure we found by routing is the same structure F83
reads off as a Frobenius fingerprint. The routing lens says the two sectors need incompatible maps; the
Frobenius lens weighs them, one fifth to four fifths. Two readings of one pair of
sectors.

### Along the tilt the ceiling is an isolated soft point: a hard sea in between (2026-06-09)

The joining picture begs one more question: if the local soft case and the ceiling soft case each mirror
cleanly, can you walk from one to the other without losing the mirror? Turn the middle site's letter
continuously from I to Z,

  H(θ) = cos θ · (XIX + XIY + YIX) + sin θ · (XZX + XZY + YZX),

which is exactly the middle-site operator cos θ·I + sin θ·Z inside each term (the two term triples pair up
one to one: XIX ↔ XZX, XIY ↔ XZY, YIX ↔ YZX), and classify every 2.5° waypoint on the chain of four sites at
γ = 0.05 per site.

Along this path the answer is no. Softness survives at exactly two angles, 0° and 90°; all 35 waypoints between
them are hard. So is every angle strictly between, on every open chain of N ≥ 3 sites and at all strictly
positive rates, and one trace shows it: XIX times XZX leaves a single Z on the middle site, so
Tr(H(θ)² Z_m) = 6·cos θ·sin θ·2^N at every site m that is not an end of the chain, while a palindrome makes every
product of H's and jump operators with an odd number of jumps traceless
([the two-end count](../../docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md) §(f5)).

The break grows out of zero. In the optimal (minimax) pairing of spec(L) against −spec(L) − 2σ the worst pair
misses by 0.004 at 2.5°, by 0.055 at 10°, by 0.16 at 20°, and by 0.2 = 4γ at every waypoint from 25° to 65° but
the middle one (0.19996 at 45°). The
decay rates alone miss by the same amount at the waypoints up to 12.5° and by 2γ = 0.1 at those from 15° to 75°. Meanwhile the canonical residual loads
smoothly and monotonically underneath, ‖M‖² rising 4096 → 10240 (the figure's right axis, ‖M‖ = 64 → 101.2).

![Along the tilt the ceiling is an isolated soft point](../../simulations/results/ceiling_middle_tilt.png)

The curve of the break reads the same from both ends, because the two ends are one Hamiltonian in two frames. A
layer of CZ gates, one between every odd site and each even site to its right, carries the local triple onto the
ceiling triple and back, and so H(θ) onto H(90° − θ); the gates are diagonal, so the light does not notice them
([the middle Z is a frame](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md#2-the-two-sided-form-and-the-window-lemma)).
The ceiling is soft because the local case is. ‖M‖ does not read the same from both ends: it measures L against
one fixed mirror Π, and the gates turn that mirror too.

Both ends also have per-site routers, the continuous-uniform map at 0° and the period-4 golden router at 90°.
No single operator serves both ends: it would serve every mixture of them, and between the ends the spectrum
itself does not pair.

The sweep was first run 2026-06-08 by a script that was not preserved; its data survived
([TSV](../../simulations/results/ceiling_middle_tilt.tsv),
[figure](../../simulations/results/ceiling_middle_tilt.png)).
[`simulations/ceiling_middle_tilt.py`](../../simulations/ceiling_middle_tilt.py) computes it anew and holds it
against every stored column. Verdicts, decay rates and ‖M‖ agree at all 37 angles, the pairing error at 30. At the
other seven (17.5°, 20°, 22.5°, 45° and their mirror angles) the stored pairing error lies above the optimum, and
the spike of the figure's curve at 45° is one of them; how it was measured is not recorded, and the numbers above
are the optimal ones ([regenerated TSV](../../simulations/results/ceiling_middle_tilt_regen.tsv)). The script also
checks the trace and the CZ layer in integers at N = 3 to 8.

## The explicit frontier (no hidden bottom)

A word on what "non-local" meant here, because it was a bounded claim and we wanted the boundary visible. For
the two Z-middle cases that remained, non-local meant: admits no per-site product Q in the reliably-testable
families. That is two families, both of which we can actually close by optimization, the uniform-continuous
family (the complete 16-parameter one above) and the discrete-periodic Klein routers. Across both, the
Z-middle pair is bounded away from a palindrome. (The I-heavy pair, by contrast, is now closed on the
constructive side: a site-varying single-site-field product palindromizes it outright, so it carries no
frontier asterisk at all.)

There is one family we deliberately did not claim to have closed for the Z-middle pair: the
continuous-periodic maps, period-2 and higher, where M itself varies from site to site. That objective is
32-dimensional and globally non-convex, and an optimizer that fails to find a router there has not proven
one absent; it has only failed to find one. So we named it rather than absorbed it. The continuous-periodic
family was the explicit open frontier of the Z-middle non-locality, a visible edge, not a hidden trap.
(Closed 2026-06-10, and positively: "an optimizer that fails to find a router there has not proven one
absent" turned out to be the operative sentence of this experiment. The router exists inside exactly this
named family, at period 4, the golden router of
[the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md); period 2 is empty, period 3
impossible for N ≥ 5, and the uniform family empty, as its search had suggested, all by
the same identity-column algebra. The frontier discipline is vindicated, in the direction nobody
expected.)
By contrast the local cases carried no such asterisk: the XIX/YIY pair routes in the uniform-continuous
family outright, and the I-heavy pair routes by the constructive single-site-field product, both
definitively local.

Beyond even that frontier sat the harder question we were not attempting here: the analytic all-Q
obstruction, a proof of why the Z-middle floor holds for every Q, of any family, periodic or not. That was
the banked hard problem; we referenced it without opening it. (Resolved negatively 2026-06-10: there is no
all-Q obstruction, because there is a Q; the golden router is it. The banked problem dissolves rather than
closes; see [the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md).) (One tempting certifier shortcut is ruled out
as a null result, banked from a 2026-06-05 scout since removed: a Pauli string K that GF(2)-anticommutes
with H exists for hard pairs too, e.g. XYI+YIX, hard from N = 4 on, admits K = XXX-type strings, so Pauli-string anticommutation
with H is not a softness criterion; a K with X or Y letters flips A but fixes the dephaser Q, producing
−A + γQ rather than −M, an incomplete premise.) What this experiment establishes is the
constructive half, told honestly: across the 6 → 4 → 2 arc, four route and are local (two by continuous-sum
cancellation, two by the single-site-field product), and the two Z-middle cases resist over every test we
can trust; the line between "verified" and "open" is drawn exactly where the optimization stops being
reliable. (Seen again 2026-06-10: the line was drawn in the right place. The router lived exactly on the
far side of it, inside the named continuous-periodic family, and the arc completes as 6 → 4 → 2 → 0.)

## Links
- The 2 → 0 step (the golden router, F116): [the golden router ceiling proof](../../docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md), anchor [`simulations/ceiling_golden_router.py`](../../simulations/ceiling_golden_router.py)
- Mechanism + classification: [the F103 proof §7.12](../../docs/proofs/PROOF_F103_F87_Z2_CUBED_REFINEMENT.md) (the single-site transverse-field lemma)
- The certifier: `compute/RCPsiSquared.Diagnostics/F87/PalindromeSoftCertifier.cs` (the `SingleSiteField` strategy for the I-heavy pair, `RoutingWindowSummed` for the Z-middle one), `PalindromeSoftCertifierClaim.cs`, `KBodyPalindromeRouting.cs`
- The 4 → 2 verification: [`simulations/mirror/ceiling_4to2_iheavy_local.py`](../../simulations/mirror/ceiling_4to2_iheavy_local.py)
- The per-part certifier table: [`simulations/results/ceiling_parts_certify.md`](../../simulations/results/ceiling_parts_certify.md)
- The isolated-soft-point tilt: [`simulations/ceiling_middle_tilt.py`](../../simulations/ceiling_middle_tilt.py) (regenerator), [data](../../simulations/results/ceiling_middle_tilt.tsv), [figure](../../simulations/results/ceiling_middle_tilt.png)
- Related: [Softness Is N-Dependent](SOFTNESS_IS_N_DEPENDENT.md)
