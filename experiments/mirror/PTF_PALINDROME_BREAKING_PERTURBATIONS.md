# PTF under Palindrome-Breaking Perturbations

**Status:** Computed (Tier 2); where the curves end is derived. 2026-06-01, last refreshed 2027-01-01.
**Authors:** Thomas Wicht, Claude (Opus 4.8)
**Question from:** [Perspectival Time Field](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md), which
carries the answer in [Perturbations that break U(1) or the mirror](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md#perturbations-that-break-u1-or-the-mirror).
**Scripts:** [`simulations/ptf_final_canvas.py`](../../simulations/ptf_final_canvas.py) (every curve
and every rescaling on this page; the end values, checked at four and five sites) and
[`simulations/ptf_transverse_field_pi_break.py`](../../simulations/ptf_transverse_field_pi_break.py)
(the residual, the pairing of the spectrum, the stationary modes).

---

## The question

The [Perspectival Time Field](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md) closure law was
established only for perturbations that respect the mirror: a small J-coupling defect on the end bond.
Each site's purity trajectory under the defect looks like a one-parameter time rescaling of
the unperturbed one, P_B(i, t) ≈ P_A(i, α_i·t), and for the first modes of seven sites, in light
γ₀ = 0.05, the per-site rescalings nearly close, Σ_i ln(α_i) ≈ 0. The defect is special in one way the doc named but did not isolate: it
respects the palindrome. So the doc asked the obvious next question. Put a transverse field
on one site instead, a perturbation it expected to break the mirror, and watch the closure.
Does the rescaling picture survive with a shifted closure law, or break entirely?

From the document's own start it breaks. But finding out why turned the question inside out:
the break has nothing to do with the mirror. It has to do with where the paintings end.

## The setup

The canonical PTF chain: uniform open XY chain, γ₀ = 0.05, bonding-mode initial state
φ = (|vac⟩ + |ψ₁⟩)/√2, 0 ≤ t ≤ 20. Two families of perturbations on the same baseline, at strength ε:

- **The bond** (the control): a J-defect ε on bond (0, 1). This is the original PTF perturbation.
- **The field** (the test): a single-site field ε·σ with σ one of X, Y, Z.

For each site we fit P_B(i, t) ≈ P_A(i, α_i·t), with α_i sought between 1/10 and 4 and the
undisturbed curve run on to t = 80. Two numbers stand beside the fit: how much the perturbation
changes the curve, and the misfit that is left after the best rescaling, both as root mean square over
time. Together they say what share of the squared change the rescaling takes away. Where that share is
small, a quarter or less, a sum of logarithms says little, and where an α_i runs to an end of the range there is none.

## What breaks

N = 7, ε = 0.1; change and misfit at the site where they are largest, the share over all sites:

| perturbation | change | misfit | share taken away | mean purity at t = 20 |
|---|---|---|---|---|
| none | | | | 0.869 |
| bond (0, 1) | 0.0039 | 0.0025 | 0.51 | 0.869 |
| Z on site 0 | 0.0018 | 0.0013 | 0.31 | 0.869 |
| Z on site 3 | 0.0054 | 0.0054 | 0.18 | 0.869 |
| **X on site 0** | **0.075** | **0.072** | **0.11** | **0.768** |
| **X on site 3** | **0.028** | **0.028** | **0.25** | **0.830** |
| **Y on site 0** | **0.073** | **0.069** | **0.11** | **0.770** |

Under X and Y the curves go where the undisturbed curves never go, and no stretching of time can take
them there. Under the bond and under Z they come back to the same place. The share alone does not tell
the two kinds apart (X on site 3 has more of it than Z on site 3, and at ε = −0.1 less); the size of the misfit does.

For a field on site 0, how much of the way the window of 20 shows goes by odd and even. With X there at ε = 0.1 the mean
purity at t = 20 has fallen by 0.18, 0.05, 0.14, 0.05 and 0.10 at N = 3, 4, 5, 6 and 7, and the share taken away
is 0.17, 0.38, 0.12, 0.27 and 0.11. A chain of odd length has a mode of energy 0, which is strong on site 0, and into
that one the field lifts |vac⟩ at no cost. On site 3 of the seven the mode is zero, and X there takes only 0.04. A Z
field of 0.25 on every site gives each excitation the same extra energy and leaves the undisturbed curves as they
are; beside it the same X field on site 0 takes only 0.05 at N = 7, and 0.11 at N = 6. Where the curves end does not
depend on any of this.

## Where the paintings end

The reason can be read off the letters. The light wears away every string that carries an X or a Y.
What stays is made of I and Z alone: a table of probabilities for the patterns of excitations on the
chain. The hopping turns such a table into X and Y again wherever two patterns that one hop connects
have different probabilities, and the light wears that away too. So the table comes to rest only when
all patterns with the same number n of excitations are equally likely. In such an even table every site
holds an excitation in n of N cases, whichever site it is. And since neither the hopping nor the light
changes the number of excitations, the weights of the different n stay what they were at the start. So
⟨Z_i⟩ ends at 1 − 2⟨n⟩/N, and every purity at

    ½ (1 + (1 − 2⟨n⟩/N)²).

All painters finish the same canvas, and it still knows one thing about the start: the mean number of
excitations. For the Heisenberg chain the even tables are
[the asymptotic sector projection](../../docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md); the
argument needs only a connected chain with hopping on every bond and light on every site.

| start, N = 5 | ⟨n⟩ | every purity ends at |
|---|---|---|
| \|vac⟩ with ψ_1 or ψ_2 | ½ | 0.82 |
| \|S_1⟩, or \|vac⟩ with \|S_2⟩ | 1 | 0.68 |
| \|S_2⟩ | 2 | 0.52 |
| \|+⟩^5 | 5/2 | 0.50 |

(|S_n⟩: all patterns with n excitations in equal parts.) The bond and the Z field do not change n either, so
they leave these end values alone, as long as the bond is not cut and the chain stays in one piece (for the bond [measured before](../../simulations/results/pi_pair_closure_investigation/FINDINGS.md), to 10⁻¹²). A field along X or Y flips a spin. It opens the walls between the numbers,
the table becomes even over all 2^N patterns, and every purity ends at ½, from any start. The same
happens under a term that changes n by two, such as XY + YX on the bonds: it keeps the even numbers apart from
the odd ones, but a single site cannot tell those two apart.

So in the long run the rescaling picture cannot hold where a perturbation moves the end and the start does not
already end there. A rescaling changes when a painter arrives, not what the finished canvas shows. A weak field
takes its time over it: at ε = 0.01 and N = 7 the mean purity at t = 20 has moved by less than 0.002 under X on
site 0, and in that window the end does not show yet.

## What the X field does NOT break (the surprise)

The question came with a premise, that a transverse field, X on one site, breaks Π. It does not, and it
leaves the spectral palindrome exactly intact. Three quantities, measured at
strength 0.10 over single-site fields σ₀ ∈ {X, Y, Z}: the residual against the canonical Π,
‖M‖ = ‖Π L Π⁻¹ + L + 2Σγ‖; whether the spectrum itself pairs; and the U(1) excitation
non-conservation ‖[H, N_exc]‖.

| perturbation | (bit_a, bit_b) | ‖M‖, canonical Π | spectral palindrome | ‖[H, N_exc]‖ U(1) |
|--------------|:---:|:---:|:---:|:---:|
| uniform XY | n/a | 0 | holds (truly) | 0 (conserved) |
| J-defect bond(0,1) | (bond) | 0 | holds (truly) | 0 (conserved) |
| **X-field** | (1,0) | **0** | **holds (truly)** | **broken** |
| **Z-field** | (0,1) | **≠ 0** | **broken (hard)** | **0 (conserved)** |
| **Y-field** | (1,1) | **≠ 0** | **holds (soft)** | **broken** |

(‖M‖ machine-zero, ~10⁻¹⁵, in the rows marked 0. The spectral column is the largest distance from
−λ − 2Σγ to the nearest eigenvalue: below 10⁻¹³ where the palindrome holds, 0.14 to 0.20 for the
Z field at γ₀ = 0.05. Both are printed by Phase 2 of the script at N = 3, 4, 5.)

The single-site fields populate three of the four cells of the Klein-Vierergruppe (the fourth,
(0,0), is the identity), and the two break axes are exactly the two Klein bits:

- **bit_a = 1** (X, Y, the n_XY "light" letters) ⟺ breaks U(1) excitation conservation. These
  letters flip spins; Z does not.
- **bit_b = 1** (Y, Z) ⟺ fails the canonical Π (‖M‖ ≠ 0). Only Z breaks the spectral
  palindrome. The phase diag(1, −i) on every site commutes with the dephasing, leaves XX + YY
  unchanged and carries the Y field onto the X field exactly (Phase 2 checks it entry by entry),
  so the Y spectrum pairs; the Z field breaks it at every γ > 0 ([the F87
  windowed-monomial converse proof §4](../../docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md)).
  [F78](../../docs/ANALYTICAL_FORMULAS.md) records the same split, Y soft and Z hard, for a field
  alone.

Neither axis is new. The Π leg is exactly [F78](../../docs/ANALYTICAL_FORMULAS.md)
(single-body M structure: X is truly with ‖M‖ = 0, while Y and Z give the identical nonzero
spectrum; our ‖M‖ reproduces the Y ≡ Z degeneracy bit-for-bit), sitting on the bit_b Π² grading
of [F38](../../docs/ANALYTICAL_FORMULAS.md). The U(1) leg is the magnetization cousin of
[F61](../../docs/ANALYTICAL_FORMULAS.md)'s n_XY-parity grading. The Klein 2×2 is F78 and F61 seen
on one screen. On [the letter cube](../../docs/THE_ONE_SQUARE.md#9-the-moves-and-the-two-questions) it is the
first row of the table of moves: an X field breaks the dark shift by Z^N and keeps the lit one by X^N, a Z field
does the reverse. A Y field breaks both, and its spectrum pairs all the same, by the phase named above. For a field
on one site the end of the curves belongs to the dark side. (XY + YX keeps the dark shift, the parity of n, and moves
the ends all the same.)

## The dissociation (the actual finding)

The bond respects both things at once, the number of excitations and the mirror. The fields take them
apart. The Z field breaks the mirror and leaves the end of every curve alone; the X field keeps the
mirror and moves it.

> Where a perturbation moves the finished canvas, no rescaling of time can follow it all the way. As long as the
> chain stays in one piece, whether it moves it depends on the number of excitations and on the start, not on the
> mirror.

An end that stays does not bring a rescaling about. From (|S_3⟩ + |S_4⟩)/√2 every purity ends at ½
anyway. At a strength of −0.1 and +0.1 the best rescaling takes away 0.07 and 0.06 of what X on site 0 does, 0.50 and
0.64 for the bond (0, 1), and only 0.13 and 0.15 for the bond (2, 3).

Nor does the end say when the sum of the logarithms is small. That we do not know.

## A strong Z field

Driven hard, the Z field on site 0 stops growing in its effect, and the reason is simple: it cuts the site off.
At N = 6 the curves for ε = 30 lie, over the window of 20, within 0.003 of those of a chain whose first bond is
missing, and the changes are as large, 0.036 in root mean square for both. On the way the rescaling takes away
0.79 of the change at ε = 1 and more at ε = 8, with single α_i down at the end of the range.

## The stationary modes

How many independent states the chain can come to rest in can be counted: it is the number of stationary modes of the Liouvillian. At N = 5
the chain has six, one even table for each number of excitations
([F4](../../docs/ANALYTICAL_FORMULAS.md), PTF Layer 3.2, point 1). With the bond or the Z field
(V_Z commutes with every sector projector) there are still six. With the X field on site 0 at
ε = 0.1 one is left, the even table over everything, and the next five decay at rates of 0.02 to 0.06. With XY + YX
on the bonds two are left ([`simulations/ptf_carrier_seam_retrodiction.py`](../../simulations/ptf_carrier_seam_retrodiction.py)).

The count does not say how large the sum is: the centre Z field keeps all six.

Nor does it explain an older list of sums. The tour in
[On How the Carrier Shows Itself](../../reflections/ON_HOW_THE_CARRIER_SHOWS_ITSELF.md)
replaced the whole hopping by other two-letter terms and started from |+−+⟩. Its chain of pure
XY + YX keeps all N + 1 modes, because flipping every second spin turns it into a chain that conserves the
number of excitations. But in |+−+⟩ every pattern is equally likely, so whatever a term might keep, this start
gives it nothing to keep, and up to the tour's weak damping every purity heads for ½ under each of the terms.

## What the Z field does to the sum

At N = 7, field on site 0, the sum is −0.06 at ε = +0.1 and +0.06 at ε = −0.1. That is not the broken
mirror leaking in. Flipping every spin turns the field around and leaves the spectrum as it is, so whatever pairing the
spectrum lacks, it lacks alike at +ε and −ε; the sum grows like ε
([script](../../simulations/ptf_leak_scaling.py)) and changes its sign. Per unit of ε, at light γ₀ from 0.0125 to 0.2:

| | γ₀ = 0.0125 | 0.025 | 0.05 | 0.1 | 0.2 |
|---|---|---|---|---|---|
| N = 5, site 0 | −0.69 | −0.58 | −0.59 | −0.61 | −0.53 |
| N = 5, site 2 | +1.99 | +1.78 | +1.94 | +2.13 | +2.49 |
| N = 6, site 0 | −0.72 | −0.62 | −0.75 | −0.94 | −0.97 |
| N = 6, site 3 | +1.59 | +1.31 | +1.55 | +2.16 | +2.62 |

Site by site (N = 5, field on site 0, γ₀ = 0.05) it is −0.64, −0.48, −0.19, +0.68, +0.04. That is the same kind of
coefficient [EQ-014](../../review/EQ014_FINDINGS.md) found for the bonds: it depends on the place, the
start, the light and the length. Nor is it the whole story: of these changes the rescaling takes away
between a fifth and a half.

Two things about it are exact. The first needs only that the chain conserves the number of excitations. Then the
same Z field on every site turns everything about Z together, and no purity sees that. So a field on one site does
to the purities what the opposite field on all the others does, and at first order each painter's answers to the
fields on the single sites add up to zero, whatever the start, the light and the length. For ψ_1 at N = 5 the five
places give −0.59, −0.38, +1.94, −0.38 and −0.59: the large value at the centre balances the other four.

The second is the opposite of what holds for the bond. Z on every second site turns the
hopping around, leaves the Z field as it is, and carries ψ_k into ψ_{N+1−k}. So the partner of ψ_k sees the same
curves under the opposite field ([the chiral mirror](../../docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md#5-scope)).
A bond's coefficient is the same for the two partners; the field's has the opposite sign, and for the middle mode
of an odd chain it is zero. At N = 5, field on site 0, for ψ_1 to ψ_5: −0.589, +0.346, 0, −0.346, +0.589.

## What this is and is not

It separates the two things the J-defect respects together, U(1) and Π, using the framework's existing
Klein lens. It does not warrant a new typed claim: both Klein axes are already typed (F78/F38 for the
canonical Π, F61 for n_XY parity), the end values follow from the sector projection, and the closure
Σ ln α ≈ 0 is an empirical regularity of small defects at the end bond of seven sites, in light γ₀ = 0.05
([EQ-014](../../review/EQ014_FINDINGS.md)).

## Cross-references

- [Perspectival Time Field](../../hypotheses/PERSPECTIVAL_TIME_FIELD.md): the closure law, the
  painter picture, Layer 3.2 on what a bond leaves alone.
- [F78](../../docs/ANALYTICAL_FORMULAS.md), [F38](../../docs/ANALYTICAL_FORMULAS.md),
  [F61](../../docs/ANALYTICAL_FORMULAS.md), [F4](../../docs/ANALYTICAL_FORMULAS.md): the typed pieces
  the Klein 2×2 reuses.
- [Cusp-Lens Connection](../crossing/CUSP_LENS_CONNECTION.md): the same even tables, met from the
  side of the slowest modes.
