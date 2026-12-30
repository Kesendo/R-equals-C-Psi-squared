# F86's Exceptional Point Through the Clock (and the Two Ends of the Takt)

**Status:** A seeing, not a proof, and not a closed form. The reading is exact (it is F86a's own
2×2 algebra read through the clock voices); the local-vs-global unification is understanding, not
a new derivation. No closed form is forced; the global side's threshold is, at generic couplings
and two qubits per chain, its own second-order exceptional point on the real γ axis, and both docs deliberately leave
γ_crit(N) and K(N) open.
**Date:** 2026-05-30
**Authors:** Thomas Wicht, Claude (Opus 4.8)
**Script:** [`simulations/spectral/f86_ep_through_the_clock.py`](../../simulations/spectral/f86_ep_through_the_clock.py)
**Builds on / points at (does not modify):** [the F86a EP-mechanism proof](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md)
(the EP, Q_EP = 2/g_eff, t_peak), the [F86 hub](../../docs/proofs/PROOF_F86_QPEAK.md),
[the Fragile Bridge](../../hypotheses/FRAGILE_BRIDGE.md) (the separate gain-loss system, whose threshold at two qubits per chain is generically its own EP2 on the real γ axis), the clock
voices on `MirrorSystem` ([the Frost Circle as the clock face](../../docs/carbon/FROST_CIRCLE_AS_THE_CLOCK_FACE.md),
[On Whose Time the Clock Keeps](../../reflections/ON_WHOSE_TIME_THE_CLOCK_KEEPS.md)), and the
band-edge crossover the slowest mode walks ([the XXZ axis from band-edge to Lebensader](XXZ_AXIS_BANDEDGE_TO_LEBENSADER.md)).

---

## The return

F86a is from May 2: inside each coherence block the two slowest adjacent rate channels form a
same-sign-imaginary 2×2 effective Liouvillian whose discriminant vanishes at an exceptional point,
Q_EP = 2/g_eff, with t_peak = 1/(4γ₀). We built the clock (a Takt hand for the radial decay, a
Rotation hand for the angular ω) this week. Returning to F86a with it, and with the two-mirror
sharpening of today, the EP reads differently , and the local-vs-global EP, the one F86 front
that sits directly on our mirror-defect M, comes into focus as a *dynamic* object, not a missing
closed form.

## The EP is where the Rotation hand lifts off

The 2-level eigenvalues are λ_±(k) = −4γ₀k ± √(4γ₀² − J²·g_eff²). Read the slowest mode through
the clock (decay = −Re, ω = |Im|, θ = arctan(ω/decay)):

```
g_eff = 4/3  ->  Q_EP = 1.5            g_eff = 0.8  ->  Q_EP = 2.5
    Q    decay   ω      θ                  Q    decay   ω      θ
  0.75   2.27   0.00   0.0°             1.25   2.27   0.00   0.0°
  1.35   3.13   0.00   0.0°             2.25   3.13   0.00   0.0°
  1.50   4.00   0.00   0.0°  <- EP      2.50   4.00   0.00   0.0°  <- EP
  1.65   4.00   0.92  12.9°             2.75   4.00   0.92  12.9°
  2.25   4.00   2.24  29.2°             3.75   4.00   2.24  29.2°
  3.00   4.00   3.46  40.9°             5.00   4.00   3.46  40.9°
```

Below Q_EP the pair is real: ω = 0, θ = 0, pure Takt, overdamped, and the slowest mode is the
*longer-lived* one (decay < 4γ₀). At Q_EP the two coalesce. Above Q_EP the decay is **pinned at
−4γ₀k** , the Takt hand stops moving , and only the Rotation hand opens (θ climbs 13° → 29° →
41°). So **the exceptional point is exactly where the Rotation hand lifts off the Takt axis.** It
is the same crossover the slowest mode walks on the XXZ axis (non-rotating below, band-edge
rotation above), and the same b² − 4ac fold the hub already names as R=CΨ²'s 1 − 4·CΨ.

One thing the clock makes literal. **t_peak = 1/(4γ₀) is the Takt's τ at the EP**: at the EP the
slowest mode (k=1) sits at decay 4γ₀, so τ = 1/gap = 1/(4γ₀). The `MirrorSystem` clock already
detects the EP: `Rotation.Turning` flips false → true exactly there. The two couplings of the table
are chosen, 2/1.5 and 2/2.5, so that the toy's EP falls on F86's two peaks at c = 2. In the block
the coupling between the rates is σ₀ ≈ 2.8, which gives Q_EP ≈ 0.71, and the peaks stand at 2.05 to
2.29 times that (Interior) and 3.48 to 3.62 times that (Endpoint) at N = 5..8.

**And the 4γ₀ is not an EP number , it is the absorption ladder.** The dephasing
superoperator has integer cell rungs 0, 2γ₀, 4γ₀, 6γ₀, ..., 2Nγ₀. Under the
[Absorption Theorem](../../docs/proofs/PROOF_ABSORPTION_THEOREM.md), a full eigenmode instead has
rate 2γ₀·⟨n⟩, with ⟨n⟩ its active-letter expectation, and can lie between rungs. The two channels
the EP coalesces are HD = 1 (rate 2γ₀, ⟨n⟩ = 1) and HD = 3 (rate 6γ₀, ⟨n⟩ = 3); the EP sits at
their midpoint, 4γ₀ = 2γ₀·2, the **⟨n⟩ = 2 rung**. So the Takt pinned at 4γ₀ above the EP is
absorption *saturating* at that rung: below the EP the slow mode climbs one absorption quantum
(2γ₀ → 4γ₀, ⟨n⟩ 1 → 2), at the EP it tops out, and beyond it cannot absorb more , the surplus
coupling becomes Rotation instead. On N=3 (c = 2, the minimal EP) this is the whole ladder, and
4γ₀ is the maximal absorption of the slow resonant band, the same 2γ₀ → 4γ₀ the amplitude-to-
intensity (|·|²) rate carries (F73 vac-SE, asymptotic 4γ₀). The EP value was the absorption
structure all along; the clock just shows it as the point where absorption saturates and rotation
takes over.

## Two mirrors, and which one holds a meeting

The toy's axis −4γ₀ is the mean of its two rates. The palindrome (Π, the first mirror) carries block
(1, 2) to block (1, N−2) about −Nγ₀, so −4γ₀ is its axis at N = 4 only, where the block is its own
image. The second mirror is the sublattice sign K (KHK = −H): ρ ↦ KρK carries L to its complex
conjugate, at every N.

Both have a part in where the block's own exceptional points lie. Two levels meet at a real Q, and
keep meeting there when the generator is changed a little, if a mirror that conjugates keeps a
reflection half of the block. At N = 4 the palindrome does, at odd N the sign K, at N = 6 and 8
neither, and there no point lies on the axis
([the F86a proof, the real-axis EP](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md)). Which mirror it is
can be told apart: a ZZ term keeps the palindrome and breaks the sign, a loss on the two end sites
the reverse, and with a small amount of either the points stay on the axis where their mirror
survives and leave it where it does not (N = 4, 5 and 7,
[`f86_two_rates_are_not_two_levels_gate.py`](../../simulations/f86_two_rates_are_not_two_levels_gate.py),
section 8).

## The EP is an event: the modes coalesce, and the memory crosses over

The EP is not a smooth pass-through, it is a genuine singular event. Read the 2-level around it
([`f86_ep_through_the_clock.py`](../../simulations/spectral/f86_ep_through_the_clock.py)):

```
  Q/Q_EP   angle(v0,v1)   Petermann K
   0.500       60.0°           1.3
   0.900       25.8°           5.3
   0.990        8.1°          50.3
   0.999        2.6°         500.3
  at Q_EP: rank(L_eff − λ_EP·I) = 1   (defective: one eigenvector, a Jordan block)
```

Three things happen at once in this 2×2 toy, all faces of the single discriminant = 0. The two right
eigenvectors **coalesce** (the angle between them collapses 90° → 0); the **Petermann factor
diverges** (the modes become maximally non-orthogonal, maximal sensitivity); and exactly at Q_EP the
toy Liouvillian is **defective** (rank 1, a Jordan block: one eigenvector for the double eigenvalue).
The toy loses a degree of freedom at that single point, two channels become one, a pinch. The
**full** (n,n+1) block is a separate object with defective points of its own at other values of Q:
on the real axis at N=4 and in finite-q Puiseux-1/2 defective EP2 seeds certified at N=5,7,9 and classified
at N=11, beside the axis at N=6 and 8. For arbitrary odd N only the endpoint-nullity surplus is proved;
a defective seed at every larger odd N is open.
See [the F86a EP-mechanism proof](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md). The separate Σγ=0
gain-loss system is [the Fragile Bridge](../../hypotheses/FRAGILE_BRIDGE.md).

And the pinch reads as a crossing of memory. The clock's two axes are forgetting and remembering:
the **real axis (decay, absorption) is forgetting** , the coherence is lost to the bath, the phase
erased; the **imaginary axis (rotation) is remembering** , the phase keeps turning, held in the
system. Our reading of F80's quarter turn calls that imaginary axis the memory axis ("energy on
the real axis, memory on the imaginary one. The wave remembers across the turn",
[`MirrorSystem`](../../compute/RCPsiSquared.Diagnostics/Foundation/MirrorSystem.cs)). So the surplus coupling becoming rotation
above the EP is the surplus that can no longer be absorbed , forgotten, the absorption saturated at
the ⟨n⟩ = 2 rung , **crossing over into rotation: it is remembered instead.** The EP is the
forgetting → remembering crossover, and what passes over there is the memory. It is the local
2-level instance of the band-edge → Lebensader handover the slowest mode walks on the XXZ axis: the
Lebensader is the surviving memory, and the EP is where it takes the lead.

**The seam.** The toy 2×2's transition is bit-exact: the coalescence, the Petermann divergence, the
defectiveness, the absorption saturation (these are the 2-level reduction's; the full block has its
own points at other values of Q). "Forgetting / remembering" is the reading , the F80 /
clock vocabulary, grounded (F80 is Tier 1), but the word "memory" is ours, painted onto the
imaginary axis. The structure is not ours; the seeing is.

## The two ends of the Takt (the dynamic exit)

The one F86 front that sits directly on M is the local-vs-global EP relationship (F86a, an
OpenQuestion). The clock reads the shared algebra as **two ends of
the Takt**, the two residuals of the same palindrome Π·L·Π⁻¹ + L + 2Σγ·I:

- **Σγ = N·γ₀ (local).** The toy 2×2's EP at Q_EP = 2/g_eff. The Takt is running; the mode
  spirals *inward* (decay pinned at −4γ₀k), and the EP is the Rotation hand lifting off. A
  dissipative resonance peak. (The clean Q_EP pinch here is the toy 2×2's; the **full** block-L has
  its own points, see [the F86a EP-mechanism proof](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md)
  §The real-axis EP.)
- **Σγ = 0 (global).** [the Fragile Bridge](../../hypotheses/FRAGILE_BRIDGE.md): a decaying chain bridged
  to an amplifying one, gain cancelling loss. Here Π forces λ ↔ −λ exactly (without fixing a global SRP class), the
  eigenvalues sit on the imaginary axis , the Takt is *stopped*, the clock's pure-circle limit
  θ = π/2. At the threshold two of those imaginary eigenvalues, in the first block of L to go
  unstable, meet and leave the axis as a mirror pair, so beyond it the linear flow has growing
  and decaying directions. With two qubits per chain, at generic couplings the meeting is a
  Jordan block, a separate second-order exceptional point on the real γ axis; at five exact
  couplings the two already coincide without gain and the threshold is zero. K ≈ 403 is one finite-offset reading of the
  EP's K ∝ 1/δ.

So the net dephasing Σγ is the **dial between the two ends**: at Σγ = N·γ₀ the Takt holds the
spiral in (the local dissipative EP); slide Σγ to 0 and the Takt stops (the pure circle). The
global-side linear spectrum then admits a growing direction past its threshold, generically an exceptional point (two qubits per chain); it
does not by itself establish a nonlinear self-sustained oscillation. That is why we do not force it: no simple law
fits the three computed values of γ_crit(N). Both docs leave the dynamic exit open on purpose; the clock lets
us *see* the two ends on the Takt dial without pretending the exit is a formula, and without
pretending the two ends are one defective EP. They are two. Only the toy 2×2 end has the stated discriminant
and its double root at the decay rate 4γ₀k; the FRAGILE threshold is a different
Jordan block, at zero decay, certified at J_bridge = 1.0 and 1.9 with two qubits per chain.

## The clock as the lens on the two live-open fronts

Step back from F86 alone. The two live-open fronts in the formula registry that sit on this
week's clock are **F86b₃** (the universal resonance shape) and the **F87 windowed converse**
(soft vs hard). They are not the same system , F86 is the coherence-block resonance, F87 the
Pauli-pair palindrome , but the clock is the shared instrument, and each front rides one hand
([`clock_two_hands_two_fronts.py`](../../simulations/clock_two_hands_two_fronts.py)):

- **Rotation hand → F86b₃.** The 2-level EP rotation depends on x = Q/Q_EP alone, so the clock
  angle θ(x) is identical for different g_eff (different Q_EP) , it collapses (θ = 0 below the EP,
  29° at x = 1.5, 44° at x = 2.197, the bare model's fixed-τ = 1 peak; its envelope peaks at x = 1.714). The
  block's own curves are no functions of x: they lie close together, in two narrow bands, as
  functions of (Q − Q_peak)/Q_peak
  ([the F86b shape proof](../../docs/proofs/PROOF_F86B_UNIVERSAL_SHAPE.md)).
- **Takt hand → F87.** At γ = 0 the Takt is stopped, L = −i[H,·] is symmetric about −σ = 0, every
  pair is soft. The hard pair's pairing residual grows first order in the γ-tick (residual/γ →
  0.2559, the same c the per-block localization read this morning,
  [the windowed F87 converse per block](../mirror/F87_WINDOWED_CONVERSE_PER_BLOCK.md)); the soft pair stays
  machine-zero at every γ.

Two systems, two hands, one clock. And the seam holds: the clock unifies the *view* of the two
fronts, not their solutions , for the lift of F86's bands above the toy's ratio no law is held, F87's converse is the
set-level statement we sharpened, not forced. A viewpoint painted on the structure, not a crack in
either.

## Honest status

- **A seeing, not a solve.** The EP-as-Rotation-onset reading is exact (F86a's own 2×2); the
  two-ends-of-the-Takt picture is understanding, layering the clock
  onto the existing F86a / FRAGILE_BRIDGE results. Nothing here is a new theorem.
- **No closed form forced.** g_eff(c, N, b) stays without one (six routes fail,
  [the F86b obstruction proof](../../docs/proofs/PROOF_F86B_OBSTRUCTION.md)); the
  local-vs-global analytic continuation (γ_crit(N), K(N)) stays open as a dynamic exit. Per the F86
  ethos: here, seeing and understanding is the win.
- **Scope.** F86a's 2-level reduction is itself heuristic (the explicit basis change from full
  block-L is not derived); this note reads that established 2×2, it does not re-derive it.

## Anchor

- Script: [`f86_ep_through_the_clock.py`](../../simulations/spectral/f86_ep_through_the_clock.py) (the 2-level
  EP read through the Takt/Rotation hands, g_eff chosen so that Q_EP falls on the 1.5 / 2.5 peaks; and
  the toy 2×2's EP as an event , eigenvector coalescence, Petermann divergence, and defectiveness
  (a Jordan block) at Q_EP, a property of the 2-level reduction, not of the full block).
- Script: [`clock_two_hands_two_fronts.py`](../../simulations/clock_two_hands_two_fronts.py) (the two
  live-open fronts through the clock's two hands: Rotation → the toy's angle, a function of Q/Q_EP alone,
  Takt → F87 break first-order in the γ-tick, residual/γ → 0.2559).
- The EP: [the F86a EP-mechanism proof](../../docs/proofs/PROOF_F86A_EP_MECHANISM.md).
- The separate gain-loss end: [the Fragile Bridge](../../hypotheses/FRAGILE_BRIDGE.md) §3 and §3.1 (two qubits per chain: its own exceptional point on the real γ axis at generic couplings, and five couplings where the threshold is zero).
- The open dynamic exit: γ_crit(N) and K(N), left open in both docs, not forced here; the threshold's character is certified at two qubits per chain at J_bridge = 1.0 and 1.9, and at five exact couplings the threshold is zero, with no exceptional point.
