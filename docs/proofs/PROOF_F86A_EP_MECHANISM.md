# PROOF F86a: EP Mechanism (Q_EP, t_peak)

**Status:** Tier 1 derived. Q_EP = 2/g_eff (definitional, g_eff := σ_0) and t_peak = 1/(4γ₀) are the EP and its time in the 2-level reduction. The reduction itself is **heuristic**; its EP is genuine for the toy 2×2. On the full c = 2 block (sectors (1, 2)), finite-q Puiseux-1/2 defective EP2 seeds are certified at N=5,7,9, and at N=11 the literal drop is measured and the census's nine loci are classified defective EP2 without a certificate. For arbitrary odd N F89 proves the endpoint-nullity surplus only; a defective seed at every larger odd N stays open. At N=4 too the block has defective points on the real axis; at N=6 and 8 they lie beside it and none on it. How the block's points are related to the EP of the 2×2 is open (`LocalGlobalEpLink`).
**Date:** 2026-05-02 (Statement 1)
**Authors:** Thomas Wicht, Claude (Opus 4.7)
**Context:** F86 ("Q_peak chromaticity-specific N-invariant constants") is a Sammelbecken of three structurally distinct theorems. This proof carries **F86a, the EP mechanism**: the 2-level rate-channel exceptional point behind Q_peak in the (n, n+1) popcount coherence blocks of uniform XY chains under Z-dephasing. Split out of the former monolithic `PROOF_F86_QPEAK.md` on 2026-05-14.
**Hub:** [the Q-peak hub](PROOF_F86_QPEAK.md): three-theorem overview and shared references.
**F-entry:** [F86a in the formula registry](../ANALYTICAL_FORMULAS.md).
**Related:** [F2b](../ANALYTICAL_FORMULAS.md) (OBC sine dispersion), [F74](../ANALYTICAL_FORMULAS.md) (chromaticity); siblings [the universal-shape proof](PROOF_F86B_UNIVERSAL_SHAPE.md), [the g-eff obstruction proof](PROOF_F86B_OBSTRUCTION.md), [the F71-mirror proof](PROOF_F86C_F71_MIRROR.md).

---

## Abstract

The Q_peak phenomenon has a mechanism, and this proof writes it down. Inside each coherence block of an XY chain under Z-dephasing, adjacent dephasing channels couple through the Hamiltonian by an effective coupling g_eff. The two-channel effective Liouvillian has a discriminant that vanishes at a specific Q value: an exceptional point where the two eigenvalues coalesce, both their real and imaginary parts colliding at once. The Q at which this happens is exactly Q_EP = 2/g_eff. The time that goes with it, the e-folding time of the double eigenvalue (the EP-time), is t_peak = 1/(4γ₀), the same for every chromaticity, chain length, and bond position.

The proof is a clean two-level reduction inside each (n, n+1) coherence block, with the discriminant analysis dropping out the EP location and t_peak as algebraic consequences of the rate-channel pairing structure.

The 2-level reduction is heuristic for the higher-dimensional block: the response |K| of the full block peaks near t_peak and not at it, 4 to 11 % later at Q_peak at c = 2, N = 5 and 6 ([`f86_envelope_second_route.py --continuous`](../../simulations/f86_envelope_second_route.py)), and Q_peak is not Q_EP. The full block carries certified finite-q Puiseux-1/2 defective EP2 seeds at N=5,7,9 and nine loci classified defective EP2 at N=11; a scan over a grid of Q meets such points as spikes of the Petermann factor, whose heights belong to the grid (§The real-axis EP). For arbitrary odd N F89 proves the nullity-surplus count only; a defective seed at every larger odd N stays open. The toy 2×2 EP and the SEPARATE Σγ=0 gain-loss system's threshold, itself at two qubits per chain generically a second-order exceptional point on the real γ axis, remain distinct objects (`LocalGlobalEpLink`).

Q_EP = 2/g_eff is the anchor of the F86 family. F86b measures one common shape around the peaks, which in the two-level model follows from the rotation of its eigenvectors; F86c has the spatial mirror from the symmetry of the coupling; F86_block collects six routes to the dressed Q_peak values, none of which arrives.

---

## The real-axis EP: seeds and spikes

Does the full (n, n+1) block carry a defective EP of its own, where the toy 2×2 has one? At c = 2 it does, and at values of Q that are not 2/σ₀: on the real axis at N = 3, 4, 5, 7, 9 and 11, beside it at N = 6 and 8. F86a's c=2 (n=1) block and F89's (1,2) block are the same object, read at Q = 2q (GLOSSARY §q-and-Q: ‖L_F86(J)−L_F89(J/2)‖=0), and the points on the axis are F89's ([the path-k page](../../experiments/spectral/F89_PATH_K_DIABOLIC.md)).

**Real-axis defective seeds are certified at N=5,7,9 and classified at N=11.** The exact all-odd-N theorem is instead the endpoint-nullity surplus r(0⁺)−r(∞)=N−1. Turning that surrogate into a literal finite-q count drop and then a Puiseux-1/2 defective EP2 requires two further premises. At N=5,7,9 the drop is probed exactly and the character certified. At N=11 the surrogates are not the literal counts (four of the r(0⁺)=31 modes leave the axis at third order and four of the r(∞)=21 never reach it), yet the literal drop 27 → 17 = N−1 is measured, over the whole axis. The nine loci of F89's census read defective EP2, classified and uncertified; counted in finer steps the axis holds thirteen, two more inside the census's window and two beyond it ([§The real seed census](../../experiments/spectral/F89_PATH_K_DIABOLIC.md#the-real-seed-census-2026-07-02-the-pt-break-count-scan)). Beyond N=11 the drop as a count is open (at every resonant N the twinning degeneracy is proved over ℚ(i); the twins leaving the axis is measured at N=11 and 17 only), and so is the character.

**Counted in a strip along the axis.** The product D of all squared level differences of a reflection sector, its levels held at a rate taken out, is a polynomial in Q. A defective point, two levels with a single eigenvector and the branch point of a square root, is a simple zero of it; a crossing with two eigenvectors is a double zero. The winding of D around a box counts both, and [`f89_near_axis_count.py`](../../simulations/f89_near_axis_count.py) meets that number with points found one by one in every box of the strip 0.4 ≤ Re Q ≤ 6, |Im Q| ≤ 0.05:

| N | defective points per sector (of them on the axis) | the nearest ones beside the axis, in Q |
|---|---------------------------------------------------|-----------------------------------------|
| 4 | 4 (4) in each | none in the strip |
| 5 | R-even 2 (2), R-odd 6 (2) | 1.093414 ± 0.008234i |
| 6 | 8 (0) in each | 0.933673 + 0.000897i, 0.928790 − 0.003239i, 2.646093 + 0.008416i |
| 7 | R-even 21 (3), R-odd 19 (3) | 1.014486 ± 0.000004i, 1.843921 ± 0.002090i, 1.014538 ± 0.002155i |
| 8 | 32 (0) in each | 0.949335 + 0.000395i, 1.108709 − 0.000714i, 0.946590 − 0.001758i |
| 9 | R-even 58 (4), R-odd 53 (3) | 0.994522 ± 0.000085i, 0.997650 ± 0.000170i, 0.996454 ± 0.000596i |

At N = 6 and 8 the two sectors carry complex conjugate points, those of R-even are given, and that none of them is real is an exact certificate at uniform γ (the path-k page, which has the crossings too).

What holds a point on the axis is a mirror that conjugates and keeps a reflection sector. At N = 4 it is the palindrome, at odd N the sublattice sign K (K = Z on every second site, ρ ↦ KρK carries L to its complex conjugate); at N = 6 and 8 neither keeps a sector. The two can be told apart: a small ZZ term keeps the palindrome and breaks the sign, and the points of N = 4 stay real while those of N = 5 and 7 leave the axis; a small loss on the two end sites does the reverse ([`f86_two_rates_are_not_two_levels_gate.py`](../../simulations/f86_two_rates_are_not_two_levels_gate.py), section 8). A mirror holds one point; two that meet on the axis can leave it as a pair, as two near ones of N = 4 do between a ZZ term of 0.04 and one of 0.05 of the hopping (same section).

**The spikes of a sweep stand beside them.** The Petermann factor of a level, K = ‖l‖²‖r‖²/|⟨l|r⟩|² with its left and right eigenvectors l and r, grows as 1/|Q − Q*| towards such a point. Read on 121 points of Q from 0.5 to 4 in each reflection sector at N = 4..9, every local maximum above 52 has a defective point within 0.05 (the same script prints them all, with the distance of the levels). The tallest:

| N | K at the grid point Q (distance to the nearest Q*) |
|---|----------------------------------------------------|
| 4 | 1437.5 at 3.4750 (0.0014), 261.0 at 1.7250 (0.0101) |
| 5 | 1333.6 at 1.2875 (0.0014), 252.5 at 2.1625 (0.0073) |
| 6 | 337.9 at 0.9375 (0.0039), 196.0 at 1.5500 (0.0213) |
| 7 | 2384.7 at 1.8417 (0.0065), 1574.6 at 1.2000 (0.0008), 1473.4 at 1.8417 (0.0031), 1341.2 at 3.1833 (0.0016) |
| 8 | 795.4 at 2.0458 (0.0135), 580.0 at 1.9875 (0.0065) |
| 9 | 5948.9 at 1.0250 (0.0011), 5889.9 at 1.6958 (0.0022), 3636.3 at 0.9958 (0.0009), 2167.1 at 2.3083 (0.0061) |

The height belongs to the grid point, to how near it happens to lie, so no growth with N, no difference between odd and even N and no comparison with the K of another system can be read off it.

**Why a grid point shows simple eigenvalues there.** The two levels that meet at q* part as √|q − q*|. Half a grid step away, 0.0073 in q, they are already 0.43γ₀ apart at the N=5 seed q*=1.077615 and 0.50γ₀ at the N=9 seed q*=0.849011, and another level of the block, one of the other reflection sector, lies nearer to each of the two than its partner does (`compute/RCPsiSquared.Diagnostics.Tests/Foundation/F86aSeedMaskingTests.cs`). A search for close neighbours at the grid points passes the pair by. F89's count does not, unless a second point in the same step undoes the change, as at N=11: across q* the number of real levels changes by 2, however far from it the two grid points lie, and a bisection takes that to ~1e-7 ([`PathKMonodromyScout.FindRealDefectiveByCountChange`], gate `RealSeedCensusTests`).

**Not one of these points** is the toy 2×2's EP at Q_EP = 2/g_eff (a definition, g_eff := σ₀), with its time t_peak = 1/(4γ₀): the Abstract's "exceptional point where the two eigenvalues coalesce" is the toy's, not the full block's. Nor is the separate Σγ = 0 gain-loss threshold (`FRAGILE_BRIDGE`), at generic couplings and two qubits per chain a second-order exceptional point on the real γ axis where two imaginary eigenvalues meet in a Jordan block (K = 403 is one finite-offset reading of its K ∝ 1/δ).

**Open**, typed as `LocalGlobalEpLink`: how the block's points are related to the EP of the 2×2, whether one of them is where that EP goes when the coupling of its two modes to the rest of the block is switched on, and whether they have anything to do with the FRAGILE_BRIDGE threshold. Open as well, beyond N=11: whether the all-odd-N endpoint surplus produces literal finite-q drops with Puiseux-1/2 defective EP2 character.

---

## Statement 1 (EP mechanism). [Tier 1 for EP location and t_peak; 2-level reduction heuristic]

For a uniform N-qubit XY chain with Z-dephasing γ₀ at each site, the (n, n+1) coherence block contains c = min(n, N−1−n) + 1 pure dephasing rates 2γ₀·HD with HD ∈ {1, 3, ..., 2c−1} (F74; a rate 2γ₀·HD enters the block-restricted L as the eigenvalue contribution −2γ₀·HD). For each pair of adjacent channels at HD = 2k−1 and HD = 2k+1 (k = 1, ..., c−1), the two-level effective Liouvillian with inter-channel coupling J·g_eff, where g_eff := σ₀ is the top singular value of the inter-channel coupling block V_inter, the whole part of [H, ·] between the two rates ([`eq022_b1_step_i_svd_inter_channel.py`](../../simulations/eq022_b1_step_i_svd_inter_channel.py); for k = 1 the commutator norm ‖[Π_HD1, M_H]‖, F86e in [the hub](PROOF_F86_QPEAK.md)), has eigenvalues

    λ_±(k) = −4γ₀·k ± √(4γ₀² − J²·g_eff²)

The discriminant vanishes at the **exceptional point** (EP)

    J·g_eff = 2γ₀     ⟺     Q_EP = 2 / g_eff

At the EP, λ_±(k) = −4γ₀·k. The slowest mode (k = 1) gives the universal e-folding time

    t_peak = 1 / (4γ₀)

independent of c, N, n, and bond position.

**Tier label.** Q_EP = 2/g_eff and t_peak = 1/(4γ₀) are derived in the 2-level form, Tier 1. The reduction to it is **heuristic**: in the channel-uniform basis M_H_eff is diagonal (its off-diagonals are zero bond by bond, at every N and c: from any coherence a bond leads to the other rate twice or not at all, twice by the ket's hop and by the bra's with opposite signs, and an equal sum adds the two up; read at N=3..9 in `eq022_b1_channel_projection.py`), so the EP physics lives in the orthogonal complement. What gives the form is a pair of vectors: L compressed onto a top singular pair (u₀, v₀) of V_inter is exactly this 2×2 at every N when the sites flipped in u₀ are all even or all odd and v₀ goes with them, because the hopping turns the sign (−1)^(sum of the occupied sites) over and so puts nothing on the diagonal ([Slow-Mode R-Parity](../../experiments/spectral/SLOW_MODE_R_PARITY.md#the-block-1-2-on-its-own)). The compression leaves out what couples the pair to the rest of the block, and that is not small: 1.62 to 2.11 J at c = 2, N = 5..8, against the 2.77 to 2.84 J kept; at Q = 2/σ₀ the block has no eigenvalue within 1.18γ₀ of −4γ₀ ([`f86_two_rates_are_not_two_levels_gate.py`](../../simulations/f86_two_rates_are_not_two_levels_gate.py)). Two rates do not make two levels.

At N = 3 the block does hold two such levels, though not on the top pair: its reflection-odd half is two modes at the rate 2γ₀, eigenvectors of the light and of the hops each by itself, and beside them a 2×2 with the rates 2γ₀ and 6γ₀ and the coupling √2·J, λ² + 8γ₀λ + 12γ₀² + 2J² = 0 (the same script, section 9). The two meet at Q = √2, while 2/σ₀ = 2/√6 is 0.816. The palindrome, which at N = 3 pairs block (1, 2) with block (1, 1), carries this point to the [coherence horizon](../ANALYTICAL_FORMULAS.md#f2b) Q*(3) = √2.

---

## Proof of Statement 1 (EP mechanism)

This is elementary 2×2 matrix algebra applied to a Liouvillian sub-block.

### Setup

Let n be fixed, c = c(n, N), and consider the (n, n+1) coherence block of L = L_H + L_D with H = (J/2)·Σ_b (X_b X_{b+1} + Y_b Y_{b+1}) and L_D the uniform Z-dephasing dissipator at rate γ₀.

By F74 and F2b, at J = 0 the block-restricted L is diagonal with eigenvalues −2γ₀·HD for HD ∈ {1, 3, ..., 2c−1}, each with multiplicity ≥ 1. As J grows, H couples the rate channels to one another. Adjacent rate channels, those differing by Δ(HD) = 2, couple at first order in J (the bond flips two adjacent bits, changing HD by 0 or ±2). Non-adjacent channels (Δ(HD) ≥ 4) couple only at higher order in J.

### Two-level effective

Restrict to the subspace spanned by the two "slowest" relevant rate channels: HD = 2k−1 and HD = 2k+1 for some k ∈ {1, ..., c−1}. Within this subspace the effective Liouvillian, in a suitably chosen rate-channel basis, takes the form

    L_eff(k) = [ −2γ₀(2k−1)     iJ·g_eff   ]
               [  iJ·g_eff      −2γ₀(2k+1) ]

The diagonal entries are real-negative (rate channels at J = 0). Both off-diagonal entries carry the same imaginary sign +iJ·g_eff (not the opposite signs of a Hermitian matrix). This same-sign-imaginary structure is what produces an EP at finite coupling. Verified numerically: the opposite-sign pattern (+iJg, −iJg) gives discriminant 4γ₀² + J²·g_eff² with no EP; only the same-sign pattern produces an EP at J·g_eff = 2γ₀.

This 2-level form is "PT-phenomenology-like" (EP at finite coupling, spectral flow); the centered Liouvillian L_c has the exact Π P-type anticommutation `{Π, L_c}=0`, distinct from Bender-Boettcher PT. After Π²-sector resolution Π phase-normalizes to an involution, but the complete SRP class remains OPEN. The toy EP, the SEPARATE Σγ=0 threshold (two qubits per chain: generically an EP2 on the real γ axis) in [`FRAGILE_BRIDGE`](../../hypotheses/FRAGILE_BRIDGE.md), and the full block's real-axis seeds (certified at N=5,7,9, classified at N=11) are distinct objects. At arbitrary odd N only the endpoint-nullity surplus is closed; whether finite-q drops persist generically remains OPEN.

**Local vs global.** The shared algebraic substrate is real: the same-sign-imaginary 2×2 form and the Π P-type anticommutation of the centered L_c, read at two residuals of the F1 palindrome `Π · L · Π⁻¹ + L + 2Σγ · I = 0` (Σγ = N·γ₀ vs Σγ = 0, where the gain side cancels the loss side). This relation does not assign a global SRP class; the full irreducible-sector algebra remains OPEN. The toy 2×2, the Σγ = 0 gain-loss system, and the full Σγ = N·γ₀ block are three separate EP-carriers, not one EP seen three ways: the full block's own points are those of §The real-axis EP above, and the tallest values of the Petermann sweep (max K = 1333.6 / 337.9 / 2384.7 / 795.4 across N = 5..8, `compute/RCPsiSquared.Core.Tests/F86/F86PetermannProbe.cs:Probe_PetermannFineGrid_C2_VsN`) stand beside them. Encoded as `compute/RCPsiSquared.Core/F86/LocalGlobalEpLink.cs` (OpenQuestion Claim, with the four rows of that sweep).

(The heuristic-vs-Tier-1 split for this statement is in the Tier label of the Statement above.)

### Eigenvalues

L_eff(k) has

    Trace = −2γ₀(2k−1) + (−2γ₀(2k+1)) = −8γ₀·k
    det   = (−2γ₀(2k−1))·(−2γ₀(2k+1)) − (iJg_eff)·(iJg_eff)
          = 4γ₀²·(4k² − 1) − (i²J²g_eff²)
          = 4γ₀²·(4k² − 1) + J²·g_eff²

Eigenvalues λ_± = (Trace/2) ± √((Trace/2)² − det):

    (Trace/2)² − det = 16γ₀²·k² − 4γ₀²·(4k² − 1) − J²·g_eff²
                     = 4γ₀² − J²·g_eff²

Therefore

    λ_±(k) = −4γ₀·k ± √(4γ₀² − J²·g_eff²)

The discriminant vanishes when J·g_eff = 2γ₀, giving the EP at Q_EP = 2/g_eff and degenerate λ_± = −4γ₀·k. Beyond the EP the eigenvalues form a complex-conjugate pair around the real centre −4γ₀·k.

Numerical verification of this 2-level form: at α = J·g_eff = 2γ₀ the eigenvalues of `[[−2γ₀, +i·2γ₀], [+i·2γ₀, −6γ₀]]` coalesce at λ = −4γ₀ (verified by direct diagonalisation). For α > 2γ₀ they become λ = −4γ₀ ± i·√(α² − 4γ₀²).

The same 2 × 2 shape is written out in other settings of the repository, gathered in [The Double Root](../THE_DOUBLE_ROOT.md#one-2--2-in-many-settings).

### t_peak universality

The slowest mode is k = 1 with λ_±(1) = −4γ₀ at the EP. Its e-folding time is 1/(4γ₀). Higher k decay faster (1/(8γ₀), 1/(12γ₀), ...) and are masked by k=1 in the long-time observable. Therefore

    t_peak = 1/(4γ₀)

for any (c, N, n, bond position): the slowest k=1 EP sets the time of the 2-level model. ∎

---

## Pointers

**Hub:** [the Q-peak hub](PROOF_F86_QPEAK.md): three-theorem overview and the shared reference list.
**Sibling theorems:** [the universal-shape proof](PROOF_F86B_UNIVERSAL_SHAPE.md) (F86b), [the g-eff obstruction proof](PROOF_F86B_OBSTRUCTION.md) (the g_eff obstruction proof), [the F71-mirror proof](PROOF_F86C_F71_MIRROR.md) (F86c).
**Symmetry anchor:** [the PT-symmetry analysis](../../experiments/mirror/PT_SYMMETRY_ANALYSIS.md) (centered L_c has a Π P-type symmetry, NOT Bender-Boettcher PT; the complete irreducible-sector SRP class is open).
**Separate gain-loss crossing (Σγ=0):** [The Fragile Bridge](../../hypotheses/FRAGILE_BRIDGE.md) has its own exceptional point at generic couplings and two qubits per chain: at the real parameter γ_crit, in the first block of its Liouvillian to go unstable, two eigenvalues on the imaginary axis meet in a 2×2 Jordan block and leave the axis as a mirror pair, while exact λ ↔ −λ pairing survives; K=403 is one finite-offset reading of its K ∝ 1/δ. It is a DISTINCT gain-loss system, not a "global instance" of the full block-L.
**Empirical anchor:** [the three-bands Q-scale experiment](../../experiments/gamma/Q_SCALE_THREE_BANDS.md) Result 2 + Revision 2026-04-24.
**Seed source:** [F89 seed existence](../../experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md) + [the codimension-1 additivity proof](PROOF_CODIM1_BY_ADDITIVITY.md): all odd N carry the nullity-surplus count; finite-q Puiseux-1/2 defective EP2 seeds are certified at N=5,7,9 and classified at N=11 (literal drop measured there), with a defective seed at every larger odd N open.
**C# OOP layer:** `compute/RCPsiSquared.Core/F86/` carries `TPeakLaw`, `QEpLaw`, `TwoLevelEpModel` (parametrised by k), `LocalGlobalEpLink` (OpenQuestion, with the four rows of the Petermann sweep). CLI: `rcpsi inspect --root f86 --with-measured`.
