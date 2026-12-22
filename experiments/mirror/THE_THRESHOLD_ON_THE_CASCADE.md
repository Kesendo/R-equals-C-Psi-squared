# The Threshold on the Cascade: Three Modes Whose Frequencies Must Cancel

**Date:** 2026-12-22
**Authors:** Thomas Wicht, Claude
**Status:** This page is about the *leak*: the shift of W's eigenvalue to second order in a weak Z field ε, divided by ε² and by the share of W behind that field. All bonds are J, all transverse fields h, and the field stands n sites before the last one. Proved: for h/J < 1/(2n + 1), and an end field in a window around J, the leak is at most a constant times γ·x^{2s}, with γ the strength of the light, s the distance to it and x < 1 in closed form (Theorem 1). Proved for n = 1 and weaker end fields: an exponential bound as long as the condition of Theorem 2 holds. Proved for an end field J and no light: the determinant that gives the leak is the same for the last sites and for a counterpart at the first ones. Measured, with an end field J except where Theorem 2 is named: that x² per site is the true rate, for n = 1 and weak light; that above the threshold, for h < J, the leak comes closer to the value of the chain without light as the chain grows, and that this value is not zero, next to the last site at five ratios h/J and inside the chain at three, at γ = 0.5J and at one ratio also at 0.1J and 2J; that the leak does not fall at four end fields for which the condition of Theorem 2 fails; that for h > J it falls with the length at the three ratios read above h/J = 2n + 1 and not at the three read below, for n = 1 and 2.
**Script:** [`ising_cascade_threshold.py`](../../simulations/ising_cascade_threshold.py) → [`ising_cascade_threshold.txt`](../../simulations/results/ising_cascade_threshold.txt), about half a minute. "Stage A" to "stage G" below are its parts, D in four pieces; its PASS lines are checks, its indented lines readings. "Stage H" is a part of the cascade page's script, [`ising_cascade_one_lit_end.py`](../../simulations/ising_cascade_one_lit_end.py).

## What this is about

[The cascade on the Ising chain](THE_CASCADE_ON_THE_ISING_CHAIN.md) is about a chain of qubits. Neighbours are coupled along Z with the strength J, every site feels a transverse field h along X, and the last site also a field along Z. Light falls on the first site alone. Light here means dephasing: at that site, and nowhere else, it makes some of the operators on the chain fade. An operator that evolves without changing its shape fades at one rate and turns at one frequency. The rates of all of them come in pairs that add up to the same number, and that is the palindrome. One operator, W, is the reason for it: it commutes with the energy of the chain and anticommutes with the operator through which the light acts. W itself fades at the fastest rate there is and turns at the frequency zero. Its partner is the identity, which does not change at all.

One more field along Z, on any site before the last, breaks the palindrome, however weak it is. W then fades a little more slowly, and since the identity still does not fade, the two no longer add up. This page asks how large that shift of W is when the weak field sits close to the unlit end and the chain between it and the light is made longer and longer. Three things hold throughout this opening. The weak field is so weak that only the square of its strength counts. The field on the last site is as strong as the bonds; weaker ones have [a section of their own](#a-weaker-end-field). And h is smaller than J.

Part of the answer is on that page already. W is strongest at the light and thins out along the chain, so a field far from the light touches only a small share of it, on a long chain smaller by (h/J)² with every site. For that reason alone the shift shrinks in the long run. The question here is what happens to the share that is touched: how large is the shift, divided by this share and by the square of the weak field? We call that the leak, because the weak field lets W run off into other motions of the chain, and those fade more slowly.

The leak has a threshold. Put the weak field on the last site but one. If h is less than a third of J, the leak goes to zero as the chain grows: the distance protects a second time. That is proved here. Above a third the leak does not go to zero at any ratio that was read. There it swings around a value that depends on h/J and no longer on the length, and the longer the chain, the closer it stays to it. The nearer h is to a third of J, the longer the chain has to be before that shows.

Three modes are the reason. A mode is a motion of the chain with one frequency of its own, and the frequency of W is zero. The weak field turns W into a sum of products, each of three other modes. Their frequencies lie between 2(J − h) and 2(J + h), each with a plus or a minus, for the two senses in which a mode can turn. W can only leak into three of them if together they turn as little as W does, so the three signed frequencies have to add up to zero. The best try is two slow ones against a fast one, 4(J − h) against 2(J + h), and it succeeds from h = J/3 on.

Below that the three still run along the chain and one of them reaches the light. Nothing fades anywhere else, so how fast W fades can only change by what happens there. But summed over time, what the mode does there with one sign it undoes with the other. What is left of the sum is a motion at a frequency that the chain does not carry, and such a motion gets weaker by the same factor from site to site. That factor is worked out here. It reaches 1, no weakening at all, exactly at the threshold.

With the weak field one site further in there are five modes and the threshold is 1/5, then seven and 1/7, and so on. Below these the fall is proved for every number of modes. Above them the leak was read for three and five modes, and for more only in the middle of a chain.

<!-- STAGE 0 SWEEP RECORD (for us, not for the reader: hidden on GitHub, read by every session, agent and hook)

- experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md: the chain, W, formula (3), the flat values; its own sweep record holds the stores for the chain itself. simulations/ising_cascade_one_lit_end.py stage H: the table of The count.
- docs/CAUGHT_ERRORS.md, entry of 2026-12-22 on the cascade: a wrong reason for the threshold (that the disturbance cannot spread along the chain; it does, the integral cancels); near end and far end are words for the spectrum and never for the chain.
- docs/proofs/PROOF_NODE_PAIR_RESOLVENT.md: the resolvent of an open chain in cofactor form, at an eigenvalue; ours is at a frequency off the band. simulations/node_pair_resolvent.py, NodePairResolventClaim.
- experiments/dynamics/THE_CRACKED_BELL.md (F160), docs/proofs/PROOF_CRACKED_RING_EXACT_CURVE.md, compute/MirrorWorld/Crack.cs (DepartedLevels): levels that leave a band through one altered bond, E = 2J cos k at complex k; uniform ring there, alternating chain with an altered last hop here; linked in the section on the weaker end field.
- experiments/seats/THE_SPACINGS_AT_ONE_LIT_SEAT.md: an altered first coupling at the light, read for level spacings.
- experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md (Z₃), docs/proofs/PROOF_F129_LEVEL_COLLISION_LAW.md, compute/MirrorWorld/Seed.cs: three or six one-particle energies that add up to zero, a matter of arithmetic at fixed N there, of band edges here.
- docs/proofs/PROOF_WEIGHT1_DEGENERACY.md ("a golden rule each way"), docs/ANALYTICAL_FORMULAS.md F50: rates of second order in H over γ at strong light, of first order in γ at weak light; here second order in the field and first in γ.
- docs/carbon/POLYACETYLENE_F92_INHERITANCE.md: the alternating (SSH) coupling pattern as an input, no edge state computed.
- docs/WHERE_T_GOES.md: a time integral as a resolvent.
- compute/RCPsiSquared.Core/Symmetry/IsingChainCascadeClaim.cs: points here from the node on what is not typed.
- docs/LITERATURE_REVIEW_2026Q2.md: one line on edge-spin coherence in Ising and XYZ chains (arXiv:1701.00797).
- Outside, the passages used read at the source: arXiv:2305.11325, 2305.04980. By a scout, not used in the text: 1704.08703 (sectors of m and m + 1 excitations overlap, a condition of the same form with an unspecified constant), 1701.00797 and 2305.16382 (1/3 there is a ratio of two Ising couplings, not h/J), 1912.05546, 2002.00098, 2009.00057, 2202.12908 (two bulk fermions into four, at 1/3), 1805.10060 (dephasing on the last site only, a rate as (h/J)^{2L} for the unperturbed mode), 1507.06117.

Adjacency: THE_CRACKED_BELL and this page both let a level leave a band by altering one coupling; the shared relation is the decaying solution with E given by z + 1/z. The page there does not point here.

Searched without a hit: hypotheses/, reflections/, recovered/, docs/GLOSSARY.md, fw.Confirmations, compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs (its line on the cascade names the closed form only), the witnesses in compute/RCPsiSquared.Diagnostics/ beyond IsingChainCascadeWitness (the integral at small N).
-->

## The setting

Everything is taken over from [the cascade](THE_CASCADE_ON_THE_ISING_CHAIN.md#the-cascade), with equal couplings J, h > 0. The chain has N sites, bonds J·Z_kZ_{k+1}, a field h·X_k on every site, a field a·Z_{N−1} on the last, and light along Y on site 0 at the rate γ. In the strings S_k and T_k it is one particle hopping on a row of 2N + 1 places,

    S₀ –h– T₀ –J– S₁ –h– T₁ –J– … –h– T_{N−1} –a– S_N,

each hop with twice the strength written on it. Let A be the matrix of these hops. It is antisymmetric, so without light every mode only oscillates. On products of an even number of strings, and every operator is a sum of such products, the light damps exactly those that contain T₀ ([shown there](THE_CASCADE_ON_THE_ISING_CHAIN.md#the-mirror-as-a-complement)). For one particle that is C = A − 2γ|T₀⟩⟨T₀|. W is the mode at frequency zero; it stands on the places S_k alone, so it has no part on T₀. As an operator it fades at the rate 2γ, the fastest there is.

The weak field ε·Z_s stands on the site s = N − 1 − n, with n ≥ 1. It moves W's eigenvalue from −2γ to −2γ + δ, δ = ε²·w_s·r_s + O(ε³), where w_s is the share of W behind the field, Σ_{k>s} c_k²/Σ_k c_k² in the coefficients of W, and by [formula (3) there](THE_CASCADE_ON_THE_ISING_CHAIN.md#a-field-before-the-last-site)

    r_s = 4 ∫₀^∞ det[Eᵀ e^{Ct} E] dt.      (1)

The 2n + 1 columns of E are an orthonormal basis of the 2n + 2 places from T_s to S_N with one direction taken out, the part of W on them. So r_s, the *leak*, is the shift for a full share of W: it adds up, over all times, how much of the product of these 2n + 1 directions is still in place. It is positive ([shown there](THE_CASCADE_ON_THE_ISING_CHAIN.md#a-field-before-the-last-site)), so the shift is always toward slower fading.

## The count

Let a = J. For h < J the frequencies of the hopping chain, W's zero aside, fill the band from 2(J − h) to 2(J + h), with both signs. The field turns W into a sum of products of 2n + 1 modes each. An odd number 2n + 1 of band frequencies can cancel when n + 1 of the lowest are balanced by n of the highest, (n + 1)(J − h) ≤ n(J + h), that is

    h/J ≥ 1/(2n + 1).

For h > J the band runs from 2(h − J) to 2(h + J), and the same count, with h and J exchanged, lets them cancel only up to h/J = 2n + 1. At a = J the lit chains follow it: the leak falls with the length at h/J = 3.1 and 3.5 for n = 1 and at 5.5 for n = 2, and does not at 2 and 2.5, and at 3.5 (stage D4). The rest of this page is about h < J.

What the field makes of W can also be read from the other side, as 2s + 1 modes of the part before the field together with W, since the product of all strings is a multiple of 1. Both readings are of one operator, so W can leak into the chain only if both conditions hold, and the smaller of s and N − 1 − s decides. Here the light is far and the field near the last site, so that is n. (On the cascade page n stands for the smaller of the two.) Far inside a long chain both numbers are large and the condition always holds in the end.

The table is r_s for J = a = 1 and γ = 0.5 (stage H), with the x² of Theorem 1 where there is one. The small values come from a linear solve whose result is a square, so nothing cancels in it.

| n | h/J | x² | r_s at N = 6, 10, 14, 18, 22, 30, 40 |
|---|---|---|---|
| 1 | 0.30 | 0.274 | 7.5·10⁻⁶, 3.5·10⁻⁹, 3.7·10⁻¹², 6.7·10⁻¹⁵, 1.6·10⁻¹⁷, 1.5·10⁻²², 1.2·10⁻²⁸ |
| 1 | 0.32 | 0.446 | 1.7·10⁻⁵, 2.6·10⁻⁸, 1.3·10⁻¹⁰, 1.3·10⁻¹², 1.8·10⁻¹⁴, 7.0·10⁻¹⁸, 6.6·10⁻²² |
| 1 | 0.33 | 0.670 | 2.6·10⁻⁵, 7.7·10⁻⁸, 1.0·10⁻⁹, 3.2·10⁻¹¹, 1.7·10⁻¹², 1.0·10⁻¹⁴, 4.0·10⁻¹⁷ |
| 1 | 0.34 | | 4.0·10⁻⁵, 2.5·10⁻⁷, 1.2·10⁻⁸, 2.4·10⁻⁹, 2.0·10⁻⁹, 1.5·10⁻⁸, 1.1·10⁻⁸ |
| 1 | 0.35 | | 6.1·10⁻⁵, 9.6·10⁻⁷, 4.0·10⁻⁷, 2.0·10⁻⁶, 1.9·10⁻⁶, 2.3·10⁻⁶, 1.3·10⁻⁶ |
| 1 | 0.42 | | 1.7·10⁻³, 4.3·10⁻³, 4.8·10⁻³, 4.6·10⁻³, 4.3·10⁻³, 4.2·10⁻³, 4.3·10⁻³ |

At 0.34 the fall stops near N = 20, and from there to N = 40 the values wander between 1.7·10⁻⁹ and 4.4·10⁻⁸; at 0.35 they lie between 0.7·10⁻⁶ and 3.2·10⁻⁶ from N = 16 on. What longer chains do is [below](#above-the-threshold). For n = 2 the values at 0.15 and 0.18 fall at every even length up to N = 16, to 1.7·10⁻²³ and 1.1·10⁻²⁰, while at the even lengths from N = 12 to 18 those at 0.23 stay between 1.0 and 1.3·10⁻¹⁰ and those at 0.30 near 6.9·10⁻⁵.

The amplitude in (1) dies away in time on both sides of the threshold: at N = 60 and n = 1 it is below 10⁻⁴ of its first value from t = 30 to t = 40, where the reading ends, at 0.30 and at 0.42. What differs is the integral. The amplitude swings through zero as it dies, and below the threshold the integral loses with one sign what it gathers with the other (stage H).

## Below the threshold

**Theorem 1.** Let n ≥ 1, (2n + 1)h < J, s = N − 1 − n ≥ 0 and J(J − h) ≤ a² ≤ J(J + h), which includes a = J. Then for every γ > 0

    0 < r_s ≤ 32γ·K²·x^{2(s+1)}/h²,      x + 1/x = (J² − (4n² − 1)h²)/(Jh),  0 < x < 1,      (2)

with K = (n + 1) + ⅔·n·√(n + 1). For a = J the 32 may be replaced by 8.

At fixed n the leak therefore goes to zero as the chain grows, at least as fast as x^{2s}. At h = J/(2n + 1) the right side of the second equation is ((2n + 1)² − 4n² + 1)/(2n + 1) = 2, which is x = 1. For the three modes, n = 1, it reads x + 1/x = (J² − 3h²)/(Jh).

*Proof.* **1. W stays out.** Since W has no part on T₀, it is a null vector of C from the right and from the left, and the directions across W are carried into directions across W. The columns of E are such directions. So everything happens on antisymmetrised products of p = 2n + 1 directions across W. On these let A_p be the action of A on one factor at a time, P the projection onto the products that contain T₀, and Φ the product of the columns of E. Then e^{Ct} acts on each factor as e^{(A_p − 2γP)t} acts on the product, and all modes across W decay ([shown there](THE_CASCADE_ON_THE_ISING_CHAIN.md#the-mirror-as-a-complement)), so (1) is r_s = 4⟨Φ, y⟩ with (A_p − 2γP)y = −Φ. A_p is antisymmetric and contributes nothing to ⟨Φ, y⟩, which leaves r_s = 8γ|Py|².

**2. The weak-light value is an upper bound.** Suppose A_p has an inverse G. Then y = −GΦ + 2γGPy, so (1 − 2γPGP)Py = −PGΦ. PGP is antisymmetric, so 1 − 2γPGP shortens no vector, and

    r_s ≤ 8γ|PGΦ|².      (3)

The right side is what the leak is to first order in γ, and stronger light stays below it. What has to be shown is that G reaches from the block to T₀ only weakly.

**3. The band, at every length.** A leads from places T to places S and back. On the N places T_k let M = −A²/4: the diagonal is J² + h², on the last place a² + h², and beside it stands Jh, up to a sign. For any t,

    ⟨t, Mt⟩ − (J − h)²|t|² = Jh·[t₀² + Σ_k (t_k ± t_{k+1})²] + (Jh + a² − J²)·t_{N−1}²,

and (J + h)²|t|² − ⟨t, Mt⟩ is the same with the other sign in the bracket and Jh − a² + J² at the end. For a in the window neither is negative. The modes across W are the 2N modes with frequencies ±2√μ, μ running through the eigenvalues of M, so all of them lie in the band ±[2(J − h), 2(J + h)].

**4. The other 2n modes push the last one off the band.** Take 2n different modes, j of them with positive frequency. Half the sum of their frequencies lies within 2nh of 2(j − n)J. For j = n its size is at most 2nh < J − h. For j ≠ n it is at least 2J − 2nh > J + h. So twice this number is never a frequency of the chain, with either sign. In particular no 2n + 1 frequencies cancel, and G exists.

**5. One mode goes, the others stay.** In a product that contains T₀ one factor has gone to T₀ and the other 2n have not. Write Φ as an antisymmetric tensor, Φ = (2n + 1)^{−1/2} Σ_i ± e_i ⊗ Φ_i, where e_i is a column of E and Φ_i the product of the others. The part of GΦ with T₀ in the first factor has the length |PGΦ|/√(2n + 1), and on e_i ⊗ Φ_i, with Φ_i sorted by the sum ω of its 2n frequencies, G is the inverse of A + iω on the first factor. By step 4 that inverse exists across W, also when the first factor meets a mode that Φ_i already holds. So

    |PGΦ| ≤ Σ_i max_ω |⟨T₀, (A + iω)⁻¹e_i⟩|,      (4)

ω running through the sums of 2n frequencies.

**6. Off the band the chain does not carry.** Put e = ω/2 and |e² − J² − h²| = 2Jh·cosh θ with θ > 0. The first row of (M − e²)⁻¹ has a closed form, as for any chain with equal couplings except at one end. With U_m = sinh((m + 1)θ)/sinh θ and κ = (a² − J²)/(Jh) in the gap, κ = (J² − a²)/(Jh) above the band,

    |(M − e²)⁻¹|_{0k} = (U_{N−1−k} + κU_{N−2−k}) / (Jh·(U_N + κU_{N−1})) ≤ 2e^{−(k+1)θ}/(Jh),      (5)

since |κ| ≤ 1; for κ = 0 the 2 is not needed. Now there are two kinds of columns.

- *The n + 1 places T_k, k ≥ s.* Here |⟨T₀, (A + iω)⁻¹T_k⟩| = ½|e|·|(M − e²)⁻¹|_{0k} ≤ |e|·e^{−(k+1)θ}/(Jh). In the gap |e| and e^{−θ} both grow with |e|, so the largest value belongs to |e| = 2nh. There 2cosh θ = (J² + h² − 4n²h²)/(Jh), so e^{−θ} = x, and the bound is (2n/J)·x^{k+1} < x^{k+1}/h. Above the band |e|·e^{−(k+1)θ} falls with |e|, because dθ/d|e| = |e|/(Jh·sinh θ) and Jh·sinh θ < Jh·cosh θ < e². So the largest value belongs to |e| = 2J − 2nh. There 2cosh θ exceeds the value in the gap by 2(J − (2n − 1)h)(J − (2n + 1)h)/(Jh) > 0, so e^{−θ} < x, and the bound is below 2x^{k+1}/h. In both cases it is at most 2x^{s+1}/h.
- *The n combinations u of the places S_{s+1}, …, S_N across W.* Au stands on the n + 1 places T_s, …, T_{N−1} and has at most the length 2(J + h). Hence |⟨T₀, (A + iω)⁻¹u⟩| = ¼|Σ_k (Au)_k·(M − e²)⁻¹_{0k}| ≤ ¼·√(n + 1)·2(J + h)·2x^{s+1}/(Jh) ≤ (4/3)·√(n + 1)·x^{s+1}/h, as J + h < 4J/3.

Together (4) is at most 2K·x^{s+1}/h, and (3) gives (2). ∎

Stage A checks the identities of steps 3 and 6 in fractions. Stage B follows steps 4 and 6 on finite chains for n = 1, 2 and 3 and step 2 for n = 1 and 2, with end fields at both edges of the window and at J.

**What x says.** (The cascade page writes x for (h/J)²; here x is the number in (2).) For n = 0 the formula would give x = h/J, the factor by which W itself falls from site to site; at frequency zero nothing runs along this chain. The 2n modes that stay behind move the frequency of the one that travels toward the edge of the band, by up to 4nh when half of them turn each way, which is the case that comes nearest. The nearer it comes, the further the mode reaches. For small h/J that changes little and x is close to h/J.

**The bound has the right rate.** For n = 1, a = J and weak light, the leak divided by x^{2(s+1)} leaves only a power of the length, and that power goes to −3. Between N = 200 and 400 it is −3.00, −3.04, −3.08 and −3.27 at h/J = 0.1, 0.2, 0.3 and 0.33, and at the last three its distance from −3 halves with every doubling of N (stage C). The reason, as an argument and not a proof: the two modes that stay behind have to sit at the two edges of the band to bring the third as near as possible. Away from its edge by a wave number k, such a mode costs a factor e^{−const·N·k²}, and its weight at the end of the chain begins as k². That makes N^{−3/2} for each of them. The constant in (2) is far from sharp: for n = 1 and 2 and up to 8 sites the leak stays more than a thousand times below the bound (stage B).

## Above the threshold

Let a = J and h < J, take the light away and let the chain have no end on that side. The frequencies then fill the band and nothing stands outside it. The determinant in (1) is ∫ cos(Ωt)·ν(Ω) dΩ, where ν(Ω) ≥ 0 is the weight of Φ at the total frequency Ω, continuous because 2n + 1 continuous densities of the band are folded into it, and

    4 ∫₀^∞ det[Eᵀ e^{At} E] dt = 4π·ν(0).

This is the golden rule of quantum mechanics: a state leaks into a continuum at a rate set by the continuum's weight at the state's own frequency, here zero. By the count ν vanishes around zero below the threshold. Neither a length nor the light is left in this number. For n = 1 it is below 10⁻¹³ at h/J = 0.30, 0.32 and 0.33, where the count says zero, 7·10⁻¹² at 0.335 and 1.36·10⁻⁸ at 0.34 (stage D4).

The lit chains come closer to it as they grow. That is read here, at the γ of the tables, and not proved. Next to the last site, n = 1, the lit value swings around the one without light, and the swings get smaller. The table has the largest distance between the two over every length in three ranges (stages D1 and D3):

| h/J | γ | without light | N = 22 to 38 | N = 44 to 76 | N = 84 to 116 |
|---|---|---|---|---|---|
| 0.34 | 0.5 | 1.361·10⁻⁸ | 226 % | 65 % | 51 % |
| 0.35 | 0.5 | 1.721·10⁻⁶ | 55 % | 27 % | 16 % |
| 0.42 | 0.5 | 4.286·10⁻³ | 5.5 % | 3.1 % | 1.5 % |
| 0.42 | 0.1 | 4.286·10⁻³ | 36 % | 21 % | 13 % |
| 0.42 | 2 | 4.286·10⁻³ | 21 % | 12 % | 9 % |
| 0.6 | 0.5 | 0.1810 | 0.7 % | 0.3 % | 0.1 % |
| 0.8 | 0.5 | 0.4953 | 0.3 % | 0.1 % | 0.04 % |

It goes slowly close to the threshold, and more slowly at γ = 0.1 and 2 than at 0.5.

Inside the chain the two come together much sooner. Here the field stands on the middle site, s = N/2 and n = s − 1. Each entry is the value without light at this n, and how far the lit chain is from it (stage D2, γ = 0.5):

| h/J | n = 4, N = 10 | n = 6, N = 14 | n = 8, N = 18 | n = 29, without light |
|---|---|---|---|---|
| 0.3 | 3.069·10⁻⁴, 0.6 % | 3.300·10⁻⁴, 4·10⁻⁵ of it | 3.304·10⁻⁴, 7·10⁻⁸ | 3.304·10⁻⁴ |
| 0.6 | 0.6620, 1·10⁻⁵ of it | 0.6872, 4·10⁻⁹ | 0.6904, below 10⁻¹² | 0.6909 |
| 0.8 | 1.524, 1·10⁻⁶ of it | 1.670, 2·10⁻⁹ | 1.724, below 10⁻¹² | 1.760 |

The last column is what the flat values of [the cascade page](THE_CASCADE_ON_THE_ISING_CHAIN.md#distance-and-length) go to well inside a chain, where r_s depends neither on the distance nor on the light.

**The first sites and the last.** Without light and at a = J, M has J² + h² on every place and the same number beside it all along, so the row of places T can be turned round, T_k into T_{N−1−k}. The last sites then change places with the first. The block of the field Z_s is made of T_s, …, T_{N−1} and of the images under A of T_{s+1}, …, T_{N−1}; these images stand on the places S_{s+1}, …, S_N and are perpendicular to W, because AW = 0. Turned round it becomes T₀, …, T_n with the images of T₀, …, T_{n−1}, which stand on S₀, …, S_n and are perpendicular to W as well. This is the block of another weak term, the product X₀X₁⋯X_n of the first 2n + 2 strings: its commutator with W is the product of these same directions. Turning the row round leaves every power of A between the directions unchanged, so the determinant in (1) is the same for both blocks at every time. ∎ Stage G1 has it in whole numbers for n = 1, 2 and 3; at a = J + 1 it fails. It is not a statement about a Z field near the first site, whose block is another one.

## A weaker end field

In the window of Theorem 1 no mode leaves the band. For 0 < a² < J(J − h) one pair does, once the chain is long enough. On a chain without end on the lit side it stands at ±ω_a,

    ω_a = 2a·√((J² − h² − a²)/(J² − a²)),

and it sits at the last sites. To see it, turn the sign of every second place T, so that Jh stands beside the diagonal of M. A solution of Mt = μt that changes by the factor z with every step toward the light needs μ = J² + h² + Jh(z + 1/z) inside the chain and μ = a² + h² + Jhz on the last place, so z = −Jh/(J² − a²). For a < J this has |z| < 1 exactly below the window, and ω_a = 2√μ runs from zero at a = 0 to the edge of the band, 2(J − h), at the edge of the window. Above the window, a² > J(J + h), the same formula gives a pair above the band (stage E, both). Such a decaying solution is also how [the cracked ring](../dynamics/THE_CRACKED_BELL.md) lets two levels leave its band, through one strengthened bond. Below the window three modes have another way to cancel: this one against two of the band with opposite signs, whose frequencies differ by at most 4h.

**Theorem 2.** Let n = 1, s = N − 2, 3h < J, 0 < a² < J(J − h) and ω_a > 4h. With g = min(2(J − 3h), ω_a − 4h) and Q = 6(J + h),

    r_s ≤ (32γ/g²)·((Q − g)/(Q + g))^{2s}.

*Proof.* Steps 1 and 2 hold as they stand. On a chain of N sites M is a corner of the matrix of the endless chain, so its eigenvalues are not below ω_a²/4; and adding J² − a² on the last place gives the matrix at a = J, so at most one eigenvalue lies below (J − h)². Above, (J + h)² holds as before. So besides the band there is at most one pair ±ω with ω_a ≤ ω < 2(J − h). Three different frequencies then add up to at least 2(J − 3h) in size if all lie in the band; to at least ω_a − 4h if one is ±ω and the others have opposite signs; to more than 2(J − h) if one is ±ω and the others have the same sign, or if ω and −ω are both there. So all eigenvalues of A₃ have a size between g and Q. A polynomial in A₃ of degree below 2s brings none of the three factors to T₀, because every step moves one factor by one place and T_s is 2s places away. So for s ≥ 1 |PGΦ| is at most the largest distance between 1/Ω and any odd polynomial of degree 2s − 1 on g ≤ |Ω| ≤ Q, and Chebyshev's polynomials bring that below (2/g)·((Q − g)/(Q + g))^s. For s = 0 it is at most 1/g. Now use (3). ∎

For small h the condition ω_a > 4h asks for an end field a little over twice the transverse field. The edge, ω_a = 4h, lies at a/J = 0.304 for h/J = 0.15 and at 0.410 for h/J = 0.2. The leak on both sides of it, for n = 1 (stages E and F, γ = 0.5):

| h/J | a/J | r_s at N = 6, 14, 22, 30 |
|---|---|---|
| 0.15 | 0.26 | 1.3·10⁻¹, 9.0·10⁻², 4.3·10⁻¹, 4.1·10⁻¹ |
| 0.15 | 0.34 | 2.0·10⁻⁴, 1.4·10⁻⁹, 3.0·10⁻¹⁴, 8.9·10⁻¹⁹ |
| 0.2 | 0.37 | 1.6·10⁻², 2.9·10⁻², 8.0·10⁻², 1.1·10⁻¹ |
| 0.2 | 0.45 | 2.6·10⁻⁴, 6.3·10⁻⁹, 4.6·10⁻¹³, 4.6·10⁻¹⁷ |

At a = 0 the pair stands at zero and nothing is forbidden, which is the case without an end field on the cascade page.

## Beside the literature

The threshold for three modes is in the literature on edge modes. Yeh, Cardoso, Korneev, Sels, Abanov and Mitra (2023, [arXiv:2305.11325](https://arxiv.org/abs/2305.11325)) take this chain without light and disturb the zero mode at the first site, where it is strongest, by a coupling J_z on the first two sites, X₀X₁ in our letters. That is a product of four strings, S₀T₀S₁T₁, and its commutator with the zero mode leaves three modes, as our field does on the last site but one. They state the same balance, 2(1 − g) = 1 + g with g our h/J, and that second-order perturbation theory cannot meet it for g < 1/3. For g = 0.6 they compute the rate at which the zero mode's autocorrelation fades and print 0.16·J_z². Turned round, [the first sites for the last](#above-the-threshold), this is our number too: the value without light at n = 1 and h/J = 0.6, 0.1810, times the share 1 − g⁴ = 0.8704 that the zero mode has on the first two sites, is 0.1575 (stage G2). Their chain has no Z field on its last site, but on a long chain the first sites do not feel that. The effect points the other way: there a mode that would last begins to fade, here W, which fades at the full rate, is slowed. What happens at small g they leave to future studies. A chain with light at one end is not in the paper, nor is the balance for five modes and more.

Yeh, Rosch and Mitra (2023, [arXiv:2305.04980](https://arxiv.org/abs/2305.04980)) disturb a periodically driven Ising chain on every bond and find up to 4m − 1 modes of the bulk at the order J_z^{2m}. There the number of modes grows with the order, here with the distance from the last site, at second order. Their count carries a warning for ours: at higher orders in ε a field can bring in more than 2n + 1 modes. So below the threshold a shift of higher than second order may be left that is not covered by this page.

## Open

- **Beyond second order in ε,** where more modes come in and lower thresholds are to be expected.
- **Above the threshold:** for h < J a proof that the leak of the lit chain goes to the value of the chain without light, and that this value is not zero at any h/J > 1/(2n + 1).
- **The power N⁻³** is measured for n = 1 and argued, not proved. For n > 1 it was not read.
- **h = J,** where the band closes its gap and every count is allowed, and **h > J,** where the count, with a = J, closes again at h/J = 2n + 1: read on both sides of it, not proved.
- **End fields below the window for n > 1,** neither proved nor read here.
- **Uneven couplings,** and end fields above the window, where a pair stands above the band.
- **A field near the light,** the same count read from the other side. The light is then close, and at small h/J its own part is the larger one for many sites.
