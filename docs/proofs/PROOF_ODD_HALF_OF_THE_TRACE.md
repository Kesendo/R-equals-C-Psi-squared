# PROOF: the odd half of the trace, and the sign of the first odd power sum

**Status:** Tier 1 derived, registered as [F174](../ANALYTICAL_FORMULAS.md#f174).
**Date:** 2026-12-15
**Authors:** Thomas Wicht, Claude (Anthropic)
**Statement:** Let L(ρ) = −i[H, ρ] + 𝒥(ρ) − ½{K, ρ} with H Hermitian, 𝒥(ρ) = Σ_j γ_j J_j ρ J_j† at rates γ_j > 0 and K = Σ_j γ_j J_j†J_j, and let the jump part satisfy

  (i) K = σ·1, a multiple of the identity;
  (ii) 𝒥 is self-adjoint in the Hilbert-Schmidt product, Σ_j γ_j J_j ρ J_j† = Σ_j γ_j J_j† ρ J_j for every ρ;
  (iii) Tr 𝒥 = Σ_j γ_j |Tr J_j|² = 0, every jump traceless.

Let μ = Tr L / dim be the mean of the spectrum, dim = d² the dimension of the operator space on a Hilbert space of dimension d, and p_k = Tr(L − μ)^k its centred power sums. Then for every t ≥ 0

  g(t) = Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} = Σ_λ 2·sinh(t(λ − μ)) = 2·Σ_{m odd} S_m(t) ≥ 0,

S_m(t) ≥ 0 the part of the trace with m jumps, a sum of squared moduli of traces (below). So the first odd p_k that is not zero is positive. These premises hold for Pauli strings other than the identity at positive rates, every traceless Hermitian involution, traceless unitary jumps that come with their adjoints at equal summed rates (F172's clock pair among them), and lists that are none of these, such as loss and gain on one qubit at equal rates; they are properties of 𝒥 and K, the same for every list of jumps giving them. Each premise can fail alone and take the sign with it: a traceless Hermitian jump with J² not a multiple of 1 breaks (i) alone, a traceless unitary jump such as (P + iQ)/√2, P and Q distinct commuting strings, without its adjoint (ii) alone, a Hermitian involution with a trace such as diag(1, 1, 1, −1) (iii) alone, and each can give a negative first odd moment.

**Depends on:** the Dyson series and the trace of the map ρ ↦ XρY, Tr X·Tr Y; nothing of the registry.
**Live:** `inspect --root oddhalf` (`OddHalfOfTheTraceWitness`, typed as `OddHalfOfTheTraceClaim`): the first odd p_k that is not zero, with its order and sign, read exactly over ℚ(i) on two qubits, positive in the class and negative where premises fail.
**Search:** [`odd_half_sign_search.py`](../../simulations/odd_half_sign_search.py) (`python simulations/odd_half_sign_search.py`, seconds; `--full` for §2's table, under a minute), exact over the Gaussian integers and seeded.

<!-- STAGE 0 SWEEP RECORD (2026-12-15). Two survey agents swept the stores by name and by primitive (the F-registry, docs/proofs, experiments with the null results, the OpenArcs registry, fw.Confirmations, the glossary, docs/CAUGHT_ERRORS.md, the Claim graph in Core, the witnesses in Diagnostics, MirrorWorld and its instruments, reflections, hypotheses). Owned before: the walk expansion, the trace of a word as Tr(ket)·Tr(bra), and the invariance of p_k under H ↦ −H for Hermitian jumps (THE_SODIUM_CHAIN.md, the paragraph on the walks as pairs of words); F158 §(f5)'s odd words as the zero test, with no sign; positivity of the first odd moment in special cases: F117 (PROOF_F87_WINDOWED_MONOMIAL_CONVERSE §5 and §7, single-site Z dephasing with a lit chiral, every coefficient a Pascal-Gram sum of squares), p₃ = 6M·[Σγγγ + Σh²γ] for Pauli-string jumps (M = 4^N) and p_{4d+3} at least zero on the sodium chain (THE_SODIUM_CHAIN.md), F168's cat, F120's pump channel. No store held the premises (i) to (iii) without a lit chiral, the odd half g(t) at every t ≥ 0, the Dyson route, or the counter-classes. No conflict: the negative odd moments the repo holds lie outside the class, F137 under cooling (its triangle's fifth moment −2560 − 15360κ) and F166 under correlated Z dephasing (jumps like (Z₁ ± Z₂)/√2 at unequal rates, K not a multiple of 1; its fifth moment −11520γ⁵), or are not the first, F120's p₇ = 35840γ − 322560γ³ + 161280γ⁵ inside the class, where p₅ is the first. Outside, an abstract search found no source stating the sign of the first odd power sum or the split of the trace by the parity of the jump number. docs/CAUGHT_ERRORS.md (2026-12-15, the sodium pair's 7838208) records the sentence "the bra trace is the complex conjugate of the ket trace, every letter being Hermitian" rejected as a reason there; the Dyson route below is the step that makes each history's ket and bra one operator and its adjoint. Checked for adjacency: F117 and the sodium chain's p_{4d+3} (this theorem gives the sign of both at the first odd order; joined below), F126's Dyson renewal with |G|² kernels (PROOF_DEPHASING_FRONT_RENEWAL, the same positivity of a jump expansion, on populations; named, not joined), the centred spectral mirror of experiments/mirror/PI_AS_TIME_REVERSAL.md (Π e^{tL_c} Π⁻¹ = e^{−tL_c}, which makes g vanish in the F1 family; joined below), F158 §(f5) (inside the class g vanishing exactly when every history with an odd number of jumps is traceless, its odd words for Hermitian involutions; joined below) and its near end's Cauchy-Schwarz equality case (named, not joined), F172's clock pair (in the class; joined below), docs/quantum/QUANTUM_JUMP_TRANSLATED.md's counting field L_s, whose coefficient of s^j is the part carried by histories with exactly j jumps (the backward trace is its trace at s = −1; joined below), and the Sextant's verdict symmetric-mod-p, which reads odd traces as zero or not and could read their sign (named, an instrument gain, not done). The words Archimedes, lever, centre of gravity, parallel axis and Steiner were unspent for spectra ("lever" is a control knob elsewhere). -->

## What this means

A spectrum that pairs about a centre has its centre at the mean, and every odd centred power sum vanishes. One that does not pair shows it first at some odd order. The theorem says with which sign, for jump parts that are self-adjoint, trace-preserving up to a constant and traceless as maps: the first odd power sum is positive, and the odd half of the trace of the centred propagator is not negative at any t ≥ 0. The reason is short. The forward trace is a sum over histories of jumps, each the squared modulus of a trace, and its continuation to negative t flips the sign of exactly the parts with an odd number of jumps. That continuation is formal: e^{−t(L−μ)} is no channel. The forward trace is measurable: Tr e^{tL} = d²·F_e(t), d the Hilbert-space dimension and F_e the entanglement fidelity of the channel e^{tL}, so Tr e^{t(L−μ)} = e^{σt}·d²·F_e(t). In outside words, given (iii), which makes the split of L into H and a dissipator unique, premise (ii) is quantum detailed balance with respect to the maximally mixed state, an infinite temperature, in the sense of a self-adjoint dissipator (the GNS and KMS products both being the Hilbert-Schmidt one there); (i) asks more, that K be a multiple of 1.

## 1. The theorem and its proof

Write L₀ = −i[H, ·]. By (i), −½{K, ρ} = −σρ, so L = L₀ + 𝒥 − σ. The map ρ ↦ XρY has trace Tr X·Tr Y, so Tr 𝒥 = Σ_j γ_j |Tr J_j|², zero by (iii), and Tr L₀ = 0, so μ = −σ and exactly

  L − μ = L₀ + 𝒥.

*The forward trace.* The Dyson series in 𝒥 gives e^{t(L₀ + 𝒥)} = Σ_m ∫_{0<t₁<…<t_m<t} e^{(t−t_m)L₀} 𝒥 e^{(t_m − t_{m−1})L₀} ⋯ 𝒥 e^{t₁L₀} dt₁⋯dt_m. With V_s = e^{−iHs}, e^{sL₀}ρ = V_s ρ V_s†, and the term with jumps j₁, …, j_m is ρ ↦ X ρ X† with X = V_{t−t_m} J_{j_m} V_{t_m−t_{m−1}} ⋯ J_{j_1} V_{t₁}, whose trace is |Tr X|². So

  Tr e^{t(L₀+𝒥)} = Σ_m S_m(t),  S_m(t) = Σ_{j₁…j_m} γ_{j₁}⋯γ_{j_m} ∫_{0<t₁<…<t_m<t} |Tr X|² ≥ 0.

The same holds for e^{t(L₀ − 𝒥)}, the m-th term carrying (−1)^m: Tr e^{t(L₀−𝒥)} = Σ_m (−1)^m S_m(t).

*The backward trace.* H is Hermitian, so L₀ is anti-self-adjoint in the Hilbert-Schmidt product, and 𝒥 is self-adjoint by (ii): the adjoint of −(L₀ + 𝒥) is L₀ − 𝒥. A superoperator and its adjoint have complex-conjugate traces, and so do their exponentials, so

  Tr e^{−t(L₀+𝒥)} = conj Tr e^{t(L₀−𝒥)} = Σ_m (−1)^m S_m(t),

the last sum being real. Hence

  g(t) = Tr e^{t(L₀+𝒥)} − Tr e^{−t(L₀+𝒥)} = 2·Σ_{m odd} S_m(t) ≥ 0.

*The first odd moment.* g(t) = 2·Σ_{k odd} p_k t^k/k!, an entire odd function that is not negative for t ≥ 0, so its first non-zero Taylor coefficient is positive. g vanishes identically exactly when every history with an odd number of jumps has trace zero, at all times: every product of jumps and powers of H with an odd number of jumps traceless, for Hermitian involutions the odd words of [F158](PROOF_PALINDROME_TWO_END_COUNT.md) §(f5). ∎

The even half, Tr e^{t(L−μ)} + Tr e^{−t(L−μ)} = 2·Σ_{m even} S_m(t), is not negative either; the statement is about the odd half because a pairing kills exactly that half. With (ii), 𝒥(1) = 𝒥†(1) = K, so (i) says as well that the jump part is unital up to σ, 𝒥(1) = σ·1.

## 2. Each premise, alone

Exact searches over two and three qubits, the first odd p_k that is not zero computed over the Gaussian integers, with random H of integer-weighted Pauli strings, seeded ([`odd_half_sign_search.py`](../../simulations/odd_half_sign_search.py), `--full`, under a minute), and the witness's readings:

| jumps | premise broken | settings with an odd p_k not zero | first odd p_k negative |
|---|---|---|---|
| Pauli strings at positive rates, two qubits (k ≤ 15) | none | 1123 of 3000 | 0 |
| Pauli strings at positive rates, three qubits (k ≤ 11) | none | 58 of 400 | 0 |
| traceless Hermitian involutions (P + Q)/√2, P and Q anticommuting strings | none | 973 of 1500 | 0 |
| loss and gain on one qubit at one rate | none | 125 of 400 | 0 |
| Hermitian c₁P + c₂Q, P and Q distinct commuting strings (J² not a multiple of 1) | (i) | 400 of 400 | 395, at k = 3 |
| unitary (P + iQ)/√2, P and Q distinct commuting strings, one or two such jumps, none with its adjoint | (ii) | 216 of 400 | 19, at k = 3, 5 and 7 |
| the Hermitian involution diag(1, 1, 1, −1), trace 2 | (iii) | 200 of 200 | 134 with random H; p₃ = −15γ³/2 at H = 0 |
| loss on one qubit and gain on another | (i) and (ii) | 208 of 300 | 8, at k = 3 |

Where K is not a multiple of 1, the forward histories are still squared moduli, the trace of any channel being d² times its entanglement fidelity, but the evolution between jumps, e^{−i(H − iK/2)s}, is no longer unitary, and on §1's route through the adjoint the backward trace runs the histories with the growing e^{−i(H + iK/2)s}: they are not the forward ones. Where 𝒥 is not self-adjoint, the backward trace is, by §1's route, the conjugate of the parity-weighted trace of −i[H, ·] − 𝒥† rather than of the forward jump part. Where Tr 𝒥 ≠ 0, the mean is −σ + Tr 𝒥/dim, and the centred generator is L₀ + 𝒥 − c with c = Tr 𝒥/dim ≠ 0, whose forward and backward traces carry e^{−ct} and e^{ct}: the odd half picks up the even one. Loss and gain on one qubit at equal rates meet all three premises, being X and Y dephasing at half the rate; loss on one qubit and gain on another break (i) and (ii). The repository's own negative odd moments lie outside the class ([F137](../ANALYTICAL_FORMULAS.md#f137)'s under cooling, [F166](../ANALYTICAL_FORMULAS.md#f166)'s under correlated Z dephasing) or are not the first (F120's p₇, [PROOF_MOMENT_TOWER_PUMP_CHANNEL](PROOF_MOMENT_TOWER_PUMP_CHANNEL.md)).

## 3. What it joins

*F117 and the sodium chain.* F117's Pascal-Gram theorem ([PROOF_F87_WINDOWED_MONOMIAL_CONVERSE](PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md) §5, with rates per site in §7) proves the first odd moment positive under Z dephasing on every site with a lit chiral (an operator reversing H and every jump), by a binomial assembly of the ket and bra legs and a cascade that removes the classes with unequal legs; it also says which classes survive and that the moment is strictly positive. [The Sodium Chain](../../experiments/nmr/THE_SODIUM_CHAIN.md#the-odd-moments-what-a-mirror-sees-first) proves p_{4d+3} at least zero for the sodium chain, whose jump part is Pauli-string dephasing on the qubit pairs, by the same assembly where the transport fixes the legs. The sign in both is the case of this theorem at the first odd order; the Dyson route needs neither the lit chiral nor a cascade, and it holds at every t.

*The centred mirror.* [Π as a centred spectral mirror](../../experiments/mirror/PI_AS_TIME_REVERSAL.md) holds Π e^{tL_c} Π⁻¹ = e^{−tL_c} for L_c = L + Σγ in the F1 family, the generator centred at its mean, so there the forward and backward traces agree and g vanishes; that page notes that the relation is not, by itself, a physical time reversal, and neither is g's backward half. g(t) measures by how much the forward trace exceeds the backward one, and the theorem says it never falls short.

*The odd words.* Inside the class g vanishes exactly when the histories with an odd number of jumps are traceless, which by the moments is exactly when the spectrum pairs about μ. F158 §(f5) shows for Hermitian involutions that every word in H and the jumps with an odd number of jumps being traceless is necessary for an element that pairs the spectrum, and reasons, without a gate, that over every word it is sufficient; inside the class this theorem reaches the spectral side of that sufficiency by a second route. The same section shows that diag(1, 1, 1, −1) kills the palindrome for every H; §2 adds the sign.

*The counting field.* [The quantum jump, translated](../quantum/QUANTUM_JUMP_TRANSLATED.md) writes L_s with the jump term weighted by s, so that the coefficient of s^j is the part carried by histories with exactly j jumps. The backward trace of §1 is the trace of e^{tL_s} at s = −1 under the centring, the forward trace weighted by the parity of the jump number, and g is the forward trace minus that parity-weighted one. The histories of §1 are those of one list of jumps, and other lists give other histories; their sum S_m does not depend on the list, being the m-th term of the Dyson series in 𝒥.

*The clock mirror.* [F172](PROOF_QUDIT_CLOCK_MIRROR.md)'s clock pair Z, Z† at one rate meets (i) to (iii), so at odd d, where no Hamiltonian pairs the spectrum, the first odd power sum that is not zero is positive.

## 4. A reading: Archimedes' balance

Weigh the spectrum on a beam, every eigenvalue a unit weight at its place in the complex plane. The beam balances about the mean, the first centred moment being zero by definition: that is Archimedes' centre of gravity. A pairing is his postulate, equal weights at equal distances, and it makes every odd moment vanish, not only the first. Where L splits into invariant sectors S, each paired about its own centre c_S, with d_S states and p₂,S = Tr(L_S − c_S)², the mean is the weighted centre of the sectors, μ = Σ_S d_S c_S / dim, and p₃ is the third-order analogue of Steiner's parallel-axis sum,

  p₃ = Σ_S [3·(c_S − μ)·p₂,S + d_S·(c_S − μ)³],

each sector's own third moment being zero. On one sodium nucleus ([the two mirrors](../../experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md); J₀ the rate of the channel at zero frequency, ω_Q the quadrupolar splitting, the dark half the strings that commute with ZZ and the bright half those that do not) the two halves, eight strings each, sit 3J₀ apart, the cubes cancel, and p₃ = 144·J₀·q², q = ω_Q·√6/2 the coefficient of the splitting's string ZZ, is 3·(3J₀/2) times the difference of the halves' second moments, 32q². p₂ = Σ(λ − c)² counts oscillation negatively, an imaginary part y entering Re(λ − c)² as −y². On a chain of n nuclei whose coupling keeps every ZZ_k, the parts of [the ladder](../../experiments/nmr/THE_SODIUM_CHAIN.md#the-ladder) with bright set B are the sectors, 2ⁿ of them with 8ⁿ strings each; each bright nucleus k lowers its part's second moment by 4·8ⁿ·q_k² (a coupling string such as ZZ₁ZZ₂ shifts it by the parity of B, which adds nothing to p₃), and the sum over the parts, p₃ = 3·Σ_B (c_B − μ)·p₂,B, the cubes cancelling because the centres are sums of independent offsets ±3J₀,k/2, is the chain's 9·16ⁿ·Σ_k J₀,k·q_k².

What the sign means is narrower than a tilt. With x = Re(λ − μ) and y = Im(λ − μ), p₃ = Σ(x³ − 3x·y²) and g(t) = Σ 2·sinh(t·x)·cos(t·y): a positive odd power sum is either real parts skewed toward the slow end or oscillating modes sitting on the damped side, and the theorem does not tell the two apart. What the theorem fixes is the sign of the first odd moment, the same in every member of the class.

*On the letters.* For Pauli-string jumps the third moment has a reading on the letter cube ([The One Square](../THE_ONE_SQUARE.md) §7 to §9): the jump part is a height on each string, Σ_j γ_j·s_j(w) with s_j = ±1 as w commutes or anticommutes with the jump (the cube's height counted from its mean, with the opposite sign), and −i[H, ·] steps from string to string. The heights alone give Σ_w (Σ_j γ_j s_j)³, which keeps the triples of distinct jumps whose product is ∝ 1; a step along a string P_α of H and back costs −4h_α² and leaves only the strings P_α anticommutes with, on which every other jump averages to zero and the jump equal to P_α, if there is one, sits at −γ(P_α), so the loop weighs +4h_α²·γ(P_α): the sign of p₃ = 6M·[Σγγγ + Σh²γ], M = 4^N, read in words, as [The Sodium Chain](../../experiments/nmr/THE_SODIUM_CHAIN.md#the-odd-moments-what-a-mirror-sees-first) derives it. At higher orders the cube is silent on the sign: the squared moduli |Tr X|² are a statement about one history's ket and bra together, not about strings.

## 5. What this does not show

The theorem fixes the sign of the first odd moment and of the odd half of the trace; it says nothing about which odd order comes first or how large it is. The table in §2 is a finite search; the counter-classes are shown by examples, not by a statement that every member breaks. The forward trace is a measurable quantity, d² times the entanglement fidelity of the channel e^{tL}; the backward one is a formal continuation, and how to read g(t) itself on a device is not addressed here.
