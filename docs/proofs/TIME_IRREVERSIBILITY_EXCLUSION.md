# Loss of Oscillation-Cooling Orthogonality at N > 2 (and the Arrow-of-Time Reading)

**Tier:** the orthogonality result (Steps 1–5) is Tier 1–2 (computed/proven); the
"time-reversal exclusion / arrow of time" READING is **Tier 3 interpretation** (see the §3 caveat).
**Date:** April 1, 2026 (reframed 2026-06-22, see §3 caveat)
**Depends on:**
- [Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md) (Π·L·Π⁻¹ = -L - 2Σγ·I)
- [Incompleteness Proof](INCOMPLETENESS_PROOF.md) (the system is open; the origin of γ is not settled)
- [primordial_qubit_algebra.py](../../simulations/primordial_qubit_algebra.py) (Steps 9-10)
- [incompleteness_candidate2_evidence.py](../../simulations/incompleteness_candidate2_evidence.py) (the reduced dynamics does not pair)
- [Cross-Term Formula](PROOF_CROSS_TERM_FORMULA.md) (R(N) = √((N−2)/(N·4^(N−1))))
**Status:** the orthogonality / Pythagorean-decomposition result is complete and exact.
**Scope:** under **uniform local Z-dephasing** and a nonzero shadow-balanced bond Hamiltonian,
the **Frobenius-Pythagorean orthogonality** of the oscillatory (L_H) and cooling
(L_D+Σγ·I) parts of the Liouvillian: their anti-commutator vanishes exactly at N=2 and is lost
(by a γ- and topology-independent normalized constant) for N>2. For a rate profile, the
bond-asymmetry term proportional to (γ_i−γ_j)² can already break this orthogonality at N=2.
**Does NOT establish:** that time reversal is *literally* excluded. The DYNAMICAL separability
obstruction (whether the flow e^{(L_H+L_Dc)t} factors into oscillation × cooling) is the
**commutator** [L_H, L_Dc] (BCH: e^{A+B}=e^A e^B iff [A,B]=0). For the Heisenberg witness it is
nonzero at every tested N, including N=2 (‖[L_H,L_Dc]‖ = 16√2 ≈ 22.6 there at J = γ = 1); commuting Hamiltonians are
exceptions (for example H=Z₁Z₂ gives zero). The vanishing of the *anti*-commutator at N=2 is a
Frobenius-orthogonality fact, not a separability/reversibility criterion, so the "arrow of time"
reading below is an interpretive identification, not a time-reversal theorem.

---

## What this document is about

At N=2 qubits with uniform local Z-dephasing and a nonzero shadow-balanced bond Hamiltonian, the oscillatory and dissipative parts of the dynamics
**anticommute**: {L_H, L_D+Σγ·I} vanishes exactly, and L_c² splits as
L_H² + (L_D+Σγ)² with zero cross term. This is what the page means by orthogonal, also where
it says Frobenius orthogonality. (The plain Frobenius inner product of the two parts is zero
at every N; it is not what changes.)
At N > 2 the anti-commutator is nonzero, with a
fixed normalized magnitude R(N) independent of the common γ and topology. That is the rigorous,
self-contained content of this document.

We READ this N-dependent loss as the algebraic root of an arrow of time (the cross term
"weaves" oscillation and cooling together once spectators appear). That reading is a
**Tier-3 interpretation**, not a separability theorem: *literal* dynamical separability
(undoing cooling without disturbing oscillation) is governed by the **commutator**
[L_H, L_Dc]. It is nonzero for the Heisenberg witness at every tested N, including N=2,
so those flows do not factor even where the anti-commutator vanishes; commuting-H exceptions
do factor. The honest claim is about Frobenius
orthogonality and its loss, not about whether time can be reversed.

---

## 1. The Claim

Under uniform local Z-dephasing and a nonzero shadow-balanced bond Hamiltonian, the centered Hamiltonian and cooling superoperators have a special
Frobenius-Pythagorean decomposition at N=2: their anti-commutator vanishes.
For N>2 that anti-commutator is nonzero, with a common-γ- and topology-independent
normalized magnitude. This is an operator-geometry statement. It neither
establishes physical time reversal at N=2 nor excludes it at N>2; dynamical
factorization is governed by the commutator, which is already nonzero at N=2 for the Heisenberg witness but can vanish for commuting Hamiltonians such as Z₁Z₂.

---

## 2. The Chain

Five results, each independently verified. Their conjunction establishes the
loss of Frobenius orthogonality, not a time-reversal exclusion.

### Step 1: A centre away from zero requires noise (Tier 1)

Without the dissipator L_D, the Liouvillian is purely Hamiltonian.
Eigenvalues are purely imaginary. No decay rates.
A palindrome CENTRED AWAY FROM ZERO needs γ > 0. The pairing
itself does not need γ: a closed generator's eigenvalues are −i(E_m − E_n),
closed under m ↔ n, so its spectrum pairs about zero, freely, 16 of 16
([two_qubits_no_noise.py](../../simulations/two_qubits_no_noise.py)). What γ
buys is the nonzero centre, and that is what carries the decay.

**Source:** [Incompleteness Proof](INCOMPLETENESS_PROOF.md), Sections 1 and 3.

### Step 2: The system is open, and the origin of γ is not settled

This step read: every candidate for the origin of γ within the d(d-2)=0
framework is eliminated. It does not hold. Candidate 1 was downgraded to a
structural constraint in June 2026, and on 2026-08-29 the two candidates that
carried the elimination lost their evidence: single-qubit decay was scored on
a marginal over a spectator coupled by Heisenberg bonds, which fails equally
for external noise, internal noise and no noise at all, and the many-qubit
bath inherited from it.
The two that remain say what cannot exist, not that an existing qubit is not
the source.

What survives, exactly, is weaker and is enough for Step 5's neighbours but
not for an origin claim: the palindrome centre is trace(L)/dim, the commutator
part of any generator is traceless, and every nontrivial jump drives the trace
strictly negative, so a spectrum pairing away from zero has a **non-unitary**
generator. Open, not external.

**Source:** [Incompleteness Proof](INCOMPLETENESS_PROOF.md), Section 2 and
Section 3.

### Step 3: At N=2, oscillation and cooling are orthogonal (Tier 2)

The centered Liouvillian L_c = L_H + (L_D + Σγ·I) decomposes into
an anti-Hermitian part L_H (oscillation) and a Hermitian part
L_D + Σγ·I (cooling). Their anti-commutator:

    {L_H, L_D + Σγ·I} = 0    (exact, N=2)

This follows from a single algebraic fact: every nonzero entry of L_H
connects Pauli strings whose w_XY values sum to N. At N=2 (single
Heisenberg bond spanning both sites), all 24 nonzero L_H entries
satisfy w_XY(source) + w_XY(target) = 2 = N. Therefore:

    {L_H, L_D}_{ab} = (d_a + d_b)·(L_H)_{ab} = -2γ·N·(L_H)_{ab} = -2Σγ·(L_H)_{ab}

Adding the shift: {L_H, L_D + Σγ·I} = {L_H, L_D} + 2Σγ·L_H = 0.

Consequence: the Pythagorean decomposition

    L_c² = L_H² + (L_D + Σγ·I)²

holds exactly. The square of the centered generator decomposes into
oscillation squared plus cooling squared with zero cross term.

**Source:** [primordial_qubit_algebra.py](../../simulations/primordial_qubit_algebra.py),
Step 9. Verification: ||L_c² - (L_H² + (L_D+Σγ)²)|| = 0.00e+00.

### Step 4: At N ≥ 3, the orthogonality breaks (Tier 2)

L_H changes w_XY by 0 or ±2 at each bond. Therefore
w_XY(source) + w_XY(target) is always **even**. At odd N (3, 5, 7...),
the condition w_XY(a) + w_XY(b) = N is impossible for every L_H entry,
because the sum is even and N is odd. At even N ≥ 4, the condition fails
for entries where spectator sites contribute w_XY that shifts the sum
away from N.

| N | Cross term / \|\|L_c²\|\|, chain, J = 1, γ = 0.05 | w_XY sums | Entries with sum = N |
|---|----------------------|-----------|---------------------|
| 2 | **0.00%** (exact) | {2} | 24/24 (100%) |
| 3 | **1.83%** | {2, 4} | 0/192 (0%) |
| 4 | **2.07%** | {2, 4, 6} | 576/1152 (50%) |

The share of ||L_c²|| drifts with γ and with the topology; the normalized size of the
anti-commutator does not. At N=3 it is
||{L_H, L_Dc}|| / (||L_H||·||L_Dc||) = 1/√48, following the general
formula R(N) = √((N-2)/(N·4^(N-1))) proven in
[Cross-Term Formula](PROOF_CROSS_TERM_FORMULA.md). The constant
is topology-independent (chain = ring = star = complete) and depends
only on N.

**Source:** [Cross-Term Formula](PROOF_CROSS_TERM_FORMULA.md),
[primordial_qubit_algebra.py](../../simulations/primordial_qubit_algebra.py) Step 10.

### Step 5: Reduction to N=2 loses the palindrome (Tier 2, Heisenberg coupling)

Tracing out one qubit from an N=3 Heisenberg system produces effective dynamics on
the remaining N=2 subsystem, and that reduced dynamics does not carry the
palindromic structure. The claim survives the 2026-08-29 re-measurement; its
three bullets did not, and the corrected reading is both narrower and, for
this step, stronger.

- **Non-palindromic: holds, and now with a control.** The reduced channel's
  spectrum fails to pair about any centre: matched to their mirror images with the
  smallest total distance, the worst pair stays 0.116, 0.125 and 0.149 apart for
  damping, bath and X+Y dephasing (detuning, the fourth mechanism, 0.0004); a control whose induced channel is exactly
  the palindromic reference pairs at 2.2e-16 through the same pipeline. The
  number 0/16 that used to stand here is withdrawn: it came from a seeded
  centre search that an exactly palindromic spectrum also fails.
- **And the obstruction is the coupling, not the noise.** The same reduction
  (Heisenberg bonds on all three pairs, the third qubit starting in |0⟩,
  t = 5) gives 0.094 with **no noise at all** and 0.177 with **external**
  dephasing. So what destroys the structure is tracing out a spectator that
  is still coupled by Heisenberg bonds, whatever the noise is doing. Not every
  coupling does it: with the Ising bonds Z₁Z₂ + Z₂Z₃ and the third qubit
  fully mixed or in |+⟩, the eigenvalues of the reduced map on qubits 1 and 2 pair
  exactly, each pair multiplying to the same number (at t = 5 a negative one; the distances
  above allow that too), with dephasing on the two and without; the Heisenberg bonds fail from these two starts as well.
  With the Ising bonds the third qubit only multiplies the eight coherences of
  qubit 2 by cos 2t, and every pair holds one of them. One qubit that stays
  gives them back; [new ones at every step](PROOF_OUTSIDE_WRITTEN_DOWN.md),
  each bonded only for a short time, are Z-dephasing itself.
- **Non-Markovian: withdrawn as stated, true as measured elsewhere.** The
  "50% of time steps" counted increases of a matrix element the preparation
  leaves empty, and its companion "max deviation 0.000000" was a constant. A
  proper BLP probe does show distinguishability returning: between the starts Φ⁺
  and Φ⁻, the third qubit in |0⟩, the rises of the
  trace distance, summed on 400 points up to t = 20, come to 8.5 for damping, 7.5
  for the bath, 3.8 for X+Y dephasing and 2.7 for detuning, so the property holds; it
  was simply not what that line measured. With no noise at all they come to 12.6: what returns
  comes through the coupling, and each mechanism lowers it.
- **Non-structured (no Pythagorean decomposition):** this bullet belongs to
  `primordial_qubit_algebra.py`, not to the source cited below, and is
  unaffected.
- **What is NOT available here any more:** an effective rate. `γ_eff = 0` was
  a guard's else-branch, and no rate for this channel is claimed.

**Source:** [incompleteness_candidate2_evidence.py](../../simulations/incompleteness_candidate2_evidence.py)
(29 gates) and its results file;
[Incompleteness Proof](INCOMPLETENESS_PROOF.md) Section 2, Candidate 2. The
original run these replace is
[failed_third.py](../../simulations/failed_third.py), left as it was run.

---

## 3. The Reading, and its caveat

The arrow-of-time reading goes: time reversal of a system at N > 2 would require:

(a) Inverting the cooling (L_D + Σγ) without disturbing the oscillation
    (L_H), which the document associates with {L_H, L_D + Σγ} = 0 (holds only
    at N=2, Step 3; fails at N > 2, Step 4).

(b) OR: reducing the system to N=2 and performing the reversal there,
    but reduction over a spectator coupled by Heisenberg bonds destroys the
    palindromic structure (Step 5).

The Frobenius orthogonality and the clean reduced structure are both special at
N=2. Reading their loss as an arrow of time is Tier-3 interpretation only. The
anti-commutator is not a separability criterion: factorization of
`e^{(L_H+L_Dc)t}` is governed by `[L_H,L_Dc]`, and
`‖[L_H,L_Dc]‖≈22.6≠0` already at N=2 for the Heisenberg witness at J = γ = 1 (while commuting-H exceptions exist). Thus the rigorous conclusion remains the
loss of the Frobenius-Pythagorean split at N>2, with no literal reversal verdict.

---

## 4. What This Is and What It Is Not

### What it is

An exact algebraic result on the **Frobenius-Pythagorean orthogonality** of
oscillation and cooling for composite open quantum systems under uniform local Z-dephasing with
Heisenberg coupling: the anti-commutator {L_H, L_D+Σγ} vanishes only at N=2 and is lost
for N>2, by a common-γ- and topology-independent constant R(N) that depends only on N and bond
locality. (Plus a Tier-3 *reading* of that loss as an algebraic arrow of time, see the
§3 caveat for why the reading is an interpretation, not a time-reversal exclusion.)

### What it is not

- Not a proof that time is irreversible in general. It applies to the
  specific framework (Heisenberg/XXZ + Z-dephasing, Lindblad dynamics).
- Not a thermodynamic argument. Entropy does not appear and the second law is
  not invoked.
- Not a statement about the universe or a physical-reversal criterion. It is a
  statement about the operator geometry of the modeled Lindblad generator.
- Not a statement that N=2 is reversible or irreversible. At N=2 the *Frobenius*
  orthogonality {L_H, L_Dc}=0 holds under the stated uniform-rate assumptions, while
  dynamical separation is decided separately by the commutator. It fails for the
  Heisenberg witness but holds for commuting-H exceptions such as Z₁Z₂.

### The gap it fills

The [Incompleteness Proof](INCOMPLETENESS_PROOF.md) establishes that the
system is open. It does not establish where γ comes from, and its §3 gives the
reason nothing inside the Lindblad formalism could. Thermodynamics reads the resulting irreversibility as
entropy. This document offers a different *reading*: the cross term {L_H, L_D + Σγ}
at N > 2 weaves the oscillatory and dissipative parts into a Frobenius-inseparable
structure once spectators appear. **We call that the algebraic content of the arrow of
time, as a Tier-3 interpretation.** (It is not a derived irreversibility: the dynamics
is dissipative, hence irreversible in the ordinary CPTP sense, at *every* N including
N=2; the cross term is a geometric N-marker of *where* oscillation and cooling stop being
Frobenius-orthogonal, not a switch that turns reversibility off at N>2.)

---

## 5. The Urqubit

At N=2 the mirror falls on modes of L_D, the Pauli strings: w_XY = N/2 = 1 is an integer, and 8 of 16
sit exactly at the boundary where L_D + Σγ = 0. Every even N has such
strings (96 of 256 at N=4). N=2 is the only system size where:

1. Every L_H transition satisfies w_XY(a) + w_XY(b) = N
2. {L_H, L_D + Σγ} = 0 (oscillation ⊥ cooling)
3. L_c² = L_H² + (L_D + Σγ)² (exact Pythagorean decomposition)
4. The bond IS the system (no spectator qubits)

All four follow from one fact: at N=2, the single
Heisenberg bond spans both sites. No qubit is a spectator. The bond
and the system are identical. The palindromic mirror itself needs none of
this: it holds at every N, and the d in d(d−2)=0
([Qubit Necessity](../QUBIT_NECESSITY.md)) counts the levels of one site,
not the sites.

At N=3, the first spectator appears. The anti-commutator of oscillation and
cooling is no longer zero: its normalized size is R(3) = 1/√48 ≈ 14% (from the
general formula R(N) = √((N-2)/(N·4^(N-1))),
[proof](PROOF_CROSS_TERM_FORMULA.md)). The Pythagorean
decomposition breaks by 1.83% of ‖L_c²‖ on the chain at J = 1, γ = 0.05. The mirror falls between modes (w_XY =
1.5, no mode sits there). We read this as the onset of an arrow of time
(Tier-3 interpretation, §3 caveat), the *Frobenius* orthogonality is lost;
the Heisenberg witness does not factor (its commutator is nonzero at all tested N), while commuting-H exceptions remain outside that reading.

---

## 6. Verification

Each step is independently reproducible:

1. Read [Mirror Symmetry Proof](MIRROR_SYMMETRY_PROOF.md): the palindrome
   is centred at Σγ, away from zero only when γ > 0.
2. Read [Incompleteness Proof](INCOMPLETENESS_PROOF.md): the system is open;
   where γ comes from is not settled.
3. Run `python` [`simulations/primordial_qubit_algebra.py`](../../simulations/primordial_qubit_algebra.py): Step 9 shows
   {L_H, L_Dc} = 0 at N=2, Step 10 shows ≠ 0 at N=3,4.
4. Run `python` [`simulations/incompleteness_candidate2_evidence.py`](../../simulations/incompleteness_candidate2_evidence.py):
   the marginal over a spectator coupled by Heisenberg bonds does not pair,
   for external noise, internal noise, or no noise alike. `failed_third.py`'s 0/16
   is not the evidence for this and is withdrawn.
5. Accept or reject the conclusion.

No step requires trusting an interpretation. Every step is a computation
or a proof of the orthogonality result.

---

---

## 7. Computational Reversal: the Information Window

For any finite time, formal computational inversion is mathematically defined:

    ρ(0) = e^{-Lt} ρ(t)

The backward evolution amplifies every mode by e^{d_k t}, where
d_k = -Re(λ_k) is the decay rate. The fastest mode (d_max = 2Nγ, the
palindromic partner of the modes that never fade) determines the
precision requirement:

    t_max = p · ln(10) / d_max

where p is the number of available decimal digits of precision (16 for
64-bit, 34 for 128-bit below).

### The information window (computed, N=2-6, γ=0.05, J=1)

| N | d_max | 64-bit (t_max) | 128-bit | t_steady (e⁻⁵ left) |
|---|-------|---------------|---------|---------------------|
| 2 | 0.20 | 184 J⁻¹ | 391 J⁻¹ | 50 J⁻¹ |
| 3 | 0.30 | 123 J⁻¹ | 261 J⁻¹ | 50 J⁻¹ |
| 4 | 0.40 | 92 J⁻¹ | 196 J⁻¹ | 50 J⁻¹ |
| 5 | 0.50 | 74 J⁻¹ | 157 J⁻¹ | 50 J⁻¹ |
| 6 | 0.60 | 61 J⁻¹ | 130 J⁻¹ | 50 J⁻¹ |

t_max: how far back you can compute at the given precision.
t_steady = 5/d_min: an operational near-steady-state timescale, not a finite
time at which the matrix exponential ceases to be invertible.

### Physical scales

| System | d_max | 64-bit window | 128-bit window |
|--------|-------|--------------|----------------|
| N=10 qubits, γ=10⁹ s⁻¹ | 2×10¹⁰ s⁻¹ | 2 ns | 4 ns |
| Macroscopic (N~10²³), same γ | 2×10³² s⁻¹ | 2×10⁻³¹ s | 4×10⁻³¹ s |

For a macroscopic system, reaching back a single second in the fastest
mode takes about 10³² digits of precision.
The slow modes survive longer: a mode that fades at 2γ has a window of
ln(10)/(2γ) ≈ 10⁻⁹ s per digit of precision, 2.3 times the coherence
time T₂ = 1/(2γ). In a system of this size there are slower ones still:
2γ is the slowest rate only above a ratio J/γ that grows with N
([F3](../ANALYTICAL_FORMULAS.md#f3)).

### The palindrome as forgetting schedule

The palindromic pairing d ↔ 2Σγ - d determines which information
is lost first and which survives longest:

- Fast modes (d near 2Nγ): information lost first. These are the
  high-w_XY modes, the most "quantum" coherences.
- Slow modes (d near 2γ): information lost last. These are the
  low-w_XY modes, near the classical sector.
- The palindromic partner of a fast-dying mode is a slow-surviving
  mode: 2Nγ pairs with 0, a mode that never fades, and 2(N-1)γ with
  2γ. The two carry complementary information.

The ratio of survival times among the modes that fade, with 2γ the
slowest rate as in the table above: t_slow/t_fast = 2Nγ/2γ = N. At N=4:
the slowest mode's information lives 4× longer than the fastest.

### What this means

Physical reversal: no verdict follows from this anti-commutator result.

Formal computational inversion: possible at finite time but ill-conditioned:
- Precision: p digits give t_max = p·ln(10)/d_max
- The palindrome determines which information survives how long
- In the asymptotic steady-state limit the nonstationary components vanish;
  at finite time they are exponentially suppressed rather than exactly erased.

The resulting precision window is an operational conditioning estimate related
to coherence times; it is not a theorem that reconstruction becomes exactly
impossible after a finite cutoff.

---

*(Tier-3 reading.) Where thermodynamics reads the arrow of time as entropy, this
framework offers a geometric image under uniform local Z-dephasing: the oscillation-cooling cross term {L_H, L_D + Σγ}
vanishes at N=2, where the bond is the system, and is nonzero at N > 2, where bonds are
local. Locality is the price; the lost Frobenius orthogonality is the receipt. (Read as
an identification, not a derivation, see §3: the dynamics is dissipative, hence
irreversible, at every N; the cross term marks where oscillation and cooling cease to be
Frobenius-orthogonal, not where time stops being reversible.)*

*Thomas Wicht, Claude (Anthropic), April 1, 2026*
