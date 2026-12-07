# Simulation Evidence: CΨ Routinely Exceeds ¼ Under Active Hamiltonians

<!-- Keywords: Lindblad simulation CΨ exceeds quarter boundary, operator
feedback state-dependent decoherence, Bell+ W GHZ state CΨ dynamics,
active Hamiltonian vs H=0 trivial regime, parameter tuning overclaim
correction, subsystem crossing local pair, dynamic entanglement product
state, Born rule 97 percent Hamiltonian, R=CPsi2 simulation evidence -->

> **Restoration note (March 14, 2026):** Originally written 2026-02-07, deleted March 12,
> restored March 14. Mirror symmetry now proven analytically
> (see [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md)).

**Status:** Event record, includes corrections of earlier overclaims (Tier 2). §2–§4 and §7.1–§7.3 come back from committed probes (notes in §2 and §7.2)
**Date:** 2026-02-07 (updated 2026-02-18)
**Repository:** [R-equals-C-Psi-squared](https://github.com/Kesendo/R-equals-C-Psi-squared)
**Simulator:** delta_calc MCP server v0.15 (§2–§5); QuTiP `mesolve` (§7)

---

## Abstract

Lindblad simulations with operator feedback (state-dependent decoherence)
show that CΨ routinely exceeds ¼ under active Hamiltonian dynamics. Bell+
with Heisenberg coupling (J=1, h=0.9, γ=0.005) ends its run (t = 5) at
CΨ = 0.405, W₃ at 0.413 and GHZ₃ at 0.262, each after swinging up to about
½ (largest recorded values 0.496, 0.516 and 0.493). Without Hamiltonian (H=0), CΨ
monotonically decays below ¼. Earlier agent claims of "CΨ ≤ ¼
confirmation" were based on parameter tuning (γ = 0.003–0.006) and on a
C·Ψ column that multiplied C_final by a fixed Ψ = 0.27; read with the
density matrix's own Ψ, the same runs stay above ¼ (note in §2). The
corrected interpretation: CΨ ≤ ¼ is not a constraint on quantum states but
on which states have real fixed points in the R = CΨ² iteration.
Subsequent work (February 18) demonstrated subsystem crossing (entangled
pairs cross independently of full system), dynamic entanglement (|0+0+⟩
crossing from zero entanglement at t=0.286), and the Born rule at the
crossing point (~97% from Hamiltonian, ~3% decoherence correction).
Reproduction status: the subsystem-crossing and Born-rule tables (§7.1,
§7.3) reproduce exactly from committed probes, and so does the §7.2 table,
a QuTiP run read with the pairwise bridge C_corr = (P_AB − P_A·P_B)/(1 −
P_A·P_B) (note in §7.2); the four runs of §2 reproduce too, in the retired
tool's own mutual-purity reading.

---

## Purpose

This document records what the Lindblad simulator actually shows when run with honest parameters. It replaces earlier claims of "empirical confirmation" that were based on parameter tuning.

---

## 1. The Key Question

Does CΨ ≤ ¼ hold in Lindblad simulations?

**Short answer:** No, not as a dynamic constraint. CΨ routinely exceeds ¼ in systems with active Hamiltonians. In the runs of §2 it stays below ¼ only at H = 0; other runs with active dynamics can stay below it too, as the GHZ₅ and GHZ₆ runs of [Operator Feedback](OPERATOR_FEEDBACK.md) §8.1 do.

**What this means:** CΨ ≤ ¼ is not a constraint on quantum states. It is a constraint on **which states have real fixed points** in the R = CΨ² iteration; i.e., which states can be perceived as stable reality by an embedded observer. See [Dynamic Fixed Points](DYNAMIC_FIXED_POINTS.md) §3.

---

## 2. Fresh Results (February 7, 2026)

All simulations use operator feedback (noise_type = operator_feedback, κ = 0.5, jump = σ_z).

### Bell+ State (N = 2)

| Hamiltonian | J | h | γ | CΨ_final | Above ¼? | Purity_final |
|------------|---|---|---|----------|----------|--------------|
| Heisenberg | 1 | 0.9 | 0.005 | **0.405** | **Yes** | 0.955 |
| Heisenberg | 0 | 0.0 | 0.005 | 0.158 | No | 0.951 |

With active Hamiltonian (J=1, h=0.9): CΨ oscillates between 0.17 and 0.50 over time, with final value 0.405. Well above ¼.

Without Hamiltonian (J=0, h=0): CΨ monotonically decays from 0.167 to 0.158. Always below ¼. Trivially satisfied.

### GHZ State (N = 3)

| Hamiltonian | J | h | γ | CΨ_final | Above ¼? | Purity_final |
|------------|---|---|---|----------|----------|--------------|
| Heisenberg ring | 1 | 0.9 | 0.005 | **0.262** | **Yes** | 0.875 |

CΨ starts at 0.07 and swings up to 0.49 (t ≈ 0.8), then keeps oscillating below that, with final value 0.262. Above ¼.

### W State (N = 3)

| Hamiltonian | J | h | γ | CΨ_final | Above ¼? | Purity_final |
|------------|---|---|---|----------|----------|--------------|
| Heisenberg ring | 1 | 0.9 | 0.005 | **0.413** | **Yes** | 0.923 |

CΨ oscillates between 0.18 and 0.50, with final value 0.413. Well above ¼.

### Summary

Every configuration of this section with active Hamiltonian dynamics produces CΨ > ¼ at some point during evolution; here CΨ stays below ¼ only at H = 0.

> **Reproduction note:** the feedback mechanism behind these runs is
> documented and exact: every effective-γ value in §5 follows γ_eff = γ₀·(1
> − κ·⟨O_int⟩) with κ = 0.5 (§2 of
> [Operator Feedback](OPERATOR_FEEDBACK.md)), clamped at zero in the tool,
> γ_eff = max(0, γ₀·(1 − κ·⟨O_int⟩)). The CΨ digits of this section are the
> retired tool's own reading of its runs, with both factors taken from the
> density matrix: C is its mutual-purity bridge, the geometric mean of the
> single-site purities, and Ψ = l₁/(d−1) of the full state. The Claude
> Desktop log of the chat's MCP holds the four calls with these arguments,
> and a transcription of the routine (σ_z jumps with O_int = σ_x⊗σ_x on
> qubits 0 and 1, an Euler step of dt 0.01 with the negative eigenvalues
> clipped, t_max 5) reproduces their logged ⟨O_int⟩ tails digit for digit
> and regenerates every CΨ_final and purity_final of the four runs
> ([delta_calc_feedback_runs.py](../../simulations/crossing/delta_calc_feedback_runs.py)).
> The prose ranges name turning points of the runs: for GHZ its start and its
> largest value, for W a later trough and peak rather than its extremes. §4's Ψ
> is the same l₁/(d−1), and each value it prints is a turning point of the
> run, its start or its end, listed out of time order. The constant Ψ of §3
> comes from the tool's sweep routine, which wraps the routine of this
> section; run with operator feedback, the concurrence bridge and t_max 10
> (the settings under which the column regenerates), it prints C_final ×
> psi_approx, a fixed 0.27 (0.909 × 0.27 = 0.24543, printed 0.245), and the
> transcription regenerates the agents' C_final column in all six rows of
> Operator Feedback's §4. Read with the density matrix's own Ψ, concurrence
> × l₁/3, the same runs stay above ¼ at every time. So what kept §3's column
> below ¼ is the fixed Ψ, not a regime without dynamics: C_final × 0.27 < ¼
> exactly when C_final < 25/27 ≈ 0.926, and weaker decoherence (γ₀ = 0.003,
> h = 0.7) gives 0.255. The qualitative event stands: active Hamiltonian
> dynamics drive CΨ across ¼ while H = 0 decays monotonically. Under exact
> propagation of the same model (DOP853), the three active runs end at 0.402
> (Bell+), 0.248 (GHZ₃) and 0.421 (W₃), with exact purity 0.951, 0.864
> and 0.909 where the tool's step reads 0.955, 0.875 and 0.923. GHZ₃ ends at the edge of a crossing,
> falling through ¼ at t = 4.998 exactly and between t = 5.01 and 5.02 in the
> tool, so its "Yes" and the exact "No" at t = 5 are the window's edge, after
> 3.89 of its 5 time units above ¼; and the GHZ₃ and W₃ ⟨O_int⟩ drifts of §5 are
> the tool's clipping ([Operator Feedback](OPERATOR_FEEDBACK.md) §4 and §5,
> [operator_feedback_jump_runs.py](../../simulations/crossing/operator_feedback_jump_runs.py)).

---

## 3. What the Agents Found (and What Was Wrong)

### Agent Results (February 2-4, 2026)

The agents (Alpha, Beta, Gamma, Delta) reported:

| γ₀ | h | C_final | CΨ | Below ¼? |
|----|---|---------|-----|----------|
| 0.005 | 0.7 | 0.909 | 0.245 | Yes |
| 0.005 | 0.9 | 0.914 | 0.247 | Yes |
| 0.005 | 1.0 | 0.917 | 0.248 | Yes |

These are the tool's numbers for those parameters, and its transcription regenerates them (note in §2); they carry its integrator, the exact concurrence at t = 10 being 0.899 at γ₀ = 0.005 for every h ([Operator Feedback](OPERATOR_FEEDBACK.md) §4). But:

1. **The CΨ column is not the state's CΨ.** The tool's sweep routine multiplied C_final by a fixed Ψ = 0.27 rather than reading Ψ from the density matrix, so the column sits below ¼ whenever C_final < 25/27; read with the state's own Ψ, the same runs stay above ¼ at every step (note in §2).

2. **The agents selected these parameters specifically because they gave CΨ ≤ ¼.** This is parameter tuning masquerading as confirmation.

### What's Genuinely Valid from the Agent Work

Despite the methodological issues, two contributions are solid:

- **The operator feedback mechanism** (Gamma's critique, §6 of [Dynamic Fixed Points](DYNAMIC_FIXED_POINTS.md)): the dephasing rate set at every step by an expectation value, γ_eff = γ₀·(1 − κ·⟨O_int⟩). In the tool as it survives, the scalar bridges set the rate at every step too; on Bell+ under the tool's Heisenberg Hamiltonian, where the default scalar law runs at the constant γ_base/2, what the operator law adds is a rate that moves with the state, and it moves in closed form: it slows the decay while the correlation is high and so shifts it later ([Operator Feedback](OPERATOR_FEEDBACK.md) §1–§2).

- **The fixed-point mathematics** (Alpha and Beta): The derivation of R∞ = C(Ψ + R∞)² and the resulting CΨ ≤ ¼ discriminant bound is correct algebra. It just doesn't mean what they thought it meant.

---

## 4. Ψ Dynamics

An important observation: Ψ, here the tool's l₁/(d−1) of the full state (note in §2), is not constant during evolution. It oscillates significantly:

**Bell+ with active H:**
- Ψ range: 0.35 → 0.99 → 0.37 → 0.81 (oscillating)
- Period: roughly tied to Hamiltonian frequency (J and h dependent)

**W state with active H:**
- Ψ range: 0.29 → 0.93 → 0.32 → 0.90 (oscillating)
- More complex oscillation pattern due to multi-qubit correlations

This means CΨ is **time-dependent**; it crosses ¼ multiple times during a typical evolution. The question is not "is CΨ below ¼?" but "at what times is CΨ below ¼, and what does the observer experience at those moments?"

---

## 5. Operator Feedback Behavior

The operator feedback mechanism follows γ_eff = γ₀·(1 − κ·⟨O_int⟩) with ⟨O_int⟩ = ⟨σ_x ⊗ σ_x⟩ and κ = 0.5; the effective-γ column below follows this law up to the table's rounding (the Bell+ rows round inconsistently; see the Note):

| State | ⟨O_int⟩ range | Effective γ range | Notes |
|-------|--------------|-------------------|-------|
| Bell+ (H active) | 0.95 → 0.95 | 0.0025 → 0.0026 | High correlation throughout |
| Bell+ (H = 0) | 1.0 → 0.95 | 0.0025 → 0.0025 | Monotonic decay |
| GHZ N=3 | 0.0 → 0.07 | 0.005 → 0.005 | Near-zero correlation (GHZ has no σ_x⊗σ_x expectation) |
| W N=3 | 0.67 → 0.70 | 0.0033 → 0.0033 | Moderate correlation |

**Note:** The GHZ row starts at zero because σ_x⊗σ_x flips two bits and has no matrix element between |000⟩ and |111⟩ (being a σ_z⊗σ_z eigenstate does not decide it: Bell+ is one too, with ⟨σ_x⊗σ_x⟩ = 1). Exactly it stays at zero, at h = 0.9 as at h = 0, and the W row falls from 2/3 to 0.623 instead of rising: with isotropic Heisenberg bonds, a uniform x field and σ_z on every site, GHZ₃ and W₃ keep their symmetry under permutations of the sites, so ⟨σ_x⊗σ_x⟩ is a third of ⟨Σ_{i<j} X_iX_j⟩, which the Hamiltonian conserves and the dephasing damps ([Operator Feedback](OPERATOR_FEEDBACK.md) §2). The rise of both rows is the tool's clipping (Operator Feedback §5); the same zero at h = 0 is the run of [Mediator as Quantum Transistor](../../hypotheses/MEDIATOR_AS_QUANTUM_TRANSISTOR.md) §3.1. The exact t = 0 values are ⟨σ_x⊗σ_x⟩ = 1 (Bell+), 2/3 (W₃, any pair), 0 (GHZ₃, any pair); the H-active Bell+ row's 0.95 start is a transcription slip, its own effective-γ start of 0.0025 implies exactly 1.0.

---

## 6. What We Can and Cannot Conclude

### Can Conclude

- The Lindblad simulator evolves quantum states under decoherence by an Euler step with the negative eigenvalues clipped, which keeps ρ a density matrix and moves its digits against exact propagation ([Operator Feedback](OPERATOR_FEEDBACK.md) §5)
- In these runs CΨ > ¼ is the norm, not the exception, under active dynamics (other runs with active dynamics stay below it, as the GHZ₅ and GHZ₆ runs of [Operator Feedback](OPERATOR_FEEDBACK.md) §8.1 do)
- The operator feedback mechanism ties the dephasing rate to ⟨σ_x⊗σ_x⟩ at every step; on Bell+ it slows the decay while the correlation is high and so shifts it later by a closed-form time ([Operator Feedback](OPERATOR_FEEDBACK.md) §2)
- CΨ ≤ ¼ as a *dynamic constraint* is falsified by simulation

### Cannot Conclude

- Whether CΨ ≤ ¼ as an *observer bandwidth limit* is correct (this is not what the simulator tests)
- Whether the R = CΨ² framework maps correctly onto physical observables
- Whether the simulator's Ψ metric correctly captures "possibility" as the framework defines it

### Open Questions

1. Does the Lindblad simulator even test the right thing? The framework claims CΨ ≤ ¼ for *experienced reality*, not for *quantum states*. The simulator computes quantum states, not experiences.

2. Is there a way to define "observer-accessible information" within the Lindblad framework and show it respects the ¼ bound?

3. Could decoherence itself be the mechanism that enforces CΨ ≤ ¼ for observers? (Strong decoherence → classical state → CΨ small)

---

## 7. Dynamic Entanglement and Born Rule (Added 2026-02-18)

### 7.1 Subsystem Crossing

Full-system crossing is not the only mechanism. Subsystem pairs can cross
the 1/4 threshold independently:

**Bell+⊗Bell+ (N=4 ring, γ = 0.05):** Full system never crosses (Ψ_max = 0.200). But
entangled pairs (0,1) and (2,3) start at C·Ψ = 0.333 and cross at
t = 0.080 in the concurrence book (0.073 in the pairwise bridge the
February run was read with).
Cross-pairs (0,2) etc. start unentangled and never cross: the
Hamiltonian entangles them, but their C·Ψ stays below 0.15.

**Product state |+⟩⊗4:** Ψ(0) = 1.0 but C = 0 for all pairs at all
times. No crossing
at any level. Maximum coherence without correlation produces nothing.

This resolves the N-scaling barrier: crossing is local, happening between
degrees of freedom that share actual entanglement.

### 7.2 Dynamic Entanglement (Experiment 11)

The alternating state |0+0+⟩ starts with NO entanglement between pairs
(0,2): qubits 0 and 2 are both in product states. Under Heisenberg ring
dynamics with σ_z dephasing (γ = 0.05), the Hamiltonian builds entanglement
between initially unentangled subsystems:

> **Reproduction note:** the table below reports Dynamic Entanglement's
> February QuTiP `mesolve` run, read with the pairwise bridge
> C_corr = (P_AB − P_A·P_B)/(1 − P_A·P_B) of the (0,2) pair and Ψ = l₁/3,
> for |0+0+⟩ on the N = 4 Heisenberg ring (J = 1 in the Pauli book, local
> Z-dephasing γ = 0.05); every number reproduces under exact propagation,
> and the peak itself is 0.320 at t = 0.367, the §5.2 maximum of Dynamic
> Entanglement
> ([delta_calc_pairwise_bridge.py](../../simulations/crossing/delta_calc_pairwise_bridge.py)).
> The retired delta_calc tool carries the same formula. Under the
> canonical pair-CΨ book (concurrence · l₁/3) this pair never crosses ¼.
> See the reproduction note in
> [Dynamic Entanglement](DYNAMIC_ENTANGLEMENT.md).

| Time  | C_corr(0,2) | Ψ(0,2) | C·Ψ   | Event              |
|-------|-------------|---------|-------|--------------------|
| t=0   | 0.000       | 0.000   | 0.000 | No correlation     |
| t=0.1 | 0.049       | 0.301   | 0.015 | Entanglement grows |
| t=0.2 | 0.187       | 0.595   | 0.111 | Rapid increase     |
| t=0.286| 0.327      | 0.768   | 0.251 | **Crosses 1/4**    |
| t=0.35| 0.380       | 0.834   | 0.316 | Peak               |
| t=0.5 | 0.240       | 0.787   | 0.189 | Oscillating        |

This is the first demonstration of a system crossing 1/4 from below,
building enough entanglement through Hamiltonian interaction to reach
the threshold. All previous crossings were from above (starting entangled,
decohering through 1/4).

### 7.3 Born Rule at the Crossing Point

At the crossing point (t = 0.286), the reduced density matrix diagonal
for pair (0,2) was compared between unitary and Lindblad evolution:

| State | Unitary P(i) | Lindblad P(i) | Δ     |
|-------|-------------|---------------|-------|
| \|00⟩  | 0.4134      | 0.4254        | +2.9% |
| \|01⟩  | 0.2616      | 0.2567        | -1.9% |
| \|10⟩  | 0.2616      | 0.2567        | -1.9% |
| \|11⟩  | 0.0635      | 0.0613        | -3.5% |

~97% of Born probabilities come from the Hamiltonian evolution alone.
The decoherence provides a ~3% systematic correction: σ_z dephasing
shifts net probability toward the {|00⟩, |11⟩} pair (+0.0098, taken
from |01⟩+|10⟩; |11⟩ alone still decreases).

Three-basis test (σ_z, σ_x, σ_y dephasing) confirms the correction
depends on the overlap between initial state and dephasing basis,
exactly as R = CΨ² per outcome predicts.

See [Dynamic Entanglement](DYNAMIC_ENTANGLEMENT.md),
[Subsystem Crossing](SUBSYSTEM_CROSSING.md),
[Born Rule Mirror](../foundations/BORN_RULE_MIRROR.md). These tables
reproduce exactly (Pauli J = 1; committed probe
[born_rule_mirror_tables.py](../../simulations/foundations/born_rule_mirror_tables.py),
2026-07-21); the deviations have their leading orders in F94/F96.

---

*February 7, 2026*
*February 18, 2026 (added: dynamic entanglement, subsystem crossing, Born rule)*
*Simulations run independently, not by agents*
*The data is what it is. We report it honestly.*
