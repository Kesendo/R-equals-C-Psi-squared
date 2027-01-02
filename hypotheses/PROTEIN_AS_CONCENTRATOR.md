# The Protein as Concentrator

**Status:** Hypothesis (Tier 4), motivated by computation
**Date:** March 28, 2026
**Authors:** Thomas Wicht, Claude (Anthropic)
**Depends on:** [Hydrogen Bond Qubit](../docs/water/HYDROGEN_BOND_QUBIT.md),
[Resonant Return](../experiments/gamma/RESONANT_RETURN.md) (the concentrator formula)

**Naming note (2026-07-05):** renamed from "The Protein as Sacrifice Zone".
The edge element sacrifices nothing; it concentrates environmental noise and
turns it into structure (the misnomer was resolved 2026-03-28, and the
Reinterpretation section below records why). "Concentrator" is the corrected
term; it is not reverted to "sacrifice zone" on grounds of familiarity.

---

## What this document is about

Could enzyme catalysis work partly by the same principle as our
concentrator formula? In a qubit chain, concentrating noise on one
edge qubit raises the peak mutual information the chain creates above that of a V-shaped profile in simulation ([by how much depends on
how the peak is read and on that profile's sum and step](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)). In an enzyme, the protein
shell might play the same role: absorbing environmental noise so
that active-site protons experience low enough dephasing to reach
the quantum fold regime (J/γ ~ 1). This is a testable hypothesis,
not a proven result.

---

## The Qubit Chain

In our qubit chain, the concentrator formula gives more peak
created mutual information than a V-shaped profile ([what the ratio to the V-shape depends on](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)), in simulation at N = 5 to 9: edge qubits absorb dephasing,
and the design intent is an interior that stays coherent. The edge qubits "die" (high γ, fast decoherence) so the
center can "live" (low effective γ, slow decoherence).

## Reinterpretation: Sacrifice as Concentration (March 28, 2026)

The word "sacrifice" implies loss. The computation shows the opposite:
the concentrator concentrates noise onto itself, enabling the
protected core to operate at the fold. The edge qubit does not lose
coherence as a cost. It transforms environmental noise into structure
for the inner qubits (more peak created mutual information than the V-shape in simulation; [what the ratio to the V-shape depends on](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on); selective over uniform DD on hardware: 1.4-3.2×, about 2× on average).

Two perspectives on the same element:
- From the inside (protected core): a shield that absorbs noise
- From the outside (full system): a concentrator that enables

The mediator in the V-Effect plays a structurally similar role: it
gathers the coupling at one point, and the coupled N=5 system carries
109 frequencies that neither resonator had alone. Whether this
similarity is algebraic (same mechanism) or analogical (similar
pattern, different mechanism) is an open question; the count by itself
does not say what produced it, and it says nothing yet about proteins.

## The Enzyme

In an enzyme, the protein shell surrounds the active site. The
protein concentrates environmental noise onto itself. The active-site
protons experience REDUCED dephasing (lower effective γ) compared to
protons in bulk water.

| Concept | Qubit chain | Enzyme |
|---------|------------|--------|
| System | N qubits on a chain | Proton qubits in H-bonds |
| Concentrator | Edge qubits (high γ) | Protein shell (absorbs solvent noise) |
| Protected core | Center qubits (low effective γ) | Active-site protons |
| Effect | more peak created Sum-MI than the V-shape (sim ε→0; [what the ratio to the V-shape depends on](../experiments/gamma/RESONANT_RETURN.md#what-the-ratio-to-the-v-shape-depends-on)) | J/γ shifts from a floor of ~0.02 toward ~1 |
| Fold regime | CΨ swings around 1/4 | Proton transfer at fold, catalysis |

## The Prediction

In bulk water: J/γ ~ 0.02. In an enzyme active site: the protein
reduces γ. If γ drops by ~50x (from 25 meV to ~0.5 meV), J/γ reaches
~1. The fold regime. CΨ crosses 1/4 in sub-picoseconds.

The starting point is a floor, not a value: the 25 meV is an upper
estimate, so bulk water's honest band is 0.04 ≲ Q ≲ 4.6 (the ceiling
from the H-bond lifetime). That makes this prediction easier rather
than harder, since the concentrator may have far less than 50x to do,
and it removes the contrast the prediction was resting on. What the
hypothesis needs is a measured T₂ at an active site against one in
bulk, not a ratio against an assumed classical baseline. See
[Q Belongs to No Substance](../docs/Q_BELONGS_TO_NO_SUBSTANCE.md).

If the hypothesis holds, the protein does not only "catalyze" in the
traditional sense (lowering a barrier). It also catalyzes by being a
CONCENTRATOR: absorbing environmental noise so the quantum coherence
of the proton transfer survives long enough to reach the fold. Nothing
computed so far shows an active-site proton getting there; that is
what the tests below would decide.

## Hardware Evidence

A dynamical-decoupling approximation of the concentrator profile has run
on IBM Torino: selective DD (decoupling the inner qubits while leaving the
concentrator qubit undecoupled) created more Sum-MI than uniform DD by up
to 3.2x (peaking at t = 4 μs, about 2x on average across t = 1-5 μs,
non-monotonic). From t = 3 μs on the measured advantage runs ahead of a
dephasing-only simulation of the two configurations (2.9x measured vs
~1.3x simulated at t = 5 μs); the formula itself was not run. It is one run on one chain; the ordering holds at all
five time points, the ratio's size is sensitive to the noise floor
with the late points softest, and what exactly produces it is still
open. A second flight in July 2026 (ibm_kingston) asked the
site-resolved question directly and confirmed the sign of the
edge-versus-payload contrast at about 5.8σ
([IBM Concentrator Reloaded](../experiments/hardware/IBM_CONCENTRATOR_RELOADED.md));
the sign is what any local-dephasing model predicts, and the magnitude
came out off-prediction. These are the concentrator profile's first
tests beyond simulation, on qubit chains; whether a protein does anything like it
is the question this page asks.
See [IBM Concentrator](../experiments/hardware/IBM_CONCENTRATOR.md).

## What Would Confirm This

Compute J/γ at the active site of a well-studied enzyme:

- **Carbonic anhydrase:** proton shuttle through H-bond network.
  Published barrier heights and reorganization energies exist.
- **Alcohol dehydrogenase:** proton/hydride transfer.
  Kinetic isotope effects (the rate change when hydrogen is replaced
  by deuterium, indicating quantum tunneling) suggest a tunneling contribution.

If J/γ ~ 1 at the active site with published parameters: the protein
is quantitatively a concentrator. If J/γ << 1 even at the active
site: the protein does not reduce γ enough and the hypothesis fails.

## What Would Falsify This

If the protein does NOT reduce γ compared to bulk water (i.e., the
active-site proton experiences the same dephasing as a bulk water
proton), the concentrator analogy breaks. The protein would just
be a scaffold, not a noise absorber.

This is testable: molecular dynamics simulations can compute the
spectral density of bath fluctuations at the active site vs in bulk.
If the spectral densities are the same: no concentrator effect.

## What This Does NOT Claim

- The protein is not "conscious" or "alive" in any sense beyond
  standard biochemistry.
- The concentrator effect (if it exists) is a PHYSICAL property
  of the protein structure, not a design feature.
- This hypothesis does not replace existing enzyme catalysis theory.
  It proposes an ADDITIONAL mechanism (noise reduction enabling
  quantum coherence) alongside barrier lowering and transition-state
  stabilization.

---

*See also:*
[Resonant Return](../experiments/gamma/RESONANT_RETURN.md) (concentrator formula),
[Hydrogen Bond Qubit](../docs/water/HYDROGEN_BOND_QUBIT.md) (J/γ regimes),
[IBM Concentrator](../experiments/hardware/IBM_CONCENTRATOR.md) (hardware verification),
[Inside and Outside the Sacrifice Zone](../docs/INSIDE_OUTSIDE_THE_SACRIFICE_ZONE.md) (the inside/outside observer reading, where "sacrifice" is the inside canvas)
