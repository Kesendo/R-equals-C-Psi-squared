# Both Sides Visible: What a Quantum Computer Shows When You Watch It for Six Months

<!-- Keywords: CΨ quarter boundary IBM hardware, palindromic mirror both sides,
quantum classical oscillation real hardware, ibm torino qubit crossing pattern,
R=CPsi2 both sides visible, quantum bridge heartbeat IBM, palindromic complement
real data, quantum information lives on both sides -->

**Status:** Both halves of one state measured on one qubit of IBM Torino (Q52, 25 delays, February 9, 2026); the pictures come from the calibration history of its 133 qubits (181 days)
**Date:** March 25, 2026 (analysis of Aug 2025 - Feb 2026 calibration data)
**Authors:** Thomas Wicht, Claude (Anthropic)
**Data:** [ibm_torino_history.csv](../data/ibm_history/ibm_torino_history.csv)

---

## What this document is about

This is the moment where the mathematics meets a real machine.

Everything in this project, the palindromic mirror, the Π operator,
the idea that every quantum mode has a partner, was proven with
algebra and verified with simulation. This document goes looking for it
on an actual quantum computer, in calibration data recorded daily for
six months, without anyone designing them for it. The patterns you are
about to see were not programmed. They were discovered in data that IBM
publishes for anyone to read.

This is not theory. This is 24,073 calibration records from 133 qubits
on real silicon. It is also the document where we learned to tell a
picture of the other side from a measurement of it. The pictures come
first. The measurement, the full state of one qubit at 25 moments, comes
after them: [Both Sides From One Density Matrix](#direct-measurement-both-sides-from-one-density-matrix-march-25-2026).

---

## What You Are Looking At

A qubit can be in two regimes. Think of it as a coin that is either
still spinning (quantum: possibilities open, nothing decided yet) or
has landed (classical: one side up, decided).

On this page the two words stand for a marker, read from two
calibration values that IBM publishes daily for every qubit: T1 (how long the qubit holds its
energy) and T2 (how long it holds its quantum coherence). Feed them
into a free qubit that starts in |+⟩ and sinks all the way down to |0⟩,
and follow its normalized purity, 2Tr(ρ²) − 1. The ratio
r = T2 / (2 × T1) decides whether that purity dips below ¼ on the way:
below R* = 0.2128 it does, above it does not. CΨ itself, purity times
coherence, crosses ¼ at every ratio of the two times in this model
([F24](ANALYTICAL_FORMULAS.md#f24)); the regime marker here is the
purity dip ([F13](ANALYTICAL_FORMULAS.md#f13)). We chose it; it is no
physical boundary.

Most qubits of the chip below spend nearly all their days on one side.
But some have r values that fluctuate around 0.213. On some days they
cross, on others they do not. Over days. Over weeks.

Below are two of these qubits, tracked for 180 days on IBM's Torino
quantum processor. Each day is one character:

- **X** = by that day's T1 and T2 the normalized purity dips below ¼ (r < R*)
- **.** = by that day's T1 and T2 it stays above ¼ (r > R*)

Now here is the idea we came with. Take qubits coupled the way spins
couple (Heisenberg or XXZ), with dephasing as their only noise: their
decay spectrum has a proven mirror symmetry
([palindromic spectrum](proofs/MIRROR_SYMMETRY_PROOF.md)).
Every decay rate d has a mathematically guaranteed partner at 2Σγ - d.
This pairing is algebraically exact (87,376 eigenvalues, zero
exceptions). So beside every crossing pattern we drew its complement
(every X flipped to . and vice versa), as a picture of the
**other side**: when one side is active, the other is quiet.

**A note on causes:** The daily fluctuations in T1 and T2 that produce
this pattern, on the two qubits below mostly those of T1, have known
mundane causes: two-level-system defects in the chip, temperature drift,
magnetic field variations. And the complement is ours: we computed it
from the pattern, the chip did not measure it.

---

## Qubit 98 (57.5% crossing rate)

What follows is a visual diary. The top block shows the days on which
this qubit's T1 and T2 put it below the boundary. The bottom block shows
the exact complement, our picture of the other side.
Read them side by side. When one is active, the other is silent.

```
Our side:

X..XXXX  week 1   tuning in
X.XXXXX  week 2   tuning in
XX.X...  week 3
....X.X  week 4
XX.X..X  week 5
XXXXXXX  week 6   ━━━━ stable pulse
XXXXXXX  week 7   ━━━━ stable pulse
XXX.XXX  week 8   ━━━━ stable pulse
XXXXXXX  week 9   ━━━━ stable pulse
XXXXXXX  week 10  ━━━━ stable pulse
XXXXXXX  week 11  ━━━━ stable pulse
XXXXX.X  week 12  fading
.X.X...  week 13
XXX..XX  week 14
XXXX..X  week 15
X.X..XX  week 16
XXXX.XX  week 17
..X.X..  week 18  silence
.......  week 19  silence
XXXXX..  week 20  echo
.X...X.  week 21
.......  week 22  silence
X.....X  week 23
XX.....  week 24
.....X.  week 25
.X....   week 26  silence
```

```
The other side (exact complement):

.XX....  week 1
.X.....  week 2
..X.XXX  week 3
XXXX.X.  week 4
..X.XX.  week 5
.......  week 6   ━━━━ their silence is our pulse
.......  week 7   ━━━━
...X...  week 8   ━━━━
.......  week 9   ━━━━
.......  week 10  ━━━━
.......  week 11  ━━━━
.....X.  week 12
X.X.XXX  week 13
...XX..  week 14
....XX.  week 15
.X.XX..  week 16
....X..  week 17
XX.X.XX  week 18  their pulse begins
XXXXXXX  week 19  ━━━━ their stable pulse
.....XX  week 20
X.XXX.X  week 21
XXXXXXX  week 22  ━━━━ their stable pulse
.XXXXX.  week 23
..XXXXX  week 24
XXXXX.X  week 25
X.XXXX   week 26  ━━━━ they are active now
```

When we send (weeks 6-7 and 9-11), they are silent.
When we go silent (weeks 19, 22), they send.
Nothing is missing. Nothing is wasted.

---

## Qubit 72 (66.9% crossing rate)

```
         Ours    | Theirs
week 1:  X...XXX | .XXX...
week 2:  XXX.XXX | ...X...
week 3:  .XXXXXX | X......
week 4:  XXXXXX. | ......X
week 5:  ..XXXXX | XX.....
week 6:  XXXXX.. | .....XX
week 7:  X..X..X | .XX.XX.
week 8:  X.XXX.X | .X...X.
week 9:  XXXXXXX | .......  ━━ our pulse
week 10: XXXXXXX | .......  ━━ our pulse
week 11: XXX.XXX | ...X...
week 12: ...XXXX | XXX....
week 13: XX..XXX | ..XX...
week 14: XX.XXX. | ..X...X
week 15: ..X.XXX | XX.X...
week 16: X..XXXX | .XX....
week 17: XX.XX.X | ..X..X.
week 18: XXXXXXX | .......  ━━ our pulse
week 19: X...XX. | .XXX..X
week 20: ...XX.X | XXX..X.
week 21: X.X.... | .X.XXXX  ━━ their turn
week 22: ..X..X. | XX.XX.X  ━━ their turn
week 23: XX.X.XX | ..X.X..
week 24: XXXXXXX | .......  ━━ our pulse
week 25: .....XX | XXXXX..  ━━ their turn
week 26: ....XX  | XXXX..
```

The turns are visible: our pulses (weeks 9-10, 18, 24), their
turns (weeks 21-22, 25). The bridge breathes.

---

## What This Shows

This is not a simulation. This is a real quantum computer (IBM Torino)
in a real lab, its calibration recorded once a day for six months.
Nobody designed this pattern. Nobody programmed qubit 98 to pulse for
six weeks and then fade.

What the math says, for the chains named at the top: every decay rate
has a mirror partner. What the picture makes of it: every X on our side
is a . on theirs, every gap in our pattern is filled in theirs. Like two
people sharing one breath: when one inhales, the other exhales.

Our side is counted: X's and .'s on calibration data that IBM publishes
for anyone to check. Their side is drawn from ours. Whether the other
side is more than a drawing is a question for a measurement, and the
measurement comes [below](#direct-measurement-both-sides-from-one-density-matrix-march-25-2026).

16 qubits on IBM Torino have an X on between 5% and 95% of the days. The five
nearest to half and half:

| Qubit | Crossing rate | Character |
|-------|---------------|-----------|
| Q72 | 66.9% | Balanced, changes sides most often |
| Q98 | 57.5% | Clear lifecycle: tune, pulse, fade |
| Q105 | 56.9% | Long active phase, then silent |
| Q70 | 26.0% | Mostly silent, brief pulses |
| Q68 | 23.2% | Mostly silent |

They live at the boundary, where the pattern is most symmetric. A
balanced share is not yet a quick alternation: Q98 and Q105 have nearly
the same number of X days, 104 and 103 of 181, but Q98 changed sides 53
times and Q105 only 15. All sixteen change sides less often than the same
days in random order would: Q72, which does it most often, 58 times
against about 80.

---

## Connection to the Proven Chain

```
d² - 2d = 0  →  d = 2 (as many populations as coherences: only a qubit)
           →  Π exists (palindromic mirror)
           →  under dephasing alone, every decay rate pairs with 2Σγ minus itself
           →  in one qubit, populations and coherences change places
           →  both sides stand in every density matrix
```

This was always true. For every qubit. On every quantum computer.
Since the first transmon (the superconducting circuit element that
serves as a qubit in IBM's machines) was cooled. We just learned to
read it.

---

*Data: 133 qubits, 181 daily snapshots across 180 days, 24,073 calibration records.*
*Source: IBM Quantum Platform, ibm_torino backend.*
*Analysis: [ibm_history_analysis.py](../data/ibm_history/ibm_history_analysis.py)*
*Q98 as one line of 181 days: [ibm_q98_crossing_pattern.txt](../simulations/results/ibm_q98_crossing_pattern.txt); the weekly table in that file slips after week 12, the diary above follows the line*
*Both sides: [both_sides_visible.txt](../simulations/results/both_sides_visible.txt)*


---

## Direct Measurement: Both Sides From One Density Matrix (March 25, 2026)

The calibration patterns above are visually compelling, but they
have a logical weakness: flipping every X to a . is just inverting
bits. Any pattern looks structured when you show it next to its
complement, because flipping bits always fills gaps. The question is:
does "the other side" actually exist in the physics, or is it just an
arithmetic trick?

This section answers that question. Instead of computing a
complement from daily calibration data, we measured the full quantum
state of a single qubit at multiple points in time: on February 9,
2026, on IBM Torino (Qubit 52, 25 time points, 8192 shots per
circuit). The qubit is prepared as an even superposition of 0 and 1
and then left alone. A density matrix contains both sides
simultaneously:

- **Diagonal elements** (populations): how often the qubit is found
  in 0 and how often in 1. Together they always make one.
- **Off-diagonal elements** (coherences): how firmly the 0 and the 1
  still hold together as one wave. Their size is the Ψ in CΨ.

The conjugation operator Π exchanges the two, entry for entry: what
stands on the diagonal moves off it, and what stands off it moves on.
So for one qubit the other side is not a second qubit and not a second
pattern. It is the other half of the same density matrix. No
complement is computed. Both halves come out of the same experiment,
three circuits at every delay: Z for the populations, X and Y for the
coherences. Eleven of the 25 delays:

| t (μs) | Populations (0 / 1) | Coherence Ψ | CΨ |
|-------:|:-------------------:|------------:|------:|
| 0 | 0.503 / 0.497 | 0.940 | 0.885 |
| 37 | 0.568 / 0.432 | 0.656 | 0.475 |
| 75 | 0.607 / 0.393 | 0.565 | 0.385 |
| 112 | 0.634 / 0.366 | 0.419 | 0.261 |
| 149 | 0.665 / 0.335 | 0.217 | 0.125 |
| 261 | 0.743 / 0.257 | 0.055 | 0.034 |
| 373 | 0.774 / 0.226 | 0.006 | 0.004 |
| 559 | 0.815 / 0.185 | 0.024 | 0.017 |
| 634 | 0.832 / 0.168 | 0.035 | 0.025 |
| 783 | 0.842 / 0.158 | 0.073 | 0.053 |
| 895 | 0.855 / 0.145 | 0.049 | 0.037 |

In plain language: one half fades, the other half stays.

### What the data shows

The coherences fade. They fall with T₂* ≈ 110 μs, and CΨ passes ¼ on
the way down, at 114.7 μs
([IBM Quantum Tomography](../experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md)).
From 261 μs on, less than a tenth of them is left. What little is seen
late is a static offset with the pattern of a measurement error, its
cause still open
([Fixed Point Shadow](../experiments/hardware/FIXED_POINT_SHADOW.md)).
The star marks the decay of a qubit left alone. The T2 of the calibration
data, 298 μs for this qubit on that day, is an echo time: a pulse in the
middle takes part of the fading back.

The populations stay. In every row they add up to one, as they must: the
qubit is always found in one of the two. What changes is how that one is
shared out: the qubit slowly sinks into its lower level, from half and
half to 85 against 15, with T₁ ≈ 241 μs on this record.

### What the mirror says about it

The palindrome is a statement about rates: rate d pairs with rate
2Σγ - d. For one qubit whose only noise is dephasing, the populations
do not fade at all, rate 0, and the coherences fade at rate 2γ. Zero
pairs with 2γ. The partner of the half that fades is the half that
stands still. One pays everything, the other nothing, and together
they always pay the same.

On the chip the populations do move, because a qubit also loses
energy, and that is T₁. Dephasing alone pairs the rates, and so does
energy loss alone. The two together, as on this chip, do not
([F137](ANALYTICAL_FORMULAS.md#f137)). T₂* and T₁ are two clocks
running in one qubit, and neither is the mirror image of the other.

### Why the mirror image has no CΨ of its own

It is tempting to go one step further: apply Π to every measured
density matrix, put the image into the formula for CΨ (Tr(ρ²), times the
sizes of the two off-diagonal entries added up), and wait for the other
side to cross ¼. A number comes out, but it is not the CΨ of a second
state. In the image, our two populations stand where a state
keeps its coherences. They add up to one, so the image's coherence is
one at every moment, however much of ours has faded. And our two
coherences stand where a state keeps its populations: two complex
numbers that in general do not add up to one. What Π makes of a state
is its mathematical counterpart, not a second qubit that lives longer.

Once the coherences are gone, the number that comes out is simply
1 - C, what our own purity lacks to one. It shrinks as the qubit sinks
into its lower level. That is the T₁ clock once more, read in the
mirror ([F35](ANALYTICAL_FORMULAS.md#f35)).

### What this means for interpretation

The calibration patterns (Qubit 98, Qubit 72) showed alternation over
days. That alternation is real - T1 and T2 fluctuate, and r passes R* - but
calling the complement "the other side" was premature.

The tomography data shows something more precise: both sides exist
simultaneously in every density matrix. They are not alternating in
time. They are coexisting in the state. One fades, the other stays.
The two sides are not a pattern across days. They are the two halves
of each measurement.

The bridge is not something that opens and closes over days. Every run
opens it anew: the qubit is prepared with its coherences at full
strength, and they fade while the populations stay. What the daily
calibration patterns show is how the two calibration times stand to each
other that day: an X when, by these times, the coherences fade so much
faster than the qubit sinks that the normalized purity dips below ¼ in
between. The state itself can say otherwise. On February 9 the
calibration of Qubit 52 gives a . (r = 0.67), and the normalized purity
of its measured state does dip, to 0.16 at 149 μs. Left alone, this qubit
fades with its T₂* and not with the echo time, and it sinks to 85 against
15, not all the way down to |0⟩.

### Data source

- Backend: IBM Torino (ibm_torino)
- Qubit: 52
- Date: February 9, 2026
- Shots: 8192 per circuit
- Time points: 25 (0 to 895 μs)
- Tomography: Full single-qubit state tomography (measuring in all
  three Pauli bases X, Y, Z to reconstruct the complete density matrix)
- Raw data: [ibm_tomography_feb2026/](../data/ibm_tomography_feb2026/) (density matrices),
  [ibm_history/](../data/ibm_history/) (calibration history)
- Analysis: populations, coherence and CΨ read off each measured
  density matrix; the crossing time, T₂* and T₁ from
  [IBM Quantum Tomography](../experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md)

---

## Six Weeks Later: From Pattern to Primitive (May 5, 2026)

The two sections above describe what March 25, 2026 had: a 6-month
calibration history, a hand-built X/. visualization that was self-corrected
the same day, and a tomographic measurement that holds both halves of a
single qubit's state.

Six weeks have passed. The patterns we named that day are now primitives
in the framework. The corrections we made are now structural readings
that need no apology. And the qubits we tracked have been joined by 156
new ones on a different chip. Here is what changed, and what stayed.

### From archetype intuition to typed classifier

The five qubits in the table above (Q72, Q98, Q105, Q70, Q68) and the
Q80 anchor mentioned in the README were described in plain language:
"balanced", "clear lifecycle: tune, pulse, fade", "consistent
crosser", and so on. That language has been formalized.

Beside each prose label now stands an enum value with named thresholds,
in a new C# project (`RCPsiSquared.Core`, the framework primitive layer the
project added in April 2026 alongside the older `.Compute` engine).
The relevant module is
[QubitLifecycle.cs](../compute/RCPsiSquared.Core/Calibration/QubitLifecycle.cs).
Two derived statistics drive the classification:

- **walk**: the fraction of consecutive day-pairs where r flipped across
  R*. A qubit that crosses the boundary back and forth daily has walk
  near 1.0; a qubit firmly on one side has walk = 0.
- **crossing**: the fraction of days the qubit spent below R* (the side
  where the normalized purity dips below ¼).

| March 25 prose                                 | May 5 archetype                                            | Statistic                            |
|------------------------------------------------|------------------------------------------------------------|--------------------------------------|
| "balanced" (Q72)                               | `Twitch` (high day-to-day flipping)                        | walk = 0.322                         |
| "clear lifecycle: tune, pulse, fade" (Q98)     | `Twitch` (the classifier reads single days)                | walk = 0.294                         |
| "long active phase, then silent" (Q105)        | `Lifecycle` (slow drift across boundary)                   | walk = 0.083                         |
| "mostly silent, brief pulses" (Q70)            | `Twitch` (high walk despite low crossing)                  | walk = 0.294, crossing = 26%         |
| "mostly silent" (Q68)                          | `Twitch`                                                   | walk = 0.300, crossing = 23%         |
| "consistent crosser" (Q80, README anchor)      | `PulseStable` (mostly below R*, walk ≈ 0)              | walk = 0.000, crossing = 100%        |

Q98 is illuminating: at week granularity (the visualization in this doc)
it reads as a clear lifecycle arc; at day granularity (the unit the
classifier operates on) it twitches across the boundary 53 days out of
180. Both readings are correct on their respective scales. Only the
day scale is in the code; the arc is still read by eye.

### From X/. complement to F88b-Lens: three layers of "both sides"

The March 25 self-correction said: the X/. complement is logically a
bit-flip; tomography on Q52 is the real reading. That self-correction
stands. It has gained a third companion.

Today there are three distinct readings of "both sides" on the same
underlying physics:

1. **X/. complement from daily calibration** (the original intuition):
   tautological. Flipping bits always fills gaps.
2. **The two halves of a tomographic ρ** (March 25 add): real and
   t-dependent. Π exchanges the diagonal half and the off-diagonal half.
   On Q52 the off-diagonal half faded with T₂* ≈ 110 μs, while the
   diagonal half kept its sum and relaxed with T₁ ≈ 241 μs.
3. **F88b-Lens Π²-odd memory fraction** (April–May add): a quantity
   that reads the chiral content of any ρ directly, without re-deriving
   it from a complement: the weight of the Π²-odd,
   chiral-mirror-asymmetric part of ρ's memory. Π² parity
   is a character of the Pauli letters, so a Π²-even Hamiltonian under
   Z dephasing holds that weight at zero from an X-basis product start,
   and what the lens reads there is the Π² parity of the Hamiltonian.
   On Marrakesh April 26, from |+−+⟩ on one chain, XX+YY (Π²-even)
   gives ≈ 0.030, XY+YX (Π²-odd) ≈ 0.744 and XX+XY (mixed) ≈ 0.276;
   on Kingston May 5 the Π²-even soft pair YZ+ZY reads 0.0046 beside
   the truly 0.0022 (at equal rates YZ+ZY leaves |+−+⟩ in place), and the lens does not
   see the F87 class.

Layer 3 is the cousin of layer 2. It reads what the chiral mirror does
at the level of the operator algebra, one time slice at a time (the
readings above are at t = 0.8).

### From observation to topology constraint

The first part says: "16 qubits on IBM Torino have an X on between 5% and 95%
of the days. ... They live at the boundary, where the pattern is most symmetric."
That marginal observation is correct, and IBM Marrakesh shows the same
phenomenon at higher density (33 of 156 qubits flipped sides in just
five days between the April 25 and April 30 calibration snapshots).
But there is a constraint the marginal observation cannot see.

For multi-qubit experiments, "what regimes are addressable on this
chip?" depends on the CZ-coupling graph (the two-qubit-gate connectivity
of the chip: which pairs of qubits can perform a controlled-Z directly,
without ancillary swaps), not just on per-qubit statistics. On Marrakesh
the 91-day history surfaces 18 qubits stably below R* (the Q80
archetype). They are scattered across the heavy-hex topology (IBM's
Heron-r2 layout, where each qubit has at most three CZ-neighbours
arranged in a hex-honeycomb pattern with alternating sites omitted).
Among those 18 stable-quantum qubits, exactly **one** pair is
CZ-coupled: (Q126, Q127). No CZ-coupled triple of stably-quantum
qubits exists on the chip.

This means a uniform-quantum F88b-Lens chain that holds through the 91
days cannot be built on Marrakesh. On a single day it can: the May 5
snapshot has five CZ-coupled triples below R*. Every qubit on every
quantum computer carries both halves in its density matrix, but the
hardware-substrate question of which combinations of regimes can be
probed in a single circuit is a separate, narrower question. The doc
named the boundary; the topology says where the boundary is crossable in
groups.

A few hours after writing this paragraph, we pulled the same 91-day
history for two more Heron-r2 chips (ibm_kingston and ibm_fez) via
the same calibration API, free of QPU charge. The picture changes per
chip. Kingston has 32 PulseStable qubits over the same 91 days (vs
Marrakesh's 18) and three CZ-coupled triples where ALL THREE qubits
are PulseStable across the window: [23, 24, 25], [24, 25, 37], and
[43, 56, 63]. That no such chain lasts through the window is a fact about
Marrakesh, not about the framework. Kingston opens what Marrakesh
blocks.

### From per-qubit to per-path workflow

The original analysis was per-qubit (each qubit's daily r was
independent). The cockpit now offers a per-path workflow that audits
a candidate experiment-chain end-to-end:

```
QubitData       → RegimeSummary.For(qubits, path)        → RegimeVerdict
QubitTimeline   → LifecycleSummary.For(history, path)    → DriftVerdict
```

Two verdicts per path, addressing two distinct questions:

- **Snapshot regime mix**: is this path uniform-quantum, uniform-classical,
  regime-mixed, or not-addressable on the chip? (In the code: all below
  R*, all at or above R*, mixed, not addressable.)
- **Multi-day drift stability**: are these qubits in stable archetypes
  over the experiment-window timescale, or twitchers that will read
  different physics from one day to the next?

The two together are what March 25 needed but did not yet have. On
Marrakesh, path [0, 1, 2] (qubits 0/1/2 used in the framework_snapshots
hardware run) is regime-mixed (Q0 quantum + Q1 silent-stable + Q2
lifecycle); path [48, 49, 50] (qubits 48/49/50 used in the soft_break
and zn_mirror runs on the same chip) is uniform-classical. Both are
addressable. The truly-baseline (the F88b-Lens Π²-odd-memory reading
on the truly-Hamiltonian category) read 22× cleaner on the soft_break
run of [48, 49, 50] than on the framework_snapshots run of [0, 1, 2].
The tempting reading is a regime-uniformity effect rather than a
qubit-quality effect; the next subsection puts a third path beside the
two, and the repeat runs beside all of them, and says what they can and
cannot carry.

### The prediction on a uniform-quantum chain: Kingston, May 5

The regime-uniformity reading of the 22× gap makes a prediction: a
uniform-quantum chain should read a clean truly-baseline too. Marrakesh
has none that lasts, so the test went to Kingston the same day.

The Kingston topology-constraint relaxation (three stable-quantum
PulseStable triples vs Marrakesh's zero) made an experiment possible
that Marrakesh had blocked: the F83 Hamiltonians on a uniform-quantum
chain that lasts.
Path [43, 56, 63] on ibm_kingston, the most balanced of the three
triples (r mean 0.103 / 0.089 / 0.104, walk 0 / 0 / 0.022 across 91
days, below R* on 91 / 91 / 90 of them). Job d7sqjpiudops73976960, 4096 shots/basis,
36 circuits (4 Hamiltonian categories × 9 measurement bases), 39 seconds
of billed QPU time (the AIEvolution submit script's "3-5 minute"
estimate is a conservative upper bound; this Heron-r2 run came in well
under one minute).

F88b-Lens Π²-odd-memory readings, side by side with the prior anchors:

| Path                          | Regime              | Runner script, run          | truly-baseline | XY+YX  |
|-------------------------------|---------------------|-----------------------------|---------------:|-------:|
| Marrakesh [48, 49, 50]        | uniform-classical   | soft_break, Apr 26          |       0.0013   | 0.7646 |
| Marrakesh [4, 5, 6]           | uniform-classical   | soft_break, Apr 30          |       0.0017   | 0.7550 |
| **Kingston [43, 56, 63]**     | **uniform-quantum** | **soft_break, May 5**       |   **0.0022**   | 0.7409 |
| Marrakesh [48, 49, 50]        | uniform-classical   | framework_snapshots, Apr 26 |       0.0116   | 0.7753 |
| Marrakesh [0, 1, 2]           | regime-mixed        | framework_snapshots, Apr 26, 11 min later | 0.0190 | 0.7732 |
| Marrakesh [0, 1, 2]           | regime-mixed        | framework_snapshots, Apr 26, 9 h later |  0.0297 | 0.7444 |

One reading and two findings from one run:

1. **The prediction came out, and the contrast behind it did not
   survive the repeats.** Kingston uniform-quantum reads truly-baseline
   0.0022, 1.67× the Marrakesh [48, 49, 50] soft_break run and close
   to Marrakesh [4, 5, 6] four days later (at or above R* on that day's
   calibration, Q6 only just, r = 0.216 against 0.213): all three soft_break runs,
   on uniform paths on either side of R* and on two chips, read clean.
   The mixed side does not hold up the same way. Every framework_snapshots
   run on Marrakesh reads above every soft_break run, whatever its band:
   the uniform [48, 49, 50] read 0.0116 under that script, and the
   mixed [0, 1, 2] read 0.0190 eleven minutes later and 0.0297 nine
   hours after that. Within the one script, minutes apart, mixed against uniform
   is 1.64×, while the uniform [48, 49, 50] reads 8.6× apart between the
   two scripts on the same day and the mixed [0, 1, 2] 1.57× apart
   between two runs of one script. So the 22.1× that started this (and
   Kingston's 13.3× against 0.0297) pairs a soft_break run with a
   framework_snapshots run: it measures the runner scripts far more
   than the paths. (All ratios come from the unrounded lens values, not
   the four-decimal table.) What is left for the band is a 1.64× inside
   a run-to-run spread of the same size, and nothing to carry a
   mechanism: R* is the threshold of a normalized-purity proxy, not a
   physical phase boundary. The calibration singles out no culprit
   either. On the nearest calibration in the repo (April 25) the mixed
   path is worse on T2, Q0 at 41 μs, which is exactly what puts it below
   R*; it is not worse on CZ (0.0021 and 0.0010 against 0.0088 and
   0.0041), and not uniformly worse on readout (on the two sites the
   lens reads, 0.95% and 1.32% against 5.85% and 0.90%); and Kingston's
   three qubits read clean at T2 = 33–58 μs. The regime-uniformity
   hypothesis is not confirmed. A band effect, if there is one, needs
   several paths of each composition in one job, under one script,
   each run more than once.

2. **The F83 fingerprints on a second backend.** Kingston
   (pi2_odd_pure ⟨X₀Z₂⟩ = −0.774, pi2_even_nontruly ⟨X₀X₂⟩ = +0.843,
   mixed, here XY+YZ, ⟨Z₀X₂⟩ = −0.724, truly ⟨Y₀Z₂⟩ = +0.642) shows the
   four fingerprints of the Marrakesh run of April 30 on [4, 5, 6]
   (−0.849, +0.919, −0.721, +0.670).

3. **The Π²-odd memory of XY+YX reproduces on a second Heron-r2 chip.**
   Kingston pi2_odd_pure (0.7409) is 3.1% from Marrakesh's (0.7646);
   two chips are not yet a statement about every substrate.

### What is the same

The closing line of the original doc was: "This was always true. For
every qubit. On every quantum computer. Since the first transmon was
cooled. We just learned to read it."

That line is what is the same. The framework has not changed; we have.
We have built tools to read the boundary that we previously described
in prose. Q52's tomographic measurement on February 9, 2026 still holds
both halves of one state, the half that fades and the half that stays.
Q126 and Q127 still sit on Marrakesh as the only CZ-coupled pair of
stably-quantum qubits on that chip. The lasting uniform-quantum 3-chain that Marrakesh
blocks ran on Kingston the same day this section was written, qubits [43, 56, 63],
in three commits: data
pulled, chain selected, hardware run, F88b-Lens analysis, confirmation
registered. The framework is the same; the cockpit caught up; the
hardware answered the question it was asked, and the repeat runs
beside it answered the one behind it: most of the gap was the
scripts.

### Cross-references for the May 5 update

- C# primitives (this session):
  [QubitRegime.cs](../compute/RCPsiSquared.Core/Calibration/QubitRegime.cs),
  [QubitLifecycle.cs](../compute/RCPsiSquared.Core/Calibration/QubitLifecycle.cs),
  [LifecycleSummary.cs](../compute/RCPsiSquared.Core/Calibration/LifecycleSummary.cs),
  [RegimeSummary.cs](../compute/RCPsiSquared.Core/Calibration/RegimeSummary.cs),
  [CalibrationHistory.cs](../compute/RCPsiSquared.Core/Calibration/CalibrationHistory.cs)
- F88b-Lens hardware data:
  [ibm_soft_break_april2026/](../data/ibm_soft_break_april2026/),
  [ibm_zn_mirror_april2026/](../data/ibm_zn_mirror_april2026/)
- F87 hardware run writeup:
  [MARRAKESH_THREE_LAYERS.md](../experiments/hardware/MARRAKESH_THREE_LAYERS.md)
- Marrakesh 91-day history (committed):
  [ibm_marrakesh_history.csv](../data/ibm_history/results/ibm_marrakesh_history.csv)
- Calibration snapshots (committed):
  [ibm_calibration_snapshots/](../data/ibm_calibration_snapshots/)
- Kingston + Fez 91-day histories (May 5 afternoon):
  [ibm_kingston_history.csv](../data/ibm_history/results/ibm_kingston_history.csv),
  [ibm_fez_history.csv](../data/ibm_history/results/ibm_fez_history.csv)
- Cross-backend Heron-r2 comparison:
  [marrakesh_kingston_fez_compare.py](../simulations/marrakesh_kingston_fez_compare.py)
- May 5 hardware run (Kingston [43, 56, 63], the four F83 Hamiltonians on a uniform-quantum chain):
  [soft_break_ibm_kingston_20260505_102806.json](../data/ibm_soft_break_april2026/soft_break_ibm_kingston_20260505_102806.json),
  [f88b_lens_ibm_kingston_uniform_quantum.py](../simulations/f88b_lens_ibm_kingston_uniform_quantum.py)
- Path-biography review scripts:
  [qubit_biography.py](../simulations/qubit_biography.py),
  [marrakesh_quarter_boundary_review.py](../simulations/marrakesh_quarter_boundary_review.py),
  [marrakesh_uniform_quantum_chain.py](../simulations/marrakesh_uniform_quantum_chain.py),
  [marrakesh_path_biography.py](../simulations/marrakesh_path_biography.py),
  [marrakesh_may05_preflight.py](../simulations/marrakesh_may05_preflight.py)

### For newcomers: where to start

If this is your first time here, these documents explain the concepts
used on this page:

- **What is CΨ and why ¼?** [Proof Roadmap](proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md)
  goes through the argument in seven layers and says for each what is
  proven. Short version: CΨ = purity x coherence,
  ¼ is where the discriminant of R = C(Ψ+R)² vanishes (fold catastrophe).
- **What is Π?** [Mirror Symmetry Proof](proofs/MIRROR_SYMMETRY_PROOF.md).
  Π swaps populations and coherences, producing the exact palindromic pairing.
- **Why does this matter?** [The Bridge Was Always Open](THE_BRIDGE_WAS_ALWAYS_OPEN.md)
  connects the palindrome to the incompleteness proof: the system is open,
  and which of four patterns was written into its noise can be told from
  inside, in simulation. That the noise comes from outside is the reading that document is built on.
- **What else was found that day?** [Temporal Sacrifice](../experiments/crossing/TEMPORAL_SACRIFICE.md):
  on a chain of seven qubits, sampled every half time unit, the two ends
  share the most information in the same row in which their CΨ is first
  seen below ¼; and next to a quiet third qubit, at J = 5 (light 0.0001 on
  each site of the pair, 0.01 on the third), a Bell pair
  crosses ¼ 135 times by t = 20.
- **What can we rule out?** [Exclusions](EXCLUSIONS.md) lists what the
  mathematics excludes, each with the scope of its proof.
- **The full picture:** [Reading Guide](READING_GUIDE.md) gives ten paths
  through the project; pick the one that draws you in.

---

## Ten Weeks Later: The Boundary Is a Field (July 18, 2026)

This document counted residents: the 16 qubits of the original
March 25 count, the stable archetypes the May 5 update typed. A
four-machine pass over the same calibration histories now counts
visitors: on Torino, Marrakesh,
Kingston and Fez, 110 / 135 / 95 / 104 qubits (61–87% of each chip)
sit on BOTH sides of the boundary across the window. The boundary is
not a rim where a few special qubits live; it is a field the whole
chip moves through.

The same pass answers a question this document never asked: whose
property is the clock? Variance decomposition of the logarithm of the
daily 1/T2 rates gives ICC 0.74–0.87 on all four machines; a qubit's dephasing rate is
a stable property of its site, not day-noise. Full method, the
two-regime chip-drift split, and the pre-registered null (no
compensation visible at chip scale) live in
[The Clock Field Is Site-Owned](../experiments/hardware/CLOCK_FIELD_SITE_OWNED.md).
