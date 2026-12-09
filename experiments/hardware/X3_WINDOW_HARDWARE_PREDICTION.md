# The X^⊗3 window under a turned frame: a hardware prediction, pre-registered and flown

<!-- STAGE 0 SWEEP RECORD
Stores searched 2026-11-13 for the X^⊗3 window of YZ+ZY, sign twins, an echo or delay before the last pulse, twirling, a lit string decaying at the price, a conserved Z parity on hardware, and the dephasing rates prior flights inferred.
data/ibm_f83_signature_april2026/README.md, section "The X^⊗3 window": the break measured on Marrakesh [4, 5, 6] 2026-04-30 and on Kingston [43, 56, 63] 2026-05-05 (the Kingston JSON in data/ibm_soft_break_april2026/, whose README documents only the 2026-04-26 Marrakesh run), what it is not (the Trotter circuit, stochastic Pauli noise between the factors), the letter fingerprint; simulations/f83_xn_window.py its post-hoc fit over 18 readings of two classes (94 with ideal gates, 70 with an end detuning, 3.6 with all nineteen letters, seven at their bounds; that 70 is a different sum from the ten-reading 70 of §2 below).
experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md and data/ibm_reality_window_october2026/: §2 fitted the nineteen letters to the forbidden readings of all four April classes at once, XY+YX and YZ+ZY from the same job among them (30 readings), and reached a small sum only with a middle-qubit detuning twenty times its bound; flown 2026-10-29 on the same Marrakesh path, XY+YX only; §5 the letter bounds; §6 the execution options set explicitly; §7 the odd-Y excess no library letter carries, the three carriers tested, the price-pair detuning of +21.5 kHz on physical q4 above §5's bound.
experiments/hardware/DRIVE_FRAME_HARDWARE_PREDICTION.md: the frame-turn law (§1), the arms, the forest, the flight conditions; not flown; its freezer and runner (simulations/flight/drive_frame_freeze.py, run_drive_frame.py) build both pages' arms. This page rides in its Marrakesh and Kingston jobs, and that page carries the riding arms in its §3, §4 and §6 and shares its §5 rules (the drift weighed block by block, the simulated flights drawn from the replay, the 99.9 % points for TURNS, verdicts that need no fitted letter) with this one.
experiments/mirror/Z_N_PARTNERSHIP.md lines 85 to 104: drive bleed-through and ZX or ZY crosstalk named as breakers of the Z⊗N mirror, the turning class of this page; Z⊗N carries |+−+⟩ to |−+−⟩ and YZ+ZY to −(YZ+ZY), the algebra of the sign twin of §3. experiments/hardware/MARRAKESH_THREE_LAYERS.md line 89: truly's X^⊗3 zero set on [48, 49, 50].
data/ibm_zn_mirror_april2026/README.md and fw.Confirmations marrakesh_transverse_y_field_detection: the |+−+⟩ and |−+−⟩ twin flown 2026-04-29 under Heisenberg XX+YY+ZZ on [48, 49, 50], a broken mirror (0.182 on Z,Z) that a static Y field in the logical frame does not give.
experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md and data/ibm_price_pair_july2026/README.md: block C read ⟨XXX⟩ of a GHZ state on Marrakesh in July, its coherence outliving the product of its singles (ln E_GHZ − Σ ln E_j = +1.6 to +1.9 at 65 µs), carried by coherent nearest-neighbour ZZ that XXX commutes with; a colouring reading that experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md does not cite.
fw.Confirmations: f83_pi2_class_signature_marrakesh records the window with the cause unknown; the October flight is in neither registry. The OpenArcs registry: no arc on the window, twins, echoes or colouring hardware; its line 3128 notes that a full Pauli twirl kills a flux. docs/CAUGHT_ERRORS.md: the Trotter-order entry (γ_Z_eff 0.03 and 0.10), a Y-odd sign flip from vectorisation, a channel-both-ways design never flown because its discriminating arm was untested. docs/ANALYTICAL_FORMULAS.md: nothing on the window or on hardware for F173. The glossary, the Claim graph in compute/RCPsiSquared.Core and the Diagnostics witnesses: nothing on these readings.
Adjacency checked: the price-pair ⟨XXX⟩ and the colouring page are one object and do not cite each other (left for their own change); Z_N_PARTNERSHIP's mirror and the sign twin are one map (recorded here); the drive-frame page and the X^⊗3 window ask one question of two Hamiltonians (joined here).
For the in-situ reading of the colouring in §5, 2026-11-13, asked as what of our own lets a flight calibrate itself: docs/ANALYTICAL_FORMULAS.md F158 (a lit string that commutes with H decays at the price whatever H is; never read as Σγ on hardware; PRICE_PAIR block C read its ⟨XXX⟩ as a ZZ signature), the absorption theorem (2γ per X or Y letter; its additivity masked by ZZ in PRICE_PAIR, STAIRCASE_NULLTEST B-BLOCK-INVALID twice, ABSORPTION_RUNG_LADDER not flown), F1 and F89's fold (Σγ from a mode and its partner, which needs a time series), F120 and F84 (T1 and the bath from delay circuits, which this flight does not carry; Kingston's T1 moved 1.2 to 1.4 times within a day in June), F24 and F12 (T2* from a CΨ = ¼ crossing, Torino), fw.gamma_probe and the F113 inversion (time series); among our in-situ runs the T2* to T2echo gaps of Torino, Kingston and the price pair, and the open γ_Z_eff of 0.03 against 0.10. Adjacency: the colouring of §1 is F158's far element and this page read it only beside its replay; it now reads the day's coherence along the circuit. For T1, readout and detuning this job holds nothing of ours beyond the RO matrix and arm Q.
-->

## What this is about

Three qubits on an IBM chip run a circuit that steps through the Hamiltonian YZ + ZY on two bonds, one bond per Trotter step, from the start state |+−+⟩, and are then read in Pauli bases. The string X^⊗3, an X on each of the three qubits, commutes with every term of YZ + ZY and so with every step of the logical circuit; it leaves the start unchanged, and conjugating by it leaves dephasing along Z unchanged. So every reading whose Pauli string anticommutes with X^⊗3, a string with an odd total number of Y and Z factors, is zero, but for what decay toward |0⟩, which conjugation by X^⊗3 turns into excitation, opens a little. Every term also holds one Y, so the Hamiltonian is imaginary and each step a real matrix, and from the real start every reading with an odd number of Y is zero as well, as in [the reality window](REALITY_WINDOW_HARDWARE_PREDICTION.md). Together these forbidden readings are the **window**. More is true of this start: YZ + ZY annihilates it, so the logical circuit leaves it where it is at every step, and whatever a circuit shows beyond its preparation and readout is the hardware's. The compiled circuit carries the state away from the start between its two-qubit gates, and that is where errors act. A simulation of the compiled circuit, the **replay**, with the T₁ and T₂ of the chip's calibration snapshot, the day's readout matrix and no other error, gives each forbidden reading a **baseline**, which the readout and the decay can put away from zero; the readings are read against it. Window readings stood off zero on ibm_marrakesh in April and on ibm_kingston in May, each on its own path; April's stood far off their replay too, and the fits of error terms tried since have not said what opens the window (§2).

This page asks the window the question of [the driver's frame](DRIVE_FRAME_HARDWARE_PREDICTION.md). On these chips a rotation about Z costs no pulse: it shifts the phase reference of every later pulse on that qubit, its drive frame. A rotation at the start and back at the end changes nothing in the logical circuit (the first acts on |0⟩, the last stands just before the measurement) and turns the axis of every pulse on that qubit, so that errors along Z and transverse errors fixed in the turned qubit's own frame do not see the turn, while a transverse error fixed in another frame, such as a neighbour's pulse reaching it or its pulse reaching a neighbour, moves with it; so do an image term of the turned qubit's own drive, at 2φ, and leakage or a residual swap at a two-qubit gate (§3). Arm B ran April's flown YZ + ZY circuits, compiled for Marrakesh, gate for gate on both chips: unturned, with the middle qubit's frame turned by π/2, π and 3π/2, and with each end qubit's turned by π. Arm Q measured each qubit's idle detuning, its precession against its own frame over idles of up to 4 µs with the other two in |0⟩. Both rode in the drive-frame page's jobs, beside that page's own arms on XY + YX, on ibm_marrakesh [45, 46, 47] on 13 November 2026 and on ibm_kingston [13, 14, 15] on 16 November, paths on which the window had not been read; April's and May's paths failed the drive-frame page's qubit-quality guards at the freeze. Sections 1 to 6 were committed before the flight.

On Kingston the window stood open: W, a χ² of the unturned circuit's 14 forbidden readings that carry no X against their baselines, read 379.7 on 14 degrees of freedom against its 99.9 % point of 36.1, mainly through ⟨Z₂⟩ on q15, +0.102 against a baseline of −0.022 (σ 0.007), and less through ⟨Y₀⟩ on q13. W says the readings depart from the baseline; it does not say why. The day's readout circuits put q14 and q15 past the drive-frame page's readout guards, q15 reading 5.9 % of the shots prepared in |0⟩ as 1 where the snapshot had 0.2 %; §7 reads that a population left in |1⟩ at the start cannot carry ⟨Z₂⟩'s departure. ⟨X₀X₁X₂⟩, whose decay in the logical evolution is the path's coherence, decayed about seven times as far as the replay's on both chips; the replay leaves out gate errors, and on Kingston, with T₁ and T₂ divided by seven, W still reads 360.7. No turn was seen: the frame test read FRAME-BLIND for all three qubits, within limits §7 states (on the middle qubit a sensitivity for one yardstick, its pulses reaching both ends at 0.302 % of its own rotation, a 50 % point and not a bound; on the ends the cosine part alone; the middle qubit's four turns blind to a part that goes as sin 2φ of the turn angle φ; no positive control, no circuit in which a turn must show). Arm Q found q13 and q14 detuned by 8.6 and 11.0 kHz and q15 not detuned, at z 1.995, the edge of that verdict; a replay with those detunings moves away from the measurement.

On Marrakesh the window read shut at a low sensitivity: a detuning of 0.149 rad/µs (23.8 kHz) on the last qubit, 4.5 times the reach of 0.0334 rad/µs planned, would have lifted W out of shut in half of the flights simulated under it, on a day whose readout read the outer qubits, prepared in |1⟩, as 0 in a quarter to a third of the shots. It read frame-blind (its reach on the middle qubit 1.16 %), and q46 read detuned by 29.9 kHz, a lone firing among the chip's verdicts, which the page's rule does not count as a finding.

Read after the flight and not pre-registered: in B's X-basis circuits the readout-corrected share of outcomes in which all three qubits read the opposite of |+−+⟩ exceeds both references §7 sets up, a replay of local decay with T₁ and T₂ divided by seven and one with arm Q's coherence and the vendor's gate errors (0.0050 on Marrakesh against 0.0006 under local decay, 0.0014 on Kingston against 0.0001). YZ + ZY annihilates that outcome as it annihilates the start, and no one-site error within the qubits' two levels, nor a two-site error confined to the bond a step acts on, reaches it alone; §7 names what can, leakage among it. Five kinds of event were tried there, in a reading and not a test, and none fits. What opens the window on Kingston, and what makes the joint failures, the record does not say.

## The question

The chip that breaks the reality window on XY+YX also breaks a second
selection rule on YZ+ZY. Fits of error letters have not said what opens
either: the October library failed letter after letter, and every carrier
number since has been a guess. This page asks a question that needs no
letter. The April YZ+ZY circuits, gate for gate, are read with one qubit's
drive frame turned, which is the identity on the logical circuit
([the driver's frame](DRIVE_FRAME_HARDWARE_PREDICTION.md) §1), in the same
jobs as that page's XY+YX arms, beside a direct measurement of each
qubit's idle detuning. Sections 1 to 6 were written and committed
before the flight; §7 holds the flight.

## 1. The zero

YZ+ZY on the open chain of three commutes with X^⊗3 term by term (YZ and
ZY each carry two letters that anticommute with X), and so does every
Trotter factor. Conjugation by X^⊗3 commutes with Z dephasing, which flips
X^⊗3 itself (it is lit) but carries the generator into itself, and
|+, −, +⟩ is invariant under it. So every reading whose Pauli string
anticommutes with X^⊗3 vanishes, in the continuous evolution and in the
Trotter circuit
([the palindrome as a colouring](../mirror/THE_PALINDROME_AS_A_COLOURING.md),
"Against each term"): on the letter cube X^⊗3 is a colouring of YZ+ZY. Each
term of YZ+ZY carries one Y, so H is imaginary, the start is real, and the
reality window of [the October flight](REALITY_WINDOW_HARDWARE_PREDICTION.md)
§1 closes the odd-Y readings as well. With q0 and q2 read in any of nine
bases and q1 read in X, the forbidden readings are the parities whose
string carries an odd number of Y and Z letters on q0 and q2, or an odd
number of Y: 36 of the 63 parities over the nine bases. They fall into
three kinds, read on the letters of q0 and q2 (q1's X keeps both rules):
one Z and no Y (⟨Z₀⟩, ⟨Z₂⟩, ⟨Z₀X₂⟩, ⟨X₀Z₂⟩, with or without X₁) breaks
X^⊗3 alone; one Y and no Z (⟨Y₀⟩, ⟨Y₂⟩, ⟨Y₀X₂⟩, ⟨X₀Y₂⟩) breaks both; one Y
and one Z (⟨Y₀Z₂⟩, ⟨Z₀Y₂⟩) breaks reality alone.

More is true of this start: YZ+ZY annihilates it. On one bond
(Y⊗Z + Z⊗Y)|+, −⟩ = −i|−, +⟩ + i|−, +⟩ = 0, and so on the other; the
April circuits take the bonds one after the other, and on one bond YZ and
ZY commute, so every Trotter factor leaves |+, −, +⟩ where it is: in the logical circuit the
state is the start again at every boundary between factors. The compiled
circuit merges the factors and carries the state through frames the
single-qubit gates turn, away from the start between its cz gates, and
that is where errors act. Everything a B circuit shows beyond its
preparation and readout is the hardware's. It also means that ⟨X₀⟩,
⟨X₂⟩ and ⟨X₁⟩ stay near ±1, so a forbidden reading with an X partner nearly repeats the one
without it (⟨Z₀X₂⟩ ≈ ⟨Z₀⟩), and the difference of the two lives on rare
outcomes, a direction of the covariance whose true size any incoherent
error the replay leaves out would move. The statistics of §5 therefore
read the 14 forbidden readings that carry no X letter: ⟨Z₀⟩, ⟨Z₂⟩, ⟨Y₀⟩,
⟨Y₂⟩ in each basis that reads them alone, and ⟨Y₀Z₂⟩, ⟨Z₀Y₂⟩; all three
kinds stand among them.

What can open it, in the words of the driver's frame. On the logical
circuit: a coherent Z rotation on any of the three qubits, a turn about Y,
damping (no Pauli channel); not a Pauli channel between the Trotter
factors, nor a preparation error that leaves a real, incoherent mixture
of eigenstates of X^⊗3. Inside the
compiled circuit more: a Pauli error between native gates passes the
non-Clifford rz of a factor and leaves as something else (the replay puts
the October snapshot's T₂ dephasing there at 3.4 × 10⁻⁴), a Z letter of the gates (a
phase after a cz, the replay's detuning acting through every gate) opens
it, and so does an own-frame amplitude error, by an amount that depends on
the qubit (§4). A tilt common to every sx and x pulse on one qubit does
not: it is a turn of that qubit's drive frame and replays to machine zero.
A tilt of the sx pulses against the x pulses does open it, and is
own-frame too (§4).

## 2. What is already measured

Pooled over the three bases that read each letter (the README's estimator,
binomial σ about 0.009 at 4096 shots per basis):

| run | path | ⟨Y₀⟩ | ⟨Z₀⟩ | ⟨Y₂⟩ | ⟨Z₂⟩ |
|---|---|---|---|---|---|
| Marrakesh 2026-04-30, job d7pol1e7g7gs73cf7j90 | [4, 5, 6] | +0.039 | +0.023 | +0.042 | +0.057 |
| Kingston 2026-05-05, job d7sqjpiudops73976960 | [43, 56, 63] | +0.022 | +0.061 | +0.048 | +0.009 |

truly (XX+YY), flown beside it, reads nothing beyond 2σ on Kingston and
⟨Z₀⟩ at 3.8σ, ⟨Z₂⟩ at 3.1σ on Marrakesh (binomial σ; the README's
scatter between bases takes ⟨Z₀⟩ to near 3σ and ⟨Z₂⟩ below it)
([`f83_xn_window.py`](../../simulations/f83_xn_window.py) →
[`f83_xn_window.txt`](../../simulations/results/f83_xn_window.txt)). The
large ⟨Z⟩ sits on q2 on one chip and on q0 on the other.

The April and the May job each flew XY+YX and YZ+ZY together. The October page's §2
fitted its nineteen letters to the forbidden readings of all four April
classes at once (30 readings) and reached a small sum only with a
middle-qubit detuning twenty times its bound; fitted to YZ+ZY and truly
alone, the same letters reach 3.6 with seven of them at their bounds and
more letters than readings. The letter sets fitted on
the October XY+YX flight do not carry April's YZ+ZY window either:
replayed on April's flown YZ+ZY circuits with April's T₁, T₂ and readout,
over the ten readings the class forbids on (q0, q2) at April's binomial σ,
the sum of squared residuals reads 70 with no letter, 736 under October's
five Z letters, 87 under its crosstalk alone and 406 under all three
families (as late as possible; 71, 885, 99, 479 as soon as possible;
[`x3_window_power.py`](../../simulations/x3_window_power.py) part 0). A
further fit would be a further guess. The frame turn sorts the carriers
into two classes without naming one, which no fit has done.

## 3. The arms

| arm | circuit |
|---|---|
| B5(φ), φ ∈ {0, π/2, π, 3π/2} | the 2026-04-30 flown YZ+ZY circuits (class pi2_even_nontruly), nine bases on (q0, q2), gate for gate, then q1 read in X; rz(φ) as the first and rz(−φ) as the last operation on the middle qubit b (logical q1), the last after b's basis change |
| B4(π), B6(π) | the same turn by π on a (logical q0) and on c (logical q2) |
| Q | one path qubit at a time, the other two left in \|0⟩: sx, an idle of τ ∈ {0, 1, 2, 4} µs, read in X or in Y: 24 circuits, built at the gate level (sx, the delay, then the basis change in rz and sx gates), not transpiled, so that the τ = 0 circuits carry the same pulses as the others |

B is built as the October freezer builds arm A
([`reality_window_freeze.py`](../../simulations/flight/reality_window_freeze.py),
`from_april`), with the X basis change on q1 in place of the Y one, and
scheduled as late as possible with explicit delays. The turn is the law of
the driver's frame §1, which holds here unchanged: the leading rz acts on
|0⟩, the trailing one stands after b's basis change and before its
measurement. A Z letter and an own-frame letter are blind to it; a foreign
transverse letter coupling to the turned qubit, a neighbour's pulse
reaching it or its pulse reaching a neighbour, moves with it, to first
order as a·cos φ + b·sin φ. Two more carriers turn: an image term of the
turned qubit's own drive, at 2φ, and leakage or a residual swap at a cz.
The turn by π on an end qubit reads only the cosine part, so a foreign
letter in quadrature there reads as blind. Q measures each qubit's idle
precession against its own frame with its neighbours in |0⟩, where the
device calibrates each frequency; an always-on coupling ζ|11⟩⟨11| does not
shift it there, while with a neighbour on the equator it would, by ζ/2.

A sign twin from |−, +, −⟩ (the Z⊗N mirror of
[Z_N_PARTNERSHIP](../mirror/Z_N_PARTNERSHIP.md), which carries YZ+ZY to its
negative) and a twirl of the cz gates are not flown. Replayed through the
letter library on a fresh compile (level 3, seed 11, against
FakeMarrakesh) under April's T₁ and T₂, the twin changes the sign of some
single-site readings and keeps others: under a phase of 0.05 after every
cz ⟨Z₂⟩
goes from −0.341 to +0.109 while ⟨Z₀⟩ goes from −0.155 to −0.136, so a
sign
comparison does not sort coherent letters from damping and readout. A
twirl suppresses single-qubit letters as well as cz letters
([`x3_window_arms_scout.py`](../../simulations/x3_window_arms_scout.py) →
[`x3_window_arms_scout.txt`](../../simulations/results/x3_window/x3_window_arms_scout.txt)).
An idle before the last pulse is asked directly by Q.

The B arms and Q ride in the drive-frame jobs on ibm_marrakesh and
ibm_kingston, each circuit twice at 4096 shots, shuffled with the
drive-frame circuits as one permutation by seed 20261113, the RO arm
shared and the forest read in every circuit with the drive-frame page's
count-key layout. On Kingston the path is [43, 56, 63] whenever it passes
the guards (the drive-frame page's rule), May's path; if it fails,
that page's rule picks the path, B and Q fly there, and the record says
the May path was not repeated. On both chips the circuits are April's
Marrakesh gates, not May's Kingston compile, as the drive-frame arms are.
Per chip 6 × 9 + 24 = 78 circuits and 156 PUBs; with the drive-frame's 124
that is 280 PUBs in one job, about 308 s at the 1.1 s per PUB both earlier
jobs billed. Fez flies the drive-frame job alone. The flight is about
750 s, under the 15 minutes Tom set for it, of the 4739 s the allocation
reported on 2026-11-13 (usage_remaining_seconds; the remainder after the
October flight, no job having run since).

## 4. Predictions from below

[`x3_window_power.py`](../../simulations/x3_window_power.py)
(output [`x3_window_power.txt`](../../simulations/results/x3_window/x3_window_power.txt))
replays B and Q on Marrakesh [4, 5, 6] under the October snapshot and RO
matrix, through the patched replay of
[`reality_window_crosstalk_fit.py`](../../simulations/reality_window_crosstalk_fit.py),
with multinomial covariance at 8192 shots per circuit. The letters used
below are yardsticks for sensitivity; none is a prediction of what the
chip carries.

- The baseline (no letter). B5(0)'s XX basis reads ⟨X₀⟩ +0.918, ⟨X₂⟩
  +0.974, ⟨X₁⟩ −0.980, ⟨X₀X₁X₂⟩ −0.881. In the Z bases ⟨Z₀⟩ reads +0.0715,
  mostly from the readout (the October RO matrix's asymmetry on q4,
  marginal over the other bits, is 0.066, as the October page's §7 gives)
  and the rest damping. A single-site reading is read against the day's RO matrix,
  never against zero.
- The RO matrix's own noise. Measured from eight circuits of 8192 shots,
  it moves the baseline's 14 readings by σ 0.0027 (median; largest 0.0040)
  against a shot σ of 0.011. Left out of the covariance, W of §5 would
  exceed its 99 % point under noise alone at a rate of 0.016 and the
  turn-averaged mean against the baseline at 0.057 (on all 36 forbidden
  readings, 0.048 and 0.36); with it in, the
  rate is 1 % by construction in these Gaussian draws, and the simulated
  flights below are the check.
- A frame-blind null the replay leaves out, for the covariance alone. A
  global depolarization of 1, 2, 4 and 10 %, applied to the parities at the
  end and drawn for its fluctuation only, keeps the false-positive rate of
  W and T₅ᴮ on the 14 readings at 1 % (0.006 to 0.013). All 36 forbidden
  readings would not: at 1 % depolarization T₅ᴮ would fire in 67 % of
  draws, at 4 % in all of them, through the repeated readings of §1. What
  incoherent gate errors inside the compiled circuit do to W's mean is not
  drawn here; by §1 they can open the window a little, and they are among
  the frame-blind carriers of §5.
- Frame-blind yardsticks. Under October's five Z letters, a detuning of
  0.135 rad/µs (21.5 kHz) on q4 or on q6, 0.1 rad/µs on q5, an sx
  and x amplitude error of 1 % on q4 or on q6, a phase of 0.03 after every
  cz, and the sx pulses on q4 and q6 tilted by 0.06 rad against the x
  pulses, B's forbidden readings are invariant under every turn (largest
  change 2.5 × 10⁻¹⁵) and W's noncentrality is 654, 142, 245, 33, 130, 6,
  1119 and 184 against the 99.9 % point 36.1 on 14 degrees of freedom. A
  tilt of 0.06 rad common to every sx and x pulse on q4 and q6 moves them
  by 1.1 × 10⁻¹⁵.
- A turning yardstick. Under October's crosstalk fit alone, the turn on q5
  moves B's forbidden readings by up to 0.164. On the 14 readings T₅ᴮ's
  noncentrality is 775 against the 99.9 % point 76.1 on 42 degrees of
  freedom, power 1.000, and so it stays with a drift factor of 1.27
  (October's over all its fit arms) or 1.96 (October's over arm A's
  readings alone; both from the October halves, part 7); the turn by π on q4: 51.0 against 36.1 on 14, power
  0.98 (0.92 and 0.61 with the two drift factors); on q6: 373, power
  1.000. W's noncentrality
  is 259. ⟨Z₂⟩ pooled reads +0.096, +0.071, −0.067, −0.049 at the four
  turns against a baseline of +0.013. The turn-averaged mean is not the
  baseline: a transverse letter carries a part independent of φ at second
  order, here up to 0.0014 per reading. Under all three October families
  T₄ᴮ is 8.8, power 0.06 (0.04 and 0.02).
- The reach. A crosstalk ε on (5 → 4) and (5 → 6) at the October phases,
  the other pairs at zero, gives T₅ᴮ power at its 99.9 % point of 0.31,
  0.81 and 0.99 at ε = 0.3, 0.4 and 0.5 % with the drift factor 1.27, and
  0.10, 0.42 and 0.82 with 1.96; the 50 % point lies near 0.34 % and
  0.42 %. These use one drift factor; the reach §5 reports is computed
  with §5's κΣ, which divides even a drift-free chip's readings by more
  than one, and on the paths frozen on 2026-11-13 it lies at 0.34 %
  (below). The phases are the October fit's, a yardstick and not
  a prediction.
- The drift factor estimated from the data. When the drift is real, a χ²
  test divided by one global factor is anticonservative, most of all when
  the drift sits on a few readings, as one qubit's wandering frequency
  would put it: with three of the 14 readings drifting at ten times their
  variance T₅ᴮ fires by chance at 13 % at its 99 % point and 7 % at its
  99.9 % point (part 7). §5 therefore weighs the drift block by block, and
  the drive-frame page's §5 gives the false-positive rates of the verdicts
  under drift drawn through the analysis itself. The rules of
  §5 call TURNS and OPEN only above the 99.9 % point.
- Q. The replay of Q under detunings of up to 0.2 rad/µs, RO-corrected and
  fitted per qubit by (δ, θ₀, contrast, decay rate), returns the detuning
  set, sign included; over 200 noisy redraws at 8192 shots the fitted δ
  scatter by 0.0032 to 0.0045 rad/µs about the set values. That fit is
  unweighted with the exact RO matrix; the weighted fit of §5 is checked by
  the simulated flights.
- At each chip's freeze. The numbers above are replayed under the October
  snapshot on Marrakesh [4, 5, 6]. At each freeze they are recomputed on
  the chip's path from its freeze snapshot and RO matrix with the gate
  durations of its target, every letter carried over by role
  ([`run_drive_frame.py`](../../simulations/flight/run_drive_frame.py)
  `--freeze-numbers`, output in
  [`simulations/results/drive_frame/`](../../simulations/results/drive_frame/)).
  On 2026-11-13 the rule chose Marrakesh [45, 46, 47] and Kingston
  [13, 14, 15] (the drive-frame page's §4 says why):

  | | Marrakesh [45, 46, 47] | Kingston [13, 14, 15] |
  |---|---|---|
  | B5(0), XX basis: ⟨X₀⟩, ⟨X₂⟩, ⟨X₀X₁X₂⟩ | +0.975, +0.987, −0.933 | +0.986, +0.990, −0.932 |
  | pooled ⟨Y₀⟩, ⟨Y₂⟩, ⟨Z₀⟩, ⟨Z₂⟩ | +0.011, +0.029, +0.006, +0.025 | +0.005, +0.007, +0.003, +0.003 |
  | W's noncentrality: five Z letters; detuning 0.135 rad/µs on a, on c; 0.1 rad/µs on b | 660; 207, 249; 42 | 649; 194, 243; 41 |
  | the same: amplitude +1 % on a, on c; cz phase 0.03; sx tilted 0.06 rad against x on a and c | 146, 7.0; 1188; 258 | 158, 7.5; 1275; 270 |
  | reach of T₅ᴮ at its 99.9 % point | ε = 0.343 % | ε = 0.334 % |
  | reach of a SHUT, detuning on c | 0.0334 rad/µs (5.3 kHz) | 0.0341 rad/µs (5.4 kHz) |

  The reaches are drawn with each simulated flight's own Σ and drift
  matrix, as a drift-free chip would give them, from 2000 flights per size.
- The simulated flights of the drive-frame page's §4, 10 000 per chip,
  drawn from the baseline replay's own distributions so that their mean is
  y₀ by construction, the RO matrix re-estimated in each draw, every draw
  through the analysis unchanged. On the paths of 2026-11-13, 95 / 99 /
  99.9 %:

  | statistic (degrees of freedom) | Marrakesh | Kingston | χ² |
  |---|---|---|---|
  | W (14) | 20.1 / 25.2 / 30.8 | 20.5 / 25.4 / 31.0 | 23.7 / 29.1 / 36.1 |
  | T₅ᴮ (42) | 49.8 / 57.6 / 65.5 | 50.4 / 57.5 / 66.9 | 58.1 / 66.2 / 76.1 |
  | T₄ᴮ (14) | 20.1 / 25.3 / 32.8 | 20.3 / 25.5 / 31.6 | 23.7 / 29.1 / 36.1 |
  | T₆ᴮ (14) | 20.2 / 24.7 / 31.4 | 20.1 / 24.9 / 32.1 | 23.7 / 29.1 / 36.1 |
  | Eᴮ (14) | 20.2 / 25.7 / 31.4 | 20.3 / 25.1 / 31.0 | 23.7 / 29.1 / 36.1 |

  Every simulated point lies below its χ² point, so the χ² points rule.
  The fitted δ scatter by 0.0039 to 0.0040 rad/µs on the path qubits
  against a median σ_δ of 0.0044 to 0.0046, a ratio of 0.86 to 0.87: σ_δ
  is not scaled.

## 5. Verdict rules

Every reading and RO matrix is formed as the drive-frame page's §5 forms
them, per chip. The baseline y₀ is the replay of a circuit on the chip's
path under its freeze snapshot with the day's RO matrix and no letter. Σ
is the multinomial covariance at the circuit's shots over the 14 readings
of §1, from the measured parities pooled over B's standing variants; Σ_RO
is the covariance
that the RO arm's counts give y₀ through the RO matrix (column by column,
multinomial, J·C·Jᵀ, times the RO arm's own drift factor κ_RO of the
drive-frame page's §5), one matrix for all the B variants, which are
logically one circuit. κΣ is the drive-frame page's, the drift weighed
block by block from the half differences of B's standing variants.
Every comparison against y₀ uses κΣ + Σ_RO; a difference between variants
of B uses κΣ alone, Σ_RO cancelling there. Pseudo-inverses keep
eigenvalues above 10⁻⁹ of the largest. The χ² points rule; where a 95 %,
99 % or 99.9 % point of the 10 000 simulated flights of §4 (numpy's
default quantile) exceeds its χ² point by more than 5 %, the simulated
point rules for that statistic and the record says so. Where the spread
of the simulated δ exceeds the median of the simulated σ_δ by more than
5 %, the day's σ_δ is multiplied by their ratio.

- **PB, the parse gate.** In B5(0)'s XX basis: ⟨X₀⟩ > 0.7, ⟨X₂⟩ > 0.7 and
  ⟨X₀X₁X₂⟩ < −0.6 (each freeze's baseline is in §4). PB asks for more contrast than the
  drive-frame page's P: in its drift check PB fails at a contrast of 0.70
  in 94 to 98 % of flights, where P passes. A chip that fails
  it has no B verdicts. A variant whose turn is missing from the circuits
  retrieved after the flight is VOID.
- **WB, the window.** W = rᵀ(κΣ + Σ_RO)⁺r over B5(0)'s 14 readings of §1,
  r = measured minus y₀, on the rank: OPEN above its 99.9 % point, SHUT
  below its 95 % point, INCONCLUSIVE between. SHUT is reported with its
  reach: the detuning on c (logical q2) at which W, with the day's weights,
  passes its 95 % point in half of 2000 simulated flights drawn under it
  from the baseline replay. W restricted to each of the three
  kinds of §1, the other 22 forbidden readings and the four pooled
  single-site readings are reported with their σ and no verdict.
- **VFB, the frame.** T₅ᴮ, T₄ᴮ, T₆ᴮ exactly as the drive-frame page's T₅,
  T₄, T₆, on B's 14 readings: for each turned qubit, TURNS above the
  99.9 % point, FRAME-BLIND at or below the 99 % point (on a and c, for
  the cosine part alone), INCONCLUSIVE between, VOID with fewer than two
  standing variants. These verdicts stand whatever WB reads: a turning
  letter in quadrature at φ = 0 leaves B5(0) at its baseline and still
  turns. FRAME-BLIND also covers a turn the control stack dropped below the
  submitted circuit, which no logical reading can show. The reach of a
  FRAME-BLIND on b is reported as the ε of §4's yardstick at which T₅ᴮ,
  formed with the day's κΣ, passes its 99.9 % point
  in half of 2000 simulated flights drawn under that letter from the
  baseline replay (with the October phases carried over by role), a 50 %
  point and not a bound; it concerns that letter form alone, not a → b, c → b, an exchange or a leak, and its
  phases are a fitted letter's, a yardstick. On a and c no reach is
  reported: one turn by π reads the cosine part alone. The even harmonic
  Eᴮ, formed as the drive-frame page's E on the 14 readings, is reported
  as 2φ PRESENT above its 99.9 % point, beside TURNS
  and not as its cause.
- **VQ, the idle detuning.** Read whether or not PB passes. Every Q circuit
  measures all three path qubits and the forest, with the drive-frame
  page's count-key layout. Q's τ delays must stand in the frozen circuits
  and in the circuits retrieved after the flight; a Q circuit without them
  is VOID. Each Q circuit's outcome distribution, from its measured counts,
  is corrected by the inverse of the day's RO matrix. For each
  path qubit its eight readings, from its own eight circuits, are fitted by
  ⟨X⟩ = C·e^(−gτ)·cos(θ₀ + δτ), ⟨Y⟩ = C·e^(−gτ)·sin(θ₀ + δτ), starting at
  δ = 0, θ₀ from τ = 0, C = 1, g = 0, bounded to |δ| ≤ 1.5 rad/µs (the 1 µs
  steps alias at 2π rad/µs), 0 ≤ C ≤ 1.2, 0 ≤ g ≤ 1 per µs, |θ₀| ≤ 10,
  scipy's least_squares at its default tolerances, weighted by the
  covariance of the corrected readings: the multinomial covariance of the
  measured counts carried through the inverse RO matrix A⁻¹ (as A⁻¹ C A⁻ᵀ
  on the outcome probabilities, then onto the parity), scaled by κ_Q
  (max(1, the mean over all 24 readings of (half₁ − half₂)²/(var₁ +
  var₂))); plus a phase that wanders from PUB to PUB, which moves a reading
  by its angle times τ perpendicular to the Bloch vector (d⟨X⟩ = −⟨Y⟩ dθ,
  d⟨Y⟩ = ⟨X⟩ dθ): per qubit one variance s² per unit τ², the excess of
  its six readings' (half₁ − half₂)² with τ > 0 over var₁ + var₂, summed,
  over the sum of 2τ²g² (g the perpendicular reading, ⟨Y⟩ for an X reading
  and ⟨X⟩ for a Y reading; s² at least zero), entering each reading as
  s²τ²g²/2; plus the RO arm's own noise, times κ_RO, carried through A⁻¹
  by the derivative of A⁻¹p in each column of A. δ is reported
  with σ_δ from the weighted Jacobian, inflated by √(χ²_fit/4) where that
  exceeds one, and with the fit's χ². A qubit whose fit ends on a bound of
  δ, does not converge, or has a VOID circuit is VOID. The verdict, per
  qubit: DETUNED when |δ| ≥ 4σ_δ, NOT DETUNED when |δ| < 2σ_δ,
  INCONCLUSIVE between. The wander rests on six half differences, which
  gives z a tail beyond the normal's; the rates at which DETUNED is called
  by chance are in the drive-frame page's §5. The
  replay of B5(0) with the three δ as its only letters is reported beside
  W, as a reading: the replay's detuning acts through every gate as well as
  every idle, and Q sees only the idle.

| WB | VFB on a qubit | reading for that qubit |
|---|---|---|
| OPEN | TURNS | something that turns with its frame stands in the window: a foreign transverse letter coupling to it, an image term of its own drive, or leakage or a residual swap at a cz (2φ PRESENT is read beside it, not as its cause); whether it opens the window whole is not decided |
| OPEN | FRAME-BLIND | nothing that turns with its frame is seen (on b at the reported reach for b's pulses reaching a and c; on a and c for the cosine part alone); Z letters, a static ZZ, own-frame letters, incoherent gate errors, damping and the readout are not separated from one another |
| OPEN | INCONCLUSIVE or VOID | nothing for that qubit |
| SHUT or INCONCLUSIVE | TURNS | something turns with its frame without an excess over the baseline in B5(0), as a letter in quadrature at φ = 0 would |
| SHUT or INCONCLUSIVE | FRAME-BLIND, INCONCLUSIVE or VOID | no reading beyond the classes themselves |

The mean of the 14 readings over the four B5 turns is reported
against y₀ with its χ² under κΣ/4 + Σ_RO and no verdict: a transverse letter puts part of itself there
at second order (§4), so that mean is not a frame-blind share. The two
chips' classes are tabled side by side with no verdict: a device-anchored
carrier can read TURNS on both chips with different sizes and signs, and
two different Z letters can read FRAME-BLIND on both. Over both pages a
Marrakesh or Kingston chip carries thirteen verdicts and one more per
forest qubit (V1, T₅, T₄, T₆, E and VS on each forest qubit; WB, T₅ᴮ,
T₄ᴮ, T₆ᴮ, Eᴮ and VQ on each path qubit), seventeen on Marrakesh
[45, 46, 47] and fifteen on Kingston [13, 14, 15], the paths of
2026-11-13, each firing by chance at about 1 % or less under the rules
above (under drift the drive-frame page's §5 gives up to 0.9 % for B's
frame statistics, 0.7 % for W, 1.3 % for VQ and 2.9 % for V1 when a drift
falls on S), so one of them fires on a
chip by chance at up to about 15 %, and a lone firing is read that way.
The forest bits of B and Q are summed
out of the path's parities; the forest's P(1) in B and in Q is reported
without a verdict, VS being the drive-frame page's, on its A circuits.

The colouring of §1 is read in situ, without a verdict. In the logical
evolution X^⊗3 commutes with H and carries an X on every site, so
⟨X₀X₁X₂⟩ decays at Σ_l 1/T₂,l whatever H is: the far element of F158,
each X billed 2γ_l by the absorption theorem and 1/(2T₁,l) by the
damping. It reads the path's coherence with no Hamiltonian in it. The
compiled circuit leaves that frame between its cz gates, so it is read as
a scale against the replay and not as a model-free number: the XX-basis
circuits of B's standing variants, logically one circuit, are pooled and
corrected by the inverse RO matrix, and −ln|⟨X₀X₁X₂⟩| and the sum of
−ln|⟨X_l⟩| are each divided by the RO-free replay's under the freeze
snapshot, σ from resampling the pooled counts and the RO arm's columns.
A scale of one says that the snapshot's T₁ and T₂ describe the day along
the circuit, which the baseline assumes. On the paths of 2026-11-13 it
reads 0.97 and 1.11 on two simulated flights drawn under the snapshot and
1.98 and 2.00 under half its T₁ and T₂ on Marrakesh, ±0.12; on Kingston,
whose coherence is longer, 0.87 and 1.15 against 2.02 and 2.06, ±0.4
([`run_drive_frame.py`](../../simulations/flight/run_drive_frame.py)
`--gate`, step 8). Beside it the replay is run again with arm Q's own
coherence, T₂,l = 1/g_l held at or below 2T₁,l: a second route to the
same decay, the idle's precession against the circuit's, which on those
flights follows the truth. The third cumulant of the three singles is
reported against the replay's: the noiseless state is a product, but
errors between the entangling cz gates leave correlations the replay
carries, so it is not read against zero. Unlike block C of
[PRICE_PAIR_HARDWARE_PREDICTION](PRICE_PAIR_HARDWARE_PREDICTION.md),
whose GHZ ⟨XXX⟩ outlived the product of its singles, this state is a
product. Everything else is read without a verdict; a single
reading beyond 3σ is not a finding, and beyond 4σ it is reported as a
sighting.

## 6. Flight conditions

The drive-frame page's §6 holds for every job that carries B and Q. Its
freezer builds them from the April QPY on Marrakesh and Kingston into the
same frozen file, asserts their turns as for its own arms and asserts Q's
idles. The record goes with the drive-frame page's, in the same counts
files. The pre-registration (this page through §6, with §4's
numbers those of the freezes that fly, and the drive-frame page with its hashes) is
committed together with the freezer, the runner and the frozen files
before the first submission, and its commit hash is written into §7.

## 7. The flight

<!-- POST-FLIGHT SWEEP RECORD, 2026-11-16, for the readings of this section beside the verdicts.
Adjacency checked: experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md and experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md hold the same kind of object, a three-qubit product's X outcomes departing from local noise (on |+++> there), a W-state control ruling out every pairwise Gaussian covariance model, coherent ZZ crosstalk carrying the bulk; cited in the colouring paragraph. experiments/hardware/REALITY_WINDOW_HARDWARE_PREDICTION.md section 7, "A residual excitation at the start": the readout-asymmetry half of the q15 argument; cited. docs/ANALYTICAL_FORMULAS.md, the OpenArcs registry and experiments/ searched for correlated or joint qubit failures, leakage and crosstalk on hardware: the reality window's RO arm (the full 8 x 8 matrix) and nothing on joint failures. For the paragraph on where the joint failures can come from: sections 1 and 3 of this page hold the two halves of the outcome no single error reaches (YZ+ZY annihilates the start; the Z⊗N mirror of experiments/mirror/Z_N_PARTNERSHIP.md carries it to the all-fail configuration), joined there. data/ibm_zn_mirror_april2026/README.md flew both configurations as rho_a and rho_b under Heisenberg; adjacent, not cited. experiments/mirror/LATTICE_OPENING_LAW.md holds a sector H annihilates (the cat sector is H-dead), the same kind of object; adjacent, not cited. compute/MirrorWorld/Atmosphere.cs and experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md hold the shared field as Markovian white noise, a = γI + C, its price linear in C (K(ket) + K(bra)), its jumps sums of one-site Z, so it reaches the all-fail outcome only at second order; that page keeps quasi-static noise outside its model, which the paragraph reads through the replay as a quasi-static Gaussian field and as fields fixed within a shot. The typed layer: CorrelatedZDephasingPriceClaim, the Atmosphere's claim, in compute/RCPsiSquared.Core; no Claim or Diagnostics witness on joint failures or switching noise; ConfirmationsRegistry.cs names leakage among the error models its hardware entries leave out. docs/GLOSSARY.md: nothing on correlated or joint failures; its Spectator map W (F125) is why the paragraph says the third qubit. experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md run 3 named a non-Gaussian single source (one strong TLS) as the alternative to pairwise Gaussian covariance and found ZZ crosstalk instead; adjacent, already cited above. experiments/hardware/F120_MOMENT_TOWER_KINGSTON.md found in June the T1 of all three Kingston qubits it read moving between epochs (q13 was never special); adjacent to the kinds fixed within a shot and to drift on single shots, not read here. docs/proofs/ and the OpenArcs registry: nothing on correlated or joint failures. fw.Confirmations: no entry for either flight, none needed (no framework prediction was confirmed). docs/CAUGHT_ERRORS.md: the entry of 2026-11-16 for this section.
-->

In short: on Kingston [13, 14, 15] the window stood open, mainly through
⟨Z₂⟩ on q15 (q14 and q15 past the drive-frame page's readout guards on
the day), and no turn with the frame of any of the three path qubits
was seen, at this
flight's sensitivity and within the limits stated after the verdicts'
table; on
Marrakesh [45, 46, 47] it read shut, with a reach of 0.149 rad/µs, 4.5
times §4's, on a day whose readout read far off and wandered. The
colouring decayed several times faster than the snapshot's T₁ and T₂
allow; by a rough plausibility check the vendor's own gate errors, which
the replay leaves out, carry much of that on Kingston and arm Q's short
idle coherence much of it on Marrakesh. Read after the flight and not
pre-registered: on both chips the outcomes in which all three qubits
fail together exceed both references. No single one-site error within
the qubits reaches that outcome in B's circuits. On Marrakesh, read on
arms B and A together, the kinds that randomise the three outcomes
together in a few per cent of the shots come closest, and none fits; the
cause is not read.

B and Q flew in the drive-frame page's jobs from commit `39defc7c` (that
page's §7: jobs, times, billed usage, the calibration and version check,
the record), on Marrakesh [45, 46, 47] on 2026-11-13 and on Kingston
[13, 14, 15] on 2026-11-16. May's Kingston path [43, 56, 63] failed the
guards at the freeze (the drive-frame page's §4) and was not repeated.
Every B turn and every Q delay stands in the record's gate-for-gate
comparison with the retrieved circuits, so no variant and no Q circuit is
VOID; every simulated point of §4 lies below its χ² point and the
simulated δ scatter below the median σ_δ, so the χ² points rule and σ_δ
is not scaled.

**The verdicts**, by the rules of §5 (the runner's printout agrees):

- **Marrakesh [45, 46, 47].** PB: PASS (⟨X₀⟩ +0.915, ⟨X₂⟩ +0.916,
  ⟨X₀X₁X₂⟩ −0.820). WB: SHUT, W 10.0 on 14, the reach a detuning on c of
  0.149 rad/µs (23.8 kHz). VFB: T₅ᴮ 15.6 on 42, T₄ᴮ 4.3 and T₆ᴮ 8.8 on
  14, all FRAME-BLIND, the reach on b ε = 1.16 %; Eᴮ 5.7, not present.
  VQ: q46 DETUNED, δ = +0.1877 ± 0.0155 rad/µs (29.9 ± 2.5 kHz, z 12.1,
  fit χ² 1.0); q45 −0.040 ± 0.025 (χ² 0.5) and q47 +0.050 ± 0.063 rad/µs
  (χ² 5.9), NOT DETUNED. The day wandered within the job (κ_B 3.6, κ_RO
  6.27, κ_Q 16.7) and the outer qubits' readout read far off (the
  drive-frame page's §7), so both reaches are three to five times §4's
  (1.16 % against 0.343 %, 0.149 against 0.0334 rad/µs).
- **Kingston [13, 14, 15].** PB: PASS (⟨X₀⟩ +0.934, ⟨X₂⟩ +0.894,
  ⟨X₀X₁X₂⟩ −0.783). **WB: OPEN**, W 379.7 on 14 against the 99.9 %
  point 36.1. VFB: T₅ᴮ 43.1 on 42, T₄ᴮ 9.0 and T₆ᴮ 10.0 on 14, all
  **FRAME-BLIND**, the reach on b ε = 0.302 %; Eᴮ 15.7, not present. VQ:
  q13 DETUNED, δ = +0.0538 ± 0.0052 rad/µs (8.6 kHz, z 10.4, fit χ²
  7.3); q14 DETUNED, +0.0693 ± 0.0061 (11.0 kHz, z 11.3, χ² 8.8); q15
  NOT DETUNED, +0.01205 ± 0.00604 (z 1.995, at the line; χ² 8.3). The drift factors
  read κ_B 1.000, κ_RO 1.00 and κ_Q 1.00. The RO arm put q14's P(1|0) at
  1.27 % and q15's at 5.89 % (readout error 4.66 %), past the drive-frame
  page's §6 guards on the day; the verdicts stand with that said.

| chip | WB | VFB on a, b, c | VQ on a, b, c |
|---|---|---|---|
| Marrakesh [45, 46, 47] | SHUT | FRAME-BLIND, FRAME-BLIND, FRAME-BLIND | NOT DETUNED, DETUNED, NOT DETUNED |
| Kingston [13, 14, 15] | OPEN | FRAME-BLIND, FRAME-BLIND, FRAME-BLIND | DETUNED, DETUNED, NOT DETUNED |

By the table of §5, on each of Kingston's qubits OPEN with FRAME-BLIND:
nothing that turns with its frame is seen (on b at ε = 0.302 % for b's
pulses reaching a and c, the October phases carried over; on a and c for
the cosine part alone); Z letters, a static ZZ, own-frame letters,
incoherent gate errors, damping and the readout are not separated from
one another. The four turns of b at 0, π/2, π and 3π/2 read nothing, in
T₅ᴮ or in Eᴮ, of a part that turns as sin 2φ, which vanishes at all four,
such as a resonant image term of b's own drive (§3) in that quadrature
(the drive-frame page's §1). FRAME-BLIND also covers a turn the control stack dropped
below the submitted circuit, and no arm of this flight is one in which a
turn must show. On Marrakesh, SHUT with FRAME-BLIND, no reading beyond
the classes. Of its seventeen verdicts Marrakesh lost the drive-frame
page's nine to that page's parse gate and fires one of the other eight,
VQ on q46. By §5 a lone firing on a chip is what chance gives at up to
about 15 %, so it is not a finding; its size stands in the record, under
a Q drift factor of 16.7 on a day whose readout wandered by more than the
0.02 the drift check drew, so whether §5's chance rates hold for it is not
known. Kingston fires four of its fifteen: V1 (the drive-frame page), WB,
and VQ on q13 and q14. Kingston's two idle detunings, 8.6 and 11.0 kHz,
are of the size [PRICE_PAIR](PRICE_PAIR_HARDWARE_PREDICTION.md) measured
on Marrakesh (offsets of 8 to 22 kHz).

**Read beside the verdicts** (no verdict; a reading beyond 4σ is a
sighting). The post-flight numbers below come from
[`drive_frame_gate_error_reading.py`](../../simulations/flight/drive_frame_gate_error_reading.py)
(output [`gate_error_reading.txt`](../../simulations/results/drive_frame/gate_error_reading.txt))
unless another script is named.

- Kingston's W by kind: one Z and no Y 331.5 on 6, one Y and no Z 50.7
  on 6, one Y and one Z 1.1 on 2; the other 22 forbidden readings 341.5
  on 22. The pooled single-site readings, σ 0.007: ⟨Z₂⟩ +0.1019 against
  y₀'s −0.0215, ⟨Y₀⟩ +0.0810 against +0.0356, ⟨Y₂⟩ −0.0002 against
  −0.0184, ⟨Z₀⟩ +0.0329 against +0.0336. Of the nine readings beyond 4σ,
  eight carry q2's Z: ⟨Z₂⟩ at +10.7, +11.3 and +10.7σ in the three bases
  that read it, ⟨X₀Z₂⟩ at +10.7σ, ⟨Z₂X₁⟩ at −8.9, −10.0 and −9.4σ and
  ⟨X₀Z₂X₁⟩ at −9.8σ (⟨X₁⟩ stands near −1, so these repeat ⟨Z₂⟩, §1); the
  ninth is ⟨Y₀⟩ at +4.7σ.
- Marrakesh's W by kind: 5.5, 3.4 and 0.2 on 6, 6 and 2; the other 22
  readings 27.9 on 22. Pooled, with the readout's large offsets in y₀:
  ⟨Y₀⟩ +0.269 against +0.260 (σ 0.015), ⟨Y₂⟩ +0.375 against +0.349
  (0.019), ⟨Z₀⟩ +0.286 against +0.256 (0.015), ⟨Z₂⟩ +0.357 against
  +0.346 (0.019).
- q15, where Kingston's window opens. The RO arm read q15's P(1|0) at
  5.89 % and its P(0|1) at 3.43 %, where the snapshot had 0.20 % and
  0.49 %. A population left in |1⟩ at the start, which the RO matrix
  books as readout, raises both by the same amount; P(0|1) rose by 2.9
  points and P(1|0) by 5.7, so, unless q15's own P(0|1) fell, at most
  about 2.9 points of it can be such a population and the readout itself
  moved too. With the neighbours
  prepared as the B circuits leave them, the RO arm's P(1|0) for q15 is
  5.40 %, and the raw rate of q15 reading 1 in B's XX circuits is
  5.51 %; together they leave q15 a true failure rate near 0.1 %, below
  every replay, the same anomaly as its corrected ⟨X₂⟩ below. A start
  population booked as readout leaves it, and so would a readout cleaner
  in the B circuits than in the RO arm; which, the record does not say.
  The
  corrected XX distribution is not physical in one cell (q15 failing alone
  at −0.0073), and q15's corrected ⟨X₂⟩, +0.998, stands above
  every replay. Booking a start population of 1.7 % on q15 (half of its
  P(0|1)) as readout, with the gate errors, moves the corrected ⟨X₀⟩,
  −⟨X₁⟩, ⟨X₂⟩ from 0.974, 0.973, 0.969 to 0.960, 0.954, 1.003 (measured
  0.934, 0.942, 0.998), the
  covariances by 0.001 at most and the third cumulant and the rate of all
  three failing by 10⁻⁴ at most. Such a population cannot carry ⟨Z₂⟩'s departure:
  by the reading of the October flight's §7 (*A residual excitation at
  the start*) a flip leaves each bit's readout asymmetry P(0|1) − P(1|0),
  which sets ⟨Z₂⟩'s offset in y₀, unchanged and only scales its
  contrast, and in the logical circuit a start in |1⟩ on q15 prepares a
  real mixture of eigenstates of X^⊗3, which §1 keeps out of the
  window.
- The replay of B5(0) with Q's three δ as its only letters stands at W
  75.9 from y₀ on Kingston and the measurement at 535.0 from it, against
  379.7 from y₀: the idle detunings Q measured do not carry the replay
  toward the measurement. On Marrakesh 12.9 and 31.0.
- The mean over the four B5 turns against y₀: χ² 1110.1 on 14, largest
  departure 0.124, on Kingston; 28.7, largest 0.054, on Marrakesh.
- The forest's P(1) in B and in Q: on Kingston q12 0.0242 and 0.0236, q19
  0.0092 and 0.0091; on Marrakesh q37 0.0725 and 0.0704, q44 0.0001 and
  0.0001, q48 0.0323 and 0.0318, q57 0.0034 and 0.0035.
- The baseline at another coherence: rerun with Kingston's T₂ from arm
  Q, W reads 379.2; with T₁ and T₂ divided by 7, 360.7. The gate errors
  as depolarizing channels after every gate leave the 14 readings below
  10⁻⁸ at the reported errors and at 3 × 10⁻⁷ at seven times them,
  growing roughly as the square of the errors; that model says nothing of
  gate errors of other forms. Damping,
  which opens the window (§1), is in the replay through T₁ and in the
  rerun at T₁ / 7.

**The colouring**, read in situ as §5 sets it (a scale against the
replay, no verdict):

| | Marrakesh | Kingston |
|---|---|---|
| ⟨X₀X₁X₂⟩, RO-corrected (replay) | −0.8114 ± 0.0043 (−0.9705) | −0.9240 ± 0.0070 (−0.9895) |
| −ln\|⟨X₀X₁X₂⟩\| against the replay, scale | 0.2090 against 0.0300, 6.98 ± 0.18 | 0.0791 against 0.0105, 7.53 ± 0.73 |
| singles' sum, scale | 0.3392 against 0.0404, 8.40 ± 0.15 | 0.1293 against 0.0152, 8.48 ± 0.49 |
| third cumulant (replay 0.0000) | +0.0241 ± 0.0030 | +0.0091 ± 0.0015 |
| arm Q's T₂ = 1/g, µs | 17, 22, 29 | 208, 121, 159 |
| replay with Q's T₂: −ln\|⟨X₀X₁X₂⟩\| | 0.1786 | 0.0248 |

The σ are the runner's, which do not carry the RO arm's drift factor; on
Marrakesh, where κ_RO read 6.27, −ln|⟨X₀X₁X₂⟩| carries 0.0090 with it
and the scale ± 0.30. Q's T₂ is a Ramsey decay without echo, a T₂*, not
the echo T₂ that the snapshot and §6's guards read; its g carries a fit
uncertainty of 0.0023 to 0.0027 per µs on Kingston and 0.010 to 0.033 on
Marrakesh. The scale is read against a replay that carries T₁, T₂ and no
gate error, so a scale of seven is not a coherence seven times shorter;
the snapshot's own gate errors alone would put it near 5.5 on Kingston
and 3.0 on Marrakesh.
The snapshot's own gate errors (sx and cz; x at the sx error, which the
snapshot does not report for it), put in as depolarizing channels after
each gate, add 0.059 on Marrakesh and 0.047 on Kingston. Added to the
replay with Q's T₂, to first order, they give 0.063 to 0.080 on Kingston
over Q's g ± σ_g against the measured 0.079 ± 0.008, and 0.16 to 0.32 on
Marrakesh against 0.209 ± 0.009. That is a plausibility check, not a
test: the vendor's errors are calibration-time numbers and Q's coherence
the day's, the first-order sum counts twice the part of a gate's error
that is decoherence during it, and depolarizing is the randomized-benchmarking summary of
a gate, not the channel an untwirled circuit sees. On Kingston the sum
holds only through a cancellation between the qubits, q13 decaying more
and q15 less than the model; the start population on q15 above moves the
pattern that way, q13's ⟨X₀⟩ by 0.014 of the 0.030 it falls short of that
sum.

**Behind the colouring** (a post-flight reading, not pre-registered;
[`drive_frame_colouring_reading.py`](../../simulations/flight/drive_frame_colouring_reading.py),
output for
[Marrakesh](../../simulations/results/drive_frame/ibm_marrakesh_colouring_reading.txt) and
[Kingston](../../simulations/results/drive_frame/ibm_kingston_colouring_reading.txt),
with the gate errors, the forward check and the per-half counts from
[`gate_error_reading.txt`](../../simulations/results/drive_frame/gate_error_reading.txt)).
It reads the joint distribution of the three X outcomes of B's pooled XX
circuits in signs normalised to the ideal |+, −, +⟩ (U₀ = X₀, U₁ = −X₁,
U₂ = X₂, so its third cumulant carries the opposite sign of the table's).
Two references: the replay with T₁ and T₂ both divided by 7, a local
decay of about the measured size (the divisor at which its
−ln|⟨X₀X₁X₂⟩| would meet the measured one is 6.98 on Marrakesh and 7.53
on Kingston), and the replay with Q's T₂ plus the depolarizing gate
errors, to first order. σ from resampling the counts and the RO arm's
columns, on Marrakesh with the RO columns at their shots over κ_RO; it
carries no uncertainty of the references.

| excess over | local decay (T₁, T₂ / 7), Marrakesh | Kingston | Q's T₂ + gate errors, Marrakesh | Kingston |
|---|---|---|---|---|
| covariance of q0 and q2 | +0.030 (9.1σ) | +0.017 (9.1σ) | +0.022 (6.7σ) | +0.011 (6.2σ) |
| covariance of q0 and q1 | +0.026 (10.5σ) | +0.011 (7.3σ) | +0.020 (8.3σ) | +0.007 (4.6σ) |
| covariance of q1 and q2 | +0.021 (7.9σ) | −0.002 (0.8σ) | +0.014 (5.3σ) | −0.006 (2.3σ) |
| third cumulant | −0.026 (7.5σ) | −0.010 (6.0σ) | −0.025 (7.5σ) | −0.010 (6.0σ) |
| all three failing together | +0.0044 (9.0σ) | +0.0013 (6.5σ) | +0.0046 (9.3σ) | +0.0014 (6.5σ) |

The last two rows are one signature, not two: events that flip a pair
of qubits add nothing to the third cumulant at first order in the
failure rates, which then reads about −8 times the excess rate of all
three failing (on Kingston −8 × 0.0013 = −0.011 against −0.010; on
Marrakesh, at larger rates, −0.035 against −0.026). Given
q1 read as failed (an RO-corrected weight of 4.4 % on Marrakesh and
2.9 % on Kingston), q0 and q2 covary by +0.082 ± 0.039 and +0.120 ±
0.027, where the local decay gives −0.051 and −0.083. The excess is not
made by the readout correction: with nothing inverted, the two
references mapped through the day's RO matrix leave in the raw counts a
covariance of q0 and q2 of +0.014 to +0.015 on Marrakesh and +0.011 to
+0.015 on Kingston (7.0 to 9.9σ of the raw counts' resampling), a third
cumulant of −0.013 to −0.015 and −0.008 to −0.009 (5.9 to 9.5σ), and all
three failing in +0.0023 to +0.0024 and +0.0014 of the shots (7.0 to
10.4σ).
Depolarizing gate errors make covariances of 0.010 to 0.016 themselves,
which is why the second reference takes some of the excess away; they
make a third cumulant of +0.0005 to +0.0007 and all three failing at
10⁻⁴. No letter the colouring script tries (static ZZ up to 0.3 rad/µs,
the same on both bonds; a cz phase of ±0.1 and 0.2 rad; Q's three
detunings; b detuned by 0.5 rad/µs; quasi-static Z noise up to
0.2 rad/µs) moves the covariance of q0 and q2 by more than 0.002, the
third cumulant by more than 0.0005 or the rate of all three failing by
more than 0.0002 on either chip; static ZZ at 0.3 rad/µs, far above what
PRICE_PAIR measured on Marrakesh, moves the covariance of q1 and q2 by
+0.011. ZZ on one bond alone and the transverse letters were not tried
there. The raw counts of all three failing spread over the
twelve circuit halves of B's XX circuits as one common rate would spread
them (χ² 18.1 on Marrakesh and 14.8 on Kingston, on 11), so no burst
gathered them in one PUB; shorter bursts are not seen at that scale.
On Kingston the excess over local decay sits on the outer pair and on
q0 with q1, and not on q1 with q2, which a failure shared alike by the
three would not leave; none of the kinds read below leaves it either. The readout correction is exact for a stationary readout channel
and an RO arm whose preparations are what they are meant to be; when
readout and state wander within the job, as on Marrakesh, it stays exact
only if their wanderings do not covary, and the RO matrix sees neither
leakage nor a measurement that changes the state. The forward check
above removes the inversion and its amplification, not these caveats on
the matrix itself. The same kind of object, the X outcomes of a
three-qubit product departing from what local noise gives them, met the
[price-pair campaign](PRICE_PAIR_HARDWARE_PREDICTION.md) on |+++⟩,
where a W-state control ruled out every pairwise Gaussian covariance
model and coherent ZZ crosstalk carried the bulk
([the mirror under a shared field](../mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md)
sets out that history). Candidates the record does not test: leakage of
the middle qubit or at the cz, incoherent X or Y faults on the middle
qubit beyond the reported rates, a gate error at the cz of a form other
than depolarizing, transverse coherent letters, drift on the scale of
single shots. A common Gaussian Z field, Z fields of three fixed
shapes, and shots in which the three are scrambled or dephased together
are read in the next paragraph; a field with other per-site couplings (a
switching two-level system seen by all three), a switch within a
circuit and shared fields other than Z are not.

**Where the joint failures can come from** (a post-flight reading, not
pre-registered;
[`drive_frame_island_reading.py`](../../simulations/flight/drive_frame_island_reading.py),
output [`island_reading.txt`](../../simulations/results/drive_frame/island_reading.txt)).

*The outcome no single error reaches.* By §1 YZ+ZY annihilates the start
|+, −, +⟩, and the Z⊗N mirror of §3 carries the start to |−, +, −⟩, the
outcome in which all three fail, and YZ+ZY to its negative, so it
annihilates that one too. In the X basis each bond term flips an aligned
pair (++ or −−) and annihilates an anti-aligned one, so H has no matrix
element into or out of either configuration (checked exactly on
Gaussian-integer matrices); each is a component of its own, and a
one-site flip of the start lands in {+++, +−−, −−+}, which H connects
among themselves and never to |−, +, −⟩. In the logical circuit each
Trotter factor acts on one bond and leaves both configurations where
they are. The two differ on all three sites, so an error confined to a
factor's bond, or to the third qubit off it, has no matrix element
between them anywhere in the circuit, and between factors neither has
an error on any two sites. That covers every one-site error within the
qubits' two levels (damping, a coherent turn, a start population) and
every two-site error confined to a factor's bond; it does not cover
leakage, which leaves the two levels.

*The compiled circuits.* With a Pauli letter inserted after any gate of
each B variant's XX circuit, on both chips, one-site letters reach the
all-fail outcome with probability at most 3.6 × 10⁻²⁸, rounding. On
B5(0)'s XX circuit two-site letters reach it nowhere between factors or
on a factor's own bond, and can reach it with certainty when they take
in the third qubit inside a factor (from its first cz to its second);
two one-site letters after two different gates can too (220 of 5000
random draws above 0.5 on Marrakesh, 252 on Kingston). A weak one-site
error inside the qubit space, or one confined to a factor's bond,
therefore reaches the all-fail outcome only together with a second one, at second order in the error rates, and so
does a Markovian shared Z field, whose jumps are sums of one-site Z (the
Atmosphere's a = γI + C). At first order it takes an error on the third
qubit and the bond together inside a factor, one on all three sites at
once, or leakage. Second order is not small by itself here: the single
failure rates of 4 to 6 % on Marrakesh square to about 3 × 10⁻³. What
measures it is the local reference above, the replay at T₁ and T₂ / 7,
with all three failing in 0.0006 of the shots on Marrakesh and 0.0001 on
Kingston against the measured 0.0050 and 0.0014.

*What reaches it.* The local replay was mixed with a fraction w of shots
of one of five kinds: every outcome uniformly scrambled; all three qubits
fully dephased, each by itself (T₂ of 0.05 µs in those shots, T₁ kept);
one common detuning drawn uniformly from ±6 rad/µs; a common static
detuning of 5 rad/µs; a static detuning of 3 rad/µs on the outer pair. w
and the divisor of T₁ and T₂ (on a grid) were fitted to B's pooled XX
distribution, every variant against the replay of B5(0) as in the
colouring reading. χ² carries the counts' shot noise through the RO
inverse and nothing else (no RO drift factor, on Marrakesh κ_RO 6.27; no
uncertainty of the replays). Five fixed shapes with two parameters make
this a reading, not a test. The five are strong events confined to a
fraction of the shots, so what they separate is whether the three
qubits fail in the same shots, not how far an error operator reaches:
the full dephasing is local in its operators and fits as well as the
scramble. None of them is a strong error on the third qubit and the
bond together (static ZZ on both bonds, weak and always on, is read in
the colouring paragraph above and does not carry it), leakage, or a
start population on all three.

- Beside the five, a common Gaussian quasi-static Z field in every
  shot, at the four strengths tried (standard deviation 0.2 to
  0.8 rad/µs), gives an excess third cumulant of the wrong sign (+0.0001
  to +0.030 against the measured excess −0.026 and −0.010 of the table
  above). It reaches the measured excess of all three failing on Kingston
  near 0.7 rad/µs, where q13 and q14 decay about five times further than
  they do, and on Marrakesh not within 0.8 rad/µs, where q45 and q47
  already decay eight to ten times further.
- On Marrakesh, about 3 % of the shots scrambled, or fully dephased, take
  χ² from 246.4 on 6 to 69.7 and 71.1 on 5; in B's XX circuits the two
  give nearly the same distribution. They give the covariances (+0.038 to
  +0.045 against +0.041 to +0.051), the third cumulant (−0.019 against
  −0.024) and the sign of the outer pair's covariance given q46 failed
  (+0.057 to +0.058 against +0.082; local decay −0.051, above). The
  outer pair's static detuning in 1.6 % of the shots fits B as well,
  65.8; the common random detuning in 2 % leaves 159.4, the common static
  one 160.3. The best of them leaves 13 to 14 per degree of freedom, so
  none fits; divided by that factor, the gap between the three best and
  the two common detunings is about 6 to 7 in χ². On Kingston every kind
  leaves χ² above 820 on 5, held by the single qubits (q15, above, where
  the corrected distribution is negative in one cell).
- Arm Q. In each of its circuits two qubits idle in |0⟩ for up to about
  4 µs, longer on average than B's circuits of about 1.5 µs. Both read 1
  in one shot of 196 608 on Marrakesh and in 58 (0.030 %) on Kingston,
  about what the product of their own rates gives. A scramble that also
  excited idle qubits in 3 % of the shots would put that near 0.75 %. Q
  runs no cz and no gate on its idle qubits, so an event the gates make
  (leakage at a cz among them), a scramble of qubits in superposition
  alone, a loss of phase and a decay toward |0⟩ do not show there; a
  readout scramble independent of the circuit would.
- Arm A, in its bases with an even number of Y (30 circuits; the odd ones
  carry the drive-frame page's odd-Y excess). Its χ² per degree of
  freedom under the local replay is 7.5 on Marrakesh and 15.0 on
  Kingston, so a difference below is worth that factor less, by a
  heuristic that treats A's misfit as noise where it is systematic.
  Reading A at B's w assumes the fraction of affected shots carries over
  to A's circuits, as it would for an event independent of the gates. At
  B's w the three kinds that turn the qubits by a detuning raise A's χ²
  by 27 to 53 on Marrakesh (3.6 to 7.1 after the scaling), and the two
  static detunings by 48 and 66 on Kingston (3.2 and 4.4); fitted to A
  alone, their w is 0, except Kingston's common random detuning (w 1.0 %,
  χ² lower by 11.8). The scramble and the full dephasing move A's χ² by
  −9 to −2, about 1 or less after the scaling: A neither supports nor
  rejects them.

On Marrakesh the routes leave the kinds that randomise the three
outcomes together in a few per cent of the shots and set aside, weakly,
those that turn the qubits by a detuning; none of them fits. Arm Q sees
no excitation of idle qubits by an event independent of the gates, so
a scramble left by both routes would spare qubits in |0⟩ or be made by
the gates. Which of the kinds left, scramble or full dephasing, and
whether a kind the reading did not try (leakage, a strong error on the
third qubit and the bond together) fits better, the record does not say.
On Kingston B does not separate the kinds, and A sets aside the two
static detunings as weakly as on Marrakesh. What makes the joint
failures, the record does not say.
