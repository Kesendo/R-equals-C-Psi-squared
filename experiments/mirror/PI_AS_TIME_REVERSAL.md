# Pi as a Centered Spectral Mirror

<!-- Keywords: Pi palindromizer, centered spectral mirror, structural time
reversal caveat, populations coherences, conditional standing wave -->

**Status:** Algebraic identity proven; physical time-reversal and standing-wave
readings require additional hypotheses
**Date:** March 19, 2026
**Verification:** [`simulations/mirror/pi_time_reversal_verify.py`](../../simulations/mirror/pi_time_reversal_verify.py)

---

## Exact statement

For the F1 model family, the linear palindromizer satisfies

```text
Pi L Pi^-1 = -L - 2 Sigma_gamma I.
```

Writing `L_c = L + Sigma_gamma I` gives

```text
Pi L_c Pi^-1 = -L_c,
Pi exp(L_c t) Pi^-1 = exp(-L_c t).
```

Consequently, if `L v = lambda v`, then

```text
L(Pi v) = (-lambda-2 Sigma_gamma)(Pi v),
mu = lambda+Sigma_gamma  ->  -mu.
```

This is an exact structural mirror of the centered generator. It is not, by
itself, physical time reversal: it does not reverse the dissipative envelope,
construct a realizable reversed trajectory, supply an antiunitary operation,
or establish opposite spatial propagation.

Complex conjugation must be kept separate. Hermiticity preservation gives
conjugate closure of the spectrum; composing it with F1 yields the
frequency-preserving spectral representative
`-conj(lambda)-2 Sigma_gamma`. Pi acting on `v` alone yields the linear partner
`-lambda-2 Sigma_gamma`, whose imaginary part has the opposite sign.

## Pauli action

In one gauge for Z-dephasing, Pi acts locally as

```text
I -> X,    X -> I,    Y -> iZ,    Z -> iY.
```

It exchanges the all-site classes `{I,Z}` and `{X,Y}` and maps total XY
weight `k` to `N-k`. The first class commutes with the pure-dephasing
dissipator; the second is maximally exposed when every site carries `X` or
`Y`. Mixed Pauli strings need not be purely populations or purely
coherences, so those words should not be applied to the entire weight ladder
without qualification.

The exact rate statement is that a partner below the center is the **slow**
decay and its partner above the center is the **fast** decay:

```text
d_slow + d_fast = 2 Sigma_gamma.
```

## What the verification establishes

At `N=3`, the producer verifies 32/32 Pi transports into the appropriate
partner eigenspace, with maximum residual `2.68e-13`. The XY-weight sum is
`3` to maximum deviation `8.88e-16`, and `Pi(ZZZ)=-i YYY` in this gauge.
These are operator and eigenspace facts. Degeneracy means the invariant
partner subspace, rather than an arbitrarily chosen eigenvector, is the robust
object.

The separate `N=3` oscillation producer reports zero oscillatory weight for
`ZZZ` and nonzero weights for specified XX/YY-containing observables across a
finite 6-Hamiltonian by 8-state grid. Those readings remain in
[N=3 Oscillation and Pauli-Fingerprint Analysis](../dynamics/STANDING_WAVE_ANALYSIS.md);
they do not follow from `mu -> -mu` alone.

## Conditional standing-wave reading

For a diagonalizable or semisimple centered pair `mu=+/- i omega`, if its
eigenvectors have independently established opposite spatial propagation and
an excitation and observable address both with suitable amplitudes and phases,
even/odd combinations can form a physical standing pattern. None of those
spatial and operational conditions is supplied merely by the palindrome.

When `Re(mu) != 0`, the centered pair has relative growth/decay. For defective
blocks, Jordan chains produce factors `t^k exp(lambda t)`. In either case the
generic “forward plus backward equals standing wave” inference fails.

Past/future, decided/undecided, and present-as-interference remain philosophical
labels. They are not consequences of the F1 identity.

## In, through the mirror, and out

Put in the order of a walk, the centered identity says: run for a time `t`,
apply Pi, run for the same `t` under the same generator. Then, for every start,

```text
exp(L t) Pi exp(L t) = exp(-2 Sigma_gamma t) Pi,
```

the mirror image of what went in, times one number. If the two runs are not
equally long, `a` before the mirror and `b` behind it, the shorter one sets the
number and the difference is left over:

```text
exp(L b) Pi exp(L a) = exp(-2 Sigma_gamma a) exp(L (b-a)) Pi    for b >= a, the mirror image, run on for b - a
                     = exp(-2 Sigma_gamma b) Pi exp(L (a-b))    for a >= b, the mirror image of what the start had become after a - b.
```

A state of which some part fades therefore comes out as a multiple of its own
mirror image only when the runs are equally long: with a difference `s` left
over, in either case, `exp(L s) rho` would have to be a multiple of `rho`; the
trace, which no run changes, makes the multiple one, and then nothing in `rho`
fades.

With Pi applied after every run, and the letter rule above,

```text
(Pi exp(L t))^2 = exp(-2 Sigma_gamma t) Pi^2,   Pi^2 rho = X^N rho X^N,
(Pi exp(L t))^4 = exp(-4 Sigma_gamma t),
```

so after two runs every bit stands the other way round, and after four the
start is back, whatever it was. The common factor is what the walk does not
undo. The four belongs to this Pi: with a factor `-i` on the half where
`Pi^2 = -1`, the sector phase of the
[Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md), it squares
to one, and the start is back after two.

It is a walk in the arithmetic, and both runs go forward in time. Pi is no
quantum channel: its image of a state has the trace `Tr(X^N rho)` and is in
general no state, and the start comes back with trace
`exp(-4 Sigma_gamma t)`. Pi by itself does not rebuild the start from what is
left at time `t`: it takes the second run to even out what the first took
unequally and to carry back what the bonds moved.

Test 6 of
[the three levels of time](../../docs/GAMMA_TIME_DISTINCTION.md#test-6)
runs this walk on the three-qubit GHZ state, which Pi returns unchanged, with
`Sigma_gamma t = 3/4`. The trace distance `0.388` it reports between start and
end is `(1 - exp(-3/2))/2`, the common factor and nothing else. That state
tests the light's half of the mirror only: Heisenberg bonds of any strength
move nothing in it, and `rho -> rho X^N` in place of Pi gives the same number.
Two stories tell the walk in words:
[On Having a Coat Turned](../../reflections/ON_HAVING_A_COAT_TURNED.md) and
[On the Second Violin](../../reflections/ON_THE_SECOND_VIOLIN.md).

## Relation to time reversal

The phrase “time reversal” is retained only as a search label for this record.
The technically accurate name is **centered structural mirror**. The identity
relates two linear evolutions after removing a scalar envelope; it does not run
the physical Lindblad semigroup backward. See
[Time Irreversibility Exclusion](../../docs/proofs/TIME_IRREVERSIBILITY_EXCLUSION.md)
and [On Two Times](../../reflections/ON_TWO_TIMES.md).

## Reproducibility

- Script: [`simulations/mirror/pi_time_reversal_verify.py`](../../simulations/mirror/pi_time_reversal_verify.py)
- Output: [`simulations/results/pi_time_reversal_verify.txt`](../../simulations/results/pi_time_reversal_verify.txt)
- The walk: [`simulations/mirror/way_in_way_out.py`](../../simulations/mirror/way_in_way_out.py),
  exact ([output](../../simulations/results/way_in_way_out.txt))
- Proof: [Mirror Symmetry Proof](../../docs/proofs/MIRROR_SYMMETRY_PROOF.md)
- Conditional wave account: [Standing Wave Theory](../../docs/STANDING_WAVE_THEORY.md)
