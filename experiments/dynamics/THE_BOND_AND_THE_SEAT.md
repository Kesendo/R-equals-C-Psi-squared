# A bond changes the wave; a seat decides what it can see

**Status:** exact `γ=0` calibration of the Hamiltonian formula, 2026-09-23.
Under fixed positive `γ₀` it is not the operating readout; the
[fixed-γ workflow](THE_BOND_AND_THE_SEAT_AT_FIXED_GAMMA.md) is.
No new F number or hardware confirmation.
**Run:** `python simulations/handshake_bond_seat_readout.py`; the retained output is
[the producer run](../../simulations/results/handshake_bond_seat_readout_run.txt).
**Controls:** `python -m pytest -q simulations/test_handshake_bond_seat_readout.py`.

## System and question

Take `N` sites with exactly one excitation: `|j⟩` means that it is at site
`j=0,…,N−1`, and `A_path` connects neighboring sites. Prepare the
highest-energy standing wave `ψ₁` of this uniform open XY chain. The hopping
Hamiltonian is `H₀ = J A_path`, with `J > 0`;
in the full spin notation this is `(J/2) Σ_b (X_b X_{b+1} + Y_b Y_{b+1})`.
Change one bond `b=0,…,N−2` by an *additive hopping* `δJ_b V_b`, where
`V_b = |b⟩⟨b+1| + |b+1⟩⟨b|`. At a chosen site `j`, read the population
`p_j(t) = |⟨j|exp(-i(H₀+δJ_b V_b)t)|ψ₁⟩|²`. Which bond changes can that
local time trace distinguish at first order in `δJ_b`?

This is an ideal unitary (`γ=0`) population calculation, a mathematical
limit if `γ₀` is held positive. The word *seat* here
means the site whose population is read. In [F157](../../docs/ANALYTICAL_FORMULAS.md)
it usually means a site carrying dephasing; its sine-node count is the piece
used here. This calculation does not compute the dissipative PTF `α` readout
profile.

## The connection

The [F124 proof](../../docs/proofs/PROOF_HANDSHAKE_TRANSITION_INVARIANT.md)
owns the **full** bond-to-mode matrix
`M[b,k] = ⟨ψ_k|V_b|ψ₁⟩` for mode labels `k=1,…,N`, including the
prepared carrier `k=1`. It has rank `N-1`; its single mode-coordinate kernel
points along the `k=N` column. This mode is the bipartite sign-flipped
K-partner `ψ_N(j)=(-1)^j ψ₁(j)`, and the selection rule makes that column zero.
F124's spectral-floor identity concerns this full matrix. The *location
submatrix* uses only `k=2,…,N`, without the carrier column; its spectral-floor
identity is different.

For sine modes `u_k(j) = √(2/(N+1)) sin(k(j+1)π/(N+1))` and
`E_k = 2J cos(kπ/(N+1))`, direct first-order propagation gives

```text
∂p_j(t)/∂δJ_b |₀ =
  2 u₁(j) Σ_{k=2}^{N-1} u_k(j) M[b,k]
             [1 - cos((E₁-E_k)t)]/(E₁-E_k).
```

The `k=1` term only changes the carrier's phase, and the `k=N` term is zero
by the K-partner rule. F157's XY node condition
`k(j+1) ≡ 0 (mod N+1)` deletes another `gcd(j+1,N+1)-1` modes. Because the
remaining columns of `M` are independent and the nonzero energy gaps are
distinct, their time functions are independent. Therefore the rank of the
**continuous first-order time trace**, viewed as a map from the `N−1` small
bond changes to population functions of time, is

```text
r_j = N - gcd(j+1,N+1) - 1 = N - 2 - blind_XY(j).
```

Thus an ideal full trace can recover `r_j` independent combinations of small
bond changes; the other combinations are invisible at this order. This is an
exact composition of the existing matrix-kernel and sine-node results. A
single chosen time returns one scalar, and a finite sampled time grid may be
poorly conditioned; neither automatically identifies every individual bond.

**Several read sites.** Read the populations at every site of a set `S` at
once. Mode `k` then reaches the stacked trace unless it has a node at *every*
site of `S`, and those are the multiples of `(N+1)/G` with
`G = gcd(N+1, {j+1 : j ∈ S})`, `G−1` of them, never `k=1` or `k=N`
([The Blind Site](../seats/THE_BLIND_SITE.md) §5 counts the same intersection for
dephased seats). A visible mode adds the one bond direction `M[·,k]` however
many sites of `S` see it, so the rank counts modes, not (site, mode) pairs:

```text
r_S = N - 1 - gcd(N+1, {j+1 : j ∈ S}) = N - 2 - blind_XY(S).
```

The ceiling `N−2` is every bond combination orthogonal to the uniform change
of all bonds, which leaves the `ψ₁` population stationary. This is the
K-partner's zero column seen from the bonds: every column of the location
submatrix (`k=2,…,N`) sums over the bonds to `⟨ψ_k|A_path|ψ₁⟩ = 0`, since
`A_path = Σ_b V_b` has `ψ₁` as an eigenvector, so the one bond combination the
location submatrix cannot see is the uniform one
([THE_DECODER_AND_THE_FRONT](THE_DECODER_AND_THE_FRONT.md) §4). Two sites whose
divisors `gcd(j+1,N+1)` are coprime reach it together, even when neither
reaches it alone: at `N=11` site 2 reads 7, site 7 reads 6, and the pair
reads 9. Neighbouring sites always reach it together. A site and its mirror carry the
same divisor, so reading the mirror adds nothing.

## What the producer found

The numerical examples use `J=1` and times in inverse-hopping units. For
`N=7`, the location ranks at sites `j=0..6` are
`[5,4,5,2,5,4,5]`. The centre `j=3` sees only `k=3,5`;
`k=2,4,6` have nodes there. Site `j=2` sees `k=2..6`. At `t=1`,
the centre reads the two mirror end bonds `b=0,5` with the same slope
`-0.022517039`. Site `j=2` reads `-0.067127584` for `b=0` and
`+0.002960596` for `b=5`. These numbers are generated by the
[retained run](../../simulations/results/handshake_bond_seat_readout_run.txt),
not an empirical measurement.

The independent route differentiates an `N×N` Hamiltonian propagator with
`expm_frechet`; it does not use `M`, the F157 mask, or the sine dispersion.
The modal formula and this derivative agree on all six `N=7` bonds at two
sites and two times, plus other controls. SVD checks match the integer rank
prediction at all 63 sites over `N=3..11`. A balanced mutation of two
interior-bond matrix entries makes the derivative gate fire.

The set rank is read both ways on every set of one, two and three sites at
`N=4..11`, 770 sets: the stacked modal matrix, and the derivative route
stacking every site of `S` at `2N` times. Both meet `r_S` on all of them.
The derivative route uses the derivative gate's entry error model, checked
here against the modal slopes on every site, bond and time of the grid it is
used on (largest error 0.231 of the model, budget 16), and counts a singular
value as resolved when it exceeds that entry bound carried to the whole
matrix (Frobenius norm, Weyl). The smallest kept value clears it by
`1.09·10⁸`; the dropped values are at most `0.772·eps·σ_max` times the larger
dimension, the double-precision floor, about 1300 times below the bound. The
count rests on that separation, which the run prints and does not gate. Two
wrong rules are read against the derivative route's ranks, both equal on
every single site: the lcm of the divisors misses 418 sets, and the largest
single-site rank, the rule with no gain from reading several sites, misses
48. A rule that reads only one site of each set makes the derivative route
fire.

At very short times the centre's end-bond response starts at
`-√2 J³t⁴/48 + O(t⁶)` (the printed fixture sets `J=1`). Its `t²` modal
pieces cancel: expand `[1−cos(ωt)]/ω = ωt²/2 − ω³t⁴/24 + O(t⁶)` in the
displayed sum. The exact sine-mode sum gives zero for the `t²` coefficient
and `−√2 J³/48` for `t⁴`; the
[symbolic test](../../simulations/test_handshake_bond_seat_readout.py) checks both
identities. A plain double-precision
sum gave the wrong sign at `t=10⁻⁸`; the producer detects that cancellation
and rebuilds the modal ingredients with higher precision. The retained run
checks the `t⁴` coefficient against the independent derivative.

At finite `δJ=0.2`, spatial reflection makes the centre populations for
`b=0` and `b=5` equal at `t=1.3` within roundoff, while site `j=2` separates
them by `0.021023`. This is a reflection control, not an extension of the
first-order rank formula to finite defects. A uniform change of *all* bonds
leaves the prepared `ψ₁` population stationary; changing the preparation to
`ψ₂` also breaks the `ψ₁` response prediction.

## Boundary at fixed positive gamma

The rank formula above belongs to `γ=0`. With `γ₀>0` fixed, the
`(1,1)` Liouvillian evolves the `N×N` density-matrix sector spanned by
`|i⟩⟨j|`. The [fixed-γ producer](../../simulations/handshake_bond_seat_fixed_gamma.py)
now carries the same preparation, bond perturbation, and population output
through that block. At the repository's carrier-book point `γ₀=0.05`,
`J_hop=0.075` (`Q=1.5`), its `N=7` numerical ranks are
`[6,6,6,3,6,6,6]` for both tested channel profiles on the stated 10- and
37-time grids.
The [fixed-γ note](THE_BOND_AND_THE_SEAT_AT_FIXED_GAMMA.md) states the
sampling and what remains open. The [handshake arc](../../compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs)
already separates dissipative response from Hamiltonian eigenvector mixing.
