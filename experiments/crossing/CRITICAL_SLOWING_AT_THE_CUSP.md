<!-- QUARTER-CURRENT -->
# Recurrence iteration counts near a cusp, beside finite model paths

Current reading: the logarithmic count belongs to an algorithm and its stopping
tolerance for the exact recurrence `z -> z^2+c`.  The saved model trajectory and
hardware samples are separate finite objects; a radial crossing does not become
a physical cusp transit or a slowing theorem for the quantum state.

<!-- QUARTER-HISTORICAL -->
**Historical record:** the original cusp-slowing narrative, tables, and captions
are retained below as provenance for the separated recurrence and trajectory
questions.

# Critical Slowing at the Mandelbrot Cusp

**Status:** Verified (asymptotic analytical expansion, April 5, 2026). On Kingston
hardware the F25 shape holds point by point with γ fitted in situ (April 26); the two-pair dwell
secants of April 16 resolve neither the γ-invariance nor the prefactor.
**Prediction verified:** [Prediction 2](MANDELBROT_CONNECTION.md) (Section 6)
**Scripts:**

*Theory and idealised numerics (April 5 onward):*
[critical_slowing_scaling.py](../../simulations/critical_slowing_scaling.py),
[critical_slowing_tolerance.py](../../simulations/critical_slowing_tolerance.py),
[critical_slowing_state_independence.py](../../simulations/critical_slowing_state_independence.py),
[critical_slowing_trajectory_dwell.py](../../simulations/critical_slowing_trajectory_dwell.py),
[critical_slowing_modified_equation.py](../../simulations/critical_slowing_modified_equation.py),
[critical_slowing_mandelbrot_overlay.py](../../simulations/crossing/critical_slowing_mandelbrot_overlay.py)

*Hardware (April 16 + April 26):*
`ibm_quantum_tomography/run_cusp_slowing.py` (April 16, two-pair γ-invariance comparison) and `ibm_quantum_tomography/run_cusp_precision.py` (April 26, single-pair dense sampling), both external to this repo, in the IBM tomography directory. Plot scripts that read those runs and live here: [plot_cusp_precision.py](../../simulations/plot_cusp_precision.py), [plot_cusp_mandelbrot_hardware.py](../../simulations/plot_cusp_mandelbrot_hardware.py). What the April-16 run resolves, and what T1 does to the dwell: [k_dwell_hardware_precision.py](../../simulations/crossing/k_dwell_hardware_precision.py).

---

## What this document is about

When a dynamical system approaches a bifurcation point, where its mathematical landscape is about to change shape, it gets slow. Not tired, slow: each step produces less progress than the one before it, and the closer the system gets to the boundary, the worse it becomes. This is called critical slowing, and it is one of the classical fingerprints of a phase transition.

In this project, `CΨ=1/4` is the discriminant-zero point of the fixed-point
quadratic. The associated numerical recursion is algebraically the Mandelbrot
iteration and converges slowly near its cardioid cusp. That algorithmic,
tolerance-dependent iteration count is not physical slowing of a quantum
state and does not make `1/4` a universal quantum-to-classical transition.

The iteration count admits a zero-fit asymptotic expansion near the cusp. It
estimates, rather than exactly equals, the finite-ε count; the residual table
below is part of the result. Every displayed coefficient is derived analytically.

The second half treats one continuous case: the ideal N=2 Bell+ trajectory
under pure Z-dephasing, whose closed form depends on `f=exp(-4γt)`. For that
fixed state, Hamiltonian action and channel, the dwell interval in `K=γt`
is exactly γ-independent. This does not make K a universal crossing dose;
the γ-independence belongs to trajectories the Hamiltonian cannot touch,
like this one and the |+⟩^⊗N preparation of [K-Dosimetry](../gamma/K_DOSIMETRY.md),
whose exposure is exact at every γ.

---

## Abstract

The Mandelbrot iteration u_{n+1} = u_n² + c with c = CΨ approaching 1/4 exhibits critical slowing from the saddle-node bifurcation at the cardioid cusp. The iteration count n(ε) with ε = 1/4 - c has the asymptotic expansion:

    K(ε, tol) = n·√ε = (1/2)·ln(4ε/tol) + [-4 + (1/2)·ln(16·tol)] · √ε

Every coefficient is derived analytically: the leading logarithm from saddle-node passage, the -4 from the starting-transient integral, and the tol-dependent correction from the Modified Equation treatment of the discrete-to-continuous transition. **Zero fit parameters does not mean zero remainder.** Verified two ways: the ten-decade ε-scan (10⁻¹ to 10⁻¹⁰, Section 2) checks the leading-order form, and the Modified-Equation coefficient is validated in the tol-sweep (Section 4, six tol decades tested, the 10⁻⁶ outlier excluded leaves five, 0.5-2% agreement). The measured-minus-asymptotic residuals after the displayed correction are −0.573, +0.037, −0.005, +0.001 for ε = 10⁻¹...10⁻⁴. For the ideal Bell+/pure-Z trajectory, `K_dwell=γt_dwell` is constant across γ = 0.1 to 10.0 to machine precision; this is not a universal cross-protocol law.

---

## 1. Theory: Saddle-Node Scaling Near the Cusp

### Setup

The Mandelbrot iteration u_{n+1} = u_n² + c with u_0 = c and c = 1/4 - ε has a saddle-node bifurcation at ε = 0. Substituting u = 1/2 + η transforms the iteration into:

    η_{n+1} = η_n + η_n² - ε

### Fixed points

Setting η_{n+1} = η_n gives η² - ε = 0, so:

    η_± = ±√ε

The stable fixed point η₋ = -√ε has contraction rate (1 - 2√ε). The unstable fixed point η₊ = +√ε repels nearby orbits.

### Start value

u_0 = c = 1/4 - ε, so η_0 = u_0 - 1/2 = -1/4 - ε. For small ε, η_0 ≈ -1/4, which is far from both fixed points but on the stable side.

### Continuum approximation

Replace the discrete map with the ODE dη/dn = η² - ε. This separable equation is integrated via partial fractions:

    1/(η² - ε) = (1/(2√ε)) · [1/(η - √ε) - 1/(η + √ε)]

Integrating from η_0 to η_f:

    n_ODE = (1/(2√ε)) · [ln|(η - √ε)/(η + √ε)|]_{η₀}^{η_f}

### Stop criterion

The iteration stops when |u_{n+1} - u_n| < tol, i.e., |η_n² - ε| < tol. Near η₋ = -√ε, writing δ = η - η₋:

    |η² - ε| = |δ·(δ + 2η₋)| ≈ 2√ε·|δ|

So the iteration stops at |δ_stop| = tol/(2√ε), giving η_f = -√ε + tol/(2√ε).

### Evaluating the ODE integral

**End term** (dominant): With s = √ε,

    η_f - s = -2s + tol/(2s),    η_f + s = tol/(2s)
    |ratio_f| = |4s²/tol - 1| ≈ 4ε/tol    (for ε ≫ tol)
    ln|ratio_f| ≈ ln(4ε/tol)

**Start term**: With η_0 = -1/4 - ε,

    η_0 - s = -(1/4 + ε + s),    η_0 + s = -(1/4 + ε - s)
    |ratio_0| = (1/4 + ε + s)/(1/4 + ε - s)
    ln|ratio_0| ≈ 8s = 8√ε    (for small ε)

### ODE-level result

    n_ODE ≈ (1/(2√ε)) · [ln(4ε/tol) - 8√ε]

Multiplying by √ε gives the K-level ODE prediction:

    K_ODE(ε, tol) = n_ODE · √ε = (1/2)·ln(4ε/tol) - 4√ε

### Modified Equation correction

The discrete map η_{n+1} = η_n + f(η_n) with f(η) = η² - ε is a first-order Euler step. It does not exactly solve the ODE dη/dn = f(η); it solves a **Modified ODE** dη/dn = f_mod(η). Taylor expansion of the map gives:

    f(η) = η̇ + (1/2)·η̈ = η̇ + (1/2)·f'(η)·η̇

Inverting for η̇ and integrating dn/dη = 1/f + f'/(2f) between η₀ and η_f:

    n_Map = n_ODE + (1/2) · ln|f(η_f) / f(η₀)|

With f(η₀) = η₀² - ε = 1/16 - ε/2 + ε² ≈ 1/16 and |f(η_f)| = tol at the stop:

    Δn(tol) = n_Map - n_ODE = (1/2) · ln(16·tol)

### The corrected asymptotic formula

Combining ODE-level and Modified-Equation contributions:

    K(ε, tol) = (1/2)·ln(4ε/tol) + α(tol)·√ε

where

    α(tol) = -4 + (1/2)·ln(16·tol)

The -4 comes from the starting-transient integral. The (1/2)·ln(16·tol) comes from the discretization structure of the Euler step. **Every coefficient is derived and no coefficient is fitted.** Terms beyond the displayed order remain, so the expression is not an exact finite-ε count.

With tol = 10⁻¹²:

    α(10⁻¹²) = -4 - 12.43 = -16.43
    K(ε, 10⁻¹²) ≈ (29.02 + ln ε)/2 - 16.43·√ε

The key insight: **K is not a constant**. It depends logarithmically on ε (through ln(4ε/tol)) and has a √ε correction whose coefficient itself depends logarithmically on tol. A naive log-log fit of n vs ε gives a slope near -0.45 instead of -0.5 because of this logarithmic factor.

---

## 2. Numerical Verification of the Leading Scaling

### 2.1 High-precision ε-scan

Ten decades, ε = 10⁻¹ to 10⁻¹⁰, tolerance 10⁻¹². The K_theory column
is the LEADING-ORDER (ODE-level) formula K = (1/2)·ln(4ε/tol) − 4·√ε,
as the source file labels it; the Modified-Equation correction is
validated separately in Section 4. n counts accepted steps before the
stopping step (check-then-increment).

| ε       | n       | K_measured | K_theory  | Residual  |
|---------|---------|------------|-----------|-----------|
| 10⁻¹   | 24      | 7.589      | 12.092    | -4.503    |
| 10⁻²   | 106     | 10.600     | 11.806    | -1.206    |
| 10⁻³   | 333     | 10.530     | 10.928    | -0.398    |
| 10⁻⁴   | 974     | 9.740      | 9.863     | -0.123    |
| 10⁻⁵   | 2,752   | 8.703      | 8.740     | -0.037    |
| 10⁻⁶   | 7,585   | 7.585      | 7.597     | -0.012    |
| 10⁻⁷   | 20,379  | 6.444      | 6.448     | -0.004    |
| 10⁻⁸   | 52,967  | 5.297      | 5.298     | -0.001    |
| 10⁻⁹   | 131,132 | 4.147      | 4.147     | -0.0001   |
| 10⁻¹⁰  | 299,806 | 2.998      | 2.996     | +0.002    |

Match to 3+ significant figures for ε ≤ 10⁻⁵. The growing residual at
large ε is, for rows ε = 10⁻² to 10⁻⁴, almost entirely the deferred
Modified-Equation term: under the corrected asymptotic formula of Section 1 the
residuals collapse to −0.573 / +0.037 / −0.005 / +0.001 for
ε = 10⁻¹...10⁻⁴. Only the ε = 10⁻¹ row is genuine continuum breakdown
(η-steps not small compared to η itself).

**mpmath check (50 decimal digits):** Iteration counts are identical to float64 for all ε from 10⁻⁵ to 10⁻¹⁰. No numerical sensitivity.

### 2.2 Log-log slope

| Range             | Slope  |
|-------------------|--------|
| Full (k=1..10)    | -0.448 |
| Small (k=3..10)   | -0.424 |
| Pure power law    | -0.500 |

The deviation from -1/2 is the logarithmic correction in the asymptotic expansion.

---

## 3. Tolerance Scaling

### 3.1 K is linear in |ln(tol)|

At fixed ε = 10⁻⁶, varying tol:

| tol    | n      | K       |
|--------|--------|---------|
| 10⁻⁶   | 872    | 0.872   |
| 10⁻⁸   | 2,987  | 2.987   |
| 10⁻¹⁰  | 5,285  | 5.285   |
| 10⁻¹²  | 7,585  | 7.585   |
| 10⁻¹⁴  | 9,884  | 9.884   |
| 10⁻¹⁶  | 12,343 | 12.343  |

Linear fit: K = 0.4985·|ln(tol)| - 6.133. Slope matches the predicted 0.5 to within 0.3%.

### 3.2 Relative stopping: K becomes a pure constant

With tol_rel = k·ε (stopping relative to the distance to the fixed point), the theory predicts:

    K = (1/2)·ln(4/k)    (independent of ε)

Numerically, with k = 10⁻³:

| ε       | K       |
|---------|---------|
| 10⁻³   | 3.858   |
| 10⁻⁴   | 4.040   |
| 10⁻⁵   | 4.111   |
| 10⁻⁶   | 4.135   |
| 10⁻⁷   | 4.143   |
| 10⁻⁸   | 4.146   |
| 10⁻⁹   | 4.147   |
| 10⁻¹⁰  | 4.147   |

Converges to (1/2)·ln(4000) = 4.147. With relative stopping, K is a pure constant, as predicted. The absolute-tol logarithmic drift disappears when the stop criterion is scaled to the local fixed-point distance.

---

## 4. Modified Equation Validation

The √ε correction coefficient α(tol) = -4 + (1/2)·ln(16·tol) is the Modified Equation prediction. It was validated across six tol decades.

### Prediction table

| tol     | c₁_pred = (1/2)·ln(16·tol) | α_pred = -4 + c₁_pred |
|---------|------------------------------|------------------------|
| 10⁻⁶   | -5.521                       | -9.521                 |
| 10⁻⁸   | -7.824                       | -11.824                |
| 10⁻¹⁰  | -10.127                      | -14.127                |
| 10⁻¹²  | -12.429                      | -16.430                |
| 10⁻¹⁴  | -14.732                      | -18.732                |
| 10⁻¹⁶  | -17.034                      | -21.035                |

### Measured c₁ per tol

For each tol, c₁ was extracted by fitting R(ε) = K_measured − K_ODE
= K_measured − [(1/2)·ln(4ε/tol) − 4√ε] to the form c₁·√ε over the
valid regime where 4ε/tol > 4000 and ε ≤ 10⁻² (the −4√ε transient must
be subtracted too; fitting against the bare logarithm would return
α = −4 + c₁ instead of c₁). The tol = 10⁻¹⁶ point requires extended
precision: float64 breaks down at the tolerance floor there and mpmath
is needed to recover the tabulated value.

| tol     | N_pts | c₁_measured | c₁_predicted | Relative error |
|---------|-------|-------------|--------------|----------------|
| 10⁻⁶   | 2     | -5.021      | -5.521       | 9.1%           |
| 10⁻⁸   | 4     | -7.972      | -7.824       | 1.9%           |
| 10⁻¹⁰  | 5     | -9.965      | -10.127      | 1.6%           |
| 10⁻¹²  | 7     | -12.185     | -12.429      | 2.0%           |
| 10⁻¹⁴  | 7     | -14.894     | -14.732      | 1.1%           |
| 10⁻¹⁶  | 7     | -17.112     | -17.034      | 0.5%           |

The tol = 10⁻⁶ point is a numerical outlier (only N=2 fit points in the valid ε-range, both at ε where the continuum approximation contributes ~5% error of its own). For tol ≤ 10⁻⁸ the agreement is 0.5% to 2%.

### Slope test (the critical test)

Linear fit of c₁_measured vs ln(tol), excluding the tol = 10⁻⁶ outlier (5 points):

    c₁ = 0.504 · ln(tol) + 1.499

| Parameter | Fitted | Expected | Deviation |
|-----------|--------|----------|-----------|
| Slope     | 0.504  | 0.500    | 0.004     |
| Intercept | 1.499  | 1.386    | 0.113     |

The slope deviation (0.8%) is well within the ±0.02 pre-specified tolerance. The intercept residual (8%) is consistent with the O(f''·f) higher-order Modified Equation correction, which contributes ~0.02 per tol decade and accumulates into the intercept offset (visible as the 1-2% per-tol deviations in the comparison table).

**Verdict:** The Modified Equation derivation fixes the displayed asymptotic coefficients with zero fit parameters. The nonzero finite-ε residual remains part of the result; this is not an exact iteration-count formula.

### The -4π coincidence

An initial observation noted that c₁(10⁻¹²) ≈ -12.55 (the all-points
Fit B of the scaling run; the restricted fit in the table above gives
-12.185) sits close to -4π ≈ -12.566 (0.11% match). The Modified Equation derivation shows this is numerical coincidence: c₁(tol) = (1/2)·ln(16·tol) is a logarithm that happens to pass near -4π at tol = 10⁻¹² and nowhere else. At tol = 10⁻¹⁶, c₁ ≈ -17.0, far from any rational multiple of π.

---

## 5. State Independence

The Mandelbrot iteration depends only on c = CΨ, not on which quantum state produced that value. Three N=2 states under Z-dephasing:

| State     | CΨ(t)                                            | CΨ(0) |
|-----------|--------------------------------------------------|--------|
| Bell+     | f·(1+f²)/6, f = e^{-4γt}                        | 1/3    |
| GHZ₂      | identical to Bell+ for N=2                       | 1/3    |
| \|+⟩^{⊗2} | (1+g²)²·(2g+g²)/12, g = e^{-2γt}                | 1.0    |

At eight test points c ∈ {0.01, 0.05, 0.10, 0.15, 0.20, 0.24, 0.245, 0.249}, the iteration count n(c) is **identical** for all three states.
This identity is definitional, not a discriminating test: the map
u_{n+1} = u² + c depends only on c, so equal c-values force equal
counts. The load-bearing verified content is upstream: the two CΨ(t)
closed forms in the table (each re-derivable from the explicit density
matrices) and the identification c = CΨ.

When plotted against t, the curves differ because the states traverse c-space at different speeds (|+⟩^⊗2 starts at CΨ = 1 and spends significant time above 1/4; Bell+ starts below 1/3 and passes through a narrow crossing). When plotted against c, all curves collapse onto a single universal curve.

![State independence](../../simulations/results/critical_slowing_state_independence.png)

---

## 6. Trajectory Dwell Time

The static scaling n(ε) is a textbook saddle-node effect. The physically interesting question: how long does CΨ(t) remain near 1/4 as γ drives the system through the crossing?

### Crossing point

For Bell+ (F25): CΨ(t_cross) = 1/4 requires f*(1+f*²) = 3/2, solved by f_cross = 0.8612241, giving K_cross = γ·t_cross = -ln(f_cross)/4 = 0.03735.

### Dwell time formula

    t_dwell(δ) = 2δ / |dCΨ/dt|_{t_cross}

where dCΨ/dt = -2γ·f·(1+3f²)/3 (derivative of F25). At the crossing:

    |dCΨ/dt|_{t_cross} = 1.851701·γ

So:

    t_dwell = 1.080088 · δ/γ    (Bell+ specific)

Verified to ratio 1.0000 for δ ≤ 10⁻³. The prefactor 1.080088 = 2/1.851701 is specific to the Bell+ trajectory through f_cross; other initial states produce different f_cross values and different prefactors.
The prefactor was later derived from the Pauli-weight structure:
1.080088 = (2+4W₂)/(1+6W₂) with the Bell+ light-face weight
W₂ = 0.3709 at the crossing, see
[Dwell Prefactor from Weights](DWELL_PREFACTOR_FROM_WEIGHTS.md) (F58)
and its generalization
[Dwell Prefactor Generalized](DWELL_PREFACTOR_GENERALIZED.md) (F59).

### γ-invariance (the physical result)

In rescaled time K = γt:

    K_dwell = γ·t_dwell = 1.080088·δ

For the ideal Bell+/pure-Z trajectory used here, this is **independent of γ**.
The numerical scan from γ = 0.1 to 10.0 has standard deviation below
`2×10^-17`.

The dwell time in physical units scales as `1/γ` in this Hamiltonian-blind
trajectory. The fixed K-interval follows because its observables depend only
on `γt`; changing γ at fixed active H generally changes `J/γ`, and for a
state the Hamiltonian moves the cancellation can then fail. The |++⟩
preparation of [K-dosimetry](../gamma/K_DOSIMETRY.md) is not such a state: it stays
Hamiltonian-dead throughout, and its K = −¼·ln(2√P − 1) at purity target P
holds at every γ.

The later γ₀-as-Maßstab and "tick" readings are interpretations of this
scale-covariant special case. They do not identify a universal experienced
time, nor does `CΨ=1/4` by itself force an arbitrary Liouvillian eigenvalue to
equal `−γ₀`.

### Numerical verification

γ-scan at fixed δ = 10⁻³:

| γ   | t_dwell (δ=10⁻³) | K_dwell      | Ratio to prediction |
|-----|-------------------|--------------|---------------------|
| 0.1 | 0.01080097        | 0.00108010   | 1.0000              |
| 0.5 | 0.00216019        | 0.00108010   | 1.0000              |
| 1.0 | 0.00108010        | 0.00108010   | 1.0000              |
| 2.0 | 0.00054005        | 0.00108010   | 1.0000              |
| 10  | 0.00010801        | 0.00108010   | 1.0000              |

δ-scan at fixed γ = 1.0:

| δ      | t_dwell/t_pred | Accuracy |
|--------|----------------|----------|
| 10⁻²   | 1.0008         | 0.08%    |
| 10⁻³   | 1.0000         | <0.01%   |
| 10⁻⁴   | 1.0000         | <0.01%   |

For the ideal Bell+/pure-Z trajectory, the symmetric-window dwell estimate is
linear in δ, scales as `1/γ`, and is set locally by
`|dCΨ/dt|^-1`; higher-order corrections appear at larger δ. This describes
time spent in a chosen coordinate window, not a post-crossing convergence
timescale or critical slowing of the physical state.

![Dwell time analysis](../../simulations/results/trajectory_dwell_time.png)

### Hardware observation (April 16, 2026)

Two Kingston Bell+ pairs whose calibration γ differ by 2.55× gave
`K_dwell/δ=0.649` and `0.694`. Each value is a secant through the two
tomographed points around `CΨ=1/4`; at 2048 shots per basis their 68%
shot-noise ranges run from about 0.5 to 1.4 and 0.4 to 1.4, so the two
secants resolve neither the γ-invariance nor the prefactor (numbers, and what
T1 does, in the [hardware section](#gamma-invariance-test-f57-core-claim)).

Data: [data/ibm_cusp_slowing_april2026/](../../data/ibm_cusp_slowing_april2026/README.md).
Writeup: the 2D c-plane extension of this result is in [CΨ in the Complex Plane](CPSI_COMPLEX_PLANE.md) (the spirals visible in the saved density matrices).

### Precision update (April 26, 2026): point-by-point F25 confirmation, T2-echo gap revealed

Same Kingston pair (14, 15), now sampled densely with 19 delays (factors 0.05 to 3.0 of the predicted t_cross). 9-Pauli tomography per delay, 2048 shots per basis circuit, 171 circuits total. The closed-form F25 = f·(1+f²)/6 with f = exp(−4γt) was fit to the trajectory with γ as the only free parameter.

**Result.** F25 fits the hardware trajectory at point-by-point precision:

![Hardware trajectory through the cusp](../../visualizations/cusp_precision_trajectory.png)

The cusp at CΨ = 1/4 is crossed at t = 2.49 μs (visible as the green dotted line). RMS residual against the in-situ fit: 0.0097, within shot noise (σ ≈ 0.5/√2048 ≈ 0.011). Pointwise residuals:

![Pointwise residuals](../../visualizations/cusp_precision_residuals.png)

The same hardware points placed on the Mandelbrot set (cf. Section 7's idealised plot):

![Hardware Bell+ trajectory on the Mandelbrot set](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware_zoom.png)

Each colored dot is one measured CΨ value, color-coded by t. The trajectory enters from the divergent zone (right of the cardioid cusp), traverses the cusp at CΨ = 1/4 (green X), and decays into the cardioid interior (classical zone). The full-view version: [bellplus_trajectory_on_mandelbrot_hardware.png](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware.png).

**The T2-echo gap.** The pair's reported single-qubit T2-echo on April 26 was [430, 303] μs (γ_calib = 1/(2·T2_min) = 1.65/ms, predicting t_cross = 22.7 μs). The hardware trajectory crosses the cusp at **2.49 μs**, not 22.7. The fit confirms γ_fit = 14.98/ms, **9.08× faster** than the T2-echo calibration says. The orange dashed curve in the trajectory plot shows what the T2-echo prediction would have been; it is off by an order of magnitude.

This refines the April-16 finding (then 1.2-1.5× T2-echo / T2* gap) by showing that on dense sampling the gap is much larger for the joint Bell+ dephasing rate. The pair was selected as the most stable always-crosser across 15 calibration files (April 12 to 26): mean T2_min = 311.6 μs, CV 13%, never below 269.5 μs. The T2-echo metric reported by IBM's calibration pipeline therefore systematically overstates the coherence time relevant to entangled-state free evolution; the ratio is pair- and day-specific.

**Unreconciled same-pair tension.** The April-16 run measured this very
pair (14-15) crossing at t ≈ 22.7 μs, consistent with its
T2-echo-derived γ to within ~12%. Ten days later the dense run finds
the same pair crossing at 2.49 μs, an effective dephasing rate 9×
higher, while the pair's reported T2-echo stayed stable (CV 13%). The
two measurements cannot both reflect the same effective γ. Three
sub-questions were settled from the full April-26 run chain and an
offline protocol check (2026-07-22; the same-morning runs are committed
beside the headline JSON, see the
[data README](../../data/ibm_cusp_precision_april2026/README.md)):
the γ = 15/ms the dense run was placed around is a same-day in-situ
fit from a second run on the same pair over the WIDE window
2.26–39.6 μs (which covered the April-16 crossing region and found the
coherence dead there, CΨ ≈ 0.05 at 22.6 μs), not a carried-over
override; the collapse was not unique to this pair that morning (the
first run's auto-selected pair (149,150) decayed at 18× its echo
rate); and
the two runs' delay implementations are equivalent (both bare native
delay, no dynamical decoupling; the tomography path's transpile
preserves the μs delays intact, checked offline with current
qiskit-experiments on a simulated Heron r2 backend, not the April
library versions on Kingston). What remains open is the day-level
physics: a
free-evolution (T2*-class) rate change the Hahn-refocused T2-echo does
not see, on at least two pairs at once, with a pair-dependent
multiplier (9× and 18× the same morning); and no Ramsey T2* is
recorded for Kingston anywhere in the repo, so the hypothesis cannot be
closed from committed data. Tracked in
[Emerging Questions](../../review/EMERGING_QUESTIONS.md) (the 9.08×
thread). Both records stand as measured.

**What this confirms (and what it doesn't):**
- Confirms: the F25 closed form is the right *functional shape* for the hardware trajectory, point-by-point, within shot noise.
- Confirms: γ extracted from the trajectory itself (in-situ) is the right input for the framework's predictions, not the T2-echo calibration value.
- Does not confirm: that γ-invariance of K_dwell holds on a single pair (this run used one pair). The April-16 two-pair comparison is the only direct comparison; what it resolves is in the [hardware section](#gamma-invariance-test-f57-core-claim).
- Does not confirm: the discrete iteration-count law of Sections 1-4
  (hardware probes only the continuous F25 trajectory), nor the
  absolute prefactor 1.0801 (see the [hardware section](#gamma-invariance-test-f57-core-claim)).

Pipeline: `ibm_quantum_tomography/run_cusp_precision.py` (Kingston-anchored, accepts `--pair` and `--gamma-override`; lives in the external IBM tomography repo). Plot script in this repo: [`plot_cusp_precision.py`](../../simulations/plot_cusp_precision.py). Hardware JSON: `cusp_precision_ibm_kingston_20260426_115939.json` in the IBM tomography `results/` folder. Job ID: `d7mu36lqrg3c738lnda0`.

---

## 7. Visualization: Decoherence as a Geodesic

The Bell+ trajectory in c-space is a 1D path along the real axis of the Mandelbrot set:

    c(t) = CΨ(t) = f·(1+f²)/6,    f ∈ [1, 0],    c ∈ [1/3, 0]

The trajectory enters the Mandelbrot set at c = 1/3 (just outside the cardioid, in the divergence zone), crosses the cardioid cusp at c = 1/4 (the saddle-node bifurcation), and descends to c = 0 (the center, deep classical regime).

![Bell+ trajectory on Mandelbrot set](../../visualizations/bellplus_trajectory_on_mandelbrot.png)

*Dephasing as a geodesic from the divergence zone through the saddle-node into the classical zone.*

The zoomed view shows the trajectory threading through the cusp:

![Zoomed trajectory](../../visualizations/bellplus_trajectory_on_mandelbrot_zoom.png)

The trajectory is a straight line on the real axis because the scalar CΨ(t) is real-valued for Bell+ under Z-dephasing. A two-dimensional complex-plane path requires the separately defined phase-bearing extension `CΨ_com` and a protocol that preserves its signed complex sum; it does not follow merely from choosing another channel or a non-symmetric state.

---

## 8. Consequences for Open Questions

### Open Question #2 (crossing speed dependence): ANSWERED

"Does d(CΨ)/dt at the crossing moment affect post-crossing convergence?"

Yes, and the relationship is exact:

    t_dwell(δ) = 2δ / |dCΨ/dt|_{t_cross}

The local derivative determines the leading symmetric-window dwell estimate.
For the ideal Bell+/pure-Z trajectory, its γ scaling cancels in K-units. A
different state, active Hamiltonian, or channel requires its own derivative
and need not retain that cancellation.

### Active Weakness #4 (the natural variable u): REFORMULATED

"The Mandelbrot substitution u = C(Ψ + R) maps the iteration to z² + c. But what does u mean physically?"

Along the Bell+ trajectory, u(t) ≈ 0.61·Ψ^{1.02}, essentially Ψ with a prefactor. The variable u exists for algebraic reasons (it linearizes the self-referential iteration into Mandelbrot form), but along real trajectories it does not provide a simpler dynamical coordinate than CΨ itself.

The weakness can be reformulated: u is a **conjugation variable** that reveals the algebraic structure (Mandelbrot equivalence) without providing a simpler clock along real trajectories. Whether u carries independent information on complex trajectories (non-symmetric states, non-Z dephasing) is untested and remains an open question.

---

## Data Files

- [critical_slowing_scaling.txt](../../simulations/results/critical_slowing_scaling.txt): ε-scan table, fits, mpmath check
- [critical_slowing_tolerance.txt](../../simulations/results/critical_slowing_tolerance.txt): tolerance scaling, relative stopping
- [critical_slowing_state_independence.txt](../../simulations/results/critical_slowing_state_independence.txt): three-state collapse test
- [critical_slowing_modified_equation.txt](../../simulations/results/critical_slowing_modified_equation.txt): Modified Equation validation across six tol decades
- [critical_slowing_modified_equation_plot.png](../../simulations/results/critical_slowing_modified_equation_plot.png): c₁ vs ln(tol) with prediction line
- [trajectory_dwell_time.png](../../simulations/results/trajectory_dwell_time.png): dwell time plots
- [bellplus_trajectory_on_mandelbrot.png](../../visualizations/bellplus_trajectory_on_mandelbrot.png): Mandelbrot overlay (idealised)
- [bellplus_trajectory_on_mandelbrot_zoom.png](../../visualizations/bellplus_trajectory_on_mandelbrot_zoom.png): zoomed cusp view (idealised)
- [bellplus_trajectory_on_mandelbrot_hardware.png](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware.png): Mandelbrot overlay, April-26 Kingston measurement
- [bellplus_trajectory_on_mandelbrot_hardware_zoom.png](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware_zoom.png): zoomed cusp view, April-26 Kingston measurement
- [cusp_precision_trajectory.png](../../visualizations/cusp_precision_trajectory.png): hardware CΨ(t) with F25 fit (April-26)
- [cusp_precision_residuals.png](../../visualizations/cusp_precision_residuals.png): pointwise residuals (April-26)

---

## Cross-references

The relationship between cusp dwell and sacrifice geometry protection is explored in [Cusp-Lens Connection](CUSP_LENS_CONNECTION.md). The two phenomena operate in different regions of CΨ-space and protect different things: the cusp protects pair purity near CΨ = 1/4, while the sacrifice lens protects coherence within the single-excitation sector at CΨ ≈ 0.07. They are distinct sheets of the quantum-classical fold, leading to different classical ensembles.

The [n-XY Parity Selection Rule](../../docs/proofs/PROOF_PARITY_SELECTION_RULE.md) proves that single-excitation states are restricted to even-n_XY Liouvillian modes. This constrains which initial states can reach the cusp: SE states live geometrically below CΨ = 1/4 for N >= 3, and the sector conservation prevents them from crossing into the cusp regime during time evolution.

---

## Hardware Comparison: IBM Kingston (2026-04-16)

**Backend:** ibm_kingston (Heron r2, 156 qubits)
**Protocol:** Bell+ state preparation (H + CX), native delay instruction, 2-qubit state tomography (9 Pauli bases, 2048 shots per basis). No DD, no error mitigation.
**QPU time used:** ~6 min. Zero drift between pre-run and post-run calibration.

### Chain selection

Two qubit pairs with contrasting T2, chosen from live Kingston calibration:

| Pair | Qubits | T2 (us) | T1 (us) | gamma (/us) | gamma ratio |
|------|--------|---------|---------|-------------|-------------|
| A (mid-T2) | 124-125 | [150, 310] | [325, 259] | 0.00334 | 2.55x |
| B (high-T2) | 14-15 | [537, 381] | [350, 381] | 0.00131 | (ref) |

### Hardware trajectories

Both Bell+ pairs cross CΨ = 1/4 once, from above:

**Pair A** (gamma = 0.00334/us): Crossing between t = 9.46 us (CΨ = 0.268, above) and t = 12.16 us (CΨ = 0.240, below). Interpolated t_cross = 11.2 us (Aer prediction: 12.7 us, 12% later).

**Pair B** (gamma = 0.00131/us): Crossing between t = 20.42 us (CΨ = 0.259, above) and t = 26.26 us (CΨ = 0.237, below). Interpolated t_cross = 22.7 us (Aer prediction: 25.7 us, 12% later).

Both cross about 12% earlier than the stated Aer simulation using T2_echo
values. A T2*/T2_echo difference is consistent with the sign and scale, but
these two runs do not isolate that mechanism.

### Gamma-invariance test (F57 core claim)

F57 is the registry name for this document's Section-6 result, the
K_dwell γ-invariance law with Bell+ prefactor 1.0801
([ANALYTICAL_FORMULAS](../../docs/ANALYTICAL_FORMULAS.md), F57).

K_dwell(delta) = gamma * 2*delta / |slope_at_crossing|, with delta = 0.04:

| Pair | gamma (/us) | slope (/us) | t_dwell (us) | K_dwell | K_dwell / delta |
|------|--------:|--------:|--------:|--------:|--------:|
| A | 0.00334 | -0.01030 | 7.77 | 0.0260 | 0.649 |
| B | 0.00131 | -0.00378 | 21.15 | 0.0278 | 0.694 |

(slope and t_dwell cells from the committed JSON's unrounded values.)

**Two-pair spread: 6.4%** (1 − A/B on the JSON values 0.6492/0.6937) at a
2.55× ratio of the calibration γ = 1/(2·T2_min). Each value is a secant
through the two tomographed points around the crossing (A: 9.46 → 12.16 μs,
B: 20.42 → 26.26 μs), each at 2048 shots per basis. A parametric bootstrap of
that tomography from the stored states, with the pair of delays held fixed
([`k_dwell_hardware_precision.py`](../../simulations/crossing/k_dwell_hardware_precision.py),
2000 draws, linear inversion), puts the 68% range of K_dwell/δ at about 0.5–1.4
for pair A and 0.4–1.4 for pair B, and of their
ratio at about 0.5–2.6, more than a factor five; projecting each draw onto the
positive states widens the upper ends to about 1.6, 1.5 and 3. The run's two
secants resolve neither the γ-invariance nor the prefactor. What the six delays
of each pair hold beyond the two the secants use is open: a straight line through
them moves with its end points, and both hardware curves bend away from F25's
shape at the calibration γ (the script's section 2b).

**The run's γ.** The run takes γ from the shorter T2 of each pair, while the
Bell coherence decays at the mean of the two qubits' rates; with the pairs'
calibration T2, F57's own pure-dephasing model therefore reads 1.46 (A) and
1.26 (B) at the tangent in the run's units, a ratio of 1.15 where the ideal is
1, and 1.21 and 0.97, a ratio of 1.25, with the calibration T1 as well. The
convention raises the expected value by 35% (A) and 17% (B), and T1 lowers it by
17% and 23%.

**What T1 does to the prefactor.** On the letters of the
[letter cube](../../docs/THE_ONE_SQUARE.md) (§7–§9: a Pauli string's height is
the rate the dissipator charges it, an arrow an entry of the generator that
carries one letter into another), amplitude damping at γ₁ = 1/T1 damps X and Y at γ₁/2 per site, a share
already inside T2 and so inside γ = 1/(2·T2); it damps Z at γ₁ and carries the
arrow I → Z. On this state, whose strings sit on the two edges of the cube
(II, ZI, IZ, ZZ, where ket and bra agree, and XX, YY, where they disagree on
both sites), those two act only on the populations, ⟨Z_i⟩ = 1 − e and
⟨Z₁Z₂⟩ = 1 − 2e + 2e² with e = e^(−γ₁t): the coherence keeps the T2 clock, and
T1 enters CΨ only through the purity. With equal rates on both sites this gives
CΨ = f·(1 + 2a² + z² + 2f²)/12, f = e^(−4γt), a = ⟨Z_i⟩, z = ⟨Z₁Z₂⟩, which the
Lindblad generator reproduces to 3·10⁻¹⁶, and to first order
K_dwell/δ = 1.0801/(1 + 0.187·γ₁/γ). At fixed T2, T1 lowers the prefactor: the
draining purity steepens the curve at the crossing and brings the crossing
earlier, where F25 is steeper too. In the closed form the drop is 13% at
γ₁/γ = 1 and 21% at 2. This is the equal-rate law, not these pairs' prediction
(that is the paragraph above). The secants' noise is larger than
either effect, and the stored states differ from the model from the first delay
on: purity 0.83 and 0.85 where the calibration T1 and T2 alone leave 0.95 and
0.94, and on pair A coherence in cells one bit apart, which a Bell state under
this dephasing and damping never holds (an l1 of 0.20 in those cells at the first delay, where
shot noise alone stays below 0.12 in 99% of draws).

### What this run shows

1. **The reconstructed Bell+ trajectories cross `CΨ=1/4`.** In these two
   runs each crosses once, from above. The scalar level is not thereby a universal physical
   boundary for arbitrary states and channels.

2. **The two secants differ by 6.4%, inside their shot-noise ranges.** They do
   not resolve the γ-invariance, and it does not make `K` a universal
   absorbed dose across real-world noise profiles.

3. **The stated Aer noise model is 12% too slow in these two runs.** Its use of T2_echo rather than free-evolution T2* is consistent with the sign and scale and is a plausible contributor, but this comparison does not isolate the cause.

### Data

The in-repo copy of the hardware data:
[data/ibm_cusp_slowing_april2026/cusp_slowing_ibm_kingston_20260416_212042.json](../../data/ibm_cusp_slowing_april2026/cusp_slowing_ibm_kingston_20260416_212042.json)
(with [README](../../data/ibm_cusp_slowing_april2026/README.md)). The
original run directory lives in the external IBM tomography repo
(`AIEvolution.UI/experiments/ibm_quantum_tomography/results/`).

---

## Anchor: April-26 Kingston measurement on the Mandelbrot set

The two pictures below are the live hardware version of the Section 7 idealised plot. Each colored dot is one CΨ value measured on `ibm_kingston` (qubits 14, 15) at one of 19 delay points; color encodes time. The trajectory enters from the right (divergent zone, just outside the cardioid), crosses CΨ = 1/4 (green X, the cardioid cusp), and decays into the cardioid interior (classical zone).

![Hardware Bell+ trajectory on the Mandelbrot set (zoom)](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware_zoom.png)

![Hardware Bell+ trajectory on the Mandelbrot set (full view)](../../visualizations/bellplus_trajectory_on_mandelbrot_hardware.png)

The zoom shows the cusp crossing in detail; the full view places the same trajectory in the global Mandelbrot context. Companion line plot (CΨ vs t with F25 fit): [cusp_precision_trajectory.png](../../visualizations/cusp_precision_trajectory.png). Pipeline that renders these plots: [`plot_cusp_mandelbrot_hardware.py`](../../simulations/plot_cusp_mandelbrot_hardware.py) and [`plot_cusp_precision.py`](../../simulations/plot_cusp_precision.py). Hardware data source: `cusp_precision_ibm_kingston_20260426_115939.json` in the external IBM tomography `results/` folder. Job ID: `d7mu36lqrg3c738lnda0`.
