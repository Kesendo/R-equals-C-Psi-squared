"""
Optical cavity analysis: the qubit chain as a Fabry-Perot resonator
====================================================================
Quantitatively tests the Fabry-Perot analogy by computing beam profile
fits, transfer matrix structure, Gouy phase, and optical figures of merit.

Output: simulations/results/optical_cavity_analysis.txt
"""

import numpy as np
from scipy.optimize import curve_fit
from pathlib import Path
import sys, os

if sys.platform == "win32":
    os.environ.setdefault("PYTHONIOENCODING", "utf-8")
    sys.stdout.reconfigure(encoding="utf-8")

RESULTS_DIR = Path(__file__).parent / "results"
GRID = 0.1  # 2*gamma
TOL = 1e-8
J = 1.0

out = []
def log(msg=""):
    print(msg)
    out.append(msg)


def load_degeneracy(N):
    """Load d_real(k) and d_total(k) for chain topology."""
    path = RESULTS_DIR / f"rmt_eigenvalues_N{N}.csv"
    data = np.loadtxt(path, delimiter="\t", skiprows=1)
    eigs = data[:, 0] + 1j * data[:, 1]
    d_real, d_total = [], []
    for k in range(N + 1):
        target = -k * GRID
        on = np.abs(eigs.real - target) < TOL
        d_total.append(int(np.sum(on)))
        d_real.append(int(np.sum(on & (np.abs(eigs.imag) < TOL))))
    return np.array(d_real), np.array(d_total)


# ─────────────────────────────────────────────
# Beam profile models
# ─────────────────────────────────────────────

def gaussian(k, A, center, w):
    return A * np.exp(-(k - center)**2 / (2 * w**2))

def lorentzian(k, A, center, gamma_l):
    return A / (1 + ((k - center) / gamma_l)**2)

def parabolic(k, A, center, R):
    """Inverted parabola, clipped at zero."""
    return np.maximum(A * (1 - ((k - center) / R)**2), 0)


def best_fit(model, k_vals, d_total):
    """(R², height, center, width) of the best fit over many starting widths: a search from
    a single width can stall far from the best one, where the model is a bare spike."""
    center, ss_tot, found = k_vals[-1] / 2.0, np.sum((d_total - np.mean(d_total))**2), []
    for width in np.geomspace(0.1, 10.0, 41):
        try:
            p, _ = curve_fit(model, k_vals, d_total, p0=[max(d_total), center, width], maxfev=5000)
        except RuntimeError:                     # no convergence from this width
            continue
        found.append((1 - np.sum((d_total - model(k_vals, *p))**2) / ss_tot, p[0], p[1], abs(p[2])))
    return max(found)


log("=" * 75)
log("OPTICAL CAVITY ANALYSIS: QUBIT CHAIN AS FABRY-PEROT")
log("=" * 75)
log()

# ─────────────────────────────────────────────
# Step 1: Beam profile fits
# ─────────────────────────────────────────────

log("=" * 75)
log("STEP 1: DEGENERACY PROFILE AS BEAM PROFILE")
log("=" * 75)
log()

beam_params = {}

for N in range(3, 8):
    d_real, d_total = load_degeneracy(N)
    k_vals = np.arange(N + 1, dtype=float)
    center = N / 2.0

    log(f"N={N}: d_total = {list(d_total)}")

    r2_g, A_g, c_g, w_g = best_fit(gaussian, k_vals, d_total)
    r2_l, A_l, c_l, g_l = best_fit(lorentzian, k_vals, d_total)

    log(f"  Gaussian: A={A_g:.1f}, center={c_g:.3f}, w={w_g:.3f}, R²={r2_g:.4f}")
    log(f"  Lorentz:  A={A_l:.1f}, center={c_l:.3f}, γ={g_l:.3f}, R²={r2_l:.4f}")

    best = "Gaussian" if r2_g > r2_l else "Lorentzian"
    log(f"  Best fit: {best}")

    # Rayleigh length analog: z_R = π w² / λ, with λ = 1 (grid period)
    z_R = np.pi * w_g**2
    log(f"  Beam waist w = {w_g:.3f}, Rayleigh length z_R = {z_R:.3f}, z_R/N = {z_R/N:.3f}")

    beam_params[N] = {'w': w_g, 'z_R': z_R, 'center': c_g, 'r2_g': r2_g, 'r2_l': r2_l}
    log()

# ─────────────────────────────────────────────
# Step 2: Inter-shell coupling (Hamiltonian mixing)
# ─────────────────────────────────────────────

log("=" * 75)
log("STEP 2: WEIGHT-SECTOR COUPLING STRUCTURE")
log("=" * 75)
log()

I2 = np.eye(2, dtype=complex)
Xm = np.array([[0, 1], [1, 0]], dtype=complex)
Ym = np.array([[0, -1j], [1j, 0]], dtype=complex)
Zm = np.array([[1, 0], [0, -1]], dtype=complex)

def kron_chain(ops):
    r = ops[0]
    for o in ops[1:]:
        r = np.kron(r, o)
    return r

def pauli_weight(label):
    return sum(1 for c in label if c in ('X', 'Y'))

def all_pauli_strings(N):
    """Generate all 4^N Pauli strings with labels."""
    paulis = ['I', 'X', 'Y', 'Z']
    strings = []
    for idx in range(4**N):
        chars = []
        rem = idx
        for q in range(N):
            chars.append(paulis[rem % 4])
            rem //= 4
        strings.append(''.join(reversed(chars)))
    return strings

# Pauli letter product, result letter only (the phase does not change the
# XY-weight, which is all this step reads).
_LETTER_PRODUCT = {
    ('I', 'I'): 'I', ('I', 'X'): 'X', ('I', 'Y'): 'Y', ('I', 'Z'): 'Z',
    ('X', 'I'): 'X', ('Y', 'I'): 'Y', ('Z', 'I'): 'Z',
    ('X', 'X'): 'I', ('Y', 'Y'): 'I', ('Z', 'Z'): 'I',
    ('X', 'Y'): 'Z', ('Y', 'X'): 'Z',
    ('Y', 'Z'): 'X', ('Z', 'Y'): 'X',
    ('Z', 'X'): 'Y', ('X', 'Z'): 'Y',
}


def string_product(a, b):
    return ''.join(_LETTER_PRODUCT[(x, y)] for x, y in zip(a, b))


def anticommute(a, b):
    """Two Pauli strings anticommute iff they differ, both non-I, at an odd
    number of positions."""
    n = sum(1 for x, y in zip(a, b) if x != 'I' and y != 'I' and x != y)
    return n % 2 == 1


coupling_checks = {}

for N in [4, 5, 6]:
    labels = all_pauli_strings(N)
    weights = np.array([pauli_weight(l) for l in labels])

    # Which weight sectors does [H, .] connect? Two Pauli strings either
    # commute or anticommute, and when they anticommute [A, B] = 2AB is a
    # SINGLE Pauli string. So the whole coupling matrix is exact string
    # algebra over ALL 4^N strings: no eigensolver, no sampling window.
    # (It used to be built from the first 20 strings of each weight, in and
    # out, which made the matrix a function of the enumeration order: N=4 and
    # N=5 printed the identical matrix.)
    log(f"N={N}: Hamiltonian coupling between weight sectors "
        f"(exact, all {4**N} Pauli strings)")
    coupling = np.zeros((N + 1, N + 1))
    bond_terms = [(''.join(P if q in (i, i + 1) else 'I' for q in range(N)))
                  for i in range(N - 1) for P in ('X', 'Y', 'Z')]

    for si, lab in enumerate(labels):
        outs = set()
        for term in bond_terms:
            if anticommute(term, lab):
                outs.add(string_product(term, lab))
        for o in outs:
            coupling[weights[si], pauli_weight(o)] += 1

    # Normalize
    log(f"  Coupling matrix (nonzero elements between sectors):")
    log(f"  {'':5s}" + ''.join(f"{'w='+str(w):>6s}" for w in range(N + 1)))
    for w_in in range(N + 1):
        row = f"  w={w_in:1d}  "
        for w_out in range(N + 1):
            val = int(coupling[w_in, w_out])
            row += f"{val:6d}" if val > 0 else "     ."
            row = row  # just for formatting
        log(row.rstrip())

    # Key observation: does [H, .] only couple w ↔ w±2?
    off_by_2 = sum(coupling[w, w2] for w in range(N+1) for w2 in range(N+1)
                   if abs(w - w2) == 2)
    diagonal = sum(coupling[w, w] for w in range(N+1))
    odd = sum(coupling[w, w2] for w in range(N+1) for w2 in range(N+1)
              if abs(w - w2) % 2 == 1)
    off_by_other = coupling.sum() - off_by_2 - diagonal
    log(f"\n  Coupling summary: Δw=0 (diagonal): {diagonal:.0f}, "
        f"Δw=±2: {off_by_2:.0f}, |Δw| odd: {odd:.0f}, "
        f"|Δw| even and >2: {off_by_other - odd:.0f}")
    # The old headline, "[H,.] couples w to w±2 only", counts the diagonal as
    # if it were not a coupling: Δw = 0 is subtracted out before "other" is
    # formed, so it can never register as an exception, and it is the LARGER
    # channel. What is actually conserved is the PARITY of the XY-weight.
    log(f"  [H, .] changes the XY-weight by an EVEN amount only: "
        f"{'yes' if odd < 1 else 'NO'}")
    log(f"  [H, .] couples w to w±2 ONLY (no diagonal): "
        f"{'yes' if diagonal < 1 and off_by_other - odd < 1 else 'NO'}"
        f"{'' if diagonal < 1 else f', the diagonal carries {diagonal:.0f}'}")
    log()
    coupling_checks[N] = (odd, diagonal, off_by_other - odd)

# ─────────────────────────────────────────────
# Step 3: Gouy phase analog
# ─────────────────────────────────────────────

log("=" * 75)
log("STEP 3: GOUY PHASE ANALOG")
log("=" * 75)
log()

log("Dispersion: ω_m = 4J(1 - cos(πm/N)), m = 1..N-1")
log("A Gouy phase counted from the waist is φ·arctan(m/m_R), two parameters. The mode index is no")
log("axis of travel, so the sum is counted from either end; and a parabola through 0, with two")
log("parameters as well, says what an R² is worth here.")
log()


def r2(fit, data):
    return 1 - np.sum((data - fit)**2) / np.sum((data - np.mean(data))**2)


def best_arctan(phase):
    """(R², m_R) of the best φ·arctan(m/m_R)"""
    m = np.arange(1, len(phase) + 1)
    shapes = ((np.arctan(m / s), s) for s in np.geomspace(0.05, 1e4, 4000))
    return max((r2((f @ phase) / (f @ f) * f, phase), s) for f, s in shapes)


def best_parabola(phase):
    """R² of the best a·m + b·m²"""
    m = np.arange(1, len(phase) + 1, dtype=float)
    A = np.stack([m, m**2], axis=1)
    return r2(A @ np.linalg.lstsq(A, phase, rcond=None)[0], phase)


gouy_checks = {}

for N in range(3, 8):
    m_vals = np.arange(1, N)
    omega = 4 * J * (1 - np.cos(np.pi * m_vals / N))

    # Cumulative phase
    cum_phase = np.cumsum(omega)
    half_N = (N - 1) // 2

    # Phase at midpoint
    phase_mid = cum_phase[half_N] if half_N < len(cum_phase) else 0
    phase_total = cum_phase[-1]

    log(f"N={N}: ω = [{', '.join(f'{w:.3f}' for w in omega)}]")
    log(f"  Cumulative phase: [{', '.join(f'{p:.3f}' for p in cum_phase)}]")
    log(f"  Phase at midpoint (m={half_N+1}): {phase_mid:.4f}")
    log(f"  Total phase: {phase_total:.4f}")
    log(f"  Ratio mid/total: {phase_mid/phase_total:.4f}" if phase_total > 0 else "")
    wins = []
    for end, steps in (("slow", omega), ("fast", omega[::-1])):
        phase = np.cumsum(steps)
        (r2_arctan, m_R), r2_parabola = best_arctan(phase), best_parabola(phase)
        wins.append(r2_arctan > r2_parabola)
        log(f"  from the {end} end: arctan R² = {r2_arctan:.4f} (m_R = {m_R:.4g}), parabola R² = {r2_parabola:.4f}")
    if N > 3:                         # at N = 3 two values stand against two parameters
        gouy_checks[N] = any(wins)
    log()

# ─────────────────────────────────────────────
# Step 4: Optical figures of merit
# ─────────────────────────────────────────────

log("=" * 75)
log("STEP 4: OPTICAL FIGURES OF MERIT")
log("=" * 75)
log()

log(f"{'N':>3s} {'NA':>8s} {'b/L':>8s} {'M²_ctr':>8s} {'w':>8s} {'z_R':>8s} {'FSR_var':>8s} {'parity':>8s}")
log("-" * 70)

for N in range(3, 8):
    d_real, d_total = load_degeneracy(N)
    mid = N // 2

    # Numerical Aperture: ratio center/edge
    NA = d_total[mid] / d_total[0] if d_total[0] > 0 else 0

    # Confocal parameter: b = 2*z_R, ratio b/L where L = N
    bp = beam_params.get(N, {})
    z_R = bp.get('z_R', 0)
    b_over_L = 2 * z_R / N if N > 0 else 0

    # Beam quality M²: ratio d_total/d_real at center
    M2 = d_total[mid] / d_real[mid] if d_real[mid] > 0 else 0

    # Beam waist
    w = bp.get('w', 0)

    # Free Spectral Range variability
    m_vals = np.arange(1, N)
    omega = 4 * J * (1 - np.cos(np.pi * m_vals / N))
    if len(omega) > 1:
        fsr = np.diff(omega)
        fsr_cv = np.std(fsr) / np.mean(fsr) if np.mean(fsr) > 0 else 0
    else:
        fsr_cv = 0

    parity = "even" if N % 2 == 0 else "odd"

    log(f"{N:3d} {NA:8.1f} {b_over_L:8.3f} {M2:8.1f} {w:8.3f} {z_R:8.3f} {fsr_cv:8.3f} {parity:>8s}")

log()

# ─────────────────────────────────────────────
# Step 5: Even/Odd as confocal/defocal
# ─────────────────────────────────────────────

log("=" * 75)
log("STEP 5: EVEN/ODD AS CONFOCAL/DEFOCAL")
log("=" * 75)
log()

for N in range(3, 8):
    d_real, d_total = load_degeneracy(N)
    bp = beam_params.get(N, {})
    center_fit = bp.get('center', N/2)
    defocus = abs(center_fit - round(center_fit))
    # a center halfway between two grid points has both as nearest
    nearest_grid = " and ".join(str(g) for g in sorted({round(center_fit - 1e-6), round(center_fit + 1e-6)}))

    parity = "even" if N % 2 == 0 else "odd"

    # Grid fraction
    on_grid = sum(d_total)
    total = 4**N
    grid_frac = on_grid / total

    log(f"N={N} ({parity}): fit center = {center_fit:.3f}, nearest grid = {nearest_grid}, "
        f"defocus = {defocus:.4f}, grid fraction = {grid_frac*100:.1f}%")

log()

# Correlation: defocus vs grid fraction
defoci = []
grid_fracs = []
for N in range(3, 8):
    bp = beam_params.get(N, {})
    center_fit = bp.get('center', N/2)
    defocus = abs(center_fit - round(center_fit))
    defoci.append(defocus)

    d_real, d_total = load_degeneracy(N)
    grid_fracs.append(sum(d_total) / 4**N)

if len(defoci) > 2:
    corr = np.corrcoef(defoci, grid_fracs)[0, 1]
    log(f"Correlation (defocus vs grid fraction): r = {corr:.4f}")
    log(f"Negative r means: smaller defocus → higher grid fraction (confocal = better focus)")
log()

# ─────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────

log("=" * 75)
log("SUMMARY: HOW GOOD IS THE FABRY-PEROT ANALOGY?")
log("=" * 75)
log()

# Count which analogies work
checks = []

# 1. Beam profile: Gaussian?
avg_r2 = np.mean([beam_params[N]['r2_g'] for N in range(3, 8)])
checks.append(("Gaussian beam profile", avg_r2 > 0.8, f"avg R² = {avg_r2:.3f}"))

# 2. Coupling is w ↔ w±2 (like nearest-neighbor in a cavity)
_odd_free = all(v[0] < 1 for v in coupling_checks.values())
_ns_c = sorted(coupling_checks)
checks.append(("[H,.] changes XY-weight by an even amount only", _odd_free,
               f"exact over all Pauli strings, N={_ns_c}"))
_diag_free = all(v[1] < 1 and v[2] < 1 for v in coupling_checks.values())
checks.append(("[H,.] couples Δw = ±2 only (no diagonal)", _diag_free,
               "diagonal: " + ", ".join(f"N={n}: {coupling_checks[n][1]:.0f}" for n in _ns_c)))

# 3. Gouy phase
checks.append(("Gouy phase (arctan profile)", all(gouy_checks.values()),
               "N where an arctan beats a parabola, from either end: "
               f"{[n for n, ok in gouy_checks.items() if ok]} of {sorted(gouy_checks)}"))

# 4. Even = confocal
even_fracs = [sum(load_degeneracy(N)[1]) / 4**N for N in [4, 6]]
odd_fracs = [sum(load_degeneracy(N)[1]) / 4**N for N in [3, 5, 7]]
even_gt_odd = min(even_fracs) > max(odd_fracs)
checks.append(("Even N = confocal (higher grid fraction)", even_gt_odd,
               f"even min={min(even_fracs)*100:.1f}% > odd max={max(odd_fracs)*100:.1f}%"))

# 5. NA increases with N
NAs = [load_degeneracy(N)[1][N//2] / load_degeneracy(N)[1][0] for N in range(4, 8, 2)]
NA_increasing = all(NAs[i] < NAs[i+1] for i in range(len(NAs)-1)) if len(NAs) > 1 else False
checks.append(("NA increases with N (even)", NA_increasing, f"NAs = {[f'{na:.1f}' for na in NAs]}"))

n_pass = sum(1 for _, ok, _ in checks if ok)
log(f"Analogy scorecard: {n_pass}/{len(checks)} checks pass\n")
for name, ok, detail in checks:
    log(f"  {'✓' if ok else '✗'} {name}: {detail}")

log()
# A fraction, not a count: the threshold used to be "4 or more" when there
# were five checks, so adding a check silently lowered the bar.
_frac = n_pass / len(checks)
if _frac >= 0.8:
    log("RESULT: Strong quantitative analogy. The chain IS an optical cavity.")
elif _frac >= 0.5:
    log("RESULT: Partial analogy. Some optical quantities map correctly.")
else:
    log("RESULT: Metaphor only. No quantitative Fabry-Perot structure.")

# Save
out_path = RESULTS_DIR / "optical_cavity_analysis.txt"
with open(out_path, 'w', encoding='utf-8') as f:
    f.write('\n'.join(out))
print(f"\n>>> Results saved to: {out_path}")
