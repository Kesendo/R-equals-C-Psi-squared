"""The sacrifice-zone formula against the V-shaped profile: what the ratio of the two peaks depends on.

The page: experiments/gamma/RESONANT_RETURN.md, Test 8. A Heisenberg chain of N qubits starts in |+>^N under
Z-dephasing with a rate per site. The figure of merit is the peak of the Sum-MI, the mutual information of the
neighbour pairs added up, in bits. The formula puts the sum N * 0.05 of the rates on one edge site and eps on the
others; the baseline is a V-shaped profile, 0.05 at the centre and 0.01 more per step outward.

Conventions, those of compute/RCPsiSquared.Propagate: H = sum over bonds of XX + YY + ZZ (Pauli matrices, J = 1),
d(rho)/dt = -i[H, rho] + sum_k gamma_k (Z_k rho Z_k - rho), site 0 the leftmost factor.

Two ways to evolve, on the same generator:
  rk4     the Runge-Kutta step 0.05 of Propagate's `profile` mode, read every 0.5 up to t = 20. Its peaks, rounded
          to six digits, must be the values stored from that mode.
  taylor  the series of exp(dt L), summed until no entry of rho changes. Read every 0.05 up to t = 20, then every
          0.0005 around the highest value: the "fine" peak.

What it prints:
  1  the generator against simulations/framework and the one-bond commutator, both exact
  2  the peaks on the 0.5 grid and fine, and the ratios, for N = 5, 7, 9
  3  the V-shape at the formula's sum of rates, brought there in two ways; another hand-designed profile of that sum
  4  the V-shape with other steps, and the square law of its peak
  5  N = 7: the box of the Differential Evolution run of simulations/resonant_return_v4_global.py and points in it;
     shifts of rate away from the formula's edge, N = 7 and N = 5

Run from the repository root:
  python simulations/gamma/sacrifice_zone_ratio.py          all of it; writes simulations/results/sacrifice_zone_ratio.txt
  python simulations/gamma/sacrifice_zone_ratio.py 5 7      these N only, prints, writes nothing (N = 9 is the slow one)
  python simulations/gamma/sacrifice_zone_ratio.py de       replays that Differential Evolution run and runs it again with
                                                            its box opened; writes simulations/results/sacrifice_zone_ratio_de.txt
                                                            (its last run allows 300 generations and takes hours)
"""
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "simulations" / "results"
BASE, TMAX = 0.05, 20.0

# Stored from Propagate's `profile` mode (RK4 step 0.05, read every 0.5), six digits:
# V-shape N = 5 and 7 in simulations/results/formula_scaling.txt, N = 9 in experiments/gamma/RESONANT_RETURN.md;
# formula eps = 0.001 at N = 7 and 9 in simulations/results/breathing_bridge_test.txt.
STORED = {("V", 5): 0.000639, ("V", 7): 0.002412, ("V", 9): 0.004744,
          ("F 0.001", 7): 0.407596, ("F 0.001", 9): 0.619380}
# The three-digit values of formula_scaling.txt, columns eps = 0.001 and "eps -> 0"
STORED3 = {5: (0.219, 0.230), 7: (0.408, 0.434), 9: (0.619, 0.658)}

_lines = []


def out(s=""):
    print(s, flush=True)
    _lines.append(s)


# ---------------------------------------------------------------- generator and read-out
def heisenberg(N):
    d = 1 << N
    rows, cols, vals = [], [], []
    diag = np.zeros(d)
    for k in range(N - 1):
        ba, bb = N - 1 - k, N - 2 - k
        for i in range(d):
            if ((i >> ba) & 1) == ((i >> bb) & 1):
                diag[i] += 1.0
            else:
                diag[i] -= 1.0
                rows.append(i ^ ((1 << ba) | (1 << bb))); cols.append(i); vals.append(2.0)
    return (sp.coo_matrix((vals, (rows, cols)), shape=(d, d)) + sp.diags(diag)).tocsr()


def light(N, g):
    """mask[i, j] = -2 * (sum of the rates of the sites on which i and j differ)."""
    idx = np.arange(1 << N)
    xor = idx[:, None] ^ idx[None, :]
    M = np.zeros((1 << N, 1 << N))
    for k in range(N):
        M -= 2.0 * g[k] * ((xor >> (N - 1 - k)) & 1)
    return M


def rhs(H, M, rho):
    A = H @ rho                                   # rho stays Hermitian, so rho H = (H rho)^dagger
    return -1j * (A - A.conj().T) + M * rho


def _entropy(r):
    p = np.linalg.eigvalsh(r)
    p = p[p > 1e-15]
    return float(-(p * np.log2(p)).sum())


def sum_mi(rho, N):
    total = 0.0
    for k in range(N - 1):
        left, right = 1 << k, 1 << (N - k - 2)
        rab = np.einsum('aibajb->ij', rho.reshape(left, 4, right, left, 4, right))
        t = rab.reshape(2, 2, 2, 2)
        total += _entropy(np.einsum('ikjk->ij', t)) + _entropy(np.einsum('kikj->ij', t)) - _entropy(rab)
    return total


def plus(N):
    return np.full((1 << N, 1 << N), 1.0 / (1 << N), dtype=complex)


def taylor_step(H, M, rho, dt):
    term, acc, k = rho, rho.copy(), 0
    while True:
        k += 1
        term = rhs(H, M, term) * (dt / k)
        new = acc + term
        if k > 4 and np.array_equal(new, acc):
            return acc
        acc = new


def rk4_step(H, M, rho, dt):
    k1 = rhs(H, M, rho)
    k2 = rhs(H, M, rho + 0.5 * dt * k1)
    k3 = rhs(H, M, rho + 0.5 * dt * k2)
    k4 = rhs(H, M, rho + dt * k3)
    return rho + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def curve(N, g, dt, step, tmax=TMAX):
    H, M, rho = heisenberg(N), light(N, g), plus(N)
    ys = [sum_mi(rho, N)]
    for _ in range(int(round(tmax / dt))):
        rho = step(H, M, rho, dt)
        ys.append(sum_mi(rho, N))
    return np.array(ys)


def rk4_half(N, g, dt=0.05):
    """Peak on the 0.5 grid and its time, as Propagate's `profile` mode reads it."""
    ys = curve(N, g, dt, rk4_step)[::int(round(0.5 / dt))]
    i = int(np.argmax(ys))
    return float(ys[i]), 0.5 * i


def fine_peak(N, g):
    """Taylor: every 0.05 on [0, 20], then every 0.0005 within 0.05 of the highest value."""
    ys = curve(N, g, 0.05, taylor_step)
    i = int(np.argmax(ys))
    half = float(ys[::10].max())
    H, M, rho = heisenberg(N), light(N, g), plus(N)
    for _ in range(max(i - 1, 0)):
        rho = taylor_step(H, M, rho, 0.05)
    t, best, tbest = max(i - 1, 0) * 0.05, -1.0, 0.0
    for _ in range(201):
        v = sum_mi(rho, N)
        if v > best:
            best, tbest = v, t
        rho = taylor_step(H, M, rho, 0.0005)
        t += 0.0005
    return best, tbest, half


# ---------------------------------------------------------------- profiles
def v_shape(N, step=0.01):
    c = (N - 1) // 2
    return [BASE + step * abs(k - c) for k in range(N)]


def formula(N, eps, total=None):
    total = N * BASE if total is None else total
    return [total - (N - 1) * eps] + [eps] * (N - 1)


def v_scaled(N):
    v = v_shape(N)
    return [x * (N * BASE) / sum(v) for x in v]


def v_shifted(N):
    v = v_shape(N)
    return [x - (sum(v) - N * BASE) / N for x in v]


GRADIENT = [0.03, 0.04, 0.05, 0.06, 0.07]      # Alice's "Gradient" symbol in GAMMA_AS_SIGNAL.md, Test 3; sum 0.25


def _job(args):
    N, name, g = args
    pk, t, half = fine_peak(N, g)
    rk, trk = rk4_half(N, g)
    return N, name, {"sum": sum(g), "rk4": rk, "t_rk4": trk, "half": half, "fine": pk, "t_fine": t}


# ---------------------------------------------------------------- 1
def section_1():
    out("1. The generator, twice, and the one bond")
    sys.path.insert(0, str(ROOT / "simulations"))
    import framework as fw
    N, g = 5, [0.07, 0.013, 0.05, 0.029, 0.11]           # unequal and not mirror-symmetric: sees the site order
    L_fw = fw.lindbladian_z_dephasing(fw.ChainSystem(N=N, gamma_0=BASE, J=1.0).H, g)
    d = 1 << N
    H = heisenberg(N).toarray()
    L_here = -1j * (np.kron(H, np.eye(d)) - np.kron(np.eye(d), H.T)) + np.diag(light(N, g).reshape(-1))
    diff = float(np.max(np.abs(L_fw - L_here)))
    out(f"   framework's lindbladian_z_dephasing against this file's H and mask, N = 5, rates {g}:")
    out(f"   largest entry of the difference = {diff!r}")
    assert diff == 0.0, diff
    swapped = -1j * (np.kron(H, np.eye(d)) - np.kron(np.eye(d), H.T)) + np.diag(light(N, g[::-1]).reshape(-1))
    assert np.max(np.abs(L_fw - swapped)) > 0.0       # the comparison can fail: the same rates in reversed site order
    X = np.array([[0, 1], [1, 0]], dtype=complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0 + 0j, -1.0])
    I2 = np.eye(2)
    bond = np.kron(X, X) + np.kron(Y, Y) + np.kron(Z, Z)
    comm = lambda A, B: A @ B - B @ A
    drive = 2j * (np.kron(Y, Z) - np.kron(Z, Y))
    assert np.array_equal(comm(bond, np.kron(X, I2)), drive)
    assert np.array_equal(comm(bond, np.kron(I2, X)), -drive)
    assert np.array_equal(comm(bond, np.kron(X, X)), np.zeros((4, 4)))
    out("   [XX + YY + ZZ, x_a X_a + x_b X_b] = 2i (x_a - x_b)(Y_a Z_b - Z_a Y_b), and [XX + YY + ZZ, X_a X_b] = 0: exact")
    out()


# ---------------------------------------------------------------- 2 and 3
def sections_2_3(Ns, pool):
    jobs = []
    for N in Ns:
        for name, g in (("V", v_shape(N)), ("F 0.001", formula(N, 0.001)), ("F 0.0001", formula(N, 0.0001)),
                        ("F 0", formula(N, 0.0)), ("V scaled", v_scaled(N)), ("V shifted", v_shifted(N)),
                        ("F 0.0001 at V's sum", formula(N, 0.0001, total=sum(v_shape(N))))):
            jobs.append((N, name, g))
    if 5 in Ns:
        jobs.append((5, "gradient", GRADIENT))
    R = {(N, name): r for N, name, r in pool.map(_job, sorted(jobs, key=lambda j: -j[0]), chunksize=1)}

    out("2. Peaks of the Sum-MI on [0, 20]: read every 0.5 (RK4 step 0.05, the `profile` mode), and fine (Taylor)")
    out(f"   {'N':>2} {'profile':20} {'sum':>5} {'every 0.5':>10} {'at t':>5} {'fine':>10} {'at t':>7} {'fine/0.5':>9}")
    for N in Ns:
        for name in ("V", "F 0.001", "F 0.0001", "F 0"):
            r = R[(N, name)]
            out(f"   {N:2d} {name:20} {r['sum']:5.2f} {r['rk4']:10.6f} {r['t_rk4']:5.1f} {r['fine']:10.6f} {r['t_fine']:7.4f} {r['fine']/r['rk4']:9.4f}")
            if (name, N) in STORED:
                assert round(r["rk4"], 6) == STORED[(name, N)], (name, N, r["rk4"])
        lo, hi = STORED3[N]
        assert round(R[(N, "F 0.001")]["rk4"], 3) == lo, (N, R[(N, "F 0.001")]["rk4"])
        which = [e for e in ("F 0.0001", "F 0") if round(R[(N, e)]["rk4"], 3) == hi]
        assert len(which) == 1, (N, hi, which)
        out(f"      of eps = 0.0001 and eps = 0, the stored 'eps -> 0' value {hi} at N = {N} is matched by: {', '.join(which)}")
    out("   the values stored from the `profile` mode are met in every stored digit: six digits for V at N = 5, 7, 9 and")
    out("   for F 0.001 at N = 7, 9; three digits for F 0.001 at N = 5 and for the 'eps -> 0' values")
    out()
    out("   Ratio formula / V-shape, both read the same way")
    out(f"   {'N':>2} {'eps':>7} {'every 0.5':>10} {'fine':>8}")
    for N in Ns:
        for name in ("F 0.001", "F 0.0001", "F 0"):
            f, v = R[(N, name)], R[(N, "V")]
            out(f"   {N:2d} {name[2:]:>7} {f['rk4']/v['rk4']:10.1f} {f['fine']/v['fine']:8.1f}")
    out()
    out("3. The same sum of rates on both sides (formula at eps = 0.0001)")
    out("   V scaled: the V-shape multiplied down to N * 0.05.  V shifted: its steps of 0.01 kept, every rate lowered.")
    out("   F at V's sum: the formula with the V-shape's sum on its edge, against the V-shape as it is.")
    out(f"   {'N':>2} {'sum of V':>8} {'V scaled, 0.5':>14} {'fine':>7} {'V shifted, 0.5':>15} {'fine':>7} {'F at V sum, 0.5':>16} {'fine':>7} {'shifted/scaled':>15} {'(sum V/sum F)^2':>16}")
    for N in Ns:
        f, a, b, fv, v = R[(N, "F 0.0001")], R[(N, "V scaled")], R[(N, "V shifted")], R[(N, "F 0.0001 at V's sum")], R[(N, "V")]
        out(f"   {N:2d} {v['sum']:8.2f} {f['rk4']/a['rk4']:14.1f} {f['fine']/a['fine']:7.1f} {f['rk4']/b['rk4']:15.1f} {f['fine']/b['fine']:7.1f}"
            f" {fv['rk4']/v['rk4']:16.1f} {fv['fine']/v['fine']:7.1f} {b['fine']/a['fine']:15.4f} {(v['sum']/(N*BASE))**2:16.4f}")
    if 5 in Ns:
        gr, f, v = R[(5, "gradient")], R[(5, "F 0.0001")], R[(5, "V")]
        out(f"   Another hand-designed profile, N = 5: the gradient {GRADIENT} of experiments/gamma/GAMMA_AS_SIGNAL.md, sum {gr['sum']:.2f}")
        out(f"      its peak: every 0.5 {gr['rk4']:.6f}, fine {gr['fine']:.6f} at t = {gr['t_fine']:.4f};"
            f" over the V-shape {gr['rk4']/v['rk4']:.1f}, {gr['fine']/v['fine']:.1f};"
            f" the formula over it {f['rk4']/gr['rk4']:.1f}, {f['fine']/gr['fine']:.1f}")
    out()
    return R


# ---------------------------------------------------------------- 4
def _step_job(args):
    N, step = args
    g = v_shape(N, step)
    pk, t, half = fine_peak(N, g)
    return N, step, sum(g), half, pk


def _law_job(s):
    dev = np.array(v_shape(5)) - np.mean(v_shape(5))
    pk, t, _half = fine_peak(5, (BASE + s * dev).tolist())
    return s, pk, t


def section_4(Ns, R, pool):
    out("4. The V-shape with another step (centre 0.05), formula at eps = 0.0001 and N * 0.05; all columns Taylor")
    out(f"   {'N':>2} {'step':>6} {'sum':>5} {'V every 0.5':>12} {'V fine':>10} {'ratio, 0.5':>11} {'ratio, fine':>12}")
    Ns4 = [N for N in Ns if N <= 7]
    for N, step, total, half, pk in pool.map(_step_job, [(N, s) for N in Ns4 for s in (0.005, 0.01, 0.02, 0.04)]):
        f = R[(N, "F 0.0001")]
        out(f"   {N:2d} {step:6.3f} {total:5.2f} {half:12.6f} {pk:10.6f} {f['half']/half:11.1f} {f['fine']/pk:12.1f}")
    out()
    out("   The square law, N = 5: mean 0.05, the V-shape's deviations [0.008, -0.002, -0.012, -0.002, 0.008] times s")
    out(f"   {'s':>9} {'fine peak':>13} {'at t':>7} {'peak / s^2':>13}")
    rows = pool.map(_law_job, [2.0 ** -k for k in range(-2, 7)])
    q = [pk / s ** 2 for s, pk, t in rows]
    for (s, pk, t), x in zip(rows, q):
        out(f"   {s:9.6f} {pk:13.6e} {t:7.4f} {x:13.6e}")
    gaps = [abs(a - b) for a, b in zip(q, q[1:])]
    out("   change of peak / s^2 from one row to the next: " + ", ".join(f"{x:.1e}" for x in gaps))
    # A term linear in the deviations would make peak / s^2 grow like 1 / s: the changes would double row by row.
    assert all(b < a for a, b in zip(gaps, gaps[1:])), gaps
    uniform = curve(5, [BASE] * 5, 0.05, taylor_step)
    out(f"   the same rate 0.05 on every site: largest Sum-MI on the curve = {uniform.max():.1e}")
    out()


# ---------------------------------------------------------------- 5 and the DE replay
class Objective:
    """The figure of merit of resonant_return_v4_global.py: the `profile` mode's peak on the 0.5 grid, with the
    rates passed and the value read back in six decimals, as that script's text pipe does."""

    def __init__(self, N):
        self.N, self.H, self.rho0 = N, heisenberg(N), plus(N)
        idx = np.arange(1 << N)
        xor = idx[:, None] ^ idx[None, :]
        self.bits = [-2.0 * ((xor >> (N - 1 - k)) & 1) for k in range(N)]

    def __call__(self, g, pipe=True):
        if pipe:
            g = [float(f"{x:.6f}") for x in g]
        M = sum(gk * B for gk, B in zip(g, self.bits))
        rho, best = self.rho0.copy(), 0.0
        for s in range(1, 401):
            rho = rk4_step(self.H, M, rho, 0.05)
            if s % 10 == 0:
                best = max(best, sum_mi(rho, self.N))
        return float(f"{best:.6f}") if pipe else best


def section_5():
    N, total = 7, 7 * BASE
    f = Objective(N)
    out("5. N = 7, sum of rates 0.35. The Differential Evolution run (simulations/resonant_return_v4_global.py):")
    out("   rates of sites 0..5 searched in [0.005, 0.20], rate of site 6 = 0.35 - the others,")
    out("   and any rate below 0.001 or above 0.30 returns a penalty. Peaks read every 0.5 (RK4 step 0.05).")

    def show(name, g):
        assert abs(sum(g) - total) < 1e-9, (name, sum(g))
        v = f(g, pipe=False)
        out(f"   {v:.6f}  {name:44}  {[round(float(x), 6) for x in g]}")
        return v

    show("the run's end profile (4 decimals), scaled to 0.35", [x * total / 0.3501 for x in (0.0087, 0.0115, 0.0075, 0.0075, 0.0065, 0.0296, 0.2788)])
    point = [0.005] * 5 + [0.025, 0.30]
    base = show("inside the box: five on the floor, 0.025, 0.30", point)
    moves = []
    for j in range(5):
        g = list(point); g[5] -= 0.001; g[j] += 0.001; moves.append(f(g, pipe=False) - base)
    for j in range(6):
        g = list(point); g[6] -= 0.001; g[j] += 0.001; moves.append(f(g, pipe=False) - base)
    out("      every move of 0.001 the box allows from there (site 5 to sites 0..4, site 6 to sites 0..5) changes it by:")
    out("      " + ", ".join(f"{x:+.6f}" for x in moves))
    assert all(x < 0 for x in moves), moves
    for eps in (0.05 / 6, 0.005, 0.001, 0.0001, 0.0):
        g0 = formula(N, eps)[::-1]                 # the edge on site 6, the one site the box lets reach 0.30
        inside = "inside the box" if max(g0) <= 0.30 + 1e-12 and min(g0) >= 0.005 else "outside the box"
        v = show(f"formula, eps = {eps:.6g} ({inside})", g0)
        if eps == 0.001:
            moves = []
            for j in range(N - 1):
                g = list(g0); g[N - 1] -= 0.001; g[j] += 0.001; moves.append(f(g, pipe=False) - v)
            out("      0.001 moved from the edge to site 0..5 changes it by: " + ", ".join(f"{x:+.6f}" for x in moves))
            assert all(x < 0 for x in moves), moves
    f5 = Objective(5)
    g0 = formula(5, 0.001)[::-1]
    v = f5(g0, pipe=False)
    moves = []
    for j in range(4):
        g = list(g0); g[4] -= 0.001; g[j] += 0.001; moves.append(f5(g, pipe=False) - v)
    out(f"   N = 5, sum 0.25: formula, eps = 0.001: {v:.6f}; 0.001 moved from the edge to site 0..3 changes it by: "
        + ", ".join(f"{x:+.6f}" for x in moves))
    assert all(x < 0 for x in moves), moves
    out()


def de_run(label, bounds, lo, hi, maxiter):
    from scipy.optimize import differential_evolution
    N = 7
    f = Objective(N)
    state = {"n": 0, "pen": 0, "best": 0.0, "g": None}

    def objective(x):
        state["n"] += 1
        g = [BASE + x[k] for k in range(N - 1)] + [BASE - float(np.sum(x))]
        if any(v < lo or v > hi for v in g):
            state["pen"] += 1
            return 1.0
        mi = f(g)
        if mi > state["best"]:
            state["best"], state["g"] = mi, [float(f"{v:.6f}") for v in g]
        return -mi

    t0 = time.time()
    res = differential_evolution(objective, bounds, strategy='best1bin', maxiter=maxiter, popsize=15, tol=1e-6,
                                 mutation=(0.5, 1.5), recombination=0.8, seed=42, disp=False, init='sobol')
    out(f"   {label}")
    out(f"      generations allowed {maxiter}, evaluations {state['n']} (of them penalties {state['pen']}), {res.message}")
    out(f"      best {state['best']:.6f} at {state['g']}   [{time.time() - t0:.0f} s]")
    return state


def de_mode():
    out("The Differential Evolution run of simulations/resonant_return_v4_global.py on this file's copy of its figure of merit")
    out("(best1bin, popsize 15, tol 1e-6, mutation (0.5, 1.5), recombination 0.8, seed 42, init sobol, N = 7, sum 0.35)")
    s = de_run("as committed: six rates in [0.005, 0.20], penalty below 0.001 or above 0.30", [(-0.045, 0.15)] * 6, 0.001, 0.30, 30)
    # simulations/results/resonant_return_v4_global.txt: "Evals: 3975", "Best found SumMI: 0.240436", and the profile
    assert s["n"] == 3975 and s["best"] == 0.240436, s
    assert [round(x, 4) for x in s["g"]] == [0.0087, 0.0115, 0.0075, 0.0075, 0.0065, 0.0296, 0.2788], s["g"]
    out("      the committed run, in its number of evaluations, its best value and its profile")
    de_run("floor 0.001 for the six free rates, no penalty above 0.30", [(-0.049, 0.15)] * 6, 0.001, float("inf"), 30)
    de_run("the same, ten times the generations", [(-0.049, 0.15)] * 6, 0.001, float("inf"), 300)
    f = Objective(7)
    out(f"   the formula at the same floor, eps = 0.001: {f(formula(7, 0.001)):.6f}")


if __name__ == "__main__":
    if sys.platform == "win32":
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    t0 = time.time()
    if sys.argv[1:] == ["de"]:
        de_mode()
        (RESULTS / "sacrifice_zone_ratio_de.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")
    else:
        Ns = [int(a) for a in sys.argv[1:]] or [5, 7, 9]
        out("Sacrifice-zone formula against the V-shaped profile: peak Sum-MI (bits), Heisenberg chain, |+>^N, Z-dephasing")
        out()
        section_1()
        with Pool(min(8, os.cpu_count() or 1)) as pool:
            R = sections_2_3(Ns, pool)
            section_4(Ns, R, pool)
        if 7 in Ns:
            section_5()
        if not sys.argv[1:]:
            (RESULTS / "sacrifice_zone_ratio.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")
    print(f"[{time.time() - t0:.0f} s]")
