#!/usr/bin/env python3
"""ptf_final_canvas.py: what a rescaling of time can follow on a painter's canvas, and what it cannot
(hypotheses/PERSPECTIVAL_TIME_FIELD.md, experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md).

Uniform XY chain, J = 1, light γ₀ = 0.05 on every seat and there from the first moment, curves compared
on 0 <= t <= 20. α_i is the best rescaling of the unperturbed curve of seat i, sought over the whole
range 1/10 <= α <= 4 with that curve run to t = 80; where the best α lies at an end of that range
no sum is printed. "First order" is the slope of Σ ln α_i at zero change, by a finite step and without a fit.
"Taken" is the share of the squared change that the rescaling removes, all seats together.

  1. the finished canvas: with the excitation number conserved every seat's purity ends at
     ½(1 + (1 - 2⟨n⟩/N)²), whatever Z field is added and whatever bond is changed, as long as none is cut; a
     field along X or Y moves the end to ½;
  2. fields on one seat and the bond beside them, for starts that end above ½ and at ½;
  3. the letters X, Y, Z and the pair letters beside the purity, the purity's own two parts, and the starts whose
     lit part closes at first order;
  4. Dicke states, their mixtures and superpositions;
  5. a start on one seat, bonds changed by more than a tenth, the end bond in other light, and the first orders
     at every bond for three to nine seats;
  6. what two turns settle about a field without any fit, an X field at other lengths, and a coherence an
     X field carries into what one seat sees.

Prints and gates; about a minute. A number as argument runs that part alone.
"""
import sys
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb, gcd

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

GAMMA, WINDOW, LONG, STEP = 0.05, 20, 80, 0.1
LOW, HIGH = 0.1, 4.0
PAULI = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}


def word(N, letters):
    return reduce(np.kron, [PAULI[letters.get(i, "I")] for i in range(N)]).astype(complex)


def bond(N, b):
    return (word(N, {b: "X", b + 1: "X"}) + word(N, {b: "Y", b + 1: "Y"})) / 2


def chain(N):
    return sum(bond(N, b) for b in range(N - 1))


def unit(v):
    return v / np.linalg.norm(v)


def mode(N, k):
    v = np.zeros(2 ** N)
    v[[1 << (N - 1 - i) for i in range(N)]] = np.sin(np.pi * k * np.arange(1, N + 1) / (N + 1))
    return unit(v)


def dicke(N, n):
    return unit(np.array([float(bin(x).count("1") == n) for x in range(2 ** N)]))


def pure(*parts):
    v = unit(sum(parts))
    return np.outer(v, v.conj())


def run(H, rho, window, gamma=GAMMA, dt=0.05):
    """States on the grid of STEP over the window: half a step of H, a step of the light, half a step of H."""
    d = len(H)
    x = np.arange(d)
    apart = np.array([bin(k).count("1") for k in range(d)])[x[:, None] ^ x[None, :]]
    E, V = np.linalg.eigh(H)
    half = (V * np.exp(-1j * E * dt / 2)) @ V.conj().T
    light = np.exp(-2 * gamma * dt * apart)
    for k in range(int(round(window / dt)) + 1):
        if k % int(round(STEP / dt)) == 0:
            yield rho
        rho = half @ ((half @ rho @ half.conj().T) * light) @ half.conj().T


def bloch(rho):
    """(x, y, z) of every seat."""
    N = int(np.log2(len(rho)))
    x, out = np.arange(2 ** N), []
    for i in range(N):
        bit = 1 << (N - 1 - i)
        empty = x[x & bit == 0]
        c = rho[empty, empty | bit].sum()
        out.append((2 * c.real, -2 * c.imag, 2 * rho[empty, empty].sum().real - 1))
    return np.array(out)


def purity(rho):
    return (1 + (bloch(rho) ** 2).sum(1)) / 2


def pair_purity(rho):
    N = int(np.log2(len(rho)))
    T, out = rho.reshape((2,) * (2 * N)), []
    for i, j in combinations(range(N), 2):
        ket = list(range(N))
        bra = [k + N if k in (i, j) else k for k in ket]
        r = np.einsum(T, ket + bra, [i, j, i + N, j + N])
        out.append(np.vdot(r, r).real)
    return np.array(out)


def curves(H, rho, window, read=purity, **how):
    return np.array([read(r) for r in run(H, rho, window, **how)])


def moving(base):
    return np.ptp(base[:int(WINDOW / STEP) + 1], axis=0) > 1e-9


def rescaling(base, new):
    """Best α of every curve over the whole range, misfit of every curve, share of the squared change taken."""
    grid, t, alpha, miss = np.arange(len(base)) * STEP, np.arange(len(new)) * STEP, [], []
    tries = np.geomspace(LOW, HIGH, 401)
    for i in range(base.shape[1]):
        curve = CubicSpline(grid, base[:, i])
        off = lambda a: ((curve(np.minimum(a * t, grid[-1])) - new[:, i]) ** 2).mean()
        k = int(np.argmin([off(a) for a in tries]))
        k_in = min(max(k, 1), len(tries) - 2)
        best = minimize_scalar(off, bounds=(tries[k_in - 1], tries[k_in + 1]), method="bounded", options={"xatol": 1e-10})
        alpha.append(best.x)
        miss.append(best.fun)
    change = ((new - base[:len(new)]) ** 2).mean(0)
    return np.array(alpha), np.array(miss) ** 0.5, 1 - sum(miss) / change.sum(), change.max() ** 0.5


def on_edge(alpha):
    return bool((alpha < LOW * 1.3).any() or (alpha > HIGH * 0.97).any())


def first_order(base, up, down, d):
    """Slope of ln α_i at zero change: the change read along t·dP/dt."""
    t = np.arange(len(up)) * STEP
    w = t[:, None] * CubicSpline(np.arange(len(base)) * STEP, base).derivative()(t)
    return ((up - down) / (2 * d) * w).sum(0) / (w ** 2).sum(0)


def slope(H, V, rho, base, d=1e-3, read=purity, **how):
    """First order of the curves that move; the others have no clock."""
    keep = moving(base)
    up, down = (curves(H + s * d * V, rho, WINDOW, read, **how)[:, keep] for s in (1, -1))
    return first_order(base[:, keep], up, down, d)


def told(fit):
    alpha, miss, taken, change = fit
    total = "  no sum (α on the edge)" if on_edge(alpha) else f"{np.log(alpha).sum():+.3f}"
    return f"Σ {total}, α {alpha.min():.2f}..{alpha.max():.2f}, change {change:.4f}, misfit {miss.max():.4f}, taken {taken:.2f}"


def near(a, b, by):
    return bool(np.all(np.abs(np.subtract(a, b)) <= by))


def check_canvas():
    print("1. The finished canvas")
    for N in range(2, 11):                                     # counting only: the even mixture of a sector, one seat of it
        for n in range(N + 1):
            for i in range(N):
                with_i = sum(1 for s in combinations(range(N), n) if i in s) if N < 8 else comb(N - 1, n - 1) if n else 0
                assert Fraction(with_i, comb(N, n)) == Fraction(n, N)
    print("   in the even mixture of a sector of n excitations every seat holds n/N, so 1 - 2⟨n⟩/N is linear in the weights")
    N = 5
    H, counts = chain(N), np.array([bin(x).count("1") for x in range(2 ** N)])
    starts = {"vac+ψ_1": pure(np.eye(2 ** N)[0], mode(N, 1)), "vac+ψ_2": pure(np.eye(2 ** N)[0], mode(N, 2)),
              "vac+S_2": pure(dicke(N, 0), dicke(N, 2)), "S_1": pure(dicke(N, 1)), "S_2": pure(dicke(N, 2)),
              "|+⟩^5": pure(np.ones(2 ** N))}
    for name, rho in starts.items():
        mean = float((rho.diagonal().real * counts).sum())
        end = (1 + (1 - 2 * mean / N) ** 2) / 2
        line = []
        for what, V in (("chain", 0 * H), ("bond 01 + 0.1", 0.1 * bond(N, 0)), ("Z seat 0", 0.1 * word(N, {0: "Z"})),
                        ("X seat 0", 0.1 * word(N, {0: "X"}))):
            P = curves(H + V, rho, 120 if what != "X seat 0" else 600, dt=0.1)
            if what != "X seat 0":                             # the slowest rate is 2γ₀: what is left falls at least as fast
                left = [np.abs(P[int(t / STEP)] - end).max() * np.exp(2 * GAMMA * t) for t in (40, 80, 120)]
                assert max(left) < 1
            else:
                assert near(P[-1], 0.5, 2e-4)
            line.append(f"{what}: {P[200].min():.3f}..{P[200].max():.3f} at t = 20, {P[-1].mean():.4f}")
        print(f"   {name:9s} ⟨n⟩ = {mean:.1f}, end {end:.4f};  " + ";  ".join(line))
    N, d = 4, 16                                               # the ends themselves, without running there
    H, one, counts = chain(N), np.eye(d), np.array([bin(x).count("1") for x in range(d)])
    light = sum(np.kron(Z, Z) for Z in (word(N, {i: "Z"}) for i in range(N))) - N * np.eye(d * d)
    hop2 = sum(word(N, {b: "X", b + 1: "Y"}) + word(N, {b: "Y", b + 1: "X"}) for b in range(N - 1)) / 2
    keeps = {f"bond {b}{b + 1} + 0.1": 0.1 * bond(N, b) for b in range(N - 1)} | {"bond 01 - 1.9": -1.9 * bond(N, 0)}
    keeps |= {f"Z seat {s}, 5": 5 * word(N, {s: "Z"}) for s in range(N)}
    halves = {f"{P} seat {s}, 0.1": 0.1 * word(N, {s: P}) for P in "XY" for s in range(N)} | {"XY+YX": 0.1 * hop2}
    for what, V in (keeps | halves | {"bond 01 cut": -bond(N, 0)}).items():
        K = H + V
        _, size, rows = np.linalg.svd(-1j * (np.kron(K, one) - np.kron(one, K.T)) + GAMMA * light)
        rest = rows[size < 1e-9].conj()                        # Hermitian jumps: what rests is what is left at the end
        far = 0
        for rho in (pure(one[0], mode(N, 1)), pure(one[0], mode(N, 2)), pure(dicke(N, 1)), pure(one[0], one[5]), pure(np.ones(d))):
            mean = (rho.diagonal().real * counts).sum()
            end = purity((rest.T @ (rest.conj() @ rho.reshape(-1))).reshape(d, d))
            far = max(far, np.abs(end - (0.5 if what in halves else (1 + (1 - 2 * mean / N) ** 2) / 2)).max())
        assert len(rest) == (2 if what == "XY+YX" else 1 if what in halves else 8 if "cut" in what else N + 1)
        assert far > 0.02 if "cut" in what else far < 1e-9
    print(f"   4 seats, ends read off what rests: {len(keeps)} changes keep ½(1 + (1 - 2⟨n⟩/N)²), {len(halves)} end at ½, a cut bond does neither")


def check_fields():
    print("\n2. One field of strength ε on one seat, and a bond changed by ε")
    N = 7
    H, vac = chain(N), np.eye(2 ** N)[0]
    V = {"bond 01": bond(N, 0), "Z seat 0": word(N, {0: "Z"}), "Z seat 1": word(N, {1: "Z"}), "Z seat 2": word(N, {2: "Z"}),
         "Z seat 3": word(N, {3: "Z"}), "X seat 0": word(N, {0: "X"}), "X seat 3": word(N, {3: "X"}), "Y seat 0": word(N, {0: "Y"})}
    got = {}
    for name, rho, which in (("vac+ψ_1", pure(vac, mode(N, 1)), list(V)),
                             ("|+⟩^7", pure(np.ones(2 ** N)), ["bond 01", "Z seat 0", "Z seat 3", "X seat 0", "X seat 3", "Y seat 0"]),
                             ("S_3+S_4", pure(dicke(N, 3), dicke(N, 4)), ["bond 01", "X seat 0", "X seat 3"])):
        base = curves(H, rho, LONG, dt=0.1)
        for what in which:
            fits = {e: rescaling(base, curves(H + e * V[what], rho, WINDOW, dt=0.1)) for e in (-0.1, -0.05, 0.05, 0.1)}
            first = slope(H, V[what], rho, base, dt=0.1).sum() if what[0] in "bZ" else None
            got[name, what] = fits, first
            print(f"   {name:8s} {what:9s}" + (f" first order {first:+.2f}" if first is not None else " " * 18))
            for e, fit in fits.items():
                end = curves(H + e * V[what], rho, WINDOW, dt=0.1)[-1].mean()
                print(f"        ε = {e:+.2f}: {told(fit)}, mean purity at t = 20 {end:.3f} (chain {base[200].mean():.3f})")
    psi, plus = (lambda w: got["vac+ψ_1", w]), (lambda w: got["|+⟩^7", w])
    sums = lambda row: [np.log(row[0][e][0]).sum() for e in (-0.1, 0.1)]
    taken = lambda row: [row[0][e][2] for e in (-0.1, 0.1)]
    assert near(sums(psi("bond 01")), (-0.004, 0.048), 2e-3) and near(taken(psi("bond 01")), (0.48, 0.51), 0.01)
    assert near(sums(psi("Z seat 0")), (0.055, -0.062), 2e-3) and near(taken(psi("Z seat 0")), (0.38, 0.31), 0.01)
    assert near([psi(f"Z seat {s}")[1] for s in range(4)], (-0.64, -1.20, 0.52, 2.63), 0.02)
    assert near(sums(psi("Z seat 1")), (0.179, -0.009), 2e-3) and near(sums(psi("Z seat 2")), (0.370, 0.053), 2e-3)
    assert near(sums(psi("Z seat 3"))[1], 0.241, 2e-3) and on_edge(psi("Z seat 3")[0][-0.1][0])
    assert near(taken(psi("Z seat 3")), (0.43, 0.18), 0.01) and near(taken(psi("X seat 3")), (0.19, 0.25), 0.01)
    for w in ("X seat 0", "Y seat 0"):                         # no rescaling follows: nine tenths are left
        assert max(taken(psi(w))) < 0.13 and max(max(f[3] for f in psi(w)[0].values()), 0) > 0.07
    assert max(taken(psi("X seat 3"))) < 0.27
    assert all(abs(s) < 0.06 for w in ("X seat 0", "X seat 3", "Y seat 0", "Z seat 0", "Z seat 3") for s in sums(plus(w)))
    assert near(sums(plus("bond 01")), (-0.130, 0.128), 2e-3)
    half = got["S_3+S_4", "X seat 3"]
    assert near(sums(half), (0.81, -0.69), 0.02) and near(sums(got["S_3+S_4", "bond 01"]), (-0.140, 0.164), 3e-3)
    N = 5
    H, vac = chain(N), np.eye(2 ** N)[0]
    hop2 = sum(word(N, {b: "X", b + 1: "Y"}) + word(N, {b: "Y", b + 1: "X"}) for b in range(N - 1)) / 2
    for name, rho in (("vac+ψ_1", pure(vac, mode(N, 1))), ("|+⟩^5", pure(np.ones(2 ** N)))):
        base = curves(H, rho, LONG)
        for what, W in (("X seat 0", word(N, {0: "X"})), ("(XY+YX)/2 on every bond", hop2)):
            for e in (0.01, 0.1):
                fit = rescaling(base, curves(H + e * W, rho, WINDOW))
                print(f"   5 seats, {name}, {what}, ε = {e}: {told(fit)}")
                assert abs(np.log(fit[0]).sum()) < 0.12 if name[0] == "|" else near(fit[2], 0.385 if e < 0.1 else 0.19, 0.01 if e < 0.1 else 0.08)
    print("   vac+ψ_1, first order for a Z field at seat 0 and at the middle seat, by the light γ₀:")
    for N in (5, 6):
        H, rho = chain(N), pure(np.eye(2 ** N)[0], mode(N, 1))
        for s in (0, N // 2):
            row, part = [], []
            for g in (0.0125, 0.025, 0.05, 0.1, 0.2):
                base = curves(H, rho, WINDOW, gamma=g)
                up, down = (curves(H + d * word(N, {s: "Z"}), rho, WINDOW, gamma=g) for d in (1e-3, -1e-3))
                f, change = first_order(base, up, down, 1e-3), (up - down) / 2e-3
                t = np.arange(len(up)) * STEP
                left = change - f * t[:, None] * CubicSpline(t, base).derivative()(t)
                row.append(f.sum())
                part.append(1 - (left ** 2).sum() / (change ** 2).sum())
            print(f"     {N} seats, seat {s}: " + "  ".join(f"{v:+.2f} (taken {p:.2f})" for v, p in zip(row, part)))
            assert 0.18 < min(part) and max(part) < 0.5
            if N == 5 and s == 0:
                by_seat = slope(H, word(N, {0: "Z"}), rho, curves(H, rho, WINDOW))
                print("       seat by seat at γ₀ = 0.05:", np.round(by_seat, 2))
            if s == 0:
                assert near(row, (-0.69, -0.58, -0.59, -0.61, -0.53) if N == 5 else (-0.72, -0.62, -0.75, -0.94, -0.97), 0.02)
            else:
                assert near(row, (1.99, 1.78, 1.94, 2.13, 2.49) if N == 5 else (1.59, 1.31, 1.55, 2.16, 2.62), 0.01)
    N = 6
    H, rho = chain(N), pure(np.eye(2 ** N)[0], mode(N, 1))
    base = curves(H, rho, LONG)
    print("   6 seats, a strong Z field on seat 0, and the chain with the first bond cut instead:")
    size = {}
    for what, K, dt in [(f"ε = {e}", H + e * word(N, {0: "Z"}), 0.0125) for e in (0.1, 1, 8, 30)] + [("cut", H - bond(N, 0), 0.05)]:
        new = curves(K, rho, WINDOW, dt=dt)
        size[what] = new
        print(f"     {what:8s}: rms change {((new - base[:len(new)]) ** 2).mean() ** 0.5:.4f};  {told(rescaling(base, new))}")
    away = [np.abs(size[w] - size["cut"]).max() for w in ("ε = 8", "ε = 30")]
    print(f"     largest distance from the cut chain's curves: {away[0]:.4f} at ε = 8, {away[1]:.4f} at ε = 30")
    assert away[1] < away[0] / 2 and away[1] < 0.003


def one_excitation(N, v, b, d, window, dt=0.02, gamma=GAMMA):
    """ρ on |vac⟩ and the N one-excitation states, start (|vac⟩ + v)/√2, bond b changed by d."""
    J = np.ones(N - 1)
    J[b] += d
    H = np.zeros((N + 1, N + 1))
    H[range(1, N), range(2, N + 1)] = H[range(2, N + 1), range(1, N)] = J
    E, V = np.linalg.eigh(H)
    half = (V * np.exp(-1j * E * dt / 2)) @ V.T
    apart = np.full((N + 1, N + 1), 4.0)
    apart[0] = apart[:, 0] = 2.0
    light = np.exp(-gamma * dt * (apart - np.diag(np.diag(apart))))
    f = np.r_[1, v] / 2 ** 0.5
    rho, out = np.outer(f, f).astype(complex), []
    for k in range(int(round(window / dt)) + 1):
        if k % int(round(STEP / dt)) == 0:
            out.append(rho)
        rho = half @ ((half @ rho @ half.conj().T) * light) @ half.conj().T
    return np.array(out)


def letters(R):
    """Every one-seat and two-seat letter of such a state, and the purity with its two parts."""
    N = R.shape[1] - 1
    n, c = np.einsum("tii->ti", R)[:, 1:].real, R[:, 1:, 0]
    pairs = list(combinations(range(N), 2))
    r, z = np.array([R[:, i + 1, j + 1] for i, j in pairs]).T, 1 - 2 * n
    return {"P": (1 + z ** 2 + 4 * np.abs(c) ** 2) / 2, "½z²": z ** 2 / 2, "½(x²+y²)": 2 * np.abs(c) ** 2, "X": 2 * c.real,
            "Y": 2 * c.imag, "Z": z, "XX, YY": 2 * r.real, "XY, −YX": 2 * r.imag,
            "ZZ": np.array([1 - 2 * n[:, i] - 2 * n[:, j] for i, j in pairs]).T}


def sine(N, k):
    return unit(np.sin(np.pi * k * np.arange(1, N + 1) / (N + 1)))


def check_letters():
    print("\n3. Letter by letter, seven seats, δJ = -0.1 and +0.1 at the end bond, start vac+ψ_k")
    N, got = 7, {}
    for k in (1, 2, 3):
        at = lambda d, window=WINDOW: letters(one_excitation(N, sine(N, k), 0, d, window))
        base, up, down, new = at(0, LONG), at(1e-3), at(-1e-3), {d: at(d) for d in (-0.1, 0.1)}
        for name in base:
            keep = moving(base[name])
            first = first_order(base[name], up[name], down[name], 1e-3)[keep]
            fits = [rescaling(base[name][:, keep], new[d][name][:, keep]) for d in (-0.1, 0.1)]
            got[k, name] = first, fits
            print(f"   ψ_{k} {name:9s} {keep.sum():2d} curves, first order {first.sum():+7.2f} ({first.mean():+.2f} a curve); "
                  + ";  ".join("no sum" if on_edge(f[0]) else f"{np.log(f[0]).sum():+.3f} ({f[0].min():.3f}..{f[0].max():.3f})" for f in fits)
                  + f";  taken {fits[0][2]:.2f}, {fits[1][2]:.2f}")
    sums = lambda name: [np.log(f[0]).sum() for f in got[1, name][1]]
    firsts = {name: got[1, name][0].sum() for name in ("P", "X", "Y", "Z", "½z²", "½(x²+y²)", "XX, YY")}
    print("   first orders:", {k: round(float(v), 2) for k, v in firsts.items()})
    assert near(sums("P"), (-0.004, 0.048), 2e-3) and near(sums("X"), (-0.045, 0.058), 2e-3) and near(sums("Y"), sums("X"), 1e-2)
    for k in (1, 2):                                           # the painters of x and y share one hurry: the energy of ψ_k
        energy = lambda d: np.linalg.eigvalsh(np.diag([1 + d] + [1] * (N - 2), 1) + np.diag([1 + d] + [1] * (N - 2), -1))[-k]
        for d, f in zip((-0.1, 0.1), got[k, "X"][1]):
            hurry = energy(d) / energy(0)
            print(f"   ψ_{k}, δJ = {d:+.1f}: its energy changes by the factor {hurry:.4f}, the α of the X curves lie at {f[0].min():.4f}..{f[0].max():.4f}")
            assert f[0].min() < hurry < f[0].max() and np.ptp(f[0]) < 0.2 * abs(hurry - 1)
    assert near([got[1, n][0].sum() for n in ("XX, YY", "XY, −YX", "ZZ")], (-4.60, 7.91, 13.78), 0.01)
    assert [len(got[1, n][0]) for n in ("XX, YY", "XY, −YX", "ZZ")] == [21, 12, 21]
    still, woken = (letters(one_excitation(N, sine(N, 1), 0, d, WINDOW))["XY, −YX"] for d in (0, 0.1))
    even = [p for p, (i, j) in enumerate(combinations(range(N), 2)) if (j - i) % 2 == 0]
    print(f"   ψ_1, X_iY_j at the {len(even)} pairs an even distance apart: {np.abs(still[:, even]).max():.0e} without the change, up to {np.abs(woken[:, even]).max():.4f} with it")
    assert len(even) == 9 and np.abs(still[:, even]).max() < 1e-12 and np.abs(woken[:, even]).max(0).min() > 0.004
    assert near([firsts[n] for n in ("P", "X", "Z", "½z²", "½(x²+y²)")], (0.97, 0.51, 6.17, 6.14, -2.58), 0.02)
    base, new = (letters(one_excitation(N, sine(N, 1), 0, d, WINDOW)) for d in (0, 0.1))
    share = [((new[name] - base[name]) ** 2).mean(0) ** 0.5 for name in ("½z²", "½(x²+y²)")]
    print("   ψ_1, δJ = +0.1, rms change of a seat's purity by its dark part", np.round(share[0], 4), "and its lit part", np.round(share[1], 4))
    assert 1.8 < (share[0] / share[1]).min() and (share[0] / share[1]).max() < 2.6  # about twice through z, at every seat
    alone = lambda d, window=WINDOW: (1 + (2 * letters(one_excitation(N, sine(N, 1), 0, d, window))["Z"] - 1) ** 2) / 2
    base = alone(0, LONG)                                      # ψ_1 without the vacuum: twice the excitation, no lit part
    first = first_order(base, alone(1e-3), alone(-1e-3), 1e-3).sum()
    sums = [np.log(rescaling(base, alone(d))[0]).sum() for d in (-0.02, 0.02)]
    print(f"   ψ_1 without the vacuum: first order {first:+.2f}, δJ = -0.02, +0.02: {sums[0]:+.3f}, {sums[1]:+.3f}")
    assert near(first, 6.09, 0.02) and near(sums, (-0.118, 0.129), 2e-3)
    print("   the lit part alone, seats at a node of ψ_k left out: first order of its sum by bond, light γ₀ = 0.05 and 0.2")
    lit = lambda N, k, b, g: (lambda at, keep: first_order(at(0)[:, keep], at(1e-3)[:, keep], at(-1e-3)[:, keep], 1e-3).sum())(
        lambda d: letters(one_excitation(N, sine(N, k), b, d, WINDOW, gamma=g))["½(x²+y²)"], [i for i in range(N) if k * (i + 1) % (N + 1)])
    for N, k in ((5, 1), (5, 2), (5, 3), (7, 1), (7, 2), (7, 3), (7, 4), (8, 3), (9, 2), (9, 5)):
        row = [[lit(N, k, b, g) for b in range(N // 2)] for g in (GAMMA, 0.2)]
        print(f"     {N} seats, ψ_{k}:", *(np.round(r, 3) + 0.0 for r in row))
        closes = (N + 1) // gcd(k, N + 1) in (2, 3, 4)         # the distance between the places where ψ_k is zero
        assert np.abs(row).max() < 1e-5 if closes else np.abs(row).max() > 0.3
    for N in range(2, 25):                                     # the sum over the seats of ψ_m / ψ_k, for every m but k and its partner
        angle = np.pi * np.arange(1, N + 1) / (N + 1)
        for k in range(1, N + 1):
            free = [i for i in range(N) if k * (i + 1) % (N + 1)]
            rest = [abs((np.sin(m * angle[free]) / np.sin(k * angle[free])).sum()) for m in range(1, N + 1) if m not in (k, N + 1 - k)]
            closes = (N + 1) // gcd(k, N + 1) in (2, 3, 4)
            assert max(rest, default=0) < 1e-9 if closes else max(rest) > 0.5


def check_dicke():
    print("\n4. Dicke states, end bond first")
    table = {}
    for N in (3, 4, 5, 6):
        H = chain(N)
        for n in range(1, N // 2 + 1):
            rho = pure(dicke(N, n))
            base = curves(H, rho, LONG if N == 5 else WINDOW)
            if not moving(base).any():
                assert np.abs(base - 0.5).max() < 1e-12 and 2 * n == N
                print(f"   {N} seats, S_{n}: every purity stays ½, there is no time to rescale")
                continue
            by_bond = [slope(H, bond(N, b), rho, base) for b in range(N - 1)]
            table[N, n] = [s.sum() for s in by_bond]
            assert near(table[N, n], table[N, n][::-1], 1e-6)
            print(f"   {N} seats, S_{n}: first order by bond", np.round(table[N, n], 3), " end bond by seat", np.round(by_bond[0], 2))
    assert near(table[5, 1][:2], (0.841, 1.630), 2e-3) and near(table[5, 2][:2], (2.003, 0.488), 2e-3)
    N = 5
    H, V, S = chain(N), bond(N, 0), [dicke(N, n) for n in range(N + 1)]
    for n in (1, 2):
        base = curves(H, pure(S[n]), LONG)
        fits = [rescaling(base, curves(H + d * V, pure(S[n]), WINDOW)) for d in (-0.1, -0.01, 0.01, 0.1)]
        print(f"   5 seats, S_{n}, δJ = -0.1, -0.01, 0.01, 0.1: " + "  ".join(f"{np.log(f[0]).sum():+.4f}" for f in fits))
        assert near((np.log(fits[2][0]).sum() - np.log(fits[1][0]).sum()) / 0.02, table[5, n][0], 5e-3)
    print("   5 seats, two sectors n, m: first order of the mixture, of the superposition, of their seat pairs")
    for n, m in combinations(range(N + 1), 2):
        row = []
        for read in (purity, pair_purity):
            for rho in ((pure(S[n]) + pure(S[m])) / 2, pure(S[n], S[m])):
                base = curves(H, rho, WINDOW, read)
                row.append(slope(H, V, rho, base, read=read).sum() if moving(base).any() else None)
        show = lambda v: " no clock" if v is None else f"{v:+9.3f}"
        print(f"     ({n},{m})  one seat {show(row[0])} {show(row[1])}    two seats {show(row[2])} {show(row[3])}")
        if m - n >= 2:                                         # one seat cannot see the coherence at all
            for K in (H, H + 0.1 * V):
                assert np.abs(curves(K, (pure(S[n]) + pure(S[m])) / 2, WINDOW) - curves(K, pure(S[n], S[m]), WINDOW)).max() < 1e-12
        table["pair", n, m] = row
    assert near(table["pair", 0, 1][:2], (0.837, 0.808), 2e-3) and near(table["pair", 1, 2][:2], (2.241, 1.579), 2e-3)
    assert table["pair", 2, 3][0] is None and near(table["pair", 2, 3][1], 1.320, 2e-3)
    assert near(table["pair", 0, 2], (2.016, 2.016, 3.363, 3.303), 2e-3)
    half = [slope(H, V, rho, curves(H, rho, WINDOW)).sum() for rho in (pure(S[1]), (pure(S[1]) + np.eye(2 ** N) / 2 ** N) / 2)]
    print(f"   S_1, and S_1 thinned with as much of the even mixture of everything: {half[0]:+.6f}, {half[1]:+.6f}")
    assert near(half[0], half[1], 1e-9)                        # a bilinear form would have fallen to a quarter


def check_far():
    print("\n5. A start on one seat, and larger changes of the end bond, seven seats")
    N = 7
    for name, v in (("vac+ψ_1", sine(N, 1)), ("vac+|1_3⟩", np.eye(N)[3])):
        base = letters(one_excitation(N, v, 0, 0, LONG))["P"]
        for d in (-0.5, -0.1, 0.1, 0.15, 0.24, 0.25, 0.3, 0.5, 0.6, 1.0, 1.5):
            fit = rescaling(base, letters(one_excitation(N, v, 0, d, WINDOW))["P"])
            print(f"   {name:10s} bond 01 = {1 + d:.1f}: {told(fit)}  α", np.round(fit[0], 2))
            if name[-1] != "1" and abs(d) == 0.1:
                assert near(np.log(fit[0]).sum(), 0.098 if d > 0 else -0.096, 2e-3) and near(fit[2], 0.36, 0.05)
            if name[-1] == "1" and d in (-0.5, 0.5):
                assert near(np.log(fit[0]).sum(), 0.339 if d < 0 else -0.334, 3e-3)
    for b in (0, 1, 2):
        v = np.eye(N)[3]
        base = letters(one_excitation(N, v, b, 0, LONG))["P"]
        fits = [rescaling(base, letters(one_excitation(N, v, b, d, WINDOW))["P"]) for d in (-0.1, 0.1)]
        print(f"   vac+|1_3⟩  bond {b}, δJ = -0.1, +0.1: " + "  ".join(f"{np.log(f[0]).sum():+.3f} taken {f[2]:.2f}" for f in fits))
    print("   the end bond changed by -0.1, +0.1 in other light γ₀: Σ ln α and share taken, and the first order")
    for k in (1, 2, 3):
        for g in (0.0125, 0.025, 0.05, 0.1, 0.2):
            read = lambda d, T: letters(one_excitation(N, sine(N, k), 0, d, T, gamma=g))["P"]
            base = read(0, LONG)
            fits = [rescaling(base, read(d, WINDOW)) for d in (-0.1, 0.1)]
            sums, first = [np.log(f[0]).sum() for f in fits], first_order(base, read(1e-3, WINDOW), read(-1e-3, WINDOW), 1e-3).sum()
            print(f"     ψ_{k}, γ₀ = {g:<6}: " + "  ".join(f"{s:+.3f} ({f[2]:.2f})" for s, f in zip(sums, fits)) + f"   {first:+.2f}")
            if g == 0.05:                                      # all six bonds stronger together: every painter runs ahead
                every = lambda d: letters(one_excitation(N, sine(N, k), slice(None), d, WINDOW))["P"]
                more, less = (rescaling(base, every(d))[0] for d in (0.1, -0.1))
                print(f"       all six bonds by +0.1, -0.1: {np.log(more).sum():+.3f}, {np.log(less).sum():+.3f}; α {more.min():.3f}..{more.max():.3f}")
                assert near(np.log(more).sum(), (0.235, 0.188, 0.209)[k - 1], 2e-3) and more.min() > 1 > less.max()
            if g in (0.05, 0.1):
                want = {(1, 0.05): (-0.004, 0.048), (1, 0.1): (-0.157, 0.142), (2, 0.05): (0.041, 0.001), (2, 0.1): (0.041, 0.005),
                        (3, 0.05): (0.050, 0.002), (3, 0.1): (-0.044, 0.050)}[k, g]
                assert near(sums, want, 2e-3)
    sums = {}
    for g in (0.015, 0.02, 0.03, 0.035, 0.04, 0.06):
        read = lambda d, T: letters(one_excitation(N, sine(N, 1), 0, d, T, gamma=g))["P"]
        sums[g] = [np.log(rescaling(read(0, LONG), read(d, WINDOW))[0]).sum() for d in (-0.1, 0.1)]
        assert np.abs(sums[g]).max() < 0.0605 if g < 0.05 else np.abs(sums[g]).max() > 0.07
    print("     ψ_1 between:", {g: np.round(s, 3).tolist() for g, s in sums.items()})
    jump = {}                                                  # two fits of seat 3 change places here
    for g in (0.0125, 0.0128):
        read = lambda d, T: letters(one_excitation(N, sine(N, 1), 0, d, T, gamma=g))["P"]
        jump[g] = rescaling(read(0, LONG), read(0.1, WINDOW))[0]
        print(f"     ψ_1, δJ = +0.1, γ₀ = {g}: α_3 = {jump[g][3]:.3f}, sum {np.log(jump[g]).sum():+.3f}")
    assert near([jump[0.0125][3], jump[0.0128][3]], (0.773, 0.958), 3e-3) and np.abs(np.delete(jump[0.0125] - jump[0.0128], 3)).max() < 0.01
    for g, most in ((0.05, 0.17), (0.2, 0.47)):
        nodes = [first_order(*(letters(one_excitation(N, sine(N, k), b, d, WINDOW, gamma=g))["P"] for d in (0, 1e-3, -1e-3)), 1e-3)[s]
                 for b in range(3) for k, s in ((2, 3), (4, 1), (4, 3), (4, 5))]
        print(f"     at the nodes of ψ_2 and ψ_4, γ₀ = {g}: ln α_i per unit of δJ is at most {np.abs(nodes).max():.2f}")
        assert near(np.abs(nodes).max(), most, 0.01)
    print("   first order of the sum at every bond, end bond first")
    for n in range(3, 10):
        table = np.array([[first_order(*(letters(one_excitation(n, sine(n, k), b, d, WINDOW))["P"] for d in (0, 1e-3, -1e-3)), 1e-3).sum()
                           for b in range(n // 2)] for k in range(1, (n + 1) // 2 + 1)])
        print(f"     {n} seats: " + "   ".join(f"ψ_{k + 1} {np.round(r, 2) + 0.0}" for k, r in enumerate(table)))
        assert n != 4 or np.abs(table[0] - table[1]).max() < 1e-6
        gap = table[-1, 0] - table[:-1, 0].max()               # the pair nearest energy 0 against the best of the others
        assert abs(gap) < 1e-6 if n == 4 else gap < -0.2 if n == 5 else gap > 0.3
        if n == 7:
            assert near(table[:, 1], (1.36, 0.64, -0.24, -1.02), 0.01)


def check_turns():
    print("\n6. Two turns, other lengths, and a coherence that an X field carries in")
    N, e = 5, 0.1
    H, vac = chain(N), np.eye(2 ** N)[0]
    apart = lambda f, g, a, b: np.abs(curves(H + e * f, a, WINDOW) - curves(H - e * g, b, WINDOW)).max()
    print("   flipping every spin: purities under +ε and -ε, largest difference")
    for name, rho in (("|+⟩^5", pure(np.ones(2 ** N))), ("S_2+S_3", pure(dicke(N, 2), dicke(N, 3)))):
        for s in (0, 2):
            row = {P: apart(word(N, {s: P}), word(N, {s: P}), rho, rho) for P in "XYZ"}
            print(f"     {name:8s} seat {s}: " + "  ".join(f"{P} {v:.1e}" for P, v in row.items()))
            assert row["Y"] < 1e-12 and row["Z"] < 1e-12 and row["X"] > 1e-3
            for V in (bond(N, 0), word(N, {s: "X"})):          # y and z stay zero on every canvas
                assert np.abs(curves(H + e * V, rho, WINDOW, bloch)[:, :, 1:]).max() < 1e-12
    print("   Z on every second seat: ψ_k under a Z field +ε against ψ_{N+1-k} under -ε, and under +ε")
    Z, first = word(N, {0: "Z"}), []
    for k in range(1, N + 1):
        one, two = pure(vac, mode(N, k)), pure(vac, mode(N, N + 1 - k))
        gap, same = apart(Z, Z, one, two), apart(Z, -Z, one, two)
        first.append(slope(H, Z, one, curves(H, one, WINDOW)).sum())
        print(f"     k = {k}: {gap:.1e}, {same:.1e}; first order of the sum {first[-1]:+.3f}")
        assert gap < 1e-12 and (same > 1e-2 or 2 * k == N + 1)
    assert near(first, (-0.589, 0.346, 0, -0.346, 0.589), 2e-3)
    print("   the same Z field on every seat is a turn about Z: the field on one seat against the opposite field on the others")
    fields, rng = [word(N, {s: "Z"}) for s in range(N)], np.random.default_rng(1)
    for name, rho in (("vac+ψ_1", pure(vac, mode(N, 1))), ("any start", pure(rng.normal(size=2 ** N) + 1j * rng.normal(size=2 ** N)))):
        rest = sum(fields[1:])
        gap, other = apart(Z, rest, rho, rho), apart(Z, -rest, rho, rho)
        print(f"     {name}: {gap:.1e}; against the same field on the others {other:.1e}")
        assert gap < 1e-12 and other > 1e-3
    places = np.array([slope(H, F, pure(vac, mode(N, 1)), curves(H, pure(vac, mode(N, 1)), WINDOW)) for F in fields])
    print("     first order of the sum, field on seat 0 to 4:", np.round(places.sum(1), 3), f"; each painter's five answers add up to at most {np.abs(places.sum(0)).max():.1e}")
    assert near(places.sum(1), (-0.589, -0.381, 1.940, -0.381, -0.589), 2e-3) and np.abs(places.sum(0)).max() < 1e-4
    lam = {}
    for d in (-0.02, 0.02):                                    # the whole generator at four seats
        K, x = chain(4) + d * word(4, {0: "Z"}), np.arange(16)
        apart_by = np.array([bin(k).count("1") for k in range(16)])[x[:, None] ^ x[None, :]]
        lam[d] = np.linalg.eigvals(-1j * (np.kron(K, np.eye(16)) - np.kron(np.eye(16), K.T)) - 2 * GAMMA * np.diag(apart_by.ravel()))
    far = lambda a, b: np.abs(a[:, None] - b[None, :]).min(1).max()
    print(f"   4 seats, Z field of 0.02 on seat 0: the spectrum misses its own mirror image by {far(-lam[0.02] - 8 * GAMMA, lam[0.02]):.4f},"
          f" and the spectrum under -0.02 by {far(lam[0.02], lam[-0.02]):.1e}")
    assert near(far(-lam[0.02] - 8 * GAMMA, lam[0.02]), 0.04, 1e-6) and far(lam[0.02], lam[-0.02]) < 1e-9
    print("   vac+ψ_1, a field or the bond changed by ε = -0.1, +0.1: taken, and the fall of the mean purity at t = 20")
    for n in (3, 4, 5, 6, 7):
        K, rho = chain(n), pure(np.eye(2 ** n)[0], mode(n, 1))
        base = curves(K, rho, LONG, dt=0.1)
        for what, V in [("bond 01", bond(n, 0))] + [(f"X seat {s}", word(n, {s: "X"})) for s in range((n + 1) // 2)]:
            new = [curves(K + d * V, rho, WINDOW, dt=0.1) for d in (-e, e)]
            fits, fall = [rescaling(base, c) for c in new], [(base[len(c) - 1] - c[-1]).mean() for c in new]
            print(f"     {n} seats, {what}: taken {fits[0][2]:.2f}, {fits[1][2]:.2f}; fall {fall[0]:.3f}, {fall[1]:.3f}")
            if what == "X seat 0":
                assert near([fits[1][2], fall[1]], {3: (0.17, 0.181), 4: (0.38, 0.048), 5: (0.12, 0.142), 6: (0.27, 0.049), 7: (0.11, 0.100)}[n], 0.01)
        tilt = K + 0.25 * sum(word(n, {s: "Z"}) for s in range(n))  # the same energy for every excitation
        still, moved = (curves(tilt + d * word(n, {0: "X"}), rho, WINDOW, dt=0.1) for d in (0, e))
        print(f"     {n} seats, X seat 0 beside a Z field of 0.25 on every seat: fall {(still[-1] - moved[-1]).mean():.3f}")
        assert np.abs(still - base[:len(still)]).max() < 1e-9
        assert near((still[-1] - moved[-1]).mean(), {3: 0.057, 4: 0.135, 5: 0.052, 6: 0.112, 7: 0.050}[n], 2e-3)
    n, weak = 7, 0.01
    K, rho = chain(n), pure(np.eye(2 ** n)[0], mode(n, 1))
    ends = [curves(K + d * word(n, {0: "X"}), rho, WINDOW, dt=0.1)[-1].mean() for d in (0, -weak, weak)]
    print(f"   7 seats, X seat 0, ε = -0.01, +0.01: mean purity at t = 20 moved by {ends[1] - ends[0]:+.4f}, {ends[2] - ends[0]:+.4f}")
    assert max(abs(x - ends[0]) for x in ends) < 0.002
    print("   7 seats, starts that end at ½ anyway: taken at ε = -0.1, +0.1")
    for name, rho in (("|+⟩^7", pure(np.ones(2 ** n))), ("S_3+S_4", pure(dicke(n, 3), dicke(n, 4)))):
        base, got = curves(K, rho, LONG, dt=0.1), {}
        for what, V in (("bond 01", bond(n, 0)), ("bond 23", bond(n, 2)), ("Z seat 0", word(n, {0: "Z"})), ("X seat 0", word(n, {0: "X"}))):
            got[what] = [rescaling(base, curves(K + d * V, rho, WINDOW, dt=0.1))[2] for d in (-e, e)]
        print(f"     {name}: " + "  ".join(f"{w} {g[0]:.2f}, {g[1]:.2f}" for w, g in got.items()))
        assert max(got["Z seat 0"]) < 0.1 < 0.5 <= min(got["bond 01"]) + 0.005 and (name[0] == "|" or max(got["bond 23"]) < 0.16)
    print("   S_0 with S_2, mixture against superposition at one seat, largest difference of a purity")
    two = (pure(dicke(N, 0)) + pure(dicke(N, 2))) / 2, pure(dicke(N, 0), dicke(N, 2))
    for what, V in (("Z seat 0", Z), ("X seat 0", word(N, {0: "X"}))):
        gap = np.abs(curves(H + e * V, two[0], WINDOW) - curves(H + e * V, two[1], WINDOW)).max()
        print(f"     {what}: {gap:.2e}")
        assert gap < 1e-12 if what[0] == "Z" else near(gap, 0.0055, 2e-4)


if __name__ == "__main__":
    parts = [check_canvas, check_fields, check_letters, check_dicke, check_far, check_turns]
    for part in [parts[int(sys.argv[1]) - 1]] if len(sys.argv) > 1 else parts:
        part()
