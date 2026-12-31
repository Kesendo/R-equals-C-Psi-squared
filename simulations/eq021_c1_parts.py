#!/usr/bin/env python3
"""eq021_c1_parts.py: where c_1 comes from, at first order (review/EQ021_FINDINGS.md).

c_1(b) is the slope at δJ = 0 of Σ_i ln α_i, α_i the least-squares time rescaling of the
purity of site i, for the start (|vac⟩ + |ψ_1⟩)/√2 on the uniform XY chain (J = 1,
γ₀ = 0.05, fit window 0 <= t <= 20 in steps of 0.4, as in c1_veffect_scaling.py).

The purity of site i is 1 - n + n²/2 + |φ|²/2: n its population within the excitation,
φ its amplitude in the coherence with the vacuum. The slope is linear in the change V of
the hopping and linear in the change of the purity, so it splits exactly:
  by what changes: the energies (the diagonal of V in the sine modes) or the eigenvectors
                   (the rest of V);
  by where it is read: the populations n or the coherence φ;
  and the answer of the populations to a common change of all bonds, by the modes that
  carry it: those that only decay (the levelling) or those that also oscillate (the beats).

Derivatives are exact (Fréchet derivative of the matrix exponential), no finite step. Two
finite-step fits check them: the stored procedure, which must give the stored values, and
a fit without interpolation, whose distance from the slope must fall as δJ².
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import interp1d
from scipy.linalg import expm_frechet
from scipy.optimize import minimize_scalar

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

GAMMA, STEP, POINTS = 0.05, 0.4, 51
TIMES = np.arange(POINTS) * STEP
STORED = Path(__file__).parent / "results" / "c1_veffect_scaling" / "c1_vs_N_small.json"


def modes(N):
    j = np.arange(1, N + 1)
    return np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, j) / (N + 1))


def bond(N, b):
    V = np.zeros((N, N))
    V[b, b + 1] = V[b + 1, b] = 1.0
    return V


def hopping(N):
    return sum(bond(N, b) for b in range(N - 1))


def lift(m):
    one = np.eye(len(m))
    return -1j * (np.kron(m, one) - np.kron(one, m.T))


def blocks(h):
    """Generators of the block |1_a⟩⟨1_c| and of the coherence |1_a⟩⟨vac|."""
    N = len(h)
    light = np.diag([0.0 if a == c else -4 * GAMMA for a in range(N) for c in range(N)])
    return lift(h) + light, -1j * h - 2 * GAMMA * np.eye(N)


def slope(N, V):
    """Per-site slope of ln α_i for h -> h + δ·V, as (from the populations, from the coherence)."""
    q = modes(N)[0]
    L, F = blocks(hopping(N))

    def path(A, E, x0):
        U, dU = expm_frechet(A * STEP, E * STEP)
        x, y = [x0], [0 * x0]
        for _ in range(POINTS - 1):
            y.append(U @ y[-1] + dU @ x[-1])
            x.append(U @ x[-1])
        return np.array(x), np.array(y)

    r, dr = path(L, lift(V), np.outer(q, q).reshape(-1).astype(complex))
    f, df = path(F, -1j * V, q.astype(complex))
    diag = np.arange(N) * (N + 1)
    n, ndot = r[:, diag].real, (r @ L.T)[:, diag].real
    w = TIMES[:, None] * ((n - 1) * ndot + (f.conj() * (f @ F.T)).real)
    w = w / (w ** 2).sum(0)
    return ((n - 1) * dr[:, diag].real * w).sum(0), ((f.conj() * df).real * w).sum(0)


def parts(N, V):
    Q = modes(N)
    energies = Q.T @ np.diag(np.diag(Q @ V @ Q.T)) @ Q
    return [slope(N, X) for X in (energies, V - energies)]


def populations(N, J=1.0, times=TIMES):
    """n_i(t) at coupling J, split into the modes that only decay and those that oscillate."""
    q = modes(N)[0]
    w, R = np.linalg.eig(blocks(J * hopping(N))[0])
    A = R[np.arange(N) * (N + 1)] * np.linalg.solve(R, np.outer(q, q).reshape(-1).astype(complex))
    still = np.abs(w.imag) < 1e-6
    E = np.exp(np.outer(times, w))
    return (E[:, still] @ A[:, still].T).real, (E[:, ~still] @ A[:, ~still].T).real


def levelling_and_beats(N, e=1e-5):
    q = modes(N)[0]
    L, _ = blocks(hopping(N))
    level, beat = populations(N)
    n, eps = level + beat, 1e-4
    up, down = (sum(populations(N, times=TIMES + s * eps)) for s in (1, -1))
    rate = (n - 1) * (up - down) / (2 * eps) - 2 * GAMMA * q ** 2 * np.exp(-4 * GAMMA * TIMES)[:, None]
    w = TIMES[:, None] * rate
    w = w / (w ** 2).sum(0)
    plus, minus = populations(N, 1 + e), populations(N, 1 - e)
    return [(((n - 1) * (p - m) / (2 * e)) * w).sum() for p, m in zip(plus, minus)]


def finite(N, V, d, stored_way):
    """Symmetric difference of Σ ln α_i at ±d, by the nonlinear fit."""
    q, diag = modes(N)[0], np.arange(N) * (N + 1)

    def purity(h):
        (wl, Rl), (wf, Rf) = (np.linalg.eig(M) for M in blocks(h))
        A = Rl[diag] * np.linalg.solve(Rl, np.outer(q, q).reshape(-1).astype(complex))
        B = Rf * np.linalg.solve(Rf, q.astype(complex))

        def at(t, i):
            n = (np.exp(np.outer(t, wl)) @ A[i]).real
            return 1 - n + n ** 2 / 2 + np.abs(np.exp(np.outer(t, wf)) @ B[i]) ** 2 / 2
        return at

    base, total = purity(hopping(N)), 0.0
    grid = np.linspace(0.0, 80.0, 201)
    for sign in (1, -1):
        new = purity(hopping(N) + sign * d * V)
        for i in range(N):
            target = new(TIMES, i)
            if stored_way:
                curve, bounds, tol = interp1d(grid, base(grid, i), kind="cubic", bounds_error=False,
                                              fill_value="extrapolate"), (0.1, 10.0), 1e-6
            else:
                curve, bounds, tol = (lambda t, i=i: base(t, i)), (0.9, 1.1), 1e-13
            a = minimize_scalar(lambda a: np.mean((curve(a * TIMES) - target) ** 2), bounds=bounds,
                                method="bounded", options={"xatol": tol}).x
            total += sign * np.log(a)
    return total / (2 * d)


def main():
    stored = json.loads(STORED.read_text(encoding="utf-8"))["step12_psi1_endpoint"]
    print("End bond, start ψ_1 + vac. share = share of the end bond in ψ_1's bond density.")
    print(f"{'N':>2} {'share':>6} | {'energies, n':>11} {'energies, φ':>11} | "
          f"{'vectors, n':>10} {'vectors, φ':>10} | {'c_1':>7} | {'c_1/(0.5·V)':>11}")
    for N in range(2, 13):
        q, V = modes(N)[0], bond(N, 0)
        (en, ef), (vn, vf) = parts(N, V)
        c1 = sum(x.sum() for x in (en, ef, vn, vf))
        dens = 2 * q[:-1] * q[1:]
        print(f"{N:>2} {dens[0] / dens.sum():>6.3f} | {en.sum():>11.4f} {ef.sum():>11.1e} | {vn.sum():>10.4f} "
              f"{vf.sum():>10.4f} | {c1:>7.4f} | {c1 / (0.5 * (1 + np.cos(np.pi / N))):>11.3f}")
        # The change of the energies turns φ by a phase: nothing of it at any single site.
        assert abs(ef).max() < 1e-10
        if N == 3:
            # One bond does turn the eigenvectors, and each end site sees it; in the sum it cancels.
            print("   N=3 site by site: all", np.round(en + ef + vn + vf, 3), " eigenvectors", np.round(vn + vf, 3))
            assert abs(vn + vf).max() > 0.1 and abs(vn.sum()) < 1e-10 and abs(vf.sum()) < 1e-10
        if N > 3:
            assert abs(vf.sum()) > 0.1 and abs(vn.sum()) > 0.1

    print("\nThe slope against finite steps (ψ_1, end bond)")
    for N in range(3, 7):
        s = sum(x.sum() for x in slope(N, bond(N, 0)))
        old, mine = stored[str(N)]["c_1"], finite(N, bond(N, 0), 0.01, True)
        off = [finite(N, bond(N, 0), d, False) - s for d in (0.01, 0.005)]
        print(f"{N:>2} slope {s:.5f}  stored δJ=±0.01 {old:.5f}  the same here {mine:.5f}"
              f"  without interpolation: slope {off[0]:+.5f} at 0.01, {off[1]:+.5f} at 0.005, ratio {off[0] / off[1]:.3f}")
        assert abs(mine - old) < 1e-5
        assert abs(off[0] / off[1] - 4) < 0.05

    print("\nAll bonds changed together (the hopping times a factor): Σ_b c_1(b)")
    for N in range(2, 13):
        n, f = slope(N, hopping(N))
        bonds = [slope(N, bond(N, b)) for b in range(N - 1)]
        c1 = [x.sum() + y.sum() for x, y in bonds]
        level, beat = levelling_and_beats(N)
        size = np.abs(populations(N, times=np.linspace(0, TIMES[-1], 4001))[1]).max()
        first = int(np.argmax(np.abs(c1)))
        print(f"{N:>2} strongest bond {first} ({c1[first]:+.3f}, the end bond {c1[0]:+.3f})  "
              f"populations {n.sum():>7.4f} (levelling {level:>7.4f}, beats {beat:>7.4f}, largest beat {size:.4f})"
              f"  coherence {f.sum():>8.1e}   c_1(b):", np.round(c1, 4) + 0.0,
              "  coherence part by bond:", np.round([y.sum() for _, y in bonds], 4) + 0.0)
        assert abs(f).max() < 1e-10 and abs(sum(c1) - n.sum()) < 1e-9
        assert abs(level + beat - n.sum()) < 1e-5


if __name__ == "__main__":
    main()
