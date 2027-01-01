#!/usr/bin/env python3
"""c1_bond_pull.py: which bond answers most (experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md).

c_1(b) is the slope at δJ = 0 of Σ_i ln α_i for a change of bond b, start (|vac⟩ + |ψ_1⟩)/√2,
uniform XY chain. The slope at seat i is ⟨w_i, δP_i⟩/⟨w_i, w_i⟩ over the sampled times, with
w_i = t·dP_i/dt the seat's own motion and δP_i the first-order change of its purity. Read here:

  1. the arrival: N times the first-order change of the density ψ_1(i)² of the lowest sine
     mode when a bond and its mirror image change by half each;
  2. the factor between a seat's answer and its arrival, split exactly into what the slow
     part of the own motion and what its beats give to it;
  3. how far each seat's purity falls by itself, 1/N - ψ²/2 + ψ⁴/2 - 1/(2N²);
  4. what the beats hear of a bond: written between the sine modes, its entry (1,3), the
     swing, and its diagonal, the tempo; the weak-light limit in closed form against that
     part of the slope, the same for the starts ψ_2 and ψ_3, and N = 17, where another entry
     must be heard too;
  5. light that comes later than the wave, or rises slowly, by a second solver;
  6. c_1(b) as a common part plus a rest, the rest beside what leaves the middle and beside
     three other candidates, at eight settings of light and window.

Prints only; about a minute.
"""
import numpy as np
from scipy.linalg import expm_frechet

import eq021_c1_parts as parts

SETTINGS = [(0.05, 20), (0.01, 100), (0.002, 500), (0.05, 10), (0.05, 40), (0.1, 20), (0.01, 20), (0.5, 20)]
np.set_printoptions(linewidth=170, suppress=True)


def pair(N, b):
    return (parts.bond(N, b) + parts.bond(N, N - 2 - b)) / 2


def arrival(N, V):
    """N times the first-order change of ψ_1(i)² for the hopping h + δ·V."""
    M, E = parts.modes(N), 2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1))
    q = M[0]
    return 2 * N * q * sum(M[m] * (M[m] @ V @ q) / (E[0] - E[m]) for m in range(1, N))


def arrival_by_step(N, V, d):
    up, down = (np.linalg.eigh(parts.hopping(N) + s * d * V)[1][:, -1] ** 2 for s in (1, -1))
    return N * (up - down) / (2 * d)


def own_motion(N, t, start=1):
    """t·dP/dt at every seat, split into (the slow part, the beats of the populations)."""
    q = parts.modes(N)[start - 1]
    w, R = np.linalg.eig(parts.blocks(parts.hopping(N))[0])
    A = R[np.arange(N) * (N + 1)] * np.linalg.solve(R, np.outer(q, q).reshape(-1).astype(complex))
    E, still = np.exp(np.outer(t, w)), np.abs(w.imag) < 1e-6
    n, dn = (E @ A.T).real, ((E * w) @ A.T).real
    ns, dns = (E[:, still] @ A[:, still].T).real, ((E * w)[:, still] @ A[:, still].T).real
    fade = 2 * parts.GAMMA * q ** 2 * np.exp(-4 * parts.GAMMA * t)[:, None]
    slow = t[:, None] * ((ns - 1) * dns - fade)
    return slow, t[:, None] * ((n - 1) * dn - fade) - slow


def change(N, dL, dF, start=1):
    """First-order change of every seat's purity along the window, for a change of the two generators."""
    q = parts.modes(N)[start - 1]
    L, F = parts.blocks(parts.hopping(N))
    U, dU = expm_frechet(L * parts.STEP, dL * parts.STEP)
    G, dG = expm_frechet(F * parts.STEP, dF * parts.STEP)
    x, f = np.outer(q, q).reshape(-1).astype(complex), q.astype(complex)
    y, g, seats, out = 0 * x, 0 * f, np.arange(N) * (N + 1), []
    for _ in range(parts.POINTS):
        out.append((x[seats].real - 1) * y[seats].real + (f.conj() * g).real)
        x, y, f, g = U @ x, U @ y + dU @ x, G @ f, G @ g + dG @ f
    return np.array(out)


def by_bond(N, V, start=1):
    return change(N, parts.lift(V), -1j * V, start)


def by_light(N):
    """For a common relative change of the light."""
    return change(N, np.diag([0.0 if a == c else -4 * parts.GAMMA for a in range(N) for c in range(N)]),
                  -2 * parts.GAMMA * np.eye(N))


def heard(N, V, start=1):
    """What the slow part and what the beats give to each seat's answer to V."""
    slow, beat = own_motion(N, parts.TIMES, start)
    D, w2 = by_bond(N, V, start), ((slow + beat) ** 2).sum(0)
    return (D * slow).sum(0) / w2, (D * beat).sum(0) / w2


def entry(N, k, m):
    """The hopping that only mixes ψ_k and ψ_m."""
    M = parts.modes(N)
    Y = np.outer(M[k - 1], M[m - 1])
    return Y + Y.T


def in_modes(N, V):
    """The two parts of V the beats hear in weak light: tempo, its diagonal between the modes, and
    swing, its entry (1,3)."""
    M = parts.modes(N)
    X = M @ V @ M.T
    return M.T @ np.diag(np.diag(X)) @ M, X[0, 2] * entry(N, 1, 3)


def weak_limit(N, top=4.0, steps=8001):
    """γ₀/J → 0 at a fixed γ₀·window, averaged over the fast swings, no free number: what the beats
    give at each seat to a unit entry (1,3), and to a unit relative change of all energies."""
    s = np.linspace(0, top, steps)[:, None]                        # 4 γ₀ t
    M, E = parts.modes(N), 2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1))
    q2, r = M[0] ** 2, N / (N + 1)
    n, dn = 1 / N + (q2 - 1 / N) * np.exp(-r * s), -r * (q2 - 1 / N) * np.exp(-r * s)
    over = lambda y: np.trapezoid(y, s[:, 0], axis=0)
    own, groups = over((s * ((1 - n) * dn + q2 * np.exp(-s) / 2)) ** 2), {}
    for k in range(N - 2):                                         # ψ_1² mixes k with k + 2 only
        groups.setdefault(round(E[k] - E[k + 2], 10), []).append(k)
    beats = 0
    for ks in groups.values():
        shape = M[ks[0]] * M[ks[0] + 2]
        fade = np.exp(-s * (1 - len(ks) * (shape ** 2).sum()))
        size = len(ks) * shape / (N + 1)
        beats = beats + over(((1 - n) * s * fade) ** 2) * size ** 2 / 2
        if 0 in ks:
            assert np.abs(fade - np.exp(-s * (N - 1) / (N + 1))).max() < 1e-12
            swing = over((1 - n) * s * fade * ((1 - n) * fade - np.exp(-s) / 2)) * size * shape / (E[0] - E[2])
    return swing / (own + beats), beats / (own + beats)


def middle(N):
    return [N // 2] if N % 2 else [N // 2 - 1, N // 2]


def alike(weight, a, b):
    """Cosine of two bond profiles, each bond counted once, the mean of b taken off."""
    b = b - (weight * b).sum() / weight.sum()
    return (weight * a * b).sum() / np.sqrt((weight * a * a).sum() * (weight * b * b).sum())


def norm(a):
    return np.sqrt((a ** 2).sum(0))


def setting(gamma, window):
    parts.GAMMA = gamma
    parts.POINTS = max(51, int(round(window / 0.4)) + 1)
    parts.STEP = window / (parts.POINTS - 1)
    parts.TIMES = np.arange(parts.POINTS) * parts.STEP


def check_exact():
    print("Own fall of the purity, seat 0 to the middle, times N; and how much of its drop it climbs back")
    setting(0.05, 20)
    for N in range(4, 13):
        moved = np.array([arrival(N, pair(N, b)) for b in range(N // 2)])
        count = np.array([1 if 2 * b == N - 2 else 2 for b in range(N // 2)])
        assert np.abs(count @ moved).max() < 1e-12                    # a common change leaves ψ_1 as it is
        off = [np.abs(arrival_by_step(N, pair(N, 0), d) - moved[0]).max() for d in (2e-2, 1e-2)]
        assert abs(off[0] / off[1] - 4) < 0.05                        # the finite step's error falls as d²
        slow, beat = own_motion(N, parts.TIMES)
        w = slow + beat
        single, half = ((w * by_bond(N, V)).sum(0) / (w ** 2).sum(0) for V in (parts.bond(N, 0), pair(N, 0)))
        assert np.abs(single - sum(parts.slope(N, parts.bond(N, 0)))).max() < 1e-9       # two routes
        odd = single - half
        assert abs(odd.sum()) < 1e-10 and np.abs(odd).max() > 0.2     # the bond's odd half drops out
        common, light = ((w * D).sum(0) / (w ** 2).sum(0) for D in (by_bond(N, parts.hopping(N)), by_light(N)))
        assert np.abs(common + light - 1).max() < 1e-9                # scaling both is scaling time
        q2 = parts.modes(N)[0] ** 2
        n = sum(parts.populations(N, times=np.array([0.0, 4000.0])))
        P = 1 - n + n ** 2 / 2 + np.array([q2, 0 * q2]) / 2
        fall = 1 / N - q2 / 2 + q2 ** 2 / 2 - 1 / (2 * N ** 2)
        assert np.abs(P[0] - P[1] - fall).max() < 1e-10
        t = np.linspace(0, parts.TIMES[-1], 4001)
        n = sum(parts.populations(N, times=t))
        step = np.diff(1 - n + n ** 2 / 2 + q2 * np.exp(-4 * parts.GAMMA * t)[:, None] / 2, axis=0)
        climb = step.clip(min=0).sum(0) / -step.clip(max=0).sum(0)
        h = (N + 1) // 2
        assert climb[:h - 1].max() < climb[h - 1]                     # the middle climbs back most
        print(f"{N:>2} fall {np.round(N * fall[:h], 3)}  climb {np.round(climb[:h], 2)}"
              f"  to all bonds together {np.round(common[:h], 2)}")
    for N in (41, 401):
        q2 = 2 / (N + 1)
        print(f"{N:>3} middle: N² times the fall {N * N * (1 / N - q2 / 2 + q2 ** 2 / 2 - 1 / (2 * N * N)):.3f} (5/2 in the limit)")
    for gamma in (0.05, 0.5):
        setting(gamma, 20)
        n = sum(parts.populations(7, times=np.array([0.0, 1 / (2 * gamma)])))[:, 3]
        print(f"γ₀ = {gamma}: when |φ|² has faded to 0.14, the middle of 7 seats still holds "
              f"{(n[1] - 1 / 7) / (n[0] - 1 / 7):.2f} of its excess population")


def check_weak():
    print("\nWeak light: what the beats give at each seat to a unit entry (1,3), limit and computed, γ₀ = 0.0005 up to 1/γ₀")
    for N in (5, 7, 8, 12):
        swing, share = weak_limit(N)
        off = []
        for gamma in (0.004, 0.0005):
            setting(gamma, 1 / gamma)
            of_slow, of_beats = heard(N, entry(N, 1, 3))
            off.append(np.abs(of_beats - swing).max())
        assert off[1] < min(off[0] / 3, 2e-3) and of_beats.min() > -2e-3   # one sign at every seat
        n = sum(parts.populations(N, times=np.array([0.0, 500.0])))        # 4 γ₀ t = 1: one exponential
        assert np.abs((n[1] - 1 / N) / (n[0] - 1 / N) / np.exp(-N / (N + 1)) - 1).max() < 0.02
        together = sum(heard(N, parts.hopping(N)))
        assert np.abs(together - share).max() < 2e-3                  # all bonds together: the beats' share
        h = (N + 1) // 2
        print(f"{N:>2} limit {np.round(swing[:h], 4)}  beats {np.round(of_beats[:h], 4)}  off by {off[0]:.0e} at 0.004, "
              f"{off[1]:.0e} at 0.0005;  the slow part gives {np.round(of_slow[:h], 2)};  beats' share {np.round(share[:h], 3)}")
    print("   common part in this limit, N = 4 to 12:", np.round([weak_limit(N)[1].sum() / (N - 1) for N in range(4, 13)], 2))
    print("Which entries (k,m), m - k even, the beats hear, start ψ_q, γ₀ = 0.002 up to 500: the two loudest")
    setting(0.002, 500)
    for q, N in ((1, 6), (1, 9), (2, 5), (2, 7), (2, 9), (3, 7), (3, 8), (3, 9)):
        far = 3 * q if 3 * q <= N + 1 else 2 * (N + 1) - 3 * q
        loud = sorted(((np.abs(heard(N, entry(N, k, m), q)[1]).max(), (k, m))
                       for k in range(1, N + 1) for m in range(k + 2, N + 1, 2)), reverse=True)
        print(f"   ψ_{q}, N = {N}: {loud[0][1]} {loud[0][0]:.3f}, {loud[1][1]} {loud[1][0]:.4f}")
        if far == N + 1:
            assert loud[0][0] < 6e-3                                  # ψ_{N+1} = 0: nothing to hear
        else:
            assert loud[0][1] == (q, far) and loud[0][0] > 0.4 and loud[1][0] < 6e-3
    same = [(N, m, k) for N in range(4, 61) for m in range(5, N + 1, 2) for k in range(1, N - 1)
            if abs(np.cos(np.pi / (N + 1)) - np.cos(m * np.pi / (N + 1))
                   - np.cos(k * np.pi / (N + 1)) + np.cos((k + 2) * np.pi / (N + 1))) < 1e-12]
    print("   E_1 - E_m = E_k - E_(k+2) with m > 3, N = 4 to 60, (N, m, k):", same)
    assert {N for N, _, _ in same} == {17}
    for N in (11, 12):
        E = 2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1))
        print(f"   nearest miss at N = {N}: {min(abs(E[0] - E[m] - E[k] + E[k + 2]) for m in range(4, N, 2) for k in range(N - 2)):.2f}")
    print("   N = 17, entry (1,5):", np.round(heard(17, entry(17, 1, 5))[1][:9], 2))
    assert np.abs(heard(17, entry(17, 1, 5))[1]).max() > 1


def beat_period(N):
    return np.pi / (np.cos(np.pi / (N + 1)) - np.cos(3 * np.pi / (N + 1)))


def second_solver(J, gamma, window, late=0.0, rise=0.0, dt=0.05, every=2, start=1):
    """Every seat's population and |φ|² on a time grid; the light sets in at t = late and rises smoothly
    over the time rise."""
    N = len(J) + 1
    E, V = np.linalg.eigh(np.diag(J, 1) + np.diag(J, -1))
    half, q = (V * np.exp(-1j * E * dt / 2)) @ V.T, parts.modes(N)[start - 1]
    rho, phi, n, f2 = np.outer(q, q).astype(complex), q.astype(complex), [], []
    for k in range(int(round(window / dt)) + 1):
        if k % every == 0:
            n.append(rho.diagonal().real)
            f2.append(np.abs(phi) ** 2)
        t = (k + 0.5) * dt - late
        x = 0.0 if t < 0 else min(1.0, t / rise) if rise else 1.0
        g = gamma * x * x * (3 - 2 * x)
        rho = half @ rho @ half.conj().T
        rho = rho * np.where(np.eye(N) > 0, 1, np.exp(-4 * g * dt))
        rho, phi = half @ rho @ half.conj().T, half @ (np.exp(-2 * g * dt) * (half @ phi))
    return np.array(n), np.array(f2)


def purities(*args, **kwargs):
    n, f2 = second_solver(*args, **kwargs)
    return 1 - n + n ** 2 / 2 + f2 / 2


def check_start():
    print("\nThe light later than the wave, or rising slowly, in periods of the beat between ψ_1 and ψ_3; second solver")
    cases = [(N, 0.01, 100, 0, 0) for N in (6, 7, 8)] + [(N, 0.01, 100, x, 0) for N in (6, 7, 8) for x in (0.5, 1)]
    cases += [(N, gamma, window, 0, 1) for N in (7, 9, 12) for gamma, window in ((0.01, 100), (0.05, 20))]
    cases += [(N, 0.01, 100, 0, 20 / beat_period(N)) for N in (6, 7, 8)]
    for N, gamma, window, late, rise in cases:
        T, d = beat_period(N), 1e-3
        moved = np.array([arrival(N, pair(N, b)) for b in range(N // 2)])
        count = np.array([1 if 2 * b == N - 2 else 2 for b in range(N // 2)])
        P = purities(np.ones(N - 1), gamma, window, late * T, rise * T)
        t = np.linspace(0, window, len(P))
        w, seats = t[:, None] * np.gradient(P, t, axis=0, edge_order=2), []
        for b in range(N // 2):
            up, down = (purities(1 + s * d * np.diag(pair(N, b), 1), gamma, window, late * T, rise * T) for s in (1, -1))
            seats.append(((up - down) / (2 * d) * w).sum(0) / (w ** 2).sum(0))
        seats = np.array(seats)
        c1, factor = seats.sum(1), (moved * seats).sum(0) / (moved ** 2).sum(0)
        common = (count * c1).sum() / (N - 1)
        print(f"{N:>2} period {T:.1f}, γ₀ = {gamma} up to {window}, later by {late * T:.1f}, rising over {rise * T:.1f}: "
              f"c_1 {np.round(c1, 2)}  common {common:.3f}  factor end {factor[0]:.2f}, middle {factor[N // 2]:.2f}")
        if late == rise == 0:
            setting(gamma, window)
            w0 = sum(own_motion(N, parts.TIMES))
            want = [((by_bond(N, pair(N, b)) * w0).sum(0) / (w0 ** 2).sum(0)).sum() for b in range(N // 2)]
            assert np.abs(c1 - want).max() < 0.03                     # the two solvers, sampled differently
        if rise or late == 0.5:
            assert c1[0] < 0 < c1[-1]                                 # turned round
        else:
            assert c1[-1] < 0 < c1[0]                                 # in step
        if rise:
            assert abs(common) < 0.11 and factor[N // 2] > factor[0]
        else:
            assert common > 0.25


def read(N, gamma, window):
    pairs = [pair(N, b) for b in range(N // 2)]
    moved = np.array([arrival(N, V) for V in pairs])
    dP = np.array([by_bond(N, V) for V in pairs])
    slow, beat = own_motion(N, parts.TIMES)
    w = slow + beat
    seats = (dP * w).sum(1) / (w ** 2).sum(0)
    count = np.array([1 if 2 * b == N - 2 else 2 for b in range(N // 2)])
    c1 = seats.sum(1)
    common = (count * c1).sum() / (N - 1)
    rest, half, x, q = c1 - common, (N + 1) // 2, np.arange(N) - (N - 1) / 2, parts.modes(N)[0]
    size = (moved ** 2).sum(0)
    size = np.where(size > 1e-20, size, np.nan)
    answer = (moved[:, None] * dP).sum(0) / size                    # change of the curve per arrival
    factor = (answer * w).sum(0) / (w ** 2).sum(0)
    of_slow, of_beats = ((answer * part).sum(0) / (w ** 2).sum(0) for part in (slow, beat))
    without = (answer * slow).sum(0) / (slow ** 2).sum(0)
    pull = -moved[:, middle(N)].sum(1)
    others = [moved @ x ** 2, -np.arange(N // 2, dtype=float), -q[:N // 2] * q[1:N // 2 + 1]]
    cos = [alike(count, rest, p) for p in [pull] + others]
    scale = (count * rest * pull).sum() / (count * pull ** 2).sum()
    lead = int(np.abs(c1).argmax())
    lead_rest = "tie" if N == 5 else int(np.abs(rest).argmax())     # N = 5: two pairs, sum zero
    print(f"{N:>2} c_1 {np.round(c1, 2)}  common {common:.3f}  rest {np.round(rest, 2)}")
    print(f"   leaves the middle {np.round(pull, 2)}, times the size {np.round(scale * pull, 2)}")
    print(f"   leads: {lead}, in the rest: {lead_rest};  alike: middle {cos[0]:.3f}, "
          f"spread {cos[1]:.3f}, ramp {cos[2]:.3f}, bond density {cos[3]:.3f};  size {scale:.2f}")
    print(f"   by seat: factor {np.round(factor[:half], 2)} = from the slow part {np.round(of_slow[:half], 2)}"
          f" + from the beats {np.round(of_beats[:half], 2)}")
    follows = (moved * seats).sum(0) / np.sqrt(size * (seats ** 2).sum(0))
    print(f"            follows its arrival over the bonds, cosine {np.round(follows[:half], 2)}")
    share = norm(beat) ** 2 / (norm(slow) ** 2 + norm(beat) ** 2)
    print(f"            beats/slow {np.round((norm(beat) / norm(slow))[:half], 2)}  beats' share {np.round(share[:half], 2)}  factor without beats {np.round(without[:half], 2)}")
    on_slow, on_beats = ((dP * part / (w ** 2).sum(0)).sum((1, 2)) for part in (slow, beat))
    tempo, swing = np.array([[(by_bond(N, Y) * beat / (w ** 2).sum(0)).sum() for Y in in_modes(N, V)] for V in pairs]).T
    print(f"   c_1 = slow {np.round(on_slow, 2)} + beats: swing {np.round(swing, 2)}, tempo {np.round(tempo, 2)}, "
          f"other {np.round(on_beats - swing - tempo, 2)};  swing and tempo alike c_1 {alike(count, rest, swing + tempo):.3f}")
    if N >= 6:
        assert cos[0] > max(cos[1:])
    if N >= 6 and gamma < 0.5:
        assert lead_rest == N // 2 - 1
        assert factor[half - 1] < factor[:half - 2].min()           # the seat beside the middle is not compared
    if N >= 6 and gamma * window == 1:
        assert norm(beat)[half - 1] > norm(slow)[half - 1] and without[half - 1] > without[0]
        assert of_beats[half - 1] < 0 < of_beats[0]                 # against the change, and with it
    if N >= 6 and gamma == 0.5:
        assert cos[0] < 0.9


def main():
    check_exact()
    check_weak()
    check_start()
    for gamma, window in SETTINGS:
        setting(gamma, window)
        print(f"\nγ₀ = {gamma}, window 0 to {window}")
        for N in range(4, 13):
            read(N, gamma, window)


if __name__ == "__main__":
    main()
