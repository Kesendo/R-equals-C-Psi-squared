"""
Optimal QST encoding: what the preparation of the waiting qubits gives, and what the couplings give
===================================================================================================
Three qubits, a hub (0) between the sender (1) and the receiver (2), bonds J_sender = 1 and J_receiver = 2, Z light 0.05 on
each. Alice puts a state on the sender, the two others wait, and Bob reads the receiver at a fixed time. The figure is F_avg,
the average fidelity over all pure states Alice may send (the six axis states give the same average).

Everything Bob can read of the three axes is A_P(t) = exp(t L†)(P on the receiver), P = X, Y, Z, and

    F_avg = 1/2 + (1/12) Σ_P Tr[A_P(t) (P on the sender ⊗ ω)],      ω the state of the waiting qubits.

So for a given time F_avg is linear in ω: its largest value over EVERY preparation of the waiting qubits, entangled ones
included, is the largest eigenvalue of one matrix, W(t), 4 x 4 for the star. For a star the best one is always among three.
Turning all three qubits about z by one angle changes neither the bonds nor the light nor the average, so W(t) keeps the number
of ones; turning every bit over does not either, so |00> and |11> share one value, and the entry of W(t) that joins |01> and |10>
is its own conjugate, hence real. So the eigenstates are the same at every time, for any two bonds and any light on the three
sites: |00> and |11>, the singlet (|01> - |10>)/√2 and its partner (|01> + |10>)/√2.

With T_QP = Tr[A_Q (P ⊗ ω)] / 2, the map of the Bloch vector, F_avg = 1/2 + Tr T / 6; a fixed turn before the sending or
after the arrival can raise Tr T to s1 + s2 + sign(det T) s3, the singular values of T, and no further.

  1. the readout time, and the later maxima
  2. every preparation of the waiting qubits
  3. every fixed turn at either end, alone and together with 2
  4. couplings and shapes, with the light and without it: all waiting in |0>, and the best preparation there is
  5. equal bonds and the singlet; which preparation is the best at which ratio; the best ratio when every one is allowed
  6. the strength of the light
  7. which ratio of the two bonds is the best one when both wait in |0>
  8. what the channel carries: the Holevo quantity of the six axis states, and the coherent information

Part 5 rests on one line of algebra. A bond is XX + YY + ZZ = 2 SWAP - 1, and on the states of three spins whose total spin is
1/2 the three exchanges add up to zero (docs/proofs/PROOF_WEIGHT1_DEGENERACY.md, the triangle's two extra operators). So a
star with equal bonds J acts there as -2J SWAP(sender, receiver) - 2J, and at t = π/(4J) it has exchanged its two ends. Any
state of the sender beside a singlet of hub and receiver has total spin 1/2.

With every waiting qubit in |0> at most one qubit is ever flipped, and it walks over the sites. Parts 4 and 7 use that
(one_flipped): F_avg = 1/2 + p/6 + exp(-2 light t) Re(a) / 3, where p is the probability that the flipped qubit is at the
receiver and a the amplitude of its walk without light. Between "none flipped" and "one flipped" lies one letter, which
fades at 2 light; between two places of the flipped qubit lie two, which fade at 4 light. The amplitude arrives with a
phase, so what Bob holds is turned about z, by an angle that bonds and time fix. One fixed turn about z at his end, or a
field along z of one strength on every qubit, takes it back, and Re(a) becomes |a|.

Script: simulations/dynamics/optimal_qst_encoding.py
Output: simulations/results/optimal_qst_encoding.txt  (about half a minute)
"""
from pathlib import Path

import numpy as np
from scipy.linalg import expm

OUT = Path(__file__).resolve().parents[1] / "results" / "optimal_qst_encoding.txt"
LINES = []


def log(s=""):
    print(s, flush=True)
    LINES.append(s)


PAULIS = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex))
UP = np.array([1, 0], complex)
STEP = 0.002


def site(p, k, N):
    return np.kron(np.kron(np.eye(2 ** k), p), np.eye(2 ** (N - 1 - k)))


def generator(N, bonds, light):
    d = 2 ** N
    H = sum(J * site(P, i, N) @ site(P, j, N) for (i, j), J in bonds.items() for P in PAULIS)
    L = -1j * (np.kron(H, np.eye(d)) - np.kron(np.eye(d), H.T))
    for k in range(N):
        Z = site(PAULIS[2], k, N)
        L += light * (np.kron(Z, Z.conj()) - np.eye(d * d))
    return L


def arrivals(L, N, receiver, t_end, step=STEP):
    """A_P(t) on the grid 0, step, 2 step, ...: array [time, P, d, d]."""
    d = 2 ** N
    one = expm(step * L.conj().T)
    now = np.stack([site(P, receiver, N).reshape(-1) for P in PAULIS], axis=1)
    out = np.empty((round(t_end / step) + 1, 3, d, d), complex)
    for n in range(len(out)):
        out[n] = now.T.reshape(3, d, d)
        now = one @ now
    return out


def on_waiting(A, N, sender):
    """B[t, Q, P] = Tr_sender[A_Q (P on the sender)], an operator on the waiting qubits."""
    A = A.reshape(len(A), 3, 2 ** sender, 2, 2 ** (N - 1 - sender), 2 ** sender, 2, 2 ** (N - 1 - sender))
    B = np.einsum('tqaibcjd,pji->tqpabcd', A, np.array(PAULIS))
    w = 2 ** (N - 1)
    return B.reshape(len(A), 3, 3, w, w)


def average(B, omega):
    return 0.5 + np.einsum('tqqab,ba->t', B, omega).real / 12


def every_waiting(B):
    """The eigenvalues and eigenvectors of W(t), where F_avg = Tr[W(t) omega]."""
    W = np.eye(B.shape[-1]) / 2 + np.einsum('tqqab->tab', B) / 12
    return np.linalg.eigh((W + W.conj().transpose(0, 2, 1)) / 2)


FOUR = np.array([[1, 0, 0, 0], [0, 0, 1, 1], [0, 0, -1, 1], [0, 1, 0, 0]]) / np.array([1, 1, np.sqrt(2), np.sqrt(2)])
THREE = ("|0>, |0>", "the singlet", "its partner")


def three(B):
    """F_avg of a star with |00>, the singlet and its partner waiting, the three the best is always among: array [t, 3]."""
    W = FOUR.T @ (np.eye(4) / 2 + np.einsum('tqqab->tab', B) / 12) @ FOUR
    value = np.einsum('tii->ti', W)
    if max(np.abs(W - value[:, :, None] * np.eye(4)).max(), np.abs(value[:, 0] - value[:, 1]).max()) > 1e-12:
        raise RuntimeError("|00>, |11>, the singlet and its partner are not the eigenstates of W(t)")
    return value[:, [0, 2, 3]].real


def peak(y, step=STEP, still_rising=False):
    """Place and height of the largest maximum in the window, by the parabola through three readings; of several maxima that
    agree to six decimals, the first."""
    n = np.nonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]))[0] + 1
    if not still_rising and y[-1] > y[n].max():
        raise RuntimeError("the largest value sits at the end of the window")
    a, b, c = y[n - 1], y[n], y[n + 1]
    s = (a - c) / (2 * (a - 2 * b + c))
    height = b - (a - c) * s / 4
    k = np.nonzero(height > height.max() - 1e-6)[0][0]
    return (n[k] + s[k]) * step, height[k]


def pure(*parts):
    v = np.array([1.0 + 0j])
    for p in parts:
        v = np.kron(v, np.asarray(p, complex))
    v /= np.linalg.norm(v)
    return np.outer(v, v.conj())


BOTH_UP, SINGLET = pure(UP, UP), pure((0, 1, -1, 0))


def bloch(B, omega):
    """T_QP(t): the Bloch vector (sent) -> (received)."""
    return np.einsum('tqpab,ba->tqp', B, omega).real / 2


def turned(T):
    """1/2 + (s1 + s2 + sign(det) s3)/6: F_avg with the best fixed turn at either end."""
    s = np.linalg.svd(T, compute_uv=False)
    return 0.5 + (s[..., 0] + s[..., 1] + np.sign(np.linalg.det(T)) * s[..., 2]) / 6


def together(B, rng, starts):
    """Best turn and best waiting state by turns, from random starts, at one time."""
    best = 0.0
    w = B.shape[-1]
    for _ in range(starts):
        v = rng.normal(size=w) + 1j * rng.normal(size=w)
        omega, value = pure(v), 0.0
        while True:
            U, s, Vh = np.linalg.svd(np.einsum('qpab,ba->qp', B, omega).real / 2)
            turn = (U * [1, 1, np.linalg.det(U @ Vh)]) @ Vh
            W = np.eye(w) / 2 + np.einsum('qp,qpab->ab', turn, B) / 12
            e, V = np.linalg.eigh((W + W.conj().T) / 2)
            omega = pure(V[:, -1])
            if e[-1] < value + 1e-12:
                break
            value = e[-1]
        best = max(best, value)
    return best


def scan(B, rng, count):
    """The same by another road: turns drawn at random, each with its own best waiting state."""
    x = rng.normal(size=(count, 4))
    w, a, b, c = (x / np.linalg.norm(x, axis=1)[:, None]).T
    turns = np.array([[1 - 2 * (b * b + c * c), 2 * (a * b - c * w), 2 * (a * c + b * w)],
                      [2 * (a * b + c * w), 1 - 2 * (a * a + c * c), 2 * (b * c - a * w)],
                      [2 * (a * c - b * w), 2 * (b * c + a * w), 1 - 2 * (a * a + b * b)]])
    W = np.eye(B.shape[-1]) / 2 + np.einsum('qpn,qpab->nab', turns, B) / 12
    return np.linalg.eigvalsh((W + W.conj().transpose(0, 2, 1)) / 2)[:, -1].max()


def one_flipped(N, bonds, s, r, light, times, phase_back=False):
    """F_avg with every waiting qubit in |0>, from the walk of the one flipped qubit over the N sites, s to r; with phase_back
    the phase it arrives with is taken back by one fixed turn about z at the receiver."""
    h = np.zeros((N, N))
    for (i, j), J in bonds.items():
        h += 2 * J * (np.outer(np.eye(N)[i], np.eye(N)[j]) + np.outer(np.eye(N)[j], np.eye(N)[i]))
        h -= 2 * J * np.diag(np.eye(N)[i] + np.eye(N)[j])
    w, v = np.linalg.eigh(h)
    a = np.exp(-1j * np.outer(times, w)) @ (v[r] * v[s])
    G = -1j * (np.kron(h, np.eye(N)) - np.kron(np.eye(N), h)) - 4 * light * np.diag((1 - np.eye(N)).reshape(-1))
    e, V = np.linalg.eig(G)
    p = np.exp(np.outer(times, e)) @ (V[r * N + r] * np.linalg.solve(V, np.eye(N * N)[s * N + s]))
    F = 0.5 + p.real / 6 + np.exp(-2 * light * times) * (np.abs(a) if phase_back else a.real) / 3
    return (F, np.degrees(np.abs(np.angle(a)))) if phase_back else F


def star(sender, receiver):
    return {(0, 1): sender, (0, 2): receiver}


def exchange_sum():
    """Σ SWAP over the three pairs of three spins, on the states of total spin 1/2, in whole numbers: 0 if they add up to zero.
    6 - (sum of all six permutations) is six times the projector on total spin 1/2."""
    def perm(q):
        M = np.zeros((8, 8), int)
        for x in range(8):
            b = [(x >> (2 - k)) & 1 for k in range(3)]
            M[4 * b[q[0]] + 2 * b[q[1]] + b[q[2]], x] = 1
        return M
    swaps = perm((1, 0, 2)) + perm((2, 1, 0)) + perm((0, 2, 1))
    return int(np.abs(swaps @ (6 * np.eye(8, dtype=int) - swaps - perm((0, 1, 2)) - perm((1, 2, 0)) - perm((2, 0, 1)))).max())


def best_ratio(light, t_end=4.0, step=0.01):
    """The best ratio of the two bonds, the weaker one being 1, over every preparation and the maxima before t_end."""
    def height(ratio, strong):
        bonds = star(ratio, 1.0) if strong == "sender" else star(1.0, ratio)
        F = three(on_waiting(arrivals(generator(3, bonds, light), 3, 2, t_end, step), 3, 1))
        t, f = peak(F.max(1), step, still_rising=True)
        return f, ratio, strong, t, THREE[F[round(t / step)].argmax()]
    ends = ("sender", "receiver")
    coarse = max(height(r, s) for r in np.arange(20, 61) / 20 for s in ends)
    near = np.arange(round(100 * coarse[1]) - 5, round(100 * coarse[1]) + 6) / 100
    return max(height(r, s) for r in near if r >= 1 for s in ends)


def entropy(rho):
    e = np.linalg.eigvalsh(rho)
    e = e[e > 1e-15]
    return float(-np.sum(e * np.log2(e)))


def channel(bonds, light, omega, t):
    """The way from the sender to the receiver as a map of the Bloch vector, r -> T r + c."""
    E = expm(t * generator(3, bonds, light))
    start = lambda op: np.einsum('ab,hrks->harkbs', op, omega.reshape(2, 2, 2, 2)).reshape(-1)
    read = lambda v: np.array([np.trace(site(P, 2, 3) @ v.reshape(8, 8)).real for P in PAULIS])
    return np.column_stack([read(E @ start(P)) / 2 for P in PAULIS]), read(E @ start(np.eye(2))) / 2


def state(r):
    return (np.eye(2) + sum(x * P for x, P in zip(r, PAULIS))) / 2


def holevo(T, c):
    """Holevo quantity of the six axis states, equally likely, behind the map."""
    outs = [state(T @ r + c) for r in np.vstack([np.eye(3), -np.eye(3)])]
    return entropy(sum(outs) / 6) - sum(entropy(o) for o in outs) / 6


def coherent(T, c):
    """Coherent information of the map for the maximally mixed input, S(out) - S(out and reference): the reference is the
    qubit that the sent one was entangled with."""
    joint = np.kron(state(c), np.eye(2)) / 2
    for q, Q in enumerate(PAULIS):
        for p, P in enumerate(PAULIS):
            joint = joint + T[q, p] * np.kron(Q, P.T) / 4
    return entropy(state(c)) - entropy(joint)


LIGHT = 0.05


def main():
    log("OPTIMAL QST ENCODING: WHAT THE PREPARATION OF THE WAITING QUBITS GIVES, AND WHAT THE COUPLINGS GIVE")
    log("written by simulations/dynamics/optimal_qst_encoding.py")
    log("parts 1, 2, 3 and 6: hub 0, sender 1 (J = 1), receiver 2 (J = 2); Z light 0.05 on each site where no other is named")
    log("F_avg over all pure states sent")
    log()

    B = on_waiting(arrivals(generator(3, star(1.0, 2.0), LIGHT), 3, 2, 20.0), 3, 1)
    dark = on_waiting(arrivals(generator(3, star(1.0, 2.0), 0.0), 3, 2, 20.0), 3, 1)
    F = average(B, BOTH_UP)
    t0, f0 = peak(F)
    log("1. THE READOUT TIME  (both waiting qubits in |0>)")
    log(f"   largest F_avg up to t = 20: {f0:.4f} at t = {t0:.3f}")
    log("   the maxima, one after the other")
    log("     #       t    F_avg    without light, same time")
    tops = [i for i in range(1, len(F) - 1) if F[i] > F[i - 1] and F[i] > F[i + 1]]
    for n, i in enumerate(tops[:8], 1):
        t, f = peak(F[i - 1:i + 2])
        log(f"    {n:>2}  {t + (i - 1) * STEP:>6.3f}   {f:.4f}   {average(dark[i:i + 1], BOTH_UP)[0]:.4f}")
    t_dark, f_dark = peak(average(dark, BOTH_UP))
    log(f"   without light the largest F_avg up to t = 20: {f_dark:.4f} at t = {t_dark:.3f}")
    log()

    log("2. EVERY PREPARATION OF THE WAITING QUBITS  (hub, receiver)")
    t_best, f_best = peak(every_waiting(B)[0][:, -1])
    k = round(t0 / STEP)
    log(f"   largest eigenvalue of W(t):  {f_best:.6f} at t = {t_best:.3f}: no preparation gives more, at any time up to 20")
    log(f"   both in |0>:                 {f0:.6f} at t = {t0:.3f}")
    log("   W(t) has the same eigenstates at every time: |00> and |11>, which share one value, the singlet, and its partner;")
    log("   so the best preparation is always among these three")
    each = three(B)
    log(f"   their values at t = {k * STEP:.3f}:        " + ", ".join(f"{x:.4f} ({name})" for name, x in zip(THREE, each[k])))
    log("   each at its own best time:    " + ", ".join(f"{f:.4f} at {t:.3f}" for t, f in (peak(y) for y in each.T)))
    log("   waiting (hub, receiver)      F_avg        t")
    plus, minus, plus_i = (1, 1), (1, -1), (1, 1j)
    for name, two in (("|0>, |0>", (UP, UP)), ("|1>, |1>", ((0, 1), (0, 1))), ("|+>, |+>", (plus, plus)),
                      ("|+i>, |+i>", (plus_i, plus_i)), ("|+>, |0>", (plus, UP)), ("|+>, |->", (plus, minus)),
                      ("|0>, |1>", (UP, (0, 1))), ("|1>, |0>", ((0, 1), UP))):
        t, f = peak(average(B, pure(*two)))
        log(f"   {name:<24}    {f:.4f}   {t:>6.3f}")
    spread = np.ptp([average(dark, pure(q, q)) for q in (UP, (0, 1), plus, minus, plus_i, (1, -1j))], axis=0).max()
    if spread > 1e-12:
        raise RuntimeError("without light the six that prepare both alike do not give one curve")
    log(f"   without light the six that prepare both alike give one curve: largest spread over all times {spread:.0e}")
    log()

    log("3. EVERY FIXED TURN AT EITHER END")
    t_turn, f_turn = peak(turned(bloch(B, BOTH_UP)))
    log(f"   both waiting in |0>, best turn:     {f_turn:.6f} at t = {t_turn:.3f}")
    rng = np.random.default_rng(1)
    every = max((together(B[i], rng, 4), i) for i in range(50, len(B), 50))[1]
    best, i = max((together(B[i], rng, 12), i) for i in range(every - 48, every + 49, 2))
    log(f"   best turn and best waiting state:   {best:.6f} at t = {i * STEP:.3f}, the largest found at 200 times up to 20, 0.1 apart,")
    log("     and every 0.004 around the best of them")
    log(f"   20000 turns drawn at random, each with its own best waiting state, at that time: {scan(B[i], rng, 20000):.4f}")
    log(f"   above the plain protocol by {f_turn - f0:.4f} and {best - f0:.4f}")
    log()

    log("4. COUPLINGS AND SHAPES  (t up to 8; 'any': the best preparation of the waiting qubits, entangled ones included)")
    log("                                       light 0.05                             no light")
    log("                              all in |0>    t       any      t        all in |0>    t       any      t")
    line = lambda *J: {(k, k + 1): x for k, x in enumerate(J)}
    shapes = {"one bond, no hub": (2, line(1.0), 0, 1), "star 1 and 2": (3, star(1.0, 2.0), 1, 2),
              "star 1 and 1": (3, star(1.0, 1.0), 1, 2), "star 2 and 2": (3, star(2.0, 2.0), 1, 2),
              "chain of four 1, 2, 1": (4, line(1.0, 2.0, 1.0), 0, 3), "chain of four 1, 1, 1": (4, line(1.0, 1.0, 1.0), 0, 3),
              "chain of four 2, 2, 2": (4, line(2.0, 2.0, 2.0), 0, 3)}
    found = {}
    for name, (N, bonds, s, r) in shapes.items():
        row = []
        for light in (LIGHT, 0.0):
            at = on_waiting(arrivals(generator(N, bonds, light), N, r, 8.0), N, s)
            row += [*peak(average(at, pure(*[UP] * (N - 1))))[::-1], *peak(every_waiting(at)[0][:, -1])[::-1]]
        found[name] = row
        log(f"   {name:<25}   " + "        ".join(f"{a:.4f}  {b:.3f}    {c:.4f}  {d:.3f}" for a, b, c, d in (row[:4], row[4:])))
    a, b = found["star 1 and 2"], found["star 1 and 1"]
    log(f"   all in |0>, 1 and 2 over 1 and 1: {a[0] - b[0]:+.4f} with the light, {a[4] - b[4]:+.4f} without it")
    log("   the strong bond at the sender's end instead (sender 2, receiver 1), both waiting in |0>:")
    for name, light, there in (("light 0.05", LIGHT, B), ("no light", 0.0, dark)):
        back = on_waiting(arrivals(generator(3, star(2.0, 1.0), light), 3, 2, 8.0), 3, 1)
        apart = np.abs(average(back, BOTH_UP) - average(there[:len(back)], BOTH_UP)).max()
        if apart > 1e-12:
            raise RuntimeError("the two ends do not give the same curve")
        log(f"     {name:<10}  the same curve, largest difference up to t = 8: {apart:.0e}")
        if light:
            two = [peak(average(x, pure(plus, plus)))[1] for x in (there[:len(back)], back)]
            log(f"                 (both waiting in |+>: {two[0]:.4f} with the strong bond at the receiver,"
                f" {two[1]:.4f} at the sender)")
    log("   all waiting in |0>, the phase left in (as in the table above) and taken back by one fixed turn about z at the")
    log("   receiver, or by one field along z on every qubit; 'turn': its angle, in degrees, at the best moment with it taken back")
    log("                                             light 0.05                                    no light")
    log("                                  left in     t     taken back  t    turn     left in     t     taken back  t    turn")
    times = np.arange(round(8 / STEP) + 1) * STEP
    more = {"star 1 and 2, third leaf 0.1": (4, {(0, 1): 1.0, (0, 2): 2.0, (0, 3): 0.1}, 1, 2),
            "chain of four 1/2, 1, 1/2": (4, line(0.5, 1.0, 0.5), 0, 3), "chain of four 1, 2, 3": (4, line(1.0, 2.0, 3.0), 0, 3),
            "chain of five 1, 1, 1, 1": (5, line(1.0, 1.0, 1.0, 1.0), 0, 4)}
    for name, (N, bonds, s, r) in {**shapes, **more}.items():
        row = []
        for light in (LIGHT, 0.0):
            t, f = peak(one_flipped(N, bonds, s, r, light, times))
            F, angle = one_flipped(N, bonds, s, r, light, times, phase_back=True)
            t_back, f_back = peak(F)
            row.append((f, t, f_back, t_back, np.interp(t_back, times, angle)))
        if name in found and max(abs(row[0][0] - found[name][0]), abs(row[1][0] - found[name][4])) > 1e-9:
            raise RuntimeError("the walk of one flipped qubit does not give the maximum of the whole chain")
        log(f"   {name:<29}  " + "     ".join(f"{a:.4f}  {b:.3f}    {c:.4f}  {d:.3f}  {e:>4.0f}" for a, b, c, d, e in row))
    log("   what the light takes, all waiting in |0>, t up to 8")
    log("                                   light 0.05    t      no light, same time   no light, its best    t")
    for name, bonds, s, r in (("chain of four 1, 2, 1", line(1.0, 2.0, 1.0), 0, 3), ("chain of four 1, 1, 1", line(1.0, 1.0, 1.0), 0, 3),
                              ("chain of four 1/2, 1, 1/2", line(0.5, 1.0, 0.5), 0, 3),
                              ("chain of four 1, 2, 3", line(1.0, 2.0, 3.0), 0, 3),
                              ("star 1 and 2, third leaf 0.1", {(0, 1): 1.0, (0, 2): 2.0, (0, 3): 0.1}, 1, 2)):
        lit, unlit = (average(on_waiting(arrivals(generator(4, bonds, light), 4, r, 8.0), 4, s), pure(UP, UP, UP))
                      for light in (LIGHT, 0.0))
        (t, f), (t_unlit, f_unlit) = peak(lit), peak(unlit)
        log(f"   {name:<29}   {f:.4f}   {t:.3f}          {np.interp(t, np.arange(len(unlit)) * STEP, unlit):.4f}"
            f"               {f_unlit:.4f}      {t_unlit:.3f}")
    log()

    log("5. EQUAL BONDS AND THE SINGLET")
    if exchange_sum() != 0:
        raise RuntimeError("the three exchanges do not add up to zero on total spin 1/2")
    log("   on total spin 1/2 the three exchanges of three spins add up to zero (in whole numbers, exactly)")
    log("   bonds 1 and 1, hub and receiver waiting in their singlet")
    log("    light     F_avg        t    more with the best fixed turn")
    for light in (0.0, 0.01, 0.05, 0.1, 0.2):
        at = on_waiting(arrivals(generator(3, star(1.0, 1.0), light), 3, 2, 4.0), 3, 1)
        t, f = peak(average(at, SINGLET))
        if light == 0 and (abs(f - 1) > 1e-9 or abs(t - np.pi / 4) > 1e-4):
            raise RuntimeError("the walk without light does not exchange the two ends at pi/4")
        log(f"   {light:>6}   {f:.6f}   {t:>6.3f}    {peak(turned(bloch(at, SINGLET)))[1] - f:+.0e}")
    log("   which preparation is the best depends on the ratio of the bonds  (light 0.05, the sender's bond 1, t up to 8)")
    log("    receiver's bond   |0>, |0>        t    singlet        t    its partner      t")
    for J in (1.0, 1.25, 1.5, 1.75, 2.0):
        row = [peak(y) for y in three(on_waiting(arrivals(generator(3, star(1.0, J), LIGHT), 3, 2, 8.0), 3, 1)).T]
        log(f"   {J:>16.2f}   " + "    ".join(f"{f:.4f}   {t:>6.3f}" for t, f in row))
    log("   the best ratio of the two bonds when every preparation is allowed (the weaker bond is 1, t up to 4)")
    log("    light    ratio   strong bond at      F_avg        t    best preparation")
    for light in (0.0, 0.01, 0.05, 0.1, 0.2):
        f, ratio, strong, t, name = best_ratio(light)
        log(f"   {light:>6}   {ratio:>6.2f}   {strong if ratio > 1 else 'neither':<14}     {f:.4f}   {t:>6.2f}    {name}")
    log()

    log("6. THE STRENGTH OF THE LIGHT  (star 1 and 2, t up to 8)")
    t_dark, f_dark = peak(average(dark, BOTH_UP)[:round(8 / STEP)])
    log(f"   no light, both waiting in |0>: {f_dark:.4f} at t = {t_dark:.3f}")
    log("             both waiting in |0>                               the best of all preparations")
    log("    light    F_avg        t    loss    loss / light             F_avg        t")
    for light in (0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5):
        each = [peak(y) for y in three(on_waiting(arrivals(generator(3, star(1.0, 2.0), light), 3, 2, 8.0), 3, 1)).T]
        t, f = each[0]
        n = max(range(3), key=lambda k: each[k][1])
        log(f"   {light:>6}   {f:.4f}   {t:>6.3f}   {f_dark - f:.4f}   {(f_dark - f) / light:>6.3f}"
            + f"                   {each[n][1]:.4f}   {each[n][0]:>6.3f}   {THREE[n]}")
    log("   (sending the outcome of a measurement gives 2/3)")
    log()

    log("7. WHICH RATIO OF THE TWO BONDS IS THE BEST ONE WHEN BOTH WAIT IN |0>  (t up to 8)")
    times = np.arange(round(8 / STEP) + 1) * STEP
    def walk(a, b, light, back=False):
        F = one_flipped(3, star(a, b), 1, 2, light, times, back)
        return F[0] if back else F

    for light, there in ((LIGHT, B), (0.0, dark)):
        at = there[:len(times)]
        apart = max(np.abs(walk(1.0, 2.0, light) - average(at, BOTH_UP)).max(),
                    np.abs(walk(1.0, 2.0, light, True) - turned(bloch(at, BOTH_UP))).max())
        if apart > 1e-12:
            raise RuntimeError("the walk of one flipped qubit does not give the curve of the whole star")
    for back, title in ((False, "the phase it arrives with left in"), (True, "the phase taken back by one fixed turn about z")):
        log(f"   {title}")
        log("             one bond 1, the other 1 to 5          three stars side by side")
        log("    light    best other   F_avg        t        1 and 1   1 and 2   2 and 2")
        for light in (0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5):
            other = max(np.arange(100, 501) / 100, key=lambda J: walk(1.0, J, light, back).max())
            t, f = peak(walk(1.0, other, light, back))
            beside = [peak(walk(a, b, light, back))[1] for a, b in ((1.0, 1.0), (1.0, 2.0), (2.0, 2.0))]
            log(f"   {light:>6}    {other:>10.2f}   {f:.4f}   {t:>6.3f}         " + "    ".join(f"{x:.4f}" for x in beside))
    log()

    log("8. WHAT THE CHANNEL CARRIES, each read at its own best time")
    log("   Holevo quantity of the six axis states, equally likely, in bits; coherent information for the maximally mixed input")
    log("                                         light        t    Holevo   coherent information")
    for name, bonds, omega in (("star 1 and 2, both waiting in |0>", star(1.0, 2.0), BOTH_UP),
                               ("star 1 and 1, the singlet waiting", star(1.0, 1.0), SINGLET)):
        for light in (0.0, 0.01, 0.05, 0.1, 0.2):
            t = peak(average(on_waiting(arrivals(generator(3, bonds, light), 3, 2, 4.0), 3, 1), omega))[0]
            T, c = channel(bonds, light, omega, t)
            log(f"   {name:<35}  {light:>6}   {t:>6.3f}    {holevo(T, c):.4f}   {coherent(T, c):+.4f}")
    log("   lower bounds on what the channel can carry per use, of classical bits and of qubits, not its capacities")
    OUT.write_text("\n".join(LINES) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
