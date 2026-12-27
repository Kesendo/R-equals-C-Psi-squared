"""The mutual information of the two ends of a Heisenberg chain: |+⟩^N under light on the middle qubit, and two starts under
equal light.

RESONANT_RETURN.md has the first in its position sweep at N = 7 and 9: 0.109 and 0.097, read every 0.5. This program goes
on to 11 and 13, reads every 0.1, and reads the two others alike: the alternating bits |0101…⟩, and bonding:2, one
excitation spread over the qubits j = 0 … N−1 as sin(2π(j+1)/(N+1)).
Bonds J(XX+YY+ZZ) with J = 1; the light is N·0.05 in sum: 0.05 on every qubit, or 0.001 on every one but the middle qubit,
which has the rest.

Bonds and light keep the number of ones on either side of ρ, and two qubits see only differences up to 2. So of |+⟩^N
the blocks (n, n+d) with d = 0, 1, 2 are enough: at N = 13 the largest has 1716 rows instead of 8192. X on every qubit
changes nothing either, it carries (n, m) into (N−n, N−m), and half of these blocks do. The other two starts lie in one
block each.

The check: compute/RCPsiSquared.Propagate takes the same Runge-Kutta step, 0.05, on the whole ρ. Read at its times, the
peaks must be the ones stored from it, in all six digits.

Run from the repository root: python simulations/gamma/centre_light_end_to_end.py [N ...]   (N = 13: about ten minutes)
"""
import re, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

G0, EPS, DT = 0.05, 0.001, 0.05
READ, ON = 0.1, 4.0          # read every 0.1, and go on for 4 after the highest value

# Stored from Propagate (profile), light on the middle qubit, read every 0.5. In simulations/results: breathing_bridge_test.txt
# for N = 7 and 9, eq024_refinement/centre_light_n11_csharp.txt for N = 11
PROFILE = {7: 0.108888, 9: 0.097224, 11: 0.083629}


def entropy(m):
    p = np.linalg.eigvalsh(m)
    p = p[p > 1e-14]
    return float(-(p * np.log2(p)).sum())


def mutual_information(r):
    q = r.reshape(2, 2, 2, 2)
    return entropy(np.einsum("ikjk->ij", q)) + entropy(np.einsum("kikj->ij", q)) - entropy(r)


def run(N, start, dt=DT):
    """[(t, mutual information of the ends)] for the start "plus" (light on the middle qubit), "bits" or "bonding:2"."""
    full = np.arange(2 ** N)
    ones = sum((full >> s) & 1 for s in range(N))
    states = [full[ones == n] for n in range(N + 1)]
    place = np.empty(2 ** N, int)
    for s in states:
        place[s] = np.arange(len(s))

    light = np.full(N, G0)
    if start == "plus":
        light[:] = EPS
        light[N // 2] = N * G0 - (N - 1) * EPS
        rho = {(n, n + d): np.full((len(states[n]), len(states[n + d])), 2.0 ** -N, complex)
               for d in range(3) for n in range(N - d + 1) if 2 * n + d <= N}
    elif start == "bits":
        n = N // 2
        psi = (states[n] == sum(1 << s for s in range(1, N, 2))).astype(complex)
        rho = {(n, n): np.outer(psi, psi)}
    else:
        psi = np.sqrt(2 / (N + 1)) * np.sin(2 * np.pi * np.arange(1, N + 1) / (N + 1))
        rho = {(1, 1): np.outer(psi, psi).astype(complex)}

    def bonds(n):
        s = states[n]
        rows, cols, vals = [np.arange(len(s))], [np.arange(len(s))], [np.zeros(len(s))]
        for b in range(N - 1):
            unlike = ((s >> b) & 1) != ((s >> (b + 1)) & 1)
            vals[0] += np.where(unlike, -1.0, 1.0)
            k = np.flatnonzero(unlike)
            rows.append(place[s[k] ^ (3 << b)]); cols.append(k); vals.append(np.full(len(k), 2.0))
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(s),) * 2)

    H = {n: bonds(n) for n in {n for key in rho for n in key}}
    fade = {(n, m): -2.0 * sum(light[q] * (((states[n] >> q) & 1)[:, None] != ((states[m] >> q) & 1)[None, :])
                               for q in range(N)) for n, m in rho}

    def step(k, r):                      # one Runge-Kutta step of one block; the blocks do not talk to each other
        A, B, F = H[k[0]], H[k[1]], fade[k]
        f = lambda x: -1j * (A @ x - (B @ x.T).T) + F * x
        a = f(r); b = f(r + dt / 2 * a); c = f(r + dt / 2 * b); d = f(r + dt * c)
        return r + dt / 6 * (a + 2 * b + 2 * c + d)

    middle = np.arange(2 ** (N - 2)) << 1
    count = ones[middle]
    top = 1 << (N - 1)

    def ends():
        r = np.zeros((4, 4), complex)
        for i in range(4):
            for j in range(4):
                d = bin(j).count("1") - bin(i).count("1")
                if d < 0:
                    continue
                x = middle + (i >> 1) * top + (i & 1)
                y = middle + (j >> 1) * top + (j & 1)
                for c in range(N - 1):
                    at = count == c
                    n = c + bin(i).count("1")
                    if (n, n + d) in rho:
                        r[i, j] += rho[n, n + d][place[x[at]], place[y[at]]].sum()
                    elif start == "plus":    # turned over: (n, m) from (N−n, N−m), which is the adjoint of (N−m, N−n)
                        z = 2 ** N - 1
                        r[i, j] += np.conj(rho[N - n - d, N - n][place[y[at] ^ z], place[x[at] ^ z]].sum())
                if d > 0:
                    r[j, i] = np.conj(r[i, j])
        return r

    out, best = [], (0.0, 0.0)
    while not out or out[-1][0] < best[0] + ON:
        for _ in range(int(round(READ / dt))):
            for k in rho:
                rho[k] = step(k, rho[k])
        out.append((round(READ * (len(out) + 1), 1), mutual_information(ends())))
        best = max(best, out[-1], key=lambda x: x[1])
    return out


def peak(read, at=lambda t: True):
    return max((x for x in read if at(x[0])), key=lambda x: x[1])


def halves(t):
    return round(2 * t, 6) % 1 == 0


def scanned(N, start):
    """The stored peak of a start under equal light, read every 0.1 up to t = 2 and every 0.5 after it, or None."""
    name = "bits:" + ("01" * N)[:N] if start == "bits" else start
    head = f"RESULT N={N} J=[" + ",".join(["1.000000"] * (N - 1)) + f"] Initial={name} Gamma=0.0500 "
    folder = Path(__file__).resolve().parents[1] / "results" / "eq024_refinement"
    for file in ("brecher_scan_with_mm.txt", "brecher_bonding_scan.txt", "brecher_n6_csharp.txt"):
        for line in (folder / file).read_text(encoding="utf-8").splitlines():
            if line.startswith(head):
                return float(re.search(r"PeakMI0N=([\d.]+)", line).group(1))


if __name__ == "__main__":
    for N in [int(a) for a in sys.argv[1:]] or [7, 9, 11, 13]:
        t0 = time.time()
        lit = run(N, "plus")
        t, v = peak(lit)
        coarse = peak(lit, halves)
        if N in PROFILE:
            assert round(coarse[1], 6) == PROFILE[N], (N, coarse, PROFILE[N])
        line = f"N = {N}: light on the middle qubit {v:.4f} at t = {t} (every 0.5: {coarse[1]:.4f} at t = {coarse[0]})"
        for start, name in (("bits", "|0101…⟩"), ("bonding:2", "bonding:2")):
            read, known = run(N, start), scanned(N, start)
            if known is not None:
                got = peak(read, lambda s: s <= 2 or halves(s))[1]
                assert round(got, 6) == known, (N, start, got, known)
            s, w = peak(read)
            line += f"; {name} {w:.4f} at t = {s}, {w / v:.2f} times"
        print(line, flush=True)
        print(f"  {time.time() - t0:.0f} s", file=sys.stderr)
