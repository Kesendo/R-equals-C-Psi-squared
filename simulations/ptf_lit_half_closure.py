#!/usr/bin/env python3
"""ptf_lit_half_closure.py: for which waves the lit half of the painters' canvas closes, and why
(docs/proofs/PROOF_PTF_LIT_HALF_CLOSURE.md).

Uniform XY chain, J = 1, equal Z-dephasing on every site, start (|vac⟩ + |ψ_k⟩)/√2, places j = 1..N. The lit half of a
canvas is L_j = ½(x_j² + y_j²) = ½|φ_j(t)|² times one factor that the light takes from every place alike. The nodes are
the places where ψ_k is zero, 0 and N+1 counted with them, and d = (N+1)/gcd(k, N+1) is the distance between two of them.
Every sum over painters of the lit half leaves the nodes out. Light 0.05 and 0 <= t <= 20 where nothing else is said.

  1. the heights ψ_k(j)², in whole numbers: off the nodes one on each sublattice exactly where d = 2, 3 or 4, and there
     alone no bond has an entry between ψ_k and ψ_3k;
  2. the first order of Σ ln α_j at every bond, from the formula and from the evolved state;
  3. what the closure needs: which changes, which light, how small a change, and the whole purity beside it;
  4. level waves away from the chain: a ring and a star.

Prints and gates; about ten seconds.
"""
import sys
from math import gcd
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ptf_final_canvas as canvas

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

GAMMA, T = 0.05, np.arange(0, 20.0001, 0.05)


def spacing(N, k):
    return (N + 1) // gcd(k, N + 1)


def classes(N, k):
    """The height of each place as a whole number: sin²(πkj/(N+1)) is fixed by the distance of kj to the nearest multiple of N+1."""
    return [min(k * j % (N + 1), -k * j % (N + 1)) for j in range(1, N + 1)]


def hopping(N, ring=False):
    H = np.diag(np.ones(N - 1), 1)
    H[0, -1] += ring
    return H + H.T


def one_bond(N, b):
    V = np.zeros((N, N))
    V[b, b + 1] = V[b + 1, b] = 1
    return V


def waves(N):
    """ψ_1..ψ_N as columns, and their energies."""
    j = np.arange(1, N + 1)
    return np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, j) / (N + 1)), 2 * np.cos(np.pi * j / (N + 1))


def lit(H, psi, loss):
    """½|φ_j(t)|² times what the light leaves; loss(t) is ∫4γ, or one column for every place by the non-Hermitian route."""
    if callable(loss):
        E, U = np.linalg.eigh(H)
        phi = (U * np.exp(-1j * np.outer(T, E))[:, None, :] @ (U.conj().T @ psi)[:, None])[..., 0]
        return np.abs(phi) ** 2 / 2 * np.exp(-loss(T))[:, None]
    lam, R = np.linalg.eig(-1j * H - 2 * np.diag(loss))        # the cell |j⟩⟨vac| meets the light of place j alone
    phi = (np.exp(np.outer(T, lam)) * np.linalg.solve(R, psi)) @ R.T
    return np.abs(phi) ** 2 / 2


STEADY = lambda t: 4 * GAMMA * t


def first(H, V, psi, loss=STEADY, d=1e-4):
    """First orders of ln α_j, a place with ψ(j) = 0 left out."""
    base, up, down = (lit(H + s * V, psi, loss) for s in (0, d, -d))
    keep = np.abs(psi) > 1e-9
    w = T[:, None] * np.gradient(base, T, axis=0, edge_order=2)
    return (((up - down) / (2 * d) * w).sum(0) / (w ** 2).sum(0).clip(1e-300))[keep]


def check_heights():
    print("1. The heights ψ_k(j)²")
    for N in range(2, 201):
        for k in range(1, N + 1):
            h = classes(N, k)
            on = [{h[j] for j in range(s, N, 2) if h[j]} for s in (0, 1)]
            d = spacing(N, k)
            assert (max(map(len, on)) == 1) == (d in (2, 3, 4)), (N, k)
            assert (len(on[0] | on[1]) == 1) == (d in (2, 3)), (N, k)
            third = min(3 * k % (2 * N + 2), -3 * k % (2 * N + 2))   # ψ_3k, folded back at N+1
            assert (third in (0, N + 1, k, N + 1 - k)) == (d in (2, 3, 4)), (N, k)
            assert d > 4 or third in {2: (k,), 3: (0, N + 1), 4: (N + 1 - k,)}[d], (N, k)
    for N in range(2, 61):
        psi = np.pad(waves(N)[0], ((0, 0), (0, 1)))            # the last column is ψ_{N+1} = 0
        for k in range(1, N + 1):
            u, v = psi[:, min(3 * k % (2 * N + 2), -3 * k % (2 * N + 2)) - 1], psi[:, k - 1]
            entry = np.abs(u[:-1] * v[1:] + u[1:] * v[:-1]).max()
            assert entry < 1e-12 if spacing(N, k) in (2, 3, 4) else entry > 1e-3, (N, k, entry)
    print("   N = 2 to 200, every wave: off the nodes one height on each sublattice exactly where d = 2, 3, 4; one height altogether where d = 2, 3")
    print("   and ψ_3k, folded back at N+1, is up to a sign ψ_k itself where d = 2, nothing where d = 3, the partner where d = 4, another wave everywhere else")
    print("   N = 2 to 60: no bond has an entry between ψ_k and ψ_3k exactly where d = 2, 3, 4")
    for N, k in ((7, 4), (8, 3), (7, 2), (9, 2), (7, 1)):
        psi = waves(N)[0][:, k - 1]
        print(f"   N = {N}, ψ_{k}, d = {spacing(N, k)}: ψ² / its largest value =", np.round(psi ** 2 / (psi ** 2).max(), 2) + 0.0)
    some = {N: [k for k in range(1, N + 1) if spacing(N, k) in (2, 3, 4)] for N in range(2, 13)}
    two = np.sin(np.pi * 2 * np.arange(1, 3) / 10) ** 2
    assert abs(two[1] / two[0] - 2.6) < 0.05                   # ψ_2 of nine: 1 : 2.6 : 2.6 : 1
    print("   the waves that close:", some)
    assert all(bool(some[N]) == ((N + 1) % 2 == 0 or (N + 1) % 3 == 0) for N in some) and max(map(len, some.values())) == 5


def check_bonds():
    print("2. First order of Σ ln α_j over the places off the nodes, one bond changed, light 0.05")
    for N in range(2, 13):
        psi, E = waves(N)
        H, row = hopping(N), {}
        for k in range(1, N + 1):
            got = np.array([first(H, one_bond(N, b), psi[:, k - 1]).sum() for b in range(N - 1)])
            keep = np.abs(psi[:, k - 1]) > 1e-9                # the same from the formula of the page
            tw = 4 * GAMMA * T * np.exp(-4 * GAMMA * T)
            want = np.zeros(N - 1)
            for m in range(1, N + 1):
                if m != k:
                    w = E[m - 1] - E[k - 1]
                    G = (2 * (1 - np.cos(w * T)) * np.exp(-4 * GAMMA * T) * tw).sum() / (tw ** 2).sum() / w
                    W = (psi[keep, m - 1] / psi[keep, k - 1]).sum()
                    want += G * W * (psi[:-1, m - 1] * psi[1:, k - 1] + psi[1:, m - 1] * psi[:-1, k - 1])
            assert np.abs(got - want).max() < 2e-3 * max(1, np.abs(want).max()), (N, k, got, want)
            closes = spacing(N, k) in (2, 3, 4)
            assert np.abs(got).max() < 1e-6 if closes else np.abs(got).max() > 0.1, (N, k, got)
            row[k] = np.abs(got).max()
        print(f"   N = {N:2d}: largest over the bonds " + "  ".join(f"ψ_{k} {v:.2f}" + "*" * (spacing(N, k) in (2, 3, 4)) for k, v in row.items() if 2 * k <= N + 1))
    print("   (* closes; ψ_{N+1-k} is as ψ_k)")
    nine = [first(hopping(9), one_bond(9, b), waves(9)[0][:, 1]).sum() for b in range(4)]
    print("   N = 9, ψ_2, two equal halves, by bond from the end inwards:", np.round(nine, 2) + 0.0)
    assert np.abs(np.subtract(nine, (-0.42, 0.83, -0.42, 0))).max() < 6e-3
    N, k = 7, 2
    vac, e = np.eye(2 ** N)[0], 1e-3
    rho = canvas.pure(vac, canvas.mode(N, k))
    half = lambda d: canvas.curves(canvas.chain(N) + d * canvas.bond(N, 1), rho, 20, canvas.bloch)
    base, up, down = (half(d)[:, :, :2] for d in (0, e, -e))
    L0, dL = (base ** 2).sum(2) / 2, ((up ** 2).sum(2) - (down ** 2).sum(2)) / (4 * e)
    at = [j for j in range(N) if k * (j + 1) % (N + 1)]
    gain = dL[:, at] / L0[:, at]
    print(f"   the whole density matrix, N = 7, ψ_2, bond (2,3): δL/L of one place up to {np.abs(gain).max():.2f} per unit of change, their sum at most {np.abs(gain.sum(1)).max():.0e} at any time;")
    now = dL[30] / L0[30].max()
    assert np.abs(now - (-0.58, -0.85, -0.37, 0, 1.10, 0.85, -0.15)).max() < 6e-3
    print("   at t = 3 the gain by place, per unit of change and measured by the highest place:", np.round(now, 2) + 0.0,
          f"odd places together {now[::2].sum():+.0e}, even ones {now[1::2].sum():+.0e}")
    sides = [np.abs(dL[:, s::2].sum(1) / L0.max(1)).max() for s in (0, 1)]
    assert np.abs(gain).max() > 0.5 and np.abs(gain.sum(1)).max() < 1e-4 and max(sides) < 1e-4


def gain_sum(H, V, psi, d=1e-4):
    """Σ_j g_j(t) in equal light: its largest size over the window."""
    keep = np.abs(psi) > 1e-9
    change = (lit(H + d * V, psi, STEADY) - lit(H - d * V, psi, STEADY)) / (2 * d)
    return np.abs((change[:, keep] / lit(H, psi, STEADY)[:, keep]).sum(1)).max()


def elementary(N):
    """Every change that moves one thing: an energy at one place, a real or an imaginary hopping between two."""
    for i in range(N):
        for j in range(i, N):
            for z in (1,) if i == j else (1, 1j):
                V = np.zeros((N, N), complex)
                V[i, j], V[j, i] = z, np.conj(z)
                yield i, j, z, V


def evolve(H, rho, rates, times, step=0.01):
    """The whole density matrix in light that changes in time and from site to site: dρ/dt = -i[H, ρ] + Σ_j γ_j(t)(Z_jρZ_j - ρ)."""
    N = int(np.log2(len(H)))
    bit = np.arange(2 ** N)[:, None] >> np.arange(N - 1, -1, -1) & 1
    apart = (bit[:, None] != bit[None]).astype(float)          # the sites where ket and bra differ
    move = lambda r, t: -1j * (H @ r - r @ H) - 2 * (apart @ rates(t)) * r
    out, t, rho = [canvas.bloch(rho)], 0.0, rho.astype(complex)
    for stop in times[1:]:
        while t < stop - 1e-9:
            a = move(rho, t)
            b = move(rho + step / 2 * a, t + step / 2)
            c = move(rho + step / 2 * b, t + step / 2)
            rho = rho + step / 6 * (a + 2 * b + 2 * c + move(rho + step * c, t + step))
            t += step
        out.append(canvas.bloch(rho))
    return np.array(out)


def check_light():
    print("   the whole density matrix in light that rises and flickers, each node in light of its own:")
    times, d = np.arange(0, 8.01, 0.5), 1e-3
    common = lambda t: 0.1 * (1 - np.exp(-t)) * (1 + 0.9 * np.sin(3 * t))
    fine = np.linspace(0, times[-1], 8001)
    Lam = np.interp(times, fine, 4 * np.r_[0, np.cumsum((common(fine)[1:] + common(fine)[:-1]) / 2 * np.diff(fine))])
    for N, k in ((3, 1), (5, 2), (5, 3), (5, 1)):
        node = np.array([k * j % (N + 1) == 0 for j in range(1, N + 1)])
        rates = lambda t: np.where(node, 0.3 * (1 + np.arange(N) % 3) * (t > 2), common(t))
        rho = canvas.pure(np.eye(2 ** N)[0], canvas.mode(N, k))
        half = lambda e, b: (evolve(canvas.chain(N) + e * canvas.bond(N, b), rho, rates, times)[:, :, :2] ** 2).sum(2)[:, ~node] / 2
        base = half(0, 0)
        want = waves(N)[0][~node, k - 1] ** 2 / 2 * np.exp(-Lam)[:, None]
        assert np.abs(base - want).max() < 1e-5                # L_j = ½ψ_k(j)² e^{-Λ}, Λ = 4∫γ
        gains = [(half(d, b) - half(-d, b)) / (2 * d) / base for b in range(N // 2)]
        sums = [np.abs(g.sum(1)).max() for g in gains]
        print(f"     N = {N}, ψ_{k}: single gains up to {max(np.abs(g).max() for g in gains):.1f}, their sum at most {max(sums):.0e}")
        assert max(sums) < 1e-4 if spacing(N, k) < 5 else max(sums) > 0.1


def check_needs():
    print("3. What the closure needs")
    for N, k in ((7, 4), (8, 3), (7, 2), (11, 3)):
        psi, H, seen = waves(N)[0], hopping(N), []
        for i, j, z, V in elementary(N):
            size, entry = gain_sum(H, V, psi[:, k - 1]), abs(psi[:, N - k] @ V @ psi[:, k - 1])
            assert spacing(N, k) < 4 or entry < 1e-12 or entry > 0.05
            closes = spacing(N, k) < 4 or entry < 1e-12        # one height needs the total alone, two need the partner's zero
            assert size < 1e-5 if closes else size > 0.1, (N, k, i, j, z, size, entry)
            assert closes or not (z == 1 and (j - i) % 2)      # a real hopping between an odd and an even place always closes
            assert i != j or spacing(N, k) < 4 or closes == (k * (i + 1) % (N + 1) == 0)   # an energy only at a node
            seen.append(closes)
        print(f"   N = {N}, ψ_{k}, d = {spacing(N, k)}: {sum(seen)} of {len(seen)} single changes close at every time"
              + (", exactly those without an entry between ψ_k and its partner" if spacing(N, k) == 4 else ""))
    row = lambda N, k, loss: np.array([first(hopping(N), one_bond(N, b), waves(N)[0][:, k - 1], loss).sum() for b in range(N - 1)])
    for N, k in ((7, 2), (7, 4), (8, 3), (11, 3)):
        node = np.array([k * j % (N + 1) == 0 for j in range(1, N + 1)])
        at_nodes, at_end = GAMMA * np.ones(N), GAMMA * np.ones(N)
        at_nodes[node], at_end[0] = np.linspace(0, 0.4, node.sum() + 2)[1:-1], 2 * GAMMA
        at_nodes[np.flatnonzero(node)[0]] = 0.3
        got = [np.abs(row(N, k, light)).max() for light in (at_nodes, at_end)]
        print(f"   N = {N}, ψ_{k}, largest over the bonds: other light on the nodes {got[0]:.0e}, twice the light on the first place {got[1]:.2f}")
        assert (not node.any() or got[0] < 1e-6) and got[1] > 0.1
    check_light()
    print("   a finite change, N = 7, Σ ln α_j of the lit half by the best rescaling, δJ = -0.1, -0.05, 0.05, 0.1:")
    for k in (2, 4):
        keep = [j for j in range(7) if k * (j + 1) % 8]
        for b in (0, 1, 2):
            read = lambda d, window: canvas.letters(canvas.one_excitation(7, canvas.sine(7, k), b, d, window))["½(x²+y²)"][:, keep]
            s = np.array([np.log(canvas.rescaling(read(0, 80), read(d, 20))[0]).sum() for d in (-0.1, -0.05, 0.05, 0.1)])
            print(f"     ψ_{k}, bond {b + 1}: {np.round(s, 3)}")
            assert 0.02 < s[[0, 3]].min() and s[[0, 3]].max() < 0.1 and np.abs(s[1:3] / s[[0, 3]] - 0.25).max() < 0.03
    purity = lambda k, d, window=20: canvas.letters(canvas.one_excitation(7, canvas.sine(7, k), 0, d, window))["P"]
    whole = [canvas.first_order(purity(k, 0), purity(k, 1e-3), purity(k, -1e-3), 1e-3).sum() for k in range(1, 8)]
    print("   the whole purity, N = 7, first order at the end bond, ψ_1 to ψ_7:", np.round(whole, 2))
    assert np.argmax(whole) == 3 and abs(whole[3] - 2.1) < 0.05 and max(whole[:3] + whole[4:]) < 1


def check_elsewhere():
    print("4. Away from the chain")
    star = np.zeros((5, 5))
    star[0, 1:] = star[1:, 0] = 1
    top = np.abs(np.linalg.eigh(star)[1][:, -1])
    still = np.ones(6) / 6 ** 0.5
    for name, H, psi, bond in (("a ring of six, the uniform wave", hopping(6, ring=True), still, one_bond(6, 0)),
                               ("a star of four leaves, its top wave", star, top, np.where(np.add.outer(range(5), range(5)) == 1, 1.0, 0))):
        f = first(H, bond, psi)
        print(f"   {name}, heights {np.round(psi ** 2, 3)}: first orders by place {np.round(f, 2)}, sum {f.sum():+.0e}")
        assert np.abs(f).max() > 0.1 and abs(f.sum()) < 1e-6
    warm = star + np.diag([1.0, 0, 0, 0, 0])
    f = first(warm, np.where(np.add.outer(range(5), range(5)) == 1, 1.0, 0), np.abs(np.linalg.eigh(warm)[1][:, -1]))
    print(f"   the same star with an energy in the middle: sum {f.sum():+.2f}")
    assert abs(f.sum()) > 0.1
    turned = np.zeros((5, 5), complex)                         # two sides of two and three places, strengths 1 + 2iM
    turned[:2, 2:] = 1 + 2j * np.array([[1, -1, 0], [-1, 1, 0]])
    turned = turned + turned.conj().T
    wave = np.array([1 / 4, 1 / 4, 1 / 6, 1 / 6, 1 / 6]) ** 0.5
    assert np.abs(turned @ wave - 6 ** 0.5 * wave).max() < 1e-12
    bond = np.zeros((5, 5), complex)
    bond[0, 2], bond[2, 0] = turned[0, 2], turned[2, 0]
    size = [gain_sum(turned, V, wave) for V in (bond, bond.real)]
    print(f"   two sides of two and three places, bonds with an imaginary part, the sum of the gains: one bond made stronger {size[0]:.2f}, its real part alone {size[1]:.0e}")
    assert size[0] > 0.1 and size[1] < 1e-5
    f = first(hopping(6), one_bond(6, 0), still)
    print(f"   one height but no eigenwave, the uniform start on an open chain of six: sum {f.sum():+.2f}")
    assert abs(f.sum()) > 0.1


if __name__ == "__main__":
    check_heights()
    check_bonds()
    check_needs()
    check_elsewhere()
