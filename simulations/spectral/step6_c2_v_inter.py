"""V_inter on the block (1, 2): the singular values of its two R-parity blocks.

V_inter couples the coherences |a><b| with one flipped site (HD = 1) to those with three
(HD = 3). This script keeps only the coherences between popcount 1 and popcount 2, the c = 2
block of RCPsiSquared.Core/F86/JordanWigner/JwBlockBasis. At even N the two R-blocks have the
same singular values: V_inter never mixes an even flipped site with an odd one, and the
reflection exchanges the two kinds (experiments/spectral/SLOW_MODE_R_PARITY.md, Step 6). At
N = 3 and 5 the largest ones differ. For the top pair (u, v) of each R-block it also prints the
diagonal d1 = <u, [H, u]>, d3 = <v, [H, v]> that the hopping adds to the rates -2 gamma, -6 gamma
in the 2x2 L_eff, and how close the two levels come over real Q, read as eigenvalues of L on the pair.
A top pair taken from one of the two halves (flipped site even, or odd) has d1 = d3 = 0, so its levels
meet at 2 / sigma_0 at every N.

The 2x2 is a cut out of L. For each R-block the script prints how much of [H, .] leads out of the pair and how
far the nearest level of L stands from -4 gamma at Q = 2 / sigma_0.

Asserted for each N: the reflection does not mix the two R-blocks; at even N their lists of singular
values are equal; at N = 3 and 5 the first ones differ, and the larger is the one of
docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md, sigma_0^2 = 6 and 5 + sqrt(7); a pair of one half meets.
Exactly, in whole numbers: the sign of a coherence, (-1)^(sum of the flipped sites), turns [H, .] into
-[H, .], so with the real rates on the diagonal L goes over into its complex conjugate; the reflection turns
this sign at even N and keeps it at odd N. The pair is closed at N = 3 in the R-odd block and nowhere else here.

Run: python simulations/spectral/step6_c2_v_inter.py
"""
import sys

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

PAULI = [
    np.array([[1, 0], [0, 1]], dtype=complex),
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]


def pauli_string(alpha):
    result = PAULI[alpha[0]]
    for a in alpha[1:]:
        result = np.kron(result, PAULI[a])
    return result


def reverse_bits(b, n):
    out = 0
    for i in range(n):
        if (b >> i) & 1:
            out |= 1 << (n - 1 - i)
    return out


def analyse(N, J_ref=1.0):
    dim = 2 ** N
    pc1_states = sorted([s for s in range(dim) if bin(s).count('1') == 1])
    pc2_states = sorted([s for s in range(dim) if bin(s).count('1') == 2])

    hd1_c2_ops = []
    for p1 in pc1_states:
        for p2 in pc2_states:
            if bin(p1 ^ p2).count('1') == 1:
                hd1_c2_ops.append((p1, p2))
    hd3_c2_ops = []
    for p1 in pc1_states:
        for p2 in pc2_states:
            if bin(p1 ^ p2).count('1') == 3:
                hd3_c2_ops.append((p1, p2))

    H = np.zeros((dim, dim), dtype=complex)
    for l in range(N - 1):
        for axis in (1, 2):
            op = [0] * N
            op[l] = axis
            op[l + 1] = axis
            H += (J_ref / 2) * pauli_string(op)

    V_inter = np.zeros((len(hd1_c2_ops), len(hd3_c2_ops)), dtype=complex)
    for i, (a, b) in enumerate(hd1_c2_ops):
        for j, (p1, p2) in enumerate(hd3_c2_ops):
            val = complex(0)
            if b == p2:
                val += H[a, p1]
            if a == p1:
                val -= H[p2, b]
            V_inter[i, j] = -1j * val

    hd1_idx = {op: i for i, op in enumerate(hd1_c2_ops)}
    hd3_idx = {op: i for i, op in enumerate(hd3_c2_ops)}

    R_hd1 = np.zeros((len(hd1_c2_ops), len(hd1_c2_ops)), dtype=float)
    for i, (p1, p2) in enumerate(hd1_c2_ops):
        rp1, rp2 = reverse_bits(p1, N), reverse_bits(p2, N)
        j = hd1_idx[(rp1, rp2)]
        R_hd1[j, i] = 1.0

    R_hd3 = np.zeros((len(hd3_c2_ops), len(hd3_c2_ops)), dtype=float)
    for i, (p1, p2) in enumerate(hd3_c2_ops):
        rp1, rp2 = reverse_bits(p1, N), reverse_bits(p2, N)
        j = hd3_idx[(rp1, rp2)]
        R_hd3[j, i] = 1.0

    r_hd1_vals, r_hd1_vecs = np.linalg.eigh(R_hd1)
    r_hd3_vals, r_hd3_vecs = np.linalg.eigh(R_hd3)
    even_hd1 = r_hd1_vecs[:, np.abs(r_hd1_vals - 1) < 1e-6]
    odd_hd1 = r_hd1_vecs[:, np.abs(r_hd1_vals + 1) < 1e-6]
    even_hd3 = r_hd3_vecs[:, np.abs(r_hd3_vals - 1) < 1e-6]
    odd_hd3 = r_hd3_vecs[:, np.abs(r_hd3_vals + 1) < 1e-6]

    # the whole block: [H, .] at J = 1, the sign of a coherence, and the reflection as a permutation
    ops = hd1_c2_ops + hd3_c2_ops
    index = {op: i for i, op in enumerate(ops)}
    C = np.zeros((len(ops), len(ops)))
    for (a, b), j in index.items():
        for (p1, p2), i in index.items():
            C[i, j] = (H[p1, a].real if p2 == b else 0.0) - (H[b, p2].real if p1 == a else 0.0)
    sign = np.array([(-1) ** sum(l for l in range(N) if (a >> l ^ b >> l) & 1) for a, b in ops])
    mirror = [index[(reverse_bits(a, N), reverse_bits(b, N))] for a, b in ops]
    assert (C == np.round(C)).all() and np.abs(C).sum() > 0, "[H, .] is not in whole numbers"
    assert (sign[:, None] * C * sign[None, :] == -C).all(), "a hop keeps the sign of a coherence"
    assert (sign[mirror] == (sign if N % 2 else -sign)).all(), "the reflection and the sign"
    rates = np.diag([-2.0] * len(hd1_c2_ops) + [-6.0] * len(hd3_c2_ops))

    def cut(x1, x3, side1, side3, s0):
        """What [H, .] leads out of the pair, and the distance of L's nearest level in this R-block to -4 at Q = 2 / s0."""
        W = np.block([[side1, np.zeros((side1.shape[0], side3.shape[1]))], [np.zeros((side3.shape[0], side1.shape[1])), side3]])
        pair = np.zeros((len(ops), 2), dtype=complex)
        pair[:len(hd1_c2_ops), 0], pair[len(hd1_c2_ops):, 1] = x1, x3
        moved = C @ pair
        levels = np.linalg.eigvals(W.T @ (rates - 1j * 2 / s0 * C) @ W)
        return np.linalg.norm(moved - pair @ (pair.conj().T @ moved)), np.abs(levels + 4).min()

    V_pp = even_hd1.T @ V_inter @ even_hd3
    V_mm = odd_hd1.T @ V_inter @ odd_hd3
    V_pm = even_hd1.T @ V_inter @ odd_hd3
    V_mp = odd_hd1.T @ V_inter @ even_hd3

    s_pp = np.linalg.svd(V_pp, compute_uv=False)
    s_mm = np.linalg.svd(V_mm, compute_uv=False)

    def diagonal(ops, idx, x):
        """<x, [H, x]> for x a vector on the operators |a><b| of ops (H is real)."""
        M = np.zeros((len(ops), len(ops)))
        for (a, b), j in idx.items():
            for (p1, p2), i in idx.items():
                M[i, j] = (H[p1, a].real if p2 == b else 0.0) - (H[b, p2].real if p1 == a else 0.0)
        return float((x.conj() @ M @ x).real)

    def two_by_two(V, side1, side3):
        """The top pair of V: d1, d3, and how close the two levels of L on it come, in units of gamma, and where."""
        U, s, Wh = np.linalg.svd(V)
        x1, x3 = side1 @ U[:, 0], side3 @ Wh[0].conj()
        d1, d3 = diagonal(hd1_c2_ops, hd1_idx, x1), diagonal(hd3_c2_ops, hd3_idx, x3)
        Q = np.append(np.linspace(0.3, 1.5, 120001), 2 / s[0])
        L = np.zeros((len(Q), 2, 2), dtype=complex)
        L[:, 0, 0], L[:, 1, 1] = -2 - 1j * Q * d1, -6 - 1j * Q * d3
        L[:, 0, 1], L[:, 1, 0] = Q * (x1.conj() @ V_inter @ x3), Q * (x3.conj() @ V_inter.T @ x1)
        levels = np.linalg.eigvals(L)
        distance = np.abs(levels[:, 0] - levels[:, 1])
        i = int(np.argmin(distance))
        return (d1, d3, distance[i], Q[i]) + tuple(cut(x1, x3, side1, side3, s[0]))

    # the halves of Step 6: HD-1 operators by the parity of the flipped site, HD-3 operators opposite in the
    # sign (-1)^(sum of the occupied sites)
    def gauge(ops):
        return np.array([(-1) ** sum(l for l in range(N) if (a >> l ^ b >> l) & 1) for a, b in ops])

    halves = {}
    for sign in (1, -1):
        side1 = np.eye(len(hd1_c2_ops))[:, gauge(hd1_c2_ops) == sign]
        side3 = np.eye(len(hd3_c2_ops))[:, gauge(hd3_c2_ops) == -sign]
        if side3.shape[1]:
            halves[sign] = two_by_two(side1.T @ V_inter @ side3, side1, side3)[:4]

    return {
        "halves": halves,
        "N": N,
        "hd1_c2_dim": len(hd1_c2_ops),
        "hd3_c2_dim": len(hd3_c2_ops),
        "even_hd1": even_hd1.shape[1],
        "odd_hd1": odd_hd1.shape[1],
        "even_hd3": even_hd3.shape[1],
        "odd_hd3": odd_hd3.shape[1],
        "V_pp_norm": np.linalg.norm(V_pp),
        "V_mm_norm": np.linalg.norm(V_mm),
        "V_cross_norm": np.linalg.norm(V_pm) + np.linalg.norm(V_mp),
        "s_pp": s_pp,
        "s_mm": s_mm,
        "top_pp": two_by_two(V_pp, even_hd1, even_hd3),
        "top_mm": two_by_two(V_mm, odd_hd1, odd_hd3),
    }


LARGEST_SQUARED = {3: 6.0, 5: 5 + np.sqrt(7)}

for N in [3, 4, 5, 6, 8]:
    r = analyse(N)
    print(f"\n# N = {N}")
    print(f"#   c=2 HD=1 dim: {r['hd1_c2_dim']}, HD=3 dim: {r['hd3_c2_dim']}")
    print(f"#   R-even HD=1: {r['even_hd1']}, R-odd HD=1: {r['odd_hd1']}")
    print(f"#   R-even HD=3: {r['even_hd3']}, R-odd HD=3: {r['odd_hd3']}")
    print(f"#   ‖V_++‖_F = {r['V_pp_norm']:.4f}, ‖V_--‖_F = {r['V_mm_norm']:.4f}")
    print(f"#   ‖V_cross‖_F = {r['V_cross_norm']:.2e}")
    assert r['V_cross_norm'] < 1e-14, "V_inter mixes the two R-blocks"
    n_show = min(6, len(r['s_pp']))
    print(f"#   Top σ V_++: {[f'{s:.4f}' for s in r['s_pp'][:n_show]]}")
    n_show_m = min(6, len(r['s_mm']))
    print(f"#   Top σ V_--: {[f'{s:.4f}' for s in r['s_mm'][:n_show_m]]}")
    print(f"#   |σ_0⁺ − σ_0⁻| = {abs(r['s_pp'][0] - r['s_mm'][0]):.6e}")
    if N % 2 == 0:
        assert len(r['s_pp']) == len(r['s_mm']) and np.abs(r['s_pp'] - r['s_mm']).max() < 1e-13, "even N: two lists"
    else:
        assert r['s_pp'][0] - r['s_mm'][0] > 0.01, "odd N: the largest ones agree"
        assert abs(r['s_pp'][0] ** 2 - LARGEST_SQUARED[N]) < 1e-13, "sigma_0 is not the one of the chain"
    for name, key in (("even", "top_pp"), ("odd ", "top_mm")):
        d1, d3, dist, at, out, away = r[key]
        print(f"#   R-{name}: d1 = {d1:+.4f}, d3 = {d3:+.4f}, levels closest at Q = {at:.4f}: {dist:.4f} gamma")
        print(f"#           out of the pair: {out:.3f} J; L's nearest level to -4 gamma at Q = 2/σ_0: {away:.2f} gamma away")
        if N == 3 and key == "top_mm":
            assert out < 1e-14 and away < 1e-6, "N = 3, R-odd: the pair is closed"
        else:
            assert out > 0.9 and away > 0.7, "the pair is closed, or L has a level near it"
    for sign, (d1, d3, dist, at) in r["halves"].items():
        print(f"#   one half, flipped site {'even' if sign > 0 else 'odd '}: d1 = {d1:.1e}, d3 = {d3:.1e}, "
              f"levels closest at Q = {at:.4f}: {dist:.1e} gamma")
        assert max(abs(d1), abs(d3)) < 1e-12 and dist < 1e-6, "a pair of one half does not meet"
