"""Gates for docs/proofs/TIME_IRREVERSIBILITY_EXCLUSION.md: the numbers its text and tables print, recomputed.

  * Section 7: the information window t = p ln(10) / d_max with d_max = 2 N gamma, digit by digit in both tables.
  * Step 3, Step 4 and the opening: the anti-commutator of the Hamiltonian part and the centred dissipator, its
    share of ||L_c^2||, its normalized size, the entries of L_H by the sum of their XY weights, and the commutator.
  * Step 5: the reduced map of two qubits whose third is traced out. With Ising bonds the pairing is an identity,
    checked in exact arithmetic; with Heisenberg bonds the distance to the best pairing is printed and compared, for
    no noise, external dephasing and the four mechanisms on the third qubit, with what comes back of the trace
    distance; docs/proofs/INCOMPLETENESS_PROOF.md prints the same runs.

No producer is imported. Run with an explicit path
(python -m pytest simulations/tests/test_time_irreversibility_page.py).
"""
from __future__ import annotations

import itertools
import os
import re
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment

ROOT = Path(os.environ.get("RCPSI_REPO_ROOT", Path(__file__).resolve().parents[2]))
PAULI = {"I": np.eye(2, dtype=complex), "X": np.array([[0, 1], [1, 0]], dtype=complex),
         "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1.0, -1.0]).astype(complex)}
CHAIN = {n: [(k, k + 1) for k in range(n - 1)] for n in (2, 3, 4)}


def page() -> str:
    return (ROOT / "docs/proofs/TIME_IRREVERSIBILITY_EXCLUSION.md").read_text(encoding="utf-8")


def string(letters) -> np.ndarray:
    out = np.eye(1, dtype=complex)
    for letter in letters:
        out = np.kron(out, PAULI[letter])
    return out


def bonds(n, pairs, letters="XYZ") -> np.ndarray:
    return sum(string([letter if k in pair else "I" for k in range(n)]) for pair in pairs for letter in letters)


# ------------------------------------------------------------------------------------------ Section 7
def test_the_information_window():
    text = page()
    rows = re.findall(r"^\| (\d) \| (0\.\d\d) \| (\d+) J⁻¹ \| (\d+) J⁻¹ \| (\d+) J⁻¹ \|$", text, re.M)
    gamma, digits = 0.05, (16, 34)
    assert "t_max = p · ln(10) / d_max" in text and "d_max = 2Nγ" in text
    assert f"({digits[0]} for\n64-bit, {digits[1]} for 128-bit below)" in text
    assert rows == [(str(n), f"{2 * n * gamma:.2f}", *(f"{p * np.log(10) / (2 * n * gamma):.0f}" for p in digits),
                     f"{5 / (2 * gamma):.0f}") for n in range(2, 7)]
    # ten qubits at 1e9 per second in nanoseconds, and 1e23 of them at the same rate
    fast = 2 * 10 * 1e9
    assert "| N=10 qubits, γ=10⁹ s⁻¹ | 2×10¹⁰ s⁻¹ | " + " | ".join(f"{1e9 * p * np.log(10) / fast:.0f} ns" for p in digits) + " |" in text
    fast = 2 * 1e23 * 1e9
    assert "| Macroscopic (N~10²³), same γ | 2×10³² s⁻¹ | " + " | ".join(f"{1e31 * p * np.log(10) / fast:.0f}×10⁻³¹ s" for p in digits) + " |" in text
    assert round(np.log10(fast / np.log(10))) == 32 and "takes about 10³² digits of precision" in text
    assert f"{np.log(10):.1f} times the coherence\ntime T₂ = 1/(2γ)" in text


# ------------------------------------------------------------------------------------------ Steps 3 and 4
def parts(n, J, gamma):
    """(L_H, centred dissipator, XY weights) in the Pauli basis; both are real there up to the factor i of L_H."""
    names = list(itertools.product("IXYZ", repeat=n))
    basis = np.array([string(name) for name in names])
    H = J * bonds(n, CHAIN[n])
    moved = -1j * (H @ basis - basis @ H)
    L_H = np.einsum("aij,bji->ab", basis, moved) / 2 ** n
    weight = np.array([sum(letter in "XY" for letter in name) for name in names])
    return L_H, np.diag(-2.0 * gamma * weight + n * gamma), weight


def test_the_anticommutator_and_its_table():
    text = page()
    norm = np.linalg.norm
    for n, row in ((2, "| 2 | **{:.2f}%** (exact) | {{2}} | 24/24 (100%) |"), (3, "| 3 | **{:.2f}%** | {{2, 4}} | 0/192 (0%) |"),
                   (4, "| 4 | **{:.2f}%** | {{2, 4, 6}} | 576/1152 (50%) |")):
        L_H, cooling, weight = parts(n, 1.0, 0.05)
        cross = L_H @ cooling + cooling @ L_H
        centred = L_H + cooling
        assert row.format(100 * norm(cross) / norm(centred @ centred)) in text
        a, b = np.nonzero(np.abs(L_H) > 1e-12)
        sums = weight[a] + weight[b]
        shown = re.search(rf"^\| {n} \| .*\| \{{([\d, ]+)\}} \| (\d+)/(\d+) ", text, re.M)
        assert sorted(set(sums.tolist())) == [int(v) for v in shown.group(1).split(", ")]
        assert (int((sums == n).sum()), len(sums)) == (int(shown.group(2)), int(shown.group(3)))
        size = norm(cross) / (norm(L_H) * norm(cooling))
        assert abs(size - np.sqrt((n - 2) / (n * 4.0 ** (n - 1)))) < 1e-14
        # the plain Frobenius inner product of the two parts is zero at every N
        assert abs(np.vdot(L_H, cooling)) < 1e-12
    assert "= 1/√48" in text and "R(N) = √((N-2)/(N·4^(N-1)))" in text
    L_H, cooling, _ = parts(2, 1.0, 1.0)
    assert abs(norm(L_H @ cooling - cooling @ L_H) - 16 * np.sqrt(2)) < 1e-12 and "= 16√2 ≈ 22.6 there at J = γ = 1" in text


# ------------------------------------------------------------------------------------------ Step 5
START = {"|0⟩": np.diag([1.0, 0.0]), "fully mixed": np.eye(2) / 2, "|+⟩": np.ones((2, 2)) / 2}


def test_the_ising_exception_is_an_identity():
    t, g = sp.symbols("t gamma", positive=True)
    spins = list(itertools.product((1, -1), repeat=2))

    def factor(a, b, third):
        """What Z1Z2 + Z2Z3 and dephasing at rate gamma on qubits 1 and 2 do to |a><b|, with qubit 3 traced out."""
        turn = sum(sp.Rational(1, 2) * sp.exp(-sp.I * t * (a[0] * a[1] - b[0] * b[1] + z * (a[1] - b[1]))) for z in third) * 2 / len(third)
        return turn * sp.exp(-2 * g * t * sum(x != y for x, y in zip(a, b)))

    one_number = sp.cos(2 * t) * sp.exp(-4 * g * t)
    for a, b in itertools.product(spins, repeat=2):
        partner = tuple(-s for s in b), a
        product = factor(a, b, (1, -1)) * factor(*partner, (1, -1))
        assert sp.simplify((product - one_number).rewrite(sp.exp).expand()) == 0
        assert (a[1] != b[1]) + (partner[0][1] != partner[1][1]) == 1  # each pair holds one coherence of qubit 2
    # with the third qubit in |0> the same pairing gives no common number
    assert len({sp.simplify(factor(a, b, (1,)) * factor(tuple(-s for s in b), a, (1,))) for a, b in itertools.product(spins, repeat=2)}) > 1
    assert ("with the Ising bonds Z₁Z₂ + Z₂Z₃ and the third qubit fully mixed or in |+⟩, the eigenvalues of the reduced map on qubits 1 "
            "and 2 pair exactly, each pair multiplying to the same number (at t = 5 a negative one; the distances above allow that too)"
            ) in " ".join(page().split())
    assert one_number.subs({t: 5, g: 0}).evalf() < 0


def generator(H, jumps):
    """The Lindblad generator on row-major vectors, `jumps` as pairs of an operator and its rate."""
    one = np.eye(len(H))
    L = -1j * (np.kron(H, one) - np.kron(one, H.T))
    for jump, rate in jumps:
        count = jump.conj().T @ jump
        L = L + rate * (np.kron(jump, jump.conj()) - (np.kron(count, one) + np.kron(one, count.T)) / 2)
    return L


def reduced_map(H, lit, third, t):
    """The map of qubits 1 and 2 after time t with dephasing at rate `lit` on both."""
    return traced(generator(H, [(string(letters), lit) for letters in ("ZII", "IZI")]), third, t)


def traced(L, third, t):
    """The 16 x 16 map of qubits 1 and 2 after time t, qubit 3 starting in `third`."""
    U, out = expm(L * t), np.zeros((16, 16), dtype=complex)
    for k in range(16):
        unit = np.zeros(16, dtype=complex)
        unit[k] = 1.0
        whole = (U @ np.kron(unit.reshape(4, 4), third).reshape(64)).reshape(4, 2, 4, 2)
        out[:, k] = np.einsum("ikjk->ij", whole).reshape(16)
    return out


def distance_to_pairing(channel, t):
    """The largest gap of the best pairing of the rates log(mu)/t about one centre, the frequencies read modulo 2 pi/t.

    The centre is minimised over, and the common product of a pair may have either sign."""
    rates, period = np.log(np.linalg.eigvals(channel)) / t, 2 * np.pi / t
    sums = rates[:, None] + rates[None, :]

    def gap(centre):
        miss = sums - 2 * centre
        miss = np.abs(miss.real + 1j * ((miss.imag + period / 2) % period - period / 2))
        row, column = linear_sum_assignment(miss)
        return miss[row, column].max()

    best = np.inf
    for turn in (0.0, 0.5j * np.pi / t):
        grid = np.concatenate([np.linspace(-1.2, 0.4, 801), sums.real.ravel() / 2])
        centre = grid[int(np.argmin([gap(c + turn) for c in grid]))]
        for step in (2e-3, 1e-4, 1e-5):
            near = np.linspace(centre - step, centre + step, 41)
            centre = near[int(np.argmin([gap(c + turn) for c in near]))]
        best = min(best, gap(centre + turn))
    return best


def test_the_heisenberg_bonds_do_not_pair():
    text, t = " ".join(page().split()), 5.0
    H = bonds(3, [(0, 1), (1, 2), (0, 2)])
    dark, lit = ({name: distance_to_pairing(reduced_map(H, rate, start, t), t) for name, start in START.items()} for rate in (0.0, 0.1))
    assert (f"(Heisenberg bonds on all three pairs, the third qubit starting in |0⟩, t = 5) gives {dark['|0⟩']:.3f} with **no noise at all** "
            f"and {lit['|0⟩']:.3f} with **external** dephasing") in text
    assert min(min(dark.values()), min(lit.values())) > 0.03 and "the Heisenberg bonds fail from these two starts as well" in text
    # the same yardstick reads the Ising exception, and a third qubit that is not coupled at all, as pairing
    ising = bonds(3, [(0, 1), (1, 2)], "Z")
    for name in ("fully mixed", "|+⟩"):
        assert max(distance_to_pairing(reduced_map(ising, rate, START[name], t), t) for rate in (0.0, 0.1)) < 1e-13
    assert distance_to_pairing(reduced_map(bonds(3, [(0, 1)]), 0.1, START["|0⟩"], t), t) < 1e-13
    assert distance_to_pairing(reduced_map(ising, 0.1, START["|0⟩"], t), t) > 0.1


RAISE = np.array([[0, 0], [1, 0]], dtype=complex)  # |1><0|


def test_the_four_mechanisms_and_what_returns():
    H, third = bonds(3, [(0, 1), (1, 2), (0, 2)]), lambda jump, rate: (np.kron(np.eye(4), jump), rate)
    runs = {"damping": (H, [third(RAISE, 0.1)]), "detuning": (H + 10 * string("IIZ"), []),
            "bath": (H, [third(RAISE, 0.1), third(RAISE.T, 0.05)]), "X+Y": (H, [third(PAULI["X"], 0.1), third(PAULI["Y"], 0.1)]), "none": (H, [])}
    runs = {name: generator(*run) for name, run in runs.items()}
    miss = {name: distance_to_pairing(traced(L, START["|0⟩"], 5.0), 5.0) for name, L in runs.items()}
    # Bell starts of qubits 1 and 2 beside |0>, on the 400 points up to t = 20
    plus, minus = (np.kron(np.array([1, 0, 0, sign]) / np.sqrt(2), [1, 0]) for sign in (1, -1))
    pair = lambda whole: np.einsum("ikjk->ij", whole.reshape(4, 2, 4, 2))
    returned, purity, bell, lowest, highest = {}, {}, {}, {}, {}
    for name, L in runs.items():
        step, state, other, apart, mixed = expm(L * 20 / 399), np.outer(plus, plus).ravel(), np.outer(minus, minus).ravel(), [], []
        for k in range(400):
            left, right = pair(state), pair(other)
            apart.append(np.abs(np.linalg.eigvalsh(left - right)).sum() / 2)
            mixed.append(np.trace(left @ left).real)
            if k < 399:
                state, other = step @ state, step @ other
        rises = np.diff(apart)
        returned[name], purity[name], bell[name] = rises[rises > 0].sum(), mixed[-1], abs(left[0, 3])
        lowest[name], highest[name] = min(mixed), max(mixed[20:])  # after the start, from t = 1 on
    assert highest["none"] > 0.995  # the page prints it as 1
    assert all(returned[name] < returned["none"] for name in runs if name != "none")
    text = " ".join(page().split())
    for printed in (f"the worst pair stays {miss['damping']:.3f}, {miss['bath']:.3f} and {miss['X+Y']:.3f} apart for damping, bath and X+Y "
                    f"dephasing (detuning, the fourth mechanism, {miss['detuning']:.4f})",
                    f"come to {returned['damping']:.1f} for damping, {returned['bath']:.1f} for the bath, {returned['X+Y']:.1f} for X+Y dephasing "
                    f"and {returned['detuning']:.1f} for detuning,",
                    f"With no noise at all they come to {returned['none']:.1f}: what returns comes through the coupling, and each mechanism lowers it."):
        assert printed in text, printed
    # detuning leaves the pair's map almost one single unitary: the largest weight of its Choi matrix
    for t in (5.0, 20.0):
        choi = traced(runs["detuning"], START["|0⟩"], t).reshape(4, 4, 4, 4).transpose(0, 2, 1, 3).reshape(16, 16) / 4
        assert np.linalg.eigvalsh((choi + choi.conj().T) / 2)[-1] > 0.98
    other_page = " ".join((ROOT / "docs/proofs/INCOMPLETENESS_PROOF.md").read_text(encoding="utf-8").split())
    for printed in (f"falls from 1.000000 to {purity['damping']:.6f} (amplitude damping), {purity['bath']:.6f} (thermal bath) and "
                    f"{purity['X+Y']:.6f} (X+Y dephasing) by t = 20 at J = 1 and rate 0.1 (with a stable Q3 it swings between {lowest['none']:.2f} "
                    f"and {highest['none']:.0f})",
                    f"falls from 0.500000 to {bell['damping']:.6f}, {bell['bath']:.6f} and {bell['X+Y']:.6f}.",
                    f"Only detuning leaves the purity near one ({purity['detuning']:.6f} there, never below {np.floor(100 * lowest['detuning']) / 100:.2f})",
                    f"and detuning, a field of 10 on Q3, comes near, {miss['detuning']:.4f};",
                    f"internal mechanisms give {miss['damping']:.3f}, {miss['bath']:.3f} and {miss['X+Y']:.3f} (the damping jump built as |1⟩⟨0|"):
        assert printed in other_page, printed
