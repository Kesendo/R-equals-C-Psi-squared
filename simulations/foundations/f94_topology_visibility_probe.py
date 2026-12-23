#!/usr/bin/env python3
"""F94 topology visibility probe: when does F94 see K_4 vs ring vs chain?

Investigates the question: F50's per-weight count sees K_4's extra bonds
over the ring at N=4, 36 commuting operators of weight 2 against 23. F94's sym3 matrix
element on |0+0+⟩ pair (0,2) is a different observable on the same algebra.
Does F94 see the same K_4 vs ring topology dependence?

Findings (2026-05-17):

  (1) For F94's canonical lens (|0+0+⟩, pair (0,2)), K_4 and ring give the same
      sym3 matrix elements, and exactly so: K_4's two extra bonds are a constant
      plus the swaps 0<->2 and 1<->3, both symmetries of the ring and of the state,
      so the whole state evolves alike (docs/proofs/PROOF_F94_BORN_DOMINANT_FOUR_THIRDS.md,
      "Diagnostic application"). The run reads it to 1e-9.

  (2) Ring |10> slope -16/9, while chain |10> slope -4/3: the slope depends on
      the graph.

  (3) Two states that at least one of those swaps moves, |++00⟩ on pair (0,2) and |10+0⟩ on
      pair (0,1), tell K_4 from the ring: two of the four outcomes shift by equal
      and opposite integers, 3 at |01⟩ and |10⟩ for the first, 1 at |00⟩ and |10⟩
      for the second.

F50's count at weight 2 depends on no state and tells the same two graphs apart by 13.
"""
from __future__ import annotations

import sys
import numpy as np

PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


def two_site(N, i, j, a, b):
    out = np.array([[1]], dtype=complex)
    for k in range(N):
        if k == i:
            out = np.kron(out, a)
        elif k == j:
            out = np.kron(out, b)
        else:
            out = np.kron(out, PAULI["I"])
    return out


def single_site(N, i, op):
    out = np.array([[1]], dtype=complex)
    for k in range(N):
        out = np.kron(out, op if k == i else PAULI["I"])
    return out


def heisenberg(N, bonds, J=1.0):
    H = np.zeros((2 ** N, 2 ** N), dtype=complex)
    for (a, b) in bonds:
        H += (J / 4) * (
            two_site(N, a, b, PAULI["X"], PAULI["X"])
            + two_site(N, a, b, PAULI["Y"], PAULI["Y"])
            + two_site(N, a, b, PAULI["Z"], PAULI["Z"]))
    return H


def L_H_apply(rho, H):
    return -1j * (H @ rho - rho @ H)


def L_dis_apply(rho, N):
    out = np.zeros_like(rho)
    for l in range(N):
        Zl = single_site(N, l, PAULI["Z"])
        out += Zl @ rho @ Zl - rho
    return out


def reduced(rho, N, keep):
    n_keep = len(keep)
    trace = [i for i in range(N) if i not in keep]
    t = rho.reshape([2] * N + [2] * N)
    for q in sorted(trace, reverse=True):
        t = np.trace(t, axis1=q, axis2=q + (N - sum(1 for tt in trace if tt > q)))
    return t.reshape((2 ** n_keep, 2 ** n_keep))


def sym3_matrix_elements(N, bonds, state, pair):
    """Compute the sym3·ρ_0 pair-element for all 4 outcomes."""
    H = heisenberg(N, bonds)
    rho_0 = np.outer(state, state.conj())
    a = L_dis_apply(rho_0, N)
    a = L_H_apply(a, H)
    a = L_H_apply(a, H)
    b = L_H_apply(rho_0, H)
    b = L_dis_apply(b, N)
    b = L_H_apply(b, H)
    c = L_H_apply(rho_0, H)
    c = L_H_apply(c, H)
    c = L_dis_apply(c, N)
    sym3 = a + b + c
    r = reduced(sym3, N, pair)
    return [r[i, i].real for i in range(4)]


def unitary_second_order_elements(N, bonds, state, pair):
    """Return the raw pair diagonal of L_H^2 rho_0."""
    H = heisenberg(N, bonds)
    rho_0 = np.outer(state, state.conj())
    lh2 = L_H_apply(L_H_apply(rho_0, H), H)
    r = reduced(lh2, N, pair)
    return [r[i, i].real for i in range(4)]


def normalized_dyson_slope(dyson_element, order, unitary_element):
    return dyson_element / (order * unitary_element)


def main():
    if sys.platform == "win32":
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except Exception:
            pass

    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
    zero = np.array([1, 0], dtype=complex)
    one = np.array([0, 1], dtype=complex)

    test_states = {
        "|0+0+⟩ pair=(0,2) [F94 canonical]": (
            np.kron(zero, np.kron(plus, np.kron(zero, plus))), [0, 2]),
        "|0+0+⟩ pair=(0,1) [pair asym]": (
            np.kron(zero, np.kron(plus, np.kron(zero, plus))), [0, 1]),
        "|++00⟩ pair=(0,2) [state asym]": (
            np.kron(plus, np.kron(plus, np.kron(zero, zero))), [0, 2]),
        "|+0+0⟩ pair=(0,2) [|0+0+⟩ rotated]": (
            np.kron(plus, np.kron(zero, np.kron(plus, zero))), [0, 2]),
        "|10+0⟩ pair=(0,1) [fully asym]": (
            np.kron(one, np.kron(zero, np.kron(plus, zero))), [0, 1]),
    }

    topologies = {
        "Chain": [(0, 1), (1, 2), (2, 3)],
        "Ring":  [(0, 1), (1, 2), (2, 3), (3, 0)],
        "K_4":   [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
    }
    comparison_tolerance = 1e-9

    print("=" * 78)
    print("F94 sym3 visibility of K_4 vs Ring topology, across initial-state choices")
    print("=" * 78)
    print()

    shifts = {}
    for s_name, (state, pair) in test_states.items():
        print(f"--- {s_name} ---")
        print(f"  {'topology':>10} {'sym3@|00⟩':>10} {'sym3@|01⟩':>10} {'sym3@|10⟩':>10} {'sym3@|11⟩':>10}")
        rows = {}
        for t_name, bonds in topologies.items():
            vals = sym3_matrix_elements(4, bonds, state, pair)
            rows[t_name] = vals
            print(f"  {t_name:>10} " + " ".join(f"{v:>10.4f}" for v in vals))
        diff_RvK = shifts[s_name] = [rows["K_4"][i] - rows["Ring"][i] for i in range(4)]
        visible = any(abs(d) > comparison_tolerance for d in diff_RvK)
        if visible:
            print(f"  → K_4 vs Ring DIFFERENCE: {diff_RvK}  ★ topology visible")
        else:
            print("  → no difference resolved by this finite 1e-9 comparison")
        print()

    print("=" * 78)
    print("Key finding:")
    print("=" * 78)
    print()
    canonical_state, canonical_pair = test_states[
        "|0+0+⟩ pair=(0,2) [F94 canonical]"
    ]
    canonical_ring = sym3_matrix_elements(
        4, topologies["Ring"], canonical_state, canonical_pair
    )
    canonical_k4 = sym3_matrix_elements(
        4, topologies["K_4"], canonical_state, canonical_pair
    )
    canonical_difference = [
        canonical_k4[index] - canonical_ring[index] for index in range(4)
    ]
    max_abs_difference = max(abs(value) for value in canonical_difference)
    print(
        "Named-lens finite 1e-9 comparison: "
        f"max |K_4 - Ring| = {max_abs_difference:.3e}"
    )
    assert max_abs_difference < comparison_tolerance
    print("Exactly zero, by symmetry: K_4's extra bonds are swaps that fix the ring and this state.")
    print()
    print("F96 topology control for the named lens (raw M3/(3 U2)):")
    for topology_name in ("Chain", "Ring", "K_4"):
        bonds = topologies[topology_name]
        m3 = sym3_matrix_elements(4, bonds, canonical_state, canonical_pair)
        u2 = unitary_second_order_elements(4, bonds, canonical_state, canonical_pair)
        slope_10 = normalized_dyson_slope(m3[2], 3, u2[2])
        print(f"  {topology_name:>5}: |10> slope = {slope_10:+.9f}")
    print("  Chain -4/3 versus ring -16/9 is the explicit topology counterexample.")
    print()
    for s_name, expected in (("|++00⟩ pair=(0,2) [state asym]", (0, -3, 3, 0)), ("|10+0⟩ pair=(0,1) [fully asym]", (-1, 0, 1, 0))):
        assert max(abs(a - b) for a, b in zip(shifts[s_name], expected)) < comparison_tolerance, (s_name, shifts[s_name])
    print("At least one of the swaps moves |++00⟩ and |10+0⟩, and K_4's extra bonds show there: two of")
    print("the four outcomes shift by equal and opposite integers, 3 and 1. F50 counts 36 commuting")
    print("operators of weight 2 on K_4 and 23 on the ring, another lens on the same two graphs.")


if __name__ == "__main__":
    main()
