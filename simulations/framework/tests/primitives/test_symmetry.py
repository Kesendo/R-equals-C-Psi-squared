"""Tests for symmetry primitives (chain mirror, bond mirror basis)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent.parent.parent))

import framework as fw


def test_chain_mirror_state_involutory():
    for N in [3, 4, 5, 6]:
        R = fw.chain_mirror_state(N)
        np.testing.assert_allclose(R @ R, np.eye(2 ** N), atol=1e-12)


def test_bond_mirror_basis_dimensions():
    """Verify the parity-tied dimensional structure."""
    for N, expected_sym, expected_asym in [(3, 1, 1), (4, 2, 1), (5, 2, 2),
                                             (6, 3, 2), (7, 3, 3), (8, 4, 3)]:
        sym, asym = fw.bond_mirror_basis(N)
        assert (len(sym), len(asym)) == (expected_sym, expected_asym), \
            f"N={N}: got ({len(sym)}, {len(asym)}), expected ({expected_sym}, {expected_asym})"


def test_bond_mirror_basis_read_from_the_other_end():
    """An even row reads the same from the other end, an odd one with the other sign;
    together they reach every setting of the bonds."""
    for N in range(3, 9):
        sym, asym = fw.bond_mirror_basis(N)
        assert np.array_equal(sym[:, ::-1], sym)
        assert np.array_equal(asym[:, ::-1], -asym)
        assert np.linalg.matrix_rank(np.vstack([sym, asym])) == N - 1
