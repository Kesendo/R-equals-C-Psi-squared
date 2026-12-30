"""Tests for the Receiver entity (F71 signature, validation, normalization)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent.parent.parent))

import framework as fw


def test_receiver_f71_zero_state():
    psi = np.zeros(2 ** 5, dtype=complex)
    psi[0] = 1.0
    r = fw.Receiver(psi)
    assert r.f71_class == +1
    assert r.signature() == {
        'N': 5, 'f71_eigenvalue': +1, 'bond_block_dims': (2, 2), 'bond_block_balanced': True,
    }


def test_receiver_bonding_mode_k2_at_n5_is_f71_minus():
    """ψ_2 at N=5 is F71-antisymmetric per (-1)^(k+1) parity rule."""
    N, k = 5, 2
    psi = np.zeros(2 ** N, dtype=complex)
    norm = np.sqrt(2.0 / (N + 1))
    for i in range(N):
        psi[2 ** (N - 1 - i)] = norm * np.sin(np.pi * k * (i + 1) / (N + 1))
    psi /= np.linalg.norm(psi)
    r = fw.Receiver(psi)
    assert r.f71_class == -1
    assert r.signature() == {
        'N': 5, 'f71_eigenvalue': -1, 'bond_block_dims': (2, 2), 'bond_block_balanced': True,
    }


def test_receiver_at_n6_has_unequal_bond_blocks():
    """Five bonds are two mirror pairs and the middle one: three even combinations, two odd."""
    psi = np.zeros(2 ** 6, dtype=complex)
    psi[0] = 1.0  # |0>^6, F71-symmetric
    r = fw.Receiver(psi)
    assert r.f71_class == +1
    assert r.signature() == {
        'N': 6, 'f71_eigenvalue': +1, 'bond_block_dims': (3, 2), 'bond_block_balanced': False,
    }


@pytest.mark.parametrize('amplitudes', [{0b0101: 1.0}, {0b0110: 1.0, 0b0001: 0.1}])
def test_receiver_that_is_not_its_own_mirror_image(amplitudes):
    """No eigenvalue, and the block sizes of N = 4."""
    psi = np.zeros(2 ** 4, dtype=complex)
    for index, amplitude in amplitudes.items():
        psi[index] = amplitude
    r = fw.Receiver.from_psi_unnormalized(psi)
    assert r.f71_class is None
    assert r.signature() == {
        'N': 4, 'f71_eigenvalue': None, 'bond_block_dims': (2, 1), 'bond_block_balanced': False,
    }


@pytest.mark.parametrize('kind', ['heisenberg', 'XY'])
@pytest.mark.parametrize('N, bits', [(3, '010'), (4, '0110'), (5, '01010')])
def test_one_signature_two_answers_to_the_bonds(N, bits, kind):
    """|0…0⟩ and |bits⟩ have the same signature, yet only the second answers to the bonds.

    A bond, XY or Heisenberg, moves such a start exactly where its two qubits differ, and the
    light does not move it. So |0…0⟩ stays as it is however strong the bonds are, and how
    strongly a start answers cannot be read off the signature.
    """
    light = fw.lindbladian_z_dephasing(np.zeros((2 ** N, 2 ** N)), [0.05] * N)
    bonds = [fw.bond_perturbation(N, (b, b + 1), kind=kind) for b in range(N - 1)]
    assert np.any(light)

    signatures = []
    for word in ('0' * N, bits):
        psi = np.zeros(2 ** N, dtype=complex)
        psi[int(word, 2)] = 1.0
        start = fw.Receiver(psi)
        assert not np.any(light @ start.rho.ravel())
        assert [bool(np.any(bond @ start.rho.ravel())) for bond in bonds] \
            == [a != b for a, b in zip(word, word[1:])]
        signatures.append(start.signature())
    assert signatures[0] == signatures[1]


def test_receiver_rejects_2d_input():
    """Receiver must reject density matrices passed where psi is expected."""
    rho = np.eye(8, dtype=complex) / 8.0  # 8x8 max-mixed
    with pytest.raises(ValueError, match="1D state vector"):
        fw.Receiver(rho)


def test_receiver_rejects_unnormalized_psi():
    psi = np.array([1.0, 1.0, 0.0, 0.0], dtype=complex)  # norm sqrt(2)
    with pytest.raises(ValueError, match="normalized"):
        fw.Receiver(psi)


def test_receiver_from_psi_unnormalized():
    psi = np.array([1.0, 1.0, 0.0, 0.0], dtype=complex)
    r = fw.Receiver.from_psi_unnormalized(psi)
    assert np.isclose(np.linalg.norm(r.psi), 1.0)
    assert r.N == 2
