"""Tests for the dissipator-resonance law: the F77-hardness of pairs within one
Klein cell lives in the Klein cell that matches the dephasing letter (verified 2026-05-01).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent.parent.parent))

import framework as fw
from framework.lindblad import lindbladian_pauli_dephasing
from framework.pauli import _build_kbody_chain


def test_F77_dephase_letter_default_is_Z():
    """Default dephase_letter='Z' reproduces the existing Z-dephasing classification."""
    chain = fw.ChainSystem(N=4)
    # Klein (0, 1) Z-like pair: hard under Z-dephasing, the verified-hard sector.
    terms = [('I', 'I', 'Z'), ('Z', 'Z', 'Z')]
    assert fw.classify_pauli_pair(chain, terms) == 'hard'
    assert fw.classify_pauli_pair(chain, terms, dephase_letter='Z') == 'hard'


def test_F77_dissipator_resonance_diagonal():
    """Diagonal: each dephasing letter pulls the hardness of Klein-homogeneous pairs into its own Klein cell.

    Klein (0, 1) is Z's index; (1, 0) is X's; (1, 1) is Y's. A pair built
    from an odd number of one letter (plus I) lives in that letter's Klein cell and
    must be F77-hard under matching dephasing, and truly or soft under the
    other two (every Klein cell other than the matched one is coloured,
    docs/proofs/PROOF_F110_HARD_CELL_Y_INVERSION.md section 2).
    """
    chain = fw.ChainSystem(N=4)
    pairs = {
        'Z': [('I', 'I', 'Z'), ('Z', 'Z', 'Z')],   # Klein (0, 1)
        'X': [('I', 'I', 'X'), ('X', 'X', 'X')],   # Klein (1, 0)
        'Y': [('I', 'I', 'Y'), ('Y', 'Y', 'Y')],   # Klein (1, 1)
    }
    for h_letter, terms in pairs.items():
        for d_letter in ('X', 'Y', 'Z'):
            cls = fw.classify_pauli_pair(chain, terms, dephase_letter=d_letter)
            if d_letter == h_letter:
                assert cls == 'hard', \
                    f"{h_letter}-pair under {d_letter}-deph should be hard; got {cls}"
            else:
                assert cls in ('truly', 'soft'), \
                    f"{h_letter}-pair under {d_letter}-deph should be soft/truly; got {cls}"


def test_F77_truly_under_each_dephasing():
    """Truly under dephase_letter L, against the canonical mirror (F107): the
    two letters other than the mirror's flip letter occur in even counts:
      Z-deph: #Y even AND #Z even
      X-deph: #Y even AND #X even
      Y-deph: #Y even AND #Z even
    """
    chain = fw.ChainSystem(N=4)
    # XX pair: under Z-deph truly (#Y=#Z=0 even), under X-deph truly (#X=2, #Y=0, both even).
    assert fw.classify_pauli_pair(
        chain, [('X', 'X'), ('Y', 'Y')], dephase_letter='Z'
    ) == 'truly'
    # ZZ + YY: truly under X-deph (#Y=2, #X=0 both even), as XX+YY rotates to ZZ+YY.
    assert fw.classify_pauli_pair(
        chain, [('Z', 'Z'), ('Y', 'Y')], dephase_letter='X'
    ) == 'truly'
    # XX + ZZ: truly under Y-deph (#Y and #Z even in both terms).
    assert fw.classify_pauli_pair(
        chain, [('X', 'X'), ('Z', 'Z')], dephase_letter='Y'
    ) == 'truly'


def test_F77_dephase_letter_validation():
    """Invalid dephase_letter raises ValueError."""
    chain = fw.ChainSystem(N=3)
    with pytest.raises(ValueError):
        fw.classify_pauli_pair(chain, [('X', 'X'), ('Y', 'Y')], dephase_letter='Q')


def test_F77_su2_rotation_equivalence():
    """A turn of all sites that takes Z to X or to Y takes IIZ+ZZZ under Z light to
    IIX+XXX under X light and to IIY+YYY under Y light: the three generators are one
    operator in three frames, so they share their spectrum and the class with it.
    """
    chain = fw.ChainSystem(N=4)
    rates = [0.05, 0.11, 0.02, 0.07]
    turn = {'Z': np.eye(2), 'X': np.array([[1, 1], [1, -1]]) / np.sqrt(2),
            'Y': np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)}          # turn[d] Z turn[d]^-1 is the letter d

    def generator(letter):
        H = _build_kbody_chain(4, [('I', 'I', letter, 1.0), (letter,) * 3 + (1.0,)])
        return lindbladian_pauli_dephasing(H, rates, dephase_letter=letter)

    under_z = generator('Z')
    for letter in ('Z', 'X', 'Y'):
        U = np.eye(1)
        for _ in range(4):
            U = np.kron(U, turn[letter])
        frame = np.kron(U, U.conj())                                  # rho -> U rho U^-1, rows stacked
        assert np.abs(frame @ under_z @ frame.conj().T - generator(letter)).max() < 1e-13
        assert fw.classify_pauli_pair(chain, [('I', 'I', letter), (letter,) * 3], dephase_letter=letter) == 'hard'
    assert np.abs(under_z - generator('X')).max() > 0.1               # three different matrices in the given frame
