"""F80 structural-identity prediction of M's spectrum (Π²-odd 2-body words)."""
from __future__ import annotations

from collections import Counter

import numpy as np

from ..pauli import _build_bilinear
from ..symmetry import _pauli_pair_is_truly


def predict_M_spectrum_pi2_odd(chain, terms, c=None):
    """F80 structural-identity prediction of M's spectrum (Π²-odd 2-body words on chain.bonds).

    Theorem F80 (PROOF_F80_BLOCH_SIGNWALK; checked at N=3..6 for the four pure
    Π²-odd Pauli pairs and at N=7 for (X,Y); their same-sign sums follow from
    the proof's Step 5 and are tested at N=3 and 4):

        Spec(M)_{nontrivial} = { ±2i · λ : λ ∈ Spec(H_non-truly) }
        mult_M(±2i·λ) = mult_H_non-truly(λ) · 2^N

    H_non-truly is the input Hamiltonian with truly-class bilinears
    (XX, YY, ZZ, or any (a, b) ⊆ {I, X}) dropped, since they contribute
    M_term = 0 and are invisible to the residual.

    The remaining bilinears must all be Π²-odd 2-body: P, Q ∈ {X, Y, Z}
    with bit_b(P) + bit_b(Q) ≡ 1 (mod 2), i.e., one of (X,Y), (X,Z),
    (Y,X), (Z,X). Π²-even non-truly bilinears (Y,Z) and (Z,Y) stand on both
    sides of ρ, where Spec(M) is 2i times differences of energies, and are
    rejected. The remaining bilinears must also share one Step-5 sign s:
    s = +1 for (X,Y) and (Y,X), s = −1 for (X,Z) and (Z,X). A sum mixing the
    two signs has M(ρ) = −2i·H_Y·ρ + 2i·ρ·H_Z, with H_Y the s = +1 bonds and
    H_Z the s = −1 bonds (the proof, "Reach beyond the chain"), whose spectrum
    is in general not 2i·Spec(H). Such a sum is rejected, also where it happens
    to match (two commuting terms at N=2).

    Args:
        terms: list of (a, b) Pauli letter tuples. Truly terms are dropped;
            Π²-odd 2-body terms are summed into H_non-truly.
        c: bond coupling magnitude; each term is scaled by c. None (default)
            reads chain.J.

    Returns:
        dict {eigenvalue (complex, purely imaginary): multiplicity (int)}
        for M's spectrum. If H_non-truly = 0 (all terms truly), returns
        {0+0j: 4^N}; the trivially-paired truly case.

    Raises:
        ValueError: if any non-truly term is not Π²-odd, or carries an
            identity letter. Such a term is a bond term, not a single-body one,
            and it IS Π²-odd, but F80's sign-walk is stated and verified for the
            identity-free four; the restriction is scope, not a limit of the
            formula (see F78 for the single-body statement). Also raised when
            the non-truly terms mix the two Step-5 signs, and when c is None on
            a chain whose couplings differ from bond to bond.
    """
    # Filter truly, validate remaining as Π²-odd 2-body
    non_truly_terms = []
    for (a, b) in terms:
        if _pauli_pair_is_truly(a, b):
            continue
        if 'I' in (a, b):
            raise ValueError(
                f"term ({a},{b}) carries an identity leg; F80's sign-walk is stated for "
                "the identity-free Π²-odd pairs (XY, XZ, YX, ZX); see F78 for single-body"
            )
        from ..pauli import bit_b, _resolve
        ab_idx = _resolve(a)
        bb_idx = _resolve(b)
        parity = (bit_b(ab_idx) + bit_b(bb_idx)) % 2
        if parity != 1:
            raise ValueError(
                f"term ({a},{b}) is Π²-even non-truly (parity 0); "
                "this prediction covers Π²-odd only; a Π²-even non-truly term "
                "stands on both sides of ρ (PROOF_F80_BLOCH_SIGNWALK)"
            )
        non_truly_terms.append((a, b))

    # Step-5 sign of each Π²-odd pair: +1 when the pair carries Y, −1 when Z.
    signs = {+1 if 'Y' in (a, b) else -1 for (a, b) in non_truly_terms}
    if len(signs) > 1:
        raise ValueError(
            "the Π²-odd terms mix the Step-5 signs s = +1 ((X,Y), (Y,X)) and "
            "s = −1 ((X,Z), (Z,X)); F80's identity Spec(M) = 2i·Spec(H) is proven "
            "for a same-sign sum, a mixed sum has M(ρ) = −2i·H_Y·ρ + 2i·ρ·H_Z "
            "with H_Y the s = +1 bonds and H_Z the s = −1 bonds "
            "(PROOF_F80_BLOCH_SIGNWALK), whose spectrum is in general not "
            "2i·Spec(H), and is outside the scope predicted here"
        )

    if not non_truly_terms:
        return {0 + 0j: 4 ** chain.N}

    # Build H_non-truly and compute many-body spectrum
    if c is None:
        c = float(chain.J)
    H_nt = _build_bilinear(chain.N, chain.bonds, [(a, b, c) for (a, b) in non_truly_terms])
    H_evs = np.linalg.eigvalsh(H_nt)
    h_counts = Counter(round(float(e), 10) for e in H_evs)

    # Translate to M-spectrum: Spec(M) = ±2i · Spec(H), mult ×2^N
    # H is Hermitian so eigenvalues are real; ±2i·λ for each H eigenvalue.
    # Note: H already has ±λ pairs (X^⊗N turns every Π²-odd word into minus
    # itself), so 2i·λ already carries the ± structure.
    bra_factor = 2 ** chain.N
    m_spectrum = {}
    for h_ev, h_mult in h_counts.items():
        m_ev = 2j * h_ev
        m_spectrum[m_ev] = h_mult * bra_factor
    return m_spectrum
