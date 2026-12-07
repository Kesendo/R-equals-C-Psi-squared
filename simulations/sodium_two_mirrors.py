"""
The sodium nucleus: two mirrors in the quadrupolar relaxation of a spin 3/2
==========================================================================
experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md. One spin 3/2 (23Na), Lindblad generator with the five
rank-2 jumps T_{2,m}, m = -2..2, at rates J0, J1, J1, J2, J2 (the Redfield form of quadrupolar
relaxation, secular in the Larmor frequency with the splitting kept whole, at infinite temperature), a static
quadrupolar splitting wQ·T20 and an offset
w·Iz. All exact, in sympy, with J0, J1, J2, wQ, w as symbols: no eigensolver, no tolerance.

Checks:
  - the generator is block diagonal in the coherence order p = m - m';
  - the closed rates at wQ = w = 0 are those of Souza et al., arXiv:1105.2539, Eqs. (15)-(27),
    with their constant set to C = 3 by this normalization of T_{2,m}: populations 0, 2CJ1, 2CJ2, 2C(J1+J2);
    central transition and triple quantum C(J1+J2); satellites C(J0+J1), C(J0+J1)+2CJ2;
    double quantum C(J0+J2), C(J0+J2)+2CJ1;
  - the dark mirror: the populations pair about -3(J1+J2), and the central transition and the triple
    quantum sit exactly at Re = -3(J1+J2), for every wQ and w;
  - the bright mirror: after removing the block frequency p·w, the satellite and double-quantum
    polynomials have real coefficients and root sum -6(J0+J1+J2), so their roots pair about
    -3(J0+J1+J2) under λ -> -conj(λ) - 2c, for every wQ and w;
  - the bright pairs' exceptional point: the satellites and the double quanta are closed pairs of cells whose
    blocks are [[-c2 - i(pw ± sqrt6·wQ), ±3Jp]] (Jp = J2, J1), with a discriminant 4(9Jp² - 6wQ²) whose zero at
    6wQ² = 9Jp² is simple; there the block minus its double root is non-zero for Jp != 0 and squares to zero (a
    2 x 2 Jordan block; at wQ = 0 it squares to 9Jp²·1), the coalesced vector is self-orthogonal, the block in the
    basis of the satellites' sum and difference is the edge block's form, and the whole generator at the C#
    witness's two points has geometric multiplicity 1, algebraic 2; the satellite signal
    e^{mu t}[cosh(Omega t) + 3J2 sinh(Omega t)/Omega] with its initial rate 3(J0 + J1) at every splitting, against
    the exponential of the order-1 block below, on and above the exceptional point; eigenvalues are not lines: the
    satellite spectrum (z + 3J2)/(z² + 4q² - 9J2²) has two maxima exactly when (2q)²(3c2 + 3J2) > (c2 + 3J2)³, past the
    exceptional point at every non-negative density and 2q = sqrt2·3J2 at J0 = J1 = 0, inside +-Omega' where they show,
    and a single maximum at the witness's point past it, read off the generator; which comes first is the observable's,
    a pair read through the sum of its cells with the coupling kappa having its line threshold past the exceptional
    point by c²(c + 3kappa)/(3c + kappa) (the satellites kappa = 3J2, the double quanta through T22 kappa = -3J1); the
    mirror's antilinear form on the satellite cells is the dimer's P·T; how weakly the coupling shows in the signal,
    and how a shift of the time origin moves it; and in the rates a measurement reads
    disc/4 = (R/2)² - (D/2)², R the populations' ZI rate (satellites) or IZ rate (double quanta), D = 2·sqrt6·wQ the
    nominal separation, with the satellite coupling 3J2 half of R1(4/5);
  - T20 is diagonal, (3, -3, -3, 3)/sqrt(6) on m = 3/2, 1/2, -1/2, -3/2: one Z on the outer/inner bit.
  - why spin 3/2: the five Hermitian components of T_{2,m} are Dirac matrices (ZZ, ZX, ZY, XI, YI in the
    two-qubit labelling); their sixteen products diagonalize the generator at wQ = w = 0, class by class; S(X) = Gamma0·X^T gives S L S^-1 = -L + 2·L_J0 - 6(J1+J2)
    at every wQ and w, both mirrors in one map;
  - beyond spin 3/2 (I = 1 .. 7/2): T20² is scalar only at 3/2; J0 alone counts more zero-price cells
    than top-price cells;
  - no global centre beyond spin 3/2 at wQ = w = 0, for every real rate triple other than all zero, at each I = 1, 2, 5/2, ..., 6:
    a centre would sit at -s (the trace) and make every odd centred moment m_k = Tr (L + s)^k vanish;
    m3, m5, m7 are exact homogeneous polynomials (a rational similarity, block by block), and m7 is
    non-zero at every real common zero of m3 and m5 (resultant, subresultant, interval arithmetic on
    exact isolating intervals), the counts of common zeros, of positive ones and of ordered ones (J0 > J1 > J2) pinned;
    at 3/2 the same route's closed forms vanish exactly on the theorem's zero set (one way only: three vanishing moments would not prove a centre); the jump identities behind
    the offset argument (T_{2,-m} = ±T_{2,m}^†, [Iz, T_{2,m}] = m·T_{2,m}) checked at every spin;
  - off resonance (w != 0, wQ = 0) at every spin I >= 2: the diagonal of -L on |m><m'| as a closed polynomial in m
    and I(I+1), checked against the generator in every cell at I = 1 .. 6, the mean rate likewise; the traces of
    the blocks of order 2I, 2I-1, 2I-2 must be 1, 2, 3 times -s, three linear forms in J0, J1, J2 whose determinant
    I(I-1)(2I-3)²(2I-1)³(2I+5)(4I+3)/60 vanishes for I >= 1 only at 1 and 3/2; there the kernel is the ray
    (0, 2, 1) and the plane J0 = 0;
  - every offset and splitting, every spin I >= 2: the populations block W carries neither J0, wQ nor w,
    and the orders p, -p have conjugate polynomials, so a centre leaves the odd-multiplicity rates of W symmetric;
    nu3, nu5 of W exact in I and t = J2/J1 by interpolation (degree <= 4k + 1); nu3 at J1 = 0 and the
    resultant in t vanish at no spin I >= 2, so W simple forbids a centre; the route reaches 3/2 (identically 0)
    and the spin-1 rays (t = 1/8, 5/4); the repeated-rate ratios are finitely many (integer I: J2 = 0 is an
    irreducible chain; half-integer I to 61/2: a squarefree point mod 1000003), six real ones at I = 2; the
    planes with t > 0 at 2I = 4 .. 12 (2, 0, 5, 4, 6, 7, 11, 9, 16) through the cross resultant and both
    discriminants of the m -> -m parity parts, each in exactly one strip of the table that
    compute/RCPsiSquared.Core.Tests/Quadrupolar/NumericalRangePlanesTests.cs reads the numerical-range bound on;
  - a static splitting at w = 0, I = 1, 2, 5/2, ..., 6 (not 3/2): mu3, mu5, mu7, mu9 as exact polynomials in
    J0, J1, J2 and q6 = wQ/sqrt(6) (not the exceptional point's q = wQ·sqrt6/2; over Q(i), real traces), their common real zeros by exact elimination: none
    at I >= 2 other than all rates zero, six rays at I = 1, five of them with wQ real and a centre by the
    characteristic polynomial (nine eigenvalues: the four moments are the whole condition), two with
    non-negative rates, both J0 = 0; a detuned splitting and an offset w = 1 break both as complex maps while
    the decay rates stay palindromic; the same two rays again by hand from the block polynomials; at both,
    simple block eigenvalues, semisimple, the pairing crossing the coherence orders, just below the
    single-quantum exceptional point, 3 of 9 paired without the splitting; and the I+ spectrum with two maxima at
    both rays, I+ reading its pair with kappa = -J1/2, c + 3kappa = (3J0 - 3J1 + 2J2)/4 negative there;
  - the dynamic frequency shift: the Lamb-shift Hamiltonian of the shifts K(m·w0) = Im Gamma, odd in m, is
    -3K2·ZI - 3K1·IZ; both mirrors survive it, each bright pair moves as a whole (6K1, 6K2), the central
    transition 6(2K1 - K2) off the satellites, and the global-centre ideal becomes
    {J0·wQ², J0·(9J1² + (w - 6K1)²)(9J2² + (2w - 6K2)²)};
  - the global centre: the trace fixes 2s = 3J0 + 6J1 + 6J2; the coefficients of P(-x - 2s) - P(x) have the
    lex Groebner basis {J0·wQ², J0·(9J1² + w²)(9J2² + 4w²)}, whose real zeros are the theorem; the three
    reflections at a vanishing density; and sixteen exact points, both outcomes, each by the identity at the
    point and by F158's end count dim ker L = dim ker(L + 2s) as a second route;
  - a spin-lock: the central transition's part of Ix keeps both mirrors, the whole field breaks them at generic
    rates; at extreme narrowing the dissipator is one number on each rank; the global centre's element under a lock;
  - the irreducible tensors in strings: the sixteen T_{l,p} against the page's table, ranks 1 and 3 as the ten
    products of two Dirac strings, ten eigenoperators at wQ = 0 (any offset, under the shift; four with a
    splitting) and six turned between two string classes by Hubbard's weights, the rank-3 content of e^{Lt}·T_{1,1},
    S on the tensors, the order filters' string spans, and the magic angle's rank-3 null;
  - the experiment in strings: the page's bits a, b as Souza et al.'s through a CNOT and a swap, the order
    p = 2v1 + v2 in the bits' own orders, the unital generator and the thermal source in F120's form, the inversion
    recovery's rank-3 population toward the thermal state (against a saturation recovery), the ideal 180-degree pulse
    at a symbolic phase, the 90-degree pulse, the factoring turn about z and its Weyl clock matrix at 90 degrees, a pulse's phase
    on a pathway and a uniform cycle's selection, two scans (PC2) and why they do not project, the echo read by the
    Theodolite's letter layer, the receiver's cells and the pool label's exchange as the letter cube's heights and
    arrow.
  - a spin whose densities, splitting and offset depend on which of two exchanging pools it sits in, on the cells the
    pool label carries: the label's Z times S and a reflection of the exchange times S, each pairing a sector under its
    own condition, with every parameter a symbol; the word fence's mirror block by block through exact characteristic
    polynomials over Q(i), at points and, for pools alike up to a constant and for two relations between pools whose
    blocks are similar and do not agree (pools that differ only in the sign of their splitting, the bright sector; J1
    and J2 swapped at equal offsets, whatever their J0 and splittings, the dark), with every
    parameter a symbol; one dark coherence's closed 2 x 2, the dark sector's eight 2 x 2s and the fast-exchange term as an
    exact series; both sectors classified where J1, J2 and the exchange's two rates are positive (the first condition, or
    the pools' own blocks similar up to a real multiple of the identity on each order block), the bright with every parameter a symbol, the dark at equal
    offsets by exact identities and the page's inequality; a third map, the label map that swaps the pools and reverses the exchange times
    V^-1·S, on every further pairing the page names, and the stratum where both pools sit at their own exceptional point
    with splittings of one sign and centred blocks that differ, which it does not reach; the label-summed state; and the same composition on a qubit (one qubit, every parameter a
    symbol, and a chain whose dephasing profile is reversed between the pools, on bonds the reflection keeps).

Run `python simulations/sodium_two_mirrors.py experiment` for the experiment in strings alone (about a minute).

Import-inert; prints only, and exits with status 1 if any check fails.
"""

import sys
from collections import Counter

import sympy as sp

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

CLAIMS = []


def claim(label, ok, detail=""):
    CLAIMS.append(bool(ok))
    print(f"  [{'ok' if ok else 'FAIL'}] {label} {detail}")


def spin_ops(I):
    """Levels m = I .. -I, Iz and the rank-2 tensors T_{2,m} of a spin I."""
    ms = [I - k for k in range(int(2 * I) + 1)]
    d = len(ms)
    Iz = sp.diag(*ms)
    Ip = sp.zeros(d)
    for k in range(1, d):
        Ip[k - 1, k] = sp.sqrt(I * (I + 1) - ms[k] * (ms[k] + 1))
    Im = Ip.T
    T = {0: (3 * Iz * Iz - I * (I + 1) * sp.eye(d)) / sp.sqrt(6),
         1: -(Iz * Ip + Ip * Iz) / 2, -1: (Iz * Im + Im * Iz) / 2,
         2: Ip * Ip / 2, -2: Im * Im / 2}
    return ms, Iz, T


def generator(I, J0, J1, J2, wQ=0, w=0):
    ms, Iz, T = spin_ops(I)
    d = len(ms)
    Id = sp.eye(d)
    kron = sp.kronecker_product
    H = wQ * T[0] + w * Iz
    L = -sp.I * (kron(H, Id) - kron(Id, H.T))
    for g, A in [(J0, T[0]), (J1, T[1]), (J1, T[-1]), (J2, T[2]), (J2, T[-2])]:
        AdA = A.H * A
        L += g * (kron(A, A.conjugate()) - kron(AdA, Id) / 2 - kron(Id, AdA.T) / 2)
    return ms, T, L


def rational_blocks(I):
    """The three rate parts of the generator at wQ = w = 0, one block per coherence order, in rationals.

    The diagonal similarity D with D·I+·D^-1 = (c_k²) above the diagonal and D·I-·D^-1 = 1 below it makes
    every jump rational; rho -> D·rho·D^-1 is a similarity of the superoperator, so the spectrum is kept.
    """
    ms = [I - k for k in range(int(2 * I) + 1)]
    d = len(ms)
    Iz = sp.diag(*ms)
    Ip, Im = sp.zeros(d), sp.zeros(d)
    for k in range(1, d):
        Ip[k - 1, k] = I * (I + 1) - ms[k] * (ms[k] + 1)
        Im[k, k - 1] = 1
    T0 = 3 * Iz * Iz - I * (I + 1) * sp.eye(d)             # sqrt(6)·T20, so its rate carries 1/6
    T1, Tm1 = -(Iz * Ip + Ip * Iz) / 2, (Iz * Im + Im * Iz) / 2
    T2, Tm2 = Ip * Ip / 2, Im * Im / 2
    jumps = [(0, T0, T0, sp.Rational(1, 6)), (1, T1, -Tm1, 1), (1, Tm1, -T1, 1), (2, T2, Tm2, 1), (2, Tm2, T2, 1)]
    blocks = []
    for p in range(-(d - 1), d):
        cells = [(i, i + p) for i in range(d) if 0 <= i + p < d]
        index = {c: t for t, c in enumerate(cells)}
        parts = [sp.zeros(len(cells)) for _ in range(3)]
        for part, A, Adag, scale in jumps:
            AdA = Adag * A
            for (i, j), col in index.items():
                for (k, l), row in index.items():      # <k|A E_ij Adag - (AdA E_ij + E_ij AdA)/2|l>
                    v = A[k, i] * Adag[j, l] - (AdA[k, i] * int(j == l) + int(k == i) * AdA[j, l]) / 2
                    if v:
                        parts[part][row, col] += scale * v
        blocks.append(parts)
    return d * d, blocks


def odd_moments(I, syms):
    """m_k = Tr (L + s)^k, k = 3, 5, 7, at wQ = w = 0, as exact homogeneous polynomials in J0, J1, J2.

    Fitted on the principal lattice (i, j, 1), i + j <= k, unisolvent for degree <= k in two variables,
    homogenized, and checked exactly at points off the lattice, J2 = 0 among them.
    """
    from sympy.polys.matrices import DomainMatrix
    n, blocks = rational_blocks(I)

    def moments(J):
        mats = [sum((sp.Rational(J[t]) * parts[t] for t in range(3)), sp.zeros(parts[0].rows)) for parts in blocks]
        s = -sum(M.trace() for M in mats) / n
        out = {}
        for M in mats:
            M = M + s * sp.eye(M.rows)
            Q = M
            for k in range(2, 8):
                Q = Q * M
                if k % 2:
                    out[k] = out.get(k, 0) + Q.trace()
        return out

    J0, J1, J2 = syms
    polys = {}
    for k in (3, 5, 7):
        monos = [(i, j) for i in range(k + 1) for j in range(k + 1 - i)]
        A = DomainMatrix([[sp.QQ(p[0] ** a * p[1] ** b) for a, b in monos] for p in monos], (len(monos),) * 2, sp.QQ)
        b = DomainMatrix([[sp.QQ.from_sympy(sp.Rational(moments((p[0], p[1], 1))[k]))] for p in monos], (len(monos), 1), sp.QQ)
        c = A.lu_solve(b).to_Matrix()
        polys[k] = sp.expand(sum(c[t] * J0 ** a * J1 ** b_ * J2 ** (k - a - b_) for t, (a, b_) in enumerate(monos)))
        for test in [(3, -2, 5), (-7, 4, 2), (1, 1, 0), (2, 0, 0), (0, 3, 0)]:
            assert moments(test)[k] == polys[k].subs({J0: test[0], J1: test[1], J2: test[2]}), (I, k, test)
    return polys


def common_real_zeros(m, syms):
    """Every real projective common zero of m3, m5: the signs of J0, J1 (at J2 = 1), whether m7 != 0 there,
    and whether J0 > J1 > J2 = 1 holds at it.

    J2 = 0 must carry none (resultant of the two binary forms non-zero, m3(1, 0, 0) non-zero). On J2 = 1 the
    common zeros sit at the real roots of the resultant in J1 (the leading coefficients in J1 are constants, so
    it specializes), and since the degree-1 subresultant's leading coefficient is checked non-zero at each root,
    there J1 = -s10/s11. Signs and m7 are read by interval arithmetic on exact isolating intervals.
    """
    import mpmath
    iv = mpmath.iv
    iv.dps = 60
    J0, J1, J2 = syms
    a0, b0 = m[3].subs({J2: 0, J1: 1}), m[5].subs({J2: 0, J1: 1})
    assert sp.resultant(a0, b0, J0) != 0 and m[3].subs({J0: 1, J1: 0, J2: 0}) != 0, "a common zero on J2 = 0"
    a, b, c = (sp.expand(m[k].subs(J2, 1)) for k in (3, 5, 7))
    assert sp.Poly(a, J1).LC().is_Rational and sp.Poly(b, J1).LC().is_Rational
    res = sp.Poly(sp.resultant(a, b, J1), J0)
    assert res.degree() > 0, "m3 and m5 share a factor: the resultant vanishes"
    S1 = sp.Poly(sp.subresultants(a, b, J1)[-2], J1)
    assert S1.degree() == 1
    s11, s10 = S1.coeff_monomial(J1), S1.coeff_monomial(1)

    def ev(e, *args):
        tot = iv.mpf(0)
        for mono, co in sp.Poly(e, *(J0, J1)[:len(args)]).terms():
            p, q = sp.fraction(co)
            t = iv.mpf(int(p)) / iv.mpf(int(q))
            for v, e_ in zip(args, mono):
                t = t * v ** e_
            tot = tot + t
        return tot

    def sign(v):
        return "+" if v.a > 0 else "-" if v.b < 0 else "?"

    out = []
    for (lo, hi), _ in res.intervals(eps=sp.Rational(1, 10**40)):
        p_lo, q_lo = sp.fraction(lo)
        p_hi, q_hi = sp.fraction(hi)
        X = iv.mpf([(iv.mpf(int(p_lo)) / iv.mpf(int(q_lo))).a, (iv.mpf(int(p_hi)) / iv.mpf(int(q_hi))).b])
        den = ev(s11, X)
        assert not den.a <= 0 <= den.b, "degree-1 subresultant degenerate at a root"
        x1 = ev(-s10, X) / den
        m7 = ev(c, X, x1)
        assert "?" not in (sign(X), sign(x1)), "a sign not decided"
        out.append((sign(X), sign(x1), not m7.a <= 0 <= m7.b, X.a > x1.b and x1.a > 1))
    return out


def split_moments(I, syms, ks=(3, 5, 7, 9)):
    """mu_k = Tr (L + s)^k with the static splitting wQ·T20 at offset w = 0, exact over Q(i), as polynomials in
    J0, J1, J2 and q6 = wQ/sqrt(6), homogeneous of degree k.

    The splitting is diagonal and commutes with the rational similarity, so it adds -i·q·(t_a - t_b) to the
    cell (a, b), t_m = 3m² - I(I+1); real and imaginary parts are carried as two rational matrices. Fitted on
    the principal lattice (i, j, l, J2 = 1), i + j + l <= k, checked off the lattice, and every trace is real.
    """
    from sympy.polys.matrices import DomainMatrix
    n, blocks = rational_blocks(I)
    ms = [I - k for k in range(int(2 * I) + 1)]
    d = len(ms)
    t = [3 * m * m - I * (I + 1) for m in ms]
    QQ = sp.QQ
    dm = []
    for p, parts in zip(range(-(d - 1), d), blocks):
        cells = [(i, i + p) for i in range(d) if 0 <= i + p < d]
        size = len(cells)
        conv = [DomainMatrix([[QQ.from_sympy(P[r, c]) for c in range(size)] for r in range(size)], (size, size), QQ)
                for P in parts]
        h = DomainMatrix.diag([QQ.from_sympy(-(t[i] - t[j])) for i, j in cells], QQ, (size, size))
        dm.append((conv, h, size))

    def tr(M):
        return sum((M[i, i].element for i in range(M.shape[0])), QQ(0))

    def moments(J, q):
        A_s = [conv[0] * QQ.from_sympy(sp.Rational(J[0])) + conv[1] * QQ.from_sympy(sp.Rational(J[1]))
               + conv[2] * QQ.from_sympy(sp.Rational(J[2])) for conv, _, _ in dm]
        s = -sum((tr(A) for A in A_s), QQ(0)) / n
        out = {k: [QQ(0), QQ(0)] for k in ks}
        for A, (_, h, size) in zip(A_s, dm):
            A = A + DomainMatrix.eye(size, QQ) * s
            B = h * QQ.from_sympy(sp.Rational(q))
            X, Y = A, B
            for k in range(2, max(ks) + 1):
                X, Y = X * A - Y * B, X * B + Y * A
                if k in out:
                    out[k][0] += tr(X)
                    out[k][1] += tr(Y)
        return out

    J0, J1, J2, q = syms
    polys = {}
    for k in ks:
        monos = [(a, b, c) for a in range(k + 1) for b in range(k + 1 - a) for c in range(k + 1 - a - b)]
        A = DomainMatrix([[QQ(p[0] ** a * p[1] ** b * p[2] ** c) for a, b, c in monos] for p in monos], (len(monos),) * 2, QQ)
        vals = [moments((p[0], p[1], 1), p[2])[k] for p in monos]
        assert all(v[1] == 0 for v in vals), "an imaginary trace"
        sol = A.lu_solve(DomainMatrix([[v[0]] for v in vals], (len(monos), 1), QQ)).to_Matrix()
        polys[k] = sp.expand(sum(sol[r] * J0 ** a * J1 ** b * q ** c * J2 ** (k - a - b - c) for r, (a, b, c) in enumerate(monos)))
        for test in [(3, -2, 5, 7), (-7, 4, 2, -3), (1, 1, 0, 2), (2, 0, 0, 1), (0, 3, 0, 0)]:
            got = moments(test[:3], test[3])[k]
            assert got[1] == 0 and sp.Rational(got[0]) == polys[k].subs(dict(zip(syms, test))), (I, k, test)
    return polys


def split_centre_points(P, syms):
    """Exact elimination of mu3 = mu5 = mu7 = mu9 = 0 at w = 0 with a splitting.

    In u = q6², mu3 = c + l·u. Chart J2 = 1, branch l != 0: u = -c/l, g_k = l^deg·mu_k(u = -c/l) with the spurious
    powers of l divided out; candidate J0 are the roots of gcd(Res_J1(g5, g7), Res_J1(g5, g9)). A linear factor is
    solved exactly; a non-linear one must have its common zeros with g5, g7, g9 on l = 0 (the ideal with 1 - z·l
    added is the unit ideal). Branch l = 0 (then c = 0 too): mu5, mu7, mu9 must share a root in u, here a gcd of resultants.
    The line J2 = 0 by Groebner bases. Returns the rational points (J0, J1, u) of the chart and whether every
    other case is empty.
    """
    J0, J1, J2, q = syms
    u = sp.Symbol("u")

    def in_u(e):
        return sp.expand(sp.expand(e).replace(lambda w_: w_.is_Pow and w_.base == q, lambda w_: u ** (w_.exp // 2)))

    F = {k: in_u(P[k].subs(J2, 1)) for k in P}
    assert all(not f.has(q) for f in F.values()), "an odd power of q"
    p3 = sp.Poly(F[3], u)
    assert p3.degree() == 1
    c, l = p3.coeff_monomial(1), p3.coeff_monomial(u)
    Lp = sp.Poly(l, J0, J1)
    assert Lp.degree(J1) == 1 and Lp.coeff_monomial(J1).is_Rational, "l is not linear in J1 with a constant coefficient"

    def sub(f):
        pf = sp.Poly(f, u)
        g = sp.Poly(sum(co * (-c) ** e[0] * l ** (pf.degree() - e[0]) for e, co in pf.terms()), J0, J1)
        while g.rem(Lp).is_zero:
            g = g.quo(Lp)
        return g.as_expr()

    g5, g7, g9 = sub(F[5]), sub(F[7]), sub(F[9])
    r57, r59 = sp.Poly(sp.resultant(g5, g7, J1), J0), sp.Poly(sp.resultant(g5, g9, J1), J0)
    assert r57.degree() > 0 and r59.degree() > 0
    points, rest_empty = [], True
    for f, _ in sp.factor_list(sp.gcd(r57, r59).as_expr())[1]:
        if not f.has(J0):
            continue
        if sp.Poly(f, J0).degree() == 1:
            x0 = sp.solve(f, J0)[0]
            h = sp.gcd(sp.gcd(sp.Poly(g5.subs(J0, x0), J1), sp.Poly(g7.subs(J0, x0), J1)), sp.Poly(g9.subs(J0, x0), J1))
            for x1 in sp.Poly(h, J1).all_roots():
                if x1.is_real and l.subs({J0: x0, J1: x1}) != 0:
                    uv = -c.subs({J0: x0, J1: x1}) / l.subs({J0: x0, J1: x1})
                    assert all(sp.simplify(F[k].subs({J0: x0, J1: x1, u: uv})) == 0 for k in (3, 5, 7, 9))
                    points.append((x0, x1, uv))
        else:
            z = sp.Symbol("z")              # Rabinowitsch: no common zero with l != 0
            rest_empty &= sp.groebner([f, g5, g7, g9, 1 - z * l], z, J1, J0, order="grevlex").exprs == [1]
    x1_of = sp.solve(l, J1)[0]
    M = [sp.expand(F[k].subs(J1, x1_of)) for k in (5, 7, 9)]
    rest_empty &= sp.gcd(sp.gcd(sp.Poly(sp.expand(c.subs(J1, x1_of)), J0), sp.Poly(sp.resultant(M[0], M[1], u), J0)),
                         sp.Poly(sp.resultant(M[0], M[2], u), J0)).degree() == 0
    line = [in_u(P[k].subs({J2: 0, J1: 1})) for k in (3, 5, 7, 9)]
    rest_empty &= sp.groebner(line, u, J0, order="lex").exprs == [1]
    corner = [sp.Poly(in_u(P[k].subs({J0: 1, J1: 0, J2: 0})), u) for k in (3, 5, 7, 9)]
    g = corner[0]
    for f in corner[1:]:
        g = sp.gcd(g, f)
    rest_empty &= g.degree() == 0
    return points, rest_empty


def tensor_dictionary(L, syms):
    """The sixteen irreducible tensors T_{l,p} in Pauli strings, against the generator's string classes."""
    print("\nthe irreducible tensors in strings")
    J0, J1, J2, wQ, w = syms
    R = sp.Rational
    t = sp.symbols("t", positive=True)
    ms, Iz, Tj = spin_ops(R(3, 2))
    d = 4
    Ip = sp.zeros(d)
    for k in range(1, d):
        Ip[k - 1, k] = sp.sqrt(R(15, 4) - ms[k] * (ms[k] + 1))
    Im = Ip.T
    Ix, Iy = (Ip + Im) / 2, (Ip - Im) / (2 * sp.I)
    cm = lambda A, B: A * B - B * A
    ip = lambda A, B: sp.simplify((A.H * B).trace())
    zero = lambda M: M.applyfunc(sp.simplify).is_zero_matrix
    # T_{l,l} ∝ I+^l, lowered by [I-, ·]; normalized to Tr(T†T) = 1
    Tl = {}
    for l in range(4):
        top = Ip ** l
        Tl[(l, l)] = top / sp.sqrt(ip(top, top))
        for p in range(l, -l, -1):
            Tl[(l, p - 1)] = (cm(Im, Tl[(l, p)]) / sp.sqrt((l + p) * (l - p + 1))).applyfunc(sp.simplify)
    claim("the sixteen T_{l,p} built by the lowering ladder are orthonormal, carry rank l (Casimir l(l + 1)) and order p",
          all(zero(cm(Ix, cm(Ix, M)) + cm(Iy, cm(Iy, M)) + cm(Iz, cm(Iz, M)) - l * (l + 1) * M) and zero(cm(Iz, M) - p * M)
              for (l, p), M in Tl.items())
          and all(ip(Tl[a], Tl[b]) == (1 if a == b else 0) for a in Tl for b in Tl))

    claim("at rank 2 the ladder's tensors are the Conventions' T_{2,m} normalized (the ladder's phases and Condon-Shortley's "
          "agree there, (-1)^l = 1)",
          all(ip(Tj[m], Tj[m]) == 6 and zero(Tl[(2, m)] - Tj[m] / sp.sqrt(6)) for m in range(-2, 3)))

    P1 = {"I": sp.eye(2), "X": sp.Matrix([[0, 1], [1, 0]]), "Y": sp.Matrix([[0, -sp.I], [sp.I, 0]]), "Z": sp.diag(1, -1)}
    St = {a + b: sp.kronecker_product(P1[a], P1[b]) for a in "IXYZ" for b in "IXYZ"}
    gam = ["ZZ", "ZX", "ZY", "XI", "YI"]
    biv = [k for k in St if k != "II" and k not in gam]

    def same_span(A, B):
        vA = sp.Matrix.hstack(*[M.reshape(d * d, 1) for M in A])
        vB = sp.Matrix.hstack(*[M.reshape(d * d, 1) for M in B])
        return vA.rank(simplify=True) == vB.rank(simplify=True) == sp.Matrix.hstack(vA, vB).rank(simplify=True)
    claim("rank 0 is II, rank 2 spans the five Dirac strings ZZ, ZX, ZY, XI, YI, and ranks 1 and 3 together span the "
          "ten remaining strings, the products of two Dirac strings; rank 1 alone and rank 3 alone are the span of no set of "
          "strings: of the ten, none lies in rank 1 (dimension 3) and two, XZ and YZ, in rank 3 (dimension 7)",
          same_span([Tl[(0, 0)]], [St["II"]]) and same_span([Tl[(2, p)] for p in range(-2, 3)], [St[k] for k in gam])
          and same_span([Tl[(l, p)] for l in (1, 3) for p in range(-l, l + 1)], [St[k] for k in biv])
          and {l: sorted(k for k in biv if sum(sp.Abs(ip(Tl[(l, p)], St[k])) ** 2 for p in range(-l, l + 1)) == 4)
               for l in (1, 3)} == {1: [], 3: ["XZ", "YZ"]})

    s3 = sp.sqrt(3)
    ct = lambda sg: St["XX"] + St["YY"] + sg * sp.I * (St["YX"] - St["XY"])
    table = {(0, 0): St["II"], (1, 0): 2 * St["ZI"] + St["IZ"], (2, 0): St["ZZ"], (3, 0): 2 * St["IZ"] - St["ZI"]}
    for sg in (1, -1):
        table[(1, sg)] = s3 * (St["IX"] + sg * sp.I * St["IY"]) + ct(sg)
        table[(3, sg)] = 2 * (St["IX"] + sg * sp.I * St["IY"]) - s3 * ct(sg)
        table[(2, sg)] = St["ZX"] + sg * sp.I * St["ZY"]
        table[(2, 2 * sg)] = St["XI"] + sg * sp.I * St["YI"]
        table[(3, 2 * sg)] = St["XZ"] + sg * sp.I * St["YZ"]
        table[(3, 3 * sg)] = St["XX"] - St["YY"] + sg * sp.I * (St["XY"] + St["YX"])

    def proportional(A, B):
        v, u = A.reshape(d * d, 1), B.reshape(d * d, 1)
        return sp.Matrix.hstack(v, u).rank(simplify=True) == 1
    claim("the page's table: each T_{l,p} is proportional to its string combination (sixteen rows), and a row with the "
          "rank-1 and rank-3 weights at order 1 swapped is not",
          len(table) == 16 and all(proportional(Tl[k], M) for k, M in table.items())
          and not proportional(Tl[(1, 1)], 2 * (St["IX"] + sp.I * St["IY"]) - s3 * ct(1)))

    L0 = L.subs({wQ: 0, w: 0})
    vec = lambda M: M.reshape(d * d, 1)

    def rate(M):
        v, m = L0 * vec(M), vec(M)
        k = next(i for i in range(d * d) if m[i] != 0)
        lam = sp.simplify(v[k] / m[k])
        return lam if zero(v - lam * m) else None
    eigen = {(0, 0): 0, (2, 0): -6 * (J1 + J2), (2, 1): -3 * (J0 + J1 + 2 * J2), (2, -1): -3 * (J0 + J1 + 2 * J2),
             (2, 2): -3 * (J0 + 2 * J1 + J2), (2, -2): -3 * (J0 + 2 * J1 + J2),
             (3, 2): -3 * (J0 + J2), (3, -2): -3 * (J0 + J2), (3, 3): -3 * (J1 + J2), (3, -3): -3 * (J1 + J2)}
    claim("at wQ = w = 0 ten of the sixteen are eigenoperators of the generator with the string classes' rates (rank 0, "
          "all of rank 2, rank 3 at |p| = 2, 3); the six T_{1,p}, T_{3,p} with |p| <= 1 are not",
          all(rate(Tl[k]) is not None and sp.expand(rate(Tl[k]) - r) == 0 for k, r in eigen.items())
          and all(rate(Tl[(l, p)]) is None for l in (1, 3) for p in (-1, 0, 1)))

    def split(M, keys):
        A = sum((ip(St[k], M) / 4 * St[k] for k in keys), sp.zeros(d))
        return A, M - A
    sat_keys, pop_keys = ("IX", "IY"), ("ZI",)
    weights = {}
    for (l, p) in [(1, 0), (3, 0), (1, 1), (3, 1), (1, -1), (3, -1)]:
        A, B = split(Tl[(l, p)], pop_keys if p == 0 else sat_keys)
        weights[(l, p)] = (ip(A, A), ip(B, B), rate(A), rate(B))
    claim("each of the six is a turn of two string classes: T_{1,0} = 4/5 on ZI (6J2) + 1/5 on IZ (6J1) and T_{3,0} the "
          "other way round; T_{1,±1} = 3/5 on the satellites (3(J0 + J1)) + 2/5 on the central transition (c1), T_{3,±1} "
          "the other way round (squared norms)",
          sp.expand(weights[(1, 0)][2] + 6 * J2) == 0 and sp.expand(weights[(1, 0)][3] + 6 * J1) == 0
          and weights[(1, 0)][:2] == (R(4, 5), R(1, 5)) and weights[(3, 0)][:2] == (R(1, 5), R(4, 5))
          and all(weights[(1, p)][:2] == (R(3, 5), R(2, 5)) and weights[(3, p)][:2] == (R(2, 5), R(3, 5))
                  and sp.expand(weights[(1, p)][2] + 3 * (J0 + J1)) == 0 and sp.expand(weights[(1, p)][3] + 3 * (J1 + J2)) == 0
                  for p in (1, -1)))

    sat, ct = split(Tl[(1, 1)], sat_keys)
    f13 = sp.simplify(ip(Tl[(3, 1)], sat) * sp.exp(rate(sat) * t) + ip(Tl[(3, 1)], ct) * sp.exp(rate(ct) * t))
    claim("the rank-3 content of e^{Lt}·T_{1,1} at wQ = w = 0 is (sqrt6/5)·(e^{-3(J0 + J1)t} - e^{-c1·t}) in the ladder's phases: zero at t = 0, "
          "and identically zero exactly when J0 = J2, where the satellites' rate meets the dark centre",
          sp.simplify(f13 - sp.sqrt(6) / 5 * (sp.exp(-3 * (J0 + J1) * t) - sp.exp(-3 * (J1 + J2) * t))) == 0
          and sp.simplify(f13.subs(J0, J2)) == 0 and sp.simplify(f13.subs({J0: 1, J1: 1, J2: 2, t: 1})) != 0)

    S = lambda X: sp.diag(1, -1, -1, 1) * X.T
    coef = lambda M: {k: ip(Tl[k], M) for k in Tl if ip(Tl[k], M) != 0}
    claim("the one map S(X) = Gamma0·X^T on the tensors: T_{0,0} <-> T_{2,0} (equilibrium and quadrupolar order), "
          "T_{2,±2} -> ±T_{3,∓2} and back (the double quanta of rank 2 and 3 are each other's mirror image, rates summing "
          "to 2c2), T_{3,±3} -> -T_{3,∓3}; on (T_{1,0}, T_{3,0}) the reflection [[4/5, 3/5], [3/5, -4/5]]",
          coef(S(Tl[(0, 0)])) == {(2, 0): 1} and coef(S(Tl[(2, 0)])) == {(0, 0): 1}
          and coef(S(Tl[(2, 2)])) == {(3, -2): 1} and coef(S(Tl[(2, -2)])) == {(3, 2): -1}
          and coef(S(Tl[(3, 2)])) == {(2, -2): 1} and coef(S(Tl[(3, -2)])) == {(2, 2): -1}
          and coef(S(Tl[(3, 3)])) == {(3, -3): -1} and coef(S(Tl[(3, -3)])) == {(3, 3): -1}
          and coef(S(Tl[(1, 0)])) == {(1, 0): R(4, 5), (3, 0): R(3, 5)}
          and coef(S(Tl[(3, 0)])) == {(1, 0): R(3, 5), (3, 0): R(-4, 5)}
          and sp.expand(eigen[(2, 2)] + eigen[(3, 2)] + 6 * (J0 + J1 + J2)) == 0)

    claim("S at order 1 mixes ranks 1, 2 and 3: S(T_{1,1}) = (2/5)·T_{1,-1} - (sqrt15/5)·T_{2,-1} - (sqrt6/5)·T_{3,-1}; and the "
          "double quanta of rank 2 and 3 are the sum and the difference of the pair's two cells |3/2><-1/2|, |1/2><-3/2|",
          coef(S(Tl[(1, 1)])) == {(1, -1): R(2, 5), (2, -1): -sp.sqrt(15) / 5, (3, -1): -sp.sqrt(6) / 5}
          and proportional(Tl[(2, 2)], sp.Matrix(4, 4, lambda a, b: 1 if (a, b) in ((0, 2), (1, 3)) else 0))
          and proportional(Tl[(3, 2)], sp.Matrix(4, 4, lambda a, b: {(0, 2): -1, (1, 3): 1}.get((a, b), 0))))

    Lw = L.subs({wQ: 0})
    Lq = L.subs({w: 0})

    def value_at(Lx, M):
        """The eigenvalue of M under Lx, or None when M is no eigenoperator."""
        v, m = Lx * vec(M), vec(M)
        k = next(i for i in range(d * d) if m[i] != 0)
        lam = sp.simplify(v[k] / m[k])
        return lam if zero(v - lam * m) else None
    claim("at wQ = 0 and any offset the same ten are eigenoperators, at the rate less i·p·w, and the six are not; with a "
          "splitting only T_{0,0}, T_{2,0} and T_{3,±3} stay eigenoperators",
          all(value_at(Lw, Tl[k]) is not None and sp.expand(value_at(Lw, Tl[k]) - r + sp.I * k[1] * w) == 0
              for k, r in eigen.items())
          and all(value_at(Lw, Tl[(l, p)]) is None for l in (1, 3) for p in (-1, 0, 1))
          and {k for k in Tl if value_at(Lq, Tl[k]) is not None} == {(0, 0), (2, 0), (3, 3), (3, -3)})

    Kp1, Kp2 = sp.symbols("K1 K2", real=True)
    unvec = lambda v: v.reshape(d, d)
    HLS = (Kp1 * (Tj[1].H * Tj[1] - Tj[-1].H * Tj[-1]) + Kp2 * (Tj[2].H * Tj[2] - Tj[-2].H * Tj[-2])).applyfunc(sp.simplify)
    ad = lambda Hx, M: (Hx * M - M * Hx).applyfunc(sp.simplify)

    def freq(M):
        A = ad(HLS, M)
        k = next((a, b) for a in range(d) for b in range(d) if M[a, b] != 0)
        f = sp.simplify(A[k] / M[k])
        return f if zero(A - f * M) else None
    sat11, ct11 = split(Tl[(1, 1)], sat_keys)
    turned_parts = [split(Tl[(l, p)], sat_keys) for l in (1, 3) for p in (1, -1)]
    claim("the dynamic frequency shift keeps all ten: the Lamb-shift Hamiltonian gives each of them one frequency on all "
          "its cells; in the four at |p| = 1 it moves the satellite part (-6K1) against the central transition (6(K1 - K2)), "
          "and the two at order 0 it leaves still",
          all(freq(Tl[k]) is not None for k in eigen)
          and all(freq(a_) is not None and freq(b_) is not None and sp.expand(freq(a_) - freq(b_)) != 0
                  and sp.expand(sp.Abs(freq(a_)) - sp.Abs(freq(sat11))) == 0 for a_, b_ in turned_parts)
          and sp.expand(freq(sat11) + 6 * Kp1) == 0 and sp.expand(freq(ct11) - 6 * (Kp1 - Kp2)) == 0
          and all(freq(Tl[(l, p)]) is None for l in (1, 3) for p in (1, -1)) and freq(Tl[(1, 0)]) == 0 and freq(Tl[(3, 0)]) == 0)

    fed = ad(Tj[0], Tl[(2, 1)])
    span3 = lambda *Ms: sp.Matrix.hstack(*[vec(M) for M in Ms]).rank(simplify=True)
    claim("the splitting carries T_{2,1} onto the satellite direction, the part of T_{1,1} and T_{3,1} on IX, IY, which it "
          "meets in both ranks; relaxation alone keeps T_{1,1} inside span(T_{1,1}, T_{3,1}), so it reaches rank 3 and "
          "not rank 2",
          span3(fed, sat11) == 1 and ip(Tl[(1, 1)], fed) != 0 and ip(Tl[(3, 1)], fed) != 0
          and span3(Tl[(1, 1)], Tl[(3, 1)], L0 * vec(Tl[(1, 1)])) == 2
          and ip(Tl[(2, 1)], unvec(L0 * vec(Tl[(1, 1)]))) == 0)

    def cells_of(ks):
        return [(a, b) for a in range(d) for b in range(d) if abs(ms[a] - ms[b]) in ks]
    inside = lambda ks: [k for k, M in St.items()
                         if all((a, b) in cells_of(ks) for a in range(d) for b in range(d) if M[a, b] != 0)]
    claim("an order filter projects onto a span of strings exactly at p = 0 (II, IZ, ZI, ZZ) and |p| = 2 (XI, YI, XZ, YZ): "
          "there the strings inside fill the order space; at |p| = 1 four strings for six cells, at |p| = 3 none for two",
          sorted(inside({0})) == ["II", "IZ", "ZI", "ZZ"] and sorted(inside({2})) == ["XI", "XZ", "YI", "YZ"]
          and len(cells_of({1})) == 6 and sorted(inside({1})) == ["IX", "IY", "ZX", "ZY"]
          and len(cells_of({3})) == 2 and inside({3}) == [])

    from sympy.physics.quantum.spin import Rotation
    beta = sp.symbols("beta", real=True)
    dW = lambda j, m, mp: sp.simplify(Rotation.d(j, m, mp, beta).doit())
    magic = sp.acos(1 / sp.sqrt(3))
    combos = lambda j: [sp.simplify(sp.expand_trig(dW(j, 2, 1) + sg * dW(j, 2, -1))) for sg in (1, -1)]
    claim("the magic angle: a rotation by beta = arccos(1/sqrt3) carries no rank-3 coherence between the orders ±1 and ±2 in "
          "the combination d3_{2,1} - d3_{2,-1} (a multiple of sin(beta)(3cos²beta - 1), sympy's convention for d), while "
          "d3_{2,1} + d3_{2,-1} and neither rank-2 combination vanishes there",
          sp.simplify(combos(3)[1].subs(beta, magic)) == 0 and sp.simplify(combos(3)[0].subs(beta, magic)) != 0
          and not sp.simplify(combos(3)[1] / (sp.sin(beta) * (3 * sp.cos(beta) ** 2 - 1))).free_symbols
          and all(sp.simplify(c.subs(beta, magic)) != 0 for c in combos(2)))

    xx_yy = St["XX"] + St["YY"]
    xx_my = St["XX"] - St["YY"]
    order = lambda M: {p for p in range(-3, 4) for a in range(d) for b in range(d) if M[a, b] != 0 and ms[a] - ms[b] == p}
    popc = lambda M: {bin(a).count("1") - bin(b).count("1") for a in range(d) for b in range(d) if M[a, b] != 0}
    claim("coherence order is not a property of one string: XX holds p = ±1 and ±3; XX + YY is the central transition "
          "(p = ±1), XX - YY the triple quantum (p = ±3), both in one string class at c1, so a triple-quantum filter splits "
          "what the watching does not; and p is not the qubit popcount difference (the triple quantum's is ±2, the central "
          "transition's 0)",
          order(St["XX"]) == {-3, -1, 1, 3} and order(xx_yy) == {-1, 1} and order(xx_my) == {-3, 3}
          and sp.expand(rate(xx_yy) + 3 * (J1 + J2)) == 0 and sp.expand(rate(xx_my) + 3 * (J1 + J2)) == 0
          and popc(xx_my) == {-2, 2} and popc(xx_yy) == {0})


def experiment_in_strings(L, syms):
    """The experiment in strings: the labelling, the coherence order, the preparation, the pulses, the phase cycle, the
    receiver and the pool label, in Souza et al.'s labelling, every operator built from the spin matrices first."""
    print("\nthe experiment in strings")
    J0, J1, J2, wQ, w = syms
    R = sp.Rational
    t, ph = sp.symbols("t phi", real=True)
    ms, Iz, _ = spin_ops(R(3, 2))
    d = 4
    Ip = sp.zeros(d)
    for k in range(1, d):
        Ip[k - 1, k] = sp.sqrt(R(15, 4) - ms[k] * (ms[k] + 1))
    Im = Ip.T
    Ix, Iy = (Ip + Im) / 2, (Ip - Im) / (2 * sp.I)
    zero = lambda M: M.applyfunc(sp.simplify).is_zero_matrix
    ip = lambda A, B: sp.simplify((A.H * B).trace())
    P1 = {"I": sp.eye(2), "X": sp.Matrix([[0, 1], [1, 0]]), "Y": sp.Matrix([[0, -sp.I], [sp.I, 0]]), "Z": sp.diag(1, -1)}
    St = {a + b: sp.kronecker_product(P1[a], P1[b]) for a in "IXYZ" for b in "IXYZ"}
    kz = lambda s: sum(c in "XY" for c in s)
    strings_of = lambda M: {s: sp.nsimplify(ip(S_, M) / 4) for s, S_ in St.items() if ip(S_, M) != 0}
    cells = [(a, b) for a in range(d) for b in range(d)]
    souza = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1)}               # level index -> (bit 1, bit 2), m = 3/2 .. -3/2
    z = lambda bit: 1 - 2 * bit

    def schmidt_rank(U):
        return sp.Matrix(4, 4, lambda r, c: U[2 * (r // 2) + c // 2, 2 * (r % 2) + c % 2]).rank(simplify=True)

    # the sodium page's bits: a = outer/inner, b = the sign of m; through a CNOT and a swap, b = bit 1, a = bit 1 XOR bit 2
    def relabel(a_of, b_of):
        Pm = sp.zeros(d)
        for i, (b1, b2) in souza.items():
            Pm[2 * a_of(b1, b2) + b_of(b1, b2), 2 * b1 + b2] = 1
        return Pm
    Pab = relabel(lambda b1, b2: b1 ^ b2, lambda b1, b2: b1)
    Pwrong = relabel(lambda b1, b2: b1, lambda b1, b2: b1 ^ b2)
    za, zb = sp.kronecker_product(P1["Z"], sp.eye(2)), sp.kronecker_product(sp.eye(2), P1["Z"])
    images = [strings_of(Pab * S_ * Pab.T) for S_ in St.values()]
    listed = {"ZI": ("IZ", 1), "IZ": ("ZZ", 1), "ZZ": ("ZI", 1), "IX": ("XI", 1), "XX": ("IX", 1), "XY": ("ZY", 1),
              "YY": ("ZX", -1)}
    claim("the page's bits a (outer/inner) and b (the sign of m) are Souza et al.'s bits through a CNOT and a swap, b = bit 1 "
          "and a = bit 1 XOR bit 2, written with a first: I_z = Z_b + Z_a·Z_b/2 and T20 ∝ Z_a, every string goes to one "
          "string with a sign ±1, the seven images the page lists among them, and 8 of the 15 strings to another k_Z; with "
          "a and b assigned the other way round I_z is not reproduced",
          zero(Pab * Iz * Pab.T - (zb + za * zb / 2)) and zero(Pab * St["ZZ"] * Pab.T - za)
          and all(len(v) == 1 and abs(list(v.values())[0]) == 1 for v in images)
          and all(strings_of(Pab * St[k_] * Pab.T) == {u_: sg_} for k_, (u_, sg_) in listed.items())
          and sum(kz(list(strings_of(Pab * S_ * Pab.T))[0]) != kz(s_) for s_, S_ in St.items()) == 8
          and not zero(Pwrong * Iz * Pwrong.T - (zb + za * zb / 2)))

    vo = lambda a, b: tuple((z(souza[a][i]) - z(souza[b][i])) // 2 for i in range(2))      # the page's v = (v1, v2)
    ab = {i: ((b1 ^ b2), b1) for i, (b1, b2) in souza.items()}
    vo_ab = lambda a, b: tuple((z(ab[a][i]) - z(ab[b][i])) // 2 for i in range(2))
    clash = {vo_ab(a, b) for a, b in cells if len({ms[c] - ms[e] for c, e in cells if vo_ab(c, e) == vo_ab(a, b)}) > 1}
    claim("the coherence order of |m><m'| is p = 2·v1 + v2 with v_i = (z_i - z_i')/2 the order of bit i alone (the matrix "
          "unit |0><1| at v = +1), its k_Z = |v1| + |v2| and the bits' popcount difference v1 + v2, on all sixteen cells; "
          "in the page's bits the bits' orders do not even fix p (v = (±1, 0) and (0, ±1) each carry two orders)",
          all(ms[a] - ms[b] == 2 * vo(a, b)[0] + vo(a, b)[1] for a, b in cells)
          and all(abs(vo(a, b)[0]) + abs(vo(a, b)[1]) == sum(souza[a][i] != souza[b][i] for i in range(2)) for a, b in cells)
          and all(sum(souza[b]) - sum(souza[a]) == vo(a, b)[0] + vo(a, b)[1] for a, b in cells)
          and clash == {(1, 0), (-1, 0), (0, 1), (0, -1)})

    vec = lambda M: M.reshape(d * d, 1)
    unvec = lambda v: v.reshape(d, d)
    Lx = lambda M: unvec(L * vec(M)).applyfunc(sp.simplify)
    sm = sp.Matrix([[0, 0], [1, 0]])                                   # |1><0|: amplitude damping toward bit value 1
    ad_damp = lambda M: (sp.kronecker_product(sm, sp.eye(2)) * M * sp.kronecker_product(sm.T, sp.eye(2))
                         - (sp.kronecker_product(sm.T * sm, sp.eye(2)) * M + M * sp.kronecker_product(sm.T * sm, sp.eye(2))) / 2)
    eps = sp.symbols("epsilon", positive=True)
    src = -Lx((sp.eye(d) + eps * Iz) / 4)                          # the constant part of L(rho - rho_eq), rho_eq thermal
    claim("the generator is unital, L(II) = 0, and trace preserving at every splitting and offset, so the identity stays put "
          "and only the deviation of a state moves; trace preservation alone would not say so (amplitude damping on one bit "
          "keeps the trace and moves the identity); a relaxation toward the thermal state (1 + eps·I_z)/4 has the source "
          "-L(rho_eq) = (eps/4)(6J2·ZI + 3J1·IZ), F120's form (1/4)·Σ_l Δγ_l·Z_l with Δγ = 6J2·eps on bit 1, 3J1·eps on bit 2",
          zero(Lx(sp.eye(d))) and all(sp.simplify(Lx(S_).trace()) == 0 for S_ in St.values())
          and all(sp.simplify(ad_damp(S_).trace()) == 0 for S_ in St.values()) and not zero(ad_damp(sp.eye(d)))
          and zero(src - (6 * J2 * eps * St["ZI"] + 3 * J1 * eps * St["IZ"]) / 4))

    t10, t30 = 2 * St["ZI"] + St["IZ"], 2 * St["IZ"] - St["ZI"]
    lam = {s_: sp.simplify(ip(St[s_], Lx(St[s_])) / 4) for s_ in ("ZI", "IZ")}
    eig = all(zero(Lx(St[s_]) - lam[s_] * St[s_]) for s_ in lam)
    flow = lambda M: sum((sp.exp(lam[s_] * t) * ip(St[s_], M) / 4 * St[s_] for s_ in lam), sp.zeros(d))  # e^{Lt}, span(ZI, IZ)
    unit = lambda M: ip(t30, M) / sp.sqrt(ip(t30, t30)) / sp.Abs(ip(t10, -Iz) / sp.sqrt(ip(t10, t10)))
    rank3 = sp.simplify(unit(Iz + flow(-2 * Iz)))                  # rho(0) = -I_z relaxing toward +I_z
    rank3_inf = sp.simplify(unit(flow(-Iz)))                       # the same start at the model's infinite temperature
    claim("the inversion recovery toward the thermal state: ZI and IZ are eigenoperators at every splitting and offset, at "
          "6J2 and 6J1; from -I_z toward +I_z the departure from the ratio 2 : 1 of I_z is the rank-3 population "
          "T30 ∝ 2·IZ - ZI, (4/5)·(e^(-6J2·t) - e^(-6J1·t)) in unit norm against the equilibrium magnetization, zero when "
          "J1 = J2; a saturation recovery (the deviation -I_z, the same as the inverted start relaxing at infinite "
          "temperature) gives half of it, the inversion's doubling",
          eig and sp.expand(lam["ZI"] + 6 * J2) == 0 and sp.expand(lam["IZ"] + 6 * J1) == 0
          and sp.simplify(rank3 - R(4, 5) * (sp.exp(-6 * J2 * t) - sp.exp(-6 * J1 * t))) == 0
          and sp.simplify(rank3_inf - R(2, 5) * (sp.exp(-6 * J2 * t) - sp.exp(-6 * J1 * t))) == 0)

    turn = (-sp.I * ph * Iz).exp()
    clock = sp.kronecker_product(P1["Z"], sp.diag(1, sp.I))         # the Weyl clock matrix of d = 4 here, PROOF_QUDIT_CLOCK_MIRROR
    claim("the turn about z factors in Souza et al.'s bits, e^(-i·phi·I_z) = e^(-i·phi·Z) ⊗ e^(-i·phi·Z/2), phi a symbol, "
          "and gives the cell |m><m'| the phase e^(-i(2v1 + v2)·phi); at 90 degrees it is the Weyl clock matrix Z ⊗ diag(1, i) of a "
          "four-level system up to the phase e^(-3i·pi/4); in the page's bits it is e^(-i·phi·Z_b)·(cos(phi/2) - "
          "i·sin(phi/2)·Z_a·Z_b), a product only at multiples of pi (operator Schmidt rank 2 at pi/5 and pi/2, 1 at pi)",
          zero(turn - sp.kronecker_product((-sp.I * ph * P1["Z"]).exp(), (-sp.I * ph * P1["Z"] / 2).exp()))
          and all(sp.simplify((turn * sp.Matrix(4, 4, lambda r, c: 1 if (r, c) == (a, b) else 0) * turn.H)[a, b]
                              - sp.exp(-sp.I * (2 * vo(a, b)[0] + vo(a, b)[1]) * ph)) == 0 for a, b in cells)
          and zero(turn.subs(ph, sp.pi / 2) - sp.exp(-3 * sp.I * sp.pi / 4) * clock)
          and all(sp.simplify(sp.expand_complex(e_)) == 0 for e_ in
                  Pab * turn * Pab.T - (-sp.I * ph * zb).exp() * (sp.cos(ph / 2) * sp.eye(d) - sp.I * sp.sin(ph / 2) * za * zb))
          and [schmidt_rank(Pab * turn.subs(ph, f_) * Pab.T) for f_ in (sp.pi / 5, sp.pi / 2, sp.pi)] == [2, 2, 1])

    xm = sp.symbols("x")                                            # decided by minimal polynomials, exactly
    keep = all(sp.minimal_polynomial(sum(sp.exp(sp.I * (p0 - p) * 2 * sp.pi * k / n) for k in range(n)) / n, xm)
               == (xm - 1 if (p - p0) % n == 0 else xm)
               for n in range(1, 9) for p in range(-6, 7) for p0 in range(-3, 4))
    R90x = sp.simplify((-sp.I * sp.pi / 2 * Ix).exp().applyfunc(sp.expand_complex))
    Rph = turn * R90x * turn.H                                       # the same pulse with its phase turned by phi
    path = all(sp.simplify(sp.expand_complex(Rph[a, c] * sp.conjugate(Rph[b, e]) - R90x[a, c] * sp.conjugate(R90x[b, e])
                                             * sp.exp(-sp.I * ((ms[a] - ms[b]) - (ms[c] - ms[e])) * ph))) == 0
               for a, b in cells for c, e in cells)
    f3 = sp.pi / 3
    direct = sp.simplify((-sp.I * sp.pi / 2 * (sp.cos(f3) * Ix + sp.sin(f3) * Iy)).exp().applyfunc(sp.expand_complex))
    indep = all(sp.simplify(sp.expand_complex(e_)) == 0 for e_ in direct - Rph.subs(ph, f3))
    steps = [2 * sp.pi * k_ / 8 for k_ in range(8)]                  # eight phase steps on the 90-degree pulse, from T30
    Tl30_ = t30 / sp.sqrt(ip(t30, t30))
    after = sp.simplify(R90x * Tl30_ * R90x.H)
    cyc = lambda p0: sp.simplify(sum((sp.exp(sp.I * p0 * f_) * Rph.subs(ph, f_) * Tl30_ * Rph.subs(ph, f_).H
                                      for f_ in steps), sp.zeros(d)) / 8)
    part = lambda M, p0: sp.Matrix(4, 4, lambda a, b: M[a, b] if ms[a] - ms[b] == p0 else 0)
    physical = (all(all(sp.simplify(sp.expand_complex(e_)) == 0 for e_ in cyc(p0) - part(after, p0)) for p0 in (3, 1, 2))
                and zero(part(after, 2)) and not zero(part(after, 3)) and not zero(part(after, 1)))
    claim("a pulse's phase turned by phi multiplies each pathway it carries from order p to p' by e^(-i(p' - p)·phi) (the "
          "90-degree pulse, phi a symbol, the turned form equal at pi/3 to the pulse built about its own axis); n uniform "
          "phase steps 2·pi·k/n, the scans weighted by e^(i·p0·phi_k), keep the pathways with p' - p ≡ p0 (mod n) and remove "
          "the others, n = 1 .. 8; run on the spin, eight steps of the 90-degree pulse on T30 keep exactly the part at the "
          "order p0 = 3, 1 or 2 (none at 2, some at 3 and 1)", path and indep and keep and physical)

    # two scans: the first 90-degree pulse at +-135 degrees about its phase step, the receiver fixed
    Rz = lambda f_: turn.subs(ph, f_)
    Ad = lambda U: (lambda M: U * M * U.H)
    exact = lambda M: M.applyfunc(lambda e_: sp.simplify(sp.expand_complex(e_)))
    mean2 = lambda f1, f2: (lambda M: exact((Ad(Rz(f1))(M) + Ad(Rz(f2))(M)) / 2))
    eq_on_strings = lambda F, G: all(zero(F(S_) - G(S_)) for S_ in St.values())
    a135, a270 = 3 * sp.pi / 4, 3 * sp.pi / 2
    pc2 = mean2(a135, -a135)
    factor = eq_on_strings(pc2, lambda M: exact(Ad(Rz(-a135))(mean2(0, a270)(M))))
    quiet = ["II", "ZI", "IZ", "ZZ"]
    scans = lambda M: exact((Ad(Rph.subs(ph, a135))(M) + Ad(Rph.subs(ph, -a135))(M)) / 2)
    on_quiet = all(zero(scans(St[s]) - pc2(Ad(R90x)(St[s]))) for s in quiet)
    off_quiet = all(not zero(scans(St[s]) - pc2(Ad(R90x)(St[s]))) for s in St if s not in quiet)   # all twelve
    h2 = sp.sqrt(2) / 2
    eigen = {"II": 1, "ZI": 1, "IZ": 1, "ZZ": 1, "IX": -h2, "IY": -h2, "ZX": -h2, "ZY": -h2,
             "XI": 0, "YI": 0, "XZ": 0, "YZ": 0}
    far = {(("XX", 1), ("YY", 1)): -h2, (("XY", -1), ("YX", 1)): -h2,
           (("XX", 1), ("YY", -1)): h2, (("XY", 1), ("YX", 1)): h2}
    weights = (all(zero(pc2(St[s]) - c * St[s]) for s, c in eigen.items())
               and all(zero(pc2(sum((c_ * St[s] for s, c_ in comb), sp.zeros(d)))
                            - lam * sum((c_ * St[s] for s, c_ in comb), sp.zeros(d))) for comb, lam in far.items())
               and not zero(pc2(St["XX"]) - h2 * St["XX"]) and not zero(pc2(St["XX"]) + h2 * St["XX"]))
    th = sp.symbols("theta", real=True)
    ad_sq_minus_1 = [sp.simplify(sp.exp(-2 * sp.I * th * pp) - 1) for pp in (1, 2, 3)]   # Ad(R_z(theta))^2 - 1 on the orders
    proj = {f_: eq_on_strings(lambda M: mean2(0, f_)(mean2(0, f_)(M)), mean2(0, f_))
            for f_ in (sp.pi / 2, sp.pi, 3 * sp.pi / 2, sp.pi / 4)}
    # Ad(R_z(theta))^2 = 1 on every order exactly at theta = 0 and pi in [0, 2 pi): solved, not sampled, through the
    # real part (a number of modulus 1 is 1 exactly when its real part is; solveset on the exponential itself, sympy
    # 1.14, returns {0} and misses pi)
    involutive = sp.Intersection(*[sp.solveset(sp.re(sp.expand_complex(e_ + 1)) - 1, th, sp.Interval.Ropen(0, 2 * sp.pi))
                                   for e_ in ad_sq_minus_1])
    criterion = (proj == {sp.pi / 2: False, sp.pi: True, 3 * sp.pi / 2: False, sp.pi / 4: False}
                 and involutive == sp.FiniteSet(0, sp.pi)
                 and zero(Rz(sp.pi) - sp.I * St["IZ"]) and zero(Rz(a270) - sp.exp(-sp.I * sp.pi / 4)
                                                                * sp.kronecker_product(P1["Z"], sp.diag(1, -sp.I))))
    hd = sp.kronecker_product(sp.eye(2), (P1["X"] + P1["Z"]) / sp.sqrt(2))   # an involution that is no Pauli string
    had = lambda M: (M + hd * M * hd.H) / 2
    half_turn = mean2(0, sp.pi)                                                    # (rho + IZ rho IZ)/2 up to the phase
    criterion = criterion and all(zero(half_turn(S_) - (S_ if s[1] in "IZ" else sp.zeros(d))) for s, S_ in St.items())
    cellm = lambda a, b: sp.Matrix(4, 4, lambda r, c: 1 if (r, c) == (a, b) else 0)
    factor_only = mean2(0, a270)                                                   # the common turn left out
    weights = weights and all(zero(factor_only(cellm(a, b)) - w_ * cellm(a, b))
                              for (a, b), w_ in {(0, 1): (1 + sp.I) / 2, (0, 3): (1 - sp.I) / 2,
                                                 (1, 0): (1 - sp.I) / 2, (3, 0): (1 + sp.I) / 2}.items())
    hadamard = eq_on_strings(lambda M: had(had(M)), had) and len(strings_of(hd)) > 1     # proportional to no string
    eps = sp.symbols("epsilon", real=True)
    cell_dq = sp.Matrix(4, 4, lambda r, c: 1 if (r, c) == (0, 2) else 0)            # |3/2><-1/2|, v = (1, 0)
    step = sp.simplify(sp.expand_complex(mean2(a135 + eps, -a135 - eps)(cell_dq)[0, 2]))
    residual = sp.simplify(step - sp.sin(2 * eps)) == 0 and step.subs(eps, sp.pi / 12) == R(1, 2)
    claim("two scans, the first 90-degree pulse at +-135 degrees about its phase step and the receiver fixed (One Sodium Pool "
          "or More's PC2): one common turn times the mean over {1, R_z(270 deg)}, R_z(270 deg) = e^(-i·pi/4)·Z ⊗ diag(1, -i); on "
          "what the pulse makes of the quiet edge the two scans are that mean after the pulse (and on none of the twelve other strings); on the "
          "strings the quiet edge at 1, v = (0, +-1) at -1/sqrt 2, v = (+-1, 0) at 0, and on the far edge XX + YY, XY - YX at "
          "-1/sqrt 2 and XX - YY, XY + YX at +1/sqrt 2, XX itself cut, the factor alone (1 + i)/2 on the order 1 and (1 - i)/2 on the order 3; the mean over {1, R_z(theta)} a projector at 180 degrees "
          "(R_z(180 deg) = i·IZ, the mean keeping the strings whose second letter is I or Z) and not at 45, 90, 270, Ad(R_z(theta))^2 = 1 exactly at 0 and 180 degrees; the mean over a "
          "one-bit Hadamard, an involution proportional to no Pauli string, also a projector; a step 135 + eps leaves sin 2·eps at v = (+-1, 0), 1/2 at 15 degrees",
          factor and on_quiet and off_quiet and weights and criterion and hadamard and residual)

    R180 = sp.simplify(turn * (-sp.I * sp.pi * Ix).exp() * turn.H)
    prod = sp.I * sp.kronecker_product(P1["X"] * (2 * sp.I * ph * P1["Z"]).exp(), P1["X"] * (sp.I * ph * P1["Z"]).exp())
    stays = all(all(kz(u) == kz(s) for u in strings_of(sp.simplify(R180 * S_ * R180.H))) for s, S_ in St.items())
    signed = all(set(strings_of(sp.simplify(R180.subs(ph, f_) * S_ * R180.subs(ph, f_).H))) == {s}
                 for f_ in (0, sp.pi / 2) for s, S_ in St.items())
    direct180 = sp.simplify((-sp.I * sp.pi * (sp.cos(sp.pi / 3) * Ix + sp.sin(sp.pi / 3) * Iy)).exp().applyfunc(sp.expand_complex))
    signed = signed and all(sp.simplify(sp.expand_complex(e_)) == 0 for e_ in direct180 - prod.subs(ph, sp.pi / 3))
    flips = all(sp.simplify((R180 * sp.Matrix(4, 4, lambda r, c: 1 if (r, c) == (a, b) else 0) * R180.H)[3 - a, 3 - b]) != 0
                for a, b in cells)
    R90 = sp.simplify((-sp.I * sp.pi / 2 * Ix).exp().applyfunc(sp.expand_complex))
    claim("the ideal hard 180-degree pulse at phase phi (a symbol) is i·(X·e^(2i·phi·Z)) ⊗ (X·e^(i·phi·Z)), one anti-diagonal "
          "factor on each bit: it keeps every string on its k_Z and sends the cell |m><m'| to |-m><-m'|, p to -p; at 0 and 90 "
          "degrees it sends every string to ± itself (i·XX and -i·XY); the 90-degree pulse does not keep k_Z (IZ goes to "
          "XY), so the first can fail",
          zero(R180 - prod) and stays and flips and signed and strings_of(sp.simplify(R90 * St["IZ"] * R90.H)) == {"XY": 1})

    from framework import cube_tables as ctab
    from framework.diagnostics import cube_letters as cl
    offset = ctab.Setting(2, [("Z", (0,), 1), ("Z", (1,), R(1, 2))], [])          # I_z = ZI + IZ/2: two one-site fields
    split = ctab.Setting(2, [("ZZ", (0, 1), 1)], [])                               # the first-order splitting: a bond
    flip_both = [cl.site_map("a", 1, "a", 1, False), cl.site_map("a", 1, "a", 1, False)]
    both = ctab.Setting(2, offset.terms + split.terms, [])
    t_both = cl.read(both, "pi", transposed=True)                  # read answers this setting (its transposed branch)
    claim("the Theodolite's letter layer reads the echo in Souza et al.'s bits as the agarose page reads it in the bits a, b: "
          "the 180-degree pulse at phi = 0, anti-diagonal on both sites, reverses the offset ZI + IZ/2 and keeps the "
          "splitting ZZ, and no plain site-local monomial sandwich reverses both (reversing ZI and IZ keeps their product); "
          "its transposed branch finds rho -> rho^T, which reverses every real diagonal H and is no pulse",
          cl.verify(offset, "pi", flip_both) and cl.verify(split, "copy", flip_both) and not cl.verify(split, "pi", flip_both)
          and cl.read(both, "pi", transposed=False) is None and t_both is not None
          and t_both.kinds == [("d", "d"), ("d", "d")])

    ranks_ab = [schmidt_rank(Pab * sp.simplify(R180.subs(ph, f)) * Pab.T) for f in (0, sp.pi / 2, sp.pi / 6, sp.pi / 4)]
    claim("in the page's bits the same 180-degree pulse is a flip of b alone at phi = 0 (XX -> IX), the product Z_a·Y_b at "
          "phi = 90 degrees (XY -> ZY), and acts on both bits at 30 and 45 degrees (operator Schmidt ranks 1, 1, 2, 2)",
          ranks_ab == [1, 1, 2, 2]
          and strings_of(Pab * St["XX"] * Pab.T) == {"IX": 1} and strings_of(Pab * St["XY"] * Pab.T) == {"ZY": 1})

    Tl30 = t30 / sp.sqrt(ip(t30, t30))
    B30 = sp.simplify(R90 * Tl30 * R90.H)
    o3 = lambda sg: sp.sqrt(sum(sp.Abs(B30[a, b]) ** 2 for a, b in cells if ms[a] - ms[b] == 3 * sg))
    claim("the 90-degree pulse about x: I_z -> -I_y (rank 1 stays rank 1), IZ -> XY (from the quiet edge to k_Z = 2), "
          "ZI -> -(sqrt3/2)·IY - YX/2; it carries a unit-norm T30 onto the orders +3 and -3 with sqrt5/4 at each; its "
          "operator Schmidt rank is 4 in Souza et al.'s bits at every phase (the factoring turn, read at 0 and pi/7), and in "
          "the page's bits 2 at 0 and 4 at 30, 45 and 90 degrees",
          zero(R90 * Iz * R90.H + Iy) and strings_of(sp.simplify(R90 * St["ZI"] * R90.H)) == {"IY": -sp.sqrt(3) / 2, "YX": -R(1, 2)}
          and sp.simplify(o3(1) - sp.sqrt(5) / 4) == 0 and sp.simplify(o3(-1) - sp.sqrt(5) / 4) == 0
          and schmidt_rank(R90) == 4 and schmidt_rank(sp.simplify(turn.subs(ph, sp.pi / 7) * R90 * turn.subs(ph, sp.pi / 7).H)) == 4
          and [schmidt_rank(Pab * sp.simplify(turn.subs(ph, f_) * R90 * turn.subs(ph, f_).H) * Pab.T)
               for f_ in (0, sp.pi / 6, sp.pi / 4, sp.pi / 2)] == [2, 4, 4, 4])

    recv = {vo(a, b): Ip[a, b] for a, b in cells if Ip[a, b] != 0}
    T3m1 = 2 * (St["IX"] - sp.I * St["IY"]) - sp.sqrt(3) * (St["XX"] + St["YY"] - sp.I * (St["YX"] - St["XY"]))  # ∝ T_{3,-1}
    Kd1, Kd2 = sp.symbols("K1 K2", real=True)
    HLS_ = -3 * Kd2 * St["ZI"] - 3 * Kd1 * St["IZ"]                 # the dynamic frequency shift's Hamiltonian, the page's
    L0x = lambda M: unvec(L.subs({wQ: 0, w: 0}) * vec(M)).applyfunc(sp.simplify)
    sat_m = (St["IX"] - sp.I * St["IY"]) * ip(St["IX"] - sp.I * St["IY"], T3m1) / ip(St["IX"] - sp.I * St["IY"], St["IX"] - sp.I * St["IY"])
    parts = [sat_m, T3m1 - sat_m]                                   # the satellite and the central part, each one rate at wQ = 0
    rates_m = [sp.simplify(ip(P_, L0x(P_)) / ip(P_, P_)) for P_ in parts]
    T1m1 = Im / sp.sqrt(ip(Im, Im))
    back = sp.simplify(sum(sp.exp(r_ * t) * ip(T1m1, P_) for r_, P_ in zip(rates_m, parts)) / sp.sqrt(ip(T3m1, T3m1)))
    back = sp.simplify(back) if all(zero(L0x(P_) - r_ * P_) for r_, P_ in zip(rates_m, parts)) else None
    claim("the receiver: I+ = sqrt3·(I ⊗ |0><1|) + 2·(|0><1| ⊗ |1><0|), its cells at v = (0, 1) (the satellites, k_Z = 1, "
          "entry sqrt3) and v = (1, -1) (the central transition, k_Z = 2, entry 2), squared norms 6 : 4, so Tr(I+·rho) reads "
          "rho at v = (0, -1) and (-1, 1), one order at two k_Z, and there only the rank-1 combination: T_{2,-1} and T_{3,-1} "
          "are invisible to it, and so is all a 90-degree pulse carries from T30, a pulse keeping the rank, while I_z after "
          "one is read directly; at zero splitting the relaxation carries a unit-norm T_{3,-1} into T_{1,-1} as "
          "(sqrt6/5)(e^(-3(J0 + J1)t) - e^(-c1·t)), zero exactly when J0 = J2, and the splitting ZZ carries T_{3,-1} into the rank-2 "
          "strings ZX, ZY at first order in time and into the receiver's view at second order, and the dynamic shift "
          "-3K2·ZI - 3K1·IZ into the receiver's view at first order, 48·sqrt3·(2K1 - K2); no one-site observable (operator Schmidt rank 2 here, 3 in the page's bits)",
          zero(Ip - sp.sqrt(3) * sp.kronecker_product(sp.eye(2), sp.Matrix([[0, 1], [0, 0]]))
               - 2 * sp.kronecker_product(sp.Matrix([[0, 1], [0, 0]]), sm))
          and recv == {(0, 1): sp.sqrt(3), (1, -1): 2}
          and sum(sp.Abs(Ip[a, b]) ** 2 for a, b in cells if vo(a, b) == (0, 1)) == 6
          and sum(sp.Abs(Ip[a, b]) ** 2 for a, b in cells if vo(a, b) == (1, -1)) == 4
          and sp.simplify((Ip * T3m1).trace()) == 0 and sp.simplify((Ip * Im).trace()) != 0
          and sp.simplify((Ip * (St["ZX"] - sp.I * St["ZY"])).trace()) == 0
          and sp.simplify((Ip * R90 * Iz * R90.H).trace()) != 0
          and sp.simplify((Ip * (St["ZZ"] * T3m1 - T3m1 * St["ZZ"])).trace()) == 0
          and sp.expand(sp.simplify((Ip * (HLS_ * T3m1 - T3m1 * HLS_)).trace()) - 48 * sp.sqrt(3) * (2 * Kd1 - Kd2)) == 0
          and strings_of(St["ZZ"] * T3m1 - T3m1 * St["ZZ"]).keys() <= {"ZX", "ZY"}
          and sp.simplify((Ip * (St["ZZ"] * (St["ZZ"] * T3m1 - T3m1 * St["ZZ"])
                                 - (St["ZZ"] * T3m1 - T3m1 * St["ZZ"]) * St["ZZ"])).trace()) != 0
          and sp.simplify((Ip * R90 * t30 * R90.H).trace()) == 0
          and sp.simplify(back - sp.sqrt(6) / 5 * (sp.exp(-3 * (J0 + J1) * t) - sp.exp(-3 * (J1 + J2) * t))) == 0
          and schmidt_rank(Ip) == 2 and schmidt_rank(Pab * Ip * Pab.T) == 3)

    f0, g, k = sp.symbols("f0 g k", positive=True)                     # g = 1 - f0
    lab = [sp.sqrt(g * k) * sm, sp.sqrt(f0 * k) * sm.T]               # |1><0| out of pool 0, |0><1| back
    Llab = lambda A: sum((Lj * A * Lj.H - (Lj.H * Lj * A + A * Lj.H * Lj) / 2 for Lj in lab), sp.zeros(2))
    ptm = sp.Matrix(4, 4, lambda r, c: sp.simplify((P1["IXYZ"[r]] * Llab(P1["IXYZ"[c]])).trace() / 2))
    ptm1 = ptm.subs(g, 1 - f0)
    claim("pools: exchange between pools of fractions f0 and 1 - f0 is two one-site jumps on a label bit, |1><0| at "
          "(1 - f0)·k and |0><1| at f0·k; the fractions are its steady state, <Z_label> = 2·f0 - 1, and on the label's letters "
          "X and Y decay at k/2 and Z at k, with an arrow from I to Z of strength k·(2·f0 - 1): the letter cube's reading "
          "of a one-site jump (|0><1| at rate r: heights r/2, r/2, r and the arrow +r; |1><0|: the arrow -r), summed",
          zero(Llab(sp.diag(f0, g)).subs(g, 1 - f0))
          and zero(ptm1 - sp.Matrix([[0, 0, 0, 0], [0, -k / 2, 0, 0], [0, 0, -k / 2, 0], [k * (2 * f0 - 1), 0, 0, -k]]))
          and sp.expand((P1["Z"] * sp.diag(f0, 1 - f0)).trace() - (2 * f0 - 1)) == 0)
    pool_label_mirrors()
    qubit_label_twin()


def qubit_label_twin():
    """The same composition with a qubit in place of the spin: a qubit whose damping, Z dephasing and frequency follow the
    hopping label, as a T1 that switches between values does. One qubit, every parameter a symbol: the populations pair
    exactly where the damping rates agree or the first condition holds, the coherence (the page's 2 x 2 across the pools)
    where the frequencies agree or the first condition holds. A chain under Z dephasing (XXZ) whose dephasing profile is
    reversed between the pools, on bonds the reflection keeps: the third map with S = F1's Pi and V = the chain's reflection carries it to -L - (2·sigma + k),
    every parameter a symbol at N = 2 and at a point at N = 3; at N = 3 and unequal fractions the whole spectrum, by exact
    characteristic polynomials, pairs for the reflection-symmetric chain and not for bonds 1 and 2, nor for a profile of the same sum that
    is not reversed."""
    print("\nthe same composition on a qubit")
    import itertools
    from sympy.polys.matrices import DomainMatrix
    R = sp.Rational
    kron = sp.kronecker_product
    x = sp.symbols("x")
    e0, e1 = sp.symbols("e0 e1", positive=True)
    k = e0 + e1
    W = sp.Matrix([[-e0, e1], [e0, -e1]])
    Xl, Zl = sp.Matrix([[0, 1], [1, 0]]), sp.diag(1, -1)
    sz = sp.diag(1, -1)
    sm = sp.Matrix([[0, 1], [0, 0]])
    I2 = sp.eye(2)

    def Lq(g, G, w):
        H = w / 2 * sz
        L = -sp.I * (kron(H, I2) - kron(I2, H.T))
        L += g * (kron(sz, sz) - sp.eye(4))
        smd = sm.T * sm
        L += G * (kron(sm, sm) - kron(smd, I2) / 2 - kron(I2, smd.T) / 2)
        return L

    g0, g1, G0, G1 = sp.symbols("g0 g1 G0 G1", positive=True)
    w0, w1 = sp.symbols("w0 w1", real=True)
    Ld = sp.diag(Lq(g0, G0, w0), Lq(g1, G1, w1)) + kron(W, sp.eye(4))
    pop, coh = [0, 3, 4, 7], [1, 5]
    rest_p = [i for i in range(8) if i not in pop]
    rest_c = [i for i in range(8) if i not in coh]
    closed = (all(z == 0 for z in Ld[pop, :][:, rest_p]) and all(z == 0 for z in Ld[rest_p, :][:, pop])
              and all(z == 0 for z in Ld[coh, :][:, rest_c]) and all(z == 0 for z in Ld[rest_c, :][:, coh]))
    Bp = Ld[pop, :][:, pop]
    cp = -Bp.trace() / 4
    Pp = sp.expand((x * sp.eye(4) - Bp).det(method="berkowitz"))
    Qp = sp.Poly(sp.expand(Pp - Pp.subs(x, -x - 2 * cp)), x)
    gq = sp.factor(sp.gcd_list([sp.factor(cf) for cf in Qp.all_coeffs() if cf != 0]))
    want = (G0 - G1) * (G0 + G1) * (G0 - G1 + 2 * e0 - 2 * e1)      # G0 + G1 > 0 at positive damping
    lead = Qp.all_coeffs()[0] if Qp.all_coeffs()[0] != 0 else Qp.all_coeffs()[1]
    pop_ok = (sp.simplify(gq / want).is_number and sp.simplify(gq / want) != 0
              and sp.simplify(lead / want).is_number                     # one coefficient is the product itself: only if
              and all(sp.expand(cf.subs(G1, G0)) == 0 for cf in Qp.all_coeffs())
              and all(sp.expand(cf.subs(G1, G0 + 2 * e0 - 2 * e1)) == 0 for cf in Qp.all_coeffs()))
    Bc = Ld[coh, :][:, coh]
    ssq = sp.expand(((Bc[0, 0] - Bc[1, 1]) / 2) ** 2 + Bc[0, 1] * Bc[1, 0])
    a0, a1 = G0 / 2 + 2 * g0, G1 / 2 + 2 * g1
    ratio = sp.simplify(sp.im(ssq) / ((e0 + a0 - e1 - a1) * (w0 - w1)))
    coh_ok = (ratio.is_number and ratio != 0
              and all(z == 0 for z in (Bc - sp.Matrix([[-e0 - a0 - sp.I * w0, e1], [e0, -e1 - a1 - sp.I * w1]])).applyfunc(sp.expand)))
    claim("qubit twin: one qubit whose damping, Z dephasing and frequency follow the label, every parameter a symbol: the "
          "populations and the coherence across the pools are closed blocks; the populations pair exactly where the damping rates "
          "G = 1/T1 agree or e0 + G0/2 = e1 + G1/2, the first condition with the populations' centre G/2 (the gcd of the mirror residual's "
          "coefficients is the product of the two differences and G0 + G1, positive at positive damping); the coherence is the page's 2 x 2 with total rate e + G/2 + 2g, "
          "Im s² the product of the first condition's difference and the frequencies' difference",
          closed and pop_ok and coh_ok)

    # ---- a chain under Z dephasing whose profile is reversed between the pools, in the Pauli-string basis
    Pm = {"I": I2, "X": Xl, "Y": sp.Matrix([[0, -sp.I], [sp.I, 0]]), "Z": sz}

    def pauli_L(N, bonds, Dz, gam):
        strs = ["".join(s) for s in itertools.product("IXYZ", repeat=N)]
        ops = []
        for s_ in strs:
            o_ = Pm[s_[0]]
            for ch in s_[1:]:
                o_ = kron(o_, Pm[ch])
            ops.append(o_)
        dd = 2 ** N
        def op(s_):
            return ops[strs.index(s_)]
        H = sp.zeros(dd, dd)
        for (l, J) in bonds:
            for a_, wgt in (("X", 1), ("Y", 1), ("Z", Dz)):
                s_ = ["I"] * N; s_[l] = a_; s_[l + 1] = a_
                H += J * wgt * op("".join(s_))
        Zs = []
        for l in range(N):
            s_ = ["I"] * N; s_[l] = "Z"; Zs.append(op("".join(s_)))
        M = sp.zeros(len(strs), len(strs))
        for j, Pj in enumerate(ops):
            out = -sp.I * (H * Pj - Pj * H)
            for l in range(N):
                out += gam[l] * (Zs[l] * Pj * Zs[l] - Pj)
            for i, Pi_ in enumerate(ops):
                M[i, j] = sp.expand((Pi_ * out).trace() / dd)
        return M, strs

    def site_map(strs, one):
        idx = {s_: i for i, s_ in enumerate(strs)}
        M = sp.zeros(len(strs), len(strs))
        for s_ in strs:
            t_, ph = "", 1
            for ch in s_:
                c2, p_ = one[ch]; t_ += c2; ph *= p_
            M[idx[t_], idx[s_]] = ph
        return M

    def reflection(strs):
        idx = {s_: i for i, s_ in enumerate(strs)}
        M = sp.zeros(len(strs), len(strs))
        for s_ in strs:
            M[idx[s_[::-1]], idx[s_]] = 1
        return M

    def third_on_chain(N, bonds, Dz, gam):
        L0, strs = pauli_L(N, bonds, Dz, gam)
        L1, _ = pauli_L(N, bonds, Dz, list(reversed(gam)))
        sig = sum(gam)
        n = L0.shape[0]
        Pi = site_map(strs, {"I": ("X", 1), "X": ("I", 1), "Y": ("Z", sp.I), "Z": ("Y", sp.I)})
        pi_both = all(all(z == 0 for z in (Pi * Lc * Pi.inv() + Lc + 2 * sig * sp.eye(n)).applyfunc(sp.expand)) for Lc in (L0, L1))
        C = sp.diag(L0, L1) + kron(W, sp.eye(n))
        E = kron(Xl * sp.diag(e0, e1) * Zl, reflection(strs) * Pi)
        carried = all(z == 0 for z in (E * C + (C + (2 * sig + k) * sp.eye(2 * n)) * E).applyfunc(sp.expand))
        first = all(z == 0 for z in (kron(Zl, Pi) * C + (C + (2 * sig + 2 * e0) * sp.eye(2 * n)) * kron(Zl, Pi)).applyfunc(sp.expand))
        first_eq = all(z == 0 for z in (kron(Zl, Pi) * C + (C + (2 * sig + 2 * e0) * sp.eye(2 * n)) * kron(Zl, Pi)).subs(e1, e0).applyfunc(sp.expand))
        return pi_both and carried and not first and first_eq

    ga, gb, Jb, Db = sp.symbols("ga gb Jb Db", positive=True)
    chain2 = third_on_chain(2, [(0, Jb)], Db, [ga, gb])
    chain3 = third_on_chain(3, [(0, 1), (1, 1)], R(1, 2), [R(1), R(1, 2), R(3)])

    # the whole spectrum at N = 3, exact, in (label) x (ket popcount, bra popcount) blocks of the computational basis
    def comp_H(N, Js, Dz):
        Hd = {}
        for i in range(2 ** N):
            dg = 0
            for l, J in enumerate(Js):
                bl, br = (i >> l) & 1, (i >> (l + 1)) & 1
                dg += J * Dz * (1 if bl == br else -1)
                if bl != br:
                    kk_ = i ^ (1 << l) ^ (1 << (l + 1))
                    Hd[(kk_, i)] = Hd.get((kk_, i), 0) + 2 * J
            Hd[(i, i)] = Hd.get((i, i), 0) + dg
        return Hd

    def whole_pairs(N, Hd, gp, ex0, ex1):
        rows = {}
        for (i, kk_), v in Hd.items():
            rows.setdefault(i, []).append((kk_, v))
        Ptot, n_tot, tr = sp.Integer(1), 0, sp.Integer(0)
        for p_ in range(N + 1):
            for q_ in range(N + 1):
                kets = [i for i in range(2 ** N) if bin(i).count("1") == p_]
                bras = [j for j in range(2 ** N) if bin(j).count("1") == q_]
                cells = [(c, i, j) for c in (0, 1) for i in kets for j in bras]
                ix = {cl: m for m, cl in enumerate(cells)}
                n = len(cells)
                M = sp.zeros(n, n)
                for (c, i, j) in cells:
                    r = ix[(c, i, j)]
                    for (kk_, v) in rows.get(i, []):
                        if (c, kk_, j) in ix:
                            M[r, ix[(c, kk_, j)]] += -sp.I * v
                    for (kk_, v) in rows.get(j, []):
                        if (c, i, kk_) in ix:
                            M[r, ix[(c, i, kk_)]] += sp.I * v
                    M[r, r] += -2 * sum(gp[c][l] for l in range(N) if ((i >> l) & 1) != ((j >> l) & 1))
                    M[r, r] += -(ex0 if c == 0 else ex1)
                    M[r, ix[(1 - c, i, j)]] += ex1 if c == 0 else ex0
                cf = DomainMatrix.from_Matrix(M).convert_to(sp.QQ_I).charpoly()
                cf = [sp.QQ_I.to_sympy(z) for z in cf]
                Ptot = sp.expand(Ptot * sum(z * x ** (n - m) for m, z in enumerate(cf)))
                n_tot += n
                tr += -cf[1]
        c_ = -sp.re(tr) / n_tot
        co = sp.Poly(Ptot, x).all_coeffs()
        Pc = sum(sp.conjugate(z) * x ** (len(co) - 1 - m) for m, z in enumerate(co))
        return sp.expand(Ptot - (-1) ** n_tot * Pc.subs(x, -x - 2 * c_)) == 0

    gp3 = [R(1), R(1, 2), R(3)]
    ex = (R(1, 3), R(1, 2))
    spec_sym = whole_pairs(3, comp_H(3, [1, 1], R(1, 2)), [gp3, list(reversed(gp3))], *ex)
    spec_asym = whole_pairs(3, comp_H(3, [1, 2], R(1, 2)), [gp3, list(reversed(gp3))], *ex)
    spec_same_sum = whole_pairs(3, comp_H(3, [1, 1], R(1, 2)), [gp3, [R(1, 2), R(1), R(3)]], *ex)
    claim("qubit twin: a chain under Z dephasing (XXZ) whose dephasing profile is reversed between the pools: M_sw (x) (V^-1·Pi), V "
          "the chain's reflection and Pi F1's map (one Pi for every profile), carries the composite to -L - (2·sigma + k), every "
          "parameter a symbol at N = 2 and at a point at N = 3, where Z (x) Pi alone does not at unequal fractions and does at equal ones; at N = 3 and unequal fractions the "
          "whole spectrum pairs for the reflection-symmetric chain, and not for bonds 1 and 2 with the same reversed profiles, nor "
          "for a profile of the same sum that is not reversed",
          chain2 and chain3 and spec_sym and not spec_asym and not spec_same_sum)


def pool_label_mirrors():
    """A spin whose surroundings (densities, splitting and offset) depend on which of two pools it sits in. On the
    label-diagonal cells, the only ones a pool label carries, the generator is (+)_c L_c + W (x) 1, W the exchange on the
    label's populations, read off the full generator of label and spin. Two maps pair a sector, each under its own condition, read with every parameter a symbol: Z (x) S (the
    label's Z, diag(1, -1), times the page's S(X) = Gamma0·X^T) carries it to -L minus a shift, one number on each pool
    and sector, 2·(e_c + c1(c)) on the dark cells and 2·(e_c + c2(c)) on the bright (Z·W·Z = -W - 2·diag(e) for any
    two-state W; S·L_c·S^-1 = -L_c - C_c); M_W (x) S, M_W the reflection of the exchange that exchanges its steady state
    (f0, f1) = (e1, e0)/k and its decaying difference (1, -1), carries a sector on which the pools act alike, at any
    fraction. Then
    the mirror of the word fence, block by block, by exact characteristic polynomials over Q(i) at points where a map
    carries a sector and at points where neither does, and with every parameter a symbol for pools alike up to a
    constant (those that differ only in J0) and for the two pairings that neither map carries; the closed 2 x 2 of one dark
    coherence across the pools, the dark sector's split into eight closed 2 x 2s, the mirror condition and the
    fast-exchange term as an exact series; the bright sector and the dark sector at equal offsets classified; a third map,
    M_sw (x) (V^-1·S) with M_sw = X·diag(e0, e1)·Z, where an order-keeping V carries the pools' centred blocks onto each other both ways; and the
    label-summed state."""
    print("\nthe pool label beside a spin whose surroundings depend on it")
    from sympy.polys.matrices import DomainMatrix
    R = sp.Rational
    ms, Iz, T = spin_ops(R(3, 2))
    d = 4
    G0 = sp.diag(1, -1, -1, 1)
    kron = sp.kronecker_product
    MSv = [R(3, 2), R(1, 2), R(-1, 2), R(-3, 2)]

    def pool_generator(J, q, w):
        """One pool's Lindblad generator on the spin, row-major vec: vec(A X B) = (A kron B^T) vec(X)."""
        H = q * G0 + w * Iz
        Id = sp.eye(d)
        Lc = -sp.I * (kron(H, Id) - kron(Id, H.T))
        for g, A in [(J[0], T[0]), (J[1], T[1]), (J[1], T[-1]), (J[2], T[2]), (J[2], T[-2])]:
            AdA = A.H * A
            Lc += g * (kron(A, A.conjugate()) - kron(AdA, Id) / 2 - kron(Id, AdA.T) / 2)
        return Lc.applyfunc(sp.expand)

    def label_diagonal_block(pools, exits):
        """(+)_c L_c + W (x) 1 on the cells |c><c| (x) |m><m'|, index 16·c + 4·m + m'; exits[c] = rate out of pool c."""
        Ld = sp.zeros(32)
        for c, (J, q, w) in enumerate(pools):
            Ld[16 * c:16 * c + 16, 16 * c:16 * c + 16] = pool_generator(J, q, w)
        W = sp.Matrix([[-exits[0], exits[1]], [exits[0], -exits[1]]])
        return Ld + kron(W, sp.eye(16))

    def is_dark(m, n):
        return G0[m, m] == G0[n, n]

    def dark_cell(i):
        return is_dark((i % 16) // 4, i % 4)

    def order(i):
        return MSv[(i % 16) // 4] - MSv[i % 4]

    def spin_map(label):
        """(label factor) (x) S on the 32 cells: S sends X_{m'm} to Gamma0(m)·X_{m'm} at the cell (m, m')"""
        M = sp.zeros(32)
        for a in range(2):
            for b in range(2):
                for m in range(d):
                    for n in range(d):
                        M[16 * a + 4 * m + n, 16 * b + 4 * n + m] = label[a, b] * G0[m, m]
        return M

    def centres(J):
        c1 = 3 * (J[1] + J[2])
        return c1, c1 + 3 * J[0]

    def shift(pools, exits, bright_as_dark=False):
        C = sp.zeros(32)
        for i in range(32):
            c1, c2 = centres(pools[i // 16][0])
            C[i, i] = 2 * (exits[i // 16] + (c1 if dark_cell(i) or bright_as_dark else c2))
        return C

    def residual(M, Ld, C, cells=None):
        X = M * Ld - (-Ld - C) * M
        if cells is not None:
            X = X[cells, :][:, cells]
        return X.applyfunc(lambda z: sp.cancel(sp.expand(z)))

    def vanishes(X):
        return all(z == 0 for z in X)

    dark_cells = [i for i in range(32) if dark_cell(i)]
    bright_cells = [i for i in range(32) if not dark_cell(i)]

    # ---- the label's sign, every parameter a symbol
    J0a, J1a, J2a, qa, wa, J0b, J1b, J2b, qb, wb = sp.symbols("J0a J1a J2a qa wa J0b J1b J2b qb wb", real=True)
    e0, e1 = sp.symbols("e0 e1", positive=True)
    PA, PB = ((J0a, J1a, J2a), qa, wa), ((J0b, J1b, J2b), qb, wb)
    Lsym = label_diagonal_block([PA, PB], (e0, e1))
    Csym = shift([PA, PB], (e0, e1))
    # the block is read off the full generator of label and spin: pool-resolved jumps |c><c| (x) sqrt(J)·T, the exchange's
    # two jumps on the label, H = sum_c |c><c| (x) H_c; its label-diagonal cells are closed and equal the block
    P2 = [sp.diag(1, 0), sp.diag(0, 1)]
    up = sp.Matrix([[0, 0], [1, 0]])
    Hfull = sum((kron(P2[c], pool[1] * G0 + pool[2] * Iz) for c, pool in enumerate((PA, PB))), sp.zeros(8))
    rated = [(g, kron(P2[c], A)) for c, pool in enumerate((PA, PB))
             for g, A in [(pool[0][0], T[0]), (pool[0][1], T[1]), (pool[0][1], T[-1]), (pool[0][2], T[2]), (pool[0][2], T[-2])]]
    rated += [(e0, kron(up, sp.eye(4))), (e1, kron(up.T, sp.eye(4)))]
    Id8 = sp.eye(8)
    Lfull = -sp.I * (kron(Hfull, Id8) - kron(Id8, Hfull.T))
    for g, Jm in rated:                                                 # each jump at its rate g: g·(J rho J^dag - ...)
        JdJ = Jm.H * Jm
        Lfull += g * (kron(Jm, Jm.conjugate()) - kron(JdJ, Id8) / 2 - kron(Id8, JdJ.T) / 2)
    diag_cells = [8 * (4 * c + m) + (4 * c + n) for c in range(2) for m in range(4) for n in range(4)]
    other = [i for i in range(64) if i not in diag_cells]
    derived = (vanishes((Lfull[diag_cells, :][:, diag_cells] - Lsym).applyfunc(sp.expand))
               and vanishes(Lfull[diag_cells, :][:, other].applyfunc(sp.expand))
               and vanishes(Lfull[other, :][:, diag_cells].applyfunc(sp.expand)))
    ZS = spin_map(sp.diag(1, -1))
    plain = spin_map(sp.eye(2))
    zs_identity = vanishes(residual(ZS, Lsym, Csym))
    zs_controls = (not vanishes(residual(plain, Lsym, Csym))
                   and not vanishes(residual(ZS, Lsym, shift([PA, PB], (e0, e1), True))))
    claim("pools: on the cells a pool label carries, Z (x) S (the label's Z times S) carries L to -L minus a shift, one number "
          "on each pool and sector, 2·(e + c1) dark and 2·(e + c2) bright, with every pool's J0, J1, J2, splitting, offset and "
          "both exit rates a symbol, the block read off the full generator of label and spin; neither without the label's Z "
          "nor with the bright cells' shift set to the dark one",
          derived and zs_identity and zs_controls)
    # one shift on a whole sector: the residual is proportional to the difference of the two pools' numbers
    c1a, c2a = centres(PA[0])
    c1b, c2b = centres(PB[0])
    dark_res = residual(ZS, Lsym, 2 * (e0 + c1a) * sp.eye(32), dark_cells)
    bright_res = residual(ZS, Lsym, 2 * (e0 + c2a) * sp.eye(32), bright_cells)
    dark_ok = (not vanishes(dark_res)) and vanishes(dark_res.subs(e1, e0 + c1a - c1b).applyfunc(sp.cancel))
    bright_ok = (not vanishes(bright_res)) and vanishes(bright_res.subs(e1, e0 + c2a - c2b).applyfunc(sp.cancel))
    # both ways: with a free shift s the residual on a sector is exactly (s·1 - C)·(Z (x) S) there, and Z (x) S on a sector
    # is a signed permutation of its cells, so the residual vanishes exactly where s equals the shift of every cell
    s_free = sp.symbols("s_free")
    for cells in (dark_cells, bright_cells):
        res = residual(ZS, Lsym, s_free * sp.eye(32), cells)
        want = ((s_free * sp.eye(32) - Csym) * ZS)[cells, :][:, cells]
        perm = ZS[cells, :][:, cells]
        signed_perm = all(sorted(abs(z) for z in perm.row(r)) == [0] * (len(cells) - 1) + [1] for r in range(len(cells)))
        both_ways = vanishes((res - want).applyfunc(sp.cancel)) and signed_perm
        dark_ok, bright_ok = (dark_ok and both_ways, bright_ok) if cells is dark_cells else (dark_ok, bright_ok and both_ways)
    claim("pools: one shift carries the dark sector exactly where e + c1 is the same in both pools and the bright sector where "
          "e + c2 is, every parameter a symbol",
          dark_ok and bright_ok)

    x = sp.symbols("x")

    # ---- the second map: M_W (x) S where the pools act alike on a sector, any fraction
    def two_state_reflection(x0, x1):
        """sends the steady state (f0, f1) = (x1, x0)/k to (1, -1) and (1, -1) back; dimensionless, the fractions alone"""
        f_0, f_1 = x1 / (x0 + x1), x0 / (x0 + x1)
        return sp.Matrix([[1 + f_0 * f_1, 1 - f_0 ** 2], [f_1 ** 2 - 1, -1 - f_0 * f_1]])
    MW = two_state_reflection(e0, e1)
    W = sp.Matrix([[-e0, e1], [e0, -e1]])
    pi = sp.Matrix([e1, e0]) / (e0 + e1)
    mw_ok = (vanishes((MW * W - (-W - (e0 + e1) * sp.eye(2)) * MW).applyfunc(sp.cancel))
             and sp.cancel(MW.det() + 1) == 0
             and vanishes((MW * pi - sp.Matrix([1, -1])).applyfunc(sp.cancel)))
    # diagonal at no fraction: the two off-diagonal entries, as functions of pool 0's fraction, have no common root
    # (1 - f² vanishes at -1 and 1, (1 - f)² - 1 at 0 and 2); the exact swap is one member of the maps that exchange the
    # two vectors up to scale, and this is a property of that member (the label's Z is another member at f = 1/2)
    ff = sp.symbols("ff", real=True)                                      # pool 0's fraction
    MWf = sp.Matrix([[1 + ff * (1 - ff), 1 - ff ** 2], [(1 - ff) ** 2 - 1, -1 - ff * (1 - ff)]])
    off_roots = (set(sp.solve(MWf[0, 1], ff)), set(sp.solve(MWf[1, 0], ff)))
    mw_ok = mw_ok and off_roots == ({-1, 1}, {0, 2}) and not (off_roots[0] & off_roots[1])
    BIG = spin_map(MW)
    J0c, J1c, J2c, qc, wc, q2, w2 = sp.symbols("J0c J1c J2c qc wc q2 w2", real=True)
    Jc = (J0c, J1c, J2c)
    c1c, c2c = centres(Jc)
    alike = [("identical pools", [(Jc, qc, wc), (Jc, qc, wc)], (True, True)),
             ("the splitting alone differs", [(Jc, qc, wc), (Jc, q2, wc)], (True, False)),
             ("the offset alone differs", [(Jc, qc, wc), (Jc, qc, w2)], (False, False))]
    kron_reads = []
    for name, pools, expected in alike:
        Lk = label_diagonal_block(pools, (e0, e1))
        got = (vanishes(residual(BIG, Lk, (2 * c1c + e0 + e1) * sp.eye(32), dark_cells)),
               vanishes(residual(BIG, Lk, (2 * c2c + e0 + e1) * sp.eye(32), bright_cells)))
        kron_reads.append(got == expected)
        print(f"   {name}, every parameter a symbol: M_W (x) S carries the dark sector {got[0]}, the bright {got[1]}")
    # pools alike on a sector up to a constant: the sector is a Kronecker sum of the common part and a real 2 x 2 of the
    # exchange, so it pairs at any fraction; pools that differ only in J0 are alike on the dark cells (J0 acts as 0 there)
    # and alike up to the constant -3·J0 on the bright cells
    J0d, J0e = sp.symbols("J0d J0e", positive=True)
    Lj = label_diagonal_block([((J0d, J1c, J2c), qc, wc), ((J0e, J1c, J2c), qc, wc)], (e0, e1))
    j0_only = True
    for cells in (dark_cells, bright_cells):
        cen = -sum(Lj[i, i] for i in cells) / len(cells)
        for pp in sorted({order(i) for i in cells}):
            idx = [i for i in cells if order(i) == pp]
            blk = Lj[idx, :][:, idx]
            n = blk.rows
            P = sp.expand((x * sp.eye(n) - blk).det(method="berkowitz"))
            Q = sp.expand((-1) ** n * sp.conjugate(P).subs(sp.conjugate(x), x).subs(x, -x - 2 * cen))
            j0_only &= sp.expand(P - Q) == 0
    claim("pools: M_W, which swaps the exchange's steady state and its decaying difference exactly (det -1, from the fractions "
          "alone, diagonal at no fraction), carries with S a sector on which the pools act alike to -L - (2c + e0 + e1), every "
          "parameter a symbol: both sectors of identical pools, the dark sector alone where only the splitting differs (the dark "
          "cells commute with Gamma0), neither where the offset differs; and pools alike up to a constant on a sector pair there: "
          "both sectors of pools that differ only in J0, every parameter a symbol",
          mw_ok and all(kron_reads) and j0_only)

    # ---- the word fence's mirror, block by block: chi(x) = (-1)^n·conj(chi)(-x - 2c) for each order block of a sector,
    # c the sector's centre (minus its mean eigenvalue, rational here), exact over Q(i)

    def sector_pairs(Ld, dark_sector):
        cells = [i for i in range(32) if dark_cell(i) == dark_sector]
        c = -sum(Ld[i, i] for i in cells) / len(cells)
        if sp.im(c) != 0:
            return False
        c = sp.re(c)
        for pp in sorted({order(i) for i in cells}):
            idx = [i for i in cells if order(i) == pp]
            blk = Ld[idx, :][:, idx]
            cp = DomainMatrix.from_Matrix(blk).convert_to(sp.QQ_I).charpoly()
            P = sp.Poly([sp.QQ_I.to_sympy(z) for z in cp], x)
            n = P.degree()
            Pc = sp.Poly([sp.conjugate(z) for z in P.all_coeffs()], x)
            Q = sp.expand((-1) ** n * Pc.as_expr().subs(x, -x - 2 * c))
            if sp.expand(P.as_expr() - Q) != 0:
                return False
        return True

    A = ((R(9, 10), R(1, 2), R(3, 10)), R(7, 10), R(2, 5))
    B = ((R(9, 10), R(1, 5), R(3, 20)), R(-3, 10), R(11, 10))
    B2 = ((R(2, 5), R(1, 5), R(3, 20)), R(-3, 10), R(11, 10))
    exA = R(3, 5)
    cA1, cA2 = centres(A[0])
    f0, f1 = R(3, 5), R(17, 10)
    Jsw = (A[0][0], A[0][2], A[0][1])
    points = [("one J0, both sectors compensated", [A, B], (exA, exA + cA1 - centres(B[0])[0]), (True, True)),
              ("two J0, the dark sector compensated", [A, B2], (exA, exA + cA1 - centres(B2[0])[0]), (True, False)),
              ("two J0, the bright sector compensated", [A, B2], (exA, exA + cA2 - centres(B2[0])[1]), (False, True)),
              ("one J0, neither compensated", [A, B], (exA, exA + cA1 - centres(B[0])[0] + R(37, 100)), (False, False)),
              ("identical pools, unequal fractions", [A, A], (f0, f1), (True, True)),
              ("the splitting alone differs, unequal fractions", [A, (A[0], R(-3, 10), A[2])], (f0, f1), (True, False)),
              ("the offset alone differs, unequal fractions", [A, (A[0], A[1], R(11, 10))], (f0, f1), (False, False)),
              ("only the sign of the splitting differs, unequal fractions", [A, (A[0], -A[1], A[2])], (f0, f1), (True, True)),
              ("J1 and J2 exchanged, all else alike, unequal fractions", [A, (Jsw, A[1], A[2])], (f0, f1), (True, False))]
    exact_ok = True
    for name, pools, exits, expected in points:
        Lp = label_diagonal_block(pools, exits)
        got = (sector_pairs(Lp, True), sector_pairs(Lp, False))
        exact_ok &= got == expected
        print(f"   {name}: the dark sector pairs {got[0]}, the bright {got[1]}")
    # where neither map carries: at the last two points neither Z (x) S nor M_W (x) S carries the sector that pairs (the third
    # map below, another member of M_W's family times another spin map, does); and the two pairings hold with every parameter
    # a symbol (characteristic polynomials by Berkowitz)
    Lsign = label_diagonal_block(points[7][1], points[7][2])
    Lswap = label_diagonal_block(points[8][1], points[8][2])
    MWp = spin_map(two_state_reflection(f0, f1))
    beyond = (not vanishes(residual(MWp, Lsign, (2 * cA2 + f0 + f1) * sp.eye(32), bright_cells))
              and not vanishes(residual(ZS, Lsign, 2 * (f0 + cA2) * sp.eye(32), bright_cells))
              and not vanishes(residual(MWp, Lswap, (2 * cA1 + f0 + f1) * sp.eye(32), dark_cells))
              and not vanishes(residual(ZS, Lswap, 2 * (f0 + cA1) * sp.eye(32), dark_cells)))

    def symbolic_mirror(blk, c):
        n = blk.rows
        P = sp.expand((x * sp.eye(n) - blk).det(method="berkowitz"))
        Q = sp.expand((-1) ** n * sp.conjugate(P).subs(sp.conjugate(x), x).subs(x, -x - 2 * c))
        return sp.expand(P - Q) == 0
    Js0, Js1, Js2, qs, ws, J0t, qt, qu = sp.symbols("Js0 Js1 Js2 qs ws J0t qt qu", positive=True)
    Lg = label_diagonal_block([((Js0, Js1, Js2), qs, ws), ((Js0, Js1, Js2), -qs, ws)], (e0, e1))
    cg = 3 * (Js1 + Js2) + 3 * Js0 + (e0 + e1) / 2
    general_sign = all(symbolic_mirror(Lg[[i for i in bright_cells if order(i) == pp], :][:, [i for i in bright_cells if order(i) == pp]], cg)
                       for pp in (1, -1, 2, -2))
    Lh = label_diagonal_block([((Js0, Js1, Js2), qt, ws), ((J0t, Js2, Js1), qu, ws)], (e0, e1))
    ch = 3 * (Js1 + Js2) + (e0 + e1) / 2
    general_swap = all(symbolic_mirror(Lh[[i for i in dark_cells if order(i) == pp], :][:, [i for i in dark_cells if order(i) == pp]], ch)
                       for pp in (0, 1, -1, 3, -3))
    claim("pools: the word fence's mirror, block by block, by exact characteristic polynomials over Q(i): the sector pairs "
          "where Z (x) S or M_W (x) S carries it, and also where neither does: the bright sector of pools that differ only in the sign of their "
          "splitting, and the dark sector of pools whose J1 and J2 are exchanged at equal offsets, whatever their J0 and splittings, "
          "both at unequal fractions and with every parameter a symbol; at the other points read it does not pair",
          exact_ok and beyond and general_sign and general_swap)

    # ---- one dark coherence across the pools (the central transition, order 1; the triple quantum, order 3): a closed
    # 2 x 2 of the generator, read with every parameter a symbol: [[d0, e1], [e0, d1]], d_c = -a_c - i·p·w_c with
    # a_c = c1(c) + e_c the cell's total decay rate. Its eigenvalues (d0 + d1)/2 +- s, s² = ((d0 - d1)/2)² + e0·e1, keep
    # the word fence's mirror exactly when s² is real; Im s² = p·(a0 - a1)·(w0 - w1)/2, zero where the two total decay
    # rates agree or the two frequencies do; at equal rates s² = e0·e1 - (p·dw/2)², zero at p·dw = 2·sqrt(e0·e1)
    closed = True
    for pp in (1, 3):
        idx = [i for i in dark_cells if order(i) == pp]
        out = [i for i in range(32) if i not in idx]
        want = sp.Matrix([[-c1a - e0 - sp.I * pp * wa, e1], [e0, -c1b - e1 - sp.I * pp * wb]])
        closed &= (len(idx) == 2 and vanishes((Lsym[idx, :][:, idx] - want).applyfunc(sp.expand))
                   and vanishes(Lsym[idx, :][:, out]) and vanishes(Lsym[out, :][:, idx]))
        blk = Lsym[idx, :][:, idx]
        ssq = sp.expand(((blk[0, 0] - blk[1, 1]) / 2) ** 2 + blk[0, 1] * blk[1, 0])
        a0, a1 = c1a + e0, c1b + e1
        closed &= sp.expand(sp.im(ssq) - pp * (a0 - a1) * (wa - wb) / 2) == 0
        closed &= sp.expand(ssq.subs(e1, e0 + c1a - c1b) - (e0 * (e0 + c1a - c1b) - (pp * (wa - wb) / 2) ** 2)) == 0
        # the mirror about the 2 x 2's own centre (minus the mean of the two cells' total decay rates) fails by exactly
        # -2i·Im s², so it holds exactly where s² is real; and N = block - mean·1 squares to s²·1, nonzero (the exit rates
        # off the diagonal), so where s² = 0 the 2 x 2 is defective: the eigenvalues coalesce at an exceptional point
        Pc = sp.Poly(sp.expand((x * sp.eye(2) - blk).det()), x)
        Qc = sp.expand(sp.Poly([sp.conjugate(z) for z in Pc.all_coeffs()], x).as_expr().subs(x, -x - (a0 + a1)))
        closed &= sp.expand(Pc.as_expr() - Qc + 2 * sp.I * sp.im(ssq)) == 0
        Nc = blk - (blk[0, 0] + blk[1, 1]) / 2 * sp.eye(2)
        closed &= vanishes((Nc * Nc - ssq * sp.eye(2)).applyfunc(sp.expand)) and not vanishes(Nc)
    # fast exchange, one c1 in both pools, at the central transition (order 1) and the triple quantum (order 3), the
    # cells' frequency difference dw (pool 1's offset dw/p above pool 0's): with e0 = (1 - f)/u, e1 = f/u,
    # 4u²·s² = 1 + a·u + b·u² read off the block, then the slow root as an exact series in u = 1/k
    f, dw, u = sp.symbols("f dw u", positive=True)
    series_ok = True
    for pp in (1, 3):
        idx = [i for i in dark_cells if order(i) == pp]
        blk1 = Lsym[idx, :][:, idx].subs({J1b: J1a, J2b: J2a}).subs({e0: (1 - f) / u, e1: f / u, wa: 0, wb: dw / pp})
        ssq1 = sp.expand(((blk1[0, 0] - blk1[1, 1]) / 2) ** 2 + blk1[0, 1] * blk1[1, 0])
        a_, b_ = 2 * sp.I * (2 * f - 1) * dw, -dw ** 2
        form_ok = sp.simplify(4 * u ** 2 * ssq1 - (1 + a_ * u + b_ * u ** 2)) == 0
        srt = sp.series(sp.sqrt(1 + a_ * u + b_ * u ** 2), u, 0, 4).removeO()
        mean = sp.expand((blk1[0, 0] + blk1[1, 1]) / 2 + 3 * (J1a + J2a))
        slow_plus_c = sp.expand(mean + srt / (2 * u))
        series_ok &= (form_ok and sp.simplify(slow_plus_c.coeff(u, -1)) == 0
                      and sp.simplify(slow_plus_c.coeff(u, 0) + (1 - f) * sp.I * dw) == 0
                      and sp.simplify(slow_plus_c.coeff(u, 1) + f * (1 - f) * dw ** 2) == 0)
    Ustr = sp.Matrix([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
    pop = [i for i in dark_cells if order(i) == 0]                        # |c><c| (x) |m><m|, in the order of c, then m
    Upop = kron(sp.eye(2), Ustr)
    rot = (Upop * Lsym[pop, :][:, pop] * Upop.T).applyfunc(sp.expand)
    split = all(rot[i, j] == 0 for i in range(8) for j in range(8) if i % 4 != j % 4)
    split = split and not (rot.free_symbols & {J0a, J0b, qa, qb, wa, wb})        # the populations see no J0, splitting, offset
    closed = closed and split
    claim("pools: one dark coherence across the pools is a closed 2 x 2 of the generator, every parameter a symbol, and the "
          "populations' block splits into four closed 2 x 2s on the strings II, IZ, ZI, ZZ, blind to J0, the splittings and the "
          "offsets, so the dark sector is eight; the coherence's eigenvalues keep the word fence's mirror exactly where s² is "
          "real (the residual is -2i·Im s²), that is where the two cells' total decay rates or their frequencies agree, "
          "coalesce at an exceptional point (the 2 x 2 defective) where the cells' frequency difference reaches 2 sqrt(e0 e1) "
          "when the rates agree, and at one c1 in both pools the slow root in fast exchange decays by f0(1 - f0)·dw²/k more than c1 "
          "at any fraction, at the central transition and the triple quantum (an exact series read off the block)",
          closed and series_ok)

    # ---- the bright sector, classified. Each bright order block (p = 1 the satellites, p = 2 the double quantum) holds two
    # cells per pool: pool c's own 2 x 2 is -c2(c) - e_c - i·p·w_c + M_c, M_c = [[-i·d_c, g_c], [g_c, i·d_c]] with d = 2q
    # (q the coefficient of Gamma0) and g = 3J2 (p = 1) or -3J1 (p = 2), M_c² = s_c²·1, s² = g² - d² the page's square
    # under the root (9J2² - 4q², 9J1² - 4q²; the page's own letters are delta = 3J and g = 2q); the exchange joins
    # the same cell of the two pools. In pool 0's frame (x -> x - i·p·w_a) and about C = (c2(0) + c2(1) + e0 + e1)/2 the
    # word fence's mirror holds exactly where the monic quartic has Re c3 = Im c2 = Re c1 = Im c0 = 0, and these read
    # Im c2 = W·X, Re c1 = -X·(W² + d0² - d1² - g0² + g1²), Im c0 = -W·X·(X² + 4e0e1 + 4d0² - 4g0²)/4, X = c2(0) + e0 -
    # c2(1) - e1, W = p·(w_b - w_a): so a bright block pairs exactly where X = 0 (the first condition) or W = 0 and s0² = s1²
    bright_ok = True
    C2 = (c2a + c2b + e0 + e1) / 2
    X2 = c2a + e0 - c2b - e1
    for pp, ga, gb in ((1, 3 * J2a, 3 * J2b), (2, -3 * J1a, -3 * J1b)):
        idx = [i for i in bright_cells if order(i) == pp]
        out = [i for i in range(32) if i not in idx]
        blk = Lsym[idx, :][:, idx]
        bright_ok &= len(idx) == 4 and vanishes(Lsym[idx, :][:, out]) and vanishes(Lsym[out, :][:, idx])
        hand = sp.zeros(4)
        for c, (c2_, ex, q_, w_, g_) in enumerate(((c2a, e0, qa, wa, ga), (c2b, e1, qb, wb, gb))):
            hand[2 * c:2 * c + 2, 2 * c:2 * c + 2] = (-c2_ - ex - sp.I * pp * w_) * sp.eye(2) + sp.Matrix(
                [[-sp.I * 2 * q_, g_], [g_, sp.I * 2 * q_]])
        hand[2:4, 0:2] = e0 * sp.eye(2)
        hand[0:2, 2:4] = e1 * sp.eye(2)
        bright_ok &= vanishes((blk - hand).applyfunc(sp.expand))
        cp = sp.Poly(sp.expand((x * sp.eye(4) - (blk + (C2 + sp.I * pp * wa) * sp.eye(4))).det(method="berkowitz")), x)
        c4, c3, cc2, cc1, cc0 = [sp.expand(z) for z in cp.all_coeffs()]
        Wp = pp * (wb - wa)
        d0_, d1_ = 2 * qa, 2 * qb
        bright_ok &= (c4 == 1 and sp.expand(sp.re(c3)) == 0
                      and sp.expand(sp.im(cc2) - Wp * X2) == 0
                      and sp.expand(sp.re(cc1) + X2 * (Wp ** 2 + d0_ ** 2 - d1_ ** 2 - ga ** 2 + gb ** 2)) == 0
                      and sp.expand(sp.im(cc0) + Wp * X2 * (X2 ** 2 + 4 * e0 * e1 + 4 * d0_ ** 2 - 4 * ga ** 2) / 4) == 0)
        # which map: on such a block V = M0 + M1 carries pool 0's M onto pool 1's wherever s0² = s1², and V² is a number
        N0m = blk[0:2, 0:2] - (blk[0, 0] + blk[1, 1]) / 2 * sp.eye(2)
        N1m = blk[2:4, 2:4] - (blk[2, 2] + blk[3, 3]) / 2 * sp.eye(2)
        Vm = N0m + N1m
        ssq = lambda N: sp.expand((N * N)[0, 0])
        on_family = ({J2b: sp.sqrt(J2a ** 2 - (d0_ ** 2 - d1_ ** 2) / 9)} if pp == 1
                     else {J1b: sp.sqrt(J1a ** 2 - (d0_ ** 2 - d1_ ** 2) / 9)})
        # the sum's square, read off the generator's blocks: (g0 + g1)² - (d0 + d1)² times the identity (a traceless 2 x 2
        # squares to a scalar by Cayley-Hamilton, so the content is the scalar), and each pool's M squares to its own s²
        bright_ok &= vanishes((Vm * Vm - ((ga + gb) ** 2 - (d0_ + d1_) ** 2) * sp.eye(2)).applyfunc(sp.expand))
        bright_ok &= sp.expand(ssq(N0m) - (ga ** 2 - d0_ ** 2)) == 0 and sp.expand(ssq(N1m) - (gb ** 2 - d1_ ** 2)) == 0
        bright_ok &= (vanishes((Vm * N0m - N1m * Vm).subs(on_family).applyfunc(sp.expand))
                      and not vanishes((Vm * N0m - N1m * Vm).applyfunc(sp.expand)))
    # where the sum's square vanishes on the family at positive couplings: both pools at their own exceptional points with
    # splittings of one sign (d_c = g_c for both, or d_c = -g_c for both), and nowhere else
    gg0, gg1 = sp.symbols("gg0 gg1", positive=True)
    dd0, dd1 = sp.symbols("dd0 dd1", real=True)
    sq_zero = sp.solve([gg0 ** 2 - dd0 ** 2 - gg1 ** 2 + dd1 ** 2, (gg0 + gg1) ** 2 - (dd0 + dd1) ** 2], [dd0, dd1], dict=True)
    bright_ok &= ({tuple(sorted(s_.items(), key=str)) for s_ in sq_zero}
                  == {((dd0, gg0), (dd1, gg1)), ((dd0, -gg0), (dd1, -gg1))})
    # exact at points, the whole bright sector by sector_pairs: a pair of pools neither condition's map carries
    # (different splittings balanced by J1 and J2, J0 different, unequal exits), both pools at their own exceptional points,
    # and two controls (one splitting moved; one offset moved), each also reading the dark sector
    Pf0, Pf1 = ((1, R(5, 2), R(13, 6)), 3, R(7, 10)), ((3, R(3, 2), R(5, 6)), 0, R(7, 10))
    Pe0, Pe1 = ((1, 2, 2), 3, R(7, 10)), ((R(5, 2), 1, 1), R(3, 2), R(7, 10))
    family_points = [("balanced splittings", [Pf0, Pf1], (1, R(5, 2)), (False, True)),
                     ("both pools at their own exceptional points", [Pe0, Pe1], (1, 3), (False, True)),
                     ("control: one splitting moved", [Pf0, (Pf1[0], R(1, 10), Pf1[2])], (1, R(5, 2)), (False, False)),
                     ("control: one offset moved", [Pf0, (Pf1[0], Pf1[1], R(4, 5))], (1, R(5, 2)), (False, False))]
    for name, pools, exits, expected in family_points:
        Lp = label_diagonal_block(pools, exits)
        got = (sector_pairs(Lp, True), sector_pairs(Lp, False))
        bright_ok &= got == expected
        print(f"   {name}: the dark sector pairs {got[0]}, the bright {got[1]}")
    # at the two family points neither condition's map carries the bright sector onto -L minus one number: Z (x) S with
    # pool 0's number 2(e0 + c2(0)) on the whole sector (with each pool's own number it carries L always, the first claim)
    # and M_W (x) S about the sector's centre leave a residual; and at both pools' exceptional points the sum's square is 0
    for pools, exits in ((family_points[0][1], family_points[0][2]), (family_points[1][1], family_points[1][2])):
        Lp = label_diagonal_block(pools, exits)
        c2s = [centres(pl[0])[1] for pl in pools]
        MWf = spin_map(two_state_reflection(*exits))
        bright_ok &= (not vanishes(residual(ZS, Lp, 2 * (exits[0] + c2s[0]) * sp.eye(32), bright_cells))
                      and not vanishes(residual(MWf, Lp, (c2s[0] + c2s[1] + exits[0] + exits[1]) * sp.eye(32), bright_cells)))
    Lep = label_diagonal_block(family_points[1][1], family_points[1][2])
    for pp in (1, 2):
        idx = [i for i in bright_cells if order(i) == pp]
        blk = Lep[idx, :][:, idx]
        Vep = (blk[0:2, 0:2] - (blk[0, 0] + blk[1, 1]) / 2 * sp.eye(2)) + (blk[2:4, 2:4] - (blk[2, 2] + blk[3, 3]) / 2 * sp.eye(2))
        bright_ok &= vanishes((Vep * Vep).applyfunc(sp.expand)) and not vanishes(Vep)
    claim("pools: the bright sector classified, every parameter a symbol: each bright order block (the satellites, the double "
          "quantum), read off the generator, keeps the word fence's mirror exactly where the first condition holds or the offsets "
          "agree and the pools have the same Omega², sign included, 9J2² - 4q² for the satellites and 9J1² - 4q² "
          "for the double quantum, whatever the J0 and the exit rates; the sum of the pools' 2 x 2s, each less its mean, squares "
          "to (3J(0) + 3J(1))² - 4(q0 + q1)² and, where the Omega² agree, carries one onto the other wherever that is not zero, "
          "which at positive couplings fails only at both pools' exceptional points with splittings of one sign; "
          "exact at points where neither condition's map carries the sector, with two controls",
          bright_ok)

    # ---- the dark sector at equal offsets, classified. The central transition and the triple quantum pair there by the
    # claim above (equal frequencies), about C = (c1(0) + c1(1) + e0 + e1)/2; the populations decide: four 2 x 2s with rates
    # 0, a = 6J1, b = 6J2, a + b in each pool (IZ carries J1). Q(x) = P(x) - P(-x - 2C) for their product P: every coefficient
    # is divisible by X1 = c1(0) + e0 - c1(1) - e1; the leading quotient is a0² - a1² + b0² - b1²; and Q(0) = -P(-2C) =
    # delta·X1·det(II + 2C)·det(IZ + 2C)·det(ZI + 2C), delta = c1(0) - c1(1). Off X1 = 0 the leading quotient and Q(0) must
    # vanish: delta = 0 gives (a0 - a1)(a0 + a1 - b0 - b1) = 0, the pools' J1 and J2 equal or swapped; det(IZ + 2C) = 0 or
    # det(ZI + 2C) = 0 is impossible beside it at positive rates (the proof is on the page: where B = b0 + b1 > 0,
    # |b0 - b1| > a0 + a1 >= |a0 - a1| > B >= |b0 - b1|; where B = 0 the leading quotient alone gives the pools' J1
    # equal); det(II + 2C) = (c1(0) + c1(1) + k)(c1(0) + c1(1)) has no zero there
    pblocks = [rot[[s, s + 4], :][:, [s, s + 4]] for s in range(4)]           # II, IZ, ZI, ZZ, each over the two pools
    ra = [6 * J1a, 6 * J2a]; rb = [6 * J1b, 6 * J2b]
    rates_want = [(0, 0), (ra[0], rb[0]), (ra[1], rb[1]), (ra[0] + ra[1], rb[0] + rb[1])]
    dark_eq_ok = all(sp.expand(pblocks[s][0, 0] + rates_want[s][0] + e0) == 0 and sp.expand(pblocks[s][1, 1] + rates_want[s][1] + e1) == 0
                     and sp.expand(pblocks[s][0, 1] - e1) == 0 and sp.expand(pblocks[s][1, 0] - e0) == 0 for s in range(4))
    C1 = (c1a + c1b + e0 + e1) / 2
    X1 = c1a + e0 - c1b - e1
    Pp = sp.expand(sp.prod([(x * sp.eye(2) - B).det() for B in pblocks]))
    Qp = sp.Poly(sp.expand(Pp - Pp.subs(x, -x - 2 * C1)), x)
    qco = [z for z in Qp.all_coeffs() if z != 0]
    quot = [sp.cancel(z / X1) for z in qco]
    dark_eq_ok &= all(sp.fraction(sp.together(z))[1].free_symbols == set() for z in quot)   # X1 divides every coefficient
    dark_eq_ok &= sp.expand(quot[0] - (ra[0] ** 2 - rb[0] ** 2 + ra[1] ** 2 - rb[1] ** 2)) == 0
    det2C = [sp.expand((B + 2 * C1 * sp.eye(2)).det()) for B in pblocks]
    dark_eq_ok &= sp.expand(Qp.as_expr().subs(x, 0) - (c1a - c1b) * X1 * det2C[0] * det2C[1] * det2C[2]) == 0
    dark_eq_ok &= sp.expand(det2C[3] + (c1a - c1b) * X1) == 0              # det(ZZ + 2C) = -delta·X1
    # the page's rewritings: det(II + 2C) = (c1(0) + c1(1) + k)(c1(0) + c1(1)); -4·det(IZ + 2C) = d(d + 2u) - B(B + 2k) with
    # d = a0 - a1, u = e0 - e1, B = b0 + b1; the same for ZI with a and b exchanged
    kk = e0 + e1
    dark_eq_ok &= sp.expand(det2C[0] - (c1a + c1b + kk) * (c1a + c1b)) == 0
    # at delta = 0 (b1 = a0 + b0 - a1) the leading quotient is (a0 - a1)(a0 + a1 - b0 - b1)
    on_delta0 = {J2b: J1a + J2a - J1b}
    dark_eq_ok &= sp.expand(quot[0].subs(on_delta0) - ((ra[0] - rb[0]) * (ra[0] + rb[0] - ra[1] - rb[1])).subs(on_delta0)) == 0
    for s_, (p0, p1, o0, o1) in ((1, (ra[0], rb[0], ra[1], rb[1])), (2, (ra[1], rb[1], ra[0], rb[0]))):
        dd, BB = p0 - p1, o0 + o1
        dark_eq_ok &= sp.expand(-4 * det2C[s_] - (dd * (dd + 2 * (e0 - e1)) - BB * (BB + 2 * kk))) == 0
    # both ways at the three cases, and not at a fourth relation (the pools' J1 alone equal)
    allzero = lambda sub: all(sp.cancel(z.subs(sub)) == 0 for z in qco)
    dark_eq_ok &= (allzero({e1: e0 + c1a - c1b}) and allzero({J1b: J1a, J2b: J2a}) and allzero({J1b: J2a, J2b: J1a})
                   and not allzero({J1b: J1a}))
    claim("pools: the dark sector at equal offsets classified, every parameter a symbol: the populations' four 2 x 2s read off the "
          "generator (rates 0, 6J1, 6J2, 6(J1 + J2)) keep the mirror about the central transition's centre exactly where the first "
          "condition holds, or, off it, the leading quotient a0² - a1² + b0² - b1² and delta·det(IZ + 2C)·det(ZI + 2C) vanish: "
          "the pools' J1 and J2 equal or swapped (beside the leading quotient's zero the two determinants have none at positive rates, "
          "proved on the page; the page writes r-bar for C and Delta c1 for delta)",
          dark_eq_ok)

    # ---- a third map, M_sw (x) (V^-1·S), M_sw = X·diag(e0, e1)·Z (Kl here). Where S carries each pool about its own centre c_c on a sector
    # and an invertible V that keeps each order block carries the pools' blocks onto each other both ways up to the difference of centres,
    # V·(L0 + c0)·V^-1 = L1 + c1 and V·(L1 + c1)·V^-1 = L0 + c0, it carries the sector to -L - (c0 + c1 + k): the label's
    # Z gives -W'^T - k with W' = X·W·X (the rates traded), diag(e0, e1) undoes the transpose, X (x) V^-1 swaps the pools back.
    Xl = sp.Matrix([[0, 1], [1, 0]])
    Kl = Xl * sp.diag(e0, e1) * sp.diag(1, -1)
    kk3 = e0 + e1
    # M_sw (Kl) is the member of the reflection family (steady state to decaying difference and back, each up to scale) that swaps
    # the pools: the anti-diagonal members are one ray
    al_, be_ = sp.symbols("al_ be_")
    dd_ = sp.Matrix([1, -1])
    fam = sp.Matrix.hstack(al_ * dd_, be_ * pi) * sp.Matrix.hstack(pi, dd_).inv()
    anti = sp.solve([sp.cancel(fam[0, 0]), sp.cancel(fam[1, 1])], [al_, be_], dict=True)
    ray = fam.subs(anti[0]).subs(be_, 1).applyfunc(sp.cancel) if len(anti) == 1 and len(anti[0]) == 1 else None
    k_member = (ray is not None and ray[0, 0] == 0 and ray[1, 1] == 0 and ray[0, 1] != 0
                and sp.cancel(ray[0, 1] * Kl[1, 0] - ray[1, 0] * Kl[0, 1]) == 0
                and vanishes((Kl * W - (-W - kk3 * sp.eye(2)) * Kl).applyfunc(sp.cancel)))
    S16 = sp.zeros(16)
    for m in range(d):
        for n in range(d):
            S16[4 * m + n, 4 * n + m] = G0[m, m]

    def third_carries(Vspin, Lx, const, cells):
        E3 = kron(Kl, Vspin.inv() * S16)
        rest = [i for i in range(32) if i not in cells]
        return vanishes(residual(E3, Lx, const * sp.eye(32), cells)) and vanishes(E3[rest, :][:, cells])

    Vrev = sp.zeros(16)                      # V(rho) = P·rho^T·P, P reversing m: the cell (m, m') to (-m', -m)
    for m in range(d):
        for n in range(d):
            Vrev[4 * (3 - n) + (3 - m), 4 * m + n] = 1
    Vswp = sp.eye(16)                        # the populations of m = 1/2 and m = -1/2 swapped, every other cell kept
    Vswp[5, 5] = Vswp[10, 10] = 0
    Vswp[5, 10] = Vswp[10, 5] = 1
    P4 = sp.zeros(4)
    for m in range(4):
        P4[3 - m, m] = 1
    rev_is_xx = P4 == kron(Xl, Xl) and G0 == kron(sp.diag(1, -1), sp.diag(1, -1))
    J0g, J0h, J1g, J2g, qg, wg, qh, wh = sp.symbols("J0g J0h J1g J2g qg wg qh wh", real=True)
    c1g = 3 * (J1g + J2g)
    Lop = label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0h, J1g, J2g), -qg, wg)], (e0, e1))
    L0g, L1g = pool_generator((J0g, J1g, J2g), qg, wg), pool_generator((J0g, J1g, J2g), -qg, wg)
    rev_swaps = (vanishes((Vrev * L0g - L1g * Vrev).applyfunc(sp.expand)) and vanishes((Vrev * L1g - L0g * Vrev).applyfunc(sp.expand)))
    opp = (third_carries(Vrev, Lop, 2 * c1g + 3 * (J0g + J0h) + kk3, bright_cells)
           and third_carries(Vrev, Lop, 2 * c1g + kk3, dark_cells))
    opp_ctrl = not third_carries(Vrev, label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0g, J1g, J2g + R(1, 3)), -qg, wg)], (e0, e1)),
                                 2 * c1g + 6 * J0g + R(1, 1) + kk3, bright_cells)
    Lsw = label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0h, J2g, J1g), qh, wg)], (e0, e1))
    swp = third_carries(Vswp, Lsw, 2 * c1g + kk3, dark_cells)
    swp_ctrl = (not third_carries(Vswp, label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0h, J2g, J1g), qh, wh)], (e0, e1)),
                                  2 * c1g + kk3, dark_cells)
                and not third_carries(Vswp, label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0h, J2g, J1g + R(1, 4)), qh, wg)], (e0, e1)),
                                      2 * c1g + R(3, 4) + kk3, dark_cells))   # the moved pool's c1 is 3/4 larger
    Lj0 = label_diagonal_block([((J0g, J1g, J2g), qg, wg), ((J0h, J1g, J2g), qg, wg)], (e0, e1))
    alike_k = (third_carries(sp.eye(16), Lj0, 2 * c1g + 3 * (J0g + J0h) + kk3, bright_cells)
               and third_carries(sp.eye(16), Lj0, 2 * c1g + kk3, dark_cells)
               and not third_carries(sp.eye(16), Lj0, 2 * c1g + 6 * J0g + kk3, bright_cells))

    def centred_blocks(pool):
        Lp_ = pool_generator(*pool)
        out = {}
        for pp in (1, -1, 2, -2):
            idx = [i for i in range(16) if not is_dark(i // 4, i % 4) and MSv[i // 4] - MSv[i % 4] == pp]
            B_ = Lp_[idx, :][:, idx]
            out[pp] = (idx, (B_ - (B_.trace() / 2) * sp.eye(2)).applyfunc(sp.expand))
        return out

    # balanced splittings at the bright bullet's point: V the sum of the two pools' centred 2 x 2s on each bright order block
    wb3 = R(2, 7)
    PBa, PBb = ((R(1), R(5, 2), R(13, 6)), R(3), wb3), ((R(3), R(3, 2), R(5, 6)), R(0), wb3)
    ca_, cb_ = centred_blocks(PBa), centred_blocks(PBb)
    Vbal = sp.eye(16)
    vbal_sq = True
    for pp in (1, -1, 2, -2):
        idx, Na = ca_[pp]
        Vp = Na + cb_[pp][1]
        sqp = (Vp * Vp).applyfunc(sp.expand)
        vbal_sq = (sqp[0, 1] == 0 and sqp[1, 0] == 0 and sp.expand(sqp[0, 0] - sqp[1, 1]) == 0 and sqp[0, 0] != 0) and vbal_sq
        for a_, i in enumerate(idx):
            for b_, j in enumerate(idx):
                Vbal[i, j] = Vp[a_, b_]
    ex_b = (R(1), R(5, 2))
    Lbal = label_diagonal_block([PBa, PBb], ex_b).subs({e0: ex_b[0], e1: ex_b[1]})
    bal_const = 3 * sum(PBa[0]) + 3 * sum(PBb[0]) + sum(ex_b)
    E_bal = kron(Kl.subs({e0: ex_b[0], e1: ex_b[1]}), Vbal.inv() * S16)
    bal = vbal_sq and vanishes(residual(E_bal, Lbal, bal_const * sp.eye(32), bright_cells))
    Lbal_c = label_diagonal_block([PBa, ((R(3), R(3, 2), R(5, 6) + R(1, 5)), R(0), wb3)], ex_b)
    bal_ctrl = not vanishes(residual(E_bal, Lbal_c, (bal_const + R(3, 5)) * sp.eye(32), bright_cells))   # its c2 moved by 3/5

    # both pools at their own exceptional point on an order block, splittings of one sign: the centred 2 x 2s are nilpotent
    # and proportional, so no V carries them both ways (it would scale N0 by a factor and by its inverse), and the order
    # block's characteristic polynomial is that of the exchange 2 x 2 of the pools' means, squared, whatever J0, the other
    # density, the offset and the exit rates: it pairs because that 2 x 2 has a real s² at equal offsets
    ja, jb, Jpa, Jpb, Joa, Job, wq = sp.symbols("ja jb Jpa Jpb Joa Job wq", positive=True)
    ep_ok = True
    for pp, pools_ep in ((1, [((Joa, Jpa, ja), 3 * ja / 2, wq), ((Job, Jpb, jb), 3 * jb / 2, wq)]),
                         (2, [((Joa, ja, Jpa), 3 * ja / 2, wq), ((Job, jb, Jpb), 3 * jb / 2, wq)])):
        Lep = label_diagonal_block(pools_ep, (e0, e1))
        for sgn in (1, -1):
            idx = [i for i in bright_cells if order(i) == sgn * pp]
            Bep = Lep[idx, :][:, idx]
            own = [Bep[:2, :2] + e0 * sp.eye(2), Bep[2:, 2:] + e1 * sp.eye(2)]
            mm = [sp.expand(o_.trace() / 2) for o_ in own]
            Nn = [(o_ - m_ * sp.eye(2)).applyfunc(sp.expand) for o_, m_ in zip(own, mm)]
            Aep = sp.Matrix([[mm[0] - e0, e1], [e0, mm[1] - e1]])
            ep_ok &= (vanishes((Nn[0] * Nn[0]).applyfunc(sp.expand)) and vanishes((Nn[1] * Nn[1]).applyfunc(sp.expand))
                      and not vanishes(Nn[0])
                      and vanishes((ja * Nn[1] - jb * Nn[0]).applyfunc(sp.expand))
                      and sp.expand((x * sp.eye(4) - Bep).det(method="berkowitz") - ((x * sp.eye(2) - Aep).det()) ** 2) == 0)
    # at the bright bullet's point every matrix carrying one centred 2 x 2 onto the other both ways is singular
    cpa, cpb = centred_blocks(((R(1), R(2), R(2)), R(3), wb3)), centred_blocks(((R(5, 2), R(1), R(1)), R(3, 2), wb3))
    vv = sp.symbols("vv0:4")
    Vv = sp.Matrix(2, 2, vv)
    for pp in (1, 2):
        Na, Nb = cpa[pp][1], cpb[pp][1]
        sol_ = list(sp.linsolve(list(Vv * Na - Nb * Vv) + list(Vv * Nb - Na * Vv), vv))[0]
        ep_ok &= sp.expand(sp.Matrix(2, 2, list(sol_)).det()) == 0
    claim("pools: a third map, M_sw (x) (V^-1·S) with M_sw = X·diag(e0, e1)·Z, the label map that swaps the pools and reverses the exchange (the "
          "anti-diagonal members of the family that swaps steady state and decaying difference are one ray), carries a sector to "
          "-L - (c0 + c1 + k) where an order-keeping V carries the pools' centred blocks onto each other both ways, every parameter a symbol: "
          "opposite splittings at equal offsets with V = P·rho^T·P (P = X (x) X reverses m), both sectors, each pool its own J0; J1 and J2 swapped at "
          "equal offsets, any J0 and splittings, the dark sector, V the swap of the populations of m = 1/2 and -1/2; pools that "
          "differ only in J0, V = 1; balanced splittings at the page's point, V the sum of the centred 2 x 2s, its square a nonzero multiple of 1; controls that fail with the right "
          "constant (the opposite-splitting, swap and balanced ones); and where both pools sit at "
          "their own exceptional point on an order block with splittings of one sign, the centred 2 x 2s are proportional and the "
          "block's polynomial is the exchange 2 x 2's squared, every parameter a symbol, and at the page's point, where they differ, "
          "every matrix carrying one onto the other both ways is singular",
          k_member and rev_is_xx and rev_swaps and opp and opp_ctrl and swp and swp_ctrl and alike_k and bal and bal_ctrl and ep_ok)

    # ---- the label-summed state: for identical pools it evolves as one pool does, every parameter a symbol
    Lc_pool = pool_generator(Jc, qc, wc)
    summing = kron(sp.Matrix([[1, 1]]), sp.eye(16))
    summed_ok = vanishes((summing * label_diagonal_block([(Jc, qc, wc), (Jc, qc, wc)], (e0, e1)) - Lc_pool * summing)
                         .applyfunc(sp.expand))
    claim("pools: for identical pools the label-summed state evolves as one pool does at any fraction, every parameter a "
          "symbol, and M_W sends the steady state of the exchange to its decaying difference, whose sum over the label is zero",
          summed_ok and mw_ok)


def build():
    J0, J1, J2, wQ, w = sp.symbols("J0 J1 J2 wQ w", real=True)
    ms, T, L = generator(sp.Rational(3, 2), J0, J1, J2, wQ, w)
    return (J0, J1, J2, wQ, w), ms, T, sp.simplify(L)


def main():
    R = sp.Rational
    (J0, J1, J2, wQ, w), ms, T, L = build()
    if sys.argv[1:] == ["experiment"]:                             # the experiment in strings alone, about a minute
        experiment_in_strings(L, (J0, J1, J2, wQ, w))
        held = sum(CLAIMS)
        print(f"\n{held} of {len(CLAIMS)} claims hold.")
        sys.exit(0 if held == len(CLAIMS) else 1)
    x, y = sp.symbols("x y")
    d = 4
    print("the jump T20 on the four levels m = 3/2, 1/2, -1/2, -3/2:", [sp.nsimplify(T[0][k, k] * sp.sqrt(6)) for k in range(d)], "/ sqrt(6)")
    claim("T20 is one Z on the outer/inner bit (equal on |m| = 3/2, opposite on |m| = 1/2)",
          T[0].is_diagonal() and T[0][0, 0] == T[0][3, 3] == -T[0][1, 1] == -T[0][2, 2])

    blocks = {}
    for p in range(-3, 4):
        idx = [a * d + b for a in range(d) for b in range(d) if ms[a] - ms[b] == p]
        rest = [k for k in range(d * d) if k not in idx]
        leak = L.extract(idx, rest)
        claim(f"block p = {p:+d} is invariant (no entry to other orders)", leak.is_zero_matrix)
        blocks[p] = sp.expand(L.extract(idx, idx).charpoly(x).as_expr())

    C = 3
    c1, c2 = C * (J1 + J2), C * (J0 + J1 + J2)
    print("\nclosed rates at wQ = w = 0, against Souza et al. Eqs. (15)-(27) with C = 3")
    expect = {
        0: [0, 2 * C * J1, 2 * C * J2, 2 * C * (J1 + J2)],
        1: [C * (J1 + J2), C * (J0 + J1), C * (J0 + J1) + 2 * C * J2],
        2: [C * (J0 + J2), C * (J0 + J2) + 2 * C * J1],
        3: [C * (J1 + J2)],
    }
    for p, rates in expect.items():
        target = sp.expand(sp.prod([x + r for r in rates]))
        got = sp.expand(blocks[p].subs({wQ: 0, w: 0}))
        claim(f"p = {p}: decay rates {rates}", sp.expand(got - target) == 0)

    print("\nthe dark mirror about -3(J1 + J2), for every wQ and w")
    pops = sp.Poly(blocks[0], x)
    claim("populations: roots 0, -6J1, -6J2, -6(J1+J2) for every wQ, w (they pair about -c1)",
          sp.expand(blocks[0] - sp.expand(x * (x + 6 * J1) * (x + 6 * J2) * (x + 6 * J1 + 6 * J2))) == 0)
    claim("central transition: (x + c1 + i·w) divides the p = 1 polynomial",
          sp.rem(sp.Poly(blocks[1], x), sp.Poly(x + c1 + sp.I * w, x)).is_zero)
    claim("triple quantum: the p = 3 polynomial is x + c1 + 3i·w", sp.expand(blocks[3] - (x + c1 + 3 * sp.I * w)) == 0)

    print("\nthe bright mirror about -3(J0 + J1 + J2), for every wQ and w")
    sat = sp.quo(sp.Poly(blocks[1], x), sp.Poly(x + c1 + sp.I * w, x)).as_expr()
    for p, poly in [(1, sat), (2, blocks[2])]:
        shifted = sp.Poly(sp.expand(poly.subs(x, y - p * sp.I * w)), y)
        coeffs = shifted.all_coeffs()
        real = all(sp.simplify(sp.im(sp.expand(c))) == 0 for c in coeffs)
        claim(f"p = {p}: after the shift x = y - {p}i·w the quadratic has real coefficients", real,
              f"({[sp.factor(c) for c in coeffs]})")
        claim(f"p = {p}: root sum is -2·3(J0 + J1 + J2)", sp.expand(-coeffs[1] / coeffs[0] + 2 * c2) == 0)

    claim("the static splitting enters both quadratics only as +6·wQ² in the constant term",
          all(sp.expand(sp.Poly(sp.expand(poly.subs(x, y - p * sp.I * w)), y).all_coeffs()[2]
                        - sp.Poly(sp.expand(poly.subs(x, y - p * sp.I * w)), y).all_coeffs()[2].subs(wQ, 0) - 6 * wQ ** 2) == 0
              for p, poly in [(1, sat), (2, blocks[2])]))
    claim("the negative orders are the conjugates: P_-p(x) = conj(P_p)(x) coefficient by coefficient",
          all(sp.expand(sp.Poly(blocks[-p], x).as_expr()
                        - sum(sp.conjugate(c) * x ** k for k, c in enumerate(reversed(sp.Poly(blocks[p], x).all_coeffs())))) == 0
              for p in (1, 2, 3)))
    # the centres read off the generator's own polynomials, not from the closed forms above
    c1_read = sp.expand(blocks[3] - x).subs(w, 0)                               # p = 3: x + c1 + 3iw
    c2_read = sp.Poly(sp.expand(blocks[2].subs(x, y - 2 * sp.I * w)), y).all_coeffs()[1] / 2
    claim("the centres read off the generator differ by exactly 3·J0, so they coincide iff J0 = 0",
          sp.expand(c2_read - c1_read - 3 * J0) == 0, f"(c1 = {sp.factor(c1_read)}, c2 = {sp.factor(c2_read)})")
    D0 = lambda r, c: L.subs({J1: 0, J2: 0, wQ: 0, w: 0})[r * d + c, r * d + c]
    claim("the J0 dissipator alone charges a bright cell 3·J0 and a dark cell 0 (satellite, double quantum; "
          "central, triple quantum)", [D0(0, 1), D0(0, 2), D0(1, 2), D0(0, 3)] == [-3 * J0, -3 * J0, 0, 0])
    for p, poly, Jp in [(1, sat, J2), (2, blocks[2], J1)]:
        co = sp.Poly(sp.expand(poly.subs(x, y - p * sp.I * w)), y).all_coeffs()
        disc = sp.expand(co[1] ** 2 / 4 - co[2])
        claim(f"p = {p}: the pair is real while 6wQ² < 9·{Jp}², a conjugate pair beyond (discriminant/4 = 9{Jp}² - 6wQ²)",
              sp.expand(disc - (9 * Jp ** 2 - 6 * wQ ** 2)) == 0)
    pop_rates = sorted((sp.expand(-r) for r in sp.roots(sp.Poly(blocks[0], x))), key=str)
    claim("the triple-quantum rate, read off the p = 3 block, is the mean of the two longitudinal rates "
          "6J1, 6J2 read off the population block",
          {6 * J1, 6 * J2} <= set(pop_rates) and sp.expand(sp.expand(blocks[3] - x).subs(w, 0) - (6 * J1 + 6 * J2) / 2) == 0
          and sp.diag(*ms).trace() == 0 and (sp.diag(*ms) * T[0]).trace() == 0)   # Iz has no weight on 1 or on T20

    print("\nthe bright pairs' exceptional point: each pair a closed 2 x 2 block, a Jordan block where 6wQ² = 9Jp²")
    r6 = sp.sqrt(6)
    sat_idx, dq_idx, ct_idx = [0 * d + 1, 2 * d + 3], [0 * d + 2, 1 * d + 3], 1 * d + 2   # vec index d·i + j

    def closed(Lm, idx):
        return all(sp.simplify(Lm[r, c]) == 0 for c in idx for r in range(d * d) if r not in idx)

    claim("the satellites |3/2><1/2|, |-1/2><-3/2| and the double quanta |3/2><-1/2|, |1/2><-3/2| are closed pairs of "
          "cells at every J, wQ, w; a satellite with the central transition in place of its partner is not",
          closed(L, sat_idx) and closed(L, dq_idx) and not closed(L, [sat_idx[0], ct_idx]))
    discs = {}
    for p, idx, Jp, sgn in ((1, sat_idx, J2, 1), (2, dq_idx, J1, -1)):
        M = L.extract(idx, idx)
        pw = "w" if p == 1 else f"{p}w"
        form = sp.Matrix([[-c2 - sp.I * (p * w + r6 * wQ), sgn * 3 * Jp], [sgn * 3 * Jp, -c2 - sp.I * (p * w - r6 * wQ)]])
        claim(f"p = {p}: the block is [[-c2 - i({pw} + sqrt6·wQ), {sgn * 3}·{Jp}], [{sgn * 3}·{Jp}, -c2 - i({pw} - sqrt6·wQ)]]: "
              f"the splitting detunes the two cells, the {Jp} jumps couple them",
              (M - form).applyfunc(sp.simplify).is_zero_matrix)
        discs[p] = sp.expand((M[0, 0] + M[1, 1]) ** 2 - 4 * M.det())
        claim(f"p = {p}: the discriminant 4(9{Jp}² - 6wQ²) has a SIMPLE zero in wQ at 6wQ² = 9{Jp}² (a simple zero forces a "
              "2 x 2 Jordan block, the one-sided order test of docs/THE_DOUBLE_ROOT.md)",
              sp.expand(discs[p] - 4 * (9 * Jp ** 2 - 6 * wQ ** 2)) == 0
              and sp.expand(sp.diff(discs[p], wQ).subs(wQ, r6 * Jp / 2)) != 0)
        part = M - (-c2 - p * sp.I * w) * sp.eye(2)
        N = part.subs(wQ, r6 * Jp / 2).applyfunc(sp.expand)
        N0 = part.subs(wQ, 0).applyfunc(sp.expand)
        claim(f"p = {p}: at 6wQ² = 9{Jp}² the block minus its double root -c2 - i·{pw} is non-zero for {Jp} != 0 and squares to "
              f"zero, a 2 x 2 Jordan block at every J0, w and every {Jp} != 0; at wQ = 0 it squares to 9{Jp}²·1 (two rates)",
              any(sp.expand(e) != 0 for e in N) and (N * N).applyfunc(sp.expand).is_zero_matrix
              and (N0 * N0 - 9 * Jp ** 2 * sp.eye(2)).applyfunc(sp.expand).is_zero_matrix)
        v = sp.Matrix([N[0, 1], -N[0, 0]])
        claim(f"p = {p}: the coalesced vector (N01, -N00) is non-zero, in the kernel and self-orthogonal (v^T v = 0); with two "
              "components that puts as much on the pair's sum as on its difference, the two mirror partners",
              any(sp.expand(e) != 0 for e in v) and (N * v).applyfunc(sp.expand).is_zero_matrix and sp.expand((v.T * v)[0]) == 0)

    # F48's Pythagorean form on the whole bright sector, read off the generator's two parts on resonance
    bright = [d * i + j for i in range(d) for j in range(d) if abs(ms[i]) != abs(ms[j])]
    Hb = generator(R(3, 2), 0, 0, 0, wQ, 0)[2].extract(bright, bright)            # the splitting alone
    Db = generator(R(3, 2), J0, J1, J2, 0, 0)[2].extract(bright, bright) + c2 * sp.eye(len(bright))
    claim("on the whole bright sector (8 cells) the splitting's part anticommutes with the dissipator centred at c2, so on "
          "resonance (L + c2)² = L_H² + (D + c2)² with L_H² = -(2q)²·1: F48's Pythagorean form, its cross term zero; "
          "centred at the dark centre c1 the cross term is -6J0·L_H, and the two parts do not commute",
          closed(L, bright) and (Hb * Db + Db * Hb).applyfunc(sp.simplify).is_zero_matrix
          and (Hb * Hb + 6 * wQ ** 2 * sp.eye(len(bright))).applyfunc(sp.simplify).is_zero_matrix
          and (Hb * (Db - 3 * J0 * sp.eye(len(bright))) + (Db - 3 * J0 * sp.eye(len(bright))) * Hb
               + 6 * J0 * Hb).applyfunc(sp.simplify).is_zero_matrix
          and not Hb.is_zero_matrix and not (Hb * Db - Db * Hb).applyfunc(sp.simplify).is_zero_matrix)
    U2 = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
    Ksat = L.extract(sat_idx, sat_idx) - (-c2 - sp.I * w) * sp.eye(2)
    claim("in the normalized basis of the satellites' sum and difference the satellite block minus -c2 - i·w is "
          "[[3J2, -i·sqrt6·wQ], [-i·sqrt6·wQ, -3J2]] (rates c2 -+ 3J2 linked by the splitting 2q = sqrt6·wQ), and at its "
          "exceptional point 3J2·[[1, -i], [-i, -1]]: the N = 2 edge block's [[2J, 2iJ], [2iJ, -2J]] "
          "(PROOF_EDGE_BLOCK_DEFECTIVE_UNDER_PROFILE §(d)) up to the factor and the sign of i",
          (U2.T * Ksat * U2 - sp.Matrix([[3 * J2, -sp.I * r6 * wQ], [-sp.I * r6 * wQ, -3 * J2]])).applyfunc(sp.simplify).is_zero_matrix
          and (U2.T * Ksat.subs(wQ, r6 * J2 / 2) * U2 - 3 * J2 * sp.Matrix([[1, -sp.I], [-sp.I, -1]])).applyfunc(sp.simplify).is_zero_matrix)

    # the satellite signal: K = M - mu·1 squares to Omega²·1, and the satellite part s = (1, 1) of I+ reads 3J2 on it
    M1 = L.extract(sat_idx, sat_idx)
    mu = (M1[0, 0] + M1[1, 1]) / 2
    K = (M1 - mu * sp.eye(2)).applyfunc(sp.simplify)
    ones = sp.Matrix([1, 1])
    claim("the satellite block minus its mean -c2 - i·w squares to (9J2² - 6wQ²)·1 and the satellite part of I+ reads 3J2 on "
          "it at every wQ and w: its signal is e^{mu t}[cosh(Omega t) + 3J2·sinh(Omega t)/Omega], (1 + 3J2·t)·e^{mu t} at "
          "the exceptional point, its initial rate c2 - 3J2 = 3(J0 + J1) whatever the splitting",
          sp.simplify(mu + c2 + sp.I * w) == 0
          and (K * K - (9 * J2 ** 2 - 6 * wQ ** 2) * sp.eye(2)).applyfunc(sp.simplify).is_zero_matrix
          and sp.simplify((ones.T * K * ones)[0] / 2 - 3 * J2) == 0)
    tt = sp.Symbol("t", positive=True)
    Ipl = sp.zeros(d)
    for k in range(1, d):
        Ipl[k - 1, k] = sp.sqrt(R(15, 4) - ms[k] * (ms[k] + 1))
    p1 = [r * d + c for r in range(d) for c in range(d) if ms[r] - ms[c] == 1]
    vIp = Ipl.reshape(d * d, 1).extract(p1, [0])
    fid_ok = []
    for j2v, qv in ((5, 6), (2, 3), (4, 10)):            # below (Omega = 9), on (Omega = 0) and above (Omega = 16i) the EP
        vals = {J0: 1, J1: 3, J2: j2v, wQ: r6 * qv / 3, w: 0}   # q = wQ·sqrt6/2
        B1 = L.extract(p1, p1).subs(vals).applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
        fid = sp.simplify((vIp.H * (B1 * tt).exp() * vIp)[0] / (vIp.H * vIp)[0])
        c2v, c1v, om = 3 * (1 + 3 + j2v), 3 * (3 + j2v), sp.sqrt(9 * j2v ** 2 - 4 * qv ** 2)
        sat_t = (1 + 3 * j2v * tt) if om == 0 else sp.cosh(om * tt) + 3 * j2v * sp.sinh(om * tt) / om
        pred = R(3, 5) * sp.exp(-c2v * tt) * sat_t + R(2, 5) * sp.exp(-c1v * tt)
        fid_ok.append(sp.simplify(sp.expand((fid - pred).rewrite(sp.exp))) == 0)
    claim("the whole transverse signal Tr(I+^dag e^{Lt} I+)/Tr(I+^dag I+), by the exponential of the order-1 block (the "
          "order blocks being invariant, gated above) at "
          "J = (1, 3, J2), w = 0: 3/5 of the satellite signal plus 2/5 of e^{-c1 t}, below the exceptional point "
          "(J2 = 5, q = 6), on it (J2 = 2, q = 3) and above it (J2 = 4, q = 10)", fid_ok == [True, True, True], f"({fid_ok})")
    # eigenvalues are not lines: the satellite part's spectrum, on resonance, its maxima against the exceptional point
    qq, nu = sp.symbols("q nu", positive=True)
    Mq = M1.subs({wQ: 2 * qq / r6, w: 0}).applyfunc(sp.simplify)            # q = wQ·sqrt6/2
    G = sp.simplify((ones.T * (sp.I * nu * sp.eye(2) - Mq).inv() * ones)[0] / 2)
    zz = c2 + sp.I * nu
    A = sp.simplify(sp.re(sp.expand_complex(G)))
    num, den = sp.fraction(sp.together(A))
    Pn, Pd = sp.Poly(sp.expand(num), nu), sp.Poly(sp.expand(den), nu)
    lead = Pd.coeff_monomial(nu ** 4)
    a_, b_ = sp.simplify(Pn.coeff_monomial(1) / lead), sp.simplify(Pn.coeff_monomial(nu ** 2) / lead)
    c_, d_ = sp.simplify(Pd.coeff_monomial(1) / lead), sp.simplify(Pd.coeff_monomial(nu ** 2) / lead)
    width_sq = c2 ** 2 - 9 * J2 ** 2 + 4 * qq ** 2                        # c2² - 9J2² + 4q², positive for J >= 0, q > 0
    thr = (2 * qq) ** 2 * (3 * c2 + 3 * J2) - (c2 + 3 * J2) ** 3
    A2 = sp.simplify(sp.diff(A, nu, 2).subs(nu, 0))
    gap = sp.Poly(sp.expand(((c2 + 3 * J2) ** 3 - 9 * J2 ** 2 * (3 * c2 + 3 * J2)).subs(J0, sp.Symbol("u") - J1)), sp.Symbol("u"), J2)
    uu = sp.Symbol("u", nonnegative=True)                                 # u = nu²
    Au = (a_ + b_ * uu) / (c_ + d_ * uu + uu ** 2)
    nonneg = lambda e, gens: all(cf > 0 for cf in sp.Poly(sp.expand(e), *gens).coeffs())
    claim("eigenvalues are not lines: the satellite part's spectrum on resonance is G(nu) = (z + 3J2)/(z² + 4q² - 9J2²), "
          "z = c2 + i·nu, smooth in q across the exceptional point; its real part is (a + b·u)/(c + d·u + u²) in u = nu², "
          "with b = 3(J0 + J1), a = 3(J0 + J1 + 2J2)·(c2² - 9J2² + 4q²) and c = (c2² - 9J2² + 4q²)², b and both factors of a "
          "polynomials with positive coefficients (so b >= 0, a > 0 for non-negative densities); its slope in u has the "
          "numerator -b·u² - 2a·u + (bc - ad), strictly falling on u >= 0, so it has one maximum or two, two exactly when "
          "bc - ad > 0; bc - ad = (c2² - 9J2² + 4q²)·[(2q)²(3c2 + 3J2) - (c2 + 3J2)³] (A''(0) = 2(bc - ad)/c²): the satellite "
          "part's lines separate at (2q)² = (c2 + 3J2)³/(3c2 + 3J2), past the exceptional point 9J2² at every non-negative "
          "density (the difference has only positive coefficients in J0 + J1 and J2), and at J0 = J1 = 0 at (2q)² = 18J2², "
          "2q = sqrt2·3J2",
          sp.simplify(G - (zz + 3 * J2) / (zz ** 2 + 4 * qq ** 2 - 9 * J2 ** 2)) == 0
          and Pn.degree() == 2 and Pd.degree() == 4 and all(k % 2 == 0 for (k,) in Pn.monoms() + Pd.monoms())
          and sp.simplify(A - Au.subs(uu, nu ** 2)) == 0
          and sp.expand(b_ - 3 * (J0 + J1)) == 0 and sp.expand(a_ - 3 * (J0 + J1 + 2 * J2) * width_sq) == 0
          and sp.expand(c_ - width_sq ** 2) == 0
          and nonneg(b_, (J0, J1)) and nonneg(3 * (J0 + J1 + 2 * J2), (J0, J1, J2)) and nonneg(width_sq, (J0, J1, J2, qq))
          and sp.expand(b_ * c_ - a_ * d_ - width_sq * thr) == 0 and sp.simplify(A2 - 2 * (b_ * c_ - a_ * d_) / c_ ** 2) == 0
          and all(cf > 0 for cf in gap.coeffs()) and len(gap.coeffs()) == 4
          and sp.simplify(((c2 + 3 * J2) ** 3 / (3 * c2 + 3 * J2)).subs({J0: 0, J1: 0}) - 18 * J2 ** 2) == 0)
    claim("at the exceptional point, 2q = 3J2, the satellite part's line is c2/(c2² + nu²) + 3J2·(c2² - nu²)/(c2² + nu²)², "
          "a Lorentzian plus the real part of a squared complex one, Re 1/z², which is negative beyond |nu| = c2: the "
          "double-pole line of a size-2 Jordan block",
          sp.simplify(A.subs(qq, 3 * J2 / 2) - (c2 / (c2 ** 2 + nu ** 2) + 3 * J2 * (c2 ** 2 - nu ** 2) / (c2 ** 2 + nu ** 2) ** 2)) == 0
          and sp.simplify(sp.re(sp.expand_complex(1 / zz ** 2)) - (c2 ** 2 - nu ** 2) / (c2 ** 2 + nu ** 2) ** 2) == 0)
    slope_num = -b_ * uu ** 2 - 2 * a_ * uu + (b_ * c_ - a_ * d_)
    claim("where two maxima show they sit inside +-Omega': at u = Omega'² = 4q² - 9J2² the slope numerator is "
          "-c2²·(c2³ + 9J2·c2² + 12J2·Omega'²), negative past the exceptional point",
          sp.expand(slope_num.subs(uu, 4 * qq ** 2 - 9 * J2 ** 2)
                    + c2 ** 2 * (c2 ** 3 + 9 * J2 * c2 ** 2 + 12 * J2 * (4 * qq ** 2 - 9 * J2 ** 2))) == 0)

    def line_coeffs(B, vv):
        """Re v^H (i·nu - B)^-1 v / v^H v as (n0 + n1·u)/(d0 + d1·u + u²) in u = nu², read off the block B."""
        Gx = sp.simplify((vv.H * (sp.I * nu * sp.eye(B.rows) - B).inv() * vv)[0] / (vv.H * vv)[0])
        nm, dn = sp.fraction(sp.together(sp.simplify(sp.re(sp.expand_complex(Gx)))))
        Pn_, Pd_ = sp.Poly(sp.expand(nm), nu), sp.Poly(sp.expand(dn), nu)
        ld = Pd_.coeff_monomial(nu ** 4)
        return [sp.simplify(e / ld) for e in (Pn_.coeff_monomial(1), Pn_.coeff_monomial(nu ** 2),
                                              Pd_.coeff_monomial(1), Pd_.coeff_monomial(nu ** 2))]
    vw = {J0: 1, J1: 3, J2: 4, wQ: r6 * 10 / 3, w: 0}                    # q = 10, past the exceptional point
    Bw = M1.subs(vw).applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
    wn0, wn1, wd0, wd1 = line_coeffs(Bw, ones)
    claim("at the witness's point past the exceptional point, J = (1, 3, 4) with q = 10, read off the generator's satellite "
          "block: the modes at -c2 -+ 16i and the satellite part of the spectrum with a single maximum, at nu = 0 "
          "(n1 >= 0, n0 > 0, n1·d0 - n0·d1 < 0)",
          set(Bw.eigenvals()) == {-24 - 16 * sp.I, -24 + 16 * sp.I} and wn1 >= 0 and wn0 > 0 and wn1 * wd0 - wn0 * wd1 < 0)
    # which comes first is the observable's: a pair -c + [[-i·g, kappa], [kappa, i·g]] read through the sum of its cells
    cg, gg = sp.symbols("c g", positive=True)
    kg = sp.Symbol("kappa", real=True)
    gn0, gn1, gd0, gd1 = line_coeffs(sp.Matrix([[-cg - sp.I * gg, kg], [kg, -cg + sp.I * gg]]), ones)
    Wg = cg ** 2 + gg ** 2 - kg ** 2
    claim("which comes first is the observable's: for a pair -c + [[-i·g, kappa], [kappa, i·g]] read through the sum of its "
          "two cells, n1 = c - kappa, n0 = (c + kappa)·W, d0 = W², d1 = 2c² - 2g² + 2kappa² (W = c² + g² - kappa²), so "
          "n1·d0 - n0·d1 = W·[g²(3c + kappa) - (c + kappa)³], and the line threshold lies past the exceptional point "
          "g² = kappa² by c²(c + 3kappa)/(3c + kappa)",
          sp.expand(gn1 - (cg - kg)) == 0 and sp.expand(gn0 - (cg + kg) * Wg) == 0 and sp.expand(gd0 - Wg ** 2) == 0
          and sp.expand(gd1 - (2 * cg ** 2 - 2 * gg ** 2 + 2 * kg ** 2)) == 0
          and sp.expand(gn1 * gd0 - gn0 * gd1 - Wg * (gg ** 2 * (3 * cg + kg) - (cg + kg) ** 3)) == 0
          and sp.simplify((cg + kg) ** 3 / (3 * cg + kg) - kg ** 2 - cg ** 2 * (cg + 3 * kg) / (3 * cg + kg)) == 0)
    Mdq = L.extract(dq_idx, dq_idx).subs(w, 0)
    T22 = T[2].reshape(d * d, 1)
    vdiff = sp.Matrix([1, -1])
    claim("the satellites read by I+ have kappa = 3J2 and c + 3kappa = 3(J0 + J1 + 4J2) > 0, their lines later at every "
          "non-negative density; the double quanta read by T22, whose components on their two cells are equal (its sum), have "
          "kappa = -3J1 and c + 3kappa = 3(J0 + J2 - 2J1), their lines earlier where J0 + J2 < 2J1, while their "
          "difference, orthogonal to T22, reads +3J1; both pairs with g = 2q and c = c2",
          sp.simplify(M1.subs(w, 0)[0, 1] - 3 * J2) == 0 and sp.simplify(Mdq[0, 1] + 3 * J1) == 0
          and sp.simplify((vdiff.T * Mdq * vdiff)[0] / 2 - (Mdq[0, 0] + Mdq[1, 1]) / 2 - 3 * J1) == 0
          and sp.simplify((vdiff.T * T22.extract(dq_idx, [0]))[0]) == 0
          and all(sp.simplify(m_[0, 0] + c2 + sp.I * r6 * wQ) == 0 and sp.simplify(m_[1, 1] + c2 - sp.I * r6 * wQ) == 0
                  for m_ in (M1.subs(w, 0), Mdq))
          and sp.expand(c2 + 3 * 3 * J2 - 3 * (J0 + J1 + 4 * J2)) == 0 and sp.expand(c2 - 3 * 3 * J1 - 3 * (J0 + J2 - 2 * J1)) == 0
          and sp.simplify(T22[dq_idx[0]] - T22[dq_idx[1]]) == 0 and T22[dq_idx[0]] != 0
          and all(T22[i] == 0 for i in range(d * d) if i not in dq_idx))
    # the rule in rates read at zero splitting, and the double quanta's condition for one Lorentzian density
    M10, Mdq0 = M1.subs({w: 0, wQ: 0}), Mdq.subs(wQ, 0)
    rate_on = lambda m_, v_: -sp.simplify((v_.T * m_ * v_)[0] / 2)
    tl, al = sp.symbols("tau a", positive=True)                            # a = (w0·tau)²
    claim("in rates read at zero splitting the rule's c + 3kappa is 2·R_partner - R_read, twice the partner's rate less the "
          "read combination's (satellites: 3(J0 + J1 + 4J2); double quanta through T22: 3(J0 + J2 - 2J1)); for one "
          "Lorentzian density J(w) = tau/(1 + w²tau²), J0 + J2 - 2J1 = 2tau·a(2a - 1)/((1 + a)(1 + 4a)) with a = (w0·tau)², "
          "negative exactly for w0·tau < 1/sqrt2",
          sp.expand(2 * rate_on(M10, vdiff) - rate_on(M10, ones) - 3 * (J0 + J1 + 4 * J2)) == 0
          and sp.expand(2 * rate_on(Mdq0, vdiff) - rate_on(Mdq0, ones) - 3 * (J0 + J2 - 2 * J1)) == 0
          and sp.simplify(tl + tl / (1 + 4 * al) - 2 * tl / (1 + al) - 2 * tl * al * (2 * al - 1) / ((1 + al) * (1 + 4 * al))) == 0)
    # the mirror's antilinear form on the satellite cells is the dimer's P·T
    G0m = sp.diag(1, -1, -1, 1)
    Pfull = sp.kronecker_product(G0m, sp.eye(d))                          # X -> Gamma0·X, the linear part of S∘†
    Psat = Pfull.extract(sat_idx, sat_idx)
    Xg = sp.Matrix(d, d, lambda i, j: sp.Symbol(f"x{i}{j}"))
    Sm = Pfull * sp.Matrix(d * d, d * d, lambda r, c: 1 if r == d * (c % d) + c // d else 0)   # X -> Gamma0·X^T
    claim("the bright mirror's antilinear form X -> S(X^dag) is X -> Gamma0·conj(X), which on the satellite cells is P·T, "
          "P = diag(1, -1) (it swaps the sum and the difference) and T the complex conjugation, with "
          "P·conj(M)·P = -M - 2c2; in the basis of the sum and the difference the block is -c2 - i·w - i·[[3i·J2, 2q], "
          "[2q, -3i·J2]], whose bracket is PT-symmetric with P the swap",
          (Sm * Xg.H.reshape(d * d, 1) - Pfull * Xg.conjugate().reshape(d * d, 1)).applyfunc(sp.simplify).is_zero_matrix
          and all(Pfull[r_, c_] == 0 for c_ in sat_idx for r_ in range(d * d) if r_ not in sat_idx)
          and Psat == sp.diag(1, -1) and (U2.T * Psat * U2 - sp.Matrix([[0, 1], [1, 0]])).applyfunc(sp.simplify).is_zero_matrix
          and (Psat * M1.conjugate() * Psat + M1 + 2 * c2 * sp.eye(2)).applyfunc(sp.simplify).is_zero_matrix
          and (U2.T * M1 * U2 - (-c2 - sp.I * w) * sp.eye(2)
               + sp.I * sp.Matrix([[3 * sp.I * J2, r6 * wQ], [r6 * wQ, -3 * sp.I * J2]])).applyfunc(sp.simplify).is_zero_matrix
          and (sp.Matrix([[0, 1], [1, 0]]) * sp.Matrix([[3 * sp.I * J2, r6 * wQ], [r6 * wQ, -3 * sp.I * J2]]).conjugate()
               * sp.Matrix([[0, 1], [1, 0]]) - sp.Matrix([[3 * sp.I * J2, r6 * wQ], [r6 * wQ, -3 * sp.I * J2]])).applyfunc(sp.simplify).is_zero_matrix)
    # the lean under the form P = diag(1, -1) of the two modes past the point, read off the generator's block
    leans = []
    for vec in Bw.eigenvects():
        vv = vec[2][0]
        leans.append(sp.nsimplify(sp.simplify((sp.Abs(vv[0]) ** 2 - sp.Abs(vv[1]) ** 2) / (sp.Abs(vv[0]) ** 2 + sp.Abs(vv[1]) ** 2))))
    Jl, ql = sp.symbols("Jl ql", positive=True)
    Oml = sp.sqrt(4 * ql ** 2 - 9 * Jl ** 2)                                # Omega' past the point
    Kl = K.subs({J2: Jl, wQ: 2 * ql / r6}).applyfunc(sp.simplify)
    vl = sp.Matrix([3 * Jl, sp.I * (2 * ql + Oml)])
    claim("past the point the two modes lean -+Omega'/(2q) under P (|v0|² - |v1|² over the norm), the lean The Pairing "
          "Condition follows to the collision where modes leave the centre: in general v = (3J2, i(2q + Omega')) is the "
          "mode at +i·Omega' of the generator's block and leans -Omega'/(2q) = -sqrt(1 - 9J2²/(4q²)), the other mode the "
          "opposite; at J = (1, 3, 4), q = 10, -+16/20 off the generator's numbers; the merged mode, |v0| = |v1|, is neutral",
          (Kl * vl - sp.I * Oml * vl).applyfunc(sp.simplify).is_zero_matrix
          and sp.simplify((9 * Jl ** 2 - (2 * ql + Oml) ** 2) / (9 * Jl ** 2 + (2 * ql + Oml) ** 2) + Oml / (2 * ql)) == 0
          and set(leans) == {R(-4, 5), R(4, 5)}, f"({leans})")
    # how weakly the coupling shows: the satellite signal over its initial exponential, as a series read off the block
    ts = sp.Symbol("t")
    kap_read = sp.simplify((ones.T * K * ones)[0] / 2)
    sat_series = sum(ts ** n / sp.factorial(n) * (ones.T * K ** n * ones)[0] / 2 for n in range(5))
    hser = sp.expand(sp.series(sp.exp(-kap_read * ts) * sat_series, ts, 0, 4).removeO())
    hc = [sp.simplify(hser.coeff(ts, n)) for n in range(4)]
    claim("how weakly the coupling shows: read off the generator's satellite block, the satellite signal is "
          "e^{-3(J0 + J1)t} times 1 - (2q)²t²/2 + 4J2·q²·t³ + O(t⁴) at every splitting (2q = sqrt6·wQ): the splitting "
          "enters at second order, free of J2, so (2q)² = f'(0)² - f''(0) for the satellite part f, and the coupling only "
          "at third, (3J2·t)³/3 at the point; 3J2/c2 = J2/(J0 + J1 + J2), whose complement to 1/3 is "
          "((J0 - J2) + (J1 - J2))/(3(J0 + J1 + J2))",
          hc[0] == 1 and hc[1] == 0 and sp.simplify(hc[2] + 3 * wQ ** 2) == 0 and sp.diff(hc[2], J2) == 0
          and sp.simplify((mu.subs(w, 0) + kap_read) ** 2
                          - (mu.subs(w, 0) ** 2 + 2 * mu.subs(w, 0) * kap_read + (ones.T * K ** 2 * ones)[0] / 2) - 6 * wQ ** 2) == 0
          and sp.simplify(hc[3] - 6 * J2 * wQ ** 2) == 0 and sp.simplify(hc[3].subs(wQ, r6 * J2 / 2) - (3 * J2) ** 3 / 3) == 0
          and sp.simplify(mu.subs(w, 0) + kap_read + 3 * (J0 + J1)) == 0
          and sp.simplify(R(1, 3) - 3 * J2 / c2 - ((J0 - J2) + (J1 - J2)) / (3 * (J0 + J1 + J2))) == 0, f"({hc})")
    tau, Omg, jj, cc_ = sp.symbols("tau Omega j c", positive=True)
    fsig = lambda s_: sp.exp(-cc_ * s_) * (sp.cosh(Omg * s_) + jj * sp.sinh(Omg * s_) / Omg)
    jprime = Omg * (sp.sinh(Omg * tau) + jj * sp.cosh(Omg * tau) / Omg) / (sp.cosh(Omg * tau) + jj * sp.sinh(Omg * tau) / Omg)
    claim("a shift tau of the time origin keeps the form of f and moves its coupling: f(t + tau) = "
          "f(tau)·e^{-ct}[cosh(Omega t) + j'·sinh(Omega t)/Omega] with j' = Omega·(sinh + (j/Omega)·cosh)/(cosh + (j/Omega)·sinh) "
          "at Omega·tau, which differs from j (j = 3, Omega = 2, tau = 1/10)",
          sp.simplify(sp.expand((fsig(tt + tau) - fsig(tau) * sp.exp(-cc_ * tt) * (sp.cosh(Omg * tt) + jprime * sp.sinh(Omg * tt) / Omg)).rewrite(sp.exp))) == 0
          and sp.simplify(jprime.subs({jj: 3, Omg: 2, tau: R(1, 10)}) - 3) != 0)
    # in the rates a measurement reads: the populations' ZI and IZ modes (weights 4/5 and 1/5 in Iz) against the pairs' discriminants
    Zs, Is = sp.diag(1, -1), sp.eye(2)

    def rate_of(op, Lm):
        vv = op.reshape(d * d, 1)
        Lv = (Lm * vv).applyfunc(sp.simplify)
        k = next(i for i in range(d * d) if vv[i] != 0)
        r = sp.simplify(-Lv[k] / vv[k])
        return r if (Lv + r * vv).applyfunc(sp.simplify).is_zero_matrix else None
    Xs, Ys = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]])
    R45, R15 = rate_of(sp.kronecker_product(Zs, Is), L), rate_of(sp.kronecker_product(Is, Zs), L)
    Dnom = 2 * r6 * wQ
    claim("in the rates a measurement reads: each pair's discriminant/4 is (R/2)² - (D/2)², D = 2·sqrt6·wQ the pair's nominal separation and R "
          "the rate of a population mode read off the generator, ZI (weight 4/5 in Iz) for the satellites and IZ (weight 1/5) "
          "for the double quanta: past the exceptional point the two mode frequencies sit sqrt(D² - R²) apart, and the "
          "eigenvalues merge where D = R; the coupling the satellite part reads on its block, 3J2, is half of R1(4/5) (a "
          "relation of the model between two measurements); the two pairs share D, so D_w,sat² + R1(4/5)² = D_w,DQ² + R1(1/5)² "
          "without it; the swapped modes fail",
          R45 is not None and R15 is not None
          and sp.expand(discs[1] / 4 - ((R45 / 2) ** 2 - (Dnom / 2) ** 2)) == 0
          and sp.expand(discs[2] / 4 - ((R15 / 2) ** 2 - (Dnom / 2) ** 2)) == 0
          and sp.expand(R45 - 2 * (ones.T * K * ones)[0] / 2) == 0
          and sp.expand((-discs[1] + R45 ** 2) - (-discs[2] + R15 ** 2)) == 0
          and sp.expand(discs[1] / 4 - ((R15 / 2) ** 2 - (Dnom / 2) ** 2)) != 0)
    L00 = L.subs({wQ: 0, w: 0})
    R35 = rate_of(sp.kronecker_product(Is, Xs), L00)            # the satellites IX: the 3/5 transverse rate at zero splitting
    R_partner = rate_of(sp.kronecker_product(Zs, Ys), L00)      # ZY, in the partner's family
    c2_read = -sp.simplify((M1[0, 0] + M1[1, 1]).subs(w, 0)) / 2   # the bright centre from the satellite block, every wQ
    claim("in the textbook's rates, three readings off the generator: the bright centre (half the satellite block's trace, "
          "any splitting) is R2(3/5) + R1(4/5)/2 and the partner's rate at zero splitting R2(3/5) + R1(4/5), with R2(3/5) the "
          "satellites' rate at zero splitting (IX) and R1(4/5) the 4/5 longitudinal rate (ZI); R2(3/5) = 3(J0 + J1) is also "
          "the satellite part's initial rate at every splitting, so read at one orientation this is R1(4/5) = 2·3J2 again",
          R35 is not None and R_partner is not None
          and sp.expand(c2_read - (R35 + R45 / 2)) == 0 and sp.expand(R_partner - (R35 + R45)) == 0
          and sp.expand(c2_read - (R35 + R15 / 2)) != 0)

    def full_ranks(vals, lam):
        Lp = L.subs(vals).applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
        A = Lp - lam * sp.eye(d * d)
        A2 = A * A
        return A.rank(simplify=True), A2.rank(simplify=True), (A2 * A).rank(simplify=True)
    claim("the whole generator at the witness's two points, read by this second construction: at J = (1, 4, 2), wQ = sqrt6 "
          "(q = 3), w = 1 the eigenvalue -c2 - i·w, and at J = (1, 2, 4) the eigenvalue -c2 - 2i·w, each of geometric "
          "multiplicity 1 and algebraic 2 (ranks of (L - lambda)^k, k = 1, 2, 3: 15, 14, 14)",
          full_ranks({J0: 1, J1: 4, J2: 2, wQ: r6, w: 1}, -21 - sp.I) == (15, 14, 14)
          and full_ranks({J0: 1, J1: 2, J2: 4, wQ: r6, w: 1}, -21 - 2 * sp.I) == (15, 14, 14))

    print("\nthe global centre: one centre for the whole spectrum iff J0 = 0, or wQ = w = 0 and J1·J2 = 0")
    claim("Tr L = -24·J0 - 48·J1 - 48·J2 at every wQ and w, so 2s = 3J0 + 6J1 + 6J2",
          sp.expand(L.trace() + 24 * J0 + 48 * J1 + 48 * J2) == 0)
    s2 = 3 * J0 + 6 * J1 + 6 * J2
    P = sp.expand(sp.prod([blocks[p] for p in range(-3, 4)]))
    coeffs = [c for c in sp.Poly(sp.expand(P.subs(x, -x - s2) - P), x).all_coeffs() if sp.expand(c) != 0]
    G = sp.groebner(coeffs, J0, J1, J2, wQ, w, order="lex")
    target = sp.groebner([J0 * wQ ** 2, J0 * (9 * J1 ** 2 + w ** 2) * (9 * J2 ** 2 + 4 * w ** 2)], J0, J1, J2, wQ, w, order="lex")
    claim("P(-x - 2s) - P(x): its coefficients generate the ideal with lex Groebner basis "
          "{J0·wQ², J0·(9J1² + w²)(9J2² + 4w²)} (real zeros: J0 = 0, or wQ = w = 0 and J1·J2 = 0)",
          len(coeffs) == 14 and list(G.exprs) == list(target.exprs), f"({len(coeffs)} coefficients)")
    Dpoly = sp.Poly(sp.expand(P.subs(x, -x - s2) - P), x)
    claim("the difference has degree 13 and leading coefficient 144·J0·wQ²",
          Dpoly.degree() == 13 and sp.expand(Dpoly.LC() - 144 * J0 * wQ ** 2) == 0)
    # the closed rates at wQ = w = 0, taken from the gated list above, sixteen with multiplicity
    rates = (expect[0] + [expect[1][0]] * 2 + expect[1][1:] * 2 + expect[2] * 2 + expect[3] * 2)
    claim("the closed rates count sixteen and sum to 16·s", len(rates) == 16 and sp.expand(sum(rates) - 8 * s2) == 0)
    for z in (J0, J1, J2):
        R0, S0 = [sp.expand(sp.sympify(r).subs(z, 0)) for r in rates], sp.expand(s2.subs(z, 0))
        claim(f"{z} = 0, wQ = w = 0: the sixteen rates are invariant under r -> {S0} - r",
              Counter(R0) == Counter(sp.expand(S0 - r) for r in R0))

    cases = [("J0 alone", {J0: 1, J1: 0, J2: 0, wQ: 0, w: 0}, True),
             ("J1 alone", {J0: 0, J1: 1, J2: 0, wQ: 0, w: 0}, True),
             ("J1 and J2, no J0", {J0: 0, J1: R(2, 5), J2: R(7, 3), wQ: 0, w: 0}, True),
             ("J1 and J2, no J0, with wQ and w", {J0: 0, J1: R(2, 5), J2: R(7, 3), wQ: 1, w: 3}, True),
             ("extreme narrowing J0 = J1 = J2", {J0: 1, J1: 1, J2: 1, wQ: 0, w: 0}, False),
             ("J0 with J1, no J2", {J0: 1, J1: R(1, 3), J2: 0, wQ: 0, w: 0}, True),
             ("J0 with J2, no J1", {J0: R(3, 4), J1: 0, J2: R(5, 2), wQ: 0, w: 0}, True),
             ("J0 with J2, no J1, with wQ", {J0: R(3, 4), J1: 0, J2: R(5, 2), wQ: 1, w: 0}, False),
             ("J0 with J2, no J1, with w", {J0: R(3, 4), J1: 0, J2: R(5, 2), wQ: 0, w: 1}, False),
             ("J0 with J1, no J2, with wQ", {J0: 1, J1: R(1, 3), J2: 0, wQ: R(1, 2), w: 0}, False),
             ("J0 with J1, no J2, with w", {J0: 1, J1: R(1, 3), J2: 0, wQ: 0, w: 3}, False),
             ("J0 alone with a static splitting", {J0: 1, J1: 0, J2: 0, wQ: 1, w: 0}, False),
             ("J0 alone, w = sqrt(6)·wQ: a real eigenvalue at -2s, twice, against four zeros",
              {J0: 1, J1: 0, J2: 0, wQ: sp.sqrt(6), w: 6}, False),
             ("generic, all three positive", {J0: 1, J1: R(37, 100), J2: R(81, 100), wQ: 0, w: 0}, False),
             ("all three positive, other ratios", {J0: R(15, 2), J1: 21, J2: 2, wQ: 0, w: 0}, False),
             ("all three positive, small J0", {J0: R(1, 5), J1: R(16, 5), J2: R(8, 3), wQ: 0, w: 0}, False)]
    for name, vals, expected in cases:
        zero = all(sp.expand(sp.radsimp(c.subs(vals))) == 0 for c in coeffs)
        Lp = L.subs(vals).applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
        two_s = s2.subs(vals)                                                   # s2 holds 2s
        ends = (Lp.rank(simplify=True) == (Lp + two_s * sp.eye(d * d)).rank(simplify=True))  # F158: the two ends
        claim(f"{name}: global centre {'exists' if expected else 'does not exist'} "
              "(the polynomial identity at the point, and F158's end count)",
              zero == ends == expected)

    print("\nwhy spin 3/2: the five quadrupole components are Dirac matrices")
    G = [T[0], T[1] + T[1].H, sp.I * (T[1] - T[1].H), T[2] + T[2].H, sp.I * (T[2] - T[2].H)]
    sq = [sp.simplify(g * g) for g in G]
    claim("the five Hermitian components of T_{2,m} anticommute pairwise and square to 3/2, 3, 3, 3, 3 times 1",
          all((G[a] * G[b] + G[b] * G[a]).applyfunc(sp.simplify).is_zero_matrix for a in range(5) for b in range(a + 1, 5))
          and [sq[k] - v * sp.eye(d) == sp.zeros(d) for k, v in enumerate([R(3, 2), 3, 3, 3, 3])] == [True] * 5)
    # the sixteen products of at most two distinct Gammas; a jump Gamma_a charges every product it anticommutes
    # with the price 2·(rate)·Gamma_a², which is 3J0 for T20 and 3J1, 3J1, 3J2, 3J2 for the four others
    from itertools import combinations
    price = [3 * J0, 3 * J1, 3 * J1, 3 * J2, 3 * J2]
    L0 = L.subs({wQ: 0, w: 0})
    ok = True
    for k in range(0, 3):
        for S_ in combinations(range(5), k):
            B = sp.prod([G[a] for a in S_], start=sp.eye(d)) if S_ else sp.eye(d)
            vecB = B.reshape(d * d, 1)
            rate = sum(price[c] for c in range(5) if (G[c] * B + B * G[c]).applyfunc(sp.simplify).is_zero_matrix)
            ok &= (L0 * vecB + rate * vecB).applyfunc(sp.expand).is_zero_matrix
    claim("at wQ = w = 0 the 16 Clifford products (1, Gamma_a, Gamma_a·Gamma_b) diagonalize the generator; "
          "each decays at the summed price of the jumps it anticommutes with", ok)
    Xp, Yp, Zp, Ip_ = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1), sp.eye(2)
    strings = [sp.kronecker_product(*pq) for pq in [(Zp, Zp), (Zp, Xp), (Zp, Yp), (Xp, Ip_), (Yp, Ip_)]]

    def proportional(A, B):
        k = next((r, c) for r in range(d) for c in range(d) if B[r, c] != 0)
        return (A - sp.simplify(A[k] / B[k]) * B).applyfunc(sp.simplify).is_zero_matrix and A[k] != 0

    claim("in the labelling 3/2, 1/2, -1/2, -3/2 = 00, 01, 10, 11 the five Gammas are ZZ, ZX, ZY, XI, YI up to scalars",
          all(proportional(G[a], strings[a]) for a in range(5)))
    claim("and T20 = (3/sqrt6)·ZZ, Iz = ZI + IZ/2 there (the Hamiltonian as strings)",
          (T[0] - 3 / sp.sqrt(6) * strings[0]).applyfunc(sp.simplify).is_zero_matrix
          and sp.diag(*ms) == sp.kronecker_product(Zp, Ip_) + sp.kronecker_product(Ip_, Zp) / 2)
    blindcell = lambda r, c: abs(ms[r]) == abs(ms[c])
    table = {(): "population", (0,): "population", (1, 2): "population", (3, 4): "population",
             (1, 3): "dark", (1, 4): "dark", (2, 3): "dark", (2, 4): "dark",
             (1,): "satellite", (2,): "satellite", (0, 1): "satellite", (0, 2): "satellite",
             (3,): "double", (4,): "double", (0, 3): "double", (0, 4): "double"}
    ok = True
    for S_, kind in table.items():
        B = sp.prod([G[a] for a in S_], start=sp.eye(d)) if S_ else sp.eye(d)
        cells = [(r, c) for r in range(d) for c in range(d) if sp.simplify(B[r, c]) != 0]
        orders = {abs(ms[r] - ms[c]) for r, c in cells}
        blind = {blindcell(r, c) for r, c in cells}
        want = {"population": ({0}, {True}), "dark": ({1, 3}, {True}),
                "satellite": ({1}, {False}), "double": ({2}, {False})}[kind]
        ok &= (orders <= want[0]) and blind == want[1]
    claim("the sixteen products sit in their classes: four populations, four central-transition/triple-quantum, "
          "four satellite and four double-quantum operators", ok)
    G0 = T[0] * sp.sqrt(6) / 3
    kron = sp.kronecker_product
    perm = sp.zeros(d * d)
    for a_ in range(d):
        for b_ in range(d):
            perm[a_ * d + b_, b_ * d + a_] = 1
    S = kron(G0, sp.eye(d)) * perm                       # X -> Gamma0 · X^T
    LJ0 = sp.expand(L.diff(J0) * J0)
    claim("one map for both mirrors: S(X) = Gamma0·X^T satisfies S L S^-1 = -L + 2·L_J0 - 6(J1 + J2) at every wQ, w",
          (S * L * S.inv() + L - 2 * LJ0 + 6 * (J1 + J2) * sp.eye(d * d)).applyfunc(sp.expand).is_zero_matrix)
    S2 = kron(sp.eye(d), G0.T) * perm                    # X -> X^T · Gamma0, the other order
    claim("so does X -> X^T·Gamma0 (F118's two orders, Pi_Y = F·rho^T and Pi_Z = rho^T·F, with Gamma0 for F)",
          (S2 * L * S2.inv() + L - 2 * sp.expand(L.diff(J0) * J0) + 6 * (J1 + J2) * sp.eye(d * d)).applyfunc(sp.expand).is_zero_matrix)
    Pb = -LJ0 / (3 * J0)
    bright = sp.diag(*[0 if blindcell(r, c) else 1 for r in range(d) for c in range(d)])
    claim("the J0 dissipator is -3J0 times the projector on the bright cells, which commutes with L at every wQ, w "
          "and with S, so S maps each sector to itself",
          (Pb - bright).applyfunc(sp.expand).is_zero_matrix and (Pb * L - L * Pb).applyfunc(sp.expand).is_zero_matrix
          and (S * Pb - Pb * S).applyfunc(sp.expand).is_zero_matrix)

    print("\nbeyond spin 3/2 (wQ = w = 0, exact)")
    spins = [R(1), R(3, 2), R(2), R(5, 2), R(3), R(7, 2)]
    claim("T20^2 is a multiple of 1 only at I = 3/2 among I = 1 .. 7/2",
          [I_ for I_ in spins if (lambda t: t * t == (t[0, 0] ** 2) * sp.eye(t.shape[0]))(spin_ops(I_)[2][0])] == [R(3, 2)])
    for I_ in spins:
        ms_, _, T_ = spin_ops(I_)
        t = [3 * m * m for m in ms_]
        prices = Counter(sp.Rational(1, 2) * (ta - tb) ** 2 for ta in t for tb in t)
        top = max(prices)
        claim(f"I = {I_}, J0 alone: {prices[0]} cells at price 0 against {prices[top]} at the top price, "
              f"so {'a palindrome' if prices[0] == prices[top] else 'no palindrome'}",
              (prices[0] == prices[top]) == (I_ == R(3, 2))
              and (I_ != R(3, 2) or sorted(prices.values()) == [8, 8]))

    ms5, _, L5 = generator(R(5, 2), 0, R(2, 5), R(7, 3))
    blind = sp.diag(*[1 if abs(a_) == abs(b_) else 0 for a_ in ms5 for b_ in ms5])
    claim("at I = 5/2 the cells blind to J0 (|m| = |m'|) are not an invariant set: J1, J2 mix them with the rest",
          not ((sp.eye(len(ms5) ** 2) - blind) * L5 * blind).applyfunc(lambda z: sp.nsimplify(sp.expand(z))).is_zero_matrix)

    print("\nno global centre beyond spin 3/2 (wQ = w = 0, every real rate triple other than all zero, exact)")
    K0, K1, K2 = sp.symbols("J0 J1 J2", real=True)
    m = {}
    for I_ in [R(3, 2)] + [R(k, 2) for k in range(2, 13) if k != 3]:
        m[I_] = odd_moments(I_, (K0, K1, K2))
    claim("I = 3/2: m3 = 0, m5 = 14580·J0·J1²·J2², m7 = 229635·J0·J1²·J2²·(J0² + 2J1² + 2J2²), zero exactly "
          "where the theorem puts a centre (the route does not say no where the theorem says yes)",
          m[R(3, 2)][3] == 0 and sp.expand(m[R(3, 2)][5] - 14580 * K0 * K1**2 * K2**2) == 0
          and sp.expand(m[R(3, 2)][7] - 229635 * K0 * K1**2 * K2**2 * (K0**2 + 2 * K1**2 + 2 * K2**2)) == 0)
    ordered_want = {R(4): 1, R(9, 2): 1, R(5): 1, R(11, 2): 2, R(6): 2}
    want = {R(1): (5, 0), R(4): (11, 6), R(9, 2): (11, 6), R(5): (11, 6), R(11, 2): (11, 5), R(6): (11, 5)}
    for I_ in m:
        _, Iz_, T_ = spin_ops(I_)
        claim(f"I = {I_}: every jump comes with its adjoint, T_(2,-m) = (-1)^m T_(2,m)^dagger, and [Iz, T_(2,m)] = m T_(2,m)",
              all((T_[-q] - (-1) ** q * T_[q].H).applyfunc(sp.simplify).is_zero_matrix
                  and (Iz_ * T_[q] - T_[q] * Iz_ - q * T_[q]).applyfunc(sp.simplify).is_zero_matrix for q in (-2, -1, 0, 1, 2)))
    for I_ in [I_ for I_ in m if I_ != R(3, 2)]:
        zeros = common_real_zeros(m[I_], (K0, K1, K2))
        positive = sum(1 for z in zeros if z[0] == "+" and z[1] == "+")
        ordered = sum(1 for z in zeros if z[3])
        claim(f"I = {I_}: m3, m5 share {len(zeros)} real zeros on J2 = 1 and none on J2 = 0, {positive} of them "
              f"with J0, J1 > 0 ({ordered} with J0 > J1 > J2); m7 is non-zero at every one, so no rates other than "
              f"all zero give a centre",
              all(z[2] for z in zeros) and (len(zeros), positive) == want.get(I_, (3, 0))
              and ordered == ordered_want.get(I_, 0))

    print("\nwith an offset w != 0, every spin I >= 2 (wQ = 0, every real rate triple other than all zero, exact)")
    Is, ms_ = sp.symbols("I m")
    X_ = Is * (Is + 1)
    # diagonal of the sum of T^dag·T over each channel's jumps at level m, and the diagonal of T20
    A0 = (3 * ms_**2 - X_) ** 2 / 6
    A1 = ((2 * ms_ + 1) ** 2 * (X_ - ms_ * (ms_ + 1)) + (2 * ms_ - 1) ** 2 * (X_ - ms_ * (ms_ - 1))) / 4
    A2 = ((X_ - ms_ * (ms_ + 1)) * (X_ - (ms_ + 1) * (ms_ + 2)) + (X_ - ms_ * (ms_ - 1)) * (X_ - (ms_ - 1) * (ms_ - 2))) / 4
    t20 = (3 * ms_**2 - X_) / sp.sqrt(6)
    gm = K0 * A0 + K1 * A1 + K2 * A2

    def cell_rate(a, b):
        """The diagonal of -L on |a><b| at wQ = w = 0, closed in I: (g_a + g_b)/2 - J0·t_a·t_b."""
        return sp.expand(gm.subs(ms_, a) / 2 + gm.subs(ms_, b) / 2 - K0 * t20.subs(ms_, a) * t20.subs(ms_, b))
    s_closed = (K0 + 2 * K1 + 2 * K2) * X_ * (4 * X_ - 3) / 30
    spins = [R(k, 2) for k in range(2, 13)]
    cells_ok, mean_ok = True, True
    for I_ in spins:
        ms_I, _, L_ = generator(I_, K0, K1, K2)
        d_ = len(ms_I)
        for a_ in range(d_):
            for b_ in range(d_):
                if sp.expand(L_[a_ * d_ + b_, a_ * d_ + b_] + cell_rate(ms_I[a_], ms_I[b_]).subs(Is, I_)) != 0:
                    cells_ok = False
        mean_ok &= sp.expand(-L_.trace() / d_**2 - s_closed.subs(Is, I_)) == 0
    claim("the cell diagonals of -L, (g_m + g_m')/2 - J0·t_m·t_m', closed polynomials in m and I(I+1), equal the "
          "generator's diagonal in every cell at I = 1, 3/2, ..., 6", cells_ok)
    claim("the mean rate s = -Tr L / d² = (J0 + 2J1 + 2J2)·X(4X - 3)/30, X = I(I + 1), at I = 1, 3/2, ..., 6", mean_ok)
    E_top = [cell_rate(Is, -Is) - s_closed,
             cell_rate(Is, 1 - Is) + cell_rate(Is - 1, -Is) - 2 * s_closed,
             cell_rate(Is, 2 - Is) + cell_rate(Is - 1, 1 - Is) + cell_rate(Is - 2, -Is) - 3 * s_closed]
    traces_ok = True
    for I_ in (R(2), R(5, 2), R(3)):
        ms_I, _, L_ = generator(I_, K0, K1, K2)
        d_ = len(ms_I)
        s_I = -L_.trace() / d_**2
        for k_, E_ in enumerate(E_top):
            p_ = d_ - 1 - k_
            block = [a_ * d_ + a_ + p_ for a_ in range(d_ - p_)]    # cells |m_a><m_b|, b = a + p, so m - m' = p
            traces_ok &= sp.expand(-sum(L_[c_, c_] for c_ in block) - (k_ + 1) * s_I - E_.subs(Is, I_)) == 0
    claim("the three trace conditions, as written in I, equal the generator's own traces of its blocks of order 2I, "
          "2I - 1, 2I - 2 minus 1, 2, 3 times s at I = 2, 5/2, 3", traces_ok)
    M_top = sp.Matrix([[sp.diff(e, k) for k in (K0, K1, K2)] for e in E_top])
    det_top = sp.factor(M_top.det())
    claim("the traces of the blocks of order 2I, 2I - 1, 2I - 2 equal 1, 2, 3 times s only where the matrix of the three "
          "linear forms is singular, det = I(I - 1)(2I - 3)²(2I - 1)³(2I + 5)(4I + 3)/60, non-zero at every I >= 2",
          sp.expand(det_top - Is * (Is - 1) * (2 * Is - 3) ** 2 * (2 * Is - 1) ** 3 * (2 * Is + 5) * (4 * Is + 3) / 60) == 0,
          f"[{det_top}]")
    ker1 = M_top.subs(Is, 1).nullspace()
    ker32 = M_top.subs(Is, R(3, 2)).nullspace()
    claim("at the two roots the forms leave what the moments and the theorem decide: at I = 1 the ray (0, 2, 1), at "
          "I = 3/2 the plane J0 = 0, which is the theorem's centre",
          len(ker1) == 1 and list(ker1[0] / ker1[0][2]) == [0, 2, 1]
          and len(ker32) == 2 and all(v[0] == 0 for v in ker32))

    print("\nevery offset and splitting, every spin I >= 2: a centre needs a repeated population rate (exact)")
    tt = sp.Symbol("t")
    wQs = sp.Symbol("wQ", real=True)
    ws = sp.Symbol("w", real=True)

    def populations(I_):
        """The populations block (order 0) of the J1 and J2 parts, rational similarity of the generator's."""
        _, blocks_ = rational_blocks(I_)
        d_ = int(2 * I_) + 1
        return blocks_[d_ - 1][1], blocks_[d_ - 1][2]
    blind_ok, conj_ok = True, True
    for I_ in (R(2), R(5, 2)):
        ms_I, _, L_ = generator(I_, K0, K1, K2, wQs, ws)
        d_ = len(ms_I)
        pop = [a_ * d_ + a_ for a_ in range(d_)]
        blind_ok &= not (L_.extract(pop, pop).free_symbols & {K0, wQs, ws})
        for p_ in range(1, d_):
            up_ = [a_ * d_ + a_ + p_ for a_ in range(d_ - p_)]
            dn_ = [(a_ + p_) * d_ + a_ for a_ in range(d_ - p_)]
            cu = sp.Poly(L_.extract(up_, up_).charpoly(x).as_expr(), x).all_coeffs()
            cd = sp.Poly(L_.extract(dn_, dn_).charpoly(x).as_expr(), x).all_coeffs()
            conj_ok &= all(sp.expand(sp.conjugate(a_) - b_) == 0 for a_, b_ in zip(cu, cd))
    claim("the populations block depends on J1 and J2 only (not on J0, the splitting or the offset), and the "
          "blocks of order p and -p have complex-conjugate characteristic polynomials, I = 2, 5/2, wQ and w symbols",
          blind_ok and conj_ok)

    def nu_closed(k, extra=3):
        """nu_k = Tr (W + c)^k at J1 = 1, J2 = t, c = -Tr W / d, as a polynomial in I and t. Each entry of W is a
        polynomial of degree 4 in m and I and the trace sums over m = -I .. I, so nu_k has degree <= 4k + 1 in I:
        interpolation at 4k + 2 spins fixes it, and three more spins check it."""
        deg = 4 * k + 1
        spins_ = [R(n, 2) for n in range(2, 2 + deg + 1 + extra)]
        forms = {}
        for I_ in spins_:
            W1_, W2_ = populations(I_)
            vals = []
            for j_ in range(k + 1):
                W_ = W1_ + j_ * W2_
                A_ = W_ - (W_.trace() / W_.rows) * sp.eye(W_.rows)
                vals.append((R(j_), (A_**k).trace()))
            forms[I_] = sp.Poly(sp.interpolate(vals, tt), tt)
        out, agree = 0, True
        for e in range(k + 1):
            q = sp.expand(sp.interpolate([(I_, forms[I_].coeff_monomial(tt**e)) for I_ in spins_[:deg + 1]], Is))
            agree &= all(q.subs(Is, I_) == forms[I_].coeff_monomial(tt**e) for I_ in spins_[deg + 1:])
            out += q * tt**e
        return sp.expand(out), agree
    nu3, ok3 = nu_closed(3)
    nu5, ok5 = nu_closed(5)
    claim("nu3, nu5 of the populations block as exact polynomials in I and t = J2/J1 (degrees <= 13 and 21 in I), "
          "fixed by 14 and 22 spins and checked at three more", ok3 and ok5)
    lead3 = sp.factor(nu3.coeff(tt, 3))                         # nu3 at J1 = 0, J2 = 1
    res_ = sp.factor(sp.resultant(nu3, nu5, tt))

    def no_spin_root(poly_expr):
        """True if the polynomial in I vanishes at no spin I >= 2 (exact: values at spins up to a bound past every
        real root, and no root beyond the bound)."""
        out = sp.expand(poly_expr) != 0                         # an identically zero polynomial decides nothing
        for f_, _ in sp.factor_list(poly_expr, Is)[1]:
            P_ = sp.Poly(f_, Is)
            if P_.degree() == 0:
                continue
            B = int(sp.ceiling(max([sp.N(r_) for r_ in P_.real_roots()] + [2]))) + 1
            out &= P_.count_roots(B, None) == 0 and all(P_.eval(R(n, 2)) != 0 for n in range(4, 2 * B + 1))
        return out
    claim("the populations block is palindromic at no spin I >= 2 for real rates other than J1 = J2 = 0: nu3 at "
          "J1 = 0 and the resultant of nu3 and nu5 in t vanish at no spin I >= 2",
          no_spin_root(lead3) and no_spin_root(res_), f"[resultant: {len(sp.factor_list(res_, Is)[1])} factors in I]")
    z1 = sp.Poly(sp.gcd(sp.Poly(nu3.subs(Is, 1), tt), sp.Poly(nu5.subs(Is, 1), tt)), tt)
    claim("the route reaches the known cases: nu3 and nu5 vanish identically at I = 3/2, and at I = 1 they share "
          "exactly the ratios J2/J1 = 1/8, 5/4 (the populations of the spin-1 rays) and -1",
          nu3.subs(Is, R(3, 2)) == 0 and nu5.subs(Is, R(3, 2)) == 0
          and set(sp.roots(z1, multiple=True)) == {R(1, 8), R(5, 4), -1})
    jacobi_ok = True
    for I_ in [R(n) for n in range(2, 11)]:
        W1_, _ = populations(I_)
        jacobi_ok &= all(W1_[i_, i_ + 1] * W1_[i_ + 1, i_] > 0 for i_ in range(W1_.rows - 1)) \
            and all(W1_[i_, j_] == 0 for i_ in range(W1_.rows) for j_ in range(W1_.rows) if abs(i_ - j_) > 1)
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import GF
    prime = 1000003
    simple_half = []
    for n in range(5, 62, 2):
        W1_, W2_ = populations(R(n, 2))
        for j_ in (1, 2, 3, 5, 7):
            M_ = W1_ + j_ * W2_
            den = sp.ilcm(*[sp.fraction(v_)[1] for v_ in M_])
            cp = DomainMatrix.from_Matrix((den * M_).applyfunc(sp.Integer)).convert_to(GF(prime)).charpoly()
            f_ = sp.Poly([int(c_) % prime for c_ in cp], x, modulus=prime)
            if sp.degree(sp.gcd(f_, f_.diff()), x) == 0:
                simple_half.append(n)
                break
    claim("the repeated rates lie on finitely many ratios J2/J1 (plus J1 = 0): at integer I, J2 = 0 makes the "
          "populations block an irreducible tridiagonal chain, so simple (I = 2 .. 10 shown, the argument holds at "
          "every integer I); at half-integer I = 5/2 .. 61/2 a rational point with a characteristic polynomial "
          "squarefree mod 1000003", jacobi_ok and simple_half == list(range(5, 62, 2)))
    def flip_sectors(I_):
        """Characteristic polynomials (in x) of the populations block at J1 = 1, J2 = t on the m -> -m even and
        odd populations; the block is taken from the generator itself, where it is real symmetric."""
        ms_I, _, L_ = generator(I_, 0, 1, tt)
        d_ = len(ms_I)
        pop = [a_ * d_ + a_ for a_ in range(d_)]
        W_ = L_.extract(pop, pop).applyfunc(lambda z_: sp.nsimplify(sp.expand(z_)))
        sym_ok = (W_ - W_.T).applyfunc(sp.expand).is_zero_matrix
        cols = {+1: [], -1: []}
        for i_ in range(d_):
            j_ = d_ - 1 - i_
            for sgn in (+1, -1):
                if i_ < j_ or (i_ == j_ and sgn == 1):
                    v_ = sp.zeros(d_, 1)
                    v_[i_] += 1
                    v_[j_] += sgn
                    cols[sgn].append(v_)
        out = []
        for sgn in (+1, -1):
            B_ = sp.Matrix.hstack(*cols[sgn])
            out.append(sp.expand(((B_.T * B_).inv() * B_.T * W_ * B_).charpoly(x).as_expr()))
        return sym_ok, out
    sym2, (pe2, po2) = flip_sectors(R(2))
    cross2 = set(sp.Poly(sp.resultant(pe2, po2, x), tt).real_roots())
    within2 = set(sp.Poly(sp.discriminant(pe2, x), tt).real_roots())
    claim("the exceptional set is more than the two lines: at I = 2 the populations block (real symmetric) has a "
          "repeated rate at six real ratios J2/J1, five where an even rate under m -> -m crosses an odd one (two of "
          "them positive) and one, J2/J1 = -3/14, where two even rates meet",
          sym2 and len(cross2) == 5 and sum(1 for r_ in cross2 if r_ > 0) == 2 and within2 == {R(-3, 14)}
          and not sp.Poly(sp.discriminant(po2, x), tt).real_roots(), str(sorted(sp.N(r_, 4) for r_ in cross2)))

    # The planes with t = J2/J1 > 0 at 2I = 4 .. 12, against the strips the builder's test reads the
    # numerical-range bound on (compute/RCPsiSquared.Core.Tests/Quadrupolar/NumericalRangePlanesTests.cs, the table
    # between its two markers, read from that file): every positive root of the cross resultant and of both
    # discriminants lies in exactly one strip, and each strip holds exactly one plane.
    import pathlib
    import re
    from sympy.polys.matrices import DomainMatrix
    cs_path = (pathlib.Path(__file__).resolve().parent.parent / "compute" / "RCPsiSquared.Core.Tests" / "Quadrupolar"
               / "NumericalRangePlanesTests.cs")
    cs_src = cs_path.read_text(encoding="utf-8") if cs_path.exists() else ""
    table_ = cs_src.split("// PLANES-BEGIN")[1].split("// PLANES-END")[0] if "// PLANES-END" in cs_src else ""
    strips_cs = [(int(a_), sp.Rational(b_), sp.Rational(c_))
                 for a_, b_, c_ in re.findall(r'\((\d+), "([0-9/]+)", "([0-9/]+)"\)', table_)]

    def parity_charpolys(I_):
        """Characteristic polynomials in x of the populations block at J1 = 1, J2 = t on the populations even and
        odd under m -> -m (unnormalized pair basis, a diagonal similarity of the symmetric blocks), and whether the
        block is symmetric and invariant under m -> -m, which the split needs."""
        W1_, W2_ = populations(I_)
        W_ = W1_ + tt * W2_
        d_ = W_.shape[0]
        sym_ = all(sp.expand(W_[r_, c_] - W_[c_, r_]) == 0 and sp.expand(W_[r_, c_] - W_[d_ - 1 - r_, d_ - 1 - c_]) == 0
                   for r_ in range(d_) for c_ in range(d_))
        out = []
        for sgn in (+1, -1):
            basis = [k_ for k_ in range(d_) if k_ < d_ - 1 - k_ or (k_ == d_ - 1 - k_ and sgn == 1)]
            B_ = sp.Matrix(len(basis), len(basis), lambda r_, c_: W_[basis[r_], basis[c_]]
                           + (sgn * W_[basis[r_], d_ - 1 - basis[c_]] if basis[c_] != d_ - 1 - basis[c_] else 0))
            cp = DomainMatrix.from_Matrix(B_).convert_to(sp.QQ[tt]).charpoly()
            out.append(sp.Poly(sum(sp.QQ[tt].to_sympy(c_) * x ** (len(cp) - 1 - i_) for i_, c_ in enumerate(cp)), x))
        return out, sym_
    planes_ok, plane_counts = True, {}
    for twoI_ in range(4, 13):
        (pe_, po_), sym_ok_ = parity_charpolys(R(twoI_, 2))
        planes_ok &= sym_ok_
        polys_ = [sp.Poly(sp.resultant(pe_.as_expr(), po_.as_expr(), x), tt),
                  sp.Poly(sp.discriminant(pe_.as_expr(), x), tt)]
        if po_.degree() > 1:
            polys_.append(sp.Poly(sp.discriminant(po_.as_expr(), x), tt))
        polys_ = [sp.Poly(sp.sqf_part(P_.as_expr()), tt) for P_ in polys_]
        mine = sorted((lo_, hi_) for k_, lo_, hi_ in strips_cs if k_ == twoI_)
        plane_counts[twoI_] = len(mine)
        planes_ok &= all(lo_ > 0 and (hi_ - lo_) * 10**5 <= lo_ for lo_, hi_ in mine)   # relative width at most 1e-5
        planes_ok &= all(mine[i_][1] < mine[i_ + 1][0] for i_ in range(len(mine) - 1))
        hits = [0] * len(polys_)
        for lo_, hi_ in mine:
            n_in = [P_.count_roots(lo_, hi_) for P_ in polys_]
            ends_free = all(P_.eval(lo_) != 0 and P_.eval(hi_) != 0 for P_ in polys_)
            share = [P_ for P_, k_ in zip(polys_, n_in) if k_]
            one_root = bool(share) and all(k_ <= 1 for k_ in n_in)
            if one_root:
                g_ = share[0]
                for Q_ in share[1:]:
                    g_ = sp.Poly(sp.gcd(g_.as_expr(), Q_.as_expr()), tt)
                one_root = g_.count_roots(lo_, hi_) == 1   # several polynomials there: the same root
            planes_ok &= ends_free and one_root
            hits = [h_ + k_ for h_, k_ in zip(hits, n_in)]
        positive = [P_.count_roots(0, sp.oo) - (1 if P_.eval(0) == 0 else 0) for P_ in polys_]
        planes_ok &= hits == positive
    claim("the planes of coinciding population rates with t = J2/J1 > 0 at 2I = 4 .. 12 number 2, 0, 5, 4, 6, 7, 11, 9 "
          "and 16, sixty in all, each in exactly one sliver (a rational interval of t of relative width at most 1e-5) of "
          "the table the builder's test reads the numerical-range bound on (NumericalRangePlanesTests), and every positive root of the cross resultant and of both "
          "discriminants in a strip",
          planes_ok and [plane_counts.get(k_) for k_ in range(4, 13)] == [2, 0, 5, 4, 6, 7, 11, 9, 16], str(plane_counts))
    W1_, W2_ = populations(R(7, 2))
    claim("at I = 7/2 and J1 = J2 (the populations of extreme narrowing, rotation invariant) two ranks share a "
          "rate: the populations decay at 0, 30, 84 twice, 150, 210 twice, 240 (times J1)",
          sp.expand((W1_ + W2_).charpoly(x).as_expr()
                    - x * (x + 30) * (x + 84)**2 * (x + 150) * (x + 210)**2 * (x + 240)) == 0)

    print("\na static splitting beyond spin 3/2 (w = 0, exact): centres appear at spin 1 only, on five rays")
    Q4 = sp.symbols("J0 J1 J2 q6", real=True)                 # q6 = wQ/sqrt(6), the moment route's splitting
    mu32 = split_moments(R(3, 2), Q4)
    claim("I = 3/2 with the splitting: mu3 = 1296·J0·q6², zero exactly at J0 = 0 (the theorem's centre) or q6 = 0 "
          "(the rule without a splitting)",
          sp.expand(mu32[3] - 1296 * Q4[0] * Q4[3] ** 2) == 0)
    spin1_rays = {(4, 0, R(-1, 36)), (-6, 2, R(1, 12)), (-12, -4, R(5, 12)), (0, -1, R(1, 48)), (0, R(4, 5), R(1, 60)),
                  (0, 8, R(7, 4))}
    for I_ in [R(1)] + [R(k, 2) for k in range(4, 13)]:
        pts, rest_empty = split_centre_points(split_moments(I_, Q4), Q4)
        want_pts = spin1_rays if I_ == 1 else set()
        claim(f"I = {I_}: mu3, mu5, mu7, mu9 vanish together on {len(pts)} rays (J0, J1, J2 = 1, q6²) and nowhere else "
              f"but at all rates zero (outside the charts, L = -i[H, .], trivially centred)",
              rest_empty and set(pts) == want_pts, str(sorted(pts)) if pts else "")

    def centred_at(J0_, J1_, J2_, wQ2, w_=0):
        # the offset shifts the block of order p by -i·p·w: P_w(x) = prod_p P_p(x + i·p·w), P_p the block at w = 0
        _, _, L_ = generator(R(1), J0_, J1_, J2_, sp.sqrt(wQ2), 0)
        P_ = sp.Integer(1)
        for p in range(-2, 3):
            idx = [i * 3 + (i + p) for i in range(3) if 0 <= i + p < 3]
            P_ *= L_.extract(idx, idx).charpoly(x).as_expr().subs(x, x + sp.I * p * w_)
        P_ = sp.Poly(sp.expand(P_), x)
        s_ = P_.all_coeffs()[1] / P_.degree()
        return sp.expand(sp.simplify((-1) ** P_.degree() * P_.as_expr().subs(x, -x - 2 * s_) - P_.as_expr())) == 0, P_
    real_rays = [r for r in spin1_rays if r[2] > 0]
    claim("I = 1: at five of the six rays q6² > 0, and at each of them the characteristic polynomial satisfies "
          "(-1)^n P(-x - 2s) = P(x), n = 9, exactly (at nine eigenvalues the four odd moments are the whole condition)",
          len(real_rays) == 5 and all(centred_at(a, b, 1, 6 * u_)[0] for a, b, u_ in real_rays))
    phys = sorted(r for r in real_rays if r[0] >= 0 and r[1] >= 0)
    ok_a, P_a = centred_at(0, R(4, 5), 1, R(1, 10))
    ok_b, P_b = centred_at(0, 8, 1, R(21, 2))
    claim("I = 1, non-negative rates: exactly two rays, J0 = 0 on both: J1 = 4J2/5 at wQ² = J2²/10, spectrum "
          "{0, -1², -(6/5)³, -(7/5)², -12/5}·J2 about -6/5·J2; J1 = 8J2 at wQ² = 21J2²/2, {0, -5², -6³, -7², -12}·J2 "
          "about -6·J2",
          phys == [(0, R(4, 5), R(1, 60)), (0, 8, R(7, 4))] and ok_a and ok_b
          and sp.expand(P_a.as_expr() - x * (x + 1) ** 2 * (x + R(6, 5)) ** 3 * (x + R(7, 5)) ** 2 * (x + R(12, 5))) == 0
          and sp.expand(P_b.as_expr() - x * (x + 5) ** 2 * (x + 6) ** 3 * (x + 7) ** 2 * (x + 12)) == 0)
    def rates_palindromic(J0_, J1_, J2_, wQ2, w_):
        _, _, L_ = generator(R(1), J0_, J1_, J2_, sp.sqrt(wQ2), 0)
        re_ = []
        for p in range(-2, 3):
            idx = [i * 3 + (i + p) for i in range(3) if 0 <= i + p < 3]
            for ev, am in sp.roots(sp.Poly(L_.extract(idx, idx).charpoly(x).as_expr(), x)).items():
                re_ += [sp.re(sp.nsimplify(ev) - sp.I * p * w_)] * am
        s_ = -sum(re_) / len(re_)
        return sorted(re_) == sorted(-r - 2 * s_ for r in re_)
    claim("I = 1: off the tuned splitting the centre is gone at both rays (wQ² detuned by 6/5 and by 21/20), and an "
          "offset w = 1 breaks the complex map at both, while the nine decay rates (real parts) stay palindromic in "
          "every frame tried (w = 1, 5)",
          not centred_at(0, R(4, 5), 1, R(6, 50))[0] and not centred_at(0, 8, 1, R(21, 2) * R(21, 20))[0]
          and not centred_at(0, R(4, 5), 1, R(1, 10), 1)[0] and not centred_at(0, 8, 1, R(21, 2), 1)[0]
          and all(rates_palindromic(0, R(4, 5), 1, R(1, 10), w_) and rates_palindromic(0, 8, 1, R(21, 2), w_) for w_ in (1, 5)))

    # the second route, by hand: the block polynomials at I = 1 in the rates r = -lambda
    K0_, K1_, K2_ = sp.symbols("J0 J1 J2", real=True)
    W = sp.Symbol("wQ", positive=True)
    _, _, L1 = generator(R(1), K0_, K1_, K2_, W, 0)
    blk = {}
    for p in (0, 1, 2):
        idx = [i * 3 + (i + p) for i in range(3) if 0 <= i + p < 3]
        blk[p] = sp.factor(sp.Poly(sp.expand(L1.extract(idx, idx).charpoly(x).as_expr().subs(x, -x)), x).monic().as_expr())
    two_s = sp.Rational(4, 3) * (K0_ / 2 + K1_ + K2_)
    sq = sp.Poly(sp.expand(16 * blk[1]), x)
    sigma1, prod1 = -sq.coeff_monomial(x) / 16, sq.coeff_monomial(1) / 16
    cq = (K1_ + 2 * K2_) / 2
    claim("I = 1 by hand: populations 0, 3J1/2, (J1 + 4J2)/2; double quantum (J1 + 2J2)/2; the single-quantum "
          "pair has sum (3J0 + 3J1 + 2J2)/2 and carries 3wQ²/2 in its product, the only place wQ enters; "
          "2s = 4(J0/2 + J1 + J2)/3",
          sp.expand(blk[0] - x * (x - R(3, 2) * K1_) * (x - (K1_ + 4 * K2_) / 2)) == 0
          and sp.expand(blk[2] - (x - cq)) == 0 and sp.expand(sigma1 - (3 * K0_ + 3 * K1_ + 2 * K2_) / 2) == 0
          and sp.expand(prod1 - prod1.subs(W, 0) - R(3, 2) * W ** 2) == 0 and sp.expand(-L1.trace() * 2 / 9 - two_s) == 0)
    s_ = two_s / 2
    j0_forced = sp.solve(sp.Eq(sigma1, 3 * s_ - cq), K0_)
    hand = []
    for single in (sp.Eq(R(3, 2) * K1_, s_), sp.Eq((K1_ + 4 * K2_) / 2, s_)):
        k1 = sp.solve(single.subs(K0_, 0), K1_)[0]
        w2 = sp.solve(sp.Eq(prod1.subs({K0_: 0, K1_: k1}), (s_ * (2 * s_ - cq)).subs({K0_: 0, K1_: k1})), W)
        hand.append((k1, sorted({sp.factor(v ** 2) for v in w2}, key=str)))
    claim("I = 1 by hand: one single-quantum rate at s and the other mirroring the double quantum forces J0 = 0; the "
          "populations then fix J1 = 4J2/5 or 8J2, the single-quantum product wQ² = J2²/10 or 21J2²/2: the same two rays",
          j0_forced == [0] and hand == [(4 * K2_ / 5, [K2_ ** 2 / 10]), (8 * K2_, [21 * K2_ ** 2 / 2])])

    def block_structure(J0_, J1_, J2_, wQ2):
        _, _, L_ = generator(R(1), J0_, J1_, J2_, sp.sqrt(wQ2), 0)
        L_ = L_.applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
        out = {}
        for p in range(-2, 3):
            idx = [i * 3 + (i + p) for i in range(3) if 0 <= i + p < 3]
            B = L_.extract(idx, idx)
            for ev, am in sp.roots(sp.Poly(B.charpoly(x).as_expr(), x)).items():
                out.setdefault(ev, []).append((p, am, len((B - ev * sp.eye(B.rows)).nullspace())))
        return out
    bs = block_structure(0, R(4, 5), 1, R(1, 10))
    bs2 = block_structure(0, 8, 1, R(21, 2))
    claim("I = 1 at both rays: every eigenvalue is simple in its block and semisimple (no exceptional point); at "
          "J1 = 4J2/5 the mirror pairs 0 with -12/5 among the populations and -1 (orders ±1) with -7/5 (orders ±2), "
          "-6/5 on the centre; at J1 = 8J2, -7 (orders ±1) with -5 (orders ±2), -6 on the centre",
          all(am == 1 and gm == 1 for b_ in (bs, bs2) for v in b_.values() for _, am, gm in v)
          and sorted(p for p, _, _ in bs[-1]) == [-1, 1] and sorted(p for p, _, _ in bs[R(-7, 5)]) == [-2, 2]
          and sorted(p for p, _, _ in bs[R(-6, 5)]) == [-1, 0, 1] and bs[0] == [(0, 1, 1)] and bs[R(-12, 5)] == [(0, 1, 1)]
          and sorted(p for p, _, _ in bs2[-7]) == [-1, 1] and sorted(p for p, _, _ in bs2[-5]) == [-2, 2]
          and sorted(p for p, _, _ in bs2[-6]) == [-1, 0, 1])
    disc = sp.factor(sp.Poly(sp.expand(16 * blk[1]), x).discriminant())
    paired = []
    for J1_, w2 in ((R(4, 5), R(1, 10)), (8, R(21, 2))):
        for wq2 in (0, w2):
            ev = sp.roots(sp.Poly(sp.expand(generator(R(1), 0, J1_, 1, sp.sqrt(wq2), 0)[2].charpoly(x).as_expr()), x), multiple=True)
            sh = -sum(ev) / len(ev)
            paired.append(sum(1 for e in ev if any(sp.simplify(e + f + 2 * sh) == 0 for f in ev)))
    claim("I = 1: the single-quantum pair's exceptional point (zero discriminant) is 6wQ² = J1² at every J0 and J2; the rays sit "
          "at 6wQ²/J1² = 15/16 and 63/64, just below it; without the splitting 3 of 9 eigenvalues pair about -s, with it 9; "
          "the pair is drawn from {7/10, 3/2}·J2 at the first ray",
          sp.expand(disc - 256 * (K1_ ** 2 - 6 * W ** 2)) == 0
          and [6 * R(1, 10) / R(4, 5) ** 2, 6 * R(21, 2) / 64] == [R(15, 16), R(63, 64)] and paired == [3, 9, 3, 9]
          and set(sp.roots(sp.Poly(blk[1].subs({K0_: 0, K1_: R(4, 5), K2_: 1, W: 0}), x))) == {R(7, 10), R(3, 2)})
    # the rays' spectrum: I+ reads its single-quantum pair through the sum of the two cells, kappa < 0
    nu1 = sp.Symbol("nu", positive=True)
    p1s = [r * 3 + c for r in range(3) for c in range(3) if c == r + 1]
    B1s = L1.extract(p1s, p1s).applyfunc(sp.simplify)
    kap1, cen1 = sp.simplify(B1s[0, 1]), -sp.simplify((B1s[0, 0] + B1s[1, 1]) / 2)
    g1 = sp.simplify(sp.I * (B1s[0, 0] - B1s[1, 1]) / 2)
    Ip1 = sp.zeros(3)
    for k in range(1, 3):
        Ip1[k - 1, k] = sp.sqrt(2 - (1 - k) * (2 - k))                  # m = 1 - k
    vI1 = Ip1.reshape(9, 1).extract(p1s, [0])
    rays_ok, dips = [], []
    for J1_, w2 in ((R(4, 5), R(1, 10)), (8, R(21, 2))):
        vals = {K0_: 0, K1_: J1_, K2_: 1, W: sp.sqrt(w2)}
        Bn = B1s.subs(vals).applyfunc(lambda z: sp.nsimplify(sp.expand(z)))
        Gn = sp.simplify((vI1.H * (sp.I * nu1 * sp.eye(2) - Bn).inv() * vI1)[0] / (vI1.H * vI1)[0])
        A2n = sp.nsimplify(sp.simplify(sp.diff(sp.re(sp.expand_complex(Gn)), nu1, 2).subs(nu1, 0)))
        kv, cv, gv = kap1.subs(vals), cen1.subs(vals), sp.simplify(g1.subs(vals))
        # the line's depth: its value at nu = 0 against its maximum, at the root of the strictly falling slope numerator
        e0, e1, f0, f1 = line_coeffs(Bn, vI1)
        top = sp.simplify(e1 * f0 - e0 * f1)
        u_top = sp.simplify((-e0 + sp.sqrt(e0 ** 2 + e1 * top)) / e1)
        line = lambda u_: (e0 + e1 * u_) / (f0 + f1 * u_ + u_ ** 2)
        dips.append(sp.simplify(1 - line(0) / line(u_top)))
        rays_ok.append(bool(A2n > 0) and bool(top > 0) and bool(cv > abs(kv)) and bool(cv + 3 * kv < 0)
                       and bool(gv ** 2 - kv ** 2 < 0) and bool(R(1, 2) + kv / (2 * sp.sqrt(kv ** 2 - gv ** 2)) < 0))
    claim("I = 1: the single-quantum pair is -c + [[-i·g, kappa], [kappa, i·g]] with c = (3J0 + 3J1 + 2J2)/4, "
          "kappa = -J1/2, g² = 3wQ²/2, read by I+ through the sum of its two cells (equal components), so "
          "c + 3kappa = (3J0 - 3J1 + 2J2)/4; at both rays c > |kappa| and c + 3kappa < 0, the pair below its exceptional "
          "point, the I+ spectrum with exactly two maxima (Re G''(0) > 0) while the two modes share one frequency, the "
          "dip at nu = 0 under one percent of the maximum at the first ray and over a fifth at the second, and the slow "
          "mode's weight in the signal negative",
          sp.expand(kap1 + K1_ / 2) == 0 and sp.expand(cen1 - (3 * K0_ + 3 * K1_ + 2 * K2_) / 4) == 0
          and sp.simplify(B1s[1, 0] - B1s[0, 1]) == 0 and sp.simplify(g1 ** 2 - R(3, 2) * W ** 2) == 0
          and sp.simplify(vI1[0] - vI1[1]) == 0 and vI1[0] != 0
          and sp.expand(cen1 + 3 * kap1 - (3 * K0_ - 3 * K1_ + 2 * K2_) / 4) == 0 and rays_ok == [True, True]
          and bool(0 < dips[0] < R(1, 100)) and bool(dips[1] > R(1, 5)), f"({rays_ok}, dips {[sp.N(v_, 4) for v_ in dips]})")

    print("\nthe dynamic frequency shift: the Lamb-shift Hamiltonian of the shifts K(m·w0) = Im Gamma, odd in m")
    Kp1, Kp2 = sp.symbols("K1 K2", real=True)
    HLS = (Kp1 * (T[1].H * T[1] - T[-1].H * T[-1]) + Kp2 * (T[2].H * T[2] - T[-2].H * T[-2])).applyfunc(sp.simplify)
    ZIm, IZm = sp.kronecker_product(sp.diag(1, -1), sp.eye(2)), sp.kronecker_product(sp.eye(2), sp.diag(1, -1))
    Izm = sp.diag(*ms)
    claim("H_LS = K1(T21^dag T21 - T2-1^dag T2-1) + K2(T22^dag T22 - T2-2^dag T2-2) is diagonal and traceless, "
          "-3K2·ZI - 3K1·IZ in strings, = -3K2·Iz - (3/2)(2K1 - K2)·IZ: a turn of the frame and a part along IZ that "
          "no frame removes (Iz = ZI + IZ/2)",
          HLS.is_diagonal() and sp.simplify(HLS.trace()) == 0
          and (HLS + 3 * Kp2 * ZIm + 3 * Kp1 * IZm).applyfunc(sp.simplify).is_zero_matrix
          and (HLS + 3 * Kp2 * Izm + R(3, 2) * (2 * Kp1 - Kp2) * IZm).applyfunc(sp.simplify).is_zero_matrix
          and (Izm - ZIm - IZm / 2).applyfunc(sp.simplify).is_zero_matrix)
    Lk = (L - sp.I * (sp.kronecker_product(HLS, sp.eye(d)) - sp.kronecker_product(sp.eye(d), HLS.T))).applyfunc(sp.simplify)
    G0d = sp.diag(1, -1, -1, 1)
    Sm2 = sp.kronecker_product(G0d, sp.eye(d)) * sp.Matrix(d * d, d * d, lambda r, c: 1 if r == d * (c % d) + c // d else 0)
    brightc = [d * i + j for i in range(d) for j in range(d) if abs(ms[i]) != abs(ms[j])]
    Pbr = sp.diag(*[1 if k in brightc else 0 for k in range(d * d)])
    claim("both mirrors survive it: S·L·S^-1 = -L + 2·L_J0 - 6(J1 + J2) with H_LS added, at every wQ, w, K1, K2 "
          "(H_LS is real and diagonal, so Gamma0 commutes with it and the transpose reverses it)",
          (Sm2 * Lk * Sm2.inv() + Lk + 6 * J0 * Pbr + 6 * (J1 + J2) * sp.eye(d * d)).applyfunc(sp.simplify).is_zero_matrix)
    shifts_ok = True
    for idx, kk in (([1, 11], Kp1), ([2, 7], Kp2)):
        shifts_ok &= all(sp.simplify(Lk[r, c]) == 0 for c in idx for r in range(d * d) if r not in idx)
        shifts_ok &= (Lk.extract(idx, idx) - L.extract(idx, idx) - 6 * sp.I * kk * sp.eye(2)).applyfunc(sp.simplify).is_zero_matrix
    claim("each bright pair stays a closed block and moves as a whole, both cells by 6i·K1 (satellites) or 6i·K2 (double "
          "quanta): the discriminants, the exceptional points 6wQ² = 9J2², 9J1² and their Jordan blocks are untouched; the "
          "central transition moves by 6i(K2 - K1), so the satellites sit 6(2K1 - K2) off it in frequency",
          shifts_ok and sp.simplify(Lk[d + 2, d + 2] - L[d + 2, d + 2] - 6 * sp.I * (Kp2 - Kp1)) == 0)
    blocksk = {}
    for p in range(-3, 4):
        idx = [a * d + b for a in range(d) for b in range(d) if ms[a] - ms[b] == p]
        blocksk[p] = sp.expand(Lk.extract(idx, idx).charpoly(x).as_expr())
    Pk = sp.expand(sp.prod([blocksk[p] for p in range(-3, 4)]))
    s2k = 3 * J0 + 6 * J1 + 6 * J2
    coeffsk = [c for c in sp.Poly(sp.expand(Pk.subs(x, -x - s2k) - Pk), x).all_coeffs() if sp.expand(c) != 0]
    vars7 = (J0, J1, J2, wQ, w, Kp1, Kp2)
    targetk = [J0 * wQ ** 2, J0 * (9 * J1 ** 2 + (w - 6 * Kp1) ** 2) * (9 * J2 ** 2 + (2 * w - 6 * Kp2) ** 2)]
    Gt, Gc = sp.groebner(targetk, *vars7, order="grevlex"), sp.groebner(coeffsk, *vars7, order="grevlex")
    claim("the global centre with the shift: the coefficients of P(-x - 2s) - P(x) and {J0·wQ², J0·(9J1² + (w - 6K1)²)·"
          "(9J2² + (2w - 6K2)²)} generate the same ideal (each lies in the other's), so for real values one centre exactly "
          "when J0 = 0, or wQ = 0 and J1 = 0 with w = 6K1 (the satellites on resonance), or wQ = 0 and J2 = 0 with w = 3K2 "
          "(the double quanta); at K = 0 the rule without the shift",
          sp.expand(Lk.trace() - L.trace()) == 0
          and all(Gt.reduce(sp.expand(c_))[1] == 0 for c_ in coeffsk) and all(Gc.reduce(sp.expand(g_))[1] == 0 for g_ in targetk),
          f"({len(coeffsk)} coefficients)")

    # F158's second route for the shifted branches: the far kernel's strings against the whole diagonal H
    Xs2, Ys2 = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]])
    Zs2, I2s = sp.diag(1, -1), sp.eye(2)
    Htot = (sp.sqrt(6) * wQ / 2) * sp.kronecker_product(Zs2, Zs2) + w * Izm + HLS
    comm0 = lambda A_: (Htot * A_ - A_ * Htot).applyfunc(sp.simplify)
    zx, zy = sp.kronecker_product(Zs2, Xs2), sp.kronecker_product(Zs2, Ys2)
    xi, yi = sp.kronecker_product(Xs2, I2s), sp.kronecker_product(Ys2, I2s)
    # True when every entry is identically zero; is_zero_matrix answers None on a symbolic entry, so test the entries
    on = lambda A_, sub: all(sp.expand(e) == 0 for e in comm0(A_).subs(sub))
    acomm = lambda A_, B_: (A_ * B_ + B_ * A_).is_zero_matrix is True
    zz = sp.kronecker_product(Zs2, Zs2)
    claim("F158's colouring on the shifted branches: ZX, ZY anticommute with the jumps left at J1 = 0 (ZZ, XI, YI) and "
          "commute with the whole H when wQ = 0 and w = 6K1; XI, YI anticommute with those left at J2 = 0 (ZZ, ZX, ZY) and "
          "commute with H when wQ = 0 and w = 3K2; each fails off its branch",
          all(acomm(A_, B_) for A_ in (zx, zy) for B_ in (zz, xi, yi))
          and all(acomm(A_, B_) for A_ in (xi, yi) for B_ in (zz, zx, zy))
          and all(on(A_, {wQ: 0, w: 6 * Kp1}) for A_ in (zx, zy)) and all(on(A_, {wQ: 0, w: 3 * Kp2}) for A_ in (xi, yi))
          and not on(zx, {wQ: 0, w: 3 * Kp2}) and not on(xi, {wQ: 0, w: 6 * Kp1}) and not on(zx, {w: 6 * Kp1}))
    tq, wq0 = sp.symbols("tau w0", positive=True)
    Gam = lambda om: tq / (1 - sp.I * om * tq)                          # one exponential correlation
    Jl, Kl = lambda om: 2 * sp.re(sp.expand_complex(Gam(om))), lambda om: sp.im(sp.expand_complex(Gam(om)))
    claim("for one exponential correlation, Gamma = tau/(1 - i·w·tau): K/J = w·tau/2, and the central line's offset "
          "2K1 - K2 = 6w0³tau⁴/((1 + w0²tau²)(1 + 4w0²tau²)), ~ 6w0³tau⁴ near extreme "
          "narrowing and outgrowing the satellites' coupling 3J2 in slow motion",
          sp.simplify(Kl(wq0) / Jl(wq0) - wq0 * tq / 2) == 0
          and sp.simplify(2 * Kl(wq0) - Kl(2 * wq0) - 6 * wq0 ** 3 * tq ** 4 / ((1 + wq0 ** 2 * tq ** 2) * (1 + 4 * wq0 ** 2 * tq ** 2))) == 0
          and sp.limit(sp.simplify((2 * Kl(wq0) - Kl(2 * wq0)) / (3 * Jl(2 * wq0))), tq, sp.oo) == sp.oo
          and sp.limit(sp.simplify((2 * Kl(wq0) - Kl(2 * wq0)) / tq ** 4), tq, 0) == 6 * wq0 ** 3)

    print("\na spin-lock: an RF field along x in the rotating frame, nu·Ix, split into its central-transition and satellite parts")
    nu = sp.symbols("nu", real=True)
    ms3, Iz3, T3 = spin_ops(R(3, 2))
    Ipm = sp.zeros(d)
    for k in range(1, d):
        Ipm[k - 1, k] = sp.sqrt(R(3, 2) * R(5, 2) - ms3[k] * (ms3[k] + 1))
    Ixm = (Ipm + Ipm.T) / 2
    CT = sp.zeros(d)
    CT[1, 2], CT[2, 1] = Ixm[1, 2], Ixm[2, 1]
    SAT = Ixm - CT
    xx, yy = sp.kronecker_product(Xs2, Xs2), sp.kronecker_product(Ys2, Ys2)
    ix = sp.kronecker_product(I2s, Xs2)
    claim("Ix = (sqrt3/2)·IX + (XX + YY)/2: the central-transition part (XX + YY)/2 commutes with Gamma0 = ZZ and is real, "
          "the satellite part (sqrt3/2)·IX anticommutes with it",
          (CT - (xx + yy) / 2).applyfunc(sp.simplify).is_zero_matrix
          and (SAT - sp.sqrt(3) / 2 * ix).applyfunc(sp.simplify).is_zero_matrix
          and (CT * zz - zz * CT).is_zero_matrix and (SAT * zz + zz * SAT).is_zero_matrix and CT == CT.conjugate())
    sup = lambda A_: -sp.I * (sp.kronecker_product(A_, sp.eye(d)) - sp.kronecker_product(sp.eye(d), A_.T))
    Lct = (Lk + nu * sup(CT)).applyfunc(sp.simplify)
    claim("the lock's first-order truncation onto the central transition, nu·(XX + YY)/2 (the satellite part detuned by "
          "the splitting), keeps both mirrors: S·L·S^-1 = -L + 2·L_J0 - 6(J1 + J2) with it and H_LS added, at every wQ, w, "
          "K1, K2, nu (the chain lemma: H real and commuting with ZZ)",
          (Sm2 * Lct * Sm2.inv() + Lct + 6 * J0 * Pbr + 6 * (J1 + J2) * sp.eye(d * d)).applyfunc(sp.simplify).is_zero_matrix)

    from sympy.polys.matrices import DomainMatrix
    Fld = sp.QQ.algebraic_field(sp.sqrt(3), sp.I)
    def factors(M_):
        cf = DomainMatrix.from_Matrix(M_.applyfunc(sp.nsimplify)).convert_to(Fld).charpoly()
        poly = sp.expand(sum(Fld.to_sympy(ci) * x ** (len(cf) - 1 - i) for i, ci in enumerate(cf)))
        return [sp.Poly(f_, x) for f_, m_ in sp.factor_list(poly, x, extension=[sp.sqrt(3), sp.I])[1] for _ in range(m_)]
    def partner(f_, fs_, c_):   # a factor whose roots are f's roots mirrored about -c
        g_ = sp.Poly(f_.as_expr().subs(x, -x - 2 * c_), x).monic().as_expr()
        return any(sp.expand(g_ - h_.monic().as_expr()) == 0 for h_ in fs_)
    def at(jv_, q_, w_, extra_):
        Lp = L.subs({J0: jv_[0], J1: jv_[1], J2: jv_[2], wQ: 2 * q_ / sp.sqrt(6), w: w_}) + sup(extra_)
        return factors(Lp), 3 * (jv_[1] + jv_[2]), 3 * sum(jv_)
    whole_ok, trunc_ok, degs = True, True, []
    for q_ in (1, 10):
        fs_, c1v, c2v = at((1, 2, 3), q_, 1, Ixm)
        degs.append(sorted(f_.degree() for f_ in fs_))
        whole_ok &= sorted(f_.degree() for f_ in fs_) == [1, 15] and not any(
            partner(f_, fs_, c_) for f_ in fs_ for c_ in (c1v, c2v))
        ft_, c1v, c2v = at((1, 2, 3), q_, 1, CT)
        trunc_ok &= all(partner(f_, ft_, c1v) or partner(f_, ft_, c2v) for f_ in ft_)
    claim("at generic rates the whole field breaks both mirrors: at J = (1, 2, 3), w = 1, nu = 1 and q = 1 or 10 the "
          "characteristic polynomial with the whole Ix is x times one irreducible factor of degree 15 over Q(sqrt3, i), and "
          "no factor's mirror image about -c1 or -c2 is a factor, so no eigenvalue has a partner at either centre (an "
          "irreducible factor shares a root with its image only if they are equal; 0's partner -2c is rational); the "
          "truncation at the same points pairs every factor",
          whole_ok and trunc_ok, f"(degrees {degs})")

    # extreme narrowing: equal rates make the dissipator rotation invariant, and the mirror turns with the field
    Iym = (Ipm - Ipm.T) / (2 * sp.I)
    Leq = L.subs({J0: 1, J1: 1, J2: 1, wQ: 0, w: 0})
    Ry = sup(Iym)
    Lneq = L.subs({J0: 1, J1: 2, J2: 3, wQ: 0, w: 0})
    en_ok = all(all(partner(f_, fs_, 6) or partner(f_, fs_, 9) for f_ in fs_)
                for fs_ in (at((1, 1, 1), 0, w_, nu_ * Ixm)[0] for w_, nu_ in ((0, 1), (R(7, 10), 5))))
    en_q = at((1, 1, 1), 1, 1, Ixm)[0]
    claim("at extreme narrowing with no splitting any lock keeps both mirrors: with J0 = J1 = J2 the dissipator commutes "
          "with the rotation generator -i[Iy, .] (with J = (1, 2, 3) it does not), so a real rotation about y carries "
          "w·Iz + nu·Ix to a multiple of Iz and the turned S is a mirror; every factor pairs at (w, nu) = (0, 1) and "
          "(7/10, 5); with q = 1 a factor has no partner",
          ((Leq * Ry - Ry * Leq).applyfunc(sp.simplify)).is_zero_matrix
          and not ((Lneq * Ry - Ry * Lneq).applyfunc(sp.simplify)).is_zero_matrix
          and en_ok and not all(partner(f_, en_q, 6) or partner(f_, en_q, 9) for f_ in en_q))

    LD = Leq                                                       # the dissipator alone at J0 = J1 = J2 = 1
    Id16 = sp.eye(d * d)
    rk = lambda M_: M_.rank(simplify=True)
    grey_ok = ((LD * (LD + 6 * Id16) * (LD + 12 * Id16)).applyfunc(sp.simplify).is_zero_matrix
               and [d * d - rk(LD), d * d - rk(LD + 6 * Id16), d * d - rk(LD + 12 * Id16)] == [1, 10, 5]
               and all(((LD * sup(G_) - sup(G_) * LD).applyfunc(sp.simplify)).is_zero_matrix for G_ in (Ixm, Iym, Izm))
               and not ((LD * sup(T[0]) - sup(T[0]) * LD).applyfunc(sp.simplify)).is_zero_matrix)
    claim("at extreme narrowing the dissipator is one number on each rank of spherical tensors: L_D(L_D + 6)(L_D + 12) = 0 "
          "with multiplicities 1, 10, 5 (rank 0; ranks 1 and 3; rank 2, at J = 1), and it commutes with Ix, Iy, Iz but not "
          "with T20; so offset and lock only turn inside the ranks and Re λ keeps the three values 0, -6J, -12J under any "
          "lock, while the splitting mixes the ranks",
          grey_ok)

    Ecol = zz / 2 - sp.sqrt(3) / 2 * sp.kronecker_product(Xs2, I2s)
    Hrf = (sp.sqrt(6) * wQ / 2) * zz + w * Izm + HLS + nu * Ixm
    cE = (Hrf * Ecol - Ecol * Hrf).applyfunc(sp.expand)
    yi_, yz_ = sp.kronecker_product(Ys2, I2s), sp.kronecker_product(Ys2, Zs2)
    strings = [sp.kronecker_product(a_, b_) for a_ in (I2s, Xs2, Ys2, Zs2) for b_ in (I2s, Xs2, Ys2, Zs2)]
    coef = lambda A_: sp.simplify((A_ * cE).trace() / 4)
    claim("under the lock the global centre's element turns: E = ZZ/2 - (sqrt3/2)·XI = -(3Ix² - 15/4)/3, the quadrupole "
          "along the lock's axis as Gamma0 = ZZ = (3Iz² - 15/4)/3 is along z; E² = 1, E anticommutes with the J1 jumps ZX, "
          "ZY and with neither ZZ nor XI, and [H, E] = sqrt3·i(3K2 - w)·YI - (3sqrt2/2)·i·wQ·YZ, two independent strings, "
          "so E commutes with H exactly when wQ = 0 and w = 3K2 (K1 and nu free): one global centre there where J0 = J2 = 0",
          (Ecol + (3 * Ixm ** 2 - R(15, 4) * sp.eye(d)) / 3).applyfunc(sp.simplify).is_zero_matrix
          and (zz - (3 * Izm ** 2 - R(15, 4) * sp.eye(d)) / 3).applyfunc(sp.simplify).is_zero_matrix
          and (Ecol * Ecol - sp.eye(d)).applyfunc(sp.simplify).is_zero_matrix
          and all(acomm(Ecol, B_) for B_ in (zx, zy)) and not acomm(Ecol, zz) and not acomm(Ecol, xi)
          and sp.simplify(coef(yi_) - sp.sqrt(3) * sp.I * (3 * Kp2 - w)) == 0
          and sp.simplify(coef(yz_) + 3 * sp.sqrt(2) / 2 * sp.I * wQ) == 0
          and all(coef(A_) == 0 for A_ in strings if A_ != yi_ and A_ != yz_))

    tensor_dictionary(L, (J0, J1, J2, wQ, w))
    experiment_in_strings(L, (J0, J1, J2, wQ, w))

    held = sum(CLAIMS)
    print(f"\n{held} of {len(CLAIMS)} claims hold.")
    if held < len(CLAIMS):
        sys.exit(1)


if __name__ == "__main__":
    main()
