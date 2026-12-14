"""Sodium nuclei at unequal up and down rates: the arrow, the price as an operator, and the reflection of the chain at the
exchanged rates.

n spin-3/2 nuclei in Souza et al.'s labelling (|3/2>, |1/2>, |-1/2>, |-3/2> = |00>, |01>, |10>, |11>) relax by the
quadrupolar generator with every jump at a rate of its own, drawn at random (a pair may land equal; every check reads at
least one unequal pair) or fixed where a part names them (Parts 5d and 8; Part 8 also at equal rates, as the anchor):
sum_m r_m D[T_2m], r_+q and r_-q the rates of the raising and
the lowering jump of the pair q = 1, 2 (equal rates r_+q = r_-q = J_q are the rest of the chain's pages), J0 for T_20, all per
nucleus; H of Z strings on one or two bits (offsets, splittings, Ising couplings) or the equal-splitting truncation's
satellite flip-flop, and in single parts the terms they name (an imaginary string, a three-bit Z string, an XX, strings
with XX and YY on one nucleus, the central flip-flop, the full coupling's flip-flop, the full secular coupling, spins 1/2).

Part 1, the letters (exact, sympy, from the spin matrices): T_2,+-1 = -+sqrt3 Z (x) s+-, T_2,+-2 = sqrt3 s+- (x) 1,
T_20 = (3/sqrt6) ZZ, with s+ = |0><1|, s- = |1><0| on one bit; K = sum r_m T_2m^dag T_2m, each ladder's
A^dag A + A A^dag = 3 * 1, and F (X on both bits) carrying K to 3 sum_q (r_+q + r_-q) - K.
Part 2, the price as an operator (exact): S(rho) = Q rho^T, Q = (x)_k ZZ_k; for H real and commuting with Q,
S L S^-1 = -L + 2 L_J0 - {K, .}, K diagonal, 2K = c - L(1) (the constant less the arrows), K(m) the rate at which the level m is left: 3(r_-1 + r_-2) at 3/2,
3(r_+1 + r_-2) at 1/2, 3(r_-1 + r_+2) at -1/2, 3(r_+1 + r_+2) at -3/2, summed over the nuclei. One and two nuclei,
random rates per nucleus and direction, with the Ising coupling and with the truncation's flip-flop; controls: a number
price, and a transverse term that does not commute with Q.
Part 3, the chain at the exchanged rates (exact): F137's S_IZ(rho) = rho Q gives S_IZ L S_IZ^-1 = -L'^dagger - c for any H
commuting with Q, real or not, L' the chain with every jump replaced by its adjoint (r~, every pair's rates exchanged) and
J0 reversed, c = 3 sum_k sum_q (r_+q + r_-q); and S, S_IZ followed by the transpose, gives S L S^-1 = -L_H - D(-J0; r~)^dagger
- c for a real H; controls: the exchange alone, the adjoint alone.
Part 4, spectra (exact characteristic polynomials over Q(i)): on every coherence order P and set B of bright nuclei,
spec L(r) = -conj spec L(r~) - 2 s_B, s_B = (3/2) sum_k sum_q (r_+q + r_-q) + 3 sum_{k in B} J0,k; one and two nuclei.
Part 3 also reads F137's S_XY, the spin flip F (m -> -m, X on every bit) composed with S_IZ: S_XY L S_XY^-1 =
-L(-J0; F H F)^dagger - c, the rates kept and every term odd under F reversed, offsets and a lone Z on the second bit as a
second-order or dynamic frequency shift adds one (control: that Z kept), at two nuclei also under an H that is not real
(3 YX ZI, even under F), and that S needs a real H (control: an imaginary string).
Part 5, the parent page's form within one order, lambda -> -conj(lambda) - 2 s_B, which holds where spec_{P,B} L(r) =
spec_{P,B} L(r~): read against the sufficient condition, no "population bit that a two-bit Z term shifts and whose pair has
unequal rates", at
offsets and splittings per nucleus (with an Ising coupling at two nuclei), and at one common offset, where every piece of order 0
keeps it.
Part 5b, the chain's form, lambda -> -lambda - 2 s_B on each piece: kept at any rates for an H commuting with Q and every ZZ_k,
even under the spin flip and keeping the order (here
splittings and Ising, and at two nuclei the central flip-flop between them), and about -s_B - 2i w P under one common offset
w (2 I_z) (exact, one and two nuclei); controls on whole bright-set parts: a lone Z on each second bit, a three-bit Z string,
offsets per nucleus and one common offset, each odd under F and added to splittings and an Ising coupling (the common offset's
parts pairing at equal rates), beside offsets and lone Z terms alone, whose parts pair; and for a real H all of whose terms are
odd under F (offsets, lone Z terms, the three-bit string ZI ZZ) the transpose after S_XY, -L(-J0; H)^dagger - c, with every
part paired, every piece keeping the parent page's form and the chain's form on no piece off order 0, and for an H with
F H^T F = -H that is not diagonal, one real (9 XX ZI) and one not (3 YX ZI), each on top of offsets and lone Z terms, the same
identity and parts (control: the real diagonal one with splittings and an Ising coupling). Part 5c: a whole bright-set part needs no kept coherence
order (an XX on one nucleus's two bits, even under F: every part closed and palindromic, the pieces not closed), and with an H
that is not real (3 YX ZI on top, even under F) every part still palindromic.
Part 5d, turns about Z on single bits (exact): on every string of four letters F P F = (-1)^(nY + nZ) P and
F P^T F = (-1)^nZ P; a turn about Z on either bit of a nucleus multiplies each of its five jumps by a phase (exact, a
quarter turn and the turn by (3 + 4i)/5); at two nuclei with every pair's two rates apart, 13 ZZII + 9 XXZI + 6 ZIZI pairs
part by part through a turn by pi (Z) on bit 0 or on bit 1 after S_XY (not without one), 5 ZIII + 9 XXZZ + 3 ZIZZ through the
transpose after it, and 3 (XXZI - YYZI) + 5 (XXII + YYII) + 2 ZIII through the transpose after quarter turns of opposite
sense on bits 0 and 1, which no turn by pi serves; controls: 5 ZIII added to the first, 2 ZZII to the second, where no turn
by pi serves and parts miss -s_B; and 3 ZZII + 5 (2 IIZI + IIIZ), nuclei uncoupled, each in a class of its own, which pairs
though no turn by pi serves either element, and misses with the Ising coupling added.
Part 6, the factorizations (exact): (a) Z strings: every block of fixed bit letters is invariant and a constant plus one
2 x 2 per bit in a population letter, its heights 3(r_+q + r_-q), its arrow 3(r_+q - r_-q) from the letter that costs
nothing into the one that costs, its conditional shift symmetric; one to three nuclei, control the central flip-flop; (b) one hole:
the 2n cells of order 3n - 1 are c + 1 (x) R - i K (x) diag(1, -1), R = -3 [[r_-1, r_+1], [r_-1, r_+1]] (order bra hole,
ket hole) and c = C0 - i(3n - 1)w, C0 with each pair at the mean of its rates, with J0 and both J1 rates common and the J2
pair per nucleus and direction; two and three nuclei, the full
coupling's flip-flop included; controls r_+1, r_-1 or J0 on one nucleus; (c) spins 1/2 (the page's bullet, |1> excited):
XXZ couplings, one field, loss |0><1| at g_dn, gain |1><0| at g_up and Z at g_z on every site, the blocks (1, N) and
(0, N - 1) are c + 1 (x) [[-g_up, g_dn], [g_up, -g_dn]] - i K (x) diag(1, -1) (order bra hole, ket excitation), the site's
population relaxing as a two-state process (the constant fitted); control: loss and gain read the other way round. With (b)
the top cell, an eigenoperator at offsets, splittings and every rate per nucleus and direction (control: a transverse field).
Part 7, the 2 x 2 (symbolic): heights, an arrow on one side and a symmetric conditional shift c give Im delta^2 = -c x arrow,
so no exceptional point at real c != 0 and no pair mirrored across the centre line; the hole's pair the same, its exceptional
point moved to kappa = +-3 sqrt(r_+1 r_-1) + (3i/2)(r_-1 - r_+1) and, where it was, at kappa = 3 rbar, rbar the mean of the
two rates, delta^2 = -9i rbar (r_+1 - r_-1) exactly; and Foss-Feig,
Hazzard, Bollinger and Rey's factor Phi at two flip rates (arXiv:1209.5795 v2, the line before its Eq. 9; Eq. 10 in
Phys. Rev. A 87, 042101) is the (I, I) entry of the propagator of one spin-1/2 bit's 2 x 2 with the arrow, from their own generator (its Taylor coefficients to t^6, exactly).
Part 8, the sharp subspaces (two nuclei, the full coupling at zero splitting from sodium_chain_mirrors.py's dictionary):
H3, the sqrt3 strings, even under F and anticommuting with Q, so S_XY keeps V (H3 x = 0 = x H3) and every bright set and,
L being L_r on V, carries U_m onto Uhat_m, the largest subspace of V and the m-bright cells that L^dagger keeps,
spec L|U_m = -spec L^dagger|Uhat_m - 2 s_m (over two primes); exactly, with rates per nucleus and direction, the seven F_M
(the flip restricted to one total magnetic number M, on the far edge) eigenoperators of L and of L^dagger at -s0, five of
them in V; at equal rates and at two points with every pair's two rates apart, identical nuclei: the eight cells of order +-5
closed and in V and the order +4 differences TQ sat - sat TQ and their order -4 adjoints invariant and in V with trace
-2 s1 (exact), and every piece of L keeping them, each jump on both nuclei at once, so at any rates, the dimensions of U_m, Uhat_m, K_m and Khat_m over two primes, the
identity in Khat_0 and (at equal rates only) in K_0, and at the two points apart L + s0 vanishing on K_0, so that the
lower bounds meet the dimensions; the F_M at an offset, under L and under L^dagger at conjugate values; the order -4
differences, the adjoints of the +4 ones; at two temperatures, r_+2/r_-2 = (r_+1/r_-1)^2, the thermal state in the kernel of L, K_0 the seven F_M and it,
not palindromic; control: offsets on, odd under F, the relation failing on U_1 over both primes at unequal rates and
holding at equal ones.

  python simulations/sodium_chain_unequal_rates.py        (under a minute)
"""
import itertools, random, sys
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

FAILS = []


def check(name, ok):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}")
    if not ok:
        FAILS.append(name)


# ---------------------------------------------------------------- spin matrices, exact (sympy)
LEV = [sp.Rational(3, 2), sp.Rational(1, 2), -sp.Rational(1, 2), -sp.Rational(3, 2)]
IZ = sp.diag(*LEV)
IP = sp.zeros(4, 4)
for _k in range(1, 4):
    IP[_k - 1, _k] = sp.sqrt(sp.Rational(15, 4) - LEV[_k] * (LEV[_k] + 1))
IM = IP.T
T2 = {0: (3 * IZ * IZ - sp.Rational(15, 4) * sp.eye(4)) / sp.sqrt(6), 1: -(IZ * IP + IP * IZ) / 2,
      -1: (IZ * IM + IM * IZ) / 2, 2: IP * IP / 2, -2: IM * IM / 2}
Z2 = sp.diag(1, -1)
SP = sp.Matrix([[0, 1], [0, 0]])      # s+ = |0><1|
SM = SP.T


def part1():
    print("Part 1. The jumps in letters")
    kr = sp.kronecker_product
    check("T_2,+1 = -sqrt3 Z (x) s+", sp.simplify(T2[1] + sp.sqrt(3) * kr(Z2, SP)) == sp.zeros(4, 4))
    check("T_2,-1 = +sqrt3 Z (x) s-", sp.simplify(T2[-1] - sp.sqrt(3) * kr(Z2, SM)) == sp.zeros(4, 4))
    check("T_2,+2 = sqrt3 s+ (x) 1", sp.simplify(T2[2] - sp.sqrt(3) * kr(SP, sp.eye(2))) == sp.zeros(4, 4))
    check("T_2,-2 = sqrt3 s- (x) 1", sp.simplify(T2[-2] - sp.sqrt(3) * kr(SM, sp.eye(2))) == sp.zeros(4, 4))
    check("T_20 = (3/sqrt6) ZZ", sp.simplify(T2[0] - 3 / sp.sqrt(6) * kr(Z2, Z2)) == sp.zeros(4, 4))
    # the escape rates: T_2m^dag T_2m is diagonal; summed with the rates it is K
    r = {q: sp.Symbol(f"r{q:+d}") for q in (1, -1, 2, -2)}
    K = sum((r[q] * (T2[q].H * T2[q]) for q in r), sp.zeros(4, 4))
    want = sp.diag(3 * (r[-1] + r[-2]), 3 * (r[1] + r[-2]), 3 * (r[-1] + r[2]), 3 * (r[1] + r[2]))
    check("K = sum r_m T_2m^dag T_2m = diag(3(r-1 + r-2), 3(r+1 + r-2), 3(r-1 + r+2), 3(r+1 + r+2))",
          sp.simplify(K - want) == sp.zeros(4, 4))
    check("every ladder has A^dag A + A A^dag = 3 * 1",
          all(sp.simplify(T2[q].H * T2[q] + T2[q] * T2[q].H - 3 * sp.eye(4)) == sp.zeros(4, 4) for q in (1, -1, 2, -2)))
    F1 = sp.kronecker_product(sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, 1], [1, 0]]))
    check("F (X on both bits) carries K to 3 sum_q (r+q + r-q) - K",
          sp.simplify(F1 * K * F1 + K - 3 * (r[1] + r[-1] + r[2] + r[-2]) * sp.eye(4)) == sp.zeros(4, 4))


# ---------------------------------------------------------------- integer generators (float64 exact on dyadics)
# With T_2,+-q = sqrt3 * U_+-q (U integer), D[T] at rate r is D[U] at rate 3r; T_20 = (3/sqrt6) ZZ: D at rate (3/2) J0.
U = {1: -np.kron(np.diag([1., -1.]), np.array([[0, 1], [0, 0.]])), -1: np.kron(np.diag([1., -1.]), np.array([[0, 0], [1, 0.]])),
     2: np.kron(np.array([[0, 1], [0, 0.]]), np.eye(2)), -2: np.kron(np.array([[0, 0], [1, 0.]]), np.eye(2))}
U0 = np.diag([1., -1., -1., 1.])
IZ2 = np.diag([3., 1., -1., -3.])     # 2 I_z


def site(op, k, n):
    out = np.eye(1)
    for j in range(n):
        out = np.kron(out, op if j == k else np.eye(4))
    return out


def comm(H):
    I = np.eye(H.shape[0])
    return -1j * (np.kron(H, I) - np.kron(I, H.T))


def dis(J, r):
    I = np.eye(J.shape[0]); JdJ = J.conj().T @ J
    return r * (np.kron(J, J.conj()) - 0.5 * np.kron(JdJ, I) - 0.5 * np.kron(I, JdJ.T))


def dissipator(n, rates, j0sign=1, swap=False):
    d = 4 ** n
    D = np.zeros((d * d, d * d), dtype=complex)
    for k in range(n):
        D += dis(site(U0, k, n), j0sign * 1.5 * rates[k][0])
        for q in (1, -1, 2, -2):
            D += dis(site(U[q], k, n), 3 * rates[k][-q if swap else q])
    return D


def kmatrix(n, rates):
    d = 4 ** n
    K = np.zeros((d, d))
    for k in range(n):
        for q in (1, -1, 2, -2):
            J = site(U[q], k, n); K += 3 * rates[k][q] * (J.T @ J)
    return K


def s_map(n):
    d = 4 ** n
    Q = np.eye(1)
    for _ in range(n):
        Q = np.kron(Q, U0)
    P = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d):
            P[b * d + a, a * d + b] = 1
    return np.kron(Q, np.eye(d)) @ P


def random_h(n, rng, flipflop=False, transverse=False):
    d = 4 ** n
    H = np.zeros((d, d))
    for k in range(n):
        H += rng.randint(-9, 9) * site(IZ2, k, n) + rng.randint(-9, 9) * site(U0, k, n)
    for j in range(n):
        for k in range(j + 1, n):
            H += rng.randint(-9, 9) * site(IZ2, j, n) @ site(IZ2, k, n)
    if flipflop and n == 2:   # the equal-splitting truncation's flip-flop (IXIX + IYIY)(1 - ZZ1 ZZ2)/2, real, keeps Q
        X = np.array([[0, 1], [1, 0.]]); Y = np.array([[0, -1j], [1j, 0]])
        ixix = np.kron(np.kron(np.eye(2), X), np.kron(np.eye(2), X)); iyiy = np.kron(np.kron(np.eye(2), Y), np.kron(np.eye(2), Y))
        H = H + 2 * np.real((ixix + iyiy) @ (np.eye(16) - np.kron(U0, U0)) / 2)
    if transverse:            # a real term that does not commute with Q: X on the second bit of nucleus 0
        H = H + 3 * site(np.kron(np.eye(2), np.array([[0, 1], [1, 0.]])), 0, n)
    return H


def random_rates(n, rng):
    return [{q: 2 * rng.randint(1, 9) for q in (0, 1, -1, 2, -2)} for _ in range(n)]


def exact_zero(M):
    return np.count_nonzero(M) == 0


def part2_3():
    print("Part 2. S L S^-1 = -L + 2 L_J0 - {K, .}, K the levels' escape rates")
    rng = random.Random(7)
    for n, ff in ((1, False), (2, False), (2, True)):
        rates = random_rates(n, rng); H = random_h(n, rng, flipflop=ff)
        d = 4 ** n; S = s_map(n); Si = np.linalg.inv(S)
        assert exact_zero(Si - np.rint(Si))
        LJ0 = sum(dis(site(U0, k, n), 1.5 * rates[k][0]) for k in range(n))
        L = comm(H) + dissipator(n, rates)
        K = kmatrix(n, rates); antiK = np.kron(K, np.eye(d)) + np.kron(np.eye(d), K.T)
        tag = f"n = {n}" + (", the truncation's flip-flop" if ff else (", Ising, splittings, offsets" if n > 1 else ", splitting, offset"))
        check(f"{tag}: exact", exact_zero(S @ L @ Si + L - 2 * LJ0 + antiK))
        c = 2 * np.trace(K) / d
        check(f"{tag}, control: a number price misses", not exact_zero(S @ L @ Si + L - 2 * LJ0 + c * np.eye(d * d)))
        L1 = (L @ np.eye(d).ravel()).reshape(d, d)        # L(1), the arrows
        cc = 3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))
        check(f"{tag}: 2K = c - L(1), c = {cc}", exact_zero(2 * K - cc * np.eye(d) + L1))
    n = 1; rates = random_rates(n, rng); H = random_h(n, rng, transverse=True); S = s_map(n); Si = np.linalg.inv(S)
    L = comm(H) + dissipator(n, rates); LJ0 = dis(U0, 1.5 * rates[0][0]); K = kmatrix(n, rates)
    check("control: a transverse term breaks it", not exact_zero(S @ L @ Si + L - 2 * LJ0 + np.kron(K, np.eye(4)) + np.kron(np.eye(4), K.T)))
    print("Part 3. S L S^-1 = -L_H - D(-J0; r~)^dagger - c, the reflection of the chain at the exchanged rates")
    for n in (1, 2):
        rates = random_rates(n, rng); H = random_h(n, rng)
        d = 4 ** n; S = s_map(n); Si = np.linalg.inv(S)
        L = comm(H) + dissipator(n, rates)
        c = 3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))
        def resid(swap, dag):
            Dm = dissipator(n, rates, j0sign=-1, swap=swap)
            return S @ L @ Si + comm(H) + (Dm.conj().T if dag else Dm) + c * np.eye(d * d)
        check(f"n = {n}: exact, c = 3 sum (r+ + r-) = {c}", exact_zero(resid(True, True)))
        check(f"n = {n}, controls: the exchange alone, the adjoint alone", not exact_zero(resid(True, False)) and not exact_zero(resid(False, True)))
        # F137's S_IZ: right multiplication by Q, with a real H and with an imaginary string that commutes with Q
        Q = np.eye(1)
        for _ in range(n): Q = np.kron(Q, U0)
        SIZ = np.kron(np.eye(d), Q.T); SIZi = np.linalg.inv(SIZ)
        Xp = np.array([[0, 1], [1, 0.]]); Yp = np.array([[0, -1j], [1j, 0]])
        extra = np.kron(Xp, Yp) if n == 1 else np.kron(np.kron(np.eye(2), Xp), np.kron(np.eye(2), Yp))
        for tag, Hm in (("real H", H), ("H with the imaginary string XY", H + 3 * extra)):
            assert np.count_nonzero(Hm @ Q - Q @ Hm) == 0
            Lm = comm(Hm) + dissipator(n, rates)
            Dp = dissipator(n, rates, j0sign=-1, swap=True)
            check(f"n = {n}, S_IZ L S_IZ^-1 = -L'^dagger - c, {tag}",
                  exact_zero(SIZ @ Lm @ SIZi - comm(Hm) + Dp.conj().T + c * np.eye(d * d)))
        Lc = comm(H + 3 * extra) + dissipator(n, rates)
        check(f"n = {n}, control: with the imaginary string the transpose form misses (S needs a real H)",
              not exact_zero(S @ Lc @ Si + comm(H + 3 * extra) + dissipator(n, rates, j0sign=-1, swap=True).conj().T + c * np.eye(d * d)))
        # F137's S_XY = the spin flip m -> -m (X on every bit) composed with S_IZ: the rates come back, the offsets reverse
        Xn = np.eye(1); Yn = np.eye(1)
        for _ in range(2 * n): Xn = np.kron(Xn, Xp); Yn = np.kron(Yn, Yp)
        SXY = np.kron(Xn, Yn.T); SXYi = np.linalg.inv(SXY)
        w = [rng.randint(1, 9) for _ in range(n)]
        e2 = [rng.randint(1, 9) for _ in range(n)]          # a Z on the second bit alone, like a second-order shift
        IZb = np.kron(np.eye(2), np.diag([1., -1.]))
        def h_with(offs, shifts):
            Hh = np.zeros((d, d))
            for k in range(n): Hh += offs[k] * site(IZ2, k, n) + shifts[k] * site(IZb, k, n) + 3 * site(U0, k, n)
            for j in range(n):
                for k in range(j + 1, n): Hh += 5 * site(IZ2, j, n) @ site(IZ2, k, n)
            return Hh
        Lw = comm(h_with(w, e2)) + dissipator(n, rates)
        target = comm(h_with([-x for x in w], [-x for x in e2])) + dissipator(n, rates, j0sign=-1)   # F H F: every Z on one bit reversed
        kept = comm(h_with([-x for x in w], e2)) + dissipator(n, rates, j0sign=-1)
        check(f"n = {n}: S_XY L S_XY^-1 = -L(-J0; F H F)^dagger - c, the rates kept, every Z term on one bit reversed",
              exact_zero(SXY @ Lw @ SXYi + target.conj().T + c * np.eye(d * d)))
        check(f"n = {n}, control: with the second bit's lone Z kept it misses",
              not exact_zero(SXY @ Lw @ SXYi + kept.conj().T + c * np.eye(d * d)))
        if n == 2:   # an H that is not real: YX on the first nucleus's bits times Z on the second's first bit, even under F
            Yc = np.array([[0, -1j], [1j, 0]]); Xc = np.array([[0, 1], [1, 0.]]); Zc = np.diag([1., -1.])
            NR = 3 * np.kron(np.kron(Yc, Xc), np.kron(Zc, np.eye(2)))
            Ln = comm(h_with(w, e2) + NR) + dissipator(n, rates)
            tn = comm(h_with([-x for x in w], [-x for x in e2]) + NR) + dissipator(n, rates, j0sign=-1)
            check("n = 2, an H that is not real (3 YX ZI, even under F): S_XY L S_XY^-1 = -L(-J0; F H F)^dagger - c",
                  exact_zero(SXY @ Ln @ SXYi + tn.conj().T + c * np.eye(d * d)))


# ---------------------------------------------------------------- spectra by coherence order and bright set
def order_and_bright(n):
    twom = [3, 1, -1, -3]; zz = [1, -1, -1, 1]
    d = 4 ** n; lv = list(itertools.product(range(4), repeat=n))
    key = {}
    for a in range(d):
        for b in range(d):
            P = (sum(twom[x] for x in lv[a]) - sum(twom[x] for x in lv[b])) // 2
            B = tuple(k for k in range(n) if zz[lv[a][k]] != zz[lv[b][k]])
            key.setdefault((P, B), []).append(a * d + b)
    return key


def charpoly(M):
    Mi = sp.Matrix(M.shape[0], M.shape[1], lambda i, j: sp.Rational(int(round(2 * M[i, j].real)), 2) + sp.I * sp.Rational(int(round(2 * M[i, j].imag)), 2))
    assert np.array_equal(np.round(2 * M) / 2, M)
    return [sp.QQ_I.to_sympy(c) for c in DomainMatrix.from_Matrix(Mi).convert_to(sp.QQ_I).charpoly()]


x = sp.Symbol('x')


def reflected(coeffs, two_s):
    pc = sp.Poly([sp.conjugate(c) for c in coeffs], x)
    q = sp.Poly(sp.expand(pc.as_expr().subs(x, -x - two_s)), x)
    return sp.expand(q.as_expr() / q.LC())


def same(c1, c2):
    return sp.expand(sp.Poly(c1, x).as_expr() - sp.Poly(c2, x).as_expr()) == 0


def shifted_with_arrow(n, H, rates, P_cells, d):
    """The condition: some cell of the piece has a population bit b whose pair has unequal rates and which a Z term on two
    bits shifts (the other bit in a coherence letter)."""
    hz = np.diag(H)                                  # H diagonal (Z strings): its Z_a Z_b coefficients from the diagonal
    nb = 2 * n
    def bits(s): return [(s >> (nb - 1 - i)) & 1 for i in range(nb)]
    zs = np.array([[1 - 2 * b for b in bits(s)] for s in range(d)])
    beta = {}
    for a in range(nb):
        for b in range(a + 1, nb):
            beta[(a, b)] = np.dot(hz, zs[:, a] * zs[:, b]) / d
    for cell in P_cells:
        ka, kb = divmod(cell, d); ba, bb = bits(ka), bits(kb)
        coh = [i for i in range(nb) if ba[i] != bb[i]]
        for b in range(nb):
            if ba[b] != bb[b]:
                continue
            k, inner = divmod(b, 2)
            pair = 1 if inner else 2
            if rates[k][pair] == rates[k][-pair]:
                continue
            shift = sum(beta[tuple(sorted((a, b)))] * (1 if ba[a] == 0 else -1) for a in coh)   # c_b / 2, s_a = +1 on |0><1|
            if shift != 0:
                return True
    return False


def part4_5():
    print("Part 4. spec_{P,B} L(r) = -conj spec_{P,B} L(r~) - 2 s_B, every order and bright set")
    rng = random.Random(11)
    for n in (1, 2):
        rates = random_rates(n, rng); H = random_h(n, rng); d = 4 ** n
        L = comm(H) + dissipator(n, rates); Lt = comm(H) + dissipator(n, rates, swap=True)
        ok = True; parts = 0
        for (P, B), cells in order_and_bright(n).items():
            if P < 0:
                continue
            two_s = sp.Rational(3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
            pa = charpoly(L[np.ix_(cells, cells)]); pb = charpoly(Lt[np.ix_(cells, cells)])
            ok &= same(pa, sp.Poly(reflected(pb, two_s), x).all_coeffs()); parts += 1
        check(f"n = {n}: {parts} pieces (P >= 0; P < 0 by conjugation)", ok)
    print("Part 5. Within one order and one bright set, lambda -> -conj(lambda) - 2 s_B (the parent page's form): kept where no block holds a shifted bit with an arrow (Z strings)")
    for n, seed in ((1, 3), (1, 4), (2, 5)):
        rr = random.Random(seed)
        rates = random_rates(n, rr)
        if n == 1:
            rates[0][1], rates[0][-1] = (6, 2) if seed == 3 else (4, 4)
            rates[0][2], rates[0][-2] = (4, 4) if seed == 3 else (8, 2)
        H = random_h(n, rr); d = 4 ** n
        L = comm(H) + dissipator(n, rates); Lt = comm(H) + dissipator(n, rates, swap=True)
        agree = 0; total = 0; fails = 0
        for (P, B), cells in order_and_bright(n).items():
            if P < 0:
                continue
            two_s = sp.Rational(3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
            pa = charpoly(L[np.ix_(cells, cells)])
            pairs = same(pa, sp.Poly(reflected(pa, two_s), x).all_coeffs())
            pred = not shifted_with_arrow(n, H, rates, cells, d)
            agree += (pairs == pred); total += 1; fails += (not pairs)
        check(f"n = {n}, rates {rates}, offsets and splittings per nucleus{', Ising' if n > 1 else ''}: the condition meets the form on {agree} of {total} pieces ({fails} lose it)", agree == total and fails > 0 and (n < 2 or fails == 19))
    # one common offset: every piece of order 0 keeps the form (each block's adjoint image there carries the conjugate delta_b^2)
    rr = random.Random(9); n = 2; d = 16
    rates = random_rates(n, rr)
    H = np.zeros((d, d))
    for k in range(n): H += 4 * site(IZ2, k, n) + rr.randint(1, 9) * site(U0, k, n)
    H += rr.randint(1, 9) * site(IZ2, 0, n) @ site(IZ2, 1, n)
    L = comm(H) + dissipator(n, rates)
    zero_pieces = [(P, B, cells) for (P, B), cells in order_and_bright(n).items() if P == 0]
    held = all(same(charpoly(L[np.ix_(c_, c_)]), sp.Poly(reflected(charpoly(L[np.ix_(c_, c_)]),
               sp.Rational(3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B_)), x).all_coeffs())
               for P_, B_, c_ in zero_pieces)
    shifted = sum(shifted_with_arrow(n, H, rates, c_, d) for _, _, c_ in zero_pieces)
    check(f"n = 2, one common offset: every piece of order 0 keeps the form ({len(zero_pieces)} pieces, {shifted} holding a shifted bit with an arrow)", held and shifted > 0)
    print("Part 5b. The page's form, lambda -> -lambda - 2 s_B on each piece (S_XY): kept at any rates for H commuting with Q and every ZZ_k, even under the spin flip and keeping the order (read with splittings, Ising and the central flip-flop); with one common offset w (2 I_z) about -s_B - 2iwP")
    for n, seed in ((1, 21), (2, 22)):
        rr = random.Random(seed); d = 4 ** n
        rates = random_rates(n, rr)
        q = [rr.randint(1, 9) for _ in range(n)]; a = rr.randint(1, 9)
        for wv in (0, 5):
            H = np.zeros((d, d))
            for k in range(n): H += wv * site(IZ2, k, n) + q[k] * site(U0, k, n)
            for j in range(n):
                for k in range(j + 1, n): H += a * site(IZ2, j, n) @ site(IZ2, k, n)
            L = comm(H) + dissipator(n, rates)
            ok = True; tot = 0
            for (P, B), cells in order_and_bright(n).items():
                if P < 0: continue
                tot += 1
                two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                pexpr = sp.Poly(charpoly(L[np.ix_(cells, cells)]), x).as_expr()
                centre2 = two_s + 4 * sp.I * wv * P          # the offset wv * 2 I_z puts -2i wv P on order P: the centre -s_B - 2i wv P, twice
                ok &= sp.expand(pexpr.subs(x, -x - centre2) * (-1) ** len(cells) - pexpr) == 0
            check(f"n = {n}, {'no offset' if wv == 0 else 'one common offset'}: every piece pairs ({tot} pieces)", ok)
        if n == 2:
            # the central flip-flop between the two nuclei (|1/2, -1/2> <-> |-1/2, 1/2>): real, keeps Q, every ZZ_k, F and the
            # coherence order, so every piece stays closed and pairs about -s_B, and about -s_B - 2i w P under one common offset
            cen = np.zeros((4, 4)); cen[1, 2] = 1.     # |01><10|, the central transition of one nucleus
            FF = np.kron(cen, cen.T) + np.kron(cen.T, cen)
            for wv in (0, 3):
                H = 2 * FF
                for k in range(n): H += wv * site(IZ2, k, n) + q[k] * site(U0, k, n)
                H += a * site(IZ2, 0, n) @ site(IZ2, 1, n)
                L = comm(H) + dissipator(n, rates)
                ok = True; tot = 0; leak = 0
                for (P, B), cells in order_and_bright(n).items():
                    others = np.setdiff1d(np.arange(d * d), cells)
                    leak += int(np.count_nonzero(L[np.ix_(others, cells)]))
                    if P < 0: continue
                    tot += 1
                    two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                    pexpr = sp.Poly(charpoly(L[np.ix_(cells, cells)]), x).as_expr()
                    ok &= sp.expand(pexpr.subs(x, -x - two_s - 4 * sp.I * wv * P) * (-1) ** len(cells) - pexpr) == 0
                check(f"n = 2, the central flip-flop, {'no offset' if wv == 0 else 'one common offset'}: every piece closed (leak {leak}) and paired ({tot} pieces)", ok and leak == 0)
            # control: a lone Z on each second bit, as a second-order or dynamic frequency shift adds one, which F reverses
            H = np.zeros((d, d))
            for k in range(n): H += q[k] * site(U0, k, n) + 3 * site(np.kron(np.eye(2), np.diag([1., -1.])), k, n)
            H += a * site(IZ2, 0, n) @ site(IZ2, 1, n)
            L = comm(H) + dissipator(n, rates)
            parts = {}
            for (P, B), cells in order_and_bright(n).items(): parts.setdefault(B, []).extend(cells)
            missing = 0
            for B, cells in parts.items():
                two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                pexpr = sp.Poly(charpoly(L[np.ix_(cells, cells)]), x).as_expr()
                missing += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
            check(f"n = 2, control: with a lone Z on each second bit {missing} of {len(parts)} bright-set parts miss -s_B", missing == len(parts))
            # control 2: a three-bit Z string, odd under F though no Z term on one bit: the whole bright-set parts miss -s_B
            H3 = H - 3 * site(np.kron(np.eye(2), np.diag([1., -1.])), 0, n) - 3 * site(np.kron(np.eye(2), np.diag([1., -1.])), 1, n)
            H3 = H3 + 3 * site(np.kron(np.diag([1., -1.]), np.eye(2)), 0, n) @ site(U0, 1, n)   # the one string ZI ZZ
            L3 = comm(H3) + dissipator(n, rates)
            miss3 = 0
            for B, cells in parts.items():
                two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                pexpr = sp.Poly(charpoly(L3[np.ix_(cells, cells)]), x).as_expr()
                miss3 += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
            check(f"n = 2, control: with a three-bit Z string (ZI ZZ, odd under F) {miss3} of {len(parts)} bright-set parts miss -s_B", miss3 == len(parts))
            # offsets that differ from nucleus to nucleus, reversed by F: the bright-set parts miss -s_B
            Hw = np.zeros((d, d))
            for k in range(n): Hw += q[k] * site(U0, k, n) + (1 + 3 * k) * site(IZ2, k, n)
            Hw += a * site(IZ2, 0, n) @ site(IZ2, 1, n)
            Lw = comm(Hw) + dissipator(n, rates)
            missw = 0
            for B, cells in parts.items():
                two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                pexpr = sp.Poly(charpoly(Lw[np.ix_(cells, cells)]), x).as_expr()
                missw += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
            check(f"n = 2, offsets 1 and 4 (in 2 I_z), reversed by F: {missw} of {len(parts)} bright-set parts miss -s_B", missw == len(parts))
            # one common offset is odd under F too: at unequal rates the whole parts miss -s_B, at equal rates they pair
            def parts_missing(rts):
                Hc = np.zeros((d, d))
                for k in range(n): Hc += q[k] * site(U0, k, n) + 5 * site(IZ2, k, n)
                Hc += a * site(IZ2, 0, n) @ site(IZ2, 1, n)
                Lc = comm(Hc) + dissipator(n, rts); out = 0
                for B, cells in parts.items():
                    two_s = sp.Rational(3 * sum(rts[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rts[k][0]) for k in B)
                    pexpr = sp.Poly(charpoly(Lc[np.ix_(cells, cells)]), x).as_expr()
                    out += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
                return out
            miss_c = parts_missing(rates)
            equal = [{q_: (r[q_] if q_ == 0 else r[abs(q_)]) for q_ in r} for r in rates]
            miss_e = parts_missing(equal)
            check(f"n = 2, one common offset 5 (in 2 I_z): {miss_c} of {len(parts)} bright-set parts miss -s_B at unequal rates, {miss_e} at equal ones", miss_c == len(parts) and miss_e == 0)
            # with offsets per nucleus and a lone Z on each second bit alone, no splitting and no coupling, no bit is shifted:
            # every block's phase meets no arrow-carrying shift, and every part pairs about -s_B at unequal rates
            Ho = np.zeros((d, d))
            for k in range(n): Ho += (1 + 3 * k) * site(IZ2, k, n) + 3 * site(np.kron(np.eye(2), np.diag([1., -1.])), k, n)
            Lo = comm(Ho) + dissipator(n, rates); miss_o = 0
            for B, cells in parts.items():
                two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                pexpr = sp.Poly(charpoly(Lo[np.ix_(cells, cells)]), x).as_expr()
                miss_o += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
            check(f"n = 2, offsets per nucleus and lone Z terms alone (no shifted bit): {miss_o} of {len(parts)} bright-set parts miss -s_B", miss_o == 0)
            # a real H all of whose terms are odd under F: the transpose after S_XY carries L onto -L(-J0; H)^dagger - c,
            # every part pairs and every piece keeps the parent page's form; with terms of both kinds neither holds
            Xp_ = np.array([[0, 1], [1, 0.]]); Yp_ = np.array([[0, -1j], [1j, 0]])
            Xn_ = np.eye(1); Yn_ = np.eye(1)
            for _ in range(2 * n): Xn_ = np.kron(Xn_, Xp_); Yn_ = np.kron(Yn_, Yp_)
            Tm = np.zeros((d * d, d * d))
            for a_ in range(d):
                for b_ in range(d): Tm[b_ * d + a_, a_ * d + b_] = 1
            DS = Tm @ np.kron(Xn_, Yn_.T); DSi = np.linalg.inv(DS)
            cc = 3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))
            three = site(np.kron(np.diag([1., -1.]), np.eye(2)), 0, n) @ site(U0, 1, n)
            def read_odd(Hx):
                Lx = comm(Hx) + dissipator(n, rates); tx = comm(Hx) + dissipator(n, rates, j0sign=-1)
                ident = exact_zero(DS @ Lx @ DSi + tx.conj().T + cc * np.eye(d * d))
                pm = 0
                for B, cells in parts.items():
                    two_s = sp.Rational(cc) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                    pexpr = sp.Poly(charpoly(Lx[np.ix_(cells, cells)]), x).as_expr()
                    pm += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
                pl = 0; tot = 0; lin_off0 = 0
                for (P, B), cells in order_and_bright(n).items():
                    if P < 0: continue
                    tot += 1
                    two_s = sp.Rational(cc) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
                    pa = charpoly(Lx[np.ix_(cells, cells)])
                    pl += not same(pa, sp.Poly(reflected(pa, two_s), x).all_coeffs())
                    pexpr = sp.Poly(pa, x).as_expr()
                    if P != 0: lin_off0 += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) == 0
                return ident, pm, pl, tot, lin_off0
            Hodd = Ho + 2 * three
            ident, pm, pl, tot, lin_off0 = read_odd(Hodd)
            check(f"n = 2, a real H odd under F (offsets, lone Z terms, a three-bit Z string): the transpose after S_XY gives -L(-J0; H)^dagger - c ({ident}), {pm} of {len(parts)} parts miss -s_B, {pl} of {tot} pieces lose the parent's form, the page's form on {lin_off0} pieces off order 0",
                  ident and pm == 0 and pl == 0 and lin_off0 == 0)
            Yc_ = np.array([[0, -1j], [1j, 0]])
            Hyx = Ho + 3 * np.kron(np.kron(Yc_, Xp_), np.kron(np.diag([1., -1.]), np.eye(2)))   # F H^T F = -H, not real
            ident, pm, _, _, _ = read_odd(Hyx)
            check(f"n = 2, an H with F H^T F = -H that is not real (offsets, lone Z terms, 3 YX ZI): the transpose after S_XY gives -L(-J0; H)^dagger - c ({ident}), {pm} of {len(parts)} parts miss -s_B",
                  ident and pm == 0)
            Hxx = Ho + 9 * np.kron(np.kron(Xp_, Xp_), np.kron(np.diag([1., -1.]), np.eye(2)))   # real, not diagonal, one Z letter
            ident, pm, _, _, _ = read_odd(Hxx)
            check(f"n = 2, a real H with F H^T F = -H that is not diagonal (offsets, lone Z terms, 9 XX ZI): the transpose after S_XY gives -L(-J0; H)^dagger - c ({ident}), {pm} of {len(parts)} parts miss -s_B",
                  ident and pm == 0)
            Hmix = Hodd + sum((3 + 4 * k) * site(U0, k, n) for k in range(n)) + 2 * site(IZ2, 0, n) @ site(IZ2, 1, n)
            ident, pm, pl, tot, _ = read_odd(Hmix)
            check(f"n = 2, control, terms of both kinds (the same with splittings and an Ising coupling): the identity {ident}, {pm} of {len(parts)} parts miss -s_B, {pl} of {tot} pieces lose the parent's form",
                  (not ident) and pm > 0)
    print("Part 5c. Whole bright-set parts need no kept coherence order: with XX on one nucleus's two bits (even under F) every part pairs")
    rr = random.Random(23); n = 2; d = 16
    rates = random_rates(n, rr)
    Xb = np.array([[0, 1], [1, 0.]])
    H = 3 * site(U0, 0, n) - 2 * site(U0, 1, n) + 4 * site(IZ2, 0, n) @ site(IZ2, 1, n) + 5 * site(np.kron(Xb, Xb), 0, n)
    L = comm(H) + dissipator(n, rates)
    parts = {}
    for (P, B), cells in order_and_bright(n).items(): parts.setdefault(B, []).extend(cells)
    ok = True; leak = 0
    for B, cells in parts.items():
        two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
        pexpr = sp.Poly(charpoly(L[np.ix_(cells, cells)]), x).as_expr()
        ok &= sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) == 0
        other = [c_ for c_ in range(d * d) if c_ not in set(cells)]
        leak += np.count_nonzero(L[np.ix_(other, cells)])
    pieces_leak = 0
    for (P, B), cells in order_and_bright(n).items():
        other = [c_ for c_ in range(d * d) if c_ not in set(cells)]
        pieces_leak += np.count_nonzero(L[np.ix_(other, cells)])
    check(f"n = 2: every bright-set part closed ({leak} entries leave) and palindromic about -s_B; the pieces of one order are not ({pieces_leak} entries leave)", ok and leak == 0 and pieces_leak > 0)
    # an H that is not real, even under F: 3 YX ZI on top; every part still pairs (S_XY needs no real H)
    Yc = np.array([[0, -1j], [1j, 0]]); Zc = np.diag([1., -1.])
    Hn = H + 3 * np.kron(np.kron(Yc, Xb), np.kron(Zc, np.eye(2)))
    Ln = comm(Hn) + dissipator(n, rates); okn = True
    for B, cells in parts.items():
        two_s = sp.Rational(3 * sum(rates[k][q_] for k in range(n) for q_ in (1, -1, 2, -2))) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
        pexpr = sp.Poly(charpoly(Ln[np.ix_(cells, cells)]), x).as_expr()
        okn &= sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) == 0
    check("n = 2, with an H that is not real (3 YX ZI on top): every bright-set part palindromic about -s_B", okn)


# ---------------------------------------------------------------- the factorizations
def part6():
    print("Part 6a. Z strings: one 2 x 2 per bit in a population letter, with its arrow")
    E = {'I': np.eye(2), 'Z': np.diag([1., -1.]), '+': np.array([[0, 1], [0, 0.]]), '-': np.array([[0, 0], [1, 0.]])}
    F = {'I': np.eye(2) / 2, 'Z': np.diag([1., -1.]) / 2, '+': np.array([[0, 1], [0, 0.]]), '-': np.array([[0, 0], [1, 0.]])}
    rng = random.Random(13)
    for n, central in ((1, False), (2, False), (3, False), (2, True)):
        rates = random_rates(n, rng); H = random_h(n, rng); d = 4 ** n
        if central:   # control: the central-transition flip-flop between nuclei 0 and 1
            C = np.zeros((4, 4)); C[1, 2] = 2
            H = H + 3 * (site(C, 0, n) @ site(C.T, 1, n) + site(C.T, 0, n) @ site(C, 1, n))
        L = comm(H) + dissipator(n, rates)
        nb = 2 * n; strs = list(itertools.product('IZ+-', repeat=nb))
        def kl(cs):
            out = np.eye(1)
            for c in cs: out = np.kron(out, c)
            return out
        P = np.array([kl([E[c] for c in s]).reshape(-1) for s in strs]).T
        Pd = np.array([kl([F[c] for c in s]).conj().reshape(-1) for s in strs])
        Ll = Pd @ L @ P
        pat = lambda s: tuple('p' if c in 'IZ' else c for c in s)
        idx = {s: i for i, s in enumerate(strs)}
        leak = int(sum(1 for i, j in zip(*np.nonzero(Ll)) if pat(strs[i]) != pat(strs[j])))
        if central:
            check(f"n = {n}, control: the central flip-flop joins coherence patterns ({leak} entries)", leak > 0)
            continue
        blocks = {}
        for s in strs: blocks.setdefault(pat(s), []).append(s)
        bad = 0; pbad = 0
        for pt, sts in blocks.items():
            ref = sts[0]; pop = [b for b, ch in enumerate(pt) if ch == 'p']
            Ms = {}
            for b in pop:
                Mb = np.zeros((2, 2), dtype=complex)
                for ci, cl in enumerate('IZ'):
                    col = list(ref); col[b] = cl; col = tuple(col)
                    for ri, rl in enumerate('IZ'):
                        row = list(col); row[b] = rl; Mb[ri, ci] = Ll[idx[tuple(row)], idx[col]]
                Ms[b] = Mb
                k, inner = divmod(b, 2); q = 1 if inner else 2
                h = 3 * (rates[k][q] + rates[k][-q]); a = 3 * (rates[k][q] - rates[k][-q])
                lit_I = inner and pt[b - 1] != 'p'
                dh = (Mb[0, 0] - Mb[1, 1]) if lit_I else (Mb[1, 1] - Mb[0, 0])
                arrow = (Mb[0, 1] - Mb[1, 0]) if lit_I else (Mb[1, 0] - Mb[0, 1])
                shift = Mb[1, 0] if lit_I else Mb[0, 1]
                pbad += not (dh == -h and arrow == a and shift.real == 0)
            c0 = Ll[idx[ref], idx[ref]] - sum(Ms[b][0, 0] for b in pop)
            for col in sts:
                for row in sts:
                    diff = [b for b in range(nb) if row[b] != col[b]]
                    if not diff:
                        pred = c0 + sum(Ms[b]['IZ'.index(col[b]), 'IZ'.index(col[b])] for b in pop)
                    elif len(diff) == 1:
                        b = diff[0]; pred = Ms[b]['IZ'.index(row[b]), 'IZ'.index(col[b])]
                    else:
                        pred = 0
                    bad += Ll[idx[row], idx[col]] != pred
        check(f"n = {n}: no entry joins two patterns ({leak}), none off the Kronecker sum ({bad}), "
              f"none off the heights, arrows and conditional shifts ({pbad})", leak == 0 and bad == 0 and pbad == 0)

    print("Part 6b. One hole: c + 1 (x) R - i K (x) diag(1, -1), the full coupling's flip-flop included")
    rnd = random.Random(31)
    R7 = lambda lo, hi: sp.Rational(rnd.randint(lo, hi), 7)
    def site_s(op, k, n):
        out = sp.Matrix([[1]])
        for j in range(n):
            out = sp.kronecker_product(out, op if j == k else sp.eye(4))
        return sp.SparseMatrix(out)
    def act(H, jumps, X):
        out = -sp.I * (H * X - X * H)
        for J, r in jumps:
            out += r * (J * X * J.H - sp.Rational(1, 2) * (J.H * J * X + X * J.H * J))
        return out
    def run(n, bonds, rates):
        q = [R7(-20, 20) for _ in range(n)]; w = R7(-20, 20)
        a = {bd: R7(-15, 15) for bd in bonds}; b = {bd: R7(-15, 15) for bd in bonds}
        H = sp.SparseMatrix(4 ** n, 4 ** n, {})
        for k in range(n):
            H += w * site_s(IZ, k, n) + q[k] * site_s(IZ * IZ, k, n)
        for (j, k) in bonds:
            H += a[(j, k)] * site_s(IZ, j, n) * site_s(IZ, k, n) + b[(j, k)] * (site_s(IP, j, n) * site_s(IM, k, n) + site_s(IM, j, n) * site_s(IP, k, n))
        jumps = [(site_s(T2[m], k, n), rates[k][m]) for k in range(n) for m in T2]
        lv = list(itertools.product(range(4), repeat=n))
        cells = []
        for k in range(n):
            for which in ('bra', 'ket'):
                ket = [0] * n; bra = [3] * n
                if which == 'bra': bra[k] = 2
                else: ket[k] = 1
                cells.append((lv.index(tuple(ket)), lv.index(tuple(bra))))
        pos = {c: t for t, c in enumerate(cells)}
        B = sp.zeros(2 * n, 2 * n); leak = 0
        for t, (i, j) in enumerate(cells):
            X = sp.SparseMatrix(4 ** n, 4 ** n, {(i, j): 1})
            for (u, v), val in act(H, jumps, X).todok().items():
                val = sp.nsimplify(sp.expand(val)) if val.has(sp.sqrt(3)) or val.has(sp.sqrt(6)) else sp.expand(val)
                if val == 0: continue
                if (u, v) in pos: B[pos[(u, v)], t] += val
                else: leak += 1
        K = sp.zeros(n, n)
        for k in range(n): K[k, k] = 2 * q[k]
        for (j, k) in bonds:
            K[j, j] += sp.Rational(3, 2) * a[(j, k)]; K[k, k] += sp.Rational(3, 2) * a[(j, k)]
            K[j, k] -= 3 * b[(j, k)]; K[k, j] -= 3 * b[(j, k)]
        r0 = rates[0]
        Rm = -3 * sp.Matrix([[r0[-1], r0[1]], [r0[-1], r0[1]]])
        diff = (B - sp.kronecker_product(sp.eye(n), Rm) + sp.I * sp.kronecker_product(K, sp.diag(1, -1))).applyfunc(sp.expand)
        # C0 with each pair at the mean of its rates, read off the first nucleus, and the offset's phase on order 3n - 1
        C0 = -sp.Rational(3, 2) * sum(rates[k][m] for k in range(n) for m in (1, -1, 2, -2)) + sp.Rational(3, 2) * (r0[1] + r0[-1]) - 3 * r0[0]
        c = C0 - sp.I * (3 * n - 1) * w
        return leak, sum(1 for z in (diff - c * sp.eye(2 * n)).applyfunc(sp.expand) if z != 0)
    def rates_for(n, change=None):
        out = []
        for k in range(n):
            r = {0: sp.Rational(4, 9), 1: sp.Rational(3, 5), -1: sp.Rational(10, 11), 2: R7(1, 30), -2: R7(1, 30)}
            if change is not None and k == n - 1:
                r[change] += sp.Rational(1, 3)
            out.append(r)
        return out
    def top_cell(n, bonds, transverse=False):
        # the top cell |3/2 ... 3/2><-3/2 ... -3/2| at offsets, splittings and every rate per nucleus and direction
        w = [R7(-20, 20) for _ in range(n)]
        rates = [{m: R7(1, 30) for m in T2} for _ in range(n)]
        H = sp.SparseMatrix(4 ** n, 4 ** n, {})
        for k in range(n):
            H += w[k] * site_s(IZ, k, n) + R7(-20, 20) * site_s(IZ * IZ, k, n)
        for (j, k) in bonds:
            H += R7(-15, 15) * site_s(IZ, j, n) * site_s(IZ, k, n) + R7(-15, 15) * (site_s(IP, j, n) * site_s(IM, k, n) + site_s(IM, j, n) * site_s(IP, k, n))
        if transverse:
            H += site_s(IP + IM, 0, n)
        jumps = [(site_s(T2[m], k, n), rates[k][m]) for k in range(n) for m in T2]
        X = sp.SparseMatrix(4 ** n, 4 ** n, {(0, 4 ** n - 1): 1})
        lam = -sp.Rational(3, 2) * sum(rates[k][m] for k in range(n) for m in (1, -1, 2, -2)) - 3 * sp.I * sum(w)
        return sum(1 for z in (act(H, jumps, X) - lam * X).applyfunc(lambda v: sp.nsimplify(sp.expand(v))) if z != 0)
    for n, bonds, name in ((2, [(0, 1)], "two nuclei"), (3, [(0, 1), (1, 2), (0, 2)], "the triangle")):
        off = top_cell(n, bonds)
        check(f"{name}: the top cell is an eigenoperator at -3 sum(Jbar_1 + Jbar_2) - 3i sum w at offsets and rates per nucleus ({off} entries off)", off == 0)
        offc = top_cell(n, bonds, transverse=True)
        check(f"{name}, control: a transverse field on one nucleus ({offc} entries off)", offc > 0)
    for n, bonds, name in ((2, [(0, 1)], "two nuclei"), (3, [(0, 1), (1, 2), (0, 2)], "the triangle")):
        leak, off = run(n, bonds, rates_for(n))
        check(f"{name}: no leak ({leak}), no entry off the form ({off})", leak == 0 and off == 0)
        offs = [run(n, bonds, rates_for(n, ch))[1] for ch in (1, -1, 0)]
        check(f"{name}, controls r_+1, r_-1, J0 on the last nucleus: entries off {offs}", all(o > 0 for o in offs))


def part6c():
    print("Part 6c. Spins 1/2 at unequal loss and gain")
    rnd = random.Random(41)
    R7 = lambda lo, hi: sp.Rational(rnd.randint(lo, hi), 7)
    X = sp.Matrix([[0, 1], [1, 0]]); Y = sp.Matrix([[0, -sp.I], [sp.I, 0]]); Z = sp.diag(1, -1)
    loss = sp.Matrix([[0, 1], [0, 0]])       # |0><1|: the excited |1> decays
    gain = loss.T                             # |1><0|
    def site_q(op, k, n):
        out = sp.Matrix([[1]])
        for j in range(n):
            out = sp.kronecker_product(out, op if j == k else sp.eye(2))
        return sp.SparseMatrix(out)
    def run(n, bonds, g_dn, g_up, g_z, swap=False):
        h = R7(-20, 20); v = {bd: R7(-15, 15) for bd in bonds}; Dz = {bd: R7(-15, 15) for bd in bonds}
        D = 2 ** n
        H = sp.SparseMatrix(D, D, {})
        for k in range(n): H += h * site_q(Z, k, n)
        for (j, k) in bonds:
            H += v[(j, k)] * (site_q(X, j, n) * site_q(X, k, n) + site_q(Y, j, n) * site_q(Y, k, n)) / 2 + Dz[(j, k)] * site_q(Z, j, n) * site_q(Z, k, n)
        jumps = [(site_q(loss, k, n), g_dn) for k in range(n)] + [(site_q(gain, k, n), g_up) for k in range(n)] + [(site_q(Z, k, n), g_z) for k in range(n)]
        cells = []
        for k in range(n):        # the corner |0...0><1...1|: the hole in the bra (bra site k -> 0), the excitation in the ket (ket site k -> 1)
            bra = [1] * n; bra[k] = 0; cells.append((0, int("".join(map(str, bra)), 2)))
            ket = [0] * n; ket[k] = 1; cells.append((int("".join(map(str, ket)), 2), 2 ** n - 1))
        pos = {c: t for t, c in enumerate(cells)}
        B = sp.zeros(2 * n, 2 * n); leak = 0
        for t, (i, j) in enumerate(cells):
            Xc = sp.SparseMatrix(D, D, {(i, j): 1})
            out = -sp.I * (H * Xc - Xc * H)
            for J, r in jumps:
                out += r * (J * Xc * J.H - sp.Rational(1, 2) * (J.H * J * Xc + Xc * J.H * J))
            for (u, w), val in out.todok().items():
                val = sp.expand(val)
                if val == 0: continue
                if (u, w) in pos: B[pos[(u, w)], t] += val
                else: leak += 1
        K = sp.zeros(n, n)
        for (j, k) in bonds:
            K[j, k] -= v[(j, k)]; K[k, j] -= v[(j, k)]
            K[j, j] += 2 * Dz[(j, k)]; K[k, k] += 2 * Dz[(j, k)]
        a, b = (g_dn, g_up) if swap else (g_up, g_dn)
        R = sp.Matrix([[-a, b], [a, -b]])
        diff = (B - sp.kronecker_product(sp.eye(n), R) + sp.I * sp.kronecker_product(K, sp.diag(1, -1))).applyfunc(sp.expand)
        c = diff[0, 0]
        return leak, sum(1 for z in (diff - c * sp.eye(2 * n)).applyfunc(sp.expand) if z != 0)
    g = (sp.Rational(3, 7), sp.Rational(11, 13), sp.Rational(2, 5))
    for n, bonds, name in ((2, [(0, 1)], "two sites"), (3, [(0, 1), (1, 2), (0, 2)], "the triangle")):
        leak, off = run(n, bonds, *g)
        check(f"{name}: no leak ({leak}), no entry off the form ({off})", leak == 0 and off == 0)
        _, off2 = run(n, bonds, *g, swap=True)
        check(f"{name}, control: loss and gain the other way round, entries off {off2}", off2 > 0)


# ---------------------------------------------------------------- the 2 x 2, symbolic
def part7():
    print("Part 7. The 2 x 2")
    hI, hZ, c, a, t = sp.symbols('h_I h_Z c a t', real=True)
    for side in (0, 1):
        M = sp.Matrix([[-hI, (a if side == 0 else 0) - sp.I * c], [(a if side == 1 else 0) - sp.I * c, -hZ]])
        d2 = sp.expand(((M[0, 0] - M[1, 1]) / 2) ** 2 + M[0, 1] * M[1, 0])
        check(f"arrow on the {'upper' if side == 0 else 'lower'} side: Im delta^2 = -c a", sp.simplify(sp.im(d2) + c * a) == 0)
    rp, rm, kap = sp.symbols('r_p r_m kappa', positive=True)
    Mh = sp.Matrix([[-3 * rm - sp.I * kap, -3 * rp], [-3 * rm, -3 * rp + sp.I * kap]])
    d2h = sp.expand(((Mh[0, 0] - Mh[1, 1]) / 2) ** 2 + Mh[0, 1] * Mh[1, 0])
    check("the hole: delta^2 = (3(r+ + r-)/2)^2 - kappa^2 + 3 i kappa (r- - r+)",
          sp.expand(d2h - ((3 * (rp + rm) / 2) ** 2 - kap ** 2 + 3 * sp.I * kap * (rm - rp))) == 0)
    kz = sp.Symbol('kz')
    roots = sp.solve(sp.Eq(d2h.subs(kap, kz), 0), kz)
    moved = [s_ * 3 * sp.sqrt(rp * rm) + sp.Rational(3, 2) * sp.I * (rm - rp) for s_ in (1, -1)]
    check("its exceptional point has left the real axis: kappa = +-3 sqrt(r+ r-) + (3i/2)(r- - r+)",
          len(roots) == 2 and all(any(sp.simplify(r_ - m_) == 0 for r_ in roots) for m_ in moved))
    at = d2h.subs(kap, 3 * (rp + rm) / 2)
    check("where it was, at kappa = 3 rbar (rbar the mean), delta^2 = -9i rbar (r+ - r-) exactly",
          sp.expand(at + 9 * sp.I * (rp + rm) / 2 * (rp - rm)) == 0)
    # Foss-Feig et al.: H = (J/N) sz_j sz_k, jumps sqrt(Gud/2) s-, sqrt(Gdu/2) s+, sqrt(Gel/8) sz on each spin,
    # rho' = -i(H_eff rho - rho H_eff^dag) + 2 sum J rho J^dag; <s+_j> = 1/2 e^{-Gamma t} Phi for spins along x.
    Gud, Gdu, Gel, Jc, tt = sp.symbols('Gamma_ud Gamma_du Gamma_el J t', positive=True)
    up = sp.Matrix([1, 0]); dn = sp.Matrix([0, 1])
    sz = sp.diag(1, -1); smin = dn * up.T; spl = up * dn.T
    I2 = sp.eye(2); kr = sp.kronecker_product
    H = Jc * kr(sz, sz)
    jumps = [(kr(smin, I2), Gud), (kr(spl, I2), Gdu), (kr(sz, I2), Gel / 4), (kr(I2, smin), Gud), (kr(I2, spl), Gdu), (kr(I2, sz), Gel / 4)]
    def Lact(X):
        out = -sp.I * (H * X - X * H)
        for J, r in jumps:
            out += r * (J * X * J.H - sp.Rational(1, 2) * (J.H * J * X + X * J.H * J))
        return out
    # the coherence of spin j that <s+_j> reads, |dn><up|_j, with spin k's letters I and Z
    basis = [kr(dn * up.T, I2), kr(dn * up.T, sz)]
    Mf = sp.zeros(2, 2); closed = True
    for col, X in enumerate(basis):
        Y = sp.expand(Lact(X))
        cI = sp.expand((Y.H * basis[0]).trace() / 2).conjugate(); cZ = sp.expand((Y.H * basis[1]).trace() / 2).conjugate()
        Mf[0, col] = sp.simplify(cI); Mf[1, col] = sp.simplify(cZ)
        closed &= sp.simplify(Y - cI * basis[0] - cZ * basis[1]) == sp.zeros(4, 4)
    check("their generator closes on the coherence of j times the letters I, Z of k (a 2 x 2)", closed)
    mu = Mf.trace() / 2; dl2 = sp.expand(((Mf[0, 0] - Mf[1, 1]) / 2) ** 2 + Mf[0, 1] * Mf[1, 0])
    lam = (Gud + Gdu) / 2; gam = (Gud - Gdu) / 4; s = 2 * sp.I * gam + 2 * Jc; r = Gud * Gdu
    Gamma = (Gud + Gdu + Gel) / 2
    check("its delta^2 is r - s^2, s = 2i gamma + 2J, r = Gud Gdu", sp.expand(dl2 + (s ** 2 - r)) == 0)
    check("its centre is -Gamma - lambda and the (I, I) entry's offset is lambda",
          sp.simplify(mu + Gamma + lam) == 0 and sp.simplify(Mf[0, 0] - mu - lam) == 0)
    re01, re10 = sp.simplify(sp.re(Mf[0, 1])), sp.simplify(sp.re(Mf[1, 0]))
    one_side = (re01 == 0) != (re10 == 0)
    arrow = re10 if re01 == 0 else re01
    check(f"the arrow sits on one side ({'I -> Z' if re01 == 0 else 'Z -> I'}), carrying {arrow}, and the conditional shift is symmetric",
          one_side and sp.simplify(arrow ** 2 - (Gud - Gdu) ** 2) == 0 and sp.simplify(sp.im(Mf[0, 1]) - sp.im(Mf[1, 0])) == 0)
    # so (e^{tM})_II = e^{mu t}(cosh(dt) + (M_II - mu) sinh(dt)/d), d = i sqrt(s^2 - r): e^{-Gamma t} Phi(J, t)
    # Phi itself: the (I, I) entry of exp(t M) against e^{-Gamma t} Phi(J, t), Taylor coefficients to t^6, exactly
    W = sp.Symbol('W')                     # W = s^2 - r, Phi = e^{-lambda t}[cos(t sqrt W) + lambda t sinc(t sqrt W)]
    order = 7
    cos_s = sum((-1) ** k * W ** k * tt ** (2 * k) / sp.factorial(2 * k) for k in range(order))
    sinc_s = sum((-1) ** k * W ** k * tt ** (2 * k) / sp.factorial(2 * k + 1) for k in range(order))
    phi = sp.series(sp.exp(-(Gamma + lam) * tt) * (cos_s + lam * tt * sinc_s), tt, 0, order).removeO()
    expo = sp.eye(2); term = sp.eye(2)
    for k in range(1, order):
        term = term * Mf * tt / k; expo = expo + term
    lhs = sp.expand(expo[0, 0])
    rhs = sp.expand(phi.subs(W, sp.expand(s ** 2 - r)))
    check("Phi(J, t) e^{-Gamma t} is the (I, I) entry of exp(t M), Taylor coefficients to t^6",
          all(sp.simplify(lhs.coeff(tt, k) - rhs.coeff(tt, k)) == 0 for k in range(order)))


def part5d():
    print("Part 5d. Turns about Z on single bits widen both classes")
    n = 2; d = 16
    P1 = {'I': np.eye(2), 'X': np.array([[0, 1], [1, 0.]]), 'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.diag([1., -1.])}
    def ps(word):
        out = np.eye(1)
        for ch in word: out = np.kron(out, P1[ch])
        return out
    # on the letters: F P F = (-1)^(nY + nZ) P and F P^T F = (-1)^nZ P for every Pauli string on four bits
    F4 = ps('XXXX'); ok_f = ok_t = True
    for w in itertools.product('IXYZ', repeat=4):
        w = ''.join(w); P = ps(w); nY, nZ = w.count('Y'), w.count('Z')
        ok_f &= np.array_equal(F4 @ P @ F4, (-1) ** (nY + nZ) * P)
        ok_t &= np.array_equal(F4 @ P.T @ F4, (-1) ** nZ * P)
    check("on all 256 strings of four letters, F P F = (-1)^(nY + nZ) P and F P^T F = (-1)^nZ P", ok_f and ok_t)
    # a turn about Z on a bit multiplies every jump by a phase: diag(1, z) on the bit, |z| = 1, z = i and z = (3 + 4i)/5,
    # read exactly: B = phase A as matrices, the phase of modulus 1
    ok_ph = True
    for z in (sp.I, (3 + 4 * sp.I) / 5):
        for b in range(2):
            g = sp.diag(1, z)
            Ub = sp.kronecker_product(g if b == 0 else sp.eye(2), g if b == 1 else sp.eye(2))
            for q in (1, -1, 2, -2):
                A = sp.Matrix(U[q].astype(int)); B = sp.simplify(Ub * A * Ub.H)
                i0 = next(k for k in range(16) if A[k] != 0)
                ph = sp.simplify(B[i0] / A[i0])
                ok_ph &= sp.simplify(B - ph * A) == sp.zeros(4, 4) and sp.simplify(ph * sp.conjugate(ph)) == 1
            ok_ph &= sp.simplify(Ub * sp.Matrix(U0.astype(int)) * Ub.H - sp.Matrix(U0.astype(int))) == sp.zeros(4, 4)
    check("a turn about Z on either bit of a nucleus multiplies each of its five jumps by a phase of modulus 1 (exact, at z = i and z = (3 + 4i)/5)", ok_ph)
    rates = [{0: 4, 1: 6, -1: 2, 2: 10, -2: 4}, {0: 2, 1: 2, -1: 8, 2: 6, -2: 12}]
    cc = 3 * sum(rates[k][q] for k in range(n) for q in (1, -1, 2, -2))
    Q4 = ps('ZZZZ'); SXY = np.kron(ps('XXXX'), ps('YYYY').T)
    Tm = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d): Tm[b * d + a, a * d + b] = 1
    halves = {'no turn': 'IIII', 'the turn by pi on bit 0': 'ZIII', 'on bit 1': 'IZII', 'on bits 0 and 1': 'ZZII'}
    parts = {}
    for (P, B), cells in order_and_bright(n).items(): parts.setdefault(B, []).extend(cells)
    def read(H, transposed):
        assert all(np.array_equal(H @ M, M @ H) for M in (Q4, ps('ZZII'), ps('IIZZ')))
        Lx = comm(H) + dissipator(n, rates); tx = comm(H) + dissipator(n, rates, j0sign=-1)
        ok = {}
        for name, w in halves.items():
            V = ps(w); E = np.kron(V, V) @ SXY
            if transposed: E = Tm @ E
            ok[name] = exact_zero(E @ Lx @ np.linalg.inv(E) + tx.conj().T + cc * np.eye(d * d))
        miss = 0
        for B, cells in parts.items():
            cells = sorted(cells)
            two_s = sp.Rational(cc) + 6 * sum(sp.Rational(rates[k][0]) for k in B)
            pexpr = sp.Poly(charpoly(Lx[np.ix_(cells, cells)]), x).as_expr()
            miss += sp.expand(pexpr.subs(x, -x - two_s) * (-1) ** len(cells) - pexpr) != 0
        return ok, miss
    He = 13 * ps('ZZII') + 9 * ps('XXZI') + 6 * ps('ZIZI')
    ok, miss = read(He, False)
    check(f"13 ZZII + 9 XXZI + 6 ZIZI, every pair's two rates apart: the turn by pi on bit 0 or on bit 1, composed with S_XY, "
          f"gives -L(-J0; H)^dagger - c ({[k for k, v in ok.items() if v]}), {miss} of {len(parts)} bright-set parts miss -s_B",
          ok == {'no turn': False, 'the turn by pi on bit 0': True, 'on bit 1': True, 'on bits 0 and 1': False} and miss == 0)
    ok, miss = read(He + 5 * ps('ZIII'), False)
    check(f"control, with 5 ZIII added to the first: no turn by pi serves ({sum(ok.values())} of 4), {miss} of {len(parts)} parts miss -s_B",
          not any(ok.values()) and miss > 0)
    Ho = 5 * ps('ZIII') + 9 * ps('XXZZ') + 3 * ps('ZIZZ')
    ok, miss = read(Ho, True)
    check(f"5 ZIII + 9 XXZZ + 3 ZIZZ: the transpose after the turn by pi on bit 0 or on bit 1 composed with S_XY gives "
          f"-L(-J0; H)^dagger - c ({[k for k, v in ok.items() if v]}), {miss} of {len(parts)} bright-set parts miss -s_B",
          ok == {'no turn': False, 'the turn by pi on bit 0': True, 'on bit 1': True, 'on bits 0 and 1': False} and miss == 0)
    Hq = 3 * (ps('XXZI') - ps('YYZI')) + 5 * (ps('XXII') + ps('YYII')) + 2 * ps('ZIII')
    assert np.array_equal(Hq.imag, np.zeros((d, d)))
    Hq = Hq.real
    Uq = np.kron(np.kron(np.diag([1, 1j]), np.diag([1, -1j])), np.eye(4))     # quarter turns of opposite sense on bits 0, 1
    Lq = comm(Hq) + dissipator(n, rates); tq = comm(Hq) + dissipator(n, rates, j0sign=-1)
    Eq = Tm @ np.kron(Uq, Uq.conj()) @ SXY
    ident_q = exact_zero(Eq @ Lq @ np.linalg.inv(Eq) + tq.conj().T + cc * np.eye(d * d))
    ok_pi, miss_q = read(Hq, True)
    ok_pi_plain, _ = read(Hq, False)
    check(f"3 (XXZI - YYZI) + 5 (XXII + YYII) + 2 ZIII: the transpose after quarter turns of opposite sense on bits 0 and 1 composed "
          f"with S_XY gives -L(-J0; H)^dagger - c ({ident_q}), no turn by pi serves either element ({sum(ok_pi.values()) + sum(ok_pi_plain.values())} of 8), "
          f"{miss_q} of {len(parts)} parts miss -s_B",
          ident_q and not any(ok_pi.values()) and not any(ok_pi_plain.values()) and miss_q == 0)
    Hu = 3 * ps('ZZII') + 5 * (2 * ps('IIZI') + ps('IIIZ'))                       # a splitting on one nucleus, an offset on the other
    Iz1 = 2 * ps('ZIII') + ps('IZII'); Iz2 = 2 * ps('IIZI') + ps('IIIZ')
    ok_u, miss_u = read(Hu, False); ok_ut, _ = read(Hu, True)
    _, miss_c = read(Hu + 2 * Iz1 @ Iz2, False)
    check(f"3 ZZII + 5 (2 IIZI + IIIZ), the nuclei uncoupled: no turn by pi serves either element ({sum(ok_u.values()) + sum(ok_ut.values())} of 8), "
          f"yet {miss_u} of {len(parts)} parts miss -s_B, each nucleus pairing in a class of its own; with the Ising coupling 2 (2 I_z)(2 I_z) "
          f"added, {miss_c} of {len(parts)} miss",
          not any(ok_u.values()) and not any(ok_ut.values()) and miss_u == 0 and miss_c == len(parts))
    ok, miss = read(Ho + 2 * ps('ZZII'), True)
    check(f"control, with 2 ZZII added to the second: no turn by pi serves ({sum(ok.values())} of 4), {miss} of {len(parts)} parts miss -s_B",
          not any(ok.values()) and miss > 0)


def part8():
    print("Part 8. The sharp subspaces under the full coupling at zero splitting, two nuclei: U_m against Uhat_m, the far edge and the order +-4 differences")
    import sodium_chain_mirrors as scm
    keep = scm.check; scm.check = lambda name, ok: None      # the dictionary's own gates are that verifier's
    rational, root = scm.gate_dictionary(); scm.check = keep
    n, nq, dim = 2, 4, 16
    H3 = np.real(sum(c * scm.string(scm.place(nq, 0, w)) for w, c in root.items()))
    Hr = np.real(sum(c * scm.string(scm.place(nq, 0, w)) for w, c in rational.items()))
    Fm = scm.string('XXXX'); Qm = scm.string('ZZZZ')
    check("H3, the sqrt3 strings, is even under F and anticommutes with Q; the rational part is even under F and commutes with Q (exact)",
          np.array_equal(Fm @ H3 @ Fm, H3) and np.array_equal(Qm @ H3 @ Qm, -H3)
          and np.array_equal(Fm @ Hr @ Fm, Hr) and np.array_equal(Qm @ Hr @ Qm, Hr))
    W = sum(scm.bright(n))
    twom = [3, 1, -1, -3]
    lv = list(itertools.product(range(4), repeat=n))
    M2 = np.array([sum(twom[x] for x in s_) for s_ in lv])                       # twice the total magnetic number
    FM = {mm: np.diag((M2 == mm).astype(float)) @ Fm for mm in sorted(set(M2))}   # the flip restricted to one total M
    def pieces(w):
        Lrat = scm.lindbladian(n, rational, (0, 0, 0), q=(0,), w=(w,))[0]
        Lroot = scm.lindbladian(n, {}, (0, 0, 0), q=(0,), w=(w,), root=root, r3=1.0)[0] - scm.lindbladian(n, {}, (0, 0, 0), q=(0,), w=(w,))[0]
        return Lrat, Lroot
    Lrat0, Lroot0 = pieces(0)
    # the far edge, exactly, with every rate per nucleus and direction: L(F_M) = L^dagger(F_M) = -s0 F_M; in V for M = 0, +-2, +-3
    rr = [{0: 6, 1: 6, -1: 2, 2: 4, -2: 2}, {0: 2, 1: 2, -1: 8, 2: 10, -2: 4}]
    D = dissipator(n, rr); s0 = sp.Rational(3, 2) * sum(r[q] for r in rr for q in (1, -1, 2, -2))
    ok_l = ok_la = True; inV = {}
    for mm, P in FM.items():
        v = P.reshape(-1)
        ok_l &= np.array_equal((Lrat0 + D) @ v, -float(s0) * v) and not np.any(Lroot0 @ v)
        ok_la &= np.array_equal((Lrat0 + D).conj().T @ v, -float(s0) * v) and not np.any(Lroot0.conj().T @ v)
        inV[mm // 2] = not np.any(H3 @ P) and not np.any(P @ H3)
    check(f"rates per nucleus and direction: each F_M is an eigenoperator of L and of L^dagger at -s0 = {-s0} (exact, the rational and sqrt3 parts apart); "
          f"in V: {[k for k, x in inV.items() if x]}",
          ok_l and ok_la and sorted(k for k, x in inV.items() if x) == [-3, -2, 0, 2, 3])
    Lrat5, Lroot5 = pieces(5)                                                       # offset 5 in the builder: 20 on I_z
    ok_w = True
    for mm, P in FM.items():
        v_ = P.reshape(-1); lam = -float(s0) - 2j * (mm / 2) * 20
        ok_w &= (np.array_equal((Lrat5 + D) @ v_, lam * v_) and not np.any(Lroot5 @ v_)
                 and np.array_equal((Lrat5 + D).conj().T @ v_, np.conj(lam) * v_) and not np.any(Lroot5.conj().T @ v_))
    check("with the offset 20 on I_z: L(F_M) = (-s0 - 2iM 20) F_M and L^dagger(F_M) = (-s0 + 2iM 20) F_M for every M (exact)", ok_w)
    def hull(Lp, start, p):
        C, _ = scm.rref_mod(start, p)
        while True:
            Cn, _ = scm.rref_mod(np.vstack([C, C @ Lp % p]) % p, p)
            if Cn.shape[0] == C.shape[0]:
                return scm.null_mod(C, p, dim * dim)
            C = Cn
    TQ = np.zeros((4, 4)); TQ[0, 3] = 1; su = np.zeros((4, 4)); su[0, 1] = 1; sl = np.zeros((4, 4)); sl[2, 3] = 1
    diffs = np.column_stack([(np.kron(TQ, sat) - np.kron(sat, TQ)).reshape(-1) for sat in (su, sl)])   # order +4, E1's differences
    diffs_m = np.column_stack([(np.kron(TQ, sat) - np.kron(sat, TQ)).T.reshape(-1) for sat in (su, sl)])  # their adjoints, order -4
    # the order +-4 differences at any rates for identical nuclei: L is linear in the rates, so it is enough that every piece
    # keeps their span, each jump taken on both nuclei at once (exact: the differences have disjoint supports)
    def coeffs(Bm, y):
        return np.array([(Bm[:, j].conj() @ y) / (Bm[:, j].conj() @ Bm[:, j]) for j in range(Bm.shape[1])])
    def keeps(P_, Bm):
        y = P_ @ Bm; c_ = np.column_stack([coeffs(Bm, y[:, j]) for j in range(Bm.shape[1])])
        return np.array_equal(Bm @ c_, y), complex(np.trace(c_))
    zero5 = {0: 0, 1: 0, -1: 0, 2: 0, -2: 0}
    unit_pieces = {f"the jump pair's rate {q}" if q else "J0": dissipator(n, [{**zero5, q: 2}, {**zero5, q: 2}]) / 2
                   for q in (0, 1, -1, 2, -2)}
    unit_pieces["the coupling's rational part"] = scm.lindbladian(n, rational, (0, 0, 0), q=(0,), w=(0,))[0]
    unit_pieces["its sqrt3 part"] = scm.lindbladian(n, {}, (0, 0, 0), q=(0,), w=(0,), root=root, r3=1.0)[0]
    unit_pieces["one common offset"] = scm.lindbladian(n, {}, (0, 0, 0), q=(0,), w=(1,))[0]
    unit_pieces["an equal splitting"] = scm.lindbladian(n, {}, (0, 0, 0), q=(1,), w=(0,))[0]
    piece_ok = True; traces = {}
    for name_, P_ in unit_pieces.items():
        ok_p, tr_p = keeps(P_, diffs); ok_m, _ = keeps(P_, diffs_m)
        piece_ok &= ok_p and ok_m; traces[name_] = tr_p
    rate_tr = [traces[k] for k in unit_pieces if k.startswith("the jump pair") or k == "J0"]
    tr_rat, tr_root = traces["the coupling's rational part"], traces["its sqrt3 part"]
    check(f"identical nuclei, every piece of L keeps the order +4 differences and their order -4 adjoints ({piece_ok}), so at any rates; "
          f"the traces per unit rate {[t.real for t in rate_tr]} (each -6 = -3n, J0's -6), the coupling's {tr_rat} "
          f"and {tr_root}, an equal splitting's {traces['an equal splitting']}: at zero offset the 2 x 2's trace is -2 s1 at any rates and splitting",
          piece_ok and all(t == -6 for t in rate_tr) and tr_rat == 0 and tr_root == 0 and traces["an equal splitting"] == 0)
    def read(rates, w):
        Lrat, Lroot = pieces(w); D = dissipator(n, rates)
        s = lambda mm: sp.Rational(3, 2) * n * sum(rates[0][q] for q in (1, -1, 2, -2)) + 3 * mm * rates[0][0]
        L = Lrat + D
        # the order +4 differences: invariant, in V, their 2 x 2's trace -2 s1 (exact: integer entries)
        Mx = np.linalg.lstsq(diffs, L @ diffs, rcond=None)[0]
        diff_ok = (np.array_equal(diffs @ np.round(Mx.real) + 1j * diffs @ np.round(Mx.imag), L @ diffs) and not np.any(Lroot @ diffs)
                   and not np.any(np.kron(H3, np.eye(dim)) @ diffs) and not np.any(np.kron(np.eye(dim), H3.T) @ diffs))
        diff_tr = complex(np.trace(np.round(Mx.real) + 1j * np.round(Mx.imag)))
        # the cells of order +-5 (the one-hole block): closed under L and in V, every cell alone (exact)
        order = np.array([(M2[a_] - M2[b_]) // 2 for a_ in range(dim) for b_ in range(dim)])
        five = np.where(np.abs(order) == 5)[0]; rest = np.setdiff1d(np.arange(dim * dim), five)
        five_ok = (len(five) == 8 and not np.any(L[np.ix_(rest, five)]) and not np.any(Lroot[np.ix_(rest, five)])
                   and not np.any(np.kron(H3, np.eye(dim))[:, five]) and not np.any(np.kron(np.eye(dim), H3.T)[:, five]))
        Mm = np.linalg.lstsq(diffs_m, L @ diffs_m, rcond=None)[0]
        minus_ok = (np.array_equal(diffs_m @ np.round(Mm.real) + 1j * diffs_m @ np.round(Mm.imag), L @ diffs_m) and not np.any(Lroot @ diffs_m)
                    and not np.any(np.kron(H3, np.eye(dim)) @ diffs_m) and not np.any(np.kron(np.eye(dim), H3.T) @ diffs_m)
                    and complex(np.trace(np.round(Mm.real) + 1j * np.round(Mm.imag))) == diff_tr.conjugate())
        diff_ok = diff_ok and five_ok and minus_ok
        s0_here = sp.Rational(3, 2) * n * sum(rates[0][q] for q in (1, -1, 2, -2))
        fm_ok = w != 0 or all(np.array_equal(L @ P.reshape(-1), -float(s0_here) * P.reshape(-1)) and not np.any(Lroot @ P.reshape(-1))
                              for P in FM.values())
        out = {}
        for p in scm.PRIMES:
            r3p = next(y for y in range(p) if y * y % p == 3)
            Lp = (scm.to_mod(Lrat + D, p) + r3p * scm.to_mod(Lroot, p)) % p
            La = (scm.to_mod((Lrat + D).conj().T, p) + r3p * scm.to_mod(Lroot.conj().T, p)) % p
            H3p = scm.to_mod(H3, p)
            V = [np.kron(H3p, np.eye(dim, dtype=np.int64)) % p, np.kron(np.eye(dim, dtype=np.int64), H3p.T) % p]
            row = []
            for mm in range(n + 1):
                E, O = np.where(W == mm)[0], np.where(W != mm)[0]
                c2 = int(2 * s(mm)) % p
                start = np.vstack([np.eye(dim * dim, dtype=np.int64)[O]] + V) % p
                BU, BUa = hull(Lp, start, p), hull(La, start, p)
                BK, BKa = scm.sharp_subspace(Lp, E, O, p), scm.sharp_subspace(La, E, O, p)
                r = {'U': BU.shape[1], 'Ua': BUa.shape[1], 'K': BK.shape[1], 'Ka': BKa.shape[1]}
                if BU.shape[1]:
                    M = scm.restricted(Lp, E, BU[E], p); Ma = scm.restricted(La, E, BUa[E], p) if BUa.shape[1] else None
                    k = M.shape[0]; Ik = np.eye(k, dtype=np.int64)
                    r['cross'] = Ma is not None and Ma.shape[0] == k and all(
                        scm.det_mod(y * Ik - M, p) == scm.det_mod(((-y - c2) % p) * Ik - Ma, p) * (1 if k % 2 == 0 else p - 1) % p
                        for y in range(1, k + 2))
                if mm == 0 and BK.shape[1]:
                    MK = scm.restricted(Lp, E, BK, p)
                    r['Kscalar'] = not np.any((MK + int(s(0)) * np.eye(MK.shape[0], dtype=np.int64)) % p)
                    one = np.eye(dim, dtype=np.int64).reshape(-1)[E]
                    def holds(B):
                        return scm.rref_mod(B.T.copy(), p)[0].shape[0] == scm.rref_mod(np.vstack([B.T, one[None, :]]), p)[0].shape[0]
                    r['oneK'], r['oneKa'] = holds(BK), holds(BKa)
                row.append(r)
            out[p] = row
        return out, diff_ok, diff_tr, 2 * s(1), fm_ok
    same2 = lambda r: [dict(r), dict(r)]
    pts = {'equal rates (J0, J1, J2) = (6, 4, 2)': same2({0: 6, 1: 4, -1: 4, 2: 2, -2: 2}),
           '(J0; r+1, r-1, r+2, r-2) = (6; 6, 2, 4, 2)': same2({0: 6, 1: 6, -1: 2, 2: 4, -2: 2}),
           '(J0; r+1, r-1, r+2, r-2) = (4; 2, 8, 10, 4)': same2({0: 4, 1: 2, -1: 8, 2: 10, -2: 4})}
    for name, rates in pts.items():
        res, diff_ok, diff_tr, two_s1, fm_ok = read(rates, 0)
        a, b = res[scm.PRIMES[0]], res[scm.PRIMES[1]]
        dims = lambda key: tuple(x[key] for x in a)
        equal = name.startswith('equal')
        want_u = (5, 12, 1) if equal else (5, 12, 0)
        want_k = (10, 12, 1) if equal else (7, 12, 0)
        want_ka = (10, 12, 1) if equal else (8, 12, 0)
        check(f"{name}: dim U_m = {dims('U')}, dim Uhat_m = {dims('Ua')}, dim K_m = {dims('K')}, dim Khat_m = {dims('Ka')} over both primes "
              f"(upper bounds; the primes agree: {a == b})",
              a == b and dims('U') == want_u and dims('Ua') == want_u and dims('K') == want_k and dims('Ka') == want_ka)
        check(f"{name}: spec L|U_m = -spec L^dagger|Uhat_m - 2 s_m on every m with U_m not empty", all(x['cross'] for x in a if x['U']))
        check(f"{name}: the eight cells of order +-5 closed under L and in V, and the order +4 differences TQ sat - sat TQ and their adjoints at order -4 invariant and in V ({diff_ok}), their 2 x 2's trace {diff_tr} = -2 s1 = {-two_s1}",
              diff_ok and diff_tr == -float(two_s1))
        check(f"{name}: the identity in K_0 {a[0]['oneK']}, in Khat_0 {a[0]['oneKa']}", a[0]['oneKa'] and a[0]['oneK'] == equal)
        if not equal:
            check(f"{name}: the seven F_M eigenoperators at -s0 here ({fm_ok}) and L + s0 vanishing on K_0 ({a[0]['Kscalar']}): the seven F_M, the five of them in V and the eight with the identity "
                  f"are lower bounds that meet the dimensions read: K_0 = span F_M, U_0 = the five, Khat_0 = span(F_M, 1); the eight modes of "
                  f"order +-5 and the four differences give U_1 = K_1 = 12", a[0]['Kscalar'] and fm_ok)
    res, _, _, _, _ = read(pts['(J0; r+1, r-1, r+2, r-2) = (6; 6, 2, 4, 2)'], 5)
    fails = [not res[p][1]['cross'] for p in scm.PRIMES]
    check(f"control, offsets on (odd under F): the relation fails on U_1 (dimension {res[scm.PRIMES[0]][1]['U']}) over both primes: {all(fails)}",
          all(fails))
    res_eq, _, _, _, _ = read(pts['equal rates (J0, J1, J2) = (6, 4, 2)'], 5)
    holds_eq = [all(x['cross'] for x in res_eq[p] if x['U']) for p in scm.PRIMES]
    check(f"twin of the control, offsets on at equal rates: the relation holds on every m over both primes: {all(holds_eq)} "
          f"(the failure needs the offset and unequal rates together)", all(holds_eq))
    # at a temperature, r_+q / r_-q = t^q: the thermal state pi_m ~ t^m, diagonal and balanced by every pair, lies in K_0 at 0
    for t in (2, 3):
        rates = {0: 6, 1: 2 * t, -1: 2, 2: 2 * t * t, -2: 2}
        rr2 = same2(rates)
        Lrat, Lroot = pieces(0); D = dissipator(n, rr2)
        w1 = np.array([t ** 3, t ** 2, t, 1], dtype=float)                       # pi at m = 3/2, 1/2, -1/2, -3/2, times t^(3/2)
        pi = np.diag(np.kron(w1, w1)).reshape(-1)
        kernel = not np.any((Lrat + D) @ pi) and not np.any(Lroot @ pi)
        s0_t = sp.Rational(3, 2) * n * sum(rates[q] for q in (1, -1, 2, -2))
        fm_t = all(np.array_equal((Lrat + D) @ P.reshape(-1), -float(s0_t) * P.reshape(-1)) and not np.any(Lroot @ P.reshape(-1))
                   for P in FM.values())
        dims, pal = [], []
        for p in scm.PRIMES:
            r3p = next(y for y in range(p) if y * y % p == 3)
            Lp = (scm.to_mod(Lrat + D, p) + r3p * scm.to_mod(Lroot, p)) % p
            E, O = np.where(W == 0)[0], np.where(W != 0)[0]
            BK = scm.sharp_subspace(Lp, E, O, p)
            dims.append(BK.shape[1])
            s0 = int(sp.Rational(3, 2) * n * sum(rates[q] for q in (1, -1, 2, -2)))
            pal.append(scm.palindromic_mod(scm.restricted(Lp, E, BK, p), 2 * s0 % p, p))
        check(f"a temperature, (J0; r+1, r-1, r+2, r-2) = (6; {2 * t}, 2, {2 * t * t}, 2): the thermal state is diagonal and L carries it to 0 "
              f"(exact: {kernel}), so with the seven F_M, eigenoperators at -s0 here ({fm_t}), it bounds dim K_0 from below by 8; dim K_0 = {dims} over both primes, "
              f"so K_0 = span(F_M, the thermal state), and it is palindromic about -s0: {pal}",
              kernel and fm_t and dims == [8, 8] and pal == [False, False])


if __name__ == "__main__":
    part1(); part2_3(); part4_5(); part5d(); part6(); part6c(); part7(); part8()
    print()
    print("ALL CHECKS PASSED" if not FAILS else f"FAILED: {FAILS}")
    sys.exit(1 if FAILS else 0)
