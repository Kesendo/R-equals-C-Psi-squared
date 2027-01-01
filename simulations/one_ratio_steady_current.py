"""Exact gate for docs/proofs/PROOF_ONE_RATIO_STEADY_CURRENT.md.

The chain, in the Pauli book of the house:

    H = J * sum_l (X_l X_{l+1} + Y_l Y_{l+1}) + sum_l h_l Z_l,        dephasing  gamma_l * (Z_l rho Z_l - rho),

with one of two drives that keep a steady current:

    R  the return jump  a_1^dag a_N  at rate g  (one excitation; it is taken from site N and put back on site 1),
    B  two baths: the jump a_1^dag at rate G on site 1 (injection) and the jump a_N at rate G on site N (removal),

a_l = |0><1| = (X_l + i Y_l)/2 on site l, the excitation being the state with Z = -1.

The statement. The hop amplitude is t = 2J, the energy of an excitation on site n is eps_n = -2 h_n up to a constant,
the step of bond n is D_n = eps_n - eps_{n+1} = 2 (h_{n+1} - h_n), and its pair width is

    W_n = 2 (gamma_n + gamma_{n+1}) + the drive's share,   R: g/2 on the last bond;  B: G/2 on the first and on the last.

If D_n = tau * W_n on every bond with ONE number tau, then, at every J != 0:
    E1  the current equals the hopping value,  R: 1/(N/g + sum_n n/k_n),  B: 1/(2/G + sum_n 1/k_n),
        k_n = 8 J^2 W_n/(W_n^2 + D_n^2);
    E2  every entry of the one-body matrix at distance two or more is zero;
    E3  all neighbour entries are one number c;
    E4  c = (tau + i) * current/(4J), so Re c = tau * Im c with that sign;
    E5  p_n - p_{n+1} = current * (1 + tau^2) * W_n/(8 J^2) on every bond.

Every input is a fraction, every matrix entry a Gaussian rational, every linear system is solved by elimination over
the Gaussian rationals, and every comparison is exact: ==, !=, or an inequality between exact numbers. Floats occur
only where a number is printed. There is no tolerance in this file.

Rows (each prints PASS or FAIL; the script ends with ALL GATES PASS and exit code 0, or exit code 1):
    A  the bridge: the 2^N-dimensional Lindbladian built from Pauli matrices against the N x N equations used below,
       entry by entry, N = 3 and 4, both drives; five wrong conventions through the same door must fail. Drive R
       also with ZZ couplings (one excitation: they are site energies). In drive B with a ZZ coupling the image of
       c_b^dag c_a leaves the span of the two-point operators from three sites on (an exact rank).
    B  the strings: the neighbour entry is (XX + YY - i (XY - YX))/4 and the next one carries a Z between.
    C  the theorem, by an independent solve: both drives, N = 3 to 6, seven ratios, three couplings, rates per site
       (some of them zero), E1 to E5 with ==; at N = 2 every chain.
    D  the closed-form state put into the equations, residual == 0, N up to 24 (no solve; the algebra of the proof).
    E  what breaks it: another ratio on one bond, another |J| on one bond, one step turned, the drive's share left out
       of the end width, in six chains that are exact before the mutation. Each leaves a nonzero far entry, as part
       (a) requires, and in these chains a current != the hopping value; the ranges the page prints.
    F  what does not break it: the sign of J on one bond (a gauge), rates zero on every site.
    G  the whole chain in strings: the full 64-dimensional steady state of drive B at N = 3, read in Pauli strings.
       The strings with a Z between (the one-body matrix) vanish; those with an identity between do not on that chain.
    H  the converse of E1 fails in drive R: at N = 4 two chains off the one-ratio set, joined by a path that never
       meets it, have the exact current below and above the hopping value; at N = 3 the exact condition under
       which the current meets it off one ratio, on 40 chains, and one chain of it in literal fractions.
       It fails between two baths when the couplings differ: two exact chains. The signs in 300 random chains of
       each drive.
    I  printed formulas of other authors, typed in their own symbols, against this one at random fractions: Jacob
       et al. 2024 Eq. (30) and its exact cases, Monthus 2017 Eq. (46), Znidaric and Horvat 2013 Eq. (A5).
    J  baths that feed and drain both ends with a bias f: the bridge, the state as f times the state at full bias
       plus (1 - f)/2 on the diagonal, the net current.
    K  part (d), drive B with one coupling: the current is never below the hopping value and meets it only at one
       ratio, bonds without width included (they carry no step); the identity behind it, (W + M) y = D with M
       symmetric and positive semidefinite, exactly.
    X  the example printed on the page, against literal fractions.

Run:  python simulations/one_ratio_steady_current.py            (under a minute)
"""
from fractions import Fraction as Fr
import random
import sys

# ----------------------------------------------------------------------------------------------------------------
# Gaussian rationals as pairs (re, im) of Fractions
# ----------------------------------------------------------------------------------------------------------------
ZERO = (Fr(0), Fr(0))
ONE = (Fr(1), Fr(0))


def cadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def csub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cdiv(x, y):
    d = y[0] * y[0] + y[1] * y[1]
    return ((x[0] * y[0] + x[1] * y[1]) / d, (x[1] * y[0] - x[0] * y[1]) / d)


def cscale(s, x):
    return (s * x[0], s * x[1])


def conj(x):
    return (x[0], -x[1])


def solve(A, b):
    """Gaussian elimination over the Gaussian rationals. Raises if the matrix is singular."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != ZERO), None)
        if p is None:
            raise ArithmeticError("singular system: the steady state is not unique for these inputs")
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [cdiv(x, piv) if x != ZERO else ZERO for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != ZERO:
                f = M[r][c]
                M[r] = [csub(x, cmul(f, y)) if y != ZERO else x for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


# ----------------------------------------------------------------------------------------------------------------
# The N x N equations (the one-body matrix rho1_ab; for drive R the density matrix of the one-excitation block,
# for drive B rho1_ab = <c_b^dag c_a>)
# ----------------------------------------------------------------------------------------------------------------
def reduced_generator(N, Jb, h, gam, drive, rate, width_factor=2, hop_factor=2, energy_factor=-2, zz=None,
                      bias=Fr(1)):
    """d rho1/dt = Gmat * vec(rho1) + src, vec index a*N + b. The three factors are the house convention
    (pair width 2(gamma_a + gamma_b), hop 2J, excitation energy -2h); row A feeds other values through them.
    zz: couplings K_b of terms K_b Z_b Z_{b+1}; an excitation on site n then has the energy
    -2 h_n - 2 (K_{n-1} + K_n) up to a constant (one excitation only, so drive R only).
    bias (drive B only): each bath feeds and drains its end, site 1 fed at rate (1 + bias)/2 and drained at
    rate (1 - bias)/2, site N the other way round; bias = 1 is the drive B of the page."""
    idx = lambda a, b: a * N + b
    Gm = [[ZERO] * (N * N) for _ in range(N * N)]
    src = [ZERO] * (N * N)
    hm = [[Fr(0)] * N for _ in range(N)]
    for n in range(N):
        hm[n][n] = energy_factor * h[n]
        if zz is not None:
            hm[n][n] += -2 * ((zz[n - 1] if n > 0 else 0) + (zz[n] if n < N - 1 else 0))
    for n in range(N - 1):
        hm[n][n + 1] = hm[n + 1][n] = hop_factor * Jb[n]

    def add(r, c, v):
        Gm[r][c] = cadd(Gm[r][c], v)

    for a in range(N):
        for b in range(N):
            r = idx(a, b)
            for c in range(N):                       # -i (h rho - rho h)_ab
                if hm[a][c] != 0:
                    add(r, idx(c, b), (Fr(0), -hm[a][c]))
                if hm[c][b] != 0:
                    add(r, idx(a, c), (Fr(0), hm[c][b]))
            if a != b:
                add(r, r, (-width_factor * (gam[a] + gam[b]), Fr(0)))
            ends = (N - 1,) if drive == "R" else (0, N - 1)
            k = sum(1 for s in ends for x in (a, b) if x == s)
            if k:
                add(r, r, (-rate * k / 2, Fr(0)))
            if a == 0 and b == 0:
                if drive == "R":
                    add(r, idx(N - 1, N - 1), (rate, Fr(0)))      # the return jump puts the excitation on site 1
                else:
                    src[r] = (rate * (1 + bias) / 2, Fr(0))        # injection; the (1,1) loss -rate is in k above
            if a == N - 1 and b == N - 1 and drive == "B" and bias != 1:
                src[r] = (rate * (1 - bias) / 2, Fr(0))            # the last site is fed as well when bias < 1
    return Gm, src


def steady(N, Jb, h, gam, drive, rate, bias=Fr(1)):
    Gm, src = reduced_generator(N, Jb, h, gam, drive, rate, bias=bias)
    A = [row[:] for row in Gm]
    rhs = [cscale(-1, s) for s in src]
    if drive == "R":                                 # the equations are dependent (trace); replace one by the trace
        A[0] = [ZERO] * (N * N)
        for a in range(N):
            A[0][a * N + a] = ONE
        rhs[0] = ONE
    x = solve(A, rhs)
    return [[x[a * N + b] for b in range(N)] for a in range(N)]


def widths(N, gam, drive, rate):
    W = [2 * (gam[n] + gam[n + 1]) for n in range(N - 1)]
    W[-1] += rate / 2
    if drive == "B":
        W[0] += rate / 2
    return W


def steps(h):
    return [2 * (h[n + 1] - h[n]) for n in range(len(h) - 1)]


def fields_from_steps(D):
    h = [Fr(0)]
    for d in D:
        h.append(h[-1] + d / 2)
    return h


def bond_resistance(J, W, D):
    """1/k for one bond, k = 8 J^2 W/(W^2 + D^2); a bond with W = 0 and D = 0 has no resistance."""
    if W == 0:
        if D != 0:
            raise ArithmeticError("a bond with zero width and a step: the hopping value is not defined")
        return Fr(0)
    return (W ** 2 + D ** 2) / (8 * J ** 2 * W)


def hopping_value(N, Jb, W, D, drive, rate):
    """The classical value: bonds with rates k_n = 8 J_n^2 W_n/(W_n^2 + D_n^2) in series."""
    res = [bond_resistance(Jb[n], W[n], D[n]) for n in range(N - 1)]
    if drive == "R":
        return 1 / (N / rate + sum((n + 1) * res[n] for n in range(N - 1))), res
    return 1 / (2 / rate + sum(res)), res


def read(N, Jb, h, gam, drive, rate):
    rho = steady(N, Jb, h, gam, drive, rate)
    W = widths(N, gam, drive, rate)
    D = steps(h)
    value, res = hopping_value(N, Jb, W, D, drive, rate)
    return dict(rho=rho, W=W, D=D, value=value, res=res,
                current=rate * rho[N - 1][N - 1][0],
                far=[rho[a][b] for a in range(N) for b in range(N) if abs(a - b) >= 2],
                nn=[rho[n][n + 1] for n in range(N - 1)],
                pops=[rho[n][n] for n in range(N)])


def closed_form_state(N, J, gam, tau, drive, rate, current_factor=1):
    """The state of the theorem, written down without solving anything. current_factor != 1 is row D's control:
    the same shape with a wrong current."""
    W = widths(N, gam, drive, rate)
    D = [tau * w for w in W]
    value, res = hopping_value(N, [J] * (N - 1), W, D, drive, rate) if all(w != 0 for w in W) else (None, None)
    # with one ratio the resistances are (1 + tau^2) W_n/(8 J^2), also where W_n = 0
    res = [(1 + tau * tau) * w / (8 * J * J) for w in W]
    if drive == "R":
        cur = 1 / (N / rate + sum((n + 1) * res[n] for n in range(N - 1)))
    else:
        cur = 1 / (2 / rate + sum(res))
    cur = cur * current_factor
    p = [Fr(0)] * N
    p[N - 1] = cur / rate
    for n in range(N - 2, -1, -1):
        p[n] = p[n + 1] + cur * res[n]
    c = (tau * cur / (4 * J), cur / (4 * J))
    rho = [[ZERO] * N for _ in range(N)]
    for n in range(N):
        rho[n][n] = (p[n], Fr(0))
    for n in range(N - 1):
        rho[n][n + 1] = c
        rho[n + 1][n] = conj(c)
    return rho, cur, fields_from_steps(D)


# ----------------------------------------------------------------------------------------------------------------
# The full space: operators as sparse dictionaries {(row, col): Gaussian rational}, site 1 the leftmost factor
# ----------------------------------------------------------------------------------------------------------------
P_I = {(0, 0): ONE, (1, 1): ONE}
P_X = {(0, 1): ONE, (1, 0): ONE}
P_Y = {(0, 1): (Fr(0), Fr(-1)), (1, 0): (Fr(0), Fr(1))}
P_Z = {(0, 0): ONE, (1, 1): (Fr(-1), Fr(0))}
LOWER = {(0, 1): ONE}                                  # a = |0><1| = (X + iY)/2
RAISE = {(1, 0): ONE}                                  # a^dag


def kron(A, B, dimB):
    return {(ia * dimB + ib, ja * dimB + jb): cmul(va, vb) for (ia, ja), va in A.items() for (ib, jb), vb in B.items()}


def site_op(N, ops):
    """ops: {site (0-based): 2x2 dict}; identity elsewhere."""
    out = {(0, 0): ONE}
    dim = 1
    for l in range(N):
        out = kron(out, ops.get(l, P_I), 2)
        dim *= 2
    return out


def mmul(A, B):
    byrow = {}
    for (i, j), v in B.items():
        byrow.setdefault(i, []).append((j, v))
    out = {}
    for (i, k), va in A.items():
        for j, vb in byrow.get(k, ()):
            out[(i, j)] = cadd(out.get((i, j), ZERO), cmul(va, vb))
    return {k: v for k, v in out.items() if v != ZERO}


def madd(A, B, s=ONE):
    out = dict(A)
    for k, v in B.items():
        out[k] = cadd(out.get(k, ZERO), cmul(s, v))
    return {k: v for k, v in out.items() if v != ZERO}


def mscale(s, A):
    return {k: cmul(s, v) for k, v in A.items() if cmul(s, v) != ZERO}


def dagger(A):
    return {(j, i): conj(v) for (i, j), v in A.items()}


def mtrace(A):
    t = ZERO
    for (i, j), v in A.items():
        if i == j:
            t = cadd(t, v)
    return t


def hamiltonian(N, Jb, h, zz=None):
    H = {}
    for l in range(N - 1):
        H = madd(H, site_op(N, {l: P_X, l + 1: P_X}), (Jb[l], Fr(0)))
        H = madd(H, site_op(N, {l: P_Y, l + 1: P_Y}), (Jb[l], Fr(0)))
        if zz is not None:
            H = madd(H, site_op(N, {l: P_Z, l + 1: P_Z}), (zz[l], Fr(0)))
    for l in range(N):
        H = madd(H, site_op(N, {l: P_Z}), (h[l], Fr(0)))
    return H


def jumps(N, gam, drive, rate, bias=Fr(1)):
    """[(rate, operator)] with the dissipator rate * (L rho L^dag - {L^dag L, rho}/2). gamma (Z rho Z - rho) is the
    jump Z at rate gamma."""
    out = [(gam[l], site_op(N, {l: P_Z})) for l in range(N) if gam[l] != 0]
    if drive == "R":
        out.append((rate, site_op(N, {0: RAISE, N - 1: LOWER})))
    else:
        out.append((rate * (1 + bias) / 2, site_op(N, {0: RAISE})))
        out.append((rate * (1 + bias) / 2, site_op(N, {N - 1: LOWER})))
        if bias != 1:
            out.append((rate * (1 - bias) / 2, site_op(N, {0: LOWER})))
            out.append((rate * (1 - bias) / 2, site_op(N, {N - 1: RAISE})))
    return out


def lindblad(H, js, rho):
    """L(rho) = -i [H, rho] + sum rate (L rho L^dag - {L^dag L, rho}/2)."""
    out = mscale((Fr(0), Fr(-1)), madd(mmul(H, rho), mmul(rho, H), (Fr(-1), Fr(0))))
    for r, L in js:
        Ld = dagger(L)
        LdL = mmul(Ld, L)
        out = madd(out, mmul(mmul(L, rho), Ld), (r, Fr(0)))
        out = madd(out, mmul(LdL, rho), (-r / 2, Fr(0)))
        out = madd(out, mmul(rho, LdL), (-r / 2, Fr(0)))
    return out


def lindblad_adjoint(H, js, O):
    """L^dag(O) = +i [H, O] + sum rate (L^dag O L - {L^dag L, O}/2)."""
    out = mscale((Fr(0), Fr(1)), madd(mmul(H, O), mmul(O, H), (Fr(-1), Fr(0))))
    for r, L in js:
        Ld = dagger(L)
        LdL = mmul(Ld, L)
        out = madd(out, mmul(mmul(Ld, O), L), (r, Fr(0)))
        out = madd(out, mmul(LdL, O), (-r / 2, Fr(0)))
        out = madd(out, mmul(O, LdL), (-r / 2, Fr(0)))
    return out


def fermion(N, l):
    """Jordan-Wigner: c_l = (prod_{k<l} Z_k) a_l."""
    ops = {k: P_Z for k in range(l)}
    ops[l] = LOWER
    return site_op(N, ops)


def one_excitation_index(N, n):
    return 1 << (N - 1 - n)                            # site n in |1>, the others in |0>


# ----------------------------------------------------------------------------------------------------------------
# Rows
# ----------------------------------------------------------------------------------------------------------------
RESULTS = []


def report(name, ok, detail=""):
    RESULTS.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"   {detail}" if detail else ""))


def rounds_to(x, literal):
    """True when the exact number x, as a percentage, rounds to the printed literal (e.g. "-0.24"): an exact
    comparison of fractions, |100 x - literal| <= half a unit of the literal's last place."""
    digits = len(literal.split(".")[1]) if "." in literal else 0
    return abs(100 * x - Fr(literal)) * 2 <= Fr(1, 10 ** digits)


def rnd(rng, lo, hi, dens=(3, 7, 11, 13, 17, 19, 23)):
    """A fraction k/q in (lo, hi], q drawn from dens (the fraction may reduce, also to an integer). The bounds are
    read as exact decimals, so no float arithmetic chooses an input."""
    q = rng.choice(dens)
    return Fr(rng.randint(int(Fr(str(lo)) * q) + 1, int(Fr(str(hi)) * q)), q)


def bridge_matches(N, drive, Jb, h, gam, rate, transposed=False, zz=None, zz_in_equations=True, bias=Fr(1),
                   bias_in_equations=True, **conv):
    """True when the full Lindbladian, built from Pauli matrices, acts on the one-body quantities exactly as the
    N x N generator with the convention conv does."""
    H = hamiltonian(N, Jb, h, zz)
    js = jumps(N, gam, drive, rate, bias)
    Gm, src = reduced_generator(N, Jb, h, gam, drive, rate, zz=zz if zz_in_equations else None,
                                bias=bias if bias_in_equations else Fr(1), **conv)
    idx = lambda a, b: a * N + b
    if drive == "R":
        # Schroedinger picture on the one-excitation block: L(|a><b|) = sum Gm[(a'b'),(ab)] |a'><b'|
        for a in range(N):
            for b in range(N):
                ket, bra = (b, a) if transposed else (a, b)
                got = lindblad(H, js, {(one_excitation_index(N, ket), one_excitation_index(N, bra)): ONE})
                want = {}
                for a2 in range(N):
                    for b2 in range(N):
                        v = Gm[idx(a2, b2)][idx(a, b)]
                        if v != ZERO:
                            ket2, bra2 = (b2, a2) if transposed else (a2, b2)
                            want[(one_excitation_index(N, ket2), one_excitation_index(N, bra2))] = v
                if got != want:
                    return False
        return True
    # Heisenberg picture: L^dag(c_b^dag c_a) = sum Gm[(ab),(a'b')] c_b'^dag c_a' + src_ab * 1
    c = [fermion(N, l) for l in range(N)]
    O = [[mmul(dagger(c[a]), c[b]) if transposed else mmul(dagger(c[b]), c[a]) for b in range(N)] for a in range(N)]
    ident = site_op(N, {})
    for a in range(N):
        for b in range(N):
            got = lindblad_adjoint(H, js, O[a][b])
            want = mscale(src[idx(a, b)], ident)
            for a2 in range(N):
                for b2 in range(N):
                    v = Gm[idx(a, b)][idx(a2, b2)]
                    if v != ZERO:
                        want = madd(want, O[a2][b2], v)
            if got != want:
                return False
    return True


def rank(vectors):
    """Exact rank of a list of vectors over the Gaussian rationals."""
    rows = [v[:] for v in vectors]
    rk = 0
    for c in range(len(rows[0])):
        p = next((r for r in range(rk, len(rows)) if rows[r][c] != ZERO), None)
        if p is None:
            continue
        rows[rk], rows[p] = rows[p], rows[rk]
        piv = rows[rk][c]
        for r in range(rk + 1, len(rows)):
            if rows[r][c] != ZERO:
                f = cdiv(rows[r][c], piv)
                rows[r] = [csub(x, cmul(f, y)) if y != ZERO else x for x, y in zip(rows[r], rows[rk])]
        rk += 1
        if rk == len(rows):
            break
    return rk


def two_point_closes(N, Jb, h, gam, rate, zz):
    """Drive B: does L^dag(c_b^dag c_a) stay in the span of the c_b'^dag c_a' and the identity, for every a, b?
    No generator is assumed: this is a rank over the Gaussian rationals."""
    dim = 2 ** N
    flat = lambda op: [op.get((i, j), ZERO) for i in range(dim) for j in range(dim)]
    H = hamiltonian(N, Jb, h, zz)
    js = jumps(N, gam, "B", rate)
    c = [fermion(N, l) for l in range(N)]
    O = [mmul(dagger(c[b]), c[a]) for a in range(N) for b in range(N)]
    basis = [flat(o) for o in O] + [flat(site_op(N, {}))]
    base_rank = rank(basis)
    if base_rank != N * N + 1:
        raise ArithmeticError("the two-point operators and the identity should be independent")
    return all(rank(basis + [flat(lindblad_adjoint(H, js, o))]) == base_rank for o in O)


def row_A(rng):
    ok_all = True
    wrong = {"pair width gamma_a + gamma_b": dict(width_factor=1), "hop J": dict(hop_factor=1),
             "excitation energy -h": dict(energy_factor=-1), "excitation energy +2h": dict(energy_factor=2),
             "the one-body matrix transposed": dict(transposed=True)}
    caught = {k: True for k in wrong}
    for drive in ("R", "B"):
        for N in (3, 4):
            Jb = [rnd(rng, 0.1, 2) for _ in range(N - 1)]              # unequal couplings, fields and rates, so that
            h = [rnd(rng, -2, 2) for _ in range(N)]                    # no convention can pass by a symmetry
            gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
            rate = rnd(rng, 0.05, 0.6)
            ok_all &= bridge_matches(N, drive, Jb, h, gam, rate)
            for name, conv in wrong.items():
                caught[name] &= not bridge_matches(N, drive, Jb, h, gam, rate, **conv)
    report("A  the full Lindbladian acts on the one-body matrix as the N x N equations say (N = 3, 4, both drives)", ok_all)
    for name, c in caught.items():
        report(f"A  control, {name}: the bridge fails", c)
    ok_zz = True
    zz_needed = True
    zz_breaks_b = True
    for N in (3, 4):
        Jb = [rnd(rng, 0.1, 2) for _ in range(N - 1)]
        h = [rnd(rng, -2, 2) for _ in range(N)]
        gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
        zz = [rnd(rng, -2, 2) for _ in range(N - 1)]
        rate = rnd(rng, 0.05, 0.6)
        ok_zz &= bridge_matches(N, "R", Jb, h, gam, rate, zz=zz)
        zz_needed &= not bridge_matches(N, "R", Jb, h, gam, rate, zz=zz, zz_in_equations=False)
        zz_breaks_b &= not bridge_matches(N, "B", Jb, h, gam, rate, zz=zz)
    report("A  drive R with ZZ couplings: the same equations with the energies -2h_n - 2(K_{n-1} + K_n)", ok_zz)
    report("A  control, the ZZ terms in H and not in the energies: the bridge fails", zz_needed)
    report("A  control, drive B with ZZ couplings: the equations with the ZZ terms as site energies fail", zz_breaks_b)
    fixed = dict(N=3, Jb=[Fr(7, 13), Fr(5, 11)], h=[Fr(2, 7), Fr(-3, 11), Fr(9, 13)],
                 gam=[Fr(3, 11), Fr(2, 7), Fr(5, 13)], rate=Fr(4, 17))
    report("A  drive B, fields only: L^dag(c_b^dag c_a) stays in the span of the two-point operators and 1 (exact rank)",
           two_point_closes(zz=None, **fixed))
    report("A  drive B with a ZZ coupling, N = 3: it leaves that span, so no equations of the one-body matrix close",
           not two_point_closes(zz=[Fr(1, 3), Fr(-2, 7)], **fixed))
    report("A  drive B with a ZZ coupling, N = 2: it stays in the span (the ZZ term moves nothing there)",
           two_point_closes(N=2, Jb=[Fr(7, 13)], h=[Fr(2, 7), Fr(-3, 11)], gam=[Fr(3, 11), Fr(2, 7)], rate=Fr(4, 17),
                            zz=[Fr(1, 3)]))


def row_B():
    ok = True
    for N in (3, 4):
        c = [fermion(N, l) for l in range(N)]
        for n in range(N - 1):
            E = madd(site_op(N, {n: P_X, n + 1: P_X}), site_op(N, {n: P_Y, n + 1: P_Y}))
            B = madd(site_op(N, {n: P_X, n + 1: P_Y}), site_op(N, {n: P_Y, n + 1: P_X}), (Fr(-1), Fr(0)))
            want = mscale((Fr(1, 4), Fr(0)), madd(E, B, (Fr(0), Fr(-1))))
            ok &= mmul(dagger(c[n + 1]), c[n]) == want                 # rho1_{n,n+1} = <(E - iB)/4>
            ok &= mmul(dagger(c[n + 1]), c[n]) != mscale((Fr(1, 4), Fr(0)), madd(E, B, (Fr(0), Fr(1))))
        for n in range(N - 2):
            E3 = madd(site_op(N, {n: P_X, n + 1: P_Z, n + 2: P_X}), site_op(N, {n: P_Y, n + 1: P_Z, n + 2: P_Y}))
            B3 = madd(site_op(N, {n: P_X, n + 1: P_Z, n + 2: P_Y}), site_op(N, {n: P_Y, n + 1: P_Z, n + 2: P_X}),
                      (Fr(-1), Fr(0)))
            ok &= mmul(dagger(c[n + 2]), c[n]) == mscale((Fr(1, 4), Fr(0)), madd(E3, B3, (Fr(0), Fr(-1))))
    report("B  neighbour entry = (XX + YY - i(XY - YX))/4, next entry = (XZX + YZY - i(XZY - YZX))/4", ok)


TAUS = [Fr(0), Fr(1), Fr(-1), Fr(5, 3), Fr(-7, 4), Fr(2, 13), Fr(9, 2)]
COUPLINGS = [Fr(1, 50), Fr(7, 13), Fr(3)]


def theorem_holds(N, J, gam, tau, drive, rate, Jb=None):
    """E1 to E5 for the chain whose steps are tau times its widths; returns the list of the single checks."""
    W = widths(N, gam, drive, rate)
    D = [tau * w for w in W]
    h = fields_from_steps(D)
    r = read(N, Jb or [J] * (N - 1), h, gam, drive, rate)
    cur = r["current"]
    c = r["nn"][0]
    return [cur == r["value"],                                                                   # E1
            cur == closed_form_state(N, J, gam, tau, drive, rate)[1],                            # E1, the formula of (c)
            all(z == ZERO for z in r["far"]),                                                    # E2
            all(z == c for z in r["nn"]),                                                        # E3
            c == (tau * cur / (4 * J), cur / (4 * J)),                                           # E4, sign included
            all(p[1] == 0 for p in r["pops"]),
            all(r["pops"][n][0] - r["pops"][n + 1][0] == cur * (1 + tau * tau) * W[n] / (8 * J * J)
                for n in range(N - 1)),                                                          # E5
            cur > 0]


def row_C(rng):
    n_cases = n_ok = 0
    zero_rate_cases = 0
    for drive in ("R", "B"):
        for N in (3, 4, 5, 6):
            for tau in TAUS:
                for J in COUPLINGS:
                    gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
                    if (n_cases % 3) == 1:                             # a third of the cases: one site without light
                        gam[rng.randrange(N)] = Fr(0)
                        zero_rate_cases += 1
                    rate = rnd(rng, 0.05, 0.6)
                    checks = theorem_holds(N, J, gam, tau, drive, rate)
                    n_cases += 1
                    n_ok += all(checks)
                    if not all(checks):
                        print(f"      failed: drive {drive}, N = {N}, tau = {tau}, J = {J}: {checks}")
    report(f"C  E1 to E5 by an independent solve: {n_ok} of {n_cases} chains "
           f"(2 drives, N = 3..6, 7 ratios, 3 couplings; {zero_rate_cases} with a site at rate zero)", n_ok == n_cases)
    rng2 = random.Random(2)                                            # N = 2: every chain, whatever its step
    ok2 = True
    for drive in ("R", "B"):
        for _ in range(20):
            J, rate = rnd(rng2, 0.02, 3), rnd(rng2, 0.05, 0.9)
            gam = [rnd(rng2, 0.0, 0.9), rnd(rng2, 0.0, 0.9)]
            W = widths(2, gam, drive, rate)
            D = [rnd(rng2, -4, 4)]
            r = read(2, [J], fields_from_steps(D), gam, drive, rate)
            tau, cur = D[0] / W[0], r["current"]
            ok2 &= (cur == r["value"] and r["nn"][0] == (tau * cur / (4 * J), cur / (4 * J))
                    and r["pops"][0][0] - r["pops"][1][0] == cur * (1 + tau * tau) * W[0] / (8 * J * J))
    report("C  N = 2: (b) and (c) hold for every chain, with tau = D_1/W_1 (40 chains with any step)", ok2)


def residual_is_zero(N, J, gam, tau, drive, rate, spoil=None):
    rho, cur, h = closed_form_state(N, J, gam, tau, drive, rate, current_factor=2 if spoil == "current" else 1)
    if spoil == "far":                                                 # a state with one far entry
        rho[0][2] = (Fr(1, 97), Fr(0))
        rho[2][0] = (Fr(1, 97), Fr(0))
    if spoil == "ratio":                                               # the chain gets another ratio on bond 1
        D = steps(h)
        D[0] = D[0] + Fr(1, 5)
        h = fields_from_steps(D)
    Gm, src = reduced_generator(N, [J] * (N - 1), h, gam, drive, rate)
    vec = [rho[a][b] for a in range(N) for b in range(N)]
    if drive == "R" and sum(rho[n][n][0] for n in range(N)) != 1:      # the equations are homogeneous there
        return False
    for r_ in range(N * N):
        acc = src[r_]
        row = Gm[r_]
        for c_ in range(N * N):
            if row[c_] != ZERO and vec[c_] != ZERO:
                acc = cadd(acc, cmul(row[c_], vec[c_]))
        if acc != ZERO:
            return False
    return True


def row_D(rng):
    ok = True
    spoiled_caught = True
    count = 0
    for drive in ("R", "B"):
        for N in (3, 4, 5, 7, 10, 16, 24):
            for tau in (Fr(0), Fr(-7, 4), Fr(9, 2)):
                J = rng.choice(COUPLINGS)
                gam = [rnd(rng, 0.0, 0.9) for _ in range(N)]
                rate = rnd(rng, 0.05, 0.6)
                ok &= residual_is_zero(N, J, gam, tau, drive, rate)
                spoiled_caught &= not residual_is_zero(N, J, gam, tau, drive, rate, spoil="far")
                spoiled_caught &= not residual_is_zero(N, J, gam, tau, drive, rate, spoil="ratio")
                spoiled_caught &= not residual_is_zero(N, J, gam, tau, drive, rate, spoil="current")
                count += 1
    report(f"D  the closed-form state solves the equations, residual == 0, and in drive R has trace 1 "
           f"({count} chains, N up to 24)", ok)
    report("D  control: the same state with one far entry, on a chain with another ratio, or with twice the current, "
           "does not", spoiled_caught)


def row_E(rng):
    names = ["another ratio on bond 1", "another |J| on bond 2", "the last step turned",
             "the drive's share left out of the end width"]
    broke = {n: True for n in names}
    rel = {n: [] for n in names}
    baseline = True
    for drive in ("R", "B"):
        for N in (3, 4, 5):
            J, tau = Fr(7, 13), Fr(5, 3)
            gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
            rate = rnd(rng, 0.05, 0.6)
            W = widths(N, gam, drive, rate)
            D = [tau * w for w in W]
            r0 = read(N, [J] * (N - 1), fields_from_steps(D), gam, drive, rate)
            baseline &= r0["current"] == r0["value"] and all(z == ZERO for z in r0["far"])
            variants = {}
            D1 = D[:]
            D1[0] = D[0] * Fr(3, 2)
            variants[names[0]] = ([J] * (N - 1), D1)
            Jb = [J] * (N - 1)
            Jb[1] = J * Fr(4, 3)
            variants[names[1]] = (Jb, D)
            D3 = D[:]
            D3[-1] = -D[-1]
            variants[names[2]] = ([J] * (N - 1), D3)
            Wbare = [2 * (gam[n] + gam[n + 1]) for n in range(N - 1)]
            variants[names[3]] = ([J] * (N - 1), [tau * w for w in Wbare])
            for name, (Jv, Dv) in variants.items():
                r = read(N, Jv, fields_from_steps(Dv), gam, drive, rate)
                broke[name] &= (r["current"] != r["value"]) and any(z != ZERO for z in r["far"])
                rel[name].append(r["current"] / r["value"] - 1)
    report("E  the six chains before any mutation, through the same door: current == hopping value, no far entry",
           baseline)
    for name in names:
        report(f"E  {name}: current != hopping value and a far entry != 0, in all six chains", broke[name],
               "current/value - 1 = " + ", ".join(f"{float(x):+.1e}" for x in rel[name]))
    span = lambda name, lo, hi: rounds_to(min(rel[name]), lo) and rounds_to(max(rel[name]), hi)
    report("E  the ranges the page prints: -0.24 % to +0.14 %, -0.13 % to +1.2 %, +6 % to +14 %, -0.06 % to +0.02 %",
           span(names[0], "-0.24", "0.14") and span(names[1], "-0.13", "1.2") and span(names[2], "6", "14")
           and span(names[3], "-0.06", "0.02"))


def row_F(rng):
    ok = True
    for drive in ("R", "B"):
        for N in (4, 5):
            J, tau = Fr(7, 13), Fr(-7, 4)
            gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
            rate = rnd(rng, 0.05, 0.6)
            W = widths(N, gam, drive, rate)
            D = [tau * w for w in W]
            Jb = [J] * (N - 1)
            Jb[1] = -J                                                 # one bond with the other sign
            r = read(N, Jb, fields_from_steps(D), gam, drive, rate)
            ok &= r["current"] == r["value"] and all(z == ZERO for z in r["far"])
            ok &= all(cscale(Jb[n], r["nn"][n]) == cscale(Jb[0], r["nn"][0]) for n in range(N - 1))   # J_n c_n one number
            ok &= r["nn"][1] == cscale(-1, r["nn"][0])
    report("F  the sign of J on one bond: still exact, the neighbour entry changes sign with it", ok)
    ok = True
    for drive in ("R", "B"):
        for N in (3, 5):
            for tau in (Fr(0), Fr(5, 3)):
                checks = theorem_holds(N, Fr(7, 13), [Fr(0)] * N, tau, drive, rnd(rng, 0.05, 0.6))
                ok &= all(checks)
    report("F  no dephasing at all (rates zero on every site; only the end bonds have a width): E1 to E5 hold", ok)


def row_G(rng):
    """Drive B at N = 3 in the full 8-dimensional space: the steady state by a 64 x 64 exact solve, read in strings."""
    N = 3
    J, tau = Fr(7, 13), Fr(5, 3)
    gam = [Fr(3, 11), Fr(2, 7), Fr(5, 13)]
    rate = Fr(4, 17)
    W = widths(N, gam, "B", rate)

    def strings(D):
        h = fields_from_steps(D)
        H = hamiltonian(N, [J] * (N - 1), h)
        js = jumps(N, gam, "B", rate)
        dim = 2 ** N
        A = [[ZERO] * (dim * dim) for _ in range(dim * dim)]
        for i in range(dim):
            for j in range(dim):
                for (i2, j2), v in lindblad(H, js, {(i, j): ONE}).items():
                    A[i2 * dim + j2][i * dim + j] = v
        rhs = [ZERO] * (dim * dim)
        A[0] = [ZERO] * (dim * dim)
        for i in range(dim):
            A[0][i * dim + i] = ONE
        rhs[0] = ONE
        x = solve(A, rhs)
        rho = {(i, j): x[i * dim + j] for i in range(dim) for j in range(dim) if x[i * dim + j] != ZERO}
        ev = lambda ops_list, signs: sum(s * mtrace(mmul(rho, site_op(N, ops)))[0] for ops, s in zip(ops_list, signs))
        E = [ev([{n: P_X, n + 1: P_X}, {n: P_Y, n + 1: P_Y}], (1, 1)) for n in range(N - 1)]
        B = [ev([{n: P_X, n + 1: P_Y}, {n: P_Y, n + 1: P_X}], (1, -1)) for n in range(N - 1)]
        E3 = ev([{0: P_X, 1: P_Z, 2: P_X}, {0: P_Y, 1: P_Z, 2: P_Y}], (1, 1))
        B3 = ev([{0: P_X, 1: P_Z, 2: P_Y}, {0: P_Y, 1: P_Z, 2: P_X}], (1, -1))
        E13 = ev([{0: P_X, 2: P_X}, {0: P_Y, 2: P_Y}], (1, 1))           # the same letters with an identity between
        B13 = ev([{0: P_X, 2: P_Y}, {0: P_Y, 2: P_X}], (1, -1))
        n3 = (1 - mtrace(mmul(rho, site_op(N, {2: P_Z})))[0]) / 2        # occupation of the last site
        return E, B, E3, B3, rate * n3, h, E13, B13

    D = [tau * w for w in W]
    E, B, E3, B3, cur, h, E13, B13 = strings(D)
    value = hopping_value(N, [J] * (N - 1), W, D, "B", rate)[0]
    ok = (E3 == 0 and B3 == 0 and B[0] == B[1] and E[0] == E[1] and cur == value
          and cur == -J * B[0]                                          # the current is -J <XY - YX>
          and all(E[n] == 2 * (h[n] - h[n + 1]) / W[n] * B[n] for n in range(N - 1))
          and E[0] == -tau * B[0] and B[0] != 0)
    report("G  the full steady state (64 x 64 solve, drive B, N = 3): <XZX + YZY> = <XZY - YZX> = 0, "
           "<XX + YY> = (2(h_n - h_{n+1})/W_n) <XY - YX>, current = -J <XY - YX> = hopping value", ok)
    report("G  on that chain the strings with an identity between are not zero: <X1X3 + Y1Y3> = +0.0228 and "
           "<X1Y3 - Y1X3> = -0.0225 in the page's digits", rounds_to(E13 / 100, "0.0228") and rounds_to(B13 / 100, "-0.0225"),
           f"<X1X3 + Y1Y3> = {float(E13):+.4f}, <X1Y3 - Y1X3> = {float(B13):+.4f}")
    cur_op = lambda a, b: madd(site_op(N, {a: P_X, b: P_Y}), site_op(N, {a: P_Y, b: P_X}), (Fr(-1), Fr(0)))
    exch_op = lambda a, b: madd(site_op(N, {a: P_X, b: P_X}), site_op(N, {a: P_Y, b: P_Y}))
    block = [one_excitation_index(N, n) for n in range(N)]
    in_block = lambda A: {(i, j): A[(a, b)] for i, a in enumerate(block) for j, b in enumerate(block) if (a, b) in A}
    xzx = madd(site_op(N, {0: P_X, 1: P_Z, 2: P_X}), site_op(N, {0: P_Y, 1: P_Z, 2: P_Y}))
    xzy = madd(site_op(N, {0: P_X, 1: P_Z, 2: P_Y}), site_op(N, {0: P_Y, 1: P_Z, 2: P_X}), (Fr(-1), Fr(0)))
    report("G  in the block of one excitation the strings with an identity between are those with a Z between",
           in_block(exch_op(0, 2)) == in_block(xzx) and in_block(cur_op(0, 2)) == in_block(xzy)
           and exch_op(0, 2) != xzx and in_block(exch_op(0, 2)) != in_block(xzy))
    D1 = D[:]
    D1[0] = D[0] * Fr(3, 2)
    E, B, E3, B3, cur, h, E13, B13 = strings(D1)
    report("G  control, another ratio on bond 1: the strings with a Z between are not zero",
           (E3 != 0 or B3 != 0) and cur != hopping_value(N, [J] * (N - 1), W, D1, "B", rate)[0])


def row_H(rng):
    # Drive R, N = 4. The ratios on bonds 1 and 2 are held at 2 and 1, so no value of the third makes them one.
    N, J, rate = 4, Fr(7, 13), Fr(4, 17)
    gam = [Fr(3, 11), Fr(2, 7), Fr(5, 13), Fr(3, 19)]
    W = widths(N, gam, "R", rate)

    def excess(r3):
        D = [Fr(2) * W[0], Fr(1) * W[1], r3 * W[2]]
        r = read(N, [J] * (N - 1), fields_from_steps(D), gam, "R", rate)
        return r["current"] - r["value"], any(z != ZERO for z in r["far"])

    grid = [Fr(k, 3) for k in range(-12, 13)]
    vals = [(r3,) + excess(r3) for r3 in grid]
    neg = [v for v in vals if v[1] < 0]
    pos = [v for v in vals if v[1] > 0]
    ok = bool(neg) and bool(pos) and all(v[2] for v in vals) and all(v[1] != 0 for v in vals)
    detail = ""
    if neg and pos:
        lo, hi = None, None
        for u, v in zip(vals, vals[1:]):                               # a neighbouring pair of opposite sign
            if (u[1] < 0) != (v[1] < 0):
                lo, hi = u, v
                break
        a, b = lo[0], hi[0]
        fa = lo[1]
        for _ in range(40):                                            # exact bisection, 40 halvings
            m = (a + b) / 2
            fm = excess(m)[0]
            if (fm < 0) == (fa < 0):
                a, fa = m, fm
            else:
                b = m
        detail = (f"ratios (2, 1, r3): current - value = {float(lo[1]):+.2e} at r3 = {lo[0]}, "
                  f"{float(hi[1]):+.2e} at r3 = {hi[0]}; the crossing lies at r3 = {float(a):.9f}")
        ok &= (lo[0], hi[0]) == (Fr(-1, 3), Fr(0)) and lo[1] > 0 > hi[1]
        ok &= Fr(-391473, 10 ** 7) < a < Fr(-391472, 10 ** 7)           # the page prints -0.0391
    report("H  drive R, N = 4: off the one-ratio set the exact current lies below the hopping value at some chains "
           "and above at others, with a far entry != 0 at each", ok, detail)
    # Drive R, N = 3: an exact chain off the one-ratio set whose current is the hopping value, at two couplings.
    ok3 = True
    for Jx, want in ((Fr(1), Fr(8, 31)), (Fr(7, 13), Fr(56, 337))):
        r = read(3, [Jx, Jx], fields_from_steps([Fr(3, 2), Fr(0)]), [Fr(1, 4), Fr(1, 2), Fr(1, 4)], "R", Fr(1))
        ok3 &= r["W"] == [Fr(3, 2), Fr(2)] and r["current"] == want == r["value"] and r["far"][0] != ZERO
        if Jx == 1:
            ok3 &= r["far"][0] == (Fr(12, 713), Fr(12, 713))
    report("H  drive R, N = 3, rates (1/4, 1/2, 1/4), g = 1, steps (3/2, 0): ratios 1 and 0, current == hopping value "
           "(8/31 at J = 1, 56/337 at J = 7/13), far entry (12 + 12i)/713 at J = 1", ok3)
    # Drive R, N = 3, the whole converse: current == hopping value exactly when the two ratios are one, or
    # r1 (1 - W1/lam) = r2 (2 + W2/lam), lam = 2 (gamma_1 + gamma_3) + g/2 the rate of the one far entry.
    rng3 = random.Random(3)
    on = off = True
    n_on = 0
    for _ in range(40):
        Jx, g3 = rnd(rng3, 0.05, 2), rnd(rng3, 0.05, 0.9)
        gm = [rnd(rng3, 0.02, 0.9) for _ in range(3)]
        W3 = widths(3, gm, "R", g3)
        lam = 2 * (gm[0] + gm[2]) + g3 / 2
        r2 = rnd(rng3, -3, 3)
        if W3[0] == lam:
            continue
        r1 = r2 * (2 + W3[1] / lam) / (1 - W3[0] / lam)
        for shift, must_equal in ((Fr(0), True), (Fr(1, 7), False)):
            if r1 + shift == r2:                                       # one ratio: not the case read here
                continue
            r = read(3, [Jx, Jx], fields_from_steps([(r1 + shift) * W3[0], r2 * W3[1]]), gm, "R", g3)
            far_there = r["far"][0] != ZERO
            if must_equal:
                on &= r["current"] == r["value"] and far_there
                n_on += 1
            else:
                off &= r["current"] != r["value"] and far_there
    report(f"H  drive R, N = 3: on r1 (1 - W1/lam) = r2 (2 + W2/lam) the current == hopping value with a far entry "
           f"({n_on} chains, any J); with r1 moved by 1/7 it is not", on and off and n_on > 30)
    # the same as a sign: current - value has the sign of (r1 - r2) (r1 (lam - W1) - r2 (2 lam + W2)), zero included
    sgn = lambda x: (x > 0) - (x < 0)
    signs_agree = True
    seen = set()
    for k in range(240):
        Jx, g3 = rnd(rng3, 0.05, 2), rnd(rng3, 0.05, 0.9)
        gm = [rnd(rng3, 0.02, 0.9) for _ in range(3)]
        W3 = widths(3, gm, "R", g3)
        lam = 2 * (gm[0] + gm[2]) + g3 / 2
        r1, r2 = rnd(rng3, -3, 3), rnd(rng3, -3, 3)
        if k % 6 == 0:
            r2 = r1                                                    # one ratio
        if k % 6 == 1 and W3[0] != lam:
            r1 = r2 * (2 + W3[1] / lam) / (1 - W3[0] / lam)            # on the second factor
        r = read(3, [Jx, Jx], fields_from_steps([r1 * W3[0], r2 * W3[1]]), gm, "R", g3)
        want = sgn((r1 - r2) * (r1 * (lam - W3[0]) - r2 * (2 * lam + W3[1])))
        signs_agree &= sgn(r["current"] - r["value"]) == want
        seen.add(want)
    report("H  drive R, N = 3, one coupling: current - hopping value has the sign of "
           "(r1 - r2) (r1 (lam - W1) - r2 (2 lam + W2)) in 240 chains, the three signs all occurring",
           signs_agree and seen == {-1, 0, 1})
    # Drive B with unequal couplings: the current equals the hopping value off the set, exactly.
    ex = []
    for Jb, gam_, D_ in (([Fr(1), Fr(2)], [Fr(2), Fr(2), Fr(1)], [Fr(44, 7), Fr(-44, 7)]),      # two ratios
                         ([Fr(1), Fr(3)], [Fr(1), Fr(3), Fr(1)], [Fr(5), Fr(5)])):               # one ratio
        r = read(3, Jb, fields_from_steps(D_), gam_, "B", Fr(4))
        ex.append((r["W"], r["current"], r["current"] == r["value"], any(z != ZERO for z in r["far"])))
    report("H  drive B with unequal |J|, N = 3, G = 4: J = (1, 2), rates (2, 2, 1), steps (44/7, -44/7) and "
           "J = (1, 3), rates (1, 3, 1), steps (5, 5): current == hopping value with a far entry != 0",
           ex[0] == ([Fr(10), Fr(8)], Fr(560, 1483), True, True) and ex[1] == ([Fr(10), Fr(10)], Fr(72, 161), True, True))
    # The sign of the excess in random chains off the set, one coupling. For drive B part (d) says: never below.
    counts = {}
    far_wherever_ratios_differ = True
    for drive in ("R", "B"):
        below = above = 0
        smallest = None
        for _ in range(300):
            Nn = rng.choice((3, 4, 5))
            Jn = rnd(rng, 0.02, 2)
            gm = [rnd(rng, 0.02, 0.9) for _ in range(Nn)]
            rt = rnd(rng, 0.05, 0.9)
            Wn = widths(Nn, gm, drive, rt)
            Dn = [rnd(rng, -3, 3) * w for w in Wn]
            r = read(Nn, [Jn] * (Nn - 1), fields_from_steps(Dn), gm, drive, rt)
            e = r["current"] / r["value"] - 1
            if len({d / w for d, w in zip(Dn, Wn)}) > 1:               # the "only if" half of (a) on these chains
                far_wherever_ratios_differ &= any(z != ZERO for z in r["far"])
            else:
                far_wherever_ratios_differ = False                     # the page says all 600 have more than one ratio
            below += e < 0
            above += e > 0
            smallest = e if smallest is None or e < smallest else smallest
        counts[drive] = (below, above)
        print(f"      read: drive {drive}, 300 random chains (N = 3, 4, 5, random ratios): current below the hopping "
              f"value in {below}, above in {above}; smallest current/value - 1 = {float(smallest):+.2e}")
    report("H  300 random chains with one coupling: drive R below the hopping value in 24 and above in 276; "
           "drive B above in all 300", counts == {"R": (24, 276), "B": (0, 300)})
    report("H  all 600 have more than one ratio, and each holds a far entry", far_wherever_ratios_differ)


def row_I(rng):
    # Jacob et al. 2024 (arXiv:2407.21715v3): H = J sum(XX + YY) + sum eps_j Z_j, eps_j = -U j, dephasing jump
    # sqrt(gamma/2) Z (so gamma_house = gamma/2), baths at rate Gamma; Eq. (30) with hbar = f = 1 is the
    # magnetization current, twice the current of excitations.
    def eq30(L, J, U, gamma, Gamma):
        tail = 1 / (2 * gamma + Gamma) if L == 2 else (L - 3) / (2 * gamma) + 4 / (4 * gamma + Gamma)
        return 16 * J * J * Gamma / (16 * J * J + Gamma * (Gamma + 2 * gamma * (L - 1)) + 4 * Gamma * U * U * tail)

    ok_map = True
    for L in range(2, 13):
        for _ in range(5):
            J, U, gamma, Gamma = rnd(rng, 0.05, 2), rnd(rng, 0.05, 2), rnd(rng, 0.05, 2), rnd(rng, 0.05, 2)
            gam = [gamma / 2] * L
            h = [-U * (j + 1) for j in range(L)]                       # their fields eps_j = -U j: the steps are -2U
            W = widths(L, gam, "B", Gamma)
            ok_map &= steps(h) == [-2 * U] * (L - 1)
            ok_map &= eq30(L, J, U, gamma, Gamma) == 2 * hopping_value(L, [J] * (L - 1), W, steps(h), "B", Gamma)[0]
    report("I  Jacob et al. Eq. (30) = twice the hopping value of drive B under gamma_house = gamma/2, step -2U "
           "(L = 2..12, random fractions)", ok_map)

    J, U, gamma, Gamma = Fr(7, 13), Fr(5, 13), Fr(6, 11), Fr(2, 7)

    def their_chain(L, enlarge):
        gam = [gamma / 2] * L
        if L == 2:
            W = [2 * gamma + Gamma]
            D = [2 * U]
            rho = steady(L, [J], fields_from_steps(D), gam, "B", Gamma)
            return Gamma * rho[1][1][0], hopping_value(L, [J], W, D, "B", Gamma)[0], []
        W = widths(L, gam, "B", Gamma)
        D = [2 * U * (w / W[1] if enlarge else 1) for w in W]
        r = read(L, [J] * (L - 1), fields_from_steps(D), gam, "B", Gamma)
        return r["current"], r["value"], r["far"]

    exact_23 = all(their_chain(L, False)[0] == their_chain(L, False)[1] for L in (2, 3))
    off_45 = all(their_chain(L, False)[0] != their_chain(L, False)[1] for L in (4, 5, 6))
    dev = [their_chain(L, False)[0] / their_chain(L, False)[1] - 1 for L in (4, 5, 6)]
    report("I  their chain (one tilt, one dephasing rate): the hopping value is exact at L = 2 and 3", exact_23)
    report("I  their chain at L = 4, 5, 6: not exact", off_45,
           "current/value - 1 = " + ", ".join(f"{float(x):+.1e}" for x in dev))
    report("I  the deviations the page prints for it: +0.014 % to +0.015 %",
           rounds_to(min(dev), "0.014") and rounds_to(max(dev), "0.015"))
    fixed = all(their_chain(L, True)[0] == their_chain(L, True)[1] and all(z == ZERO for z in their_chain(L, True)[2])
                for L in (4, 5, 6))
    report("I  the same chain with its two end steps enlarged by (end width)/(inner width): exact, no far entry", fixed)

    # Monthus 2017 (arXiv:1701.05090): H = sum h_j Z_j + J_j (XX + YY), dephasing gamma_j (Z rho Z - rho): the
    # house's own convention. Eq. (46), bulk and end bonds, against k_n here.
    ok = True
    for _ in range(40):
        Jk, g1, g2, h1, h2, Gam = (rnd(rng, 0.05, 2) for _ in range(6))
        bulk = 4 * Jk * Jk * (g1 + g2) / ((g1 + g2) ** 2 + (h1 - h2) ** 2)
        end = 4 * Jk * Jk * (Gam + 4 * (g1 + g2)) / ((Gam / 2 + 2 * (g1 + g2)) ** 2 + 4 * (h1 - h2) ** 2)
        Wb, We, D = 2 * (g1 + g2), 2 * (g1 + g2) + Gam / 2, 2 * (h2 - h1)
        ok &= bulk == 1 / bond_resistance(Jk, Wb, D) and end == 1 / bond_resistance(Jk, We, D)
    report("I  Monthus Eq. (46), bulk and end bonds = k_n = 8 J^2 W_n/(W_n^2 + D_n^2)", ok)

    # Znidaric and Horvat 2013 (arXiv:1207.5952): J = 1, fields eps_j Z_j, dephasing gamma as in the house, baths of
    # their strength Gamma (four times the rate of the jump here at full driving); Eq. (A5) gives b, and the
    # magnetization current is 4b, twice the current of excitations.
    ok = True
    for L in range(4, 11):
        gamma, Gam = rnd(rng, 0.05, 2), rnd(rng, 0.05, 2)
        eps = [rnd(rng, -2, 2) for _ in range(L)]
        cterm = 2 * gamma * (Gam + 1 / Gam) + gamma / (Gam + 2 * gamma) * ((eps[0] - eps[1]) ** 2 + (eps[-2] - eps[-1]) ** 2)
        b = 2 * gamma / (cterm + 2 * gamma ** 2 * (L - 1) + sum((eps[j] - eps[j + 1]) ** 2 for j in range(1, L - 2)) / 2)
        gam = [gamma] * L
        W = widths(L, gam, "B", 4 * Gam)
        ok &= 4 * b == 2 * hopping_value(L, [Fr(1)] * (L - 1), W, steps(eps), "B", 4 * Gam)[0]
    report("I  Znidaric and Horvat Eq. (A5): 4b = twice the hopping value of drive B at bath rate 4 Gamma (L = 4..10)", ok)


def row_J(rng):
    """Baths that feed and drain both ends with a bias f (the baths of Znidaric 2010 and of Jacob et al.)."""
    ok_bridge = True
    caught = True
    for N in (3, 4):
        Jb = [rnd(rng, 0.1, 2) for _ in range(N - 1)]
        h = [rnd(rng, -2, 2) for _ in range(N)]
        gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
        rate, f = rnd(rng, 0.05, 0.6), Fr(3, 7)
        ok_bridge &= bridge_matches(N, "B", Jb, h, gam, rate, bias=f)
        caught &= not bridge_matches(N, "B", Jb, h, gam, rate, bias=f, bias_in_equations=False)
    report("J  baths with a bias f = 3/7: the full Lindbladian against the N x N equations (N = 3, 4)", ok_bridge)
    report("J  control, the bias in the Lindbladian and not in the equations: the bridge fails", caught)
    ok_lin = True
    ok_thm = True
    for N in (3, 4, 5):
        for f in (Fr(3, 7), Fr(-2, 5), Fr(0)):
            J, tau = Fr(7, 13), Fr(-7, 4)
            gam = [rnd(rng, 0.05, 0.9) for _ in range(N)]
            rate = rnd(rng, 0.05, 0.6)
            W = widths(N, gam, "B", rate)
            for D in ([tau * w for w in W], [rnd(rng, -3, 3) * w for w in W]):      # a one-ratio chain, then any chain
                h = fields_from_steps(D)
                full = steady(N, [J] * (N - 1), h, gam, "B", rate)
                part = steady(N, [J] * (N - 1), h, gam, "B", rate, bias=f)
                ok_lin &= all(part[a][b] == cadd(cscale(f, full[a][b]), ((1 - f) / 2 if a == b else Fr(0), Fr(0)))
                              for a in range(N) for b in range(N))
            h = fields_from_steps([tau * w for w in W])
            part = steady(N, [J] * (N - 1), h, gam, "B", rate, bias=f)
            eta = hopping_value(N, [J] * (N - 1), W, [tau * w for w in W], "B", rate)[0]
            net = rate * ((1 + f) / 2 - part[0][0][0])                               # fed minus drained at site 1
            ok_thm &= net == f * eta and net == rate * (part[N - 1][N - 1][0] - (1 - f) / 2)
            ok_thm &= all(part[n][n + 1] == (tau * f * eta / (4 * J), f * eta / (4 * J)) for n in range(N - 1))
            ok_thm &= all(part[a][b] == ZERO for a in range(N) for b in range(N) if abs(a - b) >= 2)
    report("J  the state at bias f is f times the state at full bias plus (1 - f)/2 times the identity "
           "(f = 3/7, -2/5, 0; one-ratio chains and others)", ok_lin)
    report("J  one ratio at bias f: net current f times the hopping value, neighbour entry (tau + i) f eta/(4J), "
           "no far entry", ok_thm)


def far_block(N, J, h, gam, G, drive_share=True, energy_sign=1):
    """The far entries above the diagonal between two baths, one coupling J: K F = -2iJ S c, with c the vector of
    neighbour entries. Returns K (complex symmetric, Hermitian part the far rates) and S (real). energy_sign = -1
    is row K's control: the energies entered with the wrong sign."""
    eps = [-2 * energy_sign * x for x in h]
    far = [(a, b) for a in range(N) for b in range(a + 2, N)]
    idx = {ab: i for i, ab in enumerate(far)}
    K = [[ZERO] * len(far) for _ in far]
    S = [[Fr(0)] * (N - 1) for _ in far]
    for (a, b), i in idx.items():
        rate_ab = 2 * (gam[a] + gam[b])
        if drive_share:
            rate_ab += (G / 2 if a == 0 else 0) + (G / 2 if b == N - 1 else 0)
        K[i][i] = (rate_ab, eps[a] - eps[b])
        for (a2, b2), sign in (((a - 1, b), 1), ((a + 1, b), 1), ((a, b - 1), -1), ((a, b + 1), -1)):
            if (a2, b2) in idx:
                K[i][idx[(a2, b2)]] = cadd(K[i][idx[(a2, b2)]], (Fr(0), 2 * J * sign))
        if b == a + 2:
            S[i][a + 1] += 1
            S[i][a] -= 1
    return K, S


def schur_Q(N, J, h, gam, G, drive_share=True, energy_sign=1):
    """Q = 4 J^2 S^T K^-1 S, an (N-1) x (N-1) complex symmetric matrix; returns (Re Q, Im Q)."""
    K, S = far_block(N, J, h, gam, G, drive_share, energy_sign)
    n = len(K)
    M = [[Fr(0)] * (N - 1) for _ in range(N - 1)]
    T = [[Fr(0)] * (N - 1) for _ in range(N - 1)]
    for c in range(N - 1):
        col = solve(K, [(S[i][c], Fr(0)) for i in range(n)])
        for r in range(N - 1):
            M[r][c] = 4 * J * J * sum(S[i][r] * col[i][0] for i in range(n))
            T[r][c] = 4 * J * J * sum(S[i][r] * col[i][1] for i in range(n))
    return M, T


def schur_M(N, J, h, gam, G, drive_share=True):
    return schur_Q(N, J, h, gam, G, drive_share)[0]


def is_psd(M):
    """Exact: a real symmetric matrix is positive semidefinite (pivots of the symmetric elimination)."""
    A = [row[:] for row in M]
    n = len(A)
    for k in range(n):
        if A[k][k] < 0:
            return False
        if A[k][k] == 0:
            if any(A[i][k] != 0 for i in range(k + 1, n)):
                return False
            continue
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n):
                A[i][j] -= f * A[k][j]
    return True


def row_K():
    """Part (d): between two baths with one coupling the current is never below the hopping value, and meets it
    only at one ratio. The identity behind it, exactly: (W + M) y = D with M symmetric and positive semidefinite."""
    rng = random.Random(4)
    ok_identity = ok_psd = ok_sum = ok_above = ok_equal = wrong_fails = ok_bonds = sign_fails = True
    n_strict = n_equal = n_zero_width = 0
    for case in range(60):
        N = rng.choice((3, 4, 5))
        J, G = rnd(rng, 0.05, 2), rnd(rng, 0.05, 0.9)
        gam = [rnd(rng, 0.0, 0.9) if case % 4 else Fr(0) for _ in range(N)]
        if case % 4 == 0:
            gam[rng.randrange(N)] = rnd(rng, 0.0, 0.9)                 # light on one site only
        W = widths(N, gam, "B", G)
        one_ratio = case % 3 == 0
        D = [Fr(-7, 4) * w for w in W] if one_ratio else [rnd(rng, -3, 3) * w for w in W]
        h = fields_from_steps(D)
        r = read(N, [J] * (N - 1), h, gam, "B", G)
        eta = r["current"]
        y = [r["nn"][k][0] * 4 * J / eta for k in range(N - 1)]
        M, T = schur_Q(N, J, h, gam, G)
        lhs = lambda Mx: [W[i] * y[i] + sum(Mx[i][j] * y[j] for j in range(N - 1)) for i in range(N - 1)]
        dp = [8 * J * J * (r["pops"][i][0] - r["pops"][i + 1][0]) / eta for i in range(N - 1)]
        imag = lambda Tx: [W[i] + D[i] * y[i] + sum(Tx[i][j] * y[j] for j in range(N - 1)) for i in range(N - 1)]
        ok_bonds &= imag(T) == dp                                      # the imaginary part of (4), bond by bond
        ok_identity &= lhs(M) == D and all(r["nn"][k][1] * 4 * J == eta for k in range(N - 1))
        ok_psd &= is_psd(M) and all(M[i][j] == M[j][i] for i in range(N - 1) for j in range(N - 1))
        ok_sum &= 8 * J * J * (r["pops"][0][0] - r["pops"][N - 1][0]) / eta == sum(W) + sum(d * v for d, v in zip(D, y))
        ratios = {d / w for d, w in zip(D, W) if w != 0}               # bonds without width carry no step here
        n_zero_width += any(w == 0 for w in W)
        if len(ratios) == 1:
            n_equal += 1
            ok_equal &= eta == r["value"] and all(sum(M[i][j] * y[j] for j in range(N - 1)) == 0 for i in range(N - 1))
            ok_equal &= len(set(y)) == 1 and all(z == ZERO for z in r["far"])
        else:
            ok_above &= eta > r["value"] and any(z != ZERO for z in r["far"])
            n_strict += 1
            # the controls cannot speak at one ratio, where S y = 0 whatever K is; off it, they must
            wrong_fails &= lhs(schur_M(N, J, h, gam, G, drive_share=False)) != D
            sign_fails &= imag(schur_Q(N, J, h, gam, G, energy_sign=-1)[1]) != dp
    report("K  drive B, one coupling: (W + M) y = D exactly, y_n = Re rho_{n,n+1} 4J/eta, M = Re(4J^2 S^T K^-1 S) "
           "(60 chains, N = 3, 4, 5, some with light on one site only)", ok_identity)
    report("K  M is symmetric and positive semidefinite (exact pivots)", ok_psd)
    report("K  8J^2 (p_1 - p_N)/eta = sum W_n + sum D_n y_n", ok_sum)
    report("K  the imaginary part of (4) on every bond: W_n + D_n y_n + (Im Q y)_n = 8J^2 (p_n - p_{n+1})/eta", ok_bonds)
    report("K  control, the energies in K with the wrong sign: that fails in every chain of more than one ratio",
           sign_fails)
    report(f"K  in all {n_strict} chains with more than one ratio the current lies strictly above the hopping value and "
           f"a far entry is there ({n_zero_width} of the 60 chains have a bond without width)",
           ok_above and n_strict > 0 and n_zero_width > 0)
    report(f"K  in the {n_equal} chains of one ratio the current is the hopping value, y is one number, M y = 0 and no "
           f"far entry is there", ok_equal and n_equal > 0)
    report("K  control, the far rates without the baths' share: the identity fails in every chain of more than one ratio",
           wrong_fails)
    report("K  control, a matrix that is not positive semidefinite is seen by the pivot test",
           not is_psd([[Fr(1), Fr(2)], [Fr(2), Fr(1)]]) and is_psd([[Fr(2), Fr(1)], [Fr(1), Fr(2)]]))


def row_X():
    """The example printed on the page, by the independent solve, against literals."""
    N, gam, tau = 4, [Fr(1, 4), Fr(1, 2), Fr(1, 4), Fr(1, 2)], Fr(1)
    ok = True
    lines = []
    for drive, J, want_W, want_h, want_cur, want_p in (
            ("R", Fr(1), [Fr(3, 2), Fr(3, 2), Fr(2)], [Fr(0), Fr(3, 4), Fr(3, 2), Fr(5, 2)], Fr(8, 53),
             [Fr(18, 53), Fr(15, 53), Fr(12, 53), Fr(8, 53)]),
            ("R", Fr(10), [Fr(3, 2), Fr(3, 2), Fr(2)], [Fr(0), Fr(3, 4), Fr(3, 2), Fr(5, 2)], Fr(800, 3221), None),
            ("B", Fr(1), [Fr(2), Fr(3, 2), Fr(2)], [Fr(0), Fr(1), Fr(7, 4), Fr(11, 4)], Fr(8, 27),
             [Fr(19, 27), Fr(5, 9), Fr(4, 9), Fr(8, 27)])):
        W = widths(N, gam, drive, Fr(1))
        h = fields_from_steps([tau * w for w in W])
        r = read(N, [J] * (N - 1), h, gam, drive, Fr(1))
        ok &= h == want_h and steps(h) == W                            # tau = 1: the steps are the widths
        ok &= W == want_W and r["current"] == want_cur and r["current"] == r["value"]
        ok &= r["nn"][0] == (want_cur / (4 * J), want_cur / (4 * J)) and all(z == ZERO for z in r["far"])
        if want_p is not None:
            ok &= [p[0] for p in r["pops"]] == want_p
        lines.append(f"drive {drive}, J = {J}: fields h = ({', '.join(str(x) for x in h)}), widths "
                     f"({', '.join(str(x) for x in W)}), current {r['current']}, populations "
                     f"({', '.join(str(p[0]) for p in r['pops'])}), neighbour entry ({r['nn'][0][0]}) + ({r['nn'][0][1]}) i")
    report("X  the example of the page: rates (1/4, 1/2, 1/4, 1/2), drive rate 1, ratio 1", ok)
    for line in lines:
        print("      " + line)


def main():
    rng = random.Random(2027)
    row_A(rng)
    row_B()
    row_C(rng)
    row_D(rng)
    row_E(rng)
    row_F(rng)
    row_G(rng)
    row_H(rng)
    row_I(rng)
    row_J(rng)
    row_K()
    row_X()
    if all(RESULTS):
        print(f"\nALL GATES PASS ({len(RESULTS)} rows)")
        return 0
    print(f"\n{RESULTS.count(False)} of {len(RESULTS)} rows FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
