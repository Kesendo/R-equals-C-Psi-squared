"""Samach et al.'s Fig. 8 against the printed generators: what the figure plots and which readings it decides.

The paper's delta(t), its Eq. (19), is the diamond norm of the difference of the channels e^{L t} of its two fits;
its Fig. 8 is captioned and labelled with it, and the run below shows that, read with the printed numbers, the figure
plots half of that norm, at 161 durations. The markers are read off the figure's SVG file into
simulations/results/measured_generator/samach_2021_fig8.json (the --extract mode below, standard library only).
Every number about Fig. 8 on experiments/verification/THE_MEASURED_GENERATOR.md is printed here, the count of tokens printed
with other than three decimals by measured_generator_samach.py.

The diamond norm: Watrous' semidefinite program for a difference of two channels,
    (1/2) ||Phi||_dia = max Re Tr(J W)  over  0 <= W <= 1_out (x) rho,  rho a density matrix on the input,
J the Choi matrix sum_ij Phi(E_ij) (x) E_ij (output factor first). A certified value is held between a lower bound
from an explicit input state, the purification of the optimal rho, and an upper bound from a feasible point of the
dual (Z >= J, Z >= 0, 2 ||Tr_out Z||_inf). The route is first held to three closed forms. A generator with the
exchange entry one-sided does not preserve Hermiticity; for it the run uses Watrous' general program on the
unsymmetrized Choi matrix, first held to two closed forms for such maps. Needs cvxpy with the Clarabel solver.
Conventions as in measured_generator_samach.py: basis |AB>, sigma_minus = |0><1|, H in rad/us, a channel acting on
rho.reshape(-1).

Run (about 70 minutes):    python simulations/measured_generator_samach_fig8.py
Re-derive the markers:     python -I simulations/measured_generator_samach_fig8.py --extract <Sfig_Diamond_v3.svg>
"""
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG = HERE / "results" / "measured_generator" / "samach_2021_fig8.json"
WITHIN = HERE / "results" / "measured_generator" / "samach_2021_fig8_witness_pair.json"
URL = "https://arxiv.org/html/2105.02338v5/Sfig_Diamond_v3.svg"


def extract(svg_path):
    """Fig. 8's markers off its SVG, standard library only (the file is outside data: parse, never run)."""
    raw = open(svg_path, "rb").read()
    s = raw.decode("utf-8")
    num = r"(-?\d*\.?\d+)"
    paths = re.findall(r'<path transform="matrix\(1,0,0,-1,' + num + "," + num + r'\)"([^>]*?) d="([^"]*)"', s)

    def coords(d):
        v = [float(x) for x in re.findall(r"-?\d*\.?\d+", d[1:])]
        return v[0::2], v[1::2]

    centres = []
    for e, f, attrs, d in paths:
        if d.startswith("M0 0C") and "stroke" not in attrs:
            xs, ys = coords(d)
            if abs(max(xs) - min(xs) - 2.6) < 0.01 and abs(max(ys) - min(ys) - 2.6) < 0.01:   # the markers, not glyphs
                centres.append((float(e) + (min(xs) + max(xs)) / 2, float(f) - (min(ys) + max(ys)) / 2))
    xt = sorted((float(e), d) for e, f, attrs, d in paths if re.fullmatch(r"M0 0V[\d.]+Z", d) and "stroke" not in attrs)
    yt = sorted(((float(f), d) for e, f, attrs, d in paths if re.fullmatch(r"M0 0H[\d.]+Z", d) and "stroke" not in attrs),
                reverse=True)
    xmaj = [e for e, d in xt if d == "M0 0V1.82Z"]
    xmin = [e for e, d in xt if d != "M0 0V1.82Z"]
    assert len(xmaj) == 5 and len(xmin) == 4 and len(yt) == 9, (len(xmaj), len(xmin), len(yt))
    # labels by glyph shape: a "1" beside the middle major y tick, a "2" beside the top one, a "4" under the middle x tick
    one = "M0 0H.837V2.891L-.073 2.709V3.176L.832 3.358H1.346V0H2.183V-.432H0Z"
    four = "M0 0-1.294-2.022H0V0M-.135 .447H.509V-2.022H1.05V-2.449H.509V-3.343H0V-2.449H-1.71V-1.955Z"
    g1 = [float(f) for e, f, a, d in paths if d == one]
    g2 = [float(f) for e, f, a, d in paths if d.startswith("M0 0H1.788V-.432H-.619V0C") and float(e) < 25]
    g4 = [float(e) for e, f, a, d in paths if d == four]
    ymaj = [f for f, d in yt if d == "M0 0H1.819Z"]
    assert len(ymaj) == 3 and abs(g1[0] - ymaj[1]) < 3 and abs(g2[0] - ymaj[2]) < 3 and abs(g4[0] - xmaj[2]) < 3

    def line(pairs):
        n = len(pairs)
        mx, my = sum(p for p, _ in pairs) / n, sum(v for _, v in pairs) / n
        a = sum((p - mx) * (v - my) for p, v in pairs) / sum((p - mx) ** 2 for p, _ in pairs)
        return a, my - a * mx, max(abs(a * p + my - a * mx - v) for p, v in pairs)

    ax, bx, rx = line([(e, 20.0 * k) for k, e in enumerate(xmaj)] + [(e, 10.0 + 20.0 * k) for k, e in enumerate(xmin)])
    ay, by, ry = line([(f, 0.025 * k) for k, (f, _) in enumerate(yt)])
    pts = sorted((round(ax * x + bx, 5), round(ay * y + by, 6)) for x, y in centres)
    print(f"{len(pts)} markers; t from {pts[0][0]} to {pts[-1][0]} us; largest tick residual {rx:.1e} us and {ry:.1e}")
    return {"source": "Samach et al., arXiv:2105.02338v5 (HTML version), Fig. 8, the file Sfig_Diamond_v3.svg",
            "url": URL, "sha256": hashlib.sha256(raw).hexdigest(),
            "read": "markers: the 161 filled circles of radius 1.3 pt, each at the centre of its path's bounding box; "
                    "axes: least squares through the nine x ticks (0 to 80 us in steps of 10) and the nine y ticks "
                    "(0 to 0.2 in steps of 0.025), the labels checked by glyph shape",
            "calibration": {"us_per_pt": ax, "us_offset": bx, "value_per_pt": ay, "value_offset": by,
                            "largest_tick_residual_us": rx, "largest_tick_residual_value": ry},
            "points": [list(p) for p in pts]}


def main():
    import warnings

    import cvxpy as cp
    import numpy as np
    from fractions import Fraction
    from scipy.linalg import expm, null_space

    warnings.filterwarnings("ignore")
    sys.path.insert(0, str(HERE))
    import measured_generator_samach as msg
    from framework.lindblad import lindbladian_general

    d = 4
    fig = json.load(open(FIG, encoding="utf-8"))
    pts = np.array(fig["points"])
    T, F = pts[:, 0], pts[:, 1]
    print(f"Fig. 8: {len(T)} markers ({fig['source']}, sha256 {fig['sha256'][:12]}...), read with an axis"
          f" calibration whose largest residual is {fig['calibration']['largest_tick_residual_value']:.1e} in value")
    steps = np.round(np.diff(T), 3)
    switch = T[int(np.argmax(steps > steps[0] + 1e-3))]
    print(f"   from t = {T[0]:.1f} us every {steps[0]:.1f} us to {switch:.1f} us, then every"
          f" {steps[-1]:.1f} us to {T[-1]:.1f} us")

    # ---- the diamond norm, certified ----
    def choi(E):
        J = np.zeros((d * d, d * d), dtype=complex)
        for i in range(d):
            for j in range(d):
                Eij = np.zeros((d, d), dtype=complex)
                Eij[i, j] = 1
                J += np.kron((E @ Eij.reshape(-1)).reshape(d, d), Eij)
        return (J + J.conj().T) / 2

    def trace_norm(M):
        return float(np.sum(np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2))))

    def tr_out(M):
        return np.einsum("aiaj->ij", M.reshape(d, d, d, d))

    def psd_sqrt(M):
        w, U = np.linalg.eigh((M + M.conj().T) / 2)
        return (U * np.sqrt(np.clip(w, 0, None))) @ U.conj().T

    Jp = cp.Parameter((d * d, d * d), hermitian=True)
    W = cp.Variable((d * d, d * d), hermitian=True)
    rho = cp.Variable((d, d), hermitian=True)
    primal = cp.Problem(cp.Maximize(cp.real(cp.trace(Jp @ W))),
                        [W >> 0, cp.kron(np.eye(d), rho) - W >> 0, rho >> 0, cp.real(cp.trace(rho)) == 1])
    Zv = cp.Variable((d * d, d * d), hermitian=True)
    tv = cp.Variable()
    dual = cp.Problem(cp.Minimize(tv), [Zv >> 0, Zv - Jp >> 0, tv * np.eye(d) - cp.partial_trace(Zv, [d, d], axis=0) >> 0])

    def diamond(J, certify=False):
        """The full norm ||Phi||_dia; certified: (lower, upper) bounds, else the solver's value twice."""
        Jp.value = J
        primal.solve(solver=cp.CLARABEL)
        if not certify:
            return 2 * primal.value
        lo = 0.0
        for s in (rho.value, rho.value.T):
            w, U = np.linalg.eigh((s + s.conj().T) / 2)
            w = np.clip(w, 0, None)
            A = np.kron(np.eye(d), psd_sqrt((U * (w / w.sum())) @ U.conj().T))
            lo = max(lo, trace_norm(A @ J @ A))
        dual.solve(solver=cp.CLARABEL)
        Z = (Zv.value + Zv.value.conj().T) / 2
        Z = Z + max(0.0, -np.linalg.eigvalsh(Z - J).min()) * np.eye(d * d)
        Z = Z + max(0.0, -np.linalg.eigvalsh(Z).min()) * np.eye(d * d)
        return lo, 2 * float(np.linalg.eigvalsh(tr_out(Z)).max())

    def channel(apply):
        E = np.zeros((d * d, d * d), dtype=complex)
        for k in range(d * d):
            e = np.zeros(d * d, dtype=complex)
            e[k] = 1
            E[:, k] = apply(e.reshape(d, d)).reshape(-1)
        return E

    print("\n== the route against closed forms (full norm)")
    rng = np.random.default_rng(7)

    def state(k):
        G = rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))
        r = G @ G.conj().T
        return r / np.trace(r).real

    s0, s1 = state(2), state(3)
    cases = [("two replacement channels, ||s0 - s1||_1", channel(lambda X: np.trace(X) * s0) - channel(lambda X: np.trace(X) * s1),
              trace_norm(s0 - s1)),
             ("Werner-Holevo pair at d = 4 (4/(d+1) = 0.8 without an ancilla)",
              channel(lambda X: (np.trace(X) * np.eye(d) + X.T) / (d + 1)) - channel(lambda X: (np.trace(X) * np.eye(d) - X.T) / (d - 1)),
              2.0)]
    V = np.diag([1, 1, 1, np.exp(1j)])
    cases.append(("1 against diag(1, 1, 1, e^i), 2 sin(1/2)", channel(lambda X: X) - channel(lambda X: V @ X @ V.conj().T),
                  2 * np.sin(0.5)))
    for name, E, exp_ in cases:
        lo, hi = diamond(choi(E), certify=True)
        assert lo - 1e-7 <= exp_ <= hi + 1e-7 and hi - lo < 1e-6, (name, lo, hi, exp_)
        print(f"   {name}: certified [{lo:.9f}, {hi:.9f}], closed form {exp_:.9f}")

    # ---- the readings ----
    data = json.load(open(msg.DATA, encoding="utf-8"))
    ff, rf = data["free_fit"], data["restricted_fit"]
    A12 = msg.as_complex(msg.exact(ff["H_eq12"]))
    H33 = msg.as_complex(msg.exact(rf["H_eq33"]))
    jumps = [msg.as_complex(msg.exact(J)) for J in ff["jumps_eq29_to_32"]]
    g_free = np.array([float(Fraction(r)) for r in ff["rates"]])
    g_res = np.array([float(Fraction(r)) for r in rf["rates"]])
    bad = [(i, j) for i in range(4) for j in range(i + 1, 4) if abs(A12[i, j] - A12[j, i].conj()) > 1e-12]
    upper, lower = A12.copy(), A12.copy()
    for i, j in bad:
        upper[j, i] = upper[i, j].conj()
        lower[i, j] = lower[j, i].conj()
    hfree = {"Hermitian part": (A12 + A12.conj().T) / 2, "upper entry kept": upper, "lower entry kept": lower}
    I2, Zp, SM, SP = msg.I2, msg.Z, msg.SM, msg.SP
    ops = [np.kron(Zp, I2), np.kron(I2, Zp), np.kron(SM, I2), np.kron(I2, SM), np.kron(SP, I2), np.kron(I2, SP)]
    norms = {"two-qubit normalized": [O / np.sqrt(np.trace(O @ O.conj().T).real) for O in ops],
             "one-qubit normalized": [ops[0] / np.sqrt(2), ops[1] / np.sqrt(2)] + ops[2:],
             "bare": ops}

    def gens(H=None, exch=True, norm="two-qubit normalized", rate_u=1.0, h_u=1.0):
        Hf = (hfree["Hermitian part"] if H is None else H).copy()
        if not exch:
            Hf[1, 2] = Hf[2, 1] = 0
        Lf = lindbladian_general(h_u * Hf, [np.sqrt(rate_u * g) * J for g, J in zip(g_free, jumps)])
        Lr = lindbladian_general(h_u * H33, [np.sqrt(rate_u * g) * O for g, O in zip(g_res, norms[norm])])
        return Lf, Lr

    def fitc(f, v):
        c = float(f @ v / (v @ v))
        return c, float(np.sqrt(np.mean((f - c * v) ** 2)))

    idx = list(range(0, 101, 4)) + list(range(104, 161, 4))
    ts, fs = T[idx], F[idx]
    print(f"\n== every combination of readings, at {len(idx)} marker times (every fourth): a factor k fitted to fig = k * value")
    rows = []
    for exch in (True, False):
        for norm in norms:
            for rate_u in (1.0, 2 * np.pi):
                for h_u in (1.0, 2 * np.pi):
                    Lf, Lr = gens(exch=exch, norm=norm, rate_u=rate_u, h_u=h_u)
                    dia, cho = [], []
                    for t in ts:
                        J = choi(expm(Lf * t) - expm(Lr * t))
                        dia.append(diamond(J))
                        cho.append(trace_norm(J) / d)
                    for dist, v in (("diamond norm", np.array(dia)), ("Choi distance (trace norm/4)", np.array(cho))):
                        c, r = fitc(fs, v)
                        rows.append((r, c, float(np.sqrt(np.mean((fs - v / 2) ** 2))), float(np.sqrt(np.mean((fs - v) ** 2))),
                                     dist, exch, norm, rate_u, h_u))
    rows.sort(key=lambda x: x[0])
    print(f"   {len(rows)} rows: {len(rows) // 2} combinations of readings, each with two distances")
    print("   rms(k)   k       rms(1/2) rms(1)   distance                     exchange  restricted fit            rates   H")
    for r, c, rh, r1, dist, exch, norm, ru, hu in rows:
        print(f"   {r:.5f}  {c:6.3f}  {rh:.5f}  {r1:.5f}  {dist:28s} {'printed' if exch else 'absent ':9s} {norm:25s}"
              f" {'2pi/us' if ru > 1 else '1/us  '}  {'x 2pi' if hu > 1 else 'rad/us'}")
    best = rows[0]
    same = [x for x in rows if x[5:] == best[5:] and x[4] != best[4]][0]
    rest = [x for x in rows if x[5:] != best[5:]]
    print(f"   best: the {best[4]} at k = {best[1]:.3f}, rms {best[0]:.5f} (at 1/2 {best[2]:.5f}); the {same[4]} of the same"
          f" generators: k = {same[1]:.3f}, rms {same[0]:.5f}, at 1/2 {same[2]:.5f}; every other reading at its own k:"
          f" rms {min(x[0] for x in rest):.5f} or more; at k = 1, the best of all rows: {min(x[3] for x in rows):.5f}")
    for label, keep in (("H read as 2 pi times rad/us", lambda x: x[8] > 1), ("the exchange entry absent", lambda x: not x[5]),
                        ("the rates read as 2 pi/us", lambda x: x[7] > 1),
                        ("the restricted fit not two-qubit normalized", lambda x: x[6] != "two-qubit normalized")):
        print(f"   rows with {label}: rms at their own k {min(x[0] for x in rows if keep(x)):.5f} or more")

    # ---- the selected reading at all 161 markers ----
    print("\n== the selected reading at all 161 markers (restricted fit two-qubit normalized, rates 1/us, H rad/us, exchange"
          " entry as printed; Eq. (12) by its Hermitian part unless named)")
    for name, H in hfree.items():
        Lf, Lr = gens(H=H)
        if name == "Hermitian part":
            lohi = np.array([diamond(choi(expm(Lf * t) - expm(Lr * t)), certify=True) for t in T])
            v = lohi.mean(axis=1)
            width = float((lohi[:, 1] - lohi[:, 0]).max())
            full_sel, Lf_sel, Lr_sel = v, Lf, Lr
            cho = np.array([trace_norm(choi(expm(Lf * t) - expm(Lr * t))) / d for t in T])
            kc, rc = fitc(F, cho)
            print(f"   Choi distance (trace norm/4) of the same generators, all 161 markers: k = {kc:.3f}, rms(k) {rc:.5f},"
                  f" rms at 1/2 {np.sqrt(np.mean((F - cho / 2) ** 2)):.5f}")
        else:
            v = np.array([diamond(choi(expm(Lf * t) - expm(Lr * t))) for t in T])
            width = None
        c, r = fitc(F, v)
        k = int(np.argmax(v))
        print(f"   {name:16s}: k = {c:.4f}, rms(k) {r:.5f}, rms at 1/2 {np.sqrt(np.mean((F - v / 2) ** 2)):.5f}, "
              f"largest |fig - norm/2| {np.max(np.abs(F - v / 2)):.5f}; full norm at most {v[k]:.4f} at {T[k]:.1f} us"
              + (f"; certified, bracket width at most {width:.1e}" if width is not None else ""))
    j36 = int(np.argmin(np.abs(T - 3.6)))
    print(f"   at 3.6 us: fig {F[j36]:.5f}, half the full norm {full_sel[j36] / 2:.5f}; the figure's largest marker"
          f" {F.max():.5f} at {T[int(np.argmax(F))]:.1f} us")
    peaks = [T[i] for i in range(1, len(T) - 1) if F[i] > F[i - 1] and F[i] >= F[i + 1] and T[i] < 20]
    Hh = hfree["Hermitian part"]
    for name, M in (("Eq. (12)", Hh), ("Eq. (33)", H33)):
        dl, g = (M[2, 2] - M[1, 1]).real, abs(M[1, 2])
        Om = np.sqrt(dl ** 2 + 4 * g ** 2)
        print(f"   {name}: |01>-|10> splitting {dl:.3f} rad/us, exchange |g| = {g:.4f} rad/us = {g / (2 * np.pi) * 1000:.1f} kHz,"
              f" beat sqrt(D^2 + 4g^2) = {Om:.4f} rad/us, period {2 * np.pi / Om:.2f} us")
    print(f"   the figure's maxima below 20 us: {', '.join(f'{p:.1f}' for p in peaks)} us")

    # ---- the long-time limit ----
    def steady(L):
        v = null_space(L)
        assert v.shape[1] == 1
        r = v[:, 0].reshape(d, d)
        r = r / np.trace(r)
        return (r + r.conj().T) / 2

    dss = trace_norm(steady(Lf_sel) - steady(Lr_sel))
    lo, hi = diamond(choi(expm(Lf_sel * 5000.0) - expm(Lr_sel * 5000.0)), certify=True)
    print(f"\n== delta(infinity): ||rho_ss,free - rho_ss,restricted||_1 = {dss:.5f} (full), {dss / 2:.5f} (half); the SDP at"
          f" t = 5000 us: certified [{lo:.6f}, {hi:.6f}]; the figure's last markers: {T[-2]:.1f} us {F[-2]:.5f},"
          f" {T[-1]:.1f} us {F[-1]:.5f}")
    assert lo - 1e-6 <= dss <= hi + 1e-6

    # ---- outside the readings, the alternative that comes nearest: a misprinted exchange entry, at the full norm ----
    from scipy.optimize import minimize_scalar

    def full_with_exchange(lam, times):
        Hl = Hh.copy()
        Hl[1, 2] *= lam
        Hl[2, 1] *= lam
        Ll = lindbladian_general(Hl, [np.sqrt(g) * J for g, J in zip(g_free, jumps)])
        return Ll, np.array([diamond(choi(expm(Ll * t) - expm(Lr_sel * t))) for t in times])

    res = minimize_scalar(lambda l: float(np.sqrt(np.mean((fs - full_with_exchange(l, ts)[1]) ** 2))),
                          bounds=(0.2, 1.0), method="bounded", options={"xatol": 1e-3})
    lam = float(res.x)
    L_lam, v_lam = full_with_exchange(lam, T)
    rms_half_sel = float(np.sqrt(np.mean((F - full_sel / 2) ** 2)))
    print(f"\n== outside the readings: the exchange entry of Eq. (12) scaled by lambda, at the full norm (k = 1): best"
          f" lambda {lam:.3f} at the {len(ts)} markers; all 161: rms {np.sqrt(np.mean((F - v_lam) ** 2)):.5f} (half the"
          f" norm with the printed entry: {rms_half_sel:.5f}); at 80 us {v_lam[-1]:.4f} against the figure's {F[-1]:.4f};"
          f" delta(infinity) {trace_norm(steady(L_lam) - steady(Lr_sel)):.4f} (the paper: 0.06)")

    # ---- outside the readings: the exchange entry one-sided, the way the public two-qubit likelihood sets H(3,2) ----
    # -i(H rho - rho H) with H not Hermitian does not preserve Hermiticity: the Choi matrix of a difference is not
    # Hermitian, the half program above does not apply, and the Choi matrix must not be symmetrized. Watrous' general
    # program: ||Phi||_dia = max Re Tr(J^dag X) over [[1 (x) r0, X], [X^dag, 1 (x) r1]] >= 0, r0, r1 density matrices;
    # dual min (||Tr_out Y0|| + ||Tr_out Y1||)/2 over [[Y0, -J], [-J^dag, Y1]] >= 0.
    def choi_raw(E):
        J = np.zeros((d * d, d * d), dtype=complex)
        for i in range(d):
            for j in range(d):
                Eij = np.zeros((d, d), dtype=complex)
                Eij[i, j] = 1
                J += np.kron((E @ Eij.reshape(-1)).reshape(d, d), Eij)
        return J

    Jg = cp.Parameter((d * d, d * d), complex=True)
    Xg = cp.Variable((d * d, d * d), complex=True)
    r0, r1 = cp.Variable((d, d), hermitian=True), cp.Variable((d, d), hermitian=True)
    general = cp.Problem(cp.Maximize(cp.real(cp.trace(Jg.H @ Xg))),
                         [cp.bmat([[cp.kron(np.eye(d), r0), Xg], [Xg.H, cp.kron(np.eye(d), r1)]]) >> 0, r0 >> 0, r1 >> 0,
                          cp.real(cp.trace(r0)) == 1, cp.real(cp.trace(r1)) == 1])
    Yg0, Yg1 = cp.Variable((d * d, d * d), hermitian=True), cp.Variable((d * d, d * d), hermitian=True)
    tg0, tg1 = cp.Variable(), cp.Variable()
    general_dual = cp.Problem(cp.Minimize((tg0 + tg1) / 2),
                              [cp.bmat([[Yg0, -Jg], [-Jg.H, Yg1]]) >> 0,
                               tg0 * np.eye(d) - cp.partial_trace(Yg0, [d, d], axis=0) >> 0,
                               tg1 * np.eye(d) - cp.partial_trace(Yg1, [d, d], axis=0) >> 0])

    def diamond_general(J, certify=False):
        Jg.value = J
        general.solve(solver=cp.CLARABEL)
        if not certify:
            return float(general.value)
        lo = 0.0
        for a0 in (r0.value, r0.value.T):
            for a1 in (r1.value, r1.value.T):
                sq = []
                for a in (a0, a1):
                    w_, U_ = np.linalg.eigh((a + a.conj().T) / 2)
                    w_ = np.clip(w_, 0, None)
                    sq.append(np.kron(np.eye(d), psd_sqrt((U_ * (w_ / w_.sum())) @ U_.conj().T)))
                lo = max(lo, float(np.sum(np.linalg.svd(sq[0] @ J @ sq[1], compute_uv=False))))
        general_dual.solve(solver=cp.CLARABEL)
        Ya, Yb = [(Y.value + Y.value.conj().T) / 2 for Y in (Yg0, Yg1)]
        blk = np.block([[Ya, -J], [-J.conj().T, Yb]])
        eps = max(0.0, -float(np.linalg.eigvalsh((blk + blk.conj().T) / 2).min()))
        Ya, Yb = Ya + eps * np.eye(d * d), Yb + eps * np.eye(d * d)
        return lo, (float(np.linalg.eigvalsh(tr_out(Ya)).max()) + float(np.linalg.eigvalsh(tr_out(Yb)).max())) / 2

    print("\n== outside the readings: the exchange entry one-sided or halved, at the full norm (k = 1), all 161 markers;"
          " Watrous' general program, first held to two closed forms for maps that do not preserve Hermiticity")
    rg = np.random.default_rng(11)
    Ag, Bg, Sg = [rg.normal(size=(d, d)) + 1j * rg.normal(size=(d, d)) for _ in range(3)]
    for name, E, exp_ in (("X -> A X B, ||A||_inf ||B||_inf", channel(lambda X: Ag @ X @ Bg), np.linalg.norm(Ag, 2) * np.linalg.norm(Bg, 2)),
                          ("X -> Tr(X) S with S not Hermitian, ||S||_1", channel(lambda X: np.trace(X) * Sg),
                           float(np.sum(np.linalg.svd(Sg, compute_uv=False))))):
        lo, hi = diamond_general(choi_raw(E), certify=True)
        assert lo - 1e-7 <= exp_ <= hi + 1e-7 and hi - lo < 1e-6, (name, lo, hi, exp_)
        print(f"   {name}: certified [{lo:.9f}, {hi:.9f}], closed form {exp_:.9f}")

    def treated(H, how):
        H = H.copy()
        if how == "|01><10| kept, |10><01| zero":
            H[2, 1] = 0
        elif how == "|10><01| kept, |01><10| zero":
            H[1, 2] = 0
        elif how == "halved, Hermitian":
            H[1, 2] /= 2
            H[2, 1] /= 2
        return H

    def gen_any(H, c_ops):
        Ha = (H - H.conj().T) / 2
        return lindbladian_general((H + H.conj().T) / 2, c_ops) - 1j * (np.kron(Ha, np.eye(d)) - np.kron(np.eye(d), Ha.T))

    one_sided = []
    for how in ("|01><10| kept, |10><01| zero", "|10><01| kept, |01><10| zero", "halved, Hermitian"):
        for alike in (False, True):
            Lf = gen_any(treated(Hh, how), [np.sqrt(g) * J for g, J in zip(g_free, jumps)])
            Lr = gen_any(treated(H33, how) if alike else H33, [np.sqrt(g) * O for g, O in zip(g_res, norms["two-qubit normalized"])])
            v = np.array([diamond_general(choi_raw(expm(Lf * t) - expm(Lr * t))) for t in T])
            r1_ = float(np.sqrt(np.mean((F - v) ** 2)))
            c, r = fitc(F, v)
            one_sided.append(r1_)
            print(f"   free fit's entry {how:28s}, restricted fit's {'treated alike' if alike else 'as printed  '}: rms(fig - norm)"
                  f" {r1_:.5f}, rms at 1/2 {np.sqrt(np.mean((F - v / 2) ** 2)):.5f}, k = {c:.4f} (rms {r:.5f}); at 80 us"
                  f" {v[-1]:.4f}, largest {v.max():.4f} at {T[int(np.argmax(v))]:.1f} us (solver values)")
    print(f"   the smallest rms at the full norm among the six: {min(one_sided):.5f}")

    # ---- the rounding of the printed tokens as the error model ----
    print("\n== the printed digits: each printed number (Eq. (12) by its Hermitian part) drawn within +-0.0005 of itself"
          " (half a unit of the third decimal, the digit the paper prints almost everywhere), H kept Hermitian")
    rng = np.random.default_rng(20261203)
    u = 0.0005
    DRAWS = 160

    def herm_noise():
        A = rng.uniform(-u, u, (4, 4)) + 1j * rng.uniform(-u, u, (4, 4))
        Up = np.triu(A, 1)
        return Up + Up.conj().T + np.diag(rng.uniform(-u, u, 4))

    base = full_sel[idx] / 2
    stats, curves = [], []
    for _ in range(DRAWS):
        Hf = Hh + herm_noise()
        Hr = H33 + herm_noise()
        Js = [J + rng.uniform(-u, u, J.shape) + 1j * rng.uniform(-u, u, J.shape) for J in jumps]
        gf = g_free + rng.uniform(-u, u, 4)
        gr = np.clip(g_res + rng.uniform(-u, u, 6), 0, None)
        Lf = lindbladian_general(Hf, [np.sqrt(g) * J for g, J in zip(gf, Js)])
        Lr = lindbladian_general(Hr, [np.sqrt(g) * O for g, O in zip(gr, norms["two-qubit normalized"])])
        h = np.array([diamond(choi(expm(Lf * t) - expm(Lr * t))) for t in ts]) / 2
        curves.append(h)
        stats.append((float(np.sqrt(np.mean((h - base) ** 2))), trace_norm(steady(Lf) - steady(Lr))))
    rms_k, dinf_k = (np.array(x) for x in zip(*stats))
    obs41 = float(np.sqrt(np.mean((fs - base) ** 2)))
    print(f"   rms(draw - printed, both halved) at the {len(ts)} times, {DRAWS} draws: median {np.median(rms_k):.5f}, largest {rms_k.max():.5f};"
          f" fig against printed/2 there: {obs41:.5f}, reached or passed by {int(np.sum(rms_k >= obs41))} of the"
          f" {DRAWS} draws")
    print(f"   delta(infinity), full norm, over the draws: from {dinf_k.min():.5f} to {dinf_k.max():.5f}")

    # ---- one choice of the two generators within +-0.0005 of the printed numbers, found by a search, an example ----
    w = json.load(open(WITHIN, encoding="utf-8"))
    cx = lambda M: np.array([[complex(a, b) for a, b in row] for row in M])
    Hw, Hrw = cx(w["H_free"]), cx(w["H_restricted"])
    Jw = [cx(J) for J in w["jumps_free"]]
    gw, grw = np.array(w["rates_free"]), np.array(w["rates_restricted"])

    # the bounds checked exactly: each stored float against the printed token as a Fraction, Eq. (12) by its
    # Hermitian part (no Hermitian H lies within 0.0005 of both entries of its misprinted pair)
    half_unit = Fraction(1, 2000)
    t12 = msg.exact(ff["H_eq12"])
    herm12 = [[((t12[i][j][0] + t12[j][i][0]) / 2, (t12[i][j][1] - t12[j][i][1]) / 2) for j in range(4)] for i in range(4)]
    pairs = [(Hw, herm12), (Hrw, msg.exact(rf["H_eq33"]))] + [(J, msg.exact(Jt)) for J, Jt in zip(Jw, ff["jumps_eq29_to_32"])]
    devs = []      # the distinct real numbers: H's diagonal and upper triangle, every jump entry, every rate
    for M, tok in pairs:
        hermitian = M is Hw or M is Hrw
        for i in range(4):
            for j in range(i if hermitian else 0, 4):
                devs.append(abs(Fraction(M[i, j].real) - tok[i][j][0]))
                if not (hermitian and i == j):
                    devs.append(abs(Fraction(M[i, j].imag) - tok[i][j][1]))
    for vals, toks in ((gw, ff["rates"]), (grw, rf["rates"])):
        for v_, t_ in zip(vals, toks):
            devs.append(abs(Fraction(float(v_)) - Fraction(t_)))
    dev_w = max(devs)
    assert dev_w <= half_unit, float(dev_w)
    on_edge = sum(1 for x in devs if x >= half_unit - Fraction(1, 10 ** 6))
    assert np.array_equal(Hw, Hw.conj().T) and np.array_equal(Hrw, Hrw.conj().T) and (gw > 0).all() and (grw > 0).all()
    Lfw = lindbladian_general(Hw, [np.sqrt(g) * J for g, J in zip(gw, Jw)])
    Lrw = lindbladian_general(Hrw, [np.sqrt(g) * O for g, O in zip(grw, norms["two-qubit normalized"])])
    vw = np.array([diamond(choi(expm(Lfw * t) - expm(Lrw * t))) for t in T])
    kw, _ = fitc(F, vw)
    print(f"\n== the example within +-0.0005 of the printed numbers, Eq. (12) by its Hermitian part ({WITHIN.name}): largest"
          f" distance {float(dev_w):.10f}, at most 1/2000 exactly; {on_edge} of its {len(devs)} numbers within 1e-6 of the bounds;"
          f" all 161 markers: rms(fig - norm/2) {np.sqrt(np.mean((F - vw / 2) ** 2)):.5f}, largest |fig - norm/2|"
          f" {np.max(np.abs(F - vw / 2)):.5f}, k = {kw:.4f} (solver values)")

if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--extract":
        out = extract(sys.argv[2])
        if FIG.exists():
            old = json.load(open(FIG, encoding="utf-8"))
            same = old["points"] == out["points"] and old["sha256"] == out["sha256"]
            print("matches the committed file" if same else "DIFFERS from the committed file")
        else:
            FIG.parent.mkdir(parents=True, exist_ok=True)
            open(FIG, "w", encoding="utf-8", newline="\n").write(json.dumps(out, indent=1) + "\n")
            print("written", FIG)
    else:
        main()
