#!/usr/bin/env python3
"""What the April-16 Kingston dwell run can resolve, and what T1 does to the dwell prefactor.

Reads data/ibm_cusp_slowing_april2026/cusp_slowing_ibm_kingston_20260416_212042.json.

1. Gates on the committed run: CPsi recomputed from the stored density matrices equals the stored
   CPsi, and the two-point secant across CPsi = 1/4 reproduces the stored K_dwell/delta.
2. The shot noise behind those numbers, by parametric bootstrap: tomography of each stored state
   is simulated (9 Pauli bases x 2048 shots, multinomial counts) and reconstructed by linear
   inversion, once as it comes and once projected onto the positive states (the run's own fitter
   returned positive states; neither is claimed to be that fitter). The 16/50/84 % points of
   K_dwell/delta per pair and of their ratio are printed, for the run's two-point secant and for
   a straight line through all six points of a pair, a second estimator of the slope. Each is
   also read on the ideal F25 trajectory at the run's delays, which is what that estimator returns
   for F57's pure-dephasing model. Section 2b reads what the line can and cannot say (a common-curve
   null, end points left out, the curvature against F25's); section 2c the coherence in cells one
   bit apart, which a Bell state under this dephasing and damping never holds, against shot noise alone.
3. T1 on the Bell+ trajectory (|00> + |11>)/sqrt2, read on the letters first: amplitude damping
   at g1 = 1/T1 per site damps the X, Y letters at g1/2, which is inside T2 and so inside
   gamma = 1/(2 T2), damps the Z letter at g1, and carries the arrow I -> Z; on this state, whose
   strings sit on the two edges (II, ZI, IZ, ZZ and XX, YY), the Z damping and the arrow act only on
   the populations, <Z_i> = 1 - e, <ZZ> = 1 - 2e + 2e^2, e = exp(-g1 t). Hence
       CPsi(t) = f (1 + 2a^2 + z^2 + 2f^2) / 12,   f = exp(-4 gamma t),  a = 1 - e,  z = 1 - 2e + 2e^2,
   checked against the Lindblad generator, with the first-order coefficient of
   K_dwell/delta = 1.080088 / (1 + c g1/gamma).
4. The calibration model of each pair (per-qubit T1, T2 from the run's snapshot, Markovian, no
   preparation or readout error), with K_dwell/delta defined as the run defines it,
   2 gamma_cal/|slope|, gamma_cal = 1/(2 T2_min): the crossing time, the tangent at the model
   crossing, the secant through the run's two delays, and the purity at the first delay. This
   model is not a reading of the run: it crosses later than the run does.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "data" / "ibm_cusp_slowing_april2026" / "cusp_slowing_ibm_kingston_20260416_212042.json"

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
SM = np.array([[0, 1], [0, 0]], dtype=complex)  # |0><1|, Z|0> = +|0>
PAULI = {"I": I2, "X": X, "Y": Y, "Z": Z}
F25_PREFACTOR = 1.080088


def cpsi(rho):
    """C * Psi with C = Tr rho^2 and Psi = l1/(d - 1), l1 the sum of |off-diagonal entries|."""
    c = float(np.real(np.trace(rho @ rho)))
    l1 = float(np.sum(np.abs(rho)) - np.sum(np.abs(np.diag(rho))))
    return c * l1 / 3.0


def projectors(letter):
    w, v = np.linalg.eigh(PAULI[letter])
    return [np.outer(v[:, i], v[:, i].conj()) for i in (1, 0)]  # eigenvalue +1 first


PROJ = {a: projectors(a) for a in "XYZ"}


def tomography(rho, shots, rng, positive):
    ev, single = {}, {}
    for a in "XYZ":
        for b in "XYZ":
            probs = np.array([np.real(np.trace(rho @ np.kron(PROJ[a][i], PROJ[b][j])))
                              for i in (0, 1) for j in (0, 1)])
            probs = np.clip(probs, 0, None)
            n = rng.multinomial(shots, probs / probs.sum()) / shots
            s = (1, -1)
            ev[a + b] = sum(n[2 * i + j] * s[i] * s[j] for i in (0, 1) for j in (0, 1))
            single.setdefault(a + "I", []).append(sum(n[2 * i + j] * s[i] for i in (0, 1) for j in (0, 1)))
            single.setdefault("I" + b, []).append(sum(n[2 * i + j] * s[j] for i in (0, 1) for j in (0, 1)))
    for k, v in single.items():
        ev[k] = np.mean(v)
    est = np.kron(I2, I2) / 4
    for k, v in ev.items():
        est = est + v * np.kron(PAULI[k[0]], PAULI[k[1]]) / 4
    if positive:
        w, v = np.linalg.eigh(est)
        w = np.clip(w, 0, None)
        est = (v * (w / w.sum())) @ v.conj().T
    return est


def f25(gamma, t):
    f = np.exp(-4 * gamma * np.asarray(t))
    return f * (1 + f * f) / 6


def height_one_l1(rho):
    """l1 of the cells |x><y| with x, y one bit apart (k_Z = 1), the part outside |00><11| and |01><10|."""
    a = np.abs(rho)
    return float(a.sum() - np.trace(a) - 2 * a[0, 3] - 2 * a[1, 2])


def crossing_index(cs):
    return max(k for k in range(len(cs) - 1) if cs[k] >= 0.25 and cs[k + 1] < 0.25)


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def generator(rates):
    """Lindblad generator on vec(rho) (row-major): rates = [(operator, rate), ...]."""
    d = 4
    idd = np.eye(d)
    gen = np.zeros((d * d, d * d), dtype=complex)
    for op, rate in rates:
        assert rate >= 0, f"negative rate {rate}: T2 > 2 T1 on a site"
        if rate == 0:
            continue
        a = np.sqrt(rate) * op
        ada = a.conj().T @ a
        gen += np.kron(a, a.conj()) - 0.5 * np.kron(ada, idd) - 0.5 * np.kron(idd, ada.T)
    return gen


BELL = np.zeros(4, dtype=complex)
BELL[0] = BELL[3] = 1 / np.sqrt(2)
RHO0 = np.outer(BELL, BELL.conj())


def cpsi_closed(t, gamma, g1):
    f = np.exp(-4 * gamma * t)
    e = np.exp(-g1 * t)
    a, z = 1 - e, 1 - 2 * e + 2 * e * e
    return f * (1 + 2 * a * a + z * z + 2 * f * f) / 12


def k_over_delta_closed(gamma, g1):
    tc = brentq(lambda t: cpsi_closed(t, gamma, g1) - 0.25, 1e-12, 1 / gamma)
    h = 1e-4 * tc
    slope = (cpsi_closed(tc + h, gamma, g1) - cpsi_closed(tc - h, gamma, g1)) / (2 * h)
    return 2 * gamma / abs(slope)


def main():
    run = json.loads(RUN.read_text(encoding="utf-8"))
    rng = np.random.default_rng(20261211)
    draws = 2000
    print("=" * 78)
    print("1. Gates on the committed run")
    k_boot = {}
    for name in ("A_mid", "B_high"):
        pr = run["pair_runs"][name]
        tr = pr["trajectory"]
        ts = np.array([x["t_us"] for x in tr])
        cs = np.array([x["CPsi"] for x in tr])
        rhos = [np.array(x["rho2_real"]) + 1j * np.array(x["rho2_imag"]) for x in tr]
        diff = max(abs(cpsi(r) - c) for r, c in zip(rhos, cs))
        assert diff < 1e-15, f"{name}: CPsi recomputed differs by {diff}"
        i = crossing_index(cs)
        g = pr["analysis"]["gamma_per_us"]
        secant = 2 * g / abs((cs[i + 1] - cs[i]) / (ts[i + 1] - ts[i]))
        stored = pr["analysis"]["K_dwell_over_delta"]
        assert abs(secant - stored) < 1e-12 * stored, (secant, stored)
        print(f"  {name}: CPsi recomputed, max |diff| {diff:.1e}; secant t = {ts[i]} -> {ts[i + 1]} us "
              f"gives K_dwell/delta = {secant:.7f} (stored {stored:.7f}); smallest eigenvalue of the stored "
              f"states {min(min(np.linalg.eigvalsh(r)) for r in rhos):.4f}")
        k_boot[name] = {}
        for positive in (False, True):
            boot = np.array([[cpsi(tomography(r, 2048, rng, positive)) for r in rhos]
                             for _ in range(draws)])
            k_boot[name][positive] = 2 * g / np.abs((boot[:, i + 1] - boot[:, i]) / (ts[i + 1] - ts[i]))
            k_boot[name][("line", positive)] = np.array([2 * g / abs(np.polyfit(ts, b, 1)[0]) for b in boot])
        line = 2 * g / abs(np.polyfit(ts, cs, 1)[0])
        ideal = f25(g, ts)
        ideal_secant = 2 * g / abs((ideal[i + 1] - ideal[i]) / (ts[i + 1] - ts[i]))
        ideal_line = 2 * g / abs(np.polyfit(ts, ideal, 1)[0])
        print(f"  {name}: six-point line K_dwell/delta = {line:.3f}; on the ideal F25 trajectory at gamma_cal the "
              f"secant reads {ideal_secant:.3f}, the line {ideal_line:.3f} (tangent 1.0801)")
    print()
    print(f"2. Shot noise of the two-point secant and of the six-point line ({draws} parametric draws per pair and estimator)")
    for positive in (False, True):
        label = "positive projection" if positive else "linear inversion   "
        qa = np.percentile(k_boot["A_mid"][positive], [16, 50, 84])
        qb = np.percentile(k_boot["B_high"][positive], [16, 50, 84])
        qr = np.percentile(k_boot["A_mid"][positive] / k_boot["B_high"][positive], [16, 50, 84])
        print(f"  {label}: pair A {np.round(qa, 2)}, pair B {np.round(qb, 2)}, ratio A/B {np.round(qr, 2)} "
              f"(16/50/84 %)")
        la = k_boot["A_mid"][("line", positive)]
        lb = k_boot["B_high"][("line", positive)]
        print(f"  {label}, six-point line: pair A {np.round(np.percentile(la, [16, 50, 84]), 2)}, pair B "
              f"{np.round(np.percentile(lb, [16, 50, 84]), 2)}, ratio A/B 2.5/16/50/84/97.5 % "
              f"{np.round(np.percentile(la / lb, [2.5, 16, 50, 84, 97.5]), 2)}")
    print()
    print("2b. What the six-point line can and cannot read")
    pa, pb = (run["pair_runs"][n] for n in ("A_mid", "B_high"))
    data = {}
    for n, pr in (("A_mid", pa), ("B_high", pb)):
        tr = pr["trajectory"]
        data[n] = (np.array([x["t_us"] for x in tr]), np.array([x["CPsi"] for x in tr]),
                   pr["pair"]["gamma_per_us"], [np.array(x["rho2_real"]) + 1j * np.array(x["rho2_imag"]) for x in tr])

    def line_k(g, ts, cs):
        return 2 * g / abs(np.polyfit(ts, cs, 1)[0])

    (ta, ca, ga, ra), (tb, cb, gb, rb) = data["A_mid"], data["B_high"]
    nulls = [line_k(ga, ta, f25(gc, ta)) / line_k(gb, tb, f25(gc, tb)) for gc in (ga, np.sqrt(ga * gb), gb)]
    print(f"  one common F25 curve (at gamma_A, their geometric mean, gamma_B) read by the line at each pair's "
          f"delays, so a dwell that does not shorten with gamma: ratio {np.round(nulls, 2)}")
    print("  (so the line is not read as a test here: it moves with its end points, and both curves bend away from F25's")
    print("   shape, the curvature lines below)")
    for drop, label in ((0, "first"), (5, "last")):
        keep = np.arange(6) != drop
        ka, kb = line_k(ga, ta[keep], ca[keep]), line_k(gb, tb[keep], cb[keep])
        print(f"  {label} point left out: pair A {ka:.3f}, pair B {kb:.3f}, ratio {ka / kb:.3f}")
    rng2 = np.random.default_rng(3)
    for n, (ts, cs, g, rhos) in data.items():
        kk = g * ts
        curv = np.polyfit(kk, cs, 2)[0]
        curv_f25 = np.polyfit(kk, f25(g, ts), 2)[0]
        boot = [np.polyfit(kk, [cpsi(tomography(r, 2048, rng2, False)) for r in rhos], 2)[0] for _ in range(600)]
        sd = np.std(boot)
        print(f"  {n}: quadratic in K = gamma_cal t, curvature {curv:.1f} +- {sd:.1f}; F25 at these delays "
              f"{curv_f25:.1f}, {(curv_f25 - curv) / sd:.1f} standard deviations apart")
    print()
    print("2c. Coherence at height one (cells one bit apart), which the Bell state and the two edges never hold")
    rng3 = np.random.default_rng(11)
    for n, (ts, cs, g, rhos) in data.items():
        for k in (0, 1):
            f = np.exp(-4 * g * ts[k])
            model = np.zeros((4, 4), dtype=complex)
            model[0, 0] = model[3, 3] = 0.5
            model[0, 3] = model[3, 0] = f / 2
            noise = np.array([height_one_l1(tomography(model, 2048, rng3, False)) for _ in range(2000)])
            print(f"  {n} at {ts[k]} us: stored {height_one_l1(rhos[k]):.3f}; shot noise alone on the Bell+/pure-Z "
                  f"state, median {np.median(noise):.3f}, 99 % {np.percentile(noise, 99):.3f}, max {noise.max():.3f}")
    print()
    print("3. T1 on the Bell+ dwell, closed form against the generator")
    for g1 in (0.3, 1.0, 2.0):
        gen = generator([(kron(Z, I2), 1.0 - g1 / 4), (kron(I2, Z), 1.0 - g1 / 4), (kron(SM, I2), g1),
                         (kron(I2, SM), g1)])
        worst = max(abs(cpsi((expm(gen * t) @ RHO0.reshape(-1)).reshape(4, 4)) - cpsi_closed(t, 1.0, g1))
                    for t in np.linspace(0, 0.2, 21))
        assert worst < 1e-13, worst
        print(f"  g1/gamma = {g1}: max |closed - generator| = {worst:.1e}")
    fc = 0.8612241
    kc = -np.log(fc) / 4
    s0 = 2 * fc * (1 + 3 * fc * fc) / 3
    curv = 8 / 3 * fc * (1 + 9 * fc * fc)
    c_first = (fc * (1 - 4 * kc) / 3 + curv * (fc * kc / 3) / s0) / s0
    c_num = (F25_PREFACTOR / k_over_delta_closed(1.0, 1e-3) - 1) / 1e-3
    assert abs(c_first - c_num) < 5e-4, (c_first, c_num)
    print(f"  first order K_dwell/delta = 1.080088/(1 + c g1/gamma): c = {c_first:.4f} from the letters, "
          f"{c_num:.4f} from the closed form at g1/gamma = 1e-3")
    for r in (0.5, 1.0, 2.0, 3.0):
        print(f"  g1/gamma = {r}: K_dwell/delta = {k_over_delta_closed(1.0, r):.4f}")
    g_eff = 1.0 + 1.5 / 4
    print(f"  Bell+ in the convention of k_dwell_t1_scan.py (K counted in gamma_z, coherence decaying at "
          f"4 gamma_z + g1) at g1/gamma_z = 1.5: {k_over_delta_closed(g_eff, 1.5) / g_eff:.4f} "
          f"(that scan's (|01> + |10>)/sqrt2 reads 0.666; the factor 1/(1 + g1/(4 gamma_z)) = {1 / g_eff:.3f})")
    print()
    print("4. Calibration model of each pair, K_dwell/delta as the run defines it (gamma_cal = 1/(2 T2_min))")
    for name in ("A_mid", "B_high"):
        pr = run["pair_runs"][name]
        t1, t2 = pr["pair"]["T1_us"], pr["pair"]["T2_us"]
        gcal = pr["pair"]["gamma_per_us"]
        tr = pr["trajectory"]
        ts = [x["t_us"] for x in tr]
        cs = [x["CPsi"] for x in tr]
        i = crossing_index(cs)
        for with_t1 in (False, True):
            rates = []
            for site, (zs, ss) in enumerate(((kron(Z, I2), kron(SM, I2)), (kron(I2, Z), kron(I2, SM)))):
                g1 = 1 / t1[site] if with_t1 else 0.0
                rates += [(zs, 1 / (2 * t2[site]) - g1 / 4), (ss, g1)]
            gen = generator(rates)

            def model(t):
                return cpsi((expm(gen * t) @ RHO0.reshape(-1)).reshape(4, 4))

            tc = brentq(lambda t: model(t) - 0.25, 0.1, 500.0)
            h = 1e-3
            tangent = 2 * gcal / abs((model(tc + h) - model(tc - h)) / (2 * h))
            secant = 2 * gcal / abs((model(ts[i + 1]) - model(ts[i])) / (ts[i + 1] - ts[i]))
            r0 = (expm(gen * ts[0]) @ RHO0.reshape(-1)).reshape(4, 4)
            print(f"  {name}, T1 {'on ' if with_t1 else 'off'}: t_cross {tc:.2f} us, K_dwell/delta tangent "
                  f"{tangent:.3f}, secant at {ts[i]} -> {ts[i + 1]} us {secant:.3f}, purity at {ts[0]} us "
                  f"{np.real(np.trace(r0 @ r0)):.3f} (stored {tr[0]['C']:.3f}); l1 there {tr[0]['L1']:.3f} stored, "
                  f"at most 1 on the two edges")


if __name__ == "__main__":
    main()
