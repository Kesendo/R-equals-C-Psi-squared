#!/usr/bin/env python3
"""f100_kappa_perturbation_diagnostic.py

The leading coefficient of F100's bond-mirror deviation, taken at s = 0: no step in s, no cubic fitted over a sweep.

Along J = J_sym + s·J_anti (XY chain, uniform Z light) the deviation D(b; s) = c₁(b; s) − c₁(N−2−b; s) is odd
in s (docs/proofs/PROOF_F100_C1_QPEAK_MIRROR_J_PARITY.md), so

    D(b; s) = κ_b·s + O(s³),      κ_b = 2·∂c₁(b)/∂s at s = 0,

the factor 2 because the partner bond's c₁ moves by the same amount the other way. F101's κ_γ is the same slope
along γ = γ_sym + s·γ_anti (docs/proofs/PROOF_F101_C1_MIRROR_GAMMA_PARITY.md).

c₁(b) is the first-order answer of Σ_i ln α_i to a change of the single bond b, with α_i from the fit
P_B(i, t) ≈ P_A(i, α_i·t) of the site purities on t ≤ T_FIT_MAX. To first order that fit is a projection:

    ln α_i = δJ · Σ_t t·P_i'(t)·∂_bP_i(t) / Σ_t (t·P_i'(t))².

The sums run over the witnesses' sample times, one every 0.4 up to 20, and the values belong to these times; the mode
`times` prints what closer ones make of them.

So κ_b is a MIXED SECOND derivative, in s and in J_b. First-order data of L(J_sym) along J_anti (the shifts of its
levels, 0 for each that stands alone, and the mixing of its modes) do not hold it; second-order perturbation theory
does, exactly, and at that order the levels move too. The generator is affine in both parameters, so ρ, ∂_sρ, ∂_bρ and ∂_s∂_bρ
solve one linear system, 4·(N+1)² equations in the sector of the probe states, and the fit's derivative follows by
the quotient rule.

What the two witnesses print as "kappa" is another number: the linear coefficient of one cubic fitted
over their sweep. Along γ the sweep is narrow (|s| ≤ 0.03) and the two differ by at most 1.04, which is much only
where the slope itself is small; along J it reaches |s| = 0.12, where D is no cubic any more, and the fitted number has
neither the size nor, in six of 30 cases, the sign of the slope.

Checks, each able to fail:
  1. the mirror: the slopes of c₁ at a bond and at its partner are opposite;
  2. the finite road: D(b; s)/s at two small s, computed without any derivative in s and extrapolated to s = 0,
     meets the slope;
  3. the linearised c₁ is the witnesses' c₁: their own pipeline (finite probe step in J_b, nonlinear fit, cubic
     through the time grid) gives back the c₁ they recorded at their own settings, and meets the linearised one once
     the probe step goes to 0 on a time grid eight times finer. At their own step, 0.01, the two differ by a few
     percent, and that difference is printed;
  4. first order: the generator of J_anti (of γ_anti) changes sign under the mirror, entry by entry, so its diagonal
     element vanishes in every mode of definite mirror parity, and no level that stands alone moves at first order;
  5. second order: at N = 3 the single-excitation levels ±√(J₀² + J₁²) have the mixed derivative ∓1/(√2·J) in s and
     J₀, computed here from the matrices.

Usage:
  python -u f100_kappa_perturbation_diagnostic.py            the slopes and the checks, about 50 s
  python -u f100_kappa_perturbation_diagnostic.py times      the slopes on sample times 8 and 40 times closer
  python -u f100_kappa_perturbation_diagnostic.py couplings  the slope along J_anti at uniform couplings between and beyond the table's
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import f71_nonuniform_gamma_verification as f71g  # noqa: E402
import f71_nonuniform_j_verification as f71w  # noqa: E402

STEPS = (0.0005, 0.001)          # in s for check 2, in J_b for check 3; both roads err as the square
FINE = 8
FAILED = []


def check(label, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{'  ' + detail if detail else ''}", flush=True)
    if not ok:
        FAILED.append(label)


class Chain:
    """One base point: the sector generator L there and its derivatives along s and along single bonds."""

    def __init__(self, N, build, base, direction, finer=1):
        self.N, self.S = N, f71w.kept_basis(N)
        self.build, self.base, self.direction = build, np.asarray(base, float), np.asarray(direction, float)
        self.L = build(self.base, None)
        self.A = build(self.base + self.direction, None) - self.L                   # ∂L/∂s, L being affine
        self.V = [build(self.base, b) - self.L for b in range(N - 1)]               # ∂L/∂J_b
        m = len(self.S)
        self.m, self.vac = m, self.S.index(0)
        self.one = [self.S.index(1 << i) for i in range(N)]
        self.times = np.linspace(0.0, f71w.T_FINAL, finer * f71w.N_STEPS + 1)
        self.t = self.times[self.times <= f71w.T_FIT_MAX]

    def reduced(self, v):
        """(weight of 0, weight of 1, coherence) of every single-site state."""
        r = v.reshape(self.m, self.m, order="F")
        p1 = np.array([r[o, o] for o in self.one])
        return np.trace(r) - p1, p1, np.array([r[self.vac, o] for o in self.one])

    @staticmethod
    def pair(a, b):
        """Tr ρ_i σ_i for every site i, the polarised purity."""
        return (a[0].conj() * b[0] + a[1].conj() * b[1] + 2 * a[2].conj() * b[2]).real

    def c1_and_slope(self, rho, b):
        """c₁(b) and ∂c₁(b)/∂s at this base point."""
        n, L, A, V, O = self.m ** 2, self.L, self.A, self.V[b], np.zeros((self.m ** 2,) * 2)
        G = np.block([[L, O, O, O], [A, L, O, O], [V, O, L, O], [O, V, A, L]])
        U = expm(G * (self.t[1] - self.t[0]))
        w = np.concatenate([rho[np.ix_(self.S, self.S)].flatten(order="F"), np.zeros(3 * n)])
        dP, dPs, T, Ts = (np.zeros((len(self.t), self.N)) for _ in range(4))
        for k, t in enumerate(self.t):
            r, rs, rb, rsb = w[:n], w[n:2 * n], w[2 * n:3 * n], w[3 * n:]
            f, fs, fb, fsb = map(self.reduced, (r, rs, rb, rsb))
            g, gs = self.reduced(L @ r), self.reduced(L @ rs + A @ r)
            dP[k], dPs[k] = 2 * self.pair(f, fb), 2 * self.pair(f, fsb) + 2 * self.pair(fs, fb)
            T[k], Ts[k] = 2 * t * self.pair(f, g), 2 * t * (self.pair(fs, g) + self.pair(f, gs))
            w = U @ w
        norm, over = (T * T).sum(0), (T * dP).sum(0)
        return (float((over / norm).sum()),
                float((((Ts * dP + T * dPs).sum(0)) / norm - 2 * over * (T * Ts).sum(0) / norm ** 2).sum()))

    def mirrored(self, X):
        """X with the chain read from the other end, on ket and bra."""
        at = [self.S.index(int(format(a, f"0{self.N}b")[::-1], 2)) for a in self.S]
        i = np.array([at[r] + self.m * at[c] for c in range(self.m) for r in range(self.m)])
        return X[np.ix_(i, i)]

    def at(self, s):
        return Chain(self.N, self.build, self.base + s * self.direction, self.direction)

    def pipeline_c1(self, rho, b, step):
        """c₁(b) by the witnesses' own pipeline, on this chain's time grid, with this probe step in J_b."""
        P, up, down = (f71w.per_site_purity(
            f71w.propagate(f71w.eig_and_inv(self.L + x * self.V[b]), rho, self.times, self.S, self.N), self.N)
            for x in (0.0, step, -step))
        return sum(np.log(f71w.fit_alpha(self.times, P[:, i], up[:, i])[0])
                   - np.log(f71w.fit_alpha(self.times, P[:, i], down[:, i])[0]) for i in range(self.N)) / (2 * step)


def along_bonds(N, base, finer=1):
    """F100: the base point is the bond profile J, the rates are uniform."""
    def build(J, bond):
        J = np.array(J, float)
        if bond is not None:
            J[bond] += 1.0
        return f71w.build_L_sub(list(J), f71w.GAMMA_0, N, f71w.kept_basis(N))
    return Chain(N, build, base, f71w.j_anti_direction(N), finer)


def along_rates(N, base, finer=1):
    """F101: the base point is the rate profile γ, the bonds are uniform."""
    def build(g, bond):
        J = np.full(N - 1, f71g.J_UNIFORM_VAL)
        if bond is not None:
            J[bond] += 1.0
        return f71g.build_L_sub_gamma(list(J), list(g), N, f71w.kept_basis(N))
    return Chain(N, build, base, f71g.gamma_anti_direction(N), finer)


def run(title, chain_at, profiles, results_dir):
    print("=" * 100, flush=True)
    print(title, flush=True)
    print("=" * 100, flush=True)
    mirror, finite, fine, coarse, own, kept, flips = [], [], [], [], [], [], []
    for N in (3, 4, 5):
        rec = json.loads((results_dir / f"{results_dir.name.replace('_verification', '')}_N{N}.json")
                         .read_text(encoding="utf-8-sig"))
        P = profiles(N)
        spreads = []
        print(f"\nN = {N}, base profiles: {', '.join(P)}", flush=True)
        n = len(next(iter(P.values())))
        zero = chain_at(N, np.zeros(n))
        A = zero.build(np.rint((n - 1) * zero.direction), None) - zero.L      # the direction in whole numbers
        flips.append(bool(np.any(A)) and np.array_equal(zero.mirrored(A), -A))
        for st, rho in f71w.probe_states(N).items():
            for b in range((N - 1) // 2):
                p, slopes, fits = N - 2 - b, [], []
                for name, base in P.items():
                    c = chain_at(N, base)
                    (c1, x), (_, y) = c.c1_and_slope(rho, b), c.c1_and_slope(rho, p)
                    kappa = x - y
                    mirror.append(abs(x + y) / abs(kappa))
                    near, far = ((c.at(s).c1_and_slope(rho, b)[0] - c.at(s).c1_and_slope(rho, p)[0]) / s for s in STEPS)
                    finite.append(abs((4 * near - far) / 3 / kappa - 1))
                    scale = max(abs(v[st]) for v in rec["c1"][name]["+0.00"].values())
                    recorded = rec["c1"][name]["+0.00"][f"bond{b}"][st]
                    own.append(abs(c.pipeline_c1(rho, b, f71w.DJ_EXTRACT) - recorded) / scale)
                    coarse.append(abs(c1 - recorded) / scale)
                    f = chain_at(N, base, FINE)
                    near, far = (f.pipeline_c1(rho, b, x) for x in STEPS)
                    fine.append(abs((4 * near - far) / 3 - f.c1_and_slope(rho, b)[0]) / scale)
                    fit = next(r["kappa"] for r in rec["analysis"]["records"]
                               if (r["sym"], r["state"], tuple(r["pair"])) == (name, st, (b, p)))
                    slopes.append(kappa)
                    fits.append(fit)
                    if not any(np.array_equal(base, P[other]) for other in itertools.takewhile(lambda m: m != name, P)):
                        kept.append((kappa, fit))                                   # each profile once
                spreads.append((max(slopes) - min(slopes)) / max(map(abs, slopes)))
                print(f"  {st}, bonds ({b}, {p}):  slope " + " ".join(f"{k:9.3f}" for k in slopes)
                      + "   | witness's fit " + " ".join(f"{k:9.3f}" for k in fits), flush=True)
        print(f"  largest relative spread over the profiles: {100 * max(spreads):.0f} %", flush=True)
    wrong = sum(1 for k, f in kept if k * f < 0)
    q = [f / k for k, f in kept]
    print(f"\n  the witness's fit against the slope: {wrong} of {len(kept)} with the other sign, "
          f"fit/slope from {min(q):.2f} to {max(q):.2f}, largest difference {max(abs(k - f) for k, f in kept):.2f}\n")
    check("the mirror: the slopes of c₁ at a bond and at its partner are opposite", np.max(mirror) < 1e-9,
          f"largest |sum|/|difference| {np.max(mirror):.1e}")
    check("D(s)/s at two small s, extrapolated to s = 0, meets the slope", np.max(finite) < 1e-3,
          f"largest relative difference {np.max(finite):.1e}")
    check("the witness's pipeline, at its own step and time grid, gives back its recorded c₁", np.max(own) < 1e-7,
          f"largest difference {np.max(own):.1e} of the largest |c₁|")
    check("the witness's pipeline gives the linearised c₁ as its probe step goes to 0", np.max(fine) < 1e-3,
          f"largest difference {np.max(fine):.1e} of the largest |c₁|; at its own step and time grid {np.max(coarse):.1e}")
    check("the generator of the direction s changes sign under the mirror, exactly, at N = 3, 4, 5", all(flips))


def on_closer_times(finer=(1, 8, 40)):
    """What the slopes owe to the spacing of the sample times."""
    for title, chain_at, profiles in (("F100", along_bonds, f71w.j_sym_profiles), ("F101", along_rates, f71g.gamma_sym_profiles)):
        slope = {f: {} for f in finer}
        for N in (3, 4, 5):
            for (st, rho), b in itertools.product(f71w.probe_states(N).items(), range((N - 1) // 2)):
                for (name, base), f in itertools.product(profiles(N).items(), finer):
                    c = chain_at(N, base, f)
                    slope[f].setdefault((N, st, b), []).append(c.c1_and_slope(rho, b)[1] - c.c1_and_slope(rho, N - 2 - b)[1])
        coarse = np.concatenate(list(slope[1].values()))
        for f in finer:
            spread = [max((max(v) - min(v)) / max(map(abs, v)) for (n, _, _), v in slope[f].items() if n == N) for N in (3, 4, 5)]
            here = np.concatenate(list(slope[f].values()))
            change = here / coarse - 1
            at = abs(change).argmax()
            print(f"  {title}, one sample every {0.4 / f:g}: spread over the profiles {' / '.join(f'{100 * x:.0f}' for x in spread)} % at "
                  f"N = 3 / 4 / 5; against every 0.4 the largest change is {100 * change[at]:+.0f} % (of {coarse[at]:.3f}), "
                  f"{int((here * coarse < 0).sum())} of {len(here)} signs turned", flush=True)


def at_more_couplings():
    """Two rows of the table at couplings it does not hold, on its own sample times and on ten times closer ones."""
    for N, couplings in ((3, (0.8, 0.9, 1.0, 1.1, 1.2)), (5, (0.8, 1.0, 1.2, 1.6, 2.0))):
        rho = f71w.probe_states(N)["psi1+vac"]
        for finer in (1, 10):
            row = []
            for J in couplings:
                c = along_bonds(N, np.full(N - 1, J), finer)
                row.append(c.c1_and_slope(rho, 0)[1] - c.c1_and_slope(rho, N - 2)[1])
            print(f"  N = {N}, psi1+vac, bonds (0, {N - 2}), one sample every {0.4 / finer:g}: "
                  + ", ".join(f"{k:.2f} at J = {J:g}" for J, k in zip(couplings, row)), flush=True)


def levels_move_at_second_order():
    """∂²E/∂s∂J₀ of the three single-excitation levels at N = 3, by second-order perturbation theory."""
    worst = 0.0
    for J in (0.8, 1.0, 1.2):
        def hop(a, b):
            return np.array([[0, a, 0], [a, 0, b], [0, b, 0]], float)
        E, v = np.linalg.eigh(hop(J, J))
        s, b = v.T @ hop(*f71w.j_anti_direction(3)) @ v, v.T @ hop(1, 0) @ v
        got = np.array([sum(2 * s[n, k] * b[k, n] / (E[n] - E[k]) for k in range(3) if k != n) for n in range(3)])
        worst = max(worst, np.abs(got * J - np.array([1, 0, -1]) / np.sqrt(2)).max())
    check("N = 3: the levels −√2·J, 0, +√2·J have the mixed derivatives +1/(√2·J), 0, −1/(√2·J)", worst < 1e-14,
          f"largest difference {worst:.1e}")


def main():
    if sys.argv[1:] in (["times"], ["couplings"]):
        (on_closer_times if sys.argv[1] == "times" else at_more_couplings)()
        return 0
    run("F100: κ_b, the slope of D(b; s) along J_anti at s = 0", along_bonds, f71w.j_sym_profiles, f71w.RESULTS_DIR)
    print("  at N = 3 the valley is the uniform profile 1.2 (two bonds), so three profiles stand there, not four, and count once")
    levels_move_at_second_order()
    print()
    run("F101: κ_γ, the slope of D(b; s) along γ_anti at s = 0", along_rates, f71g.gamma_sym_profiles, f71g.RESULTS_DIR)
    print(f"\n{'ALL CHECKS PASS' if not FAILED else f'{len(FAILED)} CHECK(S) FAILED'}")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
