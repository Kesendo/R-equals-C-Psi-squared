"""
Light dose response per sector
==============================
How each (p, q) sector of the Liouvillian, p and q the numbers of ones in
ket and bra, answers when all dephasing rates grow together:
L(alpha) = L_H + alpha * L_D on the N = 5 Heisenberg chain, J = 1, with the
light concentrated on site 0. gamma is read as light falling on the chain
(hypotheses/GAMMA_IS_LIGHT.md, Tier 4).

Two questions:
  1. The slowest decaying rate of a sector is not proportional to alpha.
     Does it bend because another mode takes over, or because one mode
     bends? The slowest level is followed by its spectral projector, so a
     change of mode shows as a projector that jumps. Its place in a sorted
     list could not show it: the slowest rate stands last in every row.
  2. Which sectors bend most?

Output: results/light_dose_response/light_dose_results.json and .png,
beside this script. Page: experiments/gamma/LIGHT_DOSE_RESPONSE.md
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "light_dose_response")
N = 5
J = 1.0
T2_US = np.array([5.22, 122.70, 243.85, 169.97, 237.57])
GAMMA = (1 / T2_US) / (1 / T2_US).min() * 0.05          # smallest rate 0.05, site 0 takes most of the light
SECTORS = [(1, 1), (2, 2), (0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (1, 4)]
FINE = np.round(np.arange(0.1, 5.0 + 1e-9, 0.005), 3)   # the sweep on which the slowest level is followed
COARSE = np.linspace(0.1, 5.0, 50)                      # the grid of the straight-line fits
FAR = [1, 5, 20, 80]


def ones(x):
    return bin(x).count("1")


def bit(x, site):
    return x >> (N - 1 - site) & 1


def hamiltonian():
    """J * sum over the bonds of XX + YY + ZZ, in the basis of bit strings."""
    d = 2 ** N
    h = np.zeros((d, d))
    for s in range(N - 1):
        for x in range(d):
            if bit(x, s) == bit(x, s + 1):
                h[x, x] += J
            else:
                h[x, x] -= J
                h[x ^ (3 << (N - 2 - s)), x] += 2 * J
    return h


def block(p, q):
    """L_H and L_D on the span of |a><b| with p ones in a and q in b. L_D is diagonal: -2 gamma for every site where a and b differ."""
    h = hamiltonian()
    kets = [x for x in range(2 ** N) if ones(x) == p]
    bras = [x for x in range(2 ** N) if ones(x) == q]
    l_h = -1j * (np.kron(h[np.ix_(kets, kets)], np.eye(len(bras))) - np.kron(np.eye(len(kets)), h[np.ix_(bras, bras)]))
    l_d = np.diag([-2 * sum(GAMMA[s] for s in range(N) if bit(a ^ b, s)) for a in kets for b in bras])
    return l_h, l_d


def slowest(l):
    """The slowest decaying level: its rate, its spectral projector (a conjugate pair counts as one level), its |Im|."""
    w, v = np.linalg.eig(l)
    rate = -w.real
    r = rate[rate > 1e-9].min()
    s = (rate > 1e-9) & (rate < r + 1e-7)
    return r, v[:, s] @ np.linalg.inv(v)[s, :], abs(w[s].imag).max()


def straight(x, y):
    """R^2 of the best straight line."""
    c = np.polyfit(x, y, 1)
    return 1 - np.sum((y - np.polyval(c, x)) ** 2) / np.sum((y - y.mean()) ** 2)


def follow(sector):
    l_h, l_d = block(*sector)
    rates, changes, calm, before = [], [], 1.0, None
    for a in FINE:
        r, proj, im = slowest(l_h + a * l_d)
        if before is not None:
            # 1 if the level goes on, 0 if a different mode has become the slowest
            overlap = abs(np.trace(before[0] @ proj)) / max(np.trace(before[0]).real, np.trace(proj).real)
            if overlap < 0.5:
                changes.append(dict(alpha=float(a), overlap=float(overlap), im_before=round(before[1], 2), im_after=round(im, 2)))
            else:
                calm = min(calm, overlap)
        rates.append(r)
        before = (proj, im)
    rates = np.array(rates)
    last = changes[-1]["alpha"] if changes else FINE[0]
    one = FINE >= last
    return dict(sector=sector, dim=len(l_h), changes=changes, least_overlap_between=float(calm),
                r2_slowest=straight(COARSE, np.interp(COARSE, FINE, rates)),
                one_mode_from=float(last), r2_one_mode=straight(FINE[one], rates[one]),
                far={a: slowest(l_h + a * l_d)[0] for a in FAR}, rates=rates.tolist())


def picture(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5.2))
    far = np.geomspace(0.1, 100, 61)
    for i, r in enumerate(rows):
        p, q = r["sector"]
        style = dict(color=f"C{i}", linestyle="-" if p == q else "--", label=f"({p},{q})")
        if i < 5:
            left.plot(FINE, r["rates"], **style)
            left.plot([c["alpha"] for c in r["changes"]], [r["rates"][int(np.argmin(abs(FINE - c["alpha"])))] for c in r["changes"]], "o", color=f"C{i}")
        l_h, l_d = block(p, q)
        right.loglog(far, [slowest(l_h + a * l_d)[0] for a in far], **style)
    left.set_title("Slowest decaying rate; a dot where another mode takes over")
    right.set_title("Farther out: with as many ones in ket as in bra it comes down again")
    for ax in (left, right):
        ax.set_xlabel("α, the common factor on all rates")
        ax.set_ylabel("slowest decaying rate")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "light_dose_response.png"), dpi=130)


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    print("rates per site:", np.round(GAMMA, 4), "sum", round(GAMMA.sum(), 4))
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as pool:
        rows = list(pool.map(follow, SECTORS))
    print("sector  dim  R² slowest  another mode takes over at      R² of the last mode alone   slowest rate at α = " + ", ".join(map(str, FAR)))
    for r in rows:
        print(f"{r['sector']}  {r['dim']:>3}  {r['r2_slowest']:.3f}       {str([c['alpha'] for c in r['changes']]):<30}  {r['r2_one_mode']:.3f} from α = {r['one_mode_from']:<6}      "
              + "  ".join(f"{r['far'][a]:.3f}" for a in FAR))
    print("largest overlap at a change:", f"{max(c['overlap'] for r in rows for c in r['changes']):.1e}",
          " least overlap at any other step:", f"{min(r['least_overlap_between'] for r in rows):.4f}")
    with open(os.path.join(OUT_DIR, "light_dose_results.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(N=N, J=J, gamma=GAMMA.tolist(), alpha_step=0.005, sectors=[{k: v for k, v in r.items() if k != "rates"} for r in rows]), f, indent=2)
        f.write("\n")
    picture(rows)
    print("written:", OUT_DIR)
