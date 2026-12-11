"""The README's palindrome drawn: the spectrum of a Heisenberg chain, every eigenvalue joined to its partner.

README §2 states it: for every eigenvalue λ of the generator there is a partner at −λ̄ − 2σ
(σ = Σγ, the summed rates), the pairing that keeps the frequency. This draws it for the open
Heisenberg chain H = J·Σ(XX + YY + ZZ) with every site in Z light at one rate γ, the generator
L(ρ) = −i[H, ρ] + Σ_l γ(Z_l ρ Z_l − ρ), whose rates run from 0 to 2σ = 2Nγ about the centre −σ.

Before drawing, one check and two readings:
  1. Π·L·Π⁻¹ + L + 2σ·I = 0 entry by entry, every entry compared with zero: L and −L − 2σ are
     similar, so the spectrum is paired. The comparison is exact because J and γ are required to
     be multiples of 2⁻²⁰ of size at most 2¹⁰ (J ≠ 0, γ > 0) and 2 ≤ N ≤ 6: every entry of L,
     every product with the Pauli basis and every partial sum is then a multiple of 2⁻²⁰ below 2³⁰,
     inside the 53 bits of a double; the division by 2^N is a shift, after which the values are
     multiples of 2^−(20+N) below 2^(30−N). Other inputs are refused before anything is built.
  2. The computed eigenvalues matched to computed partners −λ̄ − 2σ (an optimal assignment): the
     largest distance is printed as the eigensolver's reading, not a gate.
  3. The eigenvalues within 10⁻⁹ of each end, λ = 0 and λ = −2σ, counted, with the distance to
     the next eigenvalue printed beside the count; a reading, against F4's N + 1 at 0 and, by
     F158, as many at −2σ as at 0. It holds only where the slow modes stay outside the window; where
     J²/(γN²) is below 10⁻⁶ they can fall inside it, and the script then says so.

Each pair is drawn as a horizontal chord from λ to −λ̄ − 2σ, so every chord's midpoint lies on
the centre line Re λ = −σ; an eigenvalue on that line is its own partner.

Writes the eigenvalues to simulations/results/readme_palindrome_picture/spectrum_N{N}.csv and
visualizations/readme_palindrome_N{N}_{neon,okabe,brightness}.png (the README's figure); other J or γ
add _J{J}_g{γ} to both names, so a trial never overwrites it.
N, J and γ are drawing choices (defaults N = 5, J = 1, γ = 1/4).

    python simulations/readme_palindrome_picture.py [--N 5] [--J 1] [--gamma 0.25]
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import framework as fw  # noqa: E402

OUT_DATA = os.path.join(HERE, "results", "readme_palindrome_picture")
OUT_IMG = os.path.join(REPO, "visualizations")


def exact_input(v: float) -> bool:
    """A multiple of 2⁻²⁰ of size at most 2¹⁰ (see the module docstring for why that suffices)."""
    v = float(v)
    return abs(v) <= 2 ** 10 and v * 2 ** 20 == round(v * 2 ** 20)


def build(N: int, J: float, gamma: float):
    chain = fw.ChainSystem(N, gamma_0=gamma, J=J, topology="chain", H_type="heisenberg")
    L = fw.lindbladian_z_dephasing(chain.H, [gamma] * N)
    return chain, L


def refuse_inexact(N: int, J: float, gamma: float) -> None:
    if not (exact_input(J) and exact_input(gamma) and J != 0 and gamma > 0 and 2 <= N <= 6):
        raise SystemExit("J ≠ 0 and γ > 0 must be multiples of 2⁻²⁰ of size at most 2¹⁰, and "
                         "2 ≤ N ≤ 6, for the entry-by-entry check to be exact")


def check_exact(N: int, J: float, gamma: float, L: np.ndarray) -> None:
    refuse_inexact(N, J, gamma)
    R = fw.palindrome_residual(L, N * gamma, N)
    nz = int(np.count_nonzero(R))
    print(f"Π·L·Π⁻¹ + L + 2σ·I: {nz} nonzero entries of {R.size}")
    if nz != 0:
        raise SystemExit("Π does not carry L to −L − 2σ entry by entry")


def partner_distance(ev: np.ndarray, sigma: float) -> float:
    partner = -ev.conj() - 2 * sigma
    cost = np.abs(ev[:, None] - partner[None, :])
    row, col = linear_sum_assignment(cost)
    return float(cost[row, col].max())


def end_counts(ev: np.ndarray, sigma: float, within: float = 1e-9):
    out = []
    for end in (0.0, -2 * sigma):
        dist = np.abs(ev - end)
        near = dist < within
        rest = dist[~near]
        out.append((end, int(near.sum()), float(rest.min()) if rest.size else float("nan")))
    return out


PALETTES = {
    "neon": dict(bg="#080b12", panel="#0c1018", fg="#7ef9ff", grid="#15303a", dot="#08f7fe",
                 chord="#b14aed", centre="#ffe700", ends="#3a5560", glow=True),
    "okabe": dict(bg="#ffffff", panel="#ffffff", fg="#222222", grid="#e6e6e6", dot="#0072B2",
                  chord="#CC79A7", centre="#D55E00", ends="#b0b0b0", glow=False),
    "brightness": dict(bg="#ffffff", panel="#ffffff", fg="#000000", grid="#eeeeee", dot="#000000",
                       chord="#9a9a9a", centre="#000000", ends="#c8c8c8", glow=False),
}


def draw(ev, N, J, gamma, name, pal, tag):
    sigma = N * gamma
    fig, ax = plt.subplots(figsize=(11, 8.5), facecolor=pal["bg"])
    ax.set_facecolor(pal["panel"])
    for sp_ in ax.spines.values():
        sp_.set_color(pal["fg"])
    ax.tick_params(colors=pal["fg"])
    ax.grid(True, color=pal["grid"], lw=0.6)

    for lam in ev:  # each chord from λ to −λ̄ − 2σ; its partner draws the same chord back
        x0, x1 = lam.real, -lam.real - 2 * sigma
        ax.plot([x0, x1], [lam.imag, lam.imag], color=pal["chord"], lw=0.8, alpha=0.35, zorder=1)

    if pal["glow"]:
        for k in range(4, 0, -1):
            ax.scatter(ev.real, ev.imag, s=10 * (1 + 6 * k / 4), color=pal["dot"],
                       alpha=0.04, edgecolors="none", zorder=2)
    ax.scatter(ev.real, ev.imag, s=10, color=pal["dot"], edgecolors="none", zorder=3,
               label="an eigenvalue λ")
    ax.axvline(-sigma, color=pal["centre"], lw=1.8, ls=(0, (6, 3)), zorder=4,
               label=f"centre Re λ = −Σγ = −{sigma!r}")
    for xv in (0.0, -2 * sigma):
        ax.axvline(xv, color=pal["ends"], lw=1.0, zorder=0)
    ax.plot([], [], color=pal["chord"], lw=1.2, label="λ joined to −λ̄ − 2Σγ (same frequency)")

    ax.set_xlabel("Re λ   (rate of fading; 0 at the right, −2Σγ at the left)", color=pal["fg"])
    ax.set_ylabel("Im λ   (frequency)", color=pal["fg"])
    ax.set_title(f"Heisenberg chain, N = {N}, J = {J!r}, Z-dephasing at γ = {gamma!r} on every site: "
                 f"{len(ev)} eigenvalues", color=pal["fg"], fontsize=12)
    leg = ax.legend(loc="upper left", fontsize=9, facecolor=pal["panel"], edgecolor=pal["grid"],
                    labelcolor=pal["fg"], framealpha=0.9)
    leg.set_zorder(10)
    fig.tight_layout()
    path = os.path.join(OUT_IMG, f"readme_palindrome_N{N}{tag}_{name}.png")
    fig.savefig(path, dpi=150, facecolor=pal["bg"])
    plt.close(fig)
    print("wrote", os.path.relpath(path, REPO))


def main():
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=5)
    ap.add_argument("--J", type=float, default=1.0)
    ap.add_argument("--gamma", type=float, default=0.25)
    a = ap.parse_args()
    N, J, gamma = a.N, a.J, a.gamma
    refuse_inexact(N, J, gamma)
    tag = "" if (J, gamma) == (1.0, 0.25) else f"_J{J!r}_g{gamma!r}"
    _, L = build(N, J, gamma)
    check_exact(N, J, gamma, L)
    ev = np.linalg.eigvals(L)
    dmax = partner_distance(ev, N * gamma)
    print(f"{len(ev)} eigenvalues; largest distance to a computed partner −λ̄ − 2σ: {dmax:.1e} "
          f"(the eigensolver's reading)")
    counts = end_counts(ev, N * gamma)
    for end, count, gap in counts:
        end_txt = f"{end:g}".replace("-", "−")
        source = f"F4: N + 1 = {N + 1}" if end == 0 else f"F158: as many as at 0, {counts[0][1]}"
        print(f"within 1e-9 of λ = {end_txt}: {count} eigenvalues ({source}); "
              f"the next one {gap:.3g} away")
    if J * J / (gamma * N * N) < 1e-6:
        print("   J²/(γN²) is below 1e-6: the slowest modes scale with it and may fall inside the "
              "1e-9 window, so these counts may not separate them from the ends")
    os.makedirs(OUT_DATA, exist_ok=True)
    with open(os.path.join(OUT_DATA, f"spectrum_N{N}{tag}.csv"), "w", encoding="utf-8",
              newline="\n") as f:
        f.write(f"# Heisenberg chain N={N} J={J!r} gamma={gamma!r} sigma={N * gamma!r} "
                f"center={-N * gamma!r}\n")
        f.write("Re,Im\n")
        for lam in ev:
            f.write(f"{float(lam.real)!r},{float(lam.imag)!r}\n")
    for name, pal in PALETTES.items():
        draw(ev, N, J, gamma, name, pal, tag)


if __name__ == "__main__":
    main()
