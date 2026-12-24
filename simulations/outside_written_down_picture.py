"""The outside, drawn: what four meetings with a light do to a site, seen from above its ball.

A site starts at |+⟩, on the surface of its ball, and meets lights in |+⟩ along Z, U = exp(−iθ Z⊗Z) with 2θ = π/6. Each
light turns it by 2θ to the left or to the right about the vertical axis; the light, read along its Z, says which.
Three strips, k = 0 … 4 meetings:

  new     each time a new light
  stays   the same light every time
  echo    the same light every time, and the site is turned over (X) after the second meeting; drawn with that turn undone

Dots on the rim: where the site is for each way the lights can be read along Z, the bigger the likelier. The dot at the end
of the line: their mean, the state of the site alone. The number is what that mean has lost of r² = 1.

Before drawing, the site and its lights are written out as one vector, exactly (sympy, 2θ = π/6; the phase common to the
whole is left out), and three things are required: for every reading of the lights the site is on the rim; those places
and their weights are the turns by ±2θ added up; and the mean stands at (√3/2)^k, cos(kπ/6), and home again.

Writes visualizations/outside_written_down_{neon,okabe,brightness}.png.

    python simulations/outside_written_down_picture.py
"""
from __future__ import annotations

import itertools
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

REPO = os.environ.get("OUT_REPO") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_IMG = os.environ.get("OUT_IMG") or os.path.join(REPO, "visualizations")
STEP = sp.pi / 6
TURN = sp.expand_complex(sp.exp(sp.I * STEP))                      # e^{2iθ}
MEETINGS = 4
STRIPS = {"new": "each time\na new light", "stays": "one light\nthat stays", "echo": "one light that stays,\nthe site turned over\nhalfway"}


def written_out(strip: str, k: int):
    """{reading of the lights: (amplitude of the site's 0, of its 1)}, over √(2 · 2^lights)."""
    lights = k if strip == "new" else min(k, 1)
    out = {}
    for bits in itertools.product((0, 1), repeat=lights):
        amp = [sp.Integer(1), sp.Integer(1)]
        for j in range(k):
            if strip == "echo" and j == 2:
                amp.reverse()
            b = bits[j] if strip == "new" else bits[0]
            amp = [sp.expand(a * (TURN if s != b else 1)) for s, a in enumerate(amp)]
        if strip == "echo" and k > 2:
            amp.reverse()
        out[bits] = tuple(amp)
    return out


def dots(strip: str, k: int):
    """[(position on the rim as a complex number, its weight)] and the mean, all exact and checked."""
    table = written_out(strip, k)
    where: dict = {}
    for amp in table.values():
        size = [sp.expand(a * sp.conjugate(a)) for a in amp]
        if size != [1, 1]:
            raise SystemExit(f"{strip}, {k}: a reading leaves the site off the rim")
        spot = sp.nsimplify(sp.expand(amp[1] * sp.conjugate(amp[0])))   # x + iy = 2 ρ₁₀ for this reading
        where[spot] = where.get(spot, 0) + sp.Rational(1, len(table))
    mean = sp.expand(sum(spot * w for spot, w in where.items()))
    closed = {"new": sp.cos(STEP) ** k, "stays": sp.cos(k * STEP), "echo": sp.cos((k if k <= 2 else 4 - k) * STEP)}[strip]
    steps = [k - 2 * j for j in range(k + 1)] if strip == "new" else [k, -k] if strip == "stays" or k <= 2 else [4 - k, k - 4]
    expect: dict = {}
    for j, n in enumerate(steps):
        spot = sp.expand(sp.expand_complex(sp.exp(sp.I * n * STEP)))
        expect[spot] = expect.get(spot, 0) + (sp.binomial(k, j) / sp.Integer(2) ** k if strip == "new" else sp.Rational(1, 2))
    if sp.simplify(mean - closed) != 0 or {sp.simplify(a): w for a, w in where.items()} != {sp.simplify(a): w for a, w in expect.items()}:
        raise SystemExit(f"{strip}, {k}: the dots are not the ones of the written-out state")
    return [(complex(spot), float(w)) for spot, w in where.items()], complex(mean), sp.nsimplify(1 - closed ** 2)


PALETTES = {
    "neon": dict(bg="#080b12", ball="#0c1018", fg="#d8f8ff", edge="#3a7f8c", small="#ffe700", mean="#08f7fe", arm="#b14aed", glow=True),
    "okabe": dict(bg="#ffffff", ball="#f7f7f7", fg="#222222", edge="#8a8a8a", small="#E69F00", mean="#0072B2", arm="#0072B2", glow=False),
    "brightness": dict(bg="#ffffff", ball="#fafafa", fg="#000000", edge="#8a8a8a", small="#b4b4b4", mean="#000000", arm="#555555", glow=False),
}


def draw(scene, name, pal):
    fig, axes = plt.subplots(len(STRIPS), MEETINGS + 1, figsize=(12.4, 8.1), facecolor=pal["bg"])
    fig.subplots_adjust(left=0.155, right=0.99, top=0.885, bottom=0.085, wspace=0.04, hspace=0.26)
    angle = np.linspace(0, 2 * np.pi, 400)
    for row, strip in enumerate(STRIPS):
        for k in range(MEETINGS + 1):
            ax = axes[row, k]
            small, mean, missing = scene[strip, k]
            ax.set_aspect("equal")
            ax.set_xlim(-1.24, 1.24)
            ax.set_ylim(-1.24, 1.24)
            ax.axis("off")
            ax.fill(np.cos(angle), np.sin(angle), color=pal["ball"], zorder=0)
            ax.plot(np.cos(angle), np.sin(angle), color=pal["edge"], lw=1.4, zorder=1)
            ax.plot(0, 0, marker="+", color=pal["edge"], ms=9, mew=1.2, zorder=1)
            ax.plot([0, mean.imag], [0, mean.real], color=pal["arm"], lw=1.6, alpha=0.8, zorder=2)
            for spot, w in small:
                if pal["glow"]:
                    ax.scatter(spot.imag, spot.real, s=1500 * w, color=pal["small"], alpha=0.12, edgecolors="none", zorder=3, clip_on=False)
                ax.scatter(spot.imag, spot.real, s=520 * w, color=pal["small"], edgecolors=pal["fg"], linewidths=0.7, zorder=3,
                           clip_on=False)
            if pal["glow"]:
                ax.scatter(mean.imag, mean.real, s=620, color=pal["mean"], alpha=0.18, edgecolors="none", zorder=4, clip_on=False)
            ax.scatter(mean.imag, mean.real, s=150, color=pal["mean"], edgecolors=pal["bg"], linewidths=1.2, zorder=5, clip_on=False)
            ax.text(0, -1.42, f"{round(float(missing) * 100)} % missing", ha="center", va="center", color=pal["fg"], fontsize=10.5)
            if row == 0:
                ax.text(0, 1.45, "start" if k == 0 else f"{k} meeting" + ("s" if k > 1 else ""), ha="center", va="center", color=pal["fg"], fontsize=11.5)
        axes[row, 0].text(-1.42, 0, STRIPS[strip], ha="right", va="center", color=pal["fg"], fontsize=11.5)
    fig.text(0.5, 0.965, "A site and the lights it meets, seen from above its ball", ha="center", va="center", color=pal["fg"], fontsize=14)
    fig.text(0.5, 0.022, "on the rim: where the site is for each way the lights can be read, the bigger the likelier      "
             "at the end of the line: their mean, the state of the site alone", ha="center", va="center", color=pal["fg"], fontsize=10.5)
    path = os.path.join(OUT_IMG, f"outside_written_down_{name}.png")
    fig.savefig(path, dpi=150, facecolor=pal["bg"])
    plt.close(fig)
    print("wrote", path)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    scene = {(strip, k): dots(strip, k) for strip in STRIPS for k in range(MEETINGS + 1)}
    for strip in STRIPS:
        print(f"{strip:6s} missing:", ", ".join(str(scene[strip, k][2]) for k in range(MEETINGS + 1)))
    for name, pal in PALETTES.items():
        draw(scene, name, pal)


if __name__ == "__main__":
    main()
