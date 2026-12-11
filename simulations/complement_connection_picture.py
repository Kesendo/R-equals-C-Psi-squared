"""The complement connection drawn: four small hopping graphs, one per outcome of Theorem 2.

Draws the picture that docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md describes in words
(What this is about, second paragraph): the bitstrings as vertices, an edge where H moves one into
the other (the hopping graph), and flipping every bit carrying an edge x–y to x̄–ȳ (its complement
image). Every site stands in Z light at one rate. A component of the joined graph is good when
(i) the two entries on each edge have the same size, (ii) each vertex has the diagonal entry of its
complement, and (iii) the ratios multiply to 1 around every loop. The near end counts the
components of the hopping graph, the far end the good components, and the palindrome holds
exactly when the two are equal.

The four rows, each taken from the proof itself:
  good        the Heisenberg chain of three sites, no field (the canonical case, N + 1 at both ends)
  (i)         H = X₀ + X₀Z₁ on two sites (the gate's pinned row: 3 components, 2 joined, none good)
  (ii)        the same chain with a Z field on site 0 (Theorem 1: any Z field breaks)
  (iii)       the same chain with an X field on site 0 and a Y field on site 1 (Theorem 1: X and Y
              fields together break; the loop is Theorem 8's walk ∅ → e_a → e_b → ∅)

Before anything is drawn, each row is read three ways and the script stops if they disagree; the
two counts are read by the first two, the verdict near = far by all three:
  1. the graph: components of the hopping graph and good components of the joined graph, the
     entries held as Gaussian integers of Python ints and every condition, the loop's included,
     checked by integer multiplication (d carried as a quotient num/den, compared crosswise);
  2. linear algebra: the near end as the nullity of D ↦ [H, D] on diagonal D, the far end as the
     nullity of D ↦ [H, X^⊗N·D], both by exact rank over the Gaussian rationals (a sympy
     DomainMatrix over QQ_I: elimination in exact field arithmetic, each pivot tested for zero
     exactly);
  3. the spectrum: the characteristic polynomial p of the generator, exact over the Gaussian
     integers, against p(−x − 2σ); the spectrum is paired about −σ exactly when the two agree.

Each drawn row must also fail exactly the condition its panel names, and two rows that are not drawn,
triangles whose hops include 3 + 4i (ratios that are not ±1 or ±i), are read the same three ways
first.

Writes simulations/results/complement_connection_picture/panels.json and three images,
visualizations/complement_connection_{neon,okabe,brightness}.png. The layout (rows by number of
ones, so that flipping every bit is the half-turn of the drawing), the colours and the choice of
J = 1, γ = 1 and unit fields are drawing choices; no verdict depends on them beyond being nonzero.

    python simulations/complement_connection_picture.py
"""
from __future__ import annotations

import itertools
import json
import os
import sys

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.domains import QQ_I, ZZ_I

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OUT_DATA = os.path.join(HERE, "results", "complement_connection_picture")
OUT_IMG = os.path.join(REPO, "visualizations")

# ----------------------------------------------------------------------
# Pauli strings, big-endian: site 0 is the leftmost Kronecker factor and the leftmost bit of a
# label, so the label of basis index i is format(i, f"0{N}b").
# ----------------------------------------------------------------------
P = {
    "I": np.array([[1, 0], [0, 1]], dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}


def string_op(word: str) -> np.ndarray:
    out = np.array([[1]], dtype=complex)
    for letter in word:
        out = np.kron(out, P[letter])
    return out


def hamiltonian(N: int, terms: list[tuple[float, str]]) -> np.ndarray:
    H = np.zeros((2 ** N, 2 ** N), dtype=complex)
    for c, word in terms:
        if len(word) != N:
            raise ValueError(f"{word} is not a string on {N} sites")
        H = H + c * string_op(word)
    return H


def heisenberg_chain_terms(N: int, J: int = 1) -> list[tuple[float, str]]:
    terms = []
    for b in range(N - 1):
        for letter in "XYZ":
            w = ["I"] * N
            w[b] = letter
            w[b + 1] = letter
            terms.append((J, "".join(w)))
    return terms


def field(N: int, site: int, letter: str, h: int = 1) -> tuple[float, str]:
    w = ["I"] * N
    w[site] = letter
    return (h, "".join(w))


ROWS = [
    {
        "key": "good",
        "title": "good: every component passes",
        "N": 3,
        "terms": heisenberg_chain_terms(3),
        "h_text": "H = Heisenberg chain, no field",
        "expect": (4, 4, True),
        "fails": set(),
    },
    {
        "key": "moduli",
        "title": "(i) the two entries differ in size",
        "N": 2,
        "terms": [(1, "XI"), (1, "XZ")],
        "h_text": "H = X₀ + X₀Z₁",
        "expect": (3, 0, False),
        "fails": {"i"},
    },
    {
        "key": "diagonal",
        "title": "(ii) a vertex and its complement differ on the diagonal",
        "N": 3,
        "terms": heisenberg_chain_terms(3) + [field(3, 0, "Z")],
        "h_text": "H = Heisenberg chain + Z₀",
        "expect": (4, 0, False),
        "fails": {"ii"},
    },
    {
        "key": "holonomy",
        "title": "(iii) a loop whose ratios multiply to −1",
        "N": 3,
        "terms": heisenberg_chain_terms(3) + [field(3, 0, "X"), field(3, 1, "Y")],
        "h_text": "H = Heisenberg chain + X₀ + Y₁",
        "expect": (1, 0, False),
        "fails": {"iii"},
        "loop": ["000", "100", "010"],
    },
]


def hop_bond(N: int, i: int, j: int, k: complex) -> list[tuple[float, str]]:
    """A hop with K-entry k = 2(J − iD) between sites i and j: J(XX + YY) + D(XY − YX)."""
    J, D = k.real / 2, -k.imag / 2

    def w(a, b):
        s_ = ["I"] * N
        s_[i], s_[j] = a, b
        return "".join(s_)
    return [(J, w("X", "X")), (J, w("Y", "Y")), (D, w("X", "Y")), (-D, w("Y", "X"))]


# Checked, not drawn: ratios that are not units, so that the exact arithmetic of the first reading
# is exercised. A triangle of hops 3 + 4i, 3 + 4i and −7 + 24i has a real loop product (flux 0) and
# pairs; with 3 + 4i on the third bond the product is not real (Theorem 8) and it breaks.
CHECK_ROWS = [
    {"key": "flux 0", "N": 3, "expect": (4, 4, True),
     "terms": hop_bond(3, 0, 1, 3 + 4j) + hop_bond(3, 1, 2, 3 + 4j) + hop_bond(3, 0, 2, -7 + 24j)},
    {"key": "flux", "N": 3, "expect": (4, 2, False),
     "terms": hop_bond(3, 0, 1, 3 + 4j) + hop_bond(3, 1, 2, 3 + 4j) + hop_bond(3, 0, 2, 3 + 4j)},
]


# ----------------------------------------------------------------------
# Route 1: the graph (Theorem 2 read directly).
# ----------------------------------------------------------------------
def components(n: int, edges: set[tuple[int, int]]) -> list[list[int]]:
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    groups: dict[int, list[int]] = {}
    for v in range(n):
        groups.setdefault(find(v), []).append(v)
    return sorted(groups.values(), key=min)


def gauss(z: complex) -> tuple[int, int]:
    """An entry as a Gaussian integer (re, im) of Python ints; refuse anything else rather than
    round it. Every product and comparison below is then integer arithmetic, exact at any size."""
    if z.real != round(z.real) or z.imag != round(z.imag):
        raise ValueError(f"entry {z} is not a Gaussian integer")
    return (int(round(z.real)), int(round(z.imag)))


def gmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gnorm(a: tuple[int, int]) -> int:
    return a[0] * a[0] + a[1] * a[1]


UNITS = {(1, 0): "1", (-1, 0): "−1", (0, 1): "i", (0, -1): "−i"}


def unit_ratio(a: tuple[int, int], b: tuple[int, int]) -> str | None:
    """The ratio a/b when it is one of ±1, ±i (a == u·b exactly), else None."""
    for u, name in UNITS.items():
        if gmul(u, b) == a:
            return name
    return None


def read_graph(N: int, H: np.ndarray) -> dict:
    d = 2 ** N
    full = d - 1
    comp = lambda x: full ^ x  # noqa: E731
    G = [[gauss(H[x, y]) for y in range(d)] for x in range(d)]
    hop = {(min(x, y), max(x, y)) for x in range(d) for y in range(d) if x != y and G[x][y] != (0, 0)}
    image = {(min(comp(x), comp(y)), max(comp(x), comp(y))) for (x, y) in hop}
    joined = hop | image
    near_comps = components(d, hop)
    joined_comps = components(d, joined)

    bad_edges, bad_vertices = [], []
    good = []
    failed: set[str] = set()
    for C in joined_comps:
        Cset = set(C)
        ok = True
        # (ii) the diagonal at every vertex
        for x in C:
            if G[x][x] != G[comp(x)][comp(x)]:
                ok = False
                failed.add("ii")
                bad_vertices.append(x)
        # (i) equal sizes on every edge: squared moduli, integers
        edges_C = [(x, y) for (x, y) in joined if x in Cset]
        sizes_agree = True
        for (x, y) in edges_C:
            if gnorm(G[x][y]) != gnorm(G[comp(x)][comp(y)]):
                ok = False
                sizes_agree = False
                failed.add("i")
                bad_edges.append((x, y))
        # (iii) flatness, read wherever the sizes agree (the ratios exist there): carry
        # d = num/den along a spanning tree by d_y = d_x·a/b (a = H_xy, b = H_x̄ȳ), then test
        # d_y·b = d_x·a on every edge, cross-multiplied
        if sizes_agree:
            num = {C[0]: (1, 0)}
            den = {C[0]: (1, 0)}
            frontier = [C[0]]
            adj: dict[int, list[int]] = {}
            for (x, y) in edges_C:
                adj.setdefault(x, []).append(y)
                adj.setdefault(y, []).append(x)
            while frontier:
                x = frontier.pop()
                for y in adj.get(x, []):
                    if y not in num:
                        num[y] = gmul(num[x], G[x][y])
                        den[y] = gmul(den[x], G[comp(x)][comp(y)])
                        frontier.append(y)
            for (x, y) in edges_C:
                for (u, v) in ((x, y), (y, x)):
                    a, b = G[u][v], G[comp(u)][comp(v)]
                    # num_v/den_v · b == num_u/den_u · a  ⟺  num_v·den_u·b == num_u·den_v·a
                    if gmul(gmul(num[v], den[u]), b) != gmul(gmul(num[u], den[v]), a):
                        ok = False
                        failed.add("iii")
        good.append(ok)
    return {
        "hop": sorted(hop),
        "image_only": sorted(image - hop),
        "near_components": near_comps,
        "joined_components": joined_comps,
        "good": good,
        "near": len(near_comps),
        "far": sum(good),
        "bad_edges": sorted(set(bad_edges)),
        "bad_vertices": sorted(set(bad_vertices)),
        "failed": failed,
    }


def loop_ratios(N: int, H: np.ndarray, labels: list[str]) -> tuple[list[str], bool]:
    """The ratio H_xy/H_x̄ȳ on each step of a closed walk, each required to be a unit, and whether
    their product is −1 (∏a == −∏b, integer arithmetic)."""
    full = 2 ** N - 1
    idx = [int(s_, 2) for s_ in labels]
    names, pa, pb = [], (1, 0), (1, 0)
    for a_, b_ in zip(idx, idx[1:] + idx[:1]):
        a, b = gauss(H[a_, b_]), gauss(H[full ^ a_, full ^ b_])
        if a == (0, 0) or b == (0, 0):
            raise SystemExit(f"step {a_}→{b_} of {labels} is not an edge carrying two entries")
        name = unit_ratio(a, b)
        if name is None:
            raise SystemExit(f"ratio on {labels} is not a unit")
        names.append(name)
        pa, pb = gmul(pa, a), gmul(pb, b)
    return names, pa == gmul((-1, 0), pb)


# ----------------------------------------------------------------------
# Route 2: exact nullities of the two linear maps.
# ----------------------------------------------------------------------
def to_sympy(z: complex):
    re_, im_ = gauss(z)
    return sp.Integer(re_) + sp.I * sp.Integer(im_)


def exact_nullities(N: int, H: np.ndarray) -> tuple[int, int]:
    d = 2 ** N
    XN = string_op("X" * N)
    near_cols, far_cols = [], []
    for z in range(d):
        E = np.zeros((d, d), dtype=complex)
        E[z, z] = 1
        near_cols.append((H @ E - E @ H).flatten())
        W = XN @ E
        far_cols.append((H @ W - W @ H).flatten())
    def rank(cols):
        rows = [[QQ_I.convert(ZZ_I(*gauss(col[i]))) for col in cols] for i in range(len(cols[0]))]
        return DomainMatrix(rows, (len(rows), len(cols)), QQ_I).rank()
    return d - rank(near_cols), d - rank(far_cols)


# ----------------------------------------------------------------------
# Route 3: the spectrum, through the exact characteristic polynomial of the generator.
# ----------------------------------------------------------------------
def generator(N: int, H: np.ndarray, gamma: int = 1) -> np.ndarray:
    d = 2 ** N
    Id = np.eye(d, dtype=complex)
    L = -1j * (np.kron(H, Id) - np.kron(Id, H.T))
    for k in range(N):
        w = ["I"] * N
        w[k] = "Z"
        Zk = string_op("".join(w))
        L = L + gamma * (np.kron(Zk, Zk.conj()) - np.eye(d * d))
    return L


def spectrum_pairs(N: int, H: np.ndarray, gamma: int = 1) -> bool:
    L = generator(N, H, gamma)
    n = L.shape[0]
    rows = [[ZZ_I(*gauss(L[i, j])) for j in range(n)] for i in range(n)]
    coeffs = DomainMatrix(rows, (n, n), ZZ_I).charpoly()
    x = sp.Symbol("x")
    p = sp.Poly([ZZ_I.to_sympy(c) for c in coeffs], x)
    sigma = N * gamma
    q = sp.Poly(sp.expand(p.as_expr().subs(x, -x - 2 * sigma)), x)
    return sp.expand(p.as_expr() - q.as_expr()) == 0


def read_three_ways(row: dict):
    N = row["N"]
    H = hamiltonian(N, row["terms"])
    g = read_graph(N, H)
    near2, far2 = exact_nullities(N, H)
    pairs = spectrum_pairs(N, H)
    print(f"[{row['key']:9s}] graph near {g['near']} far {g['far']} | "
          f"rank near {near2} far {far2} | spectrum pairs: {pairs}")
    if (g["near"], g["far"]) != (near2, far2):
        raise SystemExit(f"{row['key']}: graph and rank disagree")
    if (g["near"] == g["far"]) != pairs:
        raise SystemExit(f"{row['key']}: the count and the spectrum disagree")
    if (g["near"], g["far"], pairs) != row["expect"]:
        raise SystemExit(f"{row['key']}: expected {row['expect']}")
    return N, H, g, pairs


def read_all() -> list[dict]:
    for row in CHECK_ROWS:
        read_three_ways(row)
    out = []
    for row in ROWS:
        N, H, g, pairs = read_three_ways(row)
        if g["failed"] != row["fails"]:
            raise SystemExit(f"{row['key']}: conditions failing {sorted(g['failed'])}, "
                             f"the panel's title says {sorted(row['fails'])}")
        rec = {k: row[k] for k in ("key", "title", "N", "h_text")}
        rec["terms"] = [[c, w] for c, w in row["terms"]]
        rec.update({k: g[k] for k in ("hop", "image_only", "near_components", "joined_components",
                                       "good", "near", "far", "bad_edges", "bad_vertices")})
        rec["pairs"] = pairs
        if "loop" in row:
            names, minus_one = loop_ratios(N, H, row["loop"])
            print(f"            loop {' → '.join(row['loop'] + row['loop'][:1])}: ratios "
                  f"{', '.join(names)}; product −1: {minus_one}")
            if not minus_one:
                raise SystemExit("holonomy row: loop product is not −1")
            rec["loop"] = row["loop"]
            rec["loop_ratios"] = names
        if row["key"] == "moduli":
            full = 2 ** N - 1
            (x, y), = g["hop"]
            rec["edge_entries"] = [list(gauss(H[x, y])), list(gauss(H[full ^ x, full ^ y]))]
        # diagonal entries, for the drawing of row (ii)
        rec["diag"] = [H[x, x].real for x in range(2 ** N)]
        out.append(rec)
    return out


# ----------------------------------------------------------------------
# Drawing. Three palettes; what separates good from failing is carried by line style and width as
# well as colour, so the brightness-only version reads the same.
# ----------------------------------------------------------------------
PALETTES = {
    "neon": dict(bg="#080b12", panel="#0c1018", fg="#7ef9ff", title="#39ff14", good="#08f7fe",
                 fail="#fe53bb", accent="#ffe700", faint="#3a5560", vfill="#0c1018", glow=True),
    "okabe": dict(bg="#ffffff", panel="#ffffff", fg="#222222", title="#222222", good="#0072B2",
                  fail="#D55E00", accent="#E69F00", faint="#b0b0b0", vfill="#ffffff", glow=False),
    "brightness": dict(bg="#ffffff", panel="#ffffff", fg="#000000", title="#000000", good="#8c8c8c",
                       fail="#000000", accent="#000000", faint="#c8c8c8", vfill="#ffffff", glow=False),
}


def layout(N: int) -> dict[int, tuple[float, float]]:
    """Rows by number of ones; inside a row, descending index, centred. Then x ↦ x̄ (index
    2^N − 1 − x) reverses the order and moves row k to row N − k: the half-turn of the drawing
    about (0, N/2). The N = 2 drawing is lifted by ½ so that every panel turns about one height."""
    pos = {}
    lift = (3 - N) / 2
    for k in range(N + 1):
        row = sorted((x for x in range(2 ** N) if bin(x).count("1") == k), reverse=True)
        for p, x in enumerate(row):
            pos[x] = (p - (len(row) - 1) / 2, k + lift)
    full = 2 ** N - 1
    for x, (px, py) in pos.items():
        cx, cy = pos[full ^ x]
        if (cx, cy) != (-px, 2 * (N / 2 + lift) - py):
            raise SystemExit("layout is not a half-turn")
    return pos


def draw_edge(ax, a, b, color, lw, ls, glow, z=2):
    xs, ys = [a[0], b[0]], [a[1], b[1]]
    if glow:
        for i in range(5, 0, -1):
            ax.plot(xs, ys, color=color, lw=lw + 7 * i / 5, alpha=0.05, ls=ls,
                    solid_capstyle="round", zorder=z - 0.1)
    ax.plot(xs, ys, color=color, lw=lw, ls=ls, solid_capstyle="round", zorder=z)


def draw_panel(ax, rec: dict, pal: dict, first: bool):
    N = rec["N"]
    pos = layout(N)
    label = lambda x: format(x, f"0{N}b")  # noqa: E731
    bad_e = {tuple(e) for e in rec["bad_edges"]}
    bad_v = set(rec["bad_vertices"])
    loop_edges = set()
    if "loop" in rec:
        idx = [int(s, 2) for s in rec["loop"]]
        for a, b in zip(idx, idx[1:] + idx[:1]):
            loop_edges.add((min(a, b), max(a, b)))

    ax.set_facecolor(pal["panel"])
    ax.set_xlim(-2.3, 2.3)
    ax.set_ylim(-1.15, 3.75)
    ax.set_aspect("equal")
    ax.axis("off")

    # edges of H (solid) and complement images that H lacks (dashed)
    for (x, y) in rec["hop"]:
        failing = (x, y) in bad_e
        on_loop = (x, y) in loop_edges
        color = pal["fail"] if failing else (pal["accent"] if on_loop else pal["good"])
        lw = 4.2 if (failing or on_loop) else 1.8
        draw_edge(ax, pos[x], pos[y], color, lw, "-", pal["glow"])
    for (x, y) in rec["image_only"]:
        color = pal["fail"] if (x, y) in bad_e else pal["good"]
        lw = 4.2 if (x, y) in bad_e else 1.8
        draw_edge(ax, pos[x], pos[y], color, lw, (0, (2.2, 1.6)), pal["glow"])

    # vertices
    for x, (px, py) in pos.items():
        failing = x in bad_v
        ec = pal["fail"] if failing else pal["good"]
        ax.scatter([px], [py], s=980, color=pal["vfill"], edgecolors=ec,
                   linewidths=3.6 if failing else 1.6, zorder=4)
        if failing:
            ax.scatter([px], [py], s=1500, facecolors="none", edgecolors=ec,
                       linewidths=1.2, zorder=4)
        ax.text(px, py, label(x), ha="center", va="center", fontsize=10.5,
                color=pal["fg"], family="monospace", zorder=5)

    key = rec["key"]
    if key == "diagonal":
        for x, (px, py) in pos.items():
            ax.text(px + 0.33, py + 0.27, f"{rec['diag'][x]:+.0f}".replace("-", "−"), fontsize=9.5,
                    color=pal["fail"], ha="left", va="bottom", zorder=6)
    if key == "moduli":
        (x, y), = rec["hop"]
        (u, v), = rec["image_only"]
        mx, my = (pos[x][0] + pos[y][0]) / 2, (pos[x][1] + pos[y][1]) / 2
        def gtext(z):
            re_, im_ = z
            if im_ == 0:
                return f"{re_}".replace("-", "−")
            return f"{re_}{im_:+d}i".replace("-", "−")
        e_hop, e_img = rec["edge_entries"]
        ax.text(mx - 0.12, my - 0.12, f"entry {gtext(e_hop)}", fontsize=10, color=pal["fail"],
                ha="right", va="top")
        mx, my = (pos[u][0] + pos[v][0]) / 2, (pos[u][1] + pos[v][1]) / 2
        ax.text(mx + 0.12, my + 0.12, f"entry {gtext(e_img)}", fontsize=10, color=pal["fail"],
                ha="left", va="bottom")
    if key == "holonomy":
        idx = [int(s, 2) for s in rec["loop"]]
        ratios = {}
        for (a, b), name in zip(zip(idx, idx[1:] + idx[:1]), rec["loop_ratios"]):
            ratios[(a, b)] = f"×({name})" if name.startswith("−") else f"×{name}"
        centre = np.mean([pos[i] for i in idx], axis=0)
        for a, b in zip(idx, idx[1:] + idx[:1]):
            pa, pb = np.array(pos[a]), np.array(pos[b])
            arr = FancyArrowPatch(tuple(pa + 0.42 * (pb - pa)), tuple(pa + 0.62 * (pb - pa)),
                                  arrowstyle="-|>", mutation_scale=18, color=pal["accent"],
                                  lw=0, zorder=3)
            ax.add_patch(arr)
            m = (pa + pb) / 2
            out = m - centre
            off = 0.3 * out / np.linalg.norm(out)
            ax.text(m[0] + off[0], m[1] + off[1], ratios[(a, b)], fontsize=10.5,
                    color=pal["accent"], ha="center", va="center", zorder=6)
    if first:
        cx, cy = 0.0, 1.5
        ax.scatter([cx], [cy], s=26, color=pal["fg"], zorder=6, marker="+")
        ax.text(1.55, 1.5, "flipping every bit\n= half-turn about +", fontsize=8.5,
                color=pal["fg"], ha="center", va="center")

    verdict = "the spectrum pairs" if rec["pairs"] else "the spectrum breaks"
    ax.text(0, -0.78, f"near {rec['near']} · far {rec['far']}: {verdict}", ha="center",
            va="center", fontsize=11.5, color=pal["fg"] if rec["pairs"] else pal["fail"],
            weight="bold")
    ax.text(0, 3.58, rec["h_text"], ha="center", va="center", fontsize=10.5, color=pal["fg"])
    ax.set_title(rec["title"], fontsize=12, color=pal["title"], pad=4)


def draw(panels: list[dict], name: str, pal: dict):
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 12.0), facecolor=pal["bg"])
    for i, (ax, rec) in enumerate(zip(axes.flat, panels)):
        draw_panel(ax, rec, pal, first=(i == 0))
    fig.suptitle("The complement connection: Z light on every site; solid = an entry of H, "
                 "dashed = a complement image H lacks",
                 fontsize=12.5, color=pal["fg"], y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    path = os.path.join(OUT_IMG, f"complement_connection_{name}.png")
    fig.savefig(path, dpi=150, facecolor=pal["bg"])
    plt.close(fig)
    print("wrote", os.path.relpath(path, REPO))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    panels = read_all()
    os.makedirs(OUT_DATA, exist_ok=True)
    with open(os.path.join(OUT_DATA, "panels.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(panels, f, indent=1, ensure_ascii=False)
    print("gate passed; data written")
    for name, pal in PALETTES.items():
        draw(panels, name, pal)
