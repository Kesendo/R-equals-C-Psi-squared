"""Spacing statistics of the open XY chain's Spin(4) components under Z light, and the constructions behind them.

Used by one_seat_spacings.py (experiments/seats/THE_SPACINGS_AT_ONE_LIT_SEAT.md).

The spectra come from the C# solver `block-spectrum --refine spin4` (XyChainSpin4Spectrum): one CSV row per eigenvalue
of each component (two_j_eta, two_j_spin, dimension, multiplicity, from_fold, re, im) and a log whose component lines
give the route and, for the reflection's routes, the size NPlus of the R = +1 half, whose rows come first.

The statistic is the complex spacing ratio (Sa, Ribeiro and Prosen 2020), z = (NN - l)/(NNN - l) over each 1e-9
cluster once (as compute/RCPsiSquared.Core/Numerics/ComplexSpacingRatio.cs), read on a fundamental domain of each piece: the
upper half plane where the piece is closed under conjugation, one side of the centre line Re l = -sigma where it is
closed under l -> -2 sigma - conj(l). The z's are pooled over pieces, never raw eigenvalues over pieces.
"""
import csv
import gzip
import os
import re
from math import gcd

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

CLUSTER_DECIMALS = 9


# ---------------------------------------------------------------- the statistic

def representatives(z):
    z = np.asarray(z, dtype=complex)
    return np.unique(np.round(z.real, CLUSTER_DECIMALS) + 1j * np.round(z.imag, CLUSTER_DECIMALS))


def zvalues(points):
    """Per-representative complex spacing ratios; empty below 10 representatives."""
    p = representatives(points)
    if p.size < 10:
        return np.empty(0, dtype=complex)
    xy = np.column_stack([p.real, p.imag])
    _, idx = cKDTree(xy).query(xy, k=3)
    nn, nnn = p[idx[:, 1]], p[idx[:, 2]]
    den = nnn - p
    ok = np.abs(den) > 0
    return (nn[ok] - p[ok]) / den[ok]


def stats(zs):
    if zs.size == 0:
        return float("nan"), float("nan"), 0
    return float(np.mean(np.abs(zs))), float(np.mean(np.cos(np.angle(zs)))), int(zs.size)


def _closed_under(z, image, tol):
    p = representatives(z)
    tree = cKDTree(np.column_stack([p.real, p.imag]))
    q = image(p)
    d, _ = tree.query(np.column_stack([q.real, q.imag]), k=1)
    return bool(np.all(d < tol))


def conj_closed(z, tol=1e-7):
    return _closed_under(z, np.conj, tol)


def palindromic(z, sigma, tol=1e-7):
    return _closed_under(z, lambda p: -2 * sigma - np.conj(p), tol)


def fundamental_domain(z, conj=False, palin_sigma=None, cut=1e-7):
    z = np.asarray(z, dtype=complex)
    keep = np.ones(z.size, dtype=bool)
    if conj:
        keep &= z.imag > cut
    if palin_sigma is not None:
        keep &= z.real < -palin_sigma - cut
    return z[keep]


# ---------------------------------------------------------------- references (seeded)

def poisson_disk(n, rng):
    r = np.sqrt(rng.random(n))
    return r * np.exp(2j * np.pi * rng.random(n))


def ginue(n, rng):
    return np.linalg.eigvals(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))


def real_ginibre(n, rng):
    return np.linalg.eigvals(rng.normal(size=(n, n)))


def transpose_symmetric(n, rng):
    """Class AI-dagger: A + A^T, A complex Gaussian (ComplexSpacingRatio.TransposeSymmetricReference)."""
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return np.linalg.eigvals(a + a.T)


def s_goe(n, rng):
    """Real and transposition-symmetric up to a diagonal sign: M = S N, N real symmetric Gaussian, S = diag(+-1) half
    and half, so M^T = S M S. The F151 real form of a Z-dephased XY component has this structure."""
    a = rng.normal(size=(n, n))
    s = np.ones(n)
    s[: n // 2] = -1
    rng.shuffle(s)
    return np.linalg.eigvals(s[:, None] * (a + a.T))


def ref_domain_poisson(n, conj, pal, rng):
    out, have = [], 0
    while have < n:
        z = poisson_disk(4 * n + 16, rng)
        if conj:
            z = z[z.imag > 0]
        if pal:
            z = z[z.real < 0]
        out.append(z)
        have += z.size
    return np.concatenate(out)[:n]


def ref_domain_chaotic(dim, conj, pal, rng, kind="transpose"):
    if kind == "ginibre":
        ev = real_ginibre(dim, rng) if conj else ginue(dim, rng)
    else:
        ev = s_goe(dim, rng) if conj else transpose_symmetric(dim, rng)
    if conj:
        ev = ev[ev.imag > 1e-9]
    if pal:
        ev = ev[ev.real < np.median(ev.real)]
    return ev


# ---------------------------------------------------------------- reading a run

_LOGLINE = re.compile(r"component \((\d+)/2, (\d+)/2\): (\d+) rows, (\w+)(?: \((\d+)(?: \+ (\d+)|, the other half its conjugate)\))?")


def read_log(path):
    comps, sigma = {}, None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            m = _LOGLINE.search(line)
            if m:
                e, s, dim, route, nplus, _ = m.groups()
                comps[(int(e), int(s))] = dict(dim=int(dim), route=route, nplus=int(nplus) if nplus else None)
            g = re.search(r"--gamma-list (\S+)", line)
            if g:
                sigma = sum(float(x) for x in g.group(1).split(","))
    return comps, sigma


def read_csv(path):
    opener = gzip.open if path.endswith(".gz") else open
    rows = {}
    with opener(path, "rt") as f:
        for r in csv.DictReader(f):
            if r["from_fold"] != "0":
                continue
            rows.setdefault((int(r["two_j_eta"]), int(r["two_j_spin"])), []).append(complex(float(r["re"]), float(r["im"])))
    return {k: np.array(v) for k, v in rows.items()}


def pieces(ev, info):
    """The reflection's halves where the route split them (rows of R = +1 first); the conjugate half is dropped."""
    if info["route"] == "RealReflected":
        n = info["nplus"]
        return [("R+", ev[:n]), ("R-", ev[n:])]
    if info["route"] == "ComplexHalf":
        return [("R+", ev[: info["nplus"]])]
    return [("all", ev)]


def analyze_run(csv_path, log_path, N, min_points=40, refs=0, refkind="transpose", refcap=None, boot=0, seed=11):
    """Pooled statistics of the bulk components (2j_eta + 2j_spin < N), the single-height ones apart (free fermions at
    any rates), the reflected halves read apart and joined, matched references, a bootstrap over whole pieces."""
    comps, sigma = read_log(log_path)
    data = read_csv(csv_path)
    rng = np.random.default_rng(seed)
    pool = {k: [] for k in ("bulk", "single", "halves", "joined", "ref_poisson", "ref_chaos")}
    aspects = []
    dup = 0
    for key, ev in sorted(data.items(), key=lambda kv: -kv[1].size):
        info = comps[key]
        assert ev.size == info["dim"], (key, ev.size, info)
        kind = "single" if key[0] + key[1] == N else "bulk"
        halves_here = []
        for _, z in pieces(ev, info):
            if z.size == 0:
                continue
            conj, pal = conj_closed(z), palindromic(z, sigma)
            fz = fundamental_domain(z, conj=conj, palin_sigma=sigma if pal else None)
            rep = representatives(fz)
            zs = zvalues(fz)
            dup += fz.size - rep.size
            aspects.append(float(np.ptp(z.imag) / max(np.ptp(z.real), 1e-300)) if z.size > 1 else np.nan)
            if rep.size < min_points:
                continue
            pool[kind].append(zs)
            if kind == "bulk" and info["route"] == "RealReflected":
                halves_here.append(zs)
            if kind == "bulk":
                for _ in range(refs):
                    pool["ref_poisson"].append(zvalues(ref_domain_poisson(rep.size, conj, pal, rng)))
                    dim = z.size if refcap is None else min(z.size, refcap)
                    pool["ref_chaos"].append(zvalues(ref_domain_chaotic(dim, conj, pal, rng, refkind)))
        if len(halves_here) == 2:
            conj, pal = conj_closed(ev), palindromic(ev, sigma)
            pool["joined"].append(zvalues(fundamental_domain(ev, conj=conj, palin_sigma=sigma if pal else None)))
            pool["halves"].extend(halves_here)
    out = {k: (stats(np.concatenate(v)) if v else (float("nan"), float("nan"), 0)) for k, v in pool.items()}
    out["aspect"] = float(np.nanmedian(aspects)) if aspects else float("nan")
    out["dup"] = dup    # eigenvalues on the fundamental domains read that fall into an occupied 1e-9 cluster
    if boot and pool["bulk"]:
        brng = np.random.default_rng(seed + 1)
        ps = pool["bulk"]
        b = []
        for _ in range(boot):
            zz = np.concatenate([ps[i] for i in brng.integers(0, len(ps), len(ps))])
            b.append((np.mean(np.abs(zz)), np.mean(np.cos(np.angle(zz)))))
        out["boot"] = tuple(np.percentile(np.array(b), [2.5, 97.5], axis=0))
        out["pieces"] = len(ps)
    return out


# ---------------------------------------------------------------- the seat's Krylov chain and its spectral measure

def hop_matrix(hops):
    N = len(hops) + 1
    h = np.zeros((N, N))
    for b, J in enumerate(hops):
        h[b, b + 1] = h[b + 1, b] = J
    return h


def lanczos(h, start):
    """Lanczos with full reorthogonalisation from the vector `start`: diagonal a and couplings b of the tridiagonal chain."""
    N = h.shape[0]
    V = [np.asarray(start, dtype=float) / np.linalg.norm(start)]
    a, b = [], []
    w = h @ V[0]
    for i in range(N):
        a.append(V[-1] @ w)
        w = w - a[-1] * V[-1] - (b[-1] * V[-2] if b else 0)
        for u in V:
            w = w - (u @ w) * u
        beta = np.linalg.norm(w)
        if i == N - 1 or beta < 1e-12:
            break
        b.append(beta)
        V.append(w / beta)
        w = h @ V[-1]
    return np.array(a), np.array(b)


def seat_krylov_chain(N, seat):
    """The Krylov chain of a seat (0-based) on the uniform chain: zero diagonal, couplings b, length N - blind."""
    e = np.zeros(N)
    e[seat] = 1.0
    return lanczos(hop_matrix(np.ones(N - 1)), e)


def blind(N, seat):
    """F157 on the uniform open XY chain: modes with a node at the seat, gcd(seat + 1, N + 1) - 1."""
    return gcd(seat + 1, N + 1) - 1


def end_measure(N):
    """Energies and end-site weights of the uniform chain: eps_k = 2 cos(pi k/(N+1)), w_k = (2/(N+1)) sin^2(pi k/(N+1))."""
    k = np.arange(1, N + 1)
    return 2 * np.cos(np.pi * k / (N + 1)), 2 / (N + 1) * np.sin(np.pi * k / (N + 1)) ** 2


def energy_pairs(N):
    """0-based index pairs (k-1, N-k) of the energies eps and -eps; at odd N the zero mode stays alone."""
    return [(k - 1, N - k) for k in range(1, N // 2 + 1)]


def reassigned_measure(N, perm):
    """The uniform chain's energies with its end weights moved pairwise: pair p gets the weights of pair perm[p].
    Pairwise, so the measure stays symmetric under eps -> -eps and the chain keeps a zero diagonal."""
    eps, w = end_measure(N)
    P = energy_pairs(N)
    w2 = w.copy()
    for p, q in enumerate(perm):
        w2[P[p][0]], w2[P[p][1]] = w[P[q][0]], w[P[q][1]]
    return eps, w2


def chain_from_measure(eps, w):
    """Inverse Lanczos: the chain lit at its end whose end site has the spectral measure (eps, w)."""
    return lanczos(np.diag(eps), np.sqrt(w))


def seat_permutation(N, seat):
    """The pair permutation whose weights are those of seat (0-based) on the uniform chain, None where it is no
    permutation of the pairs (a blind seat)."""
    eps, w = end_measure(N)
    k = np.arange(1, N + 1)
    wx = 2 / (N + 1) * np.sin(np.pi * k * (seat + 1) / (N + 1)) ** 2
    P = energy_pairs(N)
    perm = []
    for p in P:
        c = [q for q, pq in enumerate(P) if abs(w[pq[0]] - wx[p[0]]) < 1e-12]
        if not c:
            return None
        perm.append(c[0])
    return tuple(perm) if sorted(perm) == list(range(len(P))) else None


def rho_of(N, perm):
    """Spearman rho between |eps| of each energy pair and the weight it carries; -1 for the end seat."""
    from scipy.stats import spearmanr
    eps, w2 = reassigned_measure(N, perm)
    P = energy_pairs(N)
    return float(spearmanr([abs(eps[p[0]]) for p in P], [w2[p[0]] for p in P]).statistic)


# ---------------------------------------------------------------- two runs, one spectrum?

def compare_clusters(d1, d2, radius=1e-3):
    """Per component, join both runs' eigenvalues into clusters (single linkage at `radius`); each cluster must hold as
    many of one run as of the other, and the two runs' means in it must agree. A cluster mean is well conditioned where
    single eigenvalues of a near-Jordan cluster are not. Returns (clusters out of balance, largest mean difference,
    largest cluster)."""
    unbalanced, worst, biggest = 0, 0.0, 0
    for key in d1:
        a, b = d1[key], d2[key]
        z = np.concatenate([a, b])
        lab = np.r_[np.zeros(a.size), np.ones(b.size)]
        pairs = cKDTree(np.column_stack([z.real, z.imag])).query_pairs(radius, output_type="ndarray")
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])) if len(pairs) else ([], ([], [])),
                       shape=(z.size, z.size))
        n, comp = connected_components(g, directed=False)
        for c in range(n):
            m = comp == c
            n1, n2 = int((lab[m] == 0).sum()), int((lab[m] == 1).sum())
            biggest = max(biggest, n1)
            if n1 != n2:
                unbalanced += 1
                continue
            worst = max(worst, abs(z[m][lab[m] == 0].mean() - z[m][lab[m] == 1].mean()))
    return unbalanced, worst, biggest
