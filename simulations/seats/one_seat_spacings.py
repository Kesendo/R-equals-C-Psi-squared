"""The spacings of the open XY chain under Z light: equal light, light patterns, and light on one seat.

For experiments/seats/THE_SPACINGS_AT_ONE_LIT_SEAT.md. Every run is the C# solver `block-spectrum --refine spin4`
(XyChainSpin4Spectrum); every reading is one_seat_spacings_lib.analyze_run.

    python simulations/seats/one_seat_spacings.py run TAG [TAG ...]   # regenerate runs (minutes at N = 10 each)
    python simulations/seats/one_seat_spacings.py read [TABLE ...]    # write the page's tables
    python simulations/seats/one_seat_spacings.py tags                # list the tags

Run from the repository root after `dotnet build compute/RCPsiSquared.Cli -c Release`. Runs go to
simulations/results/one_seat_spacings/runs/ (not kept in git: a run regenerates its CSV and log), the tables to
simulations/results/one_seat_spacings/. One dotnet process at a time: `run` calls the solver one tag after another.

Tags: N<N>_<kind>_g<gamma>, kinds
  uniform; profile (gamma_l = g (1 + 0.5 u_l), u uniform in [-1, 1] from seed 1220, centred); mirrormatched (the
  profile made mirror-symmetric, with the same relative spread); site<s>x<f> (one site s, 0-based, at f times g);
  only<s>[+<s>...] (rate g on these seats alone); krylov<s> (seat s's Krylov chain, lit at its first site); endpert<w>s<seed> (hops
  1 + w u, lit at site 0); endrand<seed> (hops uniform in [0.5, 1.5], lit at site 0); vfirst<V> (first hop V, the
  rest 1, lit at site 0); wperm<i> (the uniform chain's energies with its end weights reassigned pairwise by the
  i-th permutation, rebuilt by inverse Lanczos, lit at site 0); mid19krylov (N = 10: the Krylov chain of the middle
  seat of the uniform 19-site chain).
"""
import argparse
import itertools
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import one_seat_spacings_lib as L  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join("simulations", "results", "one_seat_spacings")
RUNS = os.path.join(OUT, "runs")
EXE = os.path.join("compute", "RCPsiSquared.Cli", "bin", "Release", "net10.0", "RCPsiSquared.Cli.exe")


# ---------------------------------------------------------------- settings

def _profile(N, g, w=0.5, seed=1220):
    u = np.random.default_rng(seed).uniform(-1, 1, N)
    u -= u.mean()
    gam = g * (1 + w * u)
    assert np.all(gam > 0) and not np.array_equal(gam, gam[::-1])
    return gam


def setting(tag):
    """(N, hops, rates) of a tag."""
    m = re.fullmatch(r"N(\d+)_(.+?)_g([0-9.]+)", tag)
    if not m:
        raise ValueError(f"not a tag: {tag}")
    N, kind, g = int(m.group(1)), m.group(2), float(m.group(3))
    if m.group(3) == "0.666667":          # the tag prints 2/3 (Q = J/gamma = 1.5) to six digits
        g = 2 / 3
    hops, lit0 = np.ones(N - 1), np.zeros(N)
    lit0[0] = g
    if kind == "uniform":
        return N, hops, np.full(N, g)
    if kind == "profile":
        return N, hops, _profile(N, g)
    if kind == "mirrormatched":
        p0 = _profile(N, g)
        mm = (p0 + p0[::-1]) / 2
        dev = mm - mm.mean()
        dev *= (p0.std() / p0.mean()) / (dev.std() / g)
        gam = g + dev
        gam = np.array([gam[min(l, N - 1 - l)] for l in range(N)])
        assert np.array_equal(gam, gam[::-1]) and np.all(gam > 0)
        return N, hops, gam
    if kind.startswith("site"):
        s, f = kind[4:].split("x")
        gam = np.full(N, g)
        gam[int(s)] = g * float(f)
        return N, hops, gam
    if kind.startswith("only"):
        gam = np.zeros(N)
        for t in kind[4:].split("+"):
            gam[int(t)] = g
        return N, hops, gam
    if kind.startswith("krylov"):
        diag, b = L.seat_krylov_chain(N, int(kind[6:]))
        assert len(b) == N - 1 and np.abs(diag).max() < 1e-12, "a blind seat: its Krylov chain is shorter than N"
        return N, b, lit0
    if kind.startswith("endpert"):
        w, sd = kind[7:].split("s")
        return N, 1 + float(w) * np.random.default_rng(int(sd)).uniform(-1, 1, N - 1), lit0
    if kind.startswith("endrand"):
        return N, np.random.default_rng(int(kind[7:])).uniform(0.5, 1.5, N - 1), lit0
    if kind.startswith("vfirst"):
        hops[0] = float(kind[6:]) if kind[6:] != "1.414" else 1.414213562373095   # sqrt(2), as the runs were made
        return N, hops, lit0
    if kind.startswith("wperm"):
        perm = list(itertools.permutations(range(len(L.energy_pairs(N)))))[int(kind[5:])]
        diag, b = L.chain_from_measure(*L.reassigned_measure(N, perm))
        assert len(b) == N - 1 and np.abs(diag).max() < 1e-10 and np.all(b > 0)
        return N, b, lit0
    if kind == "mid19krylov":
        diag, b = L.seat_krylov_chain(19, 9)
        exact = np.array([np.sqrt(2)] + [1.0] * 8)      # the chain in closed form, as the run was made
        assert N == 10 and len(b) == 9 and np.abs(diag).max() < 1e-12 and np.abs(b - exact).max() < 1e-12
        return N, exact, lit0
    raise ValueError(f"unknown kind {kind}")


def paths(tag):
    return os.path.join(ROOT, RUNS, tag + ".csv"), os.path.join(ROOT, RUNS, tag + "_log.txt")


def run(tag):
    csv_path, log_path = paths(tag)
    if os.path.exists(csv_path) or os.path.exists(log_path):
        print(f"skip {tag}: output exists")
        return
    N, hops, gam = setting(tag)
    os.makedirs(os.path.dirname(csv_path), exist_ok=True)
    rel_csv = os.path.relpath(csv_path, ROOT)
    args = [os.path.join(ROOT, EXE), "block-spectrum", "--N", str(N), "--refine", "spin4",
            "--J-list", ",".join(repr(float(x)) for x in hops), "--gamma-list", ",".join(repr(float(x)) for x in gam),
            "--out", rel_csv]
    with open(log_path, "w", encoding="utf-8") as f:
        f.write("# argv: " + " ".join(args[1:]) + "\n")
        f.flush()
        r = subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, cwd=ROOT)
    # a synced folder can undo the solver's final rename; the log says whether the run ended
    if not os.path.exists(csv_path) and os.path.exists(csv_path + ".partial"):
        with open(log_path, encoding="utf-8", errors="replace") as f:
            if "# wrote" in f.read():
                os.replace(csv_path + ".partial", csv_path)
    print(f"{tag}: exit {r.returncode}")


# ---------------------------------------------------------------- tables

def fmt(t):
    return f"{t[0]:.3f}/{t[1]:+.3f} (n={t[2]})"


def line(tag, refs=0, refkind="transpose", refcap=None, boot=1000):
    N = setting(tag)[0]
    o = L.analyze_run(*paths(tag), N, refs=refs, refkind=refkind, refcap=refcap, boot=boot)
    s = f"{tag:26} bulk {fmt(o['bulk']):24} aspect {o['aspect']:5.1f} coinciding {o['dup']:5}"
    if "boot" in o:
        lo, hi = o["boot"]
        s += f"  95% over {o['pieces']} pieces: |z| [{lo[0]:.3f}, {hi[0]:.3f}] cos [{lo[1]:+.3f}, {hi[1]:+.3f}]"
    if o["halves"][2]:
        s += f"\n{'':26} reflected halves apart {fmt(o['halves'])}, joined {fmt(o['joined'])}"
    if o["single"][2]:
        s += f"\n{'':26} single-height components (free fermions) {fmt(o['single'])}"
    if refs:
        s += f"\n{'':26} matched references ({refkind}): Poisson {fmt(o['ref_poisson'])}, chaotic {fmt(o['ref_chaos'])}"
    return s


TABLES = {
    "patterns": lambda: [line(t) for t in (
        "N9_uniform_g0.5", "N9_profile_g0.5", "N9_mirrormatched_g0.5", "N9_site0x2_g0.5", "N9_site3x2_g0.5",
        "N9_site4x2_g0.5", "N10_uniform_g0.5", "N10_profile_g0.5", "N10_mirrormatched_g0.5", "N10_site0x2_g0.5",
        "N10_site3x2_g0.5", "N10_uniform_g0.666667", "N10_profile_g0.666667", "N10_uniform_g0.05", "N10_profile_g0.05")],
    "references": lambda: [line("N10_uniform_g0.5", refs=1, refcap=3000), line("N10_profile_g0.5", refs=1, refcap=3000),
                           line("N10_profile_g0.5", refs=1, refcap=3000, refkind="ginibre"),
                           line("N9_site4x2_g0.5", refs=2)],
    "middle_site_series": lambda: [line(f"N9_site4x{f}_g0.5") for f in ("1.001", "1.003", "1.01", "1.03", "1.1", "1.3", "2")],
    "one_seat": lambda: [line(t) for t in (
        "N8_only0_g0.5", "N8_only0_g1", "N8_only0_g2", "N8_only0_g4", "N8_only0_g8",
        "N8_only3_g0.5", "N8_only3_g1", "N8_only3_g2", "N8_only3_g4", "N8_only3_g8", "N9_only0_g1", "N9_only2_g1", "N9_only4_g1",
        "N10_only0_g1", "N10_only4_g1", "N10_only4_g0.7", "N10_mid19krylov_g1")],
    "end_lit_chains": lambda: [line(t) + (f"\n{'':26} first coupling {setting(t)[1][0]:.3f}" if "endpert" in t or "endrand" in t else "")
                               for t in (
        ["N9_endpert0.05s1_g1", "N9_endpert0.05s2_g1", "N9_endpert0.1s1_g1", "N9_endpert0.1s2_g1",
         "N9_endpert0.2s1_g1", "N9_endpert0.2s2_g1", "N9_endrand1_g1", "N9_endrand2_g1"]
        + [f"N{n}_vfirst{v}_g1" for n in (8, 9) for v in ("0.6", "0.8", "0.9", "0.95", "1", "1.05", "1.1", "1.2", "1.414", "1.6")])],
}


GRADED = ["N9_uniform_g0.5", "N9_profile_g0.5", "N9_mirrormatched_g0.5", "N9_site0x2_g0.5", "N9_site3x2_g0.5",
          "N9_site4x2_g0.5", "N10_uniform_g0.5", "N10_profile_g0.5", "N10_mirrormatched_g0.5", "N10_site0x2_g0.5",
          "N10_site3x2_g0.5", "N10_uniform_g0.666667", "N10_profile_g0.666667",
          "N8_only0_g1", "N8_only3_g1", "N9_only0_g1", "N9_only2_g1", "N10_only0_g1", "N10_only4_g1", "N10_only4_g0.7",
          "N10_mid19krylov_g1", "N10_wperm1_g1", "N10_wperm10_g1", "N10_wperm119_g1",
          "N9_vfirst1_g1", "N9_vfirst1.414_g1", "N9_vfirst1.6_g1"]


def grades():
    """Each run against its own matched references (refs draws per piece; at N = 10 a chaotic draw is capped at 3000
    rows): the share of the span from the uncorrelated to the chaotic reference, in <|z|> and in <cos>."""
    out = ["share = (reading - uncorrelated reference)/(chaotic reference - uncorrelated reference); 0 uncorrelated, 1 chaotic",
           "references: per piece, 2 draws (1 at N = 10, chaotic capped at 3000 rows), same cuts; transposition-symmetric chaotic"]
    for tag in GRADED:
        N = setting(tag)[0]
        o = L.analyze_run(*paths(tag), N, refs=1 if N >= 10 else 2, refcap=3000 if N >= 10 else None)
        (a, c, _), (pa, pc, _), (ca, cc, _) = o["bulk"], o["ref_poisson"], o["ref_chaos"]
        out.append(f"{tag:26} {a:.3f}/{c:+.3f}  refs {pa:.3f}/{pc:+.3f} and {ca:.3f}/{cc:+.3f}  "
                   f"share |z| {(a - pa) / (ca - pa):+.2f}, cos {(c - pc) / (cc - pc):+.2f}")
    return out


def krylov_gate():
    out = []
    for a, b, ctl in (("N8_only3_g1", "N8_krylov3_g1", "N8_only0_g1"), ("N9_only2_g1", "N9_krylov2_g1", "N9_only0_g1")):
        da, db, dc = (L.read_csv(paths(t)[0]) for t in (a, b, ctl))
        u, w, big = L.compare_clusters(da, db)
        uc, wc, _ = L.compare_clusters(da, dc)
        out.append(f"{a} vs {b}: clusters out of balance {u}, largest cluster-mean difference {w:.1e}, largest cluster {big}; "
                   f"control {a} vs {ctl}: out of balance {uc}")
        if a.startswith("N8"):
            from scipy.optimize import linear_sum_assignment
            worst = 0.0
            for key in da:
                cost = np.abs(da[key][:, None] - db[key][None, :])
                r, c = linear_sum_assignment(cost)
                worst = max(worst, cost[r, c].max())
            out.append(f"  single eigenvalues matched one to one instead: largest distance {worst:.1e} (near-coalescing clusters)")
    return out


def weights():
    out = []
    for N in (8, 9, 10):
        P = list(itertools.permutations(range(len(L.energy_pairs(N)))))
        seats = {}
        for s_ in range(N):
            if L.seat_permutation(N, s_) is not None:
                seats.setdefault(L.seat_permutation(N, s_), []).append(s_)
        rows = []
        for i, p in enumerate(P):
            if not os.path.exists(paths(f"N{N}_wperm{i}_g1")[0]):
                continue
            o = L.analyze_run(*paths(f"N{N}_wperm{i}_g1"), N, boot=400)
            rows.append((L.rho_of(N, p), o, i, seats.get(p)))
        if not rows:
            continue
        out.append(f"N = {N}: {len(rows)} of {len(P)} reassignments; rho = Spearman(|eps|, weight), -1 at the end seat")
        for rho, o, i, s in sorted(rows, key=lambda r: r[0]):
            lo, hi = o["boot"]
            out.append(f"  rho {rho:+.2f}  {o['bulk'][0]:.3f} [{lo[0]:.3f},{hi[0]:.3f}]  {o['bulk'][1]:+.3f} [{lo[1]:+.3f},{hi[1]:+.3f}]"
                       f"  wperm{i}{'  = seat ' + ' or '.join(map(str, s)) if s is not None else ''}")
        if len(rows) > 3:
            r = np.array([x[0] for x in rows]); z = np.array([x[1]["bulk"][0] for x in rows]); c = np.array([x[1]["bulk"][1] for x in rows])
            out.append(f"  smoothness |rho|: corr(|rho|, |z|) = {np.corrcoef(np.abs(r), z)[0, 1]:+.2f}, corr(|rho|, cos) = {np.corrcoef(np.abs(r), c)[0, 1]:+.2f}")
            out.append(f"  corr(rho, |z|) = {np.corrcoef(r, z)[0, 1]:+.2f}, corr(rho, cos) = {np.corrcoef(r, c)[0, 1]:+.2f}; "
                       f"rho < 0: {z[r < 0].mean():.3f}/{c[r < 0].mean():+.3f}, rho > 0: {z[r > 0].mean():.3f}/{c[r > 0].mean():+.3f}")
    return out


def construction_checks():
    """The weight reassignment's two exact anchors: the identity is the end seat (hops 1), a seat's permutation is that
    seat's Krylov chain, on two routes (inverse Lanczos from the measure, Lanczos on the chain)."""
    out = []
    for N in (8, 9, 10):
        P = list(itertools.permutations(range(len(L.energy_pairs(N)))))
        for s in range(N):
            p = L.seat_permutation(N, s)
            if p is None:
                continue
            d1, b1 = L.chain_from_measure(*L.reassigned_measure(N, p))
            d2, b2 = L.seat_krylov_chain(N, s)
            out.append(f"N = {N}, seat {s}: wperm{P.index(p)}, rho {L.rho_of(N, p):+.2f}, max|diag| {np.abs(d1).max():.1e}, "
                       f"hops vs the seat's Krylov hops {np.abs(b1 - b2).max():.1e}")
    d4, b4 = L.seat_krylov_chain(10, 4)
    out.append("N = 10, seat 4, Krylov couplings: " + ", ".join(f"{x:.6f}" for x in b4))
    for N in (9, 10):
        for kind in ("profile", "mirrormatched"):
            g = setting(f"N{N}_{kind}_g0.5")[2]
            out.append(f"N = {N}, {kind}: relative spread of the rates (std/mean) {g.std() / g.mean():.3f}")
    d, b = L.seat_krylov_chain(19, 9)
    out.append(f"N = 19, middle seat: blind {L.blind(19, 9)}, Krylov length {len(d)}, hops {', '.join(f'{x:.6f}' for x in b)}")
    for N in (8, 9, 10, 19):
        out.append(f"blind seats, N = {N}: " + " ".join(f"{s}:{L.blind(N, s)}" for s in range(N)))
    return out


def _seat(N, s):
    return ",".join("1" if l == s else "0" for l in range(N))


TH_SEATS = [(5, 0), (5, 1), (5, 2), (6, 0), (6, 1), (6, 2), (8, 0), (8, 3), (9, 0), (9, 2), (9, 4), (10, 0), (10, 4)]
TH_PATTERNS = ["1,1,1,1,1,1", "1,2,3,3,2,1", "2,3,1,1,2,2"]
EC_SETTINGS = [(6, _seat(6, 0)), (6, _seat(6, 1)), (6, _seat(6, 2)), (5, _seat(5, 0)), (5, _seat(5, 1)), (5, _seat(5, 2)),
               (6, "1,1,1,1,1,1"), (6, "1,2,3,3,2,1"), (6, "2,3,1,1,2,2")]


def _mirrorworld(call):
    r = subprocess.run(["dotnet", "run", "--project", "compute/MirrorWorld", "-c", "Release", "--no-build", "--", *call],
                       cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace")
    return r.stdout.rstrip()


def _blocks(text):
    """A theodolite reading cut into its blocks, keyed by their head line; the echo of the setting dropped."""
    blocks, head = {}, None
    for line in text.splitlines()[1:]:
        if line.startswith("  the "):
            head = line.strip()
            blocks[head] = []
        elif head is not None:
            blocks[head].append(line)
    return {k: "\n".join(v) for k, v in blocks.items()}


def instruments():
    """The MirrorWorld instruments on these settings, one call after another (MirrorWorld built in Release)."""
    out, th = [], {}
    for N, s in TH_SEATS:
        call = ["theodolite", "read", str(N), "XX:1,YY:1", _seat(N, s), "Z"]
        th[(N, s)] = _mirrorworld(call)
        out.append("===== " + " ".join(call) + "\n" + th[(N, s)])
    for r in TH_PATTERNS:
        call = ["theodolite", "read", "6", "XX:1,YY:1", r, "Z"]
        th[r] = _mirrorworld(call)
        out.append("===== " + " ".join(call) + "\n" + th[r])
    for N, r in EC_SETTINGS:
        call = ["endcount", "read", str(N), "XX:1,YY:1", r, "Z"]
        out.append("===== " + " ".join(call) + "\n" + _mirrorworld(call))
    for N in (8, 9, 10):
        lines = _mirrorworld(["blind", str(N)]).splitlines()
        i = next(k for k, l in enumerate(lines) if "ZZ off  count" in l)
        out.append(f"===== blind {N} (the XY book: count, closed form, match)\n" + "\n".join(lines[i:i + 2]))

    same = lambda a, b: _blocks(th[a]) == _blocks(th[b])
    out.append("===== the theodolite's readings compared block by block, the setting line left out")
    for N, seats in ((5, (0, 1)), (6, (0, 1, 2)), (8, (0, 3)), (9, (0, 2)), (10, (0, 4))):
        out.append(f"N = {N}, light on seats {seats}: read alike: {all(same((N, seats[0]), (N, s)) for s in seats[1:])}")
    mid = _blocks(th[(9, 4)])
    out.append(f"N = 9, the middle seat 4: relabelled blocks {sorted(k for k in mid if 'relabelled' in k)}; "
               f"seat 0 has {sorted(k for k in _blocks(th[(9, 0)]) if 'relabelled' in k)}")
    reading = lambda b: {k: v for k, v in b.items() if "silent" not in k}
    eq, mp, pr = (reading(_blocks(th[r])) for r in TH_PATTERNS)
    out.append(f"equal light and the mirror profile 1,2,3,3,2,1 read alike: {_blocks(th[TH_PATTERNS[0]]) == _blocks(th[TH_PATTERNS[1]])}")
    missing = sorted(set(eq) - set(pr))
    rest = set(pr) <= set(eq) and all(eq[k] == pr[k] for k in pr)
    out.append(f"the profile 2,3,1,1,2,2 against equal light: the blocks equal light reads and it does not: {missing}; "
               f"every block it reads, read alike under equal light: {rest}")
    return out


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("tags", nargs="+")
    t = sub.add_parser("read"); t.add_argument("tables", nargs="*")
    sub.add_parser("tags")
    a = ap.parse_args()
    if a.cmd == "run":
        if not os.path.exists(os.path.join(ROOT, EXE)):
            sys.exit(f"build the solver first: dotnet build compute/RCPsiSquared.Cli -c Release ({EXE} missing)")
        for tag in a.tags:
            run(tag)
    elif a.cmd == "tags":
        print("see the module docstring")
    else:
        extra = {"krylov_gate": krylov_gate, "weights": weights, "construction": construction_checks, "grades": grades,
                 "instruments": instruments}
        names = a.tables or list(TABLES) + list(extra)
        for name in names:
            lines = TABLES[name]() if name in TABLES else extra[name]()
            path = os.path.join(ROOT, OUT, name + ".txt")
            with open(path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")
            print(f"wrote {os.path.relpath(path, ROOT)}")


if __name__ == "__main__":
    main()
