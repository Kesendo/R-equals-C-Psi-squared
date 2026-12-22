#!/usr/bin/env python3
"""The psi_opt overlap gate: M's slowest eigenvector against the two printed lens rows.

M = -2iJ*Laplacian - 2*diag(gamma) is the (0,1) block |0..0><j| of the dephased open Heisenberg
chain (H = J*Sigma(XX+YY+ZZ), D10's orientation). The lens reads psi_opt from another block, (1,1).
experiments/dynamics/CONCENTRATOR_GEOMETRY.md, "Closed-form verdict", quotes how well the two agree;
this script computes the overlaps between magnitude profiles that section quotes, for the arc `site_resolved_vacuum_block`.

  G1  the block builder returns M entry for entry
  G2  |v_M| against the printed N = 5 IBM row and N = 7 survey row, at J = 1
  G3  the (1,1) block's slowest non-kernel mode: its rate and its dominant singular vector,
      against the N = 5 row, against v_M, and against the C# survey's stored rate and psi_opt
  G4  the same check as G2 must FAIL on three wrong inputs: no ZZ degree term, J a quarter
      (the C# witness's J = 1 read as this one), and the rate profile reversed, on either row

HOW IT COMPARES. The expected number is a decimal string, so a computed value is formatted to the
same places and compared as a string; there is no tolerance to choose. Where the page or the arc
prints fewer digits (0.9971, 0.843, "six places"), the string here carries more: a pin of this run. The rows are printed to three
decimals, and G2 also states which of those decimals come back. Every overlap is between MAGNITUDES.

WHAT IT DOES NOT SAY: why the two blocks agree, or what happens at another J or another profile.

Run: python simulations/dynamics/psi_opt_block_gate.py      (seconds; nothing larger than 49 x 49)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

SIM = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SIM))
import framework as fw  # noqa: E402

# (rates by site, printed row, quoted overlap of |v_M|, sites whose printed digit does NOT come back)
CASES = {
    "N=5 IBM": ([2.336, 0.099, 0.050, 0.072, 0.051],
                [0.099, 0.239, 0.428, 0.572, 0.651], "0.999996", [0, 1, 4]),
    "N=7 survey": ([0.344] + [0.001] * 6,
                   [0.118, 0.332, 0.481, 0.535, 0.482, 0.334, 0.119], "0.9999998", []),
}
SURVEY = {"N=5 IBM": "N5_chain_ibm_sacrifice", "N=7 survey": "N7_chain_edge_sacrifice"}

results: list[bool] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    results.append(bool(ok))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{'   ' + detail if detail else ''}")


def quoted(value: float, text: str) -> bool:
    """Does value, printed to as many places as text has, read text?"""
    return f"{value:.{len(text.split('.')[1])}f}" == text


def mag(v) -> np.ndarray:
    a = np.abs(np.asarray(v))
    return a / np.linalg.norm(a)


def overlap(a, b) -> float:
    return float(mag(a) @ mag(b))


def block_m(gamma, J=1.0, delta=1.0):
    return fw.weight_block_build(len(gamma), 0, 1, J, np.asarray(gamma, float), delta=delta)


def slowest(gamma, J=1.0, delta=1.0):
    w, V = np.linalg.eig(block_m(gamma, J, delta))
    k = int(np.argmax(w.real))
    return w[k], V[:, k]


def lens(gamma, J=1.0):
    """Slowest non-kernel mode of the (1,1) block, and its dominant singular vector."""
    n = len(gamma)
    w, V = np.linalg.eig(fw.weight_block_build(n, 1, 1, J, np.asarray(gamma, float), delta=1.0))
    order = np.argsort(-w.real)            # order[0] is the stationary mode
    U, _, _ = np.linalg.svd(V[:, order[1]].reshape(n, n))
    return w[order[0]], w[order[1]], w[order[2]], U[:, 0]


def reproduces(gamma, row, text, missed, J=1.0, delta=1.0) -> tuple[bool, float, list[int]]:
    """G2's whole claim, as one predicate, so that G4 sends its wrong inputs through the same door."""
    _, v = slowest(gamma, J, delta)
    ov = overlap(v, row)
    off = [i for i, (x, r) in enumerate(zip(mag(v), row)) if f"{x:.3f}" != f"{r:.3f}"]
    return quoted(ov, text) and off == missed, ov, off


def main() -> int:
    print("G1  the builder's (0,1) block is M")
    for name, (g, *_ ) in CASES.items():
        n = len(g)
        A = np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)
        hand = -2j * (np.diag(A.sum(1)) - A) - 2 * np.diag(g)
        worst = float(np.abs(block_m(g) - hand).max())
        check(name, worst == 0.0, f"max |difference| {worst}")

    print("G2  |v_M| against the printed row, J = 1")
    for name, (g, row, text, missed) in CASES.items():
        ok, ov, off = reproduces(g, row, text, missed)
        check(name, ok, f"overlap {ov:.8f} (quoted {text}); third decimal differs at sites {off}")

    print("G3  the (1,1) block's slowest non-kernel mode")
    g, row, *_ = CASES["N=5 IBM"]
    _, lam, _, psi = lens(g)
    check("N=5 rate", quoted(lam.real, "-0.317904"), f"{lam.real:.8f}")
    lm, v = slowest(g)
    check("N=5 M eigenvalue", quoted(lm.real, "-0.166384") and quoted(lm.imag, "-0.238470"), f"{lm:.8f}")
    check("N=5 singular vector against the row", quoted(overlap(psi, row), "0.9999999"),
          f"{overlap(psi, row):.8f}")
    check("N=5 singular vector against v_M", quoted(overlap(psi, v), "0.999996"),
          f"{overlap(psi, v):.8f}")
    stored = json.loads((SIM / "results/lens_survey/lens_survey_results.json").read_text("utf-8"))
    stored = {r["label"]: r for r in stored}
    for name, label in SURVEY.items():
        r = stored[label]
        l0, l1, l2, psi = lens(r["gammas"])
        check(f"{label}: rate", f"{-l1.real:.8g}" == f"{r['slow_mode_rate']:.8g}",
              f"{-l1.real:.8g}, stored {r['slow_mode_rate']:.8g}")
        same = [f"{x:.8g}" for x in mag(psi)] == [f"{x:.8g}" for x in r["psi_opt"]]
        check(f"{label}: psi_opt, every stored digit", same)
        print(f"        read: next modes at Re {l0.real:.1e} (stationary) and {l2.real:.6f}")

    print("G4  wrong inputs through G2's door")
    quarter = {"N=5 IBM": "0.997138", "N=7 survey": "0.843011"}
    for name, (g, row, text, missed) in CASES.items():
        for what, args in (("no degree term", (g, 1.0, 0.0)), ("J = 1/4", (g, 0.25, 1.0)),
                           ("rates reversed", (g[::-1], 1.0, 1.0))):
            gg, J, delta = args
            ok, ov, _ = reproduces(gg, row, text, missed, J, delta)
            check(f"{name}, {what}: refused", not ok, f"overlap {ov:.6f}")
            if what == "J = 1/4":
                check(f"{name}, {what}: pinned overlap", quoted(ov, quarter[name]))
            if what == "no degree term" and name == "N=5 IBM":
                check(f"{name}, {what}: the falsified form's number", quoted(ov, "0.924928"))

    print(f"\n{sum(results)} PASS, {len(results) - sum(results)} FAIL")
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
