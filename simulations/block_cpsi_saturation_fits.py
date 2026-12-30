#!/usr/bin/env python3
"""The fits behind experiments/hardware/IBM_BLOCK_CPSI_SATURATION.md, from the stored Kingston run.

C_block between 0 and 1 excitations at five delays: one exponential with a free start, one that starts
at 1/4, and the two coherences the block is made of, |rho_00,01| and |rho_00,10|, each on its own.
The error bars are the spread over simulated repeats of the tomography, nine settings of 4096 shots.
A string with an I is read there from the setting that has Z in its place, so it shares its shots with
the string it is added to; drawn independently the bars come out a quarter smaller. Nothing here is a test of a theorem; the checks hold the page's
rounded numbers against the run.
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

sys.stdout.reconfigure(encoding="utf-8")
RUN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "ibm_block_cpsi_saturation_may2026",
                   "block_cpsi_saturation_hardware_ibm_kingston_20260508T032749Z.json")
PAULI = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}
FAILED = []


def shown(name, value, page):
    """The page's number must be the run's, rounded to the digits the page prints."""
    digits = len(page.split(".")[1]) if "." in page else 0
    ok = f"{value:.{digits}f}" == page
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}: {value:.6g}, on the page {page}")
    if not ok:
        FAILED.append(name)


def r_squared(y, fit):
    return 1 - ((y - fit) ** 2).sum() / ((y - y.mean()) ** 2).sum()


run = json.load(open(RUN, encoding="utf-8"))
t = np.array([s["t_us"] for s in run["t_snapshots"]])
rho = []
for s in run["t_snapshots"]:
    e = {k.replace(",", ""): v for k, v in s["expectations"].items()}
    rho.append(sum(v * np.kron(PAULI[k[0]], PAULI[k[1]]) for k, v in e.items()) / 4)
rho = np.array(rho)
second, first = np.abs(rho[:, 0, 1]) ** 2, np.abs(rho[:, 0, 2]) ** 2      # tensor slots of the stored strings
C, T2 = first + second, run["t2_min_us_calibration"]
assert np.abs(C - [s["C_block_n0"] for s in run["t_snapshots"]]).max() < 1e-12

print("One exponential for the whole block")
m, b = np.polyfit(t, np.log(C), 1)
shown("free start: 1000 gamma", -m / 4 * 1000, "1.795")
shown("free start: R^2", r_squared(np.log(C), m * t + b), "0.9977")
shown("free start: where it starts", np.exp(b), "0.234")
shown("free start: T2_eff", -2 / m, "278.5")
shown("free start: calibrated T2 over T2_eff", T2 / (-2 / m), "1.72")
shown("free start: value at the last delay", np.exp(m * t[-1] + b), "0.0074")
q = ((np.log(C) - np.log(0.25)) * t).sum() / (t * t).sum()
shown("start at 1/4: R^2", r_squared(np.log(C), q * t + np.log(0.25)), "0.9967")
shown("start at 1/4: calibrated T2 over T2_eff", T2 / (-2 / q), "1.77")
shown("start at 1/4 with the calibrated T2, last delay", 0.25 * np.exp(-2 * t[-1] / T2), "0.0338")
shown("first value over last value", C[0] / C[-1], "30")

print("The two coherences")
for step, page in zip(-2 * np.diff(t) / np.diff(np.log(second)), ("236", "252", "133", "129")):
    shown("second slot: T2 from one delay to the next", step, page)
for name, y in (("first ", first), ("second", second)):
    print(f"        {name} slot, values:", " ".join(f"{v:.4f}" for v in y))

print("Shot noise, 4000 simulated repeats of nine settings with 4096 shots")
SHOTS, REPEATS = 4096, 4000
rng = np.random.default_rng(3)
SETTINGS = [a + b for a in "XYZ" for b in "XYZ"]
signs = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])    # 1, first, second, both
sim = np.zeros((REPEATS, len(t), 4, 4), complex)
for k, state in enumerate(rho):
    got = {"II": np.ones(REPEATS)}
    for s in SETTINGS:
        ends = [np.kron((PAULI["I"] + x * PAULI[s[0]]) / 2, (PAULI["I"] + y * PAULI[s[1]]) / 2) for x in (1, -1) for y in (1, -1)]
        p = np.clip([np.trace(state @ e).real for e in ends], 0, None)
        n = rng.multinomial(SHOTS, p / p.sum(), size=REPEATS) @ signs.T / SHOTS
        got[s] = n[:, 3]
        if s[1] == "Z":
            got[s[0] + "I"] = n[:, 1]
        if s[0] == "Z":
            got["I" + s[1]] = n[:, 2]
    sim[:, k] = sum(got[w][:, None, None] * np.kron(PAULI[w[0]], PAULI[w[1]]) for w in got) / 4
f_, s_ = np.abs(sim[:, :, 0, 2]) ** 2, np.abs(sim[:, :, 0, 1]) ** 2
t2 = lambda y: -2 / np.polyfit(t, np.log(y).T, 1)[0]


def weighted(y, sd):
    """The single exponential nearest to the values in units of the noise: start, T2, chi^2."""
    fit = least_squares(lambda p: (p[0] * np.exp(-2 * t / p[1]) - y) / sd, [y[0], 280.0])
    return fit.x[0], fit.x[1], 2 * fit.cost


shown("free start: spread of T2_eff", t2(f_ + s_).std(), "12")
shown("free start: spread of the ratio", (T2 / t2(f_ + s_)).std(), "0.07")
shown("first value below 1/4, in standard deviations", (0.25 - C[0]) / (f_ + s_)[:, 0].std(), "7")
shown("second slot: relative noise of the last value", s_[:, -1].std() / second[-1], "0.8")
noise = (f_ + s_).std(axis=0)
m, b = np.polyfit(t, np.log(C), 1)
shown("free start, log-linear: chi^2 on 3", (((np.exp(b + m * t) - C) / noise) ** 2).sum(), "14")
shown("first value below the start of that fit, in standard deviations", (np.exp(b) - C[0]) / noise[0], "3")
start, best, off = weighted(C, noise)
many = np.array([weighted(y, noise)[1] for y in (f_ + s_)[:1000]])
shown("weighted: chi^2 on 3", off, "4")
shown("weighted: start", start, "0.222")
shown("weighted: T2_eff", best, "292")
shown("weighted: spread of T2_eff", many.std(), "7")
shown("weighted: calibrated T2 over T2_eff", T2 / best, "1.64")
shown("weighted: spread of the ratio", (T2 / many).std(), "0.04")
sd = f_.std(axis=0)
shown("first slot, weighted: T2", weighted(first, sd)[1], "358")
shown("first slot, weighted: spread of T2", np.std([weighted(y, sd)[1] for y in f_[:1000]]), "12")
shown("first slot, weighted: chi^2 on 3", weighted(first, sd)[2], "4")
shown("second slot, weighted: chi^2 on 3", weighted(second, s_.std(axis=0))[2], "15")

print("Relaxation")
for q, T1, own, page in (("q13", 334.7, 480.0, "72"), ("q14", 293.3, 511.5, "87")):     # calibration of the day, planner output
    shown(f"{q}: share of relaxation in the calibrated 1/T2, percent", 100 * own / (2 * T1), page)
ideal = np.outer(*2 * [np.array([1, 2 ** -0.5, 2 ** -0.5, 0]) / 2 ** 0.5])
lost = 0.3
kraus = [np.diag([1, (1 - lost) ** 0.5]), np.array([[0, lost ** 0.5], [0, 0]])]
damped = sum(np.kron(a, b) @ ideal @ np.kron(a, b).T for a in kraus for b in kraus)
shown("relaxation alone, 30% lost: C_block over 1/4", 4 * (damped[0, 1] ** 2 + damped[0, 2] ** 2), "0.70")
print("The neighbouring pair q14-q15: when CPsi reaches 1/4 by the echo T2, over when it did")
f = np.roots([1, 0, 1, -1.5])
f = f[abs(f.imag) < 1e-9].real[0]                    # CPsi = f(1+f^2)/6 = 1/4, f = exp(-4 gamma t)
for day, gamma, seen, page in (("2026-04-16", 0.00131, 22.7, "1.3"), ("2026-04-26", 1 / (2 * 303), 2.49, "9")):
    shown(day, -np.log(f) / (4 * gamma) / seen, page)

print("Which setting gave the strings with an I?  READ, the file does not say")
# The block between 1 and 2 excitations is nearly empty, so at late times shot noise alone fills it,
# and how much depends on the setting XI, YI, IX and IY were read from.
left = [s["C_block_n1"] for s in run["t_snapshots"]]
for z in "XYZ":
    row = []
    for k in (3, 4):
        state = rho[k].copy()
        state[1:3, 3] = state[3, 1:3] = 0
        got = {"II": np.ones(20000)}
        for s in SETTINGS:
            ends = [np.kron((PAULI["I"] + x * PAULI[s[0]]) / 2, (PAULI["I"] + y * PAULI[s[1]]) / 2) for x in (1, -1) for y in (1, -1)]
            p = np.clip([np.trace(state @ e).real for e in ends], 0, None)
            n = rng.multinomial(SHOTS, p / p.sum(), size=20000) @ signs.T / SHOTS
            got[s] = n[:, 3]
            if s[1] == z:
                got[s[0] + "I"] = n[:, 1]
            if s[0] == z:
                got["I" + s[1]] = n[:, 2]
        cells = [sum(got[w] * np.kron(PAULI[w[0]], PAULI[w[1]])[a, 3] for w in got) / 4 for a in (1, 2)]
        block = sum(abs(c) ** 2 for c in cells)
        row.append(f"mean {block.mean():.1e}, as small as stored in {(block <= left[k]).mean():.3f} of the repeats")
    print(f"        from the setting with {z} in the empty place: " + "; ".join(row))
print(f"        stored at 360 and 480 us: {left[3]:.1e}, {left[4]:.1e}")
print("  trace of every reconstructed state:", " ".join(f"{np.trace(r).real:.12g}" for r in rho),
      "  <II> in the file:", sorted({s["expectations"].get("I,I", s["expectations"].get("II")) for s in run["t_snapshots"]}))
print("done" if not FAILED else f"FAILED: {FAILED}")
sys.exit(bool(FAILED))
