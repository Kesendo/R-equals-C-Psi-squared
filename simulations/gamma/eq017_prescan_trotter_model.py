"""EQ-017 Phase 2: the chain's own prediction is the Aer pre-scan.

A single-excitation model of the Phase 2 circuit (|10000> on the 5-site chain,
30 first-order Trotter steps of one bond after another, angle J*dt per bond,
J = 1.838 entered as rad/us, dt = 0.5 us), with each step's coherence
rho_ij damped by exp(-(g_i + g_j) dt): the coherence book of the run's Aer noise
(thermal_relaxation_error with T2 = 1/g, T1 effectively infinite). The pair
observable L1 = 2|rho_ab| is fitted as the run script fits it
(log(L1_obs/L1_ref) over t > 0, weights L1_ref, points below 1e-3 dropped).

It reproduces the stored pre-scan slopes of the hardware JSON, so the pre-scan is
the chain's prediction under those rates; 2*gamma0_floor and g_a + g_b are the
pair's coherence rates without hopping. Prints both and the hardware ratios.
"""
import json
import sys
from pathlib import Path

import numpy as np

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

DATA = Path(__file__).resolve().parents[2] / "data" / "ibm_chain_gamma0_april2026"
h = json.loads((DATA / "chain_gamma0_hardware_20260419_110200.json").read_text())

N, J, DT, STEPS = 5, h["J_rad_per_us"], h["dt_us"], 30
PAIRS = [(0, 1), (1, 2), (2, 3), (3, 4)]
t_grid = np.array(h["t_us_grid"])
g_local = np.array(h["gamma_phi_local_per_us"])
g_floor = h["gamma_0_floor_per_us"]


def bond(a):
    U = np.eye(N, dtype=complex)
    c, s = np.cos(J * DT), np.sin(J * DT)
    U[a, a] = U[a + 1, a + 1] = c
    U[a, a + 1] = U[a + 1, a] = -1j * s
    return U


def trajectory(g):
    rho = np.zeros((N, N), complex)
    rho[0, 0] = 1.0
    damp = np.exp(-np.add.outer(g, g) * DT)
    np.fill_diagonal(damp, 1.0)
    out = {0.0: rho.copy()}
    for step in range(1, STEPS + 1):
        for a in range(N - 1):
            U = bond(a)
            rho = U @ rho @ U.conj().T
        rho = rho * damp
        out[round(step * DT, 6)] = rho.copy()
    return out


def fit(t, obs, ref, thr=1e-3):
    m = (t > 0) & (obs > thr) & (ref > thr)
    slope, _ = np.polyfit(t[m], np.log(obs[m] / ref[m]), 1, w=ref[m])
    return -slope


def l1(traj, a, b):
    return np.array([2 * abs(traj[round(t, 6)][a, b]) for t in t_grid])


ref = trajectory(np.zeros(N))
floor = trajectory(np.full(N, g_floor))
local = trajectory(g_local)

print(f"{'pair':<9}{'model floor':>13}{'stored':>13}{'/2g0':>7}{'model local':>13}{'stored':>13}{'/(ga+gb)':>10}{'hw/floor':>10}{'hw/local':>10}")
dev = 0.0
for (a, b), p in zip(PAIRS, h["pair_labels"]):
    mf = fit(t_grid, l1(floor, a, b), l1(ref, a, b))
    ml = fit(t_grid, l1(local, a, b), l1(ref, a, b))
    sf = h["aer_prescan_slopes"]["pure_floor"][p]["gamma_eff"]
    sl = h["aer_prescan_slopes"]["pure_local"][p]["gamma_eff"]
    hw = h["hw_slope_fits"][p]["hw_gamma_eff"]
    dev = max(dev, abs(mf / sf - 1), abs(ml / sl - 1))
    print(f"{p:<9}{mf:13.7f}{sf:13.7f}{mf / (2 * g_floor):7.3f}{ml:13.7f}{sl:13.7f}{ml / (g_local[a] + g_local[b]):10.3f}{hw / sf:10.1f}{hw / sl:10.1f}")
print(f"largest relative deviation of the model from the stored pre-scan slopes: {dev:.1e}")
assert dev < 1e-6, "the single-excitation Trotter model does not reproduce the pre-scan"
