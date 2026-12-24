"""Truth gates for the Torino shadow records.

The records: the Q52 tomography of 2026-02-09 (data/ibm_tomography_feb2026/), the March 9 shadow run on
Q80 and Q102 with its simulator null (data/ibm_shadow_march2026/), and the Ramsey fits of March 12 and 18
(data/ibm_run3_march2026/). Recomputed here from the raw JSON: the numbers that
experiments/hardware/FIXED_POINT_SHADOW.md and experiments/hardware/RESIDUAL_ANALYSIS.md rest on; the two-fits ratio, the
bi-exponential slow tail and the early rotation of experiments/hardware/IBM_ABSORPTION_THEOREM.md; the crossing
entry's t*, 9.1%, CPsi(0) and late purity and the absorption entry's 1.03 and 2.8% in the two Torino registry
entries; the figure readings visualizations/README.md gives for the two crossing figures; the lines of
simulations/results/cockpit_validation.txt; the table of docs/BOTH_SIDES_VISIBLE.md with F35, the image of
one qubit under the mirror, whose identities are checked in exact arithmetic; that page's diaries and counts
against the calibration history (data/ibm_history/ibm_torino_history.csv), with that file's README; the three-model table of
experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md, which scores the normalized purity, with F24's two comparisons;
the counts that page and experiments/hardware/IBM_HARDWARE_SYNTHESIS.md take from the same history, with the
latter's Run 3 table, how the crossing is read off those eight samples, and its tables of the chain run of March 24
(data/ibm_sacrifice_zone_march2026/), the shot noise of those tables, and what a perfect start does to the 1.9%;
and what hypotheses/RESONANCE_NOT_CHANNEL.md says of the impedance and of the chain run.

How a value is compared, and why:
  * An exact identity is compared exactly: the stored axis delay_over_T2 = t/T2_echo, Psi = 2|rho01| and
    CPsi = C*Psi, the uniform delay grid, the scheduling proxy T2_star_us = T2_us/2.5, the raw count
    ratios behind the stored Pauli readings, the two-fits absorption ratio with one T1 on both sides.
  * A fit or optimizer output is compared at the rounding the documents print. The solvers converge at
    least two decades below the last printed digit, so what can fail is the printed digit itself.
  * A Monte Carlo value is compared with its own standard error: the cited value must lie within four
    standard errors of the estimate, plus half a unit of the cited value's last digit.

No producer is imported; the framework is, for its letter rule of the mirror alone. The cockpit producer runs in a subprocess with its output redirected to a
scratch file; that output must equal the committed results file, line endings normalized (Python writes
the platform's, git checks out the configured ones).

Run with explicit paths only (python -m pytest simulations/tests/test_torino_shadow_records.py).
"""
from __future__ import annotations

import copy
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import sympy as sp
from scipy import stats
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, curve_fit, least_squares, minimize, minimize_scalar

ROOT = Path(os.environ.get("RCPSI_REPO_ROOT") or Path(__file__).resolve().parents[2])
sys.path.insert(0, str(ROOT / "simulations"))
from framework.pauli import PAULI_LABELS  # noqa: E402
from framework.symmetry import pi_action  # noqa: E402

Q52_JSON = "data/ibm_tomography_feb2026/tomography_ibm_torino_20260209_131521.json"
FIXTURE_JSON = "data/ibm_tomography_feb2026/simulator_test_20260209_125106.json"
MARCH_JSON = "data/ibm_shadow_march2026/shadow_hardware_combined_20260309_181852.json"
MARCH_SIM_JSON = "data/ibm_shadow_march2026/shadow_simulate_20260309_181709.json"
RAMSEY_MAR12 = "data/ibm_run3_march2026/ramsey_march12_20260312.json"
RAMSEY_MAR18 = "data/ibm_run3_march2026/ramsey_sameday_20260318.json"
RUN3_JSON = "data/ibm_run3_march2026/palindrome_ibm_torino_20260318_191348.json"
HISTORY_CSV = "data/ibm_history/ibm_torino_history.csv"
CHAIN_RUN = "data/ibm_sacrifice_zone_march2026/sacrifice_zone_hw_{}.json"
R_STAR = 0.21275477982200533  # the threshold of test_truth_gates.py
SHOT_SIGMA = 1.0 / (2.0 * np.sqrt(8192))  # shot noise of one component of rho01 near zero
Q52_LATE_MEAN = 0.0185  # the 15-sample late mean at t/T2_echo >= 1.25, as the pages quote it


def load(path: str) -> dict:
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def assert_mc(estimate: float, standard_error: float, cited: float, decimals: int, label: str) -> None:
    """A Monte Carlo estimate against a cited value: four standard errors plus half a printed unit."""
    bound = 4.0 * standard_error + 0.5 * 10.0 ** (-decimals)
    assert abs(estimate - cited) <= bound, f"{label}: {estimate} vs cited {cited} (bound {bound:.2e})"


def sem(values) -> float:
    values = np.asarray(values)
    return float(values.std(ddof=1) / np.sqrt(len(values)))


# ------------------------------------------------------------------------------------------ Q52 record
class Q52:
    def __init__(self, record: dict):
        self.record = record
        self.T1 = float(record["T1_us"])
        self.T2e = float(record["T2_us"])
        raw = record["raw_tomography"]
        self.t = np.array([float(r["delay_us"]) for r in raw])
        rho = np.array([np.array(r["density_matrix_real"]) + 1j * np.array(r["density_matrix_imag"]) for r in raw])
        self.r01 = rho[:, 0, 1]
        self.a = np.abs(self.r01)
        self.X = 2.0 * self.r01.real
        self.Y = -2.0 * self.r01.imag
        self.Z = (rho[:, 0, 0] - rho[:, 1, 1]).real
        self.x = self.t / self.T2e
        self.late = self.x >= 1.0


def late_direction_counts(record: Q52) -> tuple[int, int, int]:
    """(late samples, how many with Re > 0, how many with Im < 0)."""
    late = record.r01[record.late]
    return int(late.size), int(np.sum(late.real > 0)), int(np.sum(late.imag < 0))


def late_phase_drift(record: Q52):
    """Straight-line drift of the unwrapped late phases, in degrees per microsecond."""
    return stats.linregress(record.t[record.late], np.degrees(np.unwrap(np.angle(record.r01[record.late]))))


def envelope(t):
    """The early coherence envelope of the record (the fit above the 0.005 noise floor)."""
    return 0.4785 * np.exp(-np.asarray(t) / 110.73)


def mean_direction(values) -> tuple[float, float]:
    """Direction of the mean of complex samples and its standard error, in degrees (first-order propagation with
    the Re/Im covariance neglected; on the late Q52 samples that is the cautious side, 5.5 deg against 4.7 with it)."""
    values = np.asarray(values)
    z = values.mean()
    se = np.sqrt((z.imag * sem(values.real)) ** 2 + (z.real * sem(values.imag)) ** 2) / abs(z) ** 2
    return float(np.degrees(np.angle(z))), float(np.degrees(se))


def fixed_point_r_minus(record) -> complex:
    """R- = (1 - 2 C Psi - i sqrt(4 C Psi - 1)) / (2 C) at the last sample before the crossing, as proposed."""
    analysis = record.record["analysis"]
    k = max(i for i, a in enumerate(analysis) if a["cpsi_measured"] >= 0.25)
    c, psi = analysis[k]["C_measured"], analysis[k]["psi_measured"]
    return (1 - 2 * c * psi - 1j * np.sqrt(4 * c * psi - 1)) / (2 * c)


def quadrant(z: complex) -> int:
    return 1 if z.real > 0 and z.imag >= 0 else 2 if z.real <= 0 < z.imag else 3 if z.real < 0 and z.imag <= 0 else 4


@pytest.fixture(scope="module")
def q52():
    return Q52(load(Q52_JSON))


def test_q52_axis_grid_and_stored_derived_quantities_are_exact(q52):
    analysis = q52.record["analysis"]
    assert len(q52.t) == len(analysis) == 25 and q52.record["shots"] == 8192
    # the stored axis is t over the calibration echo time, exactly
    assert all(a["delay_over_T2"] == q52.t[k] / q52.T2e for k, a in enumerate(analysis))
    # the 25 delays are one uniform grid of T2_echo/8, not logarithmic
    assert np.array_equal(q52.t, np.arange(25) * (q52.T2e / 8))
    assert f"{q52.T2e / 8:.2f}" == "37.28" and f"{1e3 / (q52.T2e / 8):.6f}" == "26.823361"
    # Psi = 2|rho01| and CPsi = C*Psi exactly, so r(|rho01|, 1/4 - CPsi) reuses one quantity
    psi = np.array([a["psi_measured"] for a in analysis])
    cpsi = np.array([a["cpsi_measured"] for a in analysis])
    c = np.array([a["C_measured"] for a in analysis])
    assert np.array_equal(psi, 2.0 * q52.a) and np.array_equal(cpsi, c * psi)
    r = np.corrcoef(q52.a[q52.late], 0.25 - cpsi[q52.late])[0, 1]
    assert f"{r:.4f}" == "-0.9955"
    # T2_echo is 2.7 free-decay times on this qubit; the late window starts where 7% of the coherence is left
    assert (f"{q52.T2e / 110.7:.1f}", f"{np.exp(-q52.T2e / 110.7):.3f}") == ("2.7", "0.068")
    # the stored Pauli readings are raw count ratios, 2n/8192 - 1 with n an integer: no readout mitigation
    counts = (np.concatenate([q52.X, q52.Y, q52.Z]) + 1.0) * 4096.0
    assert np.max(np.abs(counts - np.rint(counts))) < 1e-9


def test_q52_late_direction_is_static_with_equal_x_and_y_offsets(q52):
    late = q52.late
    assert late_direction_counts(q52) == (17, 17, 17)
    mean = q52.r01[late].mean()
    assert (f"{mean.real:+.5f}", f"{mean.imag:+.5f}") == ("+0.01137", "-0.01279")
    assert (f"{np.degrees(np.angle(mean)):.1f}", f"{np.degrees(np.angle(q52.r01[late])).mean():.0f}") == ("-48.4", "-44")
    assert (f"{q52.r01[late].real.std():.5f}", f"{q52.r01[late].imag.std():.5f}") == ("0.00499", "0.00805")
    x_late, y_late = q52.X[late], q52.Y[late]
    assert (f"{x_late.mean():.4f}", f"{sem(x_late):.4f}") == ("0.0227", "0.0025")
    assert (f"{y_late.mean():.4f}", f"{sem(y_late):.4f}") == ("0.0256", "0.0040")
    assert (f"{x_late.mean() / sem(x_late):.1f}", f"{y_late.mean() / sem(y_late):.1f}") == ("9.1", "6.4")
    # <X> = <Y> at every cut, and the mean direction with its standard error
    expected = {1.0: (17, "-0.0028", "0.0041", "0.7", "-48.4", "5.5"),
                1.25: (15, "-0.0045", "0.0044", "1.0", "-50.2", "5.8"),
                1.5: (13, "-0.0063", "0.0049", "1.3", "-51.9", "5.6")}
    for cut, (n, diff, diff_se, sigmas, angle, angle_se) in expected.items():
        m = q52.x >= cut
        d = (q52.X - q52.Y)[m]
        got_angle, got_error = mean_direction(q52.r01[m])
        got = (int(m.sum()), f"{d.mean():+.4f}", f"{sem(d):.4f}", f"{abs(d.mean()) / sem(d):.1f}",
               f"{got_angle:.1f}", f"{got_error:.1f}")
        assert got == (n, diff, diff_se, sigmas, angle, angle_se), (cut, got)
    # the late phase does not rotate
    drift = late_phase_drift(q52)
    assert f"{drift.slope:.3f}" == "-0.040" and f"{drift.pvalue:.2f}" == "0.18"
    # <Z> climbs across the late samples as the qubit relaxes
    assert (f"{q52.Z[0]:.3f}", f"{q52.Z[late].min():.2f}", f"{q52.Z[late].max():.2f}") == ("0.005", "0.50", "0.71")
    # 9 of the 15 phases at t/T2_echo >= 1.25 fall in the -60 deg bin, 4 in the -30 deg bin
    bins = np.rint(np.degrees(np.angle(q52.r01[q52.x >= 1.25])) / 30.0) * 30
    assert (int(np.sum(bins == -60)), int(np.sum(bins == -30))) == (9, 4)


@pytest.fixture(scope="module")
def late_fits(q52):
    """The three late-only offset fits the pages quote: a constant from 300 us, a constant plus the decaying
    rotation from 300 us and from 250 us."""
    return [offset_fit(q52.t, q52.r01, 300.0, False), offset_fit(q52.t, q52.r01, 300.0, True),
            offset_fit(q52.t, q52.r01, 250.0, True)]


def late_direction_distance(record, r_minus: complex) -> float:
    """Standard errors between the late mean direction and the fixed point's."""
    angle, error = mean_direction(record.r01[record.late])
    return (np.degrees(np.angle(r_minus)) - angle) / error


def test_q52_neither_tracked_nor_froze_at_the_fixed_point(q52, late_fits):
    """The proposal, tested on its own record: the phase at the crossing and after it, and the late direction
    against the fixed point's. (The pre-registered question is cross-qubit; one record cannot test it.)"""
    t_star = float(q52.record["crossing_us"])
    k = int(np.searchsorted(q52.t, t_star))
    assert (f"{q52.t[k - 1]:.1f}", f"{t_star:.1f}", f"{q52.t[k]:.1f}") == ("111.8", "114.7", "149.1")
    phases = np.degrees(np.angle(q52.r01))
    assert [f"{p:+.1f}" for p in phases[k - 1:k + 4]] == ["+79.4", "+89.0", "-48.1", "-146.9", "+100.0"]
    assert (f"{q52.t[k + 3]:.1f}", f"{q52.t[k + 4]:.1f}") == ("261.0", "298.2")
    # the phase is still turning 150 us after the crossing (the last turning sample, 261 us), and the fixed
    # direction starts at the next sample, t = T2_echo = 298 us
    assert round(q52.t[k + 3] - t_star, -1) == 150.0 and q52.x[k + 4] == 1.0
    # sampled to the March depth (the envelope above 9% of its start) the record turns through all four quadrants
    deep = envelope(q52.t) / envelope(0.0) >= 0.09
    assert int(deep.sum()) == 8 and f"{q52.t[deep][-1]:.1f}" == "261.0"
    assert {quadrant(z) for z in q52.r01[deep]} == {1, 2, 3, 4}
    # the late direction is not the fixed point's: 4.4 standard errors from R-, 0.6 from -45 deg
    r_minus = fixed_point_r_minus(q52)
    angle, error = mean_direction(q52.r01[q52.late])
    assert (f"{np.degrees(np.angle(r_minus)):.1f}", f"{angle:.1f}", f"{error:.1f}") == ("-24.1", "-48.4", "5.5")
    assert (f"{late_direction_distance(q52, r_minus):.1f}", f"{abs(angle + 45.0) / error:.1f}") == ("4.4", "0.6")
    # with the Re/Im covariance (sample r = -0.27) the error is 4.7 deg and the distance 5.1: 4.4 is the cautious figure
    late = q52.r01[q52.late]
    mean = late.mean()
    cov = np.cov(np.vstack([late.real, late.imag])) / late.size
    grad = np.array([-mean.imag, mean.real]) / abs(mean) ** 2
    full = np.degrees(np.sqrt(grad @ cov @ grad))
    assert (f"{np.corrcoef(late.real, late.imag)[0, 1]:.2f}", f"{full:.1f}",
            f"{(np.degrees(np.angle(r_minus)) - angle) / full:.1f}") == ("-0.27", "4.7", "5.1")
    # each late-only fit sits 4.0 to 4.3 standard errors from R- and within 0.6 to 1.5 of -45 deg
    from_r = [(np.degrees(np.angle(r_minus)) - np.degrees(np.angle(c))) / np.degrees(se) for c, _, se in late_fits]
    from_45 = [abs(np.degrees(np.angle(c)) + 45.0) / np.degrees(se) for c, _, se in late_fits]
    assert (f"{min(from_r):.1f}", f"{max(from_r):.1f}") == ("4.0", "4.3")
    assert (f"{min(from_45):.1f}", f"{max(from_45):.1f}") == ("0.6", "1.5")
    # a static component of about 0.017, which an exponential envelope reaches near 3.3 T2*; it showed from 2.7 T2*
    offset = abs(q52.r01[q52.late].mean())
    assert f"{offset:.3f}" == "0.017"
    assert (f"{np.log(0.4785 / offset):.1f}", f"{q52.t[k + 4] / 110.7:.1f}") == ("3.3", "2.7")


def test_q52_early_component_rotates_and_the_470_us_line_mixes_two_components(q52):
    phases = np.degrees(np.angle(q52.r01[:5]))
    assert [f"{p:+.1f}" for p in phases] == ["+1.1", "-62.4", "-146.7", "+79.4", "+89.0"]
    slope = np.polyfit(q52.t[:5], np.unwrap(np.angle(q52.r01[:5])), 1)[0]
    assert (f"{slope:.6f}", f"{slope / (2 * np.pi) * 1e3:.3f}") == ("-0.035696", "-5.681")
    assert (f"{np.degrees(slope * q52.T2e / 8):.1f}", f"{2 * np.pi / abs(slope):.0f}") == ("-76.2", "176")
    early = q52.t < 300
    slope300 = np.polyfit(q52.t[early], np.unwrap(np.angle(q52.r01[early])), 1)[0]
    assert f"{slope300 / (2 * np.pi) * 1e3:.1f}" == "-6.9"
    steps = np.degrees(np.angle(q52.r01[1:9] / q52.r01[:8]))
    assert [f"{s:+.1f}" for s in steps] == ["-63.5", "-84.3", "-133.9", "+9.6", "-137.0", "-98.9", "-113.1", "-142.8"]
    # the producer's "Detuning from phase": one line through the 24 samples above 0.01, 16 of them static
    above = q52.a > 0.01
    line = np.polyfit(q52.t[above], np.unwrap(np.angle(q52.r01[above])), 1)[0]
    assert above.sum() == 24 and (above & q52.late).sum() == 16
    assert (f"{line:.4f}", f"{2 * np.pi / abs(line):.0f}") == ("-0.0134", "470")
    # the early magnitude falls as 0.48 exp(-t/110 us)
    popt = curve_fit(lambda tt, A, T: A * np.exp(-tt / T), q52.t[q52.a > 0.005], q52.a[q52.a > 0.005],
                     p0=[q52.a[0], 100])[0]
    assert (f"{popt[0]:.2f}", f"{popt[1]:.1f}") == ("0.48", "110.7")


def test_q52_tail_slope_depends_on_the_cut(q52):
    expected = {  # cut: (samples, slope per T2_echo, two-sided p, 95% interval)
        ">=1.0": (17, "+0.00699", "0.014", ("+0.00164", "+0.01234")),
        ">=1.25": (15, "+0.00878", "0.015", ("+0.00203", "+0.01554")),
        ">=1.5": (13, "+0.00819", "0.053", ("-0.00013", "+0.01651")),
        ">1.5": (12, "+0.01041", "0.033", ("+0.00103", "+0.01978")),
    }
    masks = {">=1.0": q52.x >= 1.0, ">=1.25": q52.x >= 1.25, ">=1.5": q52.x >= 1.5, ">1.5": q52.x > 1.5}
    for cut, (n, slope, p, (lo, hi)) in expected.items():
        mask = masks[cut]
        fit = stats.linregress(q52.x[mask], q52.a[mask])
        tcrit = stats.t.ppf(0.975, mask.sum() - 2)
        got = (int(mask.sum()), f"{fit.slope:+.5f}", f"{fit.pvalue:.3f}",
               (f"{fit.slope - tcrit * fit.stderr:+.5f}", f"{fit.slope + tcrit * fit.stderr:+.5f}"))
        assert got == (n, slope, p, (lo, hi)), (cut, got)
    fit = stats.linregress(q52.x[masks[">=1.5"]], q52.a[masks[">=1.5"]])
    assert f"{fit.slope / q52.T2e:.2e}" == "2.75e-05" and f"{fit.rvalue:.4f}" == "0.5469"
    tail = q52.a[masks[">=1.5"]]
    assert not np.all(np.diff(tail) > 0)  # the amplitudes are non-monotone
    # the late local maxima sit on the sampling grid of 0.125 T2_echo
    xl, al = q52.x[q52.late], q52.a[q52.late]
    peaks = [i for i in range(1, len(al) - 1) if al[i] > al[i - 1] and al[i] > al[i + 1] and xl[i] >= 1.5]
    assert [f"{xl[i]:.3f}" for i in peaks] == ["1.500", "1.750", "2.000", "2.625"]
    # two roundings (the delay product and the quotient by T2_echo) separate x*8 from an integer
    assert np.max(np.abs(xl * 8 - np.rint(xl * 8))) < 1e-12


def run_null(t, T2s, runs, rng, offset=0j, amplitude=0.5):
    """The recorded null: amplitude exp(-t/T2*) at one random phase per run, binomial X and Y shots at 8192."""
    phi = rng.uniform(0.0, 2.0 * np.pi, size=(runs, 1))
    rho01 = amplitude * np.exp(-t / T2s)[None, :] * np.exp(1j * phi) + offset
    px = np.clip((1.0 + 2.0 * rho01.real) / 2.0, 0.0, 1.0)
    py = np.clip((1.0 - 2.0 * rho01.imag) / 2.0, 0.0, 1.0)
    xm = 2.0 * rng.binomial(8192, px) / 8192 - 1.0
    ym = 2.0 * rng.binomial(8192, py) / 8192 - 1.0
    return np.abs((xm - 1j * ym) / 2.0)


def test_q52_excess_over_the_rebuilt_null_is_real_and_robust(q52):
    rng = np.random.default_rng(20260209)
    selected = q52.t > 370  # the 15 samples at t/T2_echo >= 1.25
    assert selected.sum() == 15 and np.array_equal(selected, q52.x >= 1.25)
    observed = q52.a[selected].mean()
    assert f"{observed:.5f}" == "0.01852" and f"{observed:.4f}" == f"{Q52_LATE_MEAN:.4f}"
    samples = run_null(q52.t, 110.2, 10000, rng)
    late_means = samples[:, selected].mean(axis=1)
    m, s = late_means.mean(), late_means.std(ddof=1)
    assert_mc(m, s / np.sqrt(10000), 0.00859, 5, "rebuilt null mean")
    assert_mc(m, s / np.sqrt(10000), 0.00861, 5, "recorded null mean")
    assert_mc(s, s / np.sqrt(2 * 9999), 0.00105, 5, "null spread")
    assert int((late_means >= observed).sum()) == 0
    z = (observed - m) / s
    z_error = 1.0 / np.sqrt(10000) + z / np.sqrt(2 * 9999)
    assert abs(z - 9.5) <= 4.0 * z_error + 0.05, z
    # 9 of 25 samples above the per-sample 99th percentile, two early and seven late; one of them
    # (t/T2_echo = 2.125) sits inside the percentile's own rank uncertainty (four binomial standard
    # deviations of the rank), every other sample clears it
    above = q52.a > np.percentile(samples, 99, axis=0)
    assert [float(v) for v in np.round(q52.x[above], 3)] == [0.25, 0.375, 2.0, 2.125, 2.375, 2.5, 2.625, 2.875, 3.0]
    ordered = np.sort(samples, axis=0)
    rank_sd = np.sqrt(10000 * 0.99 * 0.01)
    low = ordered[int(9900 - 4 * rank_sd)]
    high = ordered[int(9900 + 4 * rank_sd)]
    edge = (q52.a > low) & (q52.a <= high)
    assert [float(v) for v in np.round(q52.x[edge], 3)] == [2.125]
    at_2625 = np.flatnonzero(np.isclose(q52.x, 2.625))[0]
    assert low[at_2625] <= 0.0167 <= high[at_2625] and f"{q52.a[at_2625] / 0.0167:.1f}" == "2.2"
    # robust to the decay constant; only 150 us, far off the fitted 110, lets a handful through
    for T2s in (100.0, 110.0, 120.0, 130.0):
        assert int((run_null(q52.t, T2s, 4000, rng)[:, selected].mean(axis=1) >= observed).sum()) == 0, T2s
    at_150 = int((run_null(q52.t, 150.0, 4000, rng)[:, selected].mean(axis=1) >= observed).sum())
    assert 0 < at_150 <= 20
    # with the fitted amplitude 0.48 instead of the ideal 1/2 the null's late mean drops to 0.00849
    fitted = run_null(q52.t, 110.2, 10000, rng, amplitude=0.4785)[:, selected].mean(axis=1)
    assert_mc(fitted.mean(), fitted.std(ddof=1) / np.sqrt(10000), 0.00849, 5, "null at the fitted amplitude")
    assert int((fitted >= observed).sum()) == 0
    # an offset of the late samples' own size (delta = 0.024) added to the null reproduces the late mean
    with_offset = run_null(q52.t, 110.2, 4000, rng, offset=(0.024 - 0.024j) / 2)[:, selected].mean(axis=1)
    mo, so = with_offset.mean(), with_offset.std(ddof=1)
    assert_mc(mo, so / np.sqrt(4000), 0.0186, 4, "null plus the late offset")
    assert_mc(so, so / np.sqrt(2 * 3999), 0.0028, 4, "null plus the late offset, spread")
    assert f"{(q52.X[q52.late].mean() + q52.Y[q52.late].mean()) / 2:.3f}" == "0.024"


def basis_change_readings(eta):
    """Exact (sympy): the Pauli coefficients of what a Z measurement reads after the X and after the Y basis change,
    with the basis-change pulse over-rotated by eta. The X change is rz(pi/2) sx rz(pi/2), the IBM form of a
    Hadamard; the Y change puts S-dagger in front of it. Also returns the Hadamard itself."""
    pauli_x = sp.Matrix([[0, 1], [1, 0]])
    pauli_y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    pauli_z = sp.diag(1, -1)
    rz = sp.diag(sp.exp(-sp.I * sp.pi / 4), sp.exp(sp.I * sp.pi / 4))
    theta = sp.pi / 2 + eta
    sx = sp.cos(theta / 2) * sp.eye(2) - sp.I * sp.sin(theta / 2) * pauli_x
    hadamard = rz * sx * rz

    def reads(u):
        observable = u.H * pauli_z * u
        return [sp.simplify(sp.expand_complex((observable * p).trace() / 2)) for p in (pauli_x, pauli_y, pauli_z)]

    return reads(hadamard), reads(hadamard * sp.diag(1, -sp.I)), hadamard, pauli_z


def test_q52_the_record_does_not_rank_the_two_measurement_forms(q52):
    # the leak: one pulse error leaks <Z> into the X and the Y reading with the same coefficient, -sin(eta), because
    # the S-dagger that makes the Y change out of the X one commutes with Z; exact, and exactly the ideal at eta = 0
    eta = sp.symbols("eta", real=True)
    x_reads, y_reads, hadamard, pauli_z = basis_change_readings(eta)
    assert [sp.simplify(c - e) for c, e in zip(x_reads, (sp.cos(eta), 0, -sp.sin(eta)))] == [0, 0, 0]
    assert [sp.simplify(c - e) for c, e in zip(y_reads, (0, sp.cos(eta), -sp.sin(eta)))] == [0, 0, 0]
    # a |+> made with the same pulse starts at <Z> = -sin(eta), the leak coefficient itself
    prepared = hadamard * sp.Matrix([1, 0])
    assert sp.simplify(sp.expand_complex((prepared.H * pauli_z * prepared)[0]) + sp.sin(eta)) == 0
    # a pulse 0.04 rad short reads a coherence-free state with <Z> = 0.71 as <X> = <Y> = +0.028
    assert f"{float(-sp.sin(-0.04) * 0.71):+.3f}" == "+0.028"
    # the two forms on the 34 late readings, one parameter each (shot-noise chi2, 33 degrees of freedom each)
    sigma = 1.0 / np.sqrt(8192)  # shot noise of one Pauli expectation near zero
    readings = np.concatenate([q52.X[q52.late], q52.Y[q52.late]])
    z_late = np.concatenate([q52.Z[q52.late], q52.Z[q52.late]])
    delta = readings.mean()
    eps = float(readings @ z_late / (z_late @ z_late))
    chi_delta = np.sum((readings - delta) ** 2) / sigma ** 2
    chi_eps = np.sum((readings - eps * z_late) ** 2) / sigma ** 2
    assert (readings.size, f"{delta:.3f}", f"{chi_delta:.1f}", f"{eps:.3f}", f"{chi_eps:.1f}") == \
        (34, "0.024", "50.5", "0.039", "45.4")
    # the chi2 pair leans toward the leak (likelihood ratio ~13, p 0.03 against 0.07) without deciding
    assert (f"{np.exp((chi_delta - chi_eps) / 2):.0f}", f"{stats.chi2.sf(chi_delta, 33):.2f}",
            f"{stats.chi2.sf(chi_eps, 33):.2f}") == ("13", "0.03", "0.07")
    # the late slopes on <Z> separate neither form: <X> sits on the leak's 0.039 and 0.8 sigma from 0, <Y> is
    # steeper than both (1.8 sigma above the leak, 2.4 sigma above 0)
    sx_fit = stats.linregress(q52.Z[q52.late], q52.X[q52.late])
    sy_fit = stats.linregress(q52.Z[q52.late], q52.Y[q52.late])
    assert (f"{sx_fit.slope:.2f}", f"{sx_fit.stderr:.2f}", f"{sy_fit.slope:.2f}", f"{sy_fit.stderr:.2f}") == \
        ("0.04", "0.04", "0.15", "0.06")
    assert abs(sx_fit.slope - eps) < sx_fit.stderr and abs(sy_fit.slope - eps) < 2 * sy_fit.stderr
    assert sx_fit.slope < 2 * sx_fit.stderr and sy_fit.slope < 3 * sy_fit.stderr
    # the first sample splits: <Y> stands against the asymmetry (a 2.6 deg phase error inside that reading), not
    # against the leak; <Z> stands against the leak only if the preparation shares the pulse
    assert (f"{q52.Y[0]:+.3f}", f"{sigma:.3f}", f"{(q52.Y[0] - 0.024) / sigma:.1f}") == ("-0.018", "0.011", "-3.8")
    assert f"{(q52.Y[0] - eps * q52.Z[0]) / sigma:.1f}" == "-1.6"
    phase_error = np.degrees(np.arctan2(q52.Y[0] - 0.024, q52.X[0] - 0.024))
    assert f"{phase_error:.1f}" == "-2.6"
    assert (f"{q52.Z[0]:+.3f}", f"{(q52.Z[0] - 0.024) / sigma:.1f}", f"{(eps - q52.Z[0]) / sigma:.1f}") == \
        ("+0.005", "-1.7", "3.0")
    # the <Z> relaxation intercept leans to the asymmetry, with the relaxation time fitted (241 us) ...
    f = lambda tt, req, d, rate: req + d * np.exp(-rate * tt)
    popt, pcov = curve_fit(f, q52.t, q52.Z, p0=[0.7, -0.7, 1 / q52.T1])
    grad = np.array([1.0, 1.0, 0.0])
    intercept, intercept_error = popt[0] + popt[1], np.sqrt(grad @ pcov @ grad)
    assert (f"{intercept:+.3f}", f"{intercept_error:.3f}", f"{1 / popt[2]:.0f}") == ("+0.021", "0.008", "241")
    assert (f"{(eps - intercept) / intercept_error:.1f}", f"{intercept / intercept_error:.1f}") == ("2.2", "2.5")
    # ... and with the calibration T1 held fixed it reads +0.006 +- 0.007, a fit worse by 14 in shot-noise chi2
    g = lambda tt, req, d: req + d * np.exp(-tt / q52.T1)
    p_cal, c_cal = curve_fit(g, q52.t, q52.Z, p0=[0.7, -0.7])
    z_sigma = np.sqrt(1.0 - q52.Z ** 2) / np.sqrt(8192)
    worse = np.sum(((q52.Z - g(q52.t, *p_cal)) / z_sigma) ** 2) - np.sum(((q52.Z - f(q52.t, *popt)) / z_sigma) ** 2)
    assert (f"{p_cal[0] + p_cal[1]:+.3f}", f"{np.sqrt(np.ones(2) @ c_cal @ np.ones(2)):.3f}", f"{worse:.0f}") == \
        ("+0.006", "0.007", "14")


def offset_fit(t, r01, t_min, with_rotation):
    """Late-only offset fit: a constant, or a constant plus the decaying rotation on the fixed early envelope."""
    m = t >= t_min
    tt, rr = t[m], r01[m]
    if not with_rotation:
        c = rr.mean()
        chi2 = np.sum(np.abs(rr - c) ** 2) / SHOT_SIGMA ** 2
        se = np.sqrt((c.imag * sem(rr.real)) ** 2 + (c.real * sem(rr.imag)) ** 2) / abs(c) ** 2
        return c, chi2 / (2 * m.sum() - 2), se

    def residual(p):
        ph, w, cr, ci = p
        d = rr - (envelope(tt) * np.exp(1j * (ph + w * tt)) + cr + 1j * ci)
        return np.concatenate([d.real, d.imag]) / SHOT_SIGMA

    best = min((least_squares(residual, [ph0, w0, 0.01, -0.01], bounds=([-np.pi, -0.09, -0.1, -0.1], [np.pi, 0.09, 0.1, 0.1]))
                for w0 in np.linspace(-0.08, 0.08, 65) for ph0 in np.linspace(-np.pi, np.pi, 9)), key=lambda s: s.cost)
    dof = 2 * m.sum() - 4
    cov = np.linalg.inv(best.jac.T @ best.jac) * (2 * best.cost / dof)
    cr, ci = best.x[2], best.x[3]
    grad = np.array([0.0, 0.0, -ci, cr]) / (cr ** 2 + ci ** 2)
    return cr + 1j * ci, 2 * best.cost / dof, float(np.sqrt(grad @ cov @ grad))


def test_q52_the_offset_is_there_and_its_direction_is_only_suggestive(q52, late_fits):
    popt, pcov = curve_fit(lambda tt, A, T, c: A * np.exp(-tt / T) + c, q52.t, q52.a, p0=[0.47, 110.0, 0.01])
    assert (f"{popt[2]:.4f}", f"{np.sqrt(pcov[2, 2]):.4f}") == ("0.0123", "0.0051")

    def residual(p, with_offset):
        model = p[0] * np.exp(-q52.t / p[1]) * np.exp(1j * (p[2] + p[3] * q52.t))
        if with_offset:
            model = model + p[4] + 1j * p[5]
        d = q52.r01 - model
        return np.concatenate([d.real, d.imag]) / SHOT_SIGMA

    best = {}
    for with_offset in (False, True):
        extra = [0.01, -0.01] if with_offset else []
        lo = [0, 10, -np.pi, -0.09] + ([-0.1, -0.1] if with_offset else [])
        hi = [1, 1000, np.pi, 0.09] + ([0.1, 0.1] if with_offset else [])
        fits = [least_squares(residual, [0.48, 110.0, 0.0, w0] + extra, args=(with_offset,), bounds=(lo, hi))
                for w0 in np.linspace(-0.08, 0.08, 33)]
        best[with_offset] = min(fits, key=lambda f: f.cost)
    delta = 2.0 * best[False].cost - 2.0 * best[True].cost
    misfit = 2.0 * best[True].cost / 44
    assert (f"{delta:.0f}", f"{misfit:.0f}") == ("117", "34")
    # scaled by the early model's misfit the offset's improvement is not significant
    assert f"{stats.f.sf((delta / 2) / misfit, 2, 44):.2f}" == "0.19"
    # fits of the late samples alone, where a simple model fits, put the offset between -49 and -56 deg
    assert [f"{np.degrees(np.angle(c)):.0f}" for c, _, _ in late_fits] == ["-49", "-55", "-56"]
    assert [f"{chi:.1f}" for _, chi, _ in late_fits] == ["1.7", "1.5", "2.0"]
    assert all(abs(np.degrees(np.angle(c)) + 45.0) <= 1.5 * np.degrees(se) for c, _, se in late_fits)


def test_q52_proposed_fixed_point_and_the_absorption_two_fits_ratio(q52):
    analysis = q52.record["analysis"]
    k = max(i for i, a in enumerate(analysis) if a["cpsi_measured"] >= 0.25)
    c, psi = analysis[k]["C_measured"], analysis[k]["psi_measured"]
    r_minus = (1 - 2 * c * psi - 1j * np.sqrt(4 * c * psi - 1)) / (2 * c)
    assert (f"{q52.t[k]:.1f}", f"{c:.3f}", f"{psi:.3f}") == ("111.8", "0.624", "0.419")
    assert (f"{r_minus.real:.4f}", f"{r_minus.imag:.4f}", f"{np.degrees(np.angle(r_minus)):.1f}") == ("0.3824", "-0.1712", "-24.1")
    # the absorption ratio: coherence fit and population fit of one record, against the calibration T1
    floor = q52.a > 0.005
    alpha_coh = curve_fit(lambda tt, A, a: A * np.exp(-a * tt), q52.t[floor], q52.a[floor],
                          p0=[q52.a[0], 1 / 100], maxfev=5000)[0][1]
    alpha_z = curve_fit(lambda tt, req, d, a: req + d * np.exp(-a * tt), q52.t, q52.Z,
                        p0=[0.7, -0.7, 1 / q52.T1], maxfev=5000)[0][2]
    assert (f"{1 / alpha_coh:.1f}", f"{1 / alpha_z:.1f}") == ("110.7", "241.4")
    excess = alpha_coh - alpha_z / 2
    two_gamma_star = alpha_coh - 1 / (2 * q52.T1)
    assert (f"{excess:.6f}", f"{two_gamma_star:.6f}", f"{excess / two_gamma_star:.2f}") == ("0.006960", "0.006771", "1.03")
    # the whole 3% is the T1 difference: with the population-fit T1 on both sides the ratio is 1 (exact algebra)
    a, az, t1 = sp.symbols("alpha alpha_Z T1", positive=True)
    assert sp.simplify(((a - az / 2) / (a - 1 / (2 * t1))).subs(t1, 1 / az)) == 1
    two_gamma_echo = 1 / q52.T2e - 1 / (2 * q52.T1)
    assert f"{excess / two_gamma_echo:.2f}" == "6.37"


def generalized_crossing(T2s: float, T1: float) -> float:
    r = T2s / T1
    return -np.log(brentq(lambda b: (1 - b ** r + b ** (2 * r) / 2 + b * b / 2) * b - 0.25, 1e-9, 1 - 1e-12))


def test_q52_crossing_compares_one_t2star_on_both_sides(q52):
    floor = q52.a > 0.005
    fit_floor = curve_fit(lambda tt, A, T: A * np.exp(-tt / T), q52.t[floor], q52.a[floor], p0=[q52.a[0], 100])[0][1]
    fit_all = curve_fit(lambda tt, A, T: A * np.exp(-tt / T), q52.t, q52.a, p0=[q52.a[0], 100])[0][1]
    assert (f"{fit_floor:.1f}", f"{fit_all:.1f}") == ("110.7", "110.1")
    t_star = float(q52.record["crossing_us"])
    assert f"{t_star:.1f}" == "114.7"
    rows = {}
    # the registry's T2*(FID) = 110.7 us as it prints it, and the all-samples fit of IBM_QUANTUM_TOMOGRAPHY
    for label, T2s in (("registry", 110.7), ("all samples", fit_all)):
        predicted = generalized_crossing(T2s, q52.T1)
        rows[label] = (f"{T2s / q52.T1:.3f}", f"{predicted:.3f}", f"{t_star / T2s:.3f}", f"{100 * (t_star / T2s / predicted - 1):.1f}")
    assert rows["registry"] == ("0.500", "0.950", "1.036", "9.1")
    assert rows["all samples"] == ("0.498", "0.949", "1.041", "9.7")
    # the summary panel of the older figure takes the same T2* over the relaxation time fitted to the populations
    fitted_T1 = 1 / curve_fit(lambda tt, req, d, a: req + d * np.exp(-a * tt), q52.t, q52.Z,
                              p0=[0.7, -0.7, 1 / q52.T1], maxfev=5000)[0][2]
    predicted = generalized_crossing(fit_all, fitted_T1)
    panel = (f"{fit_all / fitted_T1:.3f}", f"{predicted:.3f}", f"{100 * (t_star / fit_all / predicted - 1):.1f}")
    assert panel == ("0.456", "0.936", "11.3")
    page = " ".join((ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8").split())
    assert f"uses the fitted T\u2081 = {fitted_T1:.0f} \u03bcs (r = {panel[0]}, {panel[1]}, a miss of {panel[2]}%)" in page


def test_q52_slow_tail_registry_crossing_numbers_and_figure_readings(q52):
    # IBM_ABSORPTION_THEOREM section 4: the bi-exponential of the envelope above the 0.005 floor, fitted the way
    # simulations/ibm_absorption_theorem.py fits it (its start and bounds copied, the producer not imported)
    floor = q52.a > 0.005
    single = curve_fit(lambda tt, A, a: A * np.exp(-a * tt), q52.t[floor], q52.a[floor],
                       p0=[q52.a[0], 1 / 100], maxfev=5000)[0][1]
    fit = curve_fit(lambda tt, A1, a1, A2, a2: A1 * np.exp(-a1 * tt) + A2 * np.exp(-a2 * tt), q52.t[floor], q52.a[floor],
                    p0=[q52.a[0] * 0.9, single * 1.5, q52.a[0] * 0.1, single * 0.1],
                    bounds=([0, 1e-6, 0, 0], [1, 0.1, 0.5, single]), maxfev=10000)[0]
    (fast, fast_rate), (slow, slow_rate) = sorted([(fit[0], fit[1]), (fit[2], fit[3])], key=lambda c: -c[1])
    total = fast + slow
    assert (f"{fast:.3f}", f"{fast_rate:.5f}", f"{1 / fast_rate:.0f}", f"{100 * fast / total:.1f}") == \
        ("0.470", "0.00984", "102", "97.2")
    assert (f"{slow:.3f}", f"{slow_rate:.5f}", f"{100 * slow / total:.1f}") == ("0.013", "0.00000", "2.8")
    # the crossing entry: CPsi(0) = 0.885, and the late purity 0.740 is the mean of the last five samples
    analysis = q52.record["analysis"]
    purity = np.array([a["C_measured"] for a in analysis])
    assert (f"{analysis[0]['cpsi_measured']:.3f}", f"{purity[-5:].mean():.3f}") == ("0.885", "0.740")
    # visualizations/README.md, the crossing figure: the purity falls to 0.58 at 149 us and climbs back to about
    # 0.75 by the end of the record; the figure's axis is t/T2_echo, where the crossing reads 0.384 and the
    # generalized line, drawn on the echo time, reads 1.250 at r = 1.35
    k = int(np.argmin(purity))
    assert (f"{purity[k]:.2f}", f"{q52.t[k]:.0f}", f"{purity[-1]:.2f}") == ("0.58", "149", "0.75")
    assert f"{float(q52.record['crossing_us']) / q52.T2e:.3f}" == "0.384"
    stored = q52.record["analytical_prediction_generalized"]
    assert (f"{q52.T2e / q52.T1:.2f}", f"{generalized_crossing(q52.T2e, q52.T1):.3f}") == ("1.35", "1.250")
    assert (f"{stored['r']:.2f}", f"{stored['t_star_over_T2']:.3f}") == ("1.35", "1.250")
    # the generalized-crossing figure: its five markers carry values of the curve itself (at r = 1/10, 1/6, 2/3,
    # 3/4 and 1), not measurements
    marked = [generalized_crossing(r, 1.0) for r in (0.1, 1 / 6, 2 / 3, 0.75, 1.0)]
    assert [f"{v:.3f}" for v in marked] == ["0.863", "0.870", "1.010", "1.043", "1.141"]


def test_simulator_fixture_is_a_cross_fixture_comparison(q52):
    fixture = load(FIXTURE_JSON)
    assert (fixture["T1_us"], fixture["T2_us"]) == (200.0, 150.0)
    assert "raw_tomography" not in fixture  # magnitudes only: no phases to compare
    xs = np.array([a["delay_over_T2"] for a in fixture["analysis"]])
    ts = np.array([a["delay_us"] for a in fixture["analysis"]])
    assert np.array_equal(xs, ts / 150.0)
    late = np.array([a["populations"]["rho_01_abs"] for a in fixture["analysis"]])[xs >= 1.25]
    assert len(late) == 15 and f"{late.mean():.4f}" == "0.0726"


# --------------------------------------------------------------------------------------- March records
@pytest.fixture(scope="module")
def march():
    record = load(MARCH_JSON)
    return {q["qubit"]: q for q in record["qubit_results"]}, record


def phase_line(qubit_result):
    t = np.array([p["delay_us"] for p in qubit_result["points"]])
    r = np.array([complex(p["rho01_re"], p["rho01_im"]) for p in qubit_result["points"]])
    unwrapped = np.unwrap(np.angle(r))
    slope, intercept = np.polyfit(t, unwrapped, 1)
    rms = np.degrees(np.sqrt(np.mean((unwrapped - (slope * t + intercept)) ** 2)))
    return t, r, slope / (2 * np.pi) * 1e3, rms


def march_quadrants(qubit_result):
    return [quadrant(complex(p["rho01_re"], p["rho01_im"])) for p in qubit_result["points"][2:]]


def stored_t2star_is_proxy(verdict) -> bool:
    return verdict["T2_star_us"] == verdict["T2_us"] / 2.5


def detuned_decay_fits(t, r):
    """A detuned decay, and a detuned decay plus a constant offset, fitted to one March record."""
    def residual(p, with_offset):
        model = p[0] * np.exp(-t / p[1]) * np.exp(1j * (p[2] + p[3] * t))
        if with_offset:
            model = model + p[4] + 1j * p[5]
        d = r - model
        return np.concatenate([d.real, d.imag]) / SHOT_SIGMA

    best = {}
    for with_offset in (False, True):
        extra = [0.0, 0.0] if with_offset else []
        lo = [0, 1, -np.pi, -1.0] + ([-0.2, -0.2] if with_offset else [])
        hi = [1, 500, np.pi, 1.0] + ([0.2, 0.2] if with_offset else [])
        best[with_offset] = min((least_squares(residual, [abs(r[0]), 25.0, 0.0, w0] + extra, args=(with_offset,), bounds=(lo, hi))
                                 for w0 in np.linspace(-0.3, 0.3, 61)), key=lambda s: s.cost)
    return best[False], best[True]


def test_march_scheduling_proxy_grids_and_directions(march):
    qubits, record = march
    assert set(qubits) == {80, 102} and record["backend"] == "ibm_torino"
    assert all(stored_t2star_is_proxy(q["verdict"]) for q in qubits.values())  # a scheduling proxy, exactly
    assert f"{qubits[80]['verdict']['T2_star_us']:.2f}" == "10.83"
    assert (f"{qubits[102]['verdict']['T2_us'] / qubits[102]['verdict']['T1_us']:.3f}",
            f"{qubits[80]['verdict']['T2_us'] / qubits[80]['verdict']['T1_us']:.3f}") == ("0.159", "0.170")
    assert record["delay_multiples"][-1] == 5.0  # five times the proxy T2_echo/2.5 is 2 T2_echo
    assert march_quadrants(qubits[80]) == [1] * 8
    assert march_quadrants(qubits[102]) == [3, 2, 1, 1, 4, 3, 3, 2]
    assert f"{qubits[80]['verdict']['mean_phase_deg']:.0f}" == "29"
    for q in qubits.values():
        assert all(p["residual_re"] < 0 for p in q["points"][2:])
        t2 = q["verdict"]["T2_us"]
        assert all(p["rho01_re_theory"] == 0.5 * np.exp(-p["delay_us"] / t2) for p in q["points"])
    floor = 1.0 / np.sqrt(record["shots"])
    assert [sum(p["residual_abs"] > floor for p in qubits[k]["points"][2:]) for k in (80, 102)] == [8, 7]
    for qid, grid, alias in ((102, "6.60", "151.5"), (80, "5.41", "184.7")):
        t = np.array([p["delay_us"] for p in qubits[qid]["points"]])
        step = t[t > 0].min()
        assert np.allclose(t / step, np.rint(t / step), rtol=0, atol=1e-9)
        assert (f"{step:.2f}", f"{1e3 / step:.1f}") == (grid, alias)


def test_march_phases_are_steady_rotations_and_ramsey_agrees(march):
    qubits, _ = march
    _, _, f102, rms102 = phase_line(qubits[102])
    _, r80, f80, rms80 = phase_line(qubits[80])
    assert (f"{f102:.1f}", f"{rms102:.1f}") == ("-25.7", "6.5")
    assert (f"{f80:.1f}", f"{rms80:.1f}") == ("1.9", "7.8")
    phases80 = np.degrees(np.angle(r80))
    assert np.all(np.diff(phases80[:7]) > 0) and not np.all(np.diff(phases80) > 0)
    ramsey = {}
    for label, path in (("mar12", RAMSEY_MAR12), ("mar18", RAMSEY_MAR18)):
        for q in load(path)["results"]:
            ramsey[(label, q["qubit"])] = (q["analysis"]["Frequency"]["value"], q["analysis"]["Frequency"]["stderr"])
    f12, s12 = ramsey[("mar12", 102)]
    f18, s18 = ramsey[("mar18", 102)]
    assert (f"{f12 / 1e3:.1f}", f"{s12 / 1e3:.1f}", f"{f18 / 1e3:.1f}", f"{s18 / 1e3:.1f}") == ("19.4", "1.3", "26.3", "0.5")
    assert f12 / s12 > 10 and f18 / s18 > 10  # Q102: tens of kHz, far outside zero on both days
    assert f12 / 1e3 <= abs(f102) <= f18 / 1e3  # the shadow run's own rotation sits between them in magnitude
    g12, t12 = ramsey[("mar12", 80)]
    g18, t18 = ramsey[("mar18", 80)]
    assert (f"{g12 / 1e3:.1f}", f"{t12 / 1e3:.1f}") == ("3.8", "8.1") and abs(g12) < t12  # Q80: consistent with zero
    assert abs(g18) < 1.0 and t18 != t18  # the March 18 fit ended at 0 Hz with no error estimate (NaN)
    assert abs(f80 * 1e3) < t12  # Q80's +1.9 kHz drift sits inside what its Ramsey fit resolves
    t2star = {q["qubit"]: q["T2star_us"] for q in load(RAMSEY_MAR12)["results"]}
    assert f"{t2star[80]:.2f}" == "11.01"
    assert f"{load(RAMSEY_MAR18)['results'][0]['T2star_us']:.2f}" == "17.36"


def test_march_window_closed_before_a_q52_sized_offset_could_show(march, q52):
    qubits, _ = march
    rows = {}
    for qid in (80, 102):
        t = np.array([p["delay_us"] for p in qubits[qid]["points"]])
        r = np.array([complex(p["rho01_re"], p["rho01_im"]) for p in qubits[qid]["points"]])
        plain, offset = detuned_decay_fits(t, r)
        misfit = 2 * offset.cost / (2 * len(t) - 6)
        f_p = stats.f.sf(max(0.0, (2 * plain.cost - 2 * offset.cost) / 2 / misfit), 2, 2 * len(t) - 6)
        rows[qid] = (f"{t[-1]:.1f}", f"{abs(r[-1]):.4f}", f"{abs(r[-1]) / abs(r[0]):.2f}",
                     f"{abs(r[-1]) / Q52_LATE_MEAN:.1f}", f"{abs(r[-1]) / SHOT_SIGMA:.1f}",
                     f"{plain.x[1]:.1f}", f_p, abs(r[0]))
    assert rows[80][:5] == ("54.1", "0.0395", "0.09", "2.1", "7.1")
    assert rows[102][:5] == ("66.0", "0.0438", "0.09", "2.4", "7.9")
    # the echo time is 1.1 to 1.2 of the records' own decay (Q80 in-sample 23.25 us, Q102 29 us)
    assert rows[102][5] == "29.2"
    t2_80, t2_102 = qubits[80]["verdict"]["T2_us"], qubits[102]["verdict"]["T2_us"]
    assert (f"{t2_80 / 23.25:.2f}", f"{t2_102 / 29.2:.2f}") == ("1.16", "1.13")
    # Q52 itself was still turning at 261 us, where its coherence stood at 1.5 times its late mean
    assert (f"{q52.t[7]:.1f}", f"{q52.a[7] / Q52_LATE_MEAN:.1f}", f"{np.degrees(np.angle(q52.r01[7])):+.1f}") == \
        ("261.0", "1.5", "+100.0")
    assert float(rows[80][3]) > 1.5 and float(rows[102][3]) > 1.5
    # a detuned decay plus a constant resolves no offset in either record (scaled by each fit's misfit)
    assert rows[80][6] > 0.1 and rows[102][6] > 0.1


def test_march_simulator_null_is_the_pre_run_synthetic():
    sim = load(MARCH_SIM_JSON)
    assert sim["experiment"] == "shadow_hunt_synthetic" and sim["seed"] == 42
    params = {q["qubit"]: (q["verdict"]["T1_us"], q["verdict"]["T2_us"]) for q in sim["qubit_results"]}
    assert params == {15: (450.0, 36), 80: (350.0, 28)}
    assert not any(q["verdict"]["quadrant_consistent"] for q in sim["qubit_results"])


def test_q80_in_sample_fits_and_their_two_baselines(march):
    qubits, _ = march
    q80 = qubits[80]
    points = q80["points"]
    T2 = q80["verdict"]["T2_us"]
    t = np.array([p["delay_us"] for p in points])
    r = np.array([complex(p["rho01_re"], p["rho01_im"]) for p in points])
    r0 = r[0]
    tl, phases = t[2:], np.unwrap(np.angle(r[2:]))
    m, phi0 = np.linalg.lstsq(np.vstack([tl, np.ones_like(tl)]).T, phases, rcond=None)[0]
    tt, rr = t[1:], r[1:]
    fixed = np.abs(rr - abs(r0) * np.exp(-tt / T2) * np.exp(1j * (m * tt + phi0))).mean()
    intercept = np.abs(rr - abs(r0) * np.exp(-tt / T2) * np.exp(1j * phases.mean())).mean()
    assert (f"{m / (2 * np.pi) * 1e3:+.2f}", f"{fixed:.4f}", f"{intercept:.4f}", f"{intercept / fixed:.1f}") == \
        ("+1.27", "0.0356", "0.0508", "1.4")

    def sse(p):
        T, dw = p
        return 1e10 if T <= 0 else np.sum(np.abs(rr - r0 * np.exp(-tt / T) * np.exp(-1j * dw * tt)) ** 2)

    free = min((minimize(sse, [T0, d0], method="Nelder-Mead") for T0 in (T2, T2 / 2.5, 15, 20)
                for d0 in (-0.01, -0.005, 0.005, 0.01)), key=lambda res: res.fun)
    free_error = np.abs(rr - r0 * np.exp(-tt / free.x[0]) * np.exp(-1j * free.x[1] * tt)).mean()
    envelope_fit = minimize_scalar(lambda T: np.sum(np.abs(rr - r0 * np.exp(-tt / T)) ** 2), bounds=(1, 200), method="bounded")
    envelope_error = np.abs(rr - r0 * np.exp(-tt / envelope_fit.x)).mean()
    calibration_error = np.abs(rr - r0.real * np.exp(-tt / T2)).mean()
    assert (f"{free.x[0]:.2f}", f"{free.x[1] / (2 * np.pi) * 1e3:.2f}", f"{free_error:.4f}") == ("23.25", "-2.58", "0.0138")
    assert (f"{envelope_error:.4f}", f"{envelope_error / free_error:.1f}") == ("0.0487", "3.5")
    assert (f"{calibration_error:.4f}", f"{calibration_error / free_error:.1f}") == ("0.0557", "4.0")
    assert free.x[0] < T2 and f"{T2:.2f}" == "27.06"
    # under rho01 ~ exp(-i dw t) a negative dw is a phase that advances: the same direction as the drift
    assert free.x[1] < 0 and m > 0


# ----------------------------------------------------------------------------------------- the cockpit
def bures(rho, sigma):
    w, v = np.linalg.eigh(rho)
    root = (v * np.sqrt(np.clip(w, 0, None))) @ v.conj().T
    fidelity = np.sum(np.sqrt(np.clip(np.linalg.eigvalsh(root @ sigma @ root), 0, None))) ** 2
    return np.sqrt(max(0.0, 2.0 * (1.0 - np.sqrt(min(1.0, fidelity)))))


def test_cockpit_readings_recompute_independently(q52, march):
    rho = [np.array(r["density_matrix_real"]) + 1j * np.array(r["density_matrix_imag"]) for r in q52.record["raw_tomography"]]
    cpsi = np.array([np.real(np.trace(p @ p)) * 2 * abs(p[0, 1]) for p in rho])
    steps = np.array([bures(rho[k], rho[k - 1]) for k in range(1, len(rho))])
    assert f"{np.corrcoef(steps, cpsi[1:])[0, 1]:.3f}" == "0.954"
    assert f"{q52.a[q52.t > 300].mean():.5f}" == "0.01828" and (q52.t > 300).sum() == 16
    qubits, _ = march
    sim = {q["qubit"]: q for q in load(MARCH_SIM_JSON)["qubit_results"]}
    hw80, sim80 = qubits[80]["points"], sim[80]["points"]
    gaps = [a["cpsi"] - b["cpsi"] for a, b in zip(hw80, sim80)]
    assert sum(g < 0 for g in gaps) == 10 and f"{np.mean(np.abs(gaps)):.4f}" == "0.0338"
    assert (f"{gaps[0]:+.4f}", f"{hw80[0]['cpsi']:.4f}", f"{sim80[0]['cpsi']:.4f}") == ("-0.0463", "0.8175", "0.8639")

    def crossing(points):
        t = [p["delay_us"] for p in points]
        c = [p["cpsi"] for p in points]
        i = next(i for i in range(1, len(c)) if c[i - 1] >= 0.25 > c[i])
        return t[i - 1] + (c[i - 1] - 0.25) / (c[i - 1] - c[i]) * (t[i] - t[i - 1])

    assert (f"{crossing(hw80):.1f}", f"{crossing(sim80):.1f}", f"{crossing(qubits[102]['points']):.1f}") == ("18.5", "23.9", "23.8")
    run3 = load(RUN3_JSON)
    assert (f"{run3['measured_crossing_us']:.2f}", run3["timestamp"][:8]) == ("15.29", "20260318")


def test_cockpit_producer_reproduces_its_committed_output(tmp_path):
    output = tmp_path / "cockpit_validation.txt"
    completed = subprocess.run(
        [sys.executable, str(ROOT / "simulations/cockpit_validation.py")], cwd=tmp_path, capture_output=True,
        text=True, encoding="utf-8", timeout=600, check=False,
        env={**os.environ, "RCPSI_REPO_ROOT": str(ROOT), "RCPSI_COCKPIT_VALIDATION_OUTPUT": str(output),
             "PYTHONIOENCODING": "utf-8", "PYTHONDONTWRITEBYTECODE": "1"})
    assert completed.returncode == 0, completed.stderr[-3000:]
    committed = (ROOT / "simulations/results/cockpit_validation.txt").read_bytes().replace(b"\r\n", b"\n")
    assert output.read_bytes().replace(b"\r\n", b"\n") == committed
    assert sorted(p.name for p in tmp_path.iterdir()) == ["cockpit_validation.txt"]


# ------------------------------------------------------------------------- one qubit in the mirror (F35)
LETTERS = {"I": sp.eye(2), "X": sp.Matrix([[0, 1], [1, 0]]), "Y": sp.Matrix([[0, -sp.I], [sp.I, 0]]), "Z": sp.diag(1, -1)}
BLOCH = sp.symbols("x y z", real=True)


def mirror_image(rho, rule):
    """rho read letter by letter, every letter sent where the rule sends it: ((bit_a, bit_b), phase)."""
    image = sp.zeros(2)
    for letter, matrix in LETTERS.items():
        target, phase = rule(letter)
        image += (matrix * rho).trace() / 2 * sp.nsimplify(phase) * LETTERS[PAULI_LABELS[target]]
    return image.expand()


def bloch_state():
    x, y, z = BLOCH
    return (LETTERS["I"] + x * LETTERS["X"] + y * LETTERS["Y"] + z * LETTERS["Z"]) / 2


def f35_lines(rule) -> dict[str, bool]:
    """The lines of F35 as the entry prints them, and whether each holds in x, y and z for this letter rule."""
    x, y, z = BLOCH
    rho = bloch_state()
    m = mirror_image(rho, rule)
    letters = (x * LETTERS["I"] + LETTERS["X"] + sp.I * y * LETTERS["Z"] + sp.I * z * LETTERS["Y"]) / 2
    residuals = {
        "M = Pi(rho) = rho^T * X": m - rho.T * LETTERS["X"],
        "= (x*I + X + i*y*Z + i*z*Y)/2": m - letters,
        "M_01 = rho_00, M_10 = rho_11": sp.Matrix([m[0, 1] - rho[0, 0], m[1, 0] - rho[1, 1]]),
        "|M_01| + |M_10| = 1": sp.Matrix([m[0, 1] + m[1, 0] - 1]),  # both are populations, so neither is negative
        "M_00 = rho_10, M_11 = rho_01": sp.Matrix([m[0, 0] - rho[1, 0], m[1, 1] - rho[0, 1]]),
        "Tr M = x": sp.Matrix([m.trace() - x]),
        "Tr M^2 = 1 - C + x^2, C = Tr rho^2": sp.Matrix([(m * m).trace() - (1 - (rho * rho).trace() + x ** 2)]),
    }
    return {name: all(sp.expand(entry) == 0 for entry in residual) for name, residual in residuals.items()}


def f35_failures(rule) -> list[str]:
    return [name for name, holds in f35_lines(rule).items() if not holds]


def registry_entry(number: int) -> str:
    text = (ROOT / "docs/ANALYTICAL_FORMULAS.md").read_text(encoding="utf-8")
    return " ".join(text.split(f'<a id="f{number}"></a>')[1].split("\n---")[0].split("\n### ")[1].split())


def free_qubit(t, T1, T2, excited=0.5, coherence=0.5):
    """(2C - 1, CPsi) of a free qubit that relaxes to a cold |0>: the model of the tomography page, of F24 and of R*."""
    z, psi = 1.0 - 2.0 * excited * np.exp(-t / T1), 2.0 * coherence * np.exp(-t / T2)
    purity = (1.0 + z * z + psi * psi) / 2.0
    return 2.0 * purity - 1.0, purity * psi


def quarter(t, values) -> float:
    """First passage of 1/4 from above on a sampled curve, linear between the samples."""
    i = next(i for i in range(1, len(t)) if values[i - 1] >= 0.25 > values[i])
    return t[i - 1] + (values[i - 1] - 0.25) / (values[i - 1] - values[i]) * (t[i] - t[i - 1])


def climb(t, values) -> float:
    """First passage of 1/4 from below on a sampled curve, linear between the samples."""
    i = next(i for i in range(1, len(t)) if values[i - 1] < 0.25 <= values[i])
    return t[i - 1] + (0.25 - values[i - 1]) / (values[i] - values[i - 1]) * (t[i] - t[i - 1])


def other_readings(t, values) -> tuple[float, float]:
    """The first passage of 1/4 from above on a cubic spline through all samples, and on a line in the logarithm."""
    i, spline = next(i for i in range(1, len(t)) if values[i - 1] >= 0.25 > values[i]), CubicSpline(t, values)
    share = np.log(values[i - 1] / 0.25) / np.log(values[i - 1] / values[i])
    return brentq(lambda s: spline(s) - 0.25, t[i - 1], t[i]), t[i - 1] + share * (t[i] - t[i - 1])


def passages(record: dict, T1: float, T2: float) -> tuple[float, float, float]:
    """(first measured CPsi, passage of 1/4 from the first state as measured, that of the perfect curve scaled to the first CPsi)."""
    first, rho = record["analysis"][0]["cpsi_measured"], record["raw_tomography"][0]
    start = rho["density_matrix_real"][1][1], np.hypot(rho["density_matrix_real"][0][1], rho["density_matrix_imag"][0][1])
    fine = np.arange(0.0, 300.0, 0.002)
    return (first, quarter(fine, free_qubit(fine, T1, T2, *start)[1]), quarter(fine, first * free_qubit(fine, T1, T2)[1]))


def table_mismatches(page: str, record) -> tuple[int, list]:
    """(rows of the page's table, those whose digits are not the record's at that delay)."""
    rows = re.findall(r"^\| (\d+) \| (0\.\d{3}) / (0\.\d{3}) \| (0\.\d{3}) \| (0\.\d{3}) \|$", page, re.M)
    measured = {}
    for raw, derived in zip(record.record["raw_tomography"], record.record["analysis"]):
        diagonal = raw["density_matrix_real"]
        values = (diagonal[0][0], diagonal[1][1], derived["psi_measured"], derived["cpsi_measured"])
        measured[f"{raw['delay_us']:.0f}"] = tuple(f"{v:.3f}" for v in values)
    return len(rows), [row for row in rows if row[1:] != measured.get(row[0])]


def history_sides() -> dict[int, str]:
    """One letter per day and qubit: X where that day's r = T2/(2 T1) lies below R*, a dot where it does not."""
    sides: dict[int, str] = {}
    with open(ROOT / HISTORY_CSV, encoding="utf-8", newline="") as handle:
        for row in sorted(csv.DictReader(handle), key=lambda r: r["date"]):
            below = float(row["T2_us"]) / (2.0 * float(row["T1_us"])) < R_STAR
            sides[int(row["qubit"])] = sides.get(int(row["qubit"]), "") + ("X" if below else ".")
    return sides


def diary_mismatches(page: str, sides: dict[int, str]) -> tuple[int, list]:
    """(weeks printed in the page's two diaries, those that are not the history's or not each other's complement)."""
    week = r"^([X.]+)\s+week (\d+)"
    ours = re.findall(week, page.split("Our side:")[1].split("```")[0], re.M)
    theirs = re.findall(week, page.split("The other side (exact complement):")[1].split("```")[0], re.M)
    rows = [(98, number, left, right) for (left, number), (right, _) in zip(ours, theirs, strict=True)]
    rows += [(72, *row) for row in re.findall(r"^week (\d+):\s+([X.]+)\s*\|\s*([X.]+)", page, re.M)]
    return len(rows), [(qubit, int(number)) for qubit, number, left, right in rows
                       if left != sides[qubit][7 * (int(number) - 1):7 * int(number)]
                       or right != left.translate(str.maketrans("X.", ".X"))]


def side_changes(days: str) -> int:
    return sum(a != b for a, b in zip(days, days[1:]))


def history_columns() -> dict[str, np.ndarray]:
    with open(ROOT / HISTORY_CSV, encoding="utf-8", newline="") as handle:
        rows = sorted(csv.DictReader(handle), key=lambda r: r["date"])
    columns = {name: np.array([float(row[name]) for row in rows]) for name in ("qubit", "T1_us", "T2_us", "cpsi_min")}
    return {**columns, "below": np.array([row["crosses_quarter"] == "True" for row in rows])}


def crossers_beside_the_others(history: dict, groups: list) -> list[str]:
    """The mean T2 and T1 of the qubits that cross on most days, beside those of all other qubits."""
    others = groups[1] + groups[2]
    T2, T1 = ([np.mean([history[name][history["qubit"] == q].mean() for q in group]) for group in (groups[0], others)] for name in ("T2_us", "T1_us"))
    return [f"T2 is low, a mean of {T2[0]:.0f} us against {T2[1]:.0f} for the other {len(others)} qubits; T1 is much like theirs, "
            f"{T1[0]:.0f} us against {T1[1]:.0f}."]


def repeated_days() -> tuple[int, list[str]]:
    """(days of the history, those on which every qubit has the T1 and T2 of the day before)."""
    values: dict[str, dict] = {}
    with open(ROOT / HISTORY_CSV, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            values.setdefault(row["date"], {})[row["qubit"]] = (row["T1_us"], row["T2_us"])
    days = sorted(values)
    return len(days), [day for before, day in zip(days, days[1:]) if values[before] == values[day]]


def pair_information(counts: dict, a: int, b: int) -> float:
    """Mutual information in bits of two of the chain's qubits in one basis; qubit 0 is the last letter of the key."""
    joint = np.zeros((2, 2))
    for key, shots in counts.items():
        joint[int(key[-1 - a]), int(key[-1 - b])] += shots
    joint /= joint.sum()
    apart = np.outer(joint.sum(1), joint.sum(0))
    return float((joint[joint > 0] * np.log2(joint[joint > 0] / apart[joint > 0])).sum())


def chain_run(name: str) -> tuple[np.ndarray, np.ndarray, set]:
    """(stored neighbour MI, largest MI over the nine bases of every pair, shots per circuit), one row per time."""
    run = load(CHAIN_RUN.format(name))
    neighbours = np.array([[row[f"({k},{k + 1})"] for k in range(4)] for row in run["results"]["pair_mi"]])
    counts, times = run["raw_counts"], len(neighbours)
    every = np.array([[max(pair_information(c, a, b) for c in counts[9 * i:9 * i + 9]) for a, b in PAIRS] for i in range(times)])
    assert len(counts) == 9 * times
    return neighbours, every, {sum(c.values()) for c in counts}


PAIRS = [(a, b) for a in range(5) for b in range(a + 1, 5)]
WORDS = np.array([[1 - 2 * (word >> qubit & 1) for qubit in range(5)] for word in range(32)])  # qubit 0 is the last letter of a key
LETTER = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def shares(name: str) -> np.ndarray:
    """Share of every outcome, [time, setting, word]; the setting is (letter of the even qubits, letter of the odd ones)."""
    counts = np.zeros((45, 32))
    for circuit, row in zip(load(CHAIN_RUN.format(name))["raw_counts"], counts):
        for key, shots in circuit.items():
            row[int(key, 2)] += shots
    return (counts / counts.sum(1, keepdims=True)).reshape(5, 9, 32)


def rebuilt_information(share: np.ndarray) -> np.ndarray:
    """Mutual information in bits of the four neighbour pairs, from two-qubit states rebuilt out of the nine settings."""
    def entropy(rho):
        weight = np.clip(np.linalg.eigvalsh(rho), 1e-15, None)
        weight = weight / weight.sum(-1, keepdims=True)
        return -(weight * np.log2(weight)).sum(-1)
    shape, one, pairs = share.shape[:-2], np.eye(2), []
    single = np.einsum("...sw,wq->...sq", share, WORDS).reshape(shape + (3, 3, 5))
    even, odd = single.mean(-2), single.mean(-3)
    for k in range(4):
        both = np.einsum("...sw,w->...s", share, WORDS[:, k] * WORDS[:, k + 1]).reshape(shape + (3, 3))
        left, right, both = (even, odd, both) if k % 2 == 0 else (odd, even, np.swapaxes(both, -1, -2))
        a, b = (np.einsum("...i,iab->...ab", v, LETTER) for v in (left[..., k], right[..., k + 1]))
        rho = (np.eye(4) + sum(m.reshape(shape + (4, 4)) for m in (
            np.einsum("...ab,cd->...acbd", a, one), np.einsum("ab,...cd->...acbd", one, b),
            np.einsum("...ij,iab,jcd->...acbd", both, LETTER, LETTER)))) / 4.0
        pairs.append(np.maximum(0.0, entropy((one + a) / 2) + entropy((one + b) / 2) - entropy(rho)))
    return np.stack(pairs, -1)


def edge_over_inside(information: np.ndarray) -> np.ndarray:
    """Mean fitted rate of the pairs (0,1) and (3,4) over that of (1,2) and (2,3), A exp(-gamma t) by least squares, no offset."""
    rate = np.arange(-1.0, 4.0, 0.001)
    curve = np.exp(-rate[:, None] * np.arange(1.0, 6.0))
    gain = np.einsum("...tp,gt->...pg", information, curve) ** 2 / (curve ** 2).sum(1)  # what the best amplitude explains at each rate
    best = rate[gain.argmax(-1)]
    return (best[..., 0] + best[..., 3]) / (best[..., 1] + best[..., 2])


def larger_steps(qubit: int) -> tuple[int, int]:
    """(changes of side at which ln T1 moved further than ln T2, all changes of side) of one qubit."""
    history = history_columns()
    T1, T2 = (np.log(history[name][history["qubit"] == qubit]) for name in ("T1_us", "T2_us"))
    changes = np.flatnonzero(np.diff((T2 - T1 < np.log(2 * R_STAR)).astype(int)))
    return int((np.abs(np.diff(T1)) > np.abs(np.diff(T2)))[changes].sum()), len(changes)


def lowest_purity(T1, T2):
    """The first minimum of 2C - 1 on every record's curve, by bisection of its slope."""
    early, late = np.zeros_like(T1), np.maximum(T1, T2)

    def falling(t):
        return (1.0 - np.exp(-t / T1)) * np.exp(-t / T1) / T1 < np.exp(-2.0 * t / T2) / T2

    while falling(late).any():
        late = np.where(falling(late), 1.3 * late, late)
    for _ in range(80):
        middle = (early + late) / 2.0
        down = falling(middle)
        early, late = np.where(down, middle, early), np.where(down, late, middle)
    return free_qubit(late, T1, T2)[0]


def band_mismatches(page: str, r, below) -> tuple[int, list]:
    """(rows of the synthesis page's table over r, those whose two counts are not the history's)."""
    rows = re.findall(r"^\| (?:(\d\.\d+) - (\d\.\d+)|above (\d\.\d+)) \| ([\d,]+) \| ([\d,]+) \|", page, re.M)
    wrong = []
    for start, end, above, dips, others in rows:
        band = (r >= float(start or above)) & (r < float(end or "inf"))
        if (f"{(band & below).sum():,}", f"{(band & ~below).sum():,}") != (dips, others):
            wrong.append(start or above)
    return len(rows), wrong


def test_f35_the_image_of_one_qubit(q52):
    entry = registry_entry(35)
    for line, holds in f35_lines(pi_action).items():
        assert holds and line in entry, line
    x, y, z = BLOCH
    # trace 1 needs x = 1, and a qubit state with x = 1 is |+>, which is its own image
    plus = (LETTERS["I"] + LETTERS["X"]) / 2
    assert mirror_image(plus, pi_action) == plus
    # with coherences the number reads their direction: |+i> starts at 0, |+> at 1
    turned = [mirror_image((LETTERS["I"] + LETTERS[letter]) / 2, pi_action) for letter in "XY"]
    assert [(m * m).trace() for m in turned] == [1, 0]
    # without coherences the image's number is 2 rho_00 rho_11, and it is 1/4 at |z| = 1/sqrt(2)
    rho = bloch_state().subs({x: 0, y: 0})
    bare = mirror_image(rho, pi_action)
    number = sp.expand((bare * bare).trace() * (bare[0, 1] + bare[1, 0]))
    assert sp.expand(number - 2 * rho[0, 0] * rho[1, 1]) == 0
    assert set(sp.solve(number - sp.Rational(1, 4), z)) == {1 / sp.sqrt(2), -1 / sp.sqrt(2)}
    # from z = 0 towards z_inf the exponential gets there at the time F35 prints
    T1, z_inf = sp.symbols("T1 z_inf", positive=True)
    passage = T1 * sp.log(z_inf / (z_inf - 1 / sp.sqrt(2)))
    assert sp.simplify(z_inf * (1 - sp.exp(-passage / T1)) - 1 / sp.sqrt(2)) == 0
    assert sp.radsimp(sp.exp(passage.subs(z_inf, 1) / T1)) == 2 + sp.sqrt(2)
    # the record's readings, as F35 prints them
    (z_end, relaxation, _), covariance = curve_fit(
        lambda t, end, T, start: end + (start - end) * np.exp(-t / T), q52.t, q52.Z, p0=[0.7, 240.0, 0.0])
    end_error, relaxation_error = np.sqrt(np.diag(covariance))[:2]
    free_decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), q52.t, q52.a, p0=[0.5, 100.0])[0][1]
    for printed in (f"z climbs to {q52.Z[-1]:.3f} at the last sample, {q52.t[-1]:.0f} \u03bcs",
                    f"= {z_end:.3f} \u00b1 {end_error:.3f} with T\u2081 = {relaxation:.0f} \u00b1 {relaxation_error:.0f} \u03bcs",
                    f"\u00bc at {float(q52.record['crossing_us']):.1f} \u03bcs with T\u2082* = {free_decay:.1f} \u03bcs",
                    f"T\u2081\u00b7ln(2 + \u221a2) = {float(sp.log(2 + sp.sqrt(2))):.3f}\u00b7T\u2081",
                    "t = T1 * ln( |z_inf| / (|z_inf| - 1/sqrt(2)) ), never if |z_inf| <= 1/sqrt(2)."):
        assert printed in entry, printed
    # the fit does not decide whether z passes 1/sqrt(2)
    assert abs(z_end - 2 ** -0.5) < end_error


def test_both_sides_visible_prints_the_record(q52):
    page = (ROOT / "docs/BOTH_SIDES_VISIBLE.md").read_text(encoding="utf-8")
    assert table_mismatches(page, q52) == (11, [])
    prose = " ".join(page.split())
    # what is left of the coherences: below a tenth of the start from the named delay on, and not one delay before it
    psi = 2.0 * q52.a
    first = int(np.flatnonzero(psi >= psi[0] / 10)[-1]) + 1
    assert f"From {q52.t[first]:.0f} \u03bcs on, less than a tenth of them is left." in prose
    # the calibration of that day says no dip, the measured state dips
    r = q52.T2e / (2.0 * q52.T1)
    normalized = [2.0 * derived["C_measured"] - 1.0 for derived in q52.record["analysis"]]
    low = int(np.argmin(normalized))
    assert r > R_STAR and normalized[low] < 0.25
    assert f"gives a . (r = {r:.2f})" in prose and f"does dip, to {normalized[low]:.2f} at {q52.t[low]:.0f} \u03bcs." in prose


def test_both_sides_visible_counts_the_history():
    page = (ROOT / "docs/BOTH_SIDES_VISIBLE.md").read_text(encoding="utf-8")
    sides = history_sides()
    assert diary_mismatches(page, sides) == (52, [])
    share = {qubit: days.count("X") / len(days) for qubit, days in sides.items()}
    changing = [qubit for qubit in share if 0.05 < share[qubit] < 0.95]
    nearest = sorted(changing, key=lambda qubit: abs(share[qubit] - 0.5))[:5]
    listed = re.findall(r"^\| Q(\d+) \| (\d+\.\d)% \|", page, re.M)
    assert {(int(q), printed) for q, printed in listed} == {(q, f"{100 * share[q]:.1f}") for q in nearest}
    days = len(sides[98])
    prose = " ".join(page.split())
    # what moves r across R* on the two qubits of the diaries: the larger step of ln r is T1's on most of the changes
    steps = [larger_steps(qubit) for qubit in (98, 72)]
    assert steps == [(41, 53), (53, 58)] and "on the two qubits below mostly those of T1" in prose
    # n X days and m others in random order change sides 2nm/(n + m) times on average; every one of the sixteen stays below that
    by_chance = {q: 2 * sides[q].count("X") * sides[q].count(".") / days for q in changing}
    most = max(changing, key=lambda q: side_changes(sides[q]))
    assert all(side_changes(sides[q]) < by_chance[q] for q in changing)
    assert "All sixteen change sides less often than the same days in random order would" in prose and len(changing) == 16
    for printed in (f"This is {sum(map(len, sides.values())):,} calibration records from {len(sides)} qubits",
                    f"{len(changing)} qubits on IBM Torino have an X on between 5% and 95% of the days. The five nearest to half and half:",
                    f'The first part says: "{len(changing)} qubits on IBM Torino have an X on between 5% and 95% of the days. ...',
                    f"Q{most}, which does it most often, {side_changes(sides[most])} times against about {by_chance[most]:.0f}.",
                    f"the same number of X days, {sides[98].count('X')} and {sides[105].count('X')} of {days}, "
                    f"but Q98 changed sides {side_changes(sides[98])} times and Q105 only {side_changes(sides[105])}."):
        assert printed in prose, printed


def model_table_mismatches(page: str, record) -> tuple[int, list]:
    """(rows of the three-model table, those whose printed error is not the one of 2C - 1 for the printed times)."""
    rows = re.findall(r"^\| (\d)\. [^|]*\| ([\d.]+) \u03bcs[^|]*\| ([\d.]+) \u03bcs[^|]*\| ([^|]*) \| (0\.\d{3}) \|", page, re.M)
    start = record.record["raw_tomography"][0]["density_matrix_real"][1][1], record.a[0]
    measured = np.array([2.0 * derived["C_measured"] - 1.0 for derived in record.record["analysis"]])
    wrong = []
    for number, T1, T2, initial, printed in rows:
        model = free_qubit(record.t, float(T1), float(T2), *(start if "Measured" in initial else ()))[0]
        if f"{np.abs(model - measured).mean():.3f}" != printed:
            wrong.append(int(number))
    return len(rows), wrong


def test_the_three_models_are_scored_on_the_normalized_purity(q52):
    page = (ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8")
    assert model_table_mismatches(page, q52) == (3, [])
    analysis = q52.record["analysis"]
    product = np.array([derived["cpsi_measured"] for derived in analysis])
    purity = np.array([2.0 * derived["C_measured"] - 1.0 for derived in analysis])
    start = q52.record["raw_tomography"][0]["density_matrix_real"][1][1], q52.a[0]
    fine = np.arange(0.0, 900.0, 0.01)
    fit_purity, fit_product = free_qubit(fine, 598.5, 161.6, *start)
    error = {name: np.abs(free_qubit(q52.t, *model)[1] - product).mean() for name, model in
             {"calibration": (q52.T1, q52.T2e), "dephasing": (np.inf, q52.T2e), "fit": (598.5, 161.6, *start)}.items()}
    lowest = free_qubit(fine, q52.T1, q52.T2e)[0].min()
    crossing, near = float(q52.record["crossing_us"]), int(np.argmin(np.abs(q52.t - quarter(fine, fit_purity))))
    prose = " ".join(page.split())
    # how far Psi strays from its own exponential, and where most
    amplitude, decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), q52.t, 2.0 * q52.a, p0=[1.0, 100.0])[0]
    bend = 2.0 * q52.a - amplitude * np.exp(-q52.t / decay)
    off = int(np.argmax(np.abs(bend)))
    for printed in (f"2C(0) \u2212 1 = {purity[0]:.4f}",
                    f"minimum of 2C \u2212 1 it predicts is {lowest:.3f}, nowhere near the observed {purity.min():.3f}",
                    f"crosses 2C \u2212 1 = 0.25 at t = {quarter(fine, fit_purity):.0f} \u03bcs, where the nearest data point, "
                    f"at {q52.t[near]:.0f} \u03bcs, shows 2C \u2212 1 = {purity[near]:.4f}",
                    f"{quarter(fine, fit_purity):.0f} \u03bcs against {quarter(q52.t, purity):.0f}",
                    f"passes 1/4 at {quarter(fine, fit_purity):.0f} \u03bcs, the record's at {quarter(q52.t, purity):.0f}",
                    f"passes 1/4 at {quarter(fine, fit_product):.0f} \u03bcs, the record's at {crossing:.1f}",
                    f"on the way back up the two are {climb(fine, fit_purity):.0f} and {climb(q52.t, purity):.0f} \u03bcs",
                    f"climbs back over 0.25 at {climb(q52.t, purity):.0f} \u03bcs, the fitted curve at {climb(fine, fit_purity):.0f}.",
                    f"at {q52.t[off]:.0f} \u03bcs \u03a8 lies {bend[off]:.2f} above the fitted one",
                    f"its curve passes \u00bc at {quarter(fine, fit_product):.0f} \u03bcs, the record at {crossing:.1f}",
                    f"(MAE = {error['calibration']:.3f})", f"(MAE = {error['dephasing']:.3f}, same echo T\u2082)",
                    f"(its C\u00b7\u03a8 has MAE = {error['fit']:.3f})"):
        assert printed in prose, printed
    # F24 carries the same comparison: the equation with the free decay time, and the fit that was made for the purity
    free_decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), q52.t, q52.a, p0=[0.5, 100.0])[0][1]
    equation = free_decay * generalized_crossing(free_decay, q52.T1)
    assert f"{quarter(fine, free_qubit(fine, q52.T1, free_decay)[1]):.1f}" == f"{equation:.1f}"
    entry = registry_entry(24)
    level, _, _ = curve_fit(lambda t, a, b, T: a + b * np.exp(-t / T), q52.t, q52.Z, p0=[0.7, -0.7, 200.0])[0]
    for printed in (f"with T\u2082* = {free_decay:.1f} \u03bcs, fitted to the same {len(q52.t)} points, and the calibration's "
                    f"T\u2081 = {q52.T1:.1f} \u03bcs",
                    f"puts the crossing at {equation:.1f} \u03bcs; the record, read with a cubic spline, crosses at {crossing:.1f}, "
                    f"{100 * (crossing / equation - 1):.1f}% later",
                    f"Neither record relaxes to |0\u27e9 as the equation has it: \u27e8Z\u27e9 levels off near {level:.2f} and ",
                    f"{quarter(fine, fit_purity):.0f} \u03bcs against {quarter(q52.t, purity):.0f}",
                    f"the way back up, {climb(fine, fit_purity):.0f} \u03bcs against {climb(q52.t, purity):.0f}",
                    f"crossing of C\u03a8 at {quarter(fine, fit_product):.0f} \u03bcs"):
        assert printed in entry, printed


def test_the_fit_of_the_third_model_and_what_makes_the_purity_dip(q52):
    prose = " ".join((ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8").split())
    start = q52.record["raw_tomography"][0]["density_matrix_real"][1][1], q52.a[0]
    purity = np.array([2.0 * derived["C_measured"] - 1.0 for derived in q52.record["analysis"]])
    # least squares is what the printed pair minimizes; the smallest mean absolute error lies at another pair
    fit = least_squares(lambda p: free_qubit(q52.t, 100 * p[0], 100 * p[1], *start)[0] - purity, [4.0, 1.5]).x * 100
    assert [f"{value:.1f}" for value in fit] == ["598.5", "161.6"] and "by least squares over all 25 tomography points" in prose
    absolute = [np.abs(free_qubit(q52.t, *pair, *start)[0] - purity).mean() for pair in (fit, (583.4, 159.9))]
    assert absolute[1] < absolute[0]
    # on which side of R* the qubit lands with which pair of times
    free_decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), q52.t, q52.a, p0=[0.5, 100.0])[0][1]
    floor, relaxation, _ = curve_fit(lambda t, end, T, first: end + (first - end) * np.exp(-t / T), q52.t, q52.Z,
                                     p0=[0.7, 240.0, 0.0])[0]
    ratio = [T2 / (2.0 * T1) for T1, T2 in ((q52.T1, q52.T2e), (q52.T1, free_decay), fit)]
    assert ratio[0] > R_STAR and ratio[1] > R_STAR > ratio[2]
    # the population's floor is what takes the purity below 1/4
    fine = np.arange(1.0, 900.0, 0.1)
    lowest = [((end * (1 - np.exp(-fine / relaxation))) ** 2 + np.exp(-2 * fine / free_decay)).min() for end in (floor, 1.0)]
    assert lowest[0] < 0.25 < lowest[1]
    for printed in (f"gives r = {ratio[0]:.3f} on that day", f"the same T\u2081 gives {ratio[1]:.3f}, still above R\\*",
                    f"falls below it with {ratio[2]:.3f}", f"stops at \u27e8Z\u27e9 = {floor:.3f} instead of 1",
                    f"with that floor T\u2081 = {relaxation:.0f} and T\u2082* = {free_decay:.0f} \u03bcs give a minimum of "
                    f"{lowest[0]:.2f}, without it {lowest[1]:.2f}"):
        assert printed in prose, printed


def test_the_shape_of_the_decay_and_the_late_samples(q52):
    prose = " ".join((ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8").split())
    free_decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), q52.t, q52.a, p0=[0.5, 100.0])[0][1]
    bent, spread = curve_fit(lambda t, a, T, n: a * np.exp(-(t / T) ** n), q52.t, q52.a, p0=[0.47, 110.0, 1.2])
    assert (f"T\u2082* {bent[1]:.0f} \u03bcs instead of {free_decay:.0f} with the exponent left free ({bent[2]:.2f} \u00b1 "
            f"{np.sqrt(spread[2, 2]):.2f})") in prose
    roadmap = " ".join((ROOT / "docs/proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md").read_text(encoding="utf-8").split())
    assert f"holds {q52.late.sum()} directional late-time samples, the last {(q52.x >= 1.25).sum()} of them 9.5 \u03c3 above a shot-noise null" in roadmap


def test_run_3_beside_the_equation_and_on_the_synthesis_page():
    run, ramsey = load(RUN3_JSON), load(RAMSEY_MAR18)["results"][0]
    assert (run["qubit"]["qubit"], ramsey["qubit"], len(run["analysis"])) == (80, 80, 8)
    free_decay, T1 = ramsey["T2star_us"], run["calibration_day_of"]["T1_us"]
    delay = np.array([row["delay_us"] for row in run["analysis"]])
    product = np.array([row["cpsi_measured"] for row in run["analysis"]])
    predicted = free_decay * generalized_crossing(free_decay, T1)
    # the crossing lies in a gap of 6.6 us, so the rule by which the gap is read moves it
    crossing, (spline, logarithmic) = quarter(delay, product), other_readings(delay, product)
    miss, late, early = (100 * (time / predicted - 1) for time in (crossing, spline, logarithmic))
    before, after = delay[delay < crossing].max(), delay[delay > crossing].min()
    # shot noise of the straight-line reading: the two samples' Bloch components, 8192 shots each
    def noise_of_product(i):
        rho = np.array(run["raw_tomography"][i]["density_matrix_real"]) + 1j * np.array(run["raw_tomography"][i]["density_matrix_imag"])
        point = np.array([2.0 * rho[0, 1].real, -2.0 * rho[0, 1].imag, (rho[0, 0] - rho[1, 1]).real])
        form = lambda v: 0.5 * (1.0 + v @ v) * np.hypot(v[0], v[1])
        assert round(form(point), 6) == product[i]
        slopes = [(form(point + step) - form(point - step)) / 2e-6 for step in 1e-6 * np.eye(3)]
        return np.sqrt(sum(s * s * max(0.0, 1.0 - v * v) / run["shots"] for s, v in zip(slopes, point)))
    gap = int(np.flatnonzero(delay == before)[0])
    high, low = product[gap], product[gap + 1]
    jitter = (after - before) / (high - low) ** 2 * np.hypot((0.25 - low) * noise_of_product(gap), (high - 0.25) * noise_of_product(gap + 1))
    in_step = np.log(1.15 * free_decay * generalized_crossing(1.15 * free_decay, T1) / predicted) / np.log(1.15)
    assert run["shots"] == 8192 and abs(in_step - 1.0) < 0.02 and np.isnan(ramsey["analysis"]["T2star"]["stderr"])
    alike = quarter(delay, free_qubit(delay, T1, free_decay)[1])  # the equation's own curve, sampled and read like the record
    synthesis = (ROOT / "experiments/hardware/IBM_HARDWARE_SYNTHESIS.md").read_text(encoding="utf-8")
    own = (ROOT / "experiments/hardware/IBM_RUN3_PALINDROME.md").read_text(encoding="utf-8")
    for text, printed in (
            (registry_entry(24), f"T\u2082* = {free_decay:.2f} \u03bcs and T\u2081 = {T1:.1f} \u03bcs the equation puts the crossing at "
             f"{predicted:.2f} \u03bcs. A straight line between the samples at {before} and {after} \u03bcs puts the record's crossing at "
             f"{crossing:.2f}, {miss:.1f}% later; other ways of reading that gap put it between {logarithmic:.1f} and {spline:.1f}, "
             f"from {-early:.1f}% early to {late:.1f}% late, and the equation's own curve read on the same straight line crosses at {alike:.1f}."),
            (synthesis, f"straight line between the samples at {before} and {after} us; a cubic spline, the rule of Run 1, reads "
             f"{spline:.1f} us ({late:.1f}% late), a log-linear line {logarithmic:.1f} us ({-early:.1f}% early). The equation's own curve, "
             f"read on the same straight line, crosses at {alike:.1f} us."),
            (own, f"read with a cubic spline, by which this run comes out {late:.1f}% late."),
            (own, f"{crossing:.2f} \u03bcs is the straight line between the samples at {before} and {after} \u03bcs. A cubic spline through the "
             f"eight points, the rule of the February run, gives {spline:.1f} \u03bcs ({late:.1f}% late), a log-linear line "
             f"{logarithmic:.1f} \u03bcs ({-early:.1f}% early). The equation's own curve, sampled at the same delays and read with "
             f"the same straight line, crosses at {alike:.1f} \u03bcs, so read alike the record is {100 * (1 - crossing / alike):.1f}% early. Shot noise alone moves the straight-line reading by about "
             f"{100 * jitter / predicted:.0f}%, and the prediction moves in step with T2*, whose Ramsey fit came without an error bar.")):
        assert printed in " ".join(text.split()), printed
    # the February run's stored crossing is the spline's
    february = load(Q52_JSON)
    stored = other_readings(np.array([row["delay_us"] for row in february["analysis"]]),
                            np.array([row["cpsi_measured"] for row in february["analysis"]]))[0]
    assert abs(stored - february["crossing_us"]) < 1e-3
    # the prediction starts from a perfect |+>, the records do not
    record = Q52(february)
    february_decay = curve_fit(lambda t, a, T: a * np.exp(-t / T), record.t, record.a, p0=[0.5, 100.0])[0][1]
    first, carried, scaled = passages(run, T1, free_decay)
    first_52, carried_52, _ = passages(february, record.T1, february_decay)
    begun = np.array(run["raw_tomography"][0]["density_matrix_real"])[1, 1], np.abs(run["analysis"][0]["psi_measured"]) / 2.0
    on_the_line = [100 * (crossing / quarter(delay, curve) - 1) for curve in
                   (first * free_qubit(delay, T1, free_decay)[1], free_qubit(delay, T1, free_decay, *begun)[1])]
    line_52 = quarter(record.t, [row["cpsi_measured"] for row in february["analysis"]])
    behind, behind_scaled, behind_52, straight_52 = (100 * (seen / told - 1) for seen, told in (
        (crossing, carried), (crossing, scaled), (february["crossing_us"], carried_52), (line_52, carried_52)))
    tomography = (ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8")
    roadmap = (ROOT / "docs/proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md").read_text(encoding="utf-8")
    locked = run["prediction"]["t_star_us"]
    for text, printed in (
            (own, f"For the start as measured the same equation gives {carried:.1f} \u03bcs, and the record is {behind:.0f}% late."),
            (own, f"{miss:.1f}% after the time the equation gives for a perfect |+\u27e9 with the same-day T2*, {behind:.0f}% after its time "
             "for the start as measured"),
            (own, f"with the same-day measurement it is {miss:.1f}% for a perfect |+\u27e9 and {behind:.0f}% for the start as measured."),
            (own, f"the locked one, {locked:.2f} \u03bcs, was missed by {100 * (crossing / locked - 1):.1f}%."),
            (own, f"the record starts at {first:.3f}. The predicted columns of the table below are scaled to that start, and the one for "
             f"the same-day T2* passes \u00bc at {scaled:.1f} \u03bcs. The first state as measured, carried forward with the same two times, "
             f"passes it at {carried:.1f} \u03bcs. Against these the record is {behind_scaled:.0f}% and {behind:.0f}% late, or "
             f"{on_the_line[0]:.0f}% and {on_the_line[1]:.0f}% with the curves read on the same line."),
            (synthesis, f"from the first state as measured, with C\u03a8 = {first:.3f}, the same equation crosses at {carried:.1f} us, "
             f"and the record is {behind:.0f}% late."),
            (registry_entry(24), f"the records start at C\u03a8 = {first_52:.3f} and {first:.3f}; from the first states as measured it crosses at "
             f"{carried_52:.1f} and {carried:.1f} \u03bcs, and the records, both read on a straight line, are {straight_52:.1f}% and {behind:.1f}% late."),
            (tomography, f"from the first state as measured the same equation crosses at {carried_52:.1f} \u03bcs "
             f"({carried_52 / february_decay:.3f}), and the record is {behind_52:.1f}% late."),
            (tomography, f"started from the states as measured, it leaves the two records, both read on a straight line, {straight_52:.1f}% and "
             f"{behind:.1f}% late."),
            (roadmap, f"one reading of a {after - before:.1f} \u03bcs gap between two samples and to a perfect |+\u27e9 at the start; "
             f"from the start as measured the record is {behind:.0f}% late.")):
        assert printed in " ".join(text.split()), printed
    column = first * free_qubit(delay, T1, free_decay)[1]
    assert re.findall(r"^\| (\d+\.\d+) \| \d\.\d\d \| (0\.\d{3}) \| (0\.\d{3}) \| 0\.\d{3} \|$", own, re.M) == [
        (f"{t:g}" if t % 1 else f"{t:.1f}", f"{seen:.3f}", f"{told:.3f}") for t, seen, told in zip(delay, product, column)]
    printed = {cells[0]: cells[1:] for cells in (re.split(r"\s*\|\s*", line.strip("| ")) for line in synthesis.splitlines()
                                                 if re.match(r"\| \d+\.\d+ \| \d\.\d\d \| 0\.\d{3} \|", line))}
    for row in run["analysis"]:
        delay_cell = f"{row['delay_us']:g}" if row["delay_us"] % 1 else f"{row['delay_us']:.1f}"
        assert printed.pop(delay_cell) == [f"{row['delay_us'] / free_decay:.2f}", f"{row['C_measured']:.3f}", f"{row['psi_measured']:.3f}",
                                           f"{row['cpsi_measured']:.3f}", f"{row['cpsi_measured'] - 0.25:+.3f}"]
    assert printed == {}


def test_what_makes_run_3_late():
    run, sameday, march12 = load(RUN3_JSON), load(RAMSEY_MAR18)["results"], load(RAMSEY_MAR12)["results"]
    own = " ".join((ROOT / "experiments/hardware/IBM_RUN3_PALINDROME.md").read_text(encoding="utf-8").split())
    rho = np.array([np.array(row["density_matrix_real"]) + 1j * np.array(row["density_matrix_imag"]) for row in run["raw_tomography"]])
    t = np.array([row["delay_us"] for row in run["raw_tomography"]])
    height, coherence = (rho[:, 0, 0] - rho[:, 1, 1]).real, 2.0 * np.abs(rho[:, 0, 1])
    product_of = lambda z, a: (1.0 + z ** 2 + a ** 2) / 2.0 * a
    product, (T1, echo) = product_of(height, coherence), (run["calibration_day_of"][name] for name in ("T1_us", "T2_us"))
    free_decay = sameday[0]["T2star_us"]
    # the table's curves start perfect and are scaled to the first sample; in it an echo time does no worse than Ramsey's
    error = lambda T2: np.abs(product[0] * free_qubit(t, T1, T2)[1] - product).mean()
    for label, T2 in (("T2* = 17.4 \u03bcs (same-day Ramsey)", free_decay), ("T2* = 20.2 \u03bcs (fitted from C\u03a8 data)", 20.2),
                      ("T2* = 11.0 \u03bcs (stale, March 12)", march12[0]["T2star_us"]),
                      ("T2echo = 27 \u03bcs (IBM calibration)", run["qubit"]["T2echo_us"])):
        assert f"| {label} | {error(T2):.3f} |" in own, label
    assert f"the echo calibration of the day itself, {echo:.1f} \u03bcs, gives {error(echo):.3f}." in own and error(echo) < error(free_decay)
    # the coherence alone has the Ramsey time; the populations run ahead of T1
    fit, spread = curve_fit(lambda s, a, T: a * np.exp(-s / T), t, coherence, p0=[1.0, 17.0])
    alone = f"{fit[1]:.1f} \u00b1 {np.sqrt(spread[1, 1]):.1f} \u03bcs"
    assert abs(fit[1] - free_decay) < np.sqrt(spread[1, 1]) < abs(fit[1] - echo) / 4
    carried, k = 1.0 + (height[0] - 1.0) * np.exp(-t / T1), int(np.flatnonzero(t == 19.8)[0])
    # the straight-line crossing with model and measured halves combined: nearly all of the delay comes with the populations
    fading = coherence[0] * np.exp(-t / free_decay)
    both, of_height, of_coherence = (quarter(t, product_of(*halves)) for halves in ((carried, fading), (height, fading), (carried, coherence)))
    assert t[k - 1] < of_height < t[k] and of_height - both > 4 * (of_coherence - both) > 0
    level, _, time = curve_fit(lambda s, a, b, T: a + b * np.exp(-s / T), t, height, p0=[0.5, -0.5, 16.0])[0]
    assert f"{level:.2f}. Two runs do not validate the model outside themselves." in registry_entry(24)
    # the echo values printed beside March 12 stand in the files of March 9
    echoes = {row["verdict"]["qubit"]: row["verdict"]["T2_us"] for row in load(MARCH_JSON)["qubit_results"]}
    for qubit, row in zip((80, 102), march12):
        assert f"| Q{qubit} | Mar 12 | {row['T2star_us']:.1f} \u03bcs | {echoes[qubit]:.0f} \u03bcs | {row['T2echo_over_T2star']:.2f} |" in own
        assert round(echoes[qubit]) == row["T2_echo_us"]
    early, late = (np.array([(row["T2star_us"], 1e6 * row["analysis"]["T2star"]["stderr"]) for row in rows]) for rows in (march12, sameday))
    rise = late[:, 0] - early[:, 0]
    share = 100 * rise / early[:, 0]
    assert round(2 * rise[0] / early[0, 1]) == 3 and round(rise[1] / np.hypot(early[1, 1], late[1, 1])) == 5
    locked = load("data/ibm_run3_march2026/palindrome_predictions.json")["qubit"]
    stale = locked["T2star_us"]
    assert {f"{stale * generalized_crossing(stale, T):.2f}" for T in (locked["T1_us"], T1)} == {"9.47"}
    begun, ramsey = (load(name)["timestamp"].replace("-", "").replace(":", "").replace("T", "_")[9:15] for name in (RUN3_JSON, RAMSEY_MAR18))
    seconds = [3600 * int(s[:2]) + 60 * int(s[2:4]) + int(s[4:]) for s in (begun, ramsey)]
    assert (seconds[1] - seconds[0]) // 60 == 5
    history = history_columns()
    r = (history["T2_us"] / (2.0 * history["T1_us"]))[history["qubit"] == 80]
    assert r.max() < R_STAR
    for printed in (f"|\u03c1\u2080\u2081| alone fits T2* = {alone}, the Ramsey value and neither echo value.",
                    f"alone it fits {alone}, against {free_decay:.1f} from Ramsey and {echo:.1f} from that day's echo.",
                    f"\u27e8Z\u27e9 reads {height[k]:.2f} at {t[k]} \u03bcs, where T1 = {T1:.1f} \u03bcs carries the first sample to {carried[k]:.2f}.",
                    f"with the \u27e8Z\u27e9 as measured and the equation's coherence from the measured start, the straight line between the "
                    f"same two delays reads {of_height:.2f} \u03bcs. Fitted alone, \u27e8Z\u27e9 levels off at {level:.2f} with a time of "
                    f"{time:.0f} \u03bcs, where the equation lets it relax to |0\u27e9.",
                    "The two echo values beside March 12 are IBM's calibration as the files of March 9 carry it.",
                    f"| March 12 | {early[0, 0]:.1f} \u00b1 {early[0, 1]:.1f} \u03bcs | baseline |",
                    f"this change alone is about one and a half times its error. On Q102, measured in the same two runs, T2* rose by {share[1]:.0f}%, "
                    "five times its error.",
                    f"T2* fluctuates {share[0]:.0f}% (Q80) and {share[1]:.0f}% (Q102) over 6 days.",
                    f"T1 (calibration): {locked['T1_us']:.1f} \u03bcs T2* (Ramsey, March 12): {stale:.1f} \u03bcs \u2190 6 days old "
                    f"r = T2*/T1 = {stale / locked['T1_us']:.3f}",
                    f"With the calibration of the day itself, T1 = {T1:.1f} \u03bcs, it stays 9.47 \u03bcs.",
                    "(stamped five minutes after the crossing run)",
                    f"on each of {len(r)} days of calibration data its echo T2/(2T1) lies between {r.min():.2f} and {r.max():.2f}, "
                    f"below the R* = {R_STAR:.4f}"):
        assert printed in own, printed


def test_the_impedance_of_the_resonator_page(q52):
    flip, size, bare = np.diag([1.0, -1.0]), [], []
    for row in q52.record["raw_tomography"]:
        rho = np.array(row["density_matrix_real"]) + 1j * np.array(row["density_matrix_imag"])
        bare.append(np.linalg.norm(flip @ rho @ flip - rho))
        size.append(bare[-1] / np.linalg.norm(rho))
    size, bare = np.array(size), np.array(bare)
    turn = int(np.flatnonzero(np.diff(size) > 0)[0])
    late = 100 * size[turn + 1:].max() / size[0]
    page = " ".join((ROOT / "hypotheses/RESONANCE_NOT_CHANNEL.md").read_text(encoding="utf-8").split())
    assert f"falls until {q52.t[turn]:.0f} \u03bcs and stays below {np.ceil(late):.0f}% of its start after that" in page
    # the fastest fall between two neighbouring samples is the step that contains the crossing, the next fastest is the first
    width, product = np.diff(q52.t), [row["cpsi_measured"] for row in q52.record["analysis"]]
    fall = -np.diff(size) / width
    fastest, runner_up = np.argsort(-fall)[:2]
    assert product[fastest] > 0.25 > product[fastest + 1] and runner_up == 0
    # shot noise of a step: the two samples' Bloch components, 8192 shots each
    def spread(i):
        point = np.array([q52.X[i], q52.Y[i], q52.Z[i]])
        form = lambda v: 2.0 * np.hypot(v[0], v[1]) / np.sqrt(1.0 + v @ v)
        slopes = [(form(point + step) - form(point - step)) / 2e-6 for step in 1e-6 * np.eye(3)]
        return np.sqrt(sum((s * s) * (1.0 - v * v) / 8192 for s, v in zip(slopes, point)))
    noise = np.hypot(*(np.hypot(spread(i), spread(i + 1)) / width[i] for i in (fastest, runner_up)))
    assert (f"from {q52.t[fastest]:.0f} to {q52.t[fastest + 1]:.0f} \u03bcs ({fall[fastest]:.4f} per \u03bcs, while C\u03a8 goes from "
            f"{product[fastest]:.3f} to {product[fastest + 1]:.3f}). The next fastest is the very first step with {fall[runner_up]:.4f}, "
            f"a lead of about {(fall[fastest] - fall[runner_up]) / noise:.1f} times its shot noise, "
            f"on a grid with steps of {width[0]:.0f} \u03bcs.") in page
    undivided = -np.diff(bare) / width
    assert int(np.argmax(undivided)) == 0 and (f"Without the division by ||\u03c1|| the first step is the steepest, {undivided[0]:.4f} "
                                               f"against {undivided[fastest]:.4f} per \u03bcs.") in page
    # pure dephasing in exact arithmetic, f the coherence that is left: one qubit from |+>, and a Bell pair
    f, z, one = sp.symbols("f", positive=True), sp.diag(1, -1), sp.eye(2)
    qubit, pair = sp.Matrix([[1, f], [f, 1]]) / 2, sp.Matrix([[1, 0, 0, f], [0, 0, 0, 0], [0, 0, 0, 0], [f, 0, 0, 1]]) / 2
    norm = lambda m: sp.sqrt(sum(entry ** 2 for entry in m))
    passed = []
    for rho, flips, form in ((qubit, [z], 2 * f), (pair, [sp.kronecker_product(z, one), sp.kronecker_product(one, z)], 4 * f)):
        impedance = sum(norm(s * rho * s - rho) for s in flips) / norm(rho)
        assert sp.simplify(impedance - form / sp.sqrt(1 + f ** 2)) == 0
        speed = f * sp.diff(form / sp.sqrt(1 + f ** 2), f)  # f itself falls at a rate proportional to f
        assert sp.solve(sp.diff(speed, f), f) == [sp.sqrt(2) / 2] and speed.subs(f, sp.sqrt(2) / 2) > speed.subs(f, 1)
        size_of = sum(abs(entry) for entry in rho) - 1
        passed.append((rho * rho).trace() * size_of / (rho.rows - 1))
    qubit_at, pair_at = (float(value.subs(f, sp.sqrt(2) / 2)) for value in passed)
    assert (f"the pair's impedance is 4f/\u221a(1+f\u00b2), and that of a single qubit prepared in |+\u27e9 half of it. Under pure dephasing "
            f"both fall fastest at f = 1/\u221a2: the pair at C\u03a8 = {pair_at:.2f}, the single qubit at {qubit_at:.2f}.") in page
    other = " ".join((ROOT / "experiments/crossing/TEMPORAL_SACRIFICE.md").read_text(encoding="utf-8").split())
    assert f"for one qubit under pure dephasing the closed form puts the extremum at C\u03a8 = {qubit_at:.2f}" in other
    # that page prints central differences, each over two steps
    middle, near = np.abs((size[2:] - size[:-2]) / (q52.t[2:] - q52.t[:-2])), int(np.argmin(np.abs(np.array(product) - 0.25)))
    assert middle[near - 1] == middle[near - 2:near + 1].max()
    assert f"(a central difference, over two steps) is {middle[near - 1]:.4f} at the sample closest" in other


def test_the_chain_run_on_the_synthesis_page():
    names = {"Selective DD": "selective_dd_20260324_191523", "Uniform DD": "uniform_dd_20260324_191614",
             "No DD": "no_dd_20260324_191713"}
    runs = {name: chain_run(file) for name, file in names.items()}
    assert all(shots == {4000} for _, _, shots in runs.values())
    page = (ROOT / "experiments/hardware/IBM_HARDWARE_SYNTHESIS.md").read_text(encoding="utf-8").replace("*", "")
    text = " ".join(page.split())
    near_by_time = {name: run[0] for name, run in runs.items()}
    near = {name: run[0].mean(0) for name, run in runs.items()}
    total = {name: mean.sum() for name, mean in near.items()}
    for name, mean in near.items():
        assert f"| {name} | " + " | ".join(f"{v:.4f}" for v in mean) + f" | {mean[3] / mean[0]:.2f}x |" in text, name
        assert f"| {name} | {total[name]:.4f} | {total[name] / total['Uniform DD']:.2f}x |" in text, name
    selective, uniform, bare = (runs[name] for name in names)
    assert int(np.argmax(near["Selective DD"])) in (1, 2) and int(np.argmax(near["Uniform DD"])) in (1, 2)
    assert np.sign(np.diff(near["No DD"])).tolist() == [-1, 1, -1]
    against_none = []
    for label, apart in (("Nearest-neighbor (4 pairs)", (1,)), ("Next-nearest (3 pairs)", (2,)), ("Long-range (3 pairs)", (3, 4))):
        columns = [i for i, (a, b) in enumerate(PAIRS) if b - a in apart]
        left, right = (run[1][:, columns].mean() for run in (selective, uniform))
        assert f"| {label} | {left:.5f} | {right:.5f} | {left / right:.2f}x |" in text, label
        against_none.append(f"{left / bare[1][:, columns].mean():.2f}x")
    assert f"against no DD the three rows below read {against_none[0]}, {against_none[1]} and {against_none[2]}." in text
    pair, touching = PAIRS.index((2, 4)), PAIRS.index((3, 4))
    gain = [selective[1][:, i].mean() / uniform[1][:, i].mean() for i in (pair, touching)]
    steps = [f"{v:.1f}" for v in selective[1][:, pair] / uniform[1][:, pair]]
    ratio, every = selective[0] / uniform[0], selective[1].sum(1)
    # two independent qubits: one basis gives chi^2 with one degree of freedom over 2 * shots * ln 2, the reading is the largest of nine
    unit = 1.0 / (2.0 * 4000 * np.log(2.0))
    alone = unit * quad(lambda x: 1.0 - stats.chi2.cdf(x, 1) ** 9, 0.0, np.inf)[0]
    five = unit * np.quantile(np.random.default_rng(20260324).chisquare(1, size=(100_000, 5, 9)).max(2).mean(1), 0.95)
    quiet = [PAIRS[i] for i in np.flatnonzero(uniform[1].mean(0) < five)]
    assert quiet == [(1, 3), (2, 4)] and "| 1.95x | 0/4 |" in text and "| 2.01x | 2/3 |" in text and "| 1.47x | 0/3 |" in text
    for printed in (f"shows {gain[0]:.2f}x enhancement under selective DD (its neighbour (3,4) shows {gain[1]:.2f}x)",
                    f"The ratio grows unevenly, {', '.join(steps[:-1])} and {steps[-1]} from t = 1 to t = 5, mostly because the uniform "
                    f"value under it falls, from {uniform[1][0, pair]:.4f} to {uniform[1][-1, pair]:.4f}, into the noise.",
                    f"Two independent qubits would read {alone:.4f} here on average, and their mean over the five times stays below "
                    f"{five:.4f} in 95 of 100 cases; under uniform DD the pairs (1,3) and (2,4) lie below that.",
                    f"they fall from {every[0]:.3f} at t = 1 to {every[-1]:.3f} at t = 5 under selective DD",
                    f"grows from {ratio[0].min():.1f}-{ratio[0].max():.1f}x at t = 1 to {ratio[-1].min():.1f}-{ratio[-1].max():.1f}x at t = 5.",
                    f"under selective DD ({total['Selective DD'] / total['No DD']:.2f}x that of no DD)"):
        assert printed in text, printed
    # the times are those of the Trotter circuit, J = 1 and steps of 0.5; no file gives the circuits' duration on the device
    settings = load("data/ibm_sacrifice_zone_march2026/sacrifice_zone_hardware_20260324_191713.json")
    steps_of, plan = settings["parameters"]["trotter_steps"], settings["configurations"]["selective_dd"]["time_points"]
    assert settings["parameters"]["J_coupling"] == 1.0 and [n * settings["parameters"]["dt"] for n in steps_of] == plan == [1.0, 2.0, 3.0, 4.0, 5.0]
    def every_entry(node):
        inside = node.items() if isinstance(node, dict) else enumerate(node) if isinstance(node, list) else ()
        for key, value in inside:
            yield str(key), value
            yield from every_entry(value)
    files = sorted((ROOT / "data/ibm_sacrifice_zone_march2026").glob("*.json"))
    assert len(files) == 4
    for file in files:
        entries = list(every_entry(json.loads(file.read_text(encoding="utf-8"))))
        assert {key for key, _ in entries if re.search("time|dur|delay|sched|gate|_us$|_ns$|_dt$", key, re.I)} == {"time_points"}
        assert all(value == plan for key, value in entries if key == "time_points")
    assert f"after {steps_of[0]}, {steps_of[1]}, {steps_of[2]}, {steps_of[3]} and {steps_of[4]} Trotter steps, t = 1 to 5 in units of 1/J" in text
    # which pair leads without DD: the page of the wave picture shows t = 1, 3 and 5 and names the other two
    leads = [PAIRS[[0, 4, 7, 9][int(k)]] for k in bare[0].argmax(1)]
    assert leads == [(0, 1), (0, 1), (2, 3), (3, 4), (2, 3)] and int(selective[0][0].argmax()) == 3
    # the uniform value falls by more than the selective one rises
    assert uniform[1][0, pair] / uniform[1][-1, pair] > selective[1][-1, pair] / selective[1][0, pair]
    other = " ".join((ROOT / "experiments/crossing/TEMPORAL_SACRIFICE.md").read_text(encoding="utf-8").split())
    assert f"({bare[0][3, 3]:.4f} against {bare[0][3, 0]:.4f} on (0,1)), (3,4)." in other and "come from 4000 shots per circuit" in other
    # shot noise: the same estimator on redrawn counts, and on counts of five independent qubits with the measured single-qubit shares
    rng, noise, alone_each, alone_sum = np.random.default_rng(20260324), {}, [], []
    for name, file in names.items():
        share = shares(file)
        value = rebuilt_information(share)
        assert np.abs(value - near_by_time[name]).max() < 1e-12
        again = rebuilt_information(rng.multinomial(4000, share, size=(1000, 5, 9)) / 4000.0)
        if name == "Selective DD":
            fitted, redrawn = edge_over_inside(value[None])[0], edge_over_inside(again)
        noise[name] = (again.mean(1)[:, 3] / again.mean(1)[:, 0]).std()
        up = (share @ (1 + WORDS) / 2)[:, :, None, :]
        lone = rebuilt_information(rng.multinomial(4000, np.where(WORDS > 0, up, 1 - up).prod(-1), size=(1000, 5, 9)) / 4000.0).mean((0, 1))
        alone_each += [f"{v:.3f}" for v in lone]
        alone_sum.append(f"{lone.sum():.3f}")
        if name == "No DD":
            first_two = np.argsort(-value, axis=1)[:, :2]
            lead = [(value[t, a] - value[t, b]) / (again[:, t, a] - again[:, t, b]).std() for t, (a, b) in enumerate(first_two)]
            shift = lambda v: (v[..., 4, 2] - v[..., 4, 0]) - (v[..., 0, 2] - v[..., 0, 0])
            assert tuple(first_two[3]) == (3, 0) and max(lead) < 1.7 and round(shift(value) / shift(again).std()) == 3
    assert {f"{v:.1f}" for v in noise.values()} == {"0.1", "0.2"} and set(alone_each) == {"0.002", "0.003"} and set(alone_sum) == {"0.009", "0.010"}
    assert f"{fitted:.2f}" == "1.91" and f"fits, is **\u2248{fitted:.2f}x**." in (
        ROOT / "experiments/hardware/IBM_HARDWARE_SYNTHESIS.md").read_text(encoding="utf-8")
    batches = redrawn.reshape(10, 100)
    for cited, decimals, estimate in ((0.9, 1, np.quantile(batches, 0.16, 1)), (3.4, 1, np.quantile(batches, 0.84, 1)), (0.2, 1, (batches < 1).mean(1))):
        assert_mc(float(estimate.mean()), sem(estimate), cited, decimals, "edge over interior")
    fall = [run[0].sum(1) for run in (selective, uniform)]
    assert fall[1][0] / fall[1][-1] > fall[0][0] / fall[0][-1] > 1
    above = (near["Selective DD"][3] / near["Selective DD"][0] - 1.0) / noise["Selective DD"]
    assert 1.0 < above < 1.6
    # the rule of the nine settings, which the rebuilt values above have to meet: first letter on the even qubits, second on the odd
    letters = [[setting // 3 if qubit % 2 == 0 else setting % 3 for qubit in range(5)] for setting in range(9)]
    kinds = {(a, b): {(row[a], row[b]) for row in letters} for a, b in PAIRS}
    alike = [(a, b) for a, b in PAIRS if kinds[a, b] == {(0, 0), (1, 1), (2, 2)}]
    assert alike == [(0, 2), (0, 4), (1, 3), (2, 4)] and all(len(kinds[p]) == 9 for p in PAIRS if p not in alike)
    for printed in ("each of these ratios carries a shot noise of 0.1 to 0.2, so the 1.26 lies little more than one noise width above 1",
                    "Two independent qubits would read 0.002 to 0.003 in this table, and the four pairs together 0.009 to 0.010.",
                    "the pairs (0,2), (1,3), (2,4) and (0,4) were measured in XX, YY and ZZ alone, three times each, the other six in all nine settings.",
                    "the ratio falls between 0.9 and 3.4 in two thirds of the cases and below 1 in one of five.",
                    f"Both totals fall; the uniform one falls faster, from {fall[1][0]:.4f} to {fall[1][-1]:.4f}, close to the 0.009 to 0.010 of "
                    "independent qubits."):
        assert printed in text, printed
    resonator = " ".join((ROOT / "hypotheses/RESONANCE_NOT_CHANNEL.md").read_text(encoding="utf-8").split())
    assert ("at t=4 the far pair 3,4 leads the sacrifice edge by a hair). None of these leads is much larger than its shot noise; the shift "
            "from (0,1) to (2,3) between the first and the last time is about three times its own.") in resonator


def test_the_pages_count_the_calibration_history():
    history = history_columns()
    T1, T2, below = history["T1_us"], history["T2_us"], history["below"]
    r = T2 / (2.0 * T1)
    assert np.array_equal(below, r < R_STAR)
    threshold = re.search(r"True if r < R\\\* = (0\.\d+) ", (ROOT / "data/ibm_history/README.md").read_text(encoding="utf-8")).group(1)
    assert threshold == f"{R_STAR:.{len(threshold) - 2}f}" and np.array_equal(below, r < float(threshold))
    tomography = " ".join((ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8").split())
    share, mean = {}, {}
    for qubit in np.unique(history["qubit"]):
        own = history["qubit"] == qubit
        share[int(qubit)], mean[int(qubit)] = below[own].mean(), r[own].mean()
    often, sometimes, never = (sorted(mean[q] for q in share if test(share[q])) for test in
                               (lambda s: s > 0.5, lambda s: 0 < s <= 0.5, lambda s: s == 0))
    assert [q for q in share if share[q] == 1] == [15, 80]
    # the file's search for the minimum ran to the end of its window on a part of the records with T2 > 2 T1
    column, minimum = history["cpsi_min"], lowest_purity(T1, T2)
    ended = column >= 1.0
    assert np.abs(column - minimum)[~ended].max() < 2e-4 and (T2 > 2.0 * T1)[ended].all()
    assert (np.abs(column - 1.0)[ended] < 5e-5).all()
    # T2 > 2 T1 leads out of the ball: with a = e^(-t/T1), e^(-2t/T2) falls slower than a, and where it is 2a
    # the normalized purity (1 - a)^2 + e^(-2t/T2) is 1 + a^2
    a = sp.symbols("a", positive=True)
    assert sp.expand((1 - a) ** 2 + 2 * a) == 1 + a ** 2
    for printed in (f"mean = {r.mean():.3f}, median = {np.median(r):.3f}, std = {r.std():.3f}",
                    f"Proxy-below rows (r < R*): {below.sum():,} / {len(r):,} ({100 * below.mean():.1f}%)",
                    f"{len(often)} frequent proxy-below histories", f"{len(sometimes)} occasional proxy-below histories",
                    f"{len(never)} histories with no proxy-below row",
                    f"(mean r between {often[0]:.2f} and {often[-1]:.2f})",
                    f"have a mean r between {sometimes[0]:.2f} and {sometimes[-1]:.2f}", f"with a mean r from {never[0]:.2f} up",
                    f"on all but {ended.sum()} of the {len(r):,} records. Those {ended.sum()} have T\u2082 > 2T\u2081, "
                    f"as {(T2 > 2.0 * T1).sum()} records do"):
        assert printed in tomography, printed
    synthesis = (ROOT / "experiments/hardware/IBM_HARDWARE_SYNTHESIS.md").read_text(encoding="utf-8")
    assert band_mismatches(synthesis, r, below) == (10, [])
    spread = {int(q): r[history["qubit"] == q].std() / mean[int(q)] for q in np.unique(history["qubit"])}
    sound = [q for q in share if not (r[history["qubit"] == q] > 1).any()]
    shown, over_chip = [spread[q] for q in (80, 15, 88, 52)], sorted(spread[q] for q in sound)
    always, none = (sum(s == end for s in share.values()) for end in (1, 0))
    mostly_below, mostly_above = sum(s >= 0.95 for s in share.values()), sum(s <= 0.05 for s in share.values())
    groups = [[q for q in share if test(share[q])] for test in (lambda s: s > 0.5, lambda s: 0 < s <= 0.5, lambda s: s == 0)]
    ratios = [np.mean([T1[history["qubit"] == q].mean() / T2[history["qubit"] == q].mean() for q in group]) for group in groups]
    rows_of_4 = [line for line in synthesis.replace("*", "").splitlines() if line.startswith(("| Permanent (", "| Occasional (", "| Never ("))]
    assert [line.split("|")[5].strip() for line in rows_of_4] == [f"{v:.2f}" for v in ratios]
    assert [line.split("|")[2].strip() for line in rows_of_4] == [str(len(group)) for group in groups]
    text = " ".join(synthesis.split())
    for printed in (f"is {min(shown):.2f}-{max(shown):.2f} for these four; over the {len(sound)} qubits without a record above r = 1 "
                    f"it runs from {over_chip[0]:.2f} to {over_chip[-1]:.2f}, with a median of {np.median(over_chip):.2f}",
                    f"{always} qubits cross on every day, {none} on none, and the other {len(share) - always - none} do both at least once",
                    f"The mean of r runs from {min(mean[q] for q in sound):.2f} to {max(mean[q] for q in sound):.2f} over the same qubits",
                    f"{mostly_below} of the {len(share)} qubits are below it and {mostly_above} above it on at least 95% of the days, "
                    f"and {len(share) - mostly_below - mostly_above} lie between",
                    *(f"{what}" for what in crossers_beside_the_others(history, groups)),
                    f"The {(r > 1).sum()} records with r above 1 ", f"(median CV {np.median(over_chip):.2f})",
                    f"dephasing fraction is above {100 * (1 - R_STAR):.1f}% by definition", f"(above {100 * (1 - R_STAR):.1f}% by definition when they cross)",
                    f"{(r < 1.5 * R_STAR).sum() / below.sum():.1f} to {(r < 2.5 * R_STAR).sum() / below.sum():.1f} times as many",
                    *(f"| {factor * R_STAR:.3f} | {(r < factor * R_STAR).sum():,} ({100 * (r < factor * R_STAR).mean():.1f}%) |"
                      for factor in (1.0, 1.5, 2.0, 2.5))):
        assert printed in text, printed
    own = r[history["qubit"] == 105]
    quiet = len(own) - 1 - int(np.flatnonzero(own < R_STAR)[-1])
    assert (f"mean is {own[:90].mean():.3f} over the first 90 days and {own[90:].mean():.3f} over the rest, and on the last {quiet} days "
            f"it does not cross at all") in text
    # the archive's own page: days without a new value, and the two columns whose names say CPsi and t*
    archive = " ".join((ROOT / "data/ibm_history/README.md").read_text(encoding="utf-8").split())
    assert f"On {ended.sum()} records with T2 > 2 \u00d7 T1 the search for it ended at the end of its time window" in archive
    days, stale = repeated_days()
    assert f"- **{days}** days in a row (August 2025 - February 2026), {len(stale)} of them repeating the day before" in synthesis
    sides = history_sides()
    assert (f"On {len(stale)} of the {days} days (the first is {stale[0]}) the file repeats the T1 and T2 of the day before for all "
            f"{len(sides)} qubits.") in archive
    assert f"(Q72 {side_changes(sides[72])} times)" in archive and side_changes(sides[21]) == 3 and "(Q21 three times)" in archive
    with open(ROOT / HISTORY_CSV, encoding="utf-8", newline="") as handle:
        rows = [[float(row[name]) for name in ("t_star_us", "T1_us", "T2_us")] for row in csv.DictReader(handle) if row["t_star_us"]]
    first, *times = np.array(rows).T
    assert len(first) == below.sum() and np.abs(free_qubit(first, *times)[0] - 0.25).max() < 2e-3
    between = (r >= R_STAR) & (r < 0.2128)
    assert between.sum() == 2 and "The two records of the row r = 0.210-0.2128 that do not cross" in " ".join(synthesis.split())
    roadmap = " ".join((ROOT / "docs/proofs/PROOF_ROADMAP_QUARTER_BOUNDARY.md").read_text(encoding="utf-8").split())
    assert f"(e.g. Torino: {sum(0 < s < 1 for s in share.values())} of {len(share)})" in roadmap


# ------------------------------------------------------------------------------------ mutation controls
def test_mutations_break_the_mirror_gates(q52):
    # the inverse mirror keeps the same corners and swaps the two entries in each pair; the sums and traces cannot see that
    def inverse(letter):
        target, phase = pi_action(letter)
        return target, np.conj(phase)

    assert f35_failures(inverse) == ["M = Pi(rho) = rho^T * X", "= (x*I + X + i*y*Z + i*z*Y)/2",
                                     "M_01 = rho_00, M_10 = rho_11", "M_00 = rho_10, M_11 = rho_01"]
    # the mirror for X dephasing puts z, not x, into the trace
    assert "Tr M = x" in f35_failures(lambda letter: pi_action(letter, "X"))
    # one wrong digit in one row of the table is that row
    page = (ROOT / "docs/BOTH_SIDES_VISIBLE.md").read_text(encoding="utf-8")
    row = "| 895 | 0.855 / 0.145 | 0.049 | 0.037 |"
    assert page.count(row) == 1
    count, wrong = table_mismatches(page.replace(row, row.replace("0.049", "0.048")), q52)
    assert count == 11 and [w[0] for w in wrong] == ["895"]
    # one turned letter in either diary is that week
    sides = history_sides()
    for old, new, where in (("XXX.XXX  week 8 ", "XXXXXXX  week 8 ", (98, 8)),
                            ("...X...  week 8 ", ".......  week 8 ", (98, 8)),
                            ("week 22: ..X..X. | XX.XX.X", "week 22: ..X..X. | XX.XX..", (72, 22))):
        assert page.count(old) == 1
        assert diary_mismatches(page.replace(old, new), sides) == (52, [where])
    # a miscounted band of the synthesis page is that band
    history = history_columns()
    synthesis = (ROOT / "experiments/hardware/IBM_HARDWARE_SYNTHESIS.md").read_text(encoding="utf-8")
    assert synthesis.count("| 839 |") == 1
    assert band_mismatches(synthesis.replace("| 839 |", "| 1,000 |"), history["T2_us"] / (2.0 * history["T1_us"]),
                           history["below"]) == (10, ["0.150"])
    # held against CPsi instead of the normalized purity, all three rows of the model table fail
    page = (ROOT / "experiments/hardware/IBM_QUANTUM_TOMOGRAPHY.md").read_text(encoding="utf-8")
    record = copy.deepcopy(q52.record)
    for derived in record["analysis"]:
        derived["C_measured"] = (1.0 + derived["cpsi_measured"]) / 2.0
    assert model_table_mismatches(page, Q52(record)) == (3, [1, 2, 3])


def test_mutations_break_the_gates(q52, march):
    # a late sample turned by 90 degrees breaks the 17/17 direction
    record = copy.deepcopy(q52.record)
    k = int(np.flatnonzero(q52.late)[5])
    re, im = record["raw_tomography"][k]["density_matrix_real"][0][1], record["raw_tomography"][k]["density_matrix_imag"][0][1]
    record["raw_tomography"][k]["density_matrix_real"][0][1], record["raw_tomography"][k]["density_matrix_imag"][0][1] = -im, re
    assert late_direction_counts(Q52(record)) != (17, 17, 17)
    # a late tail that keeps turning at the early rate is no longer static under the drift gate
    record = copy.deepcopy(q52.record)
    for i in np.flatnonzero(q52.late):
        z = q52.r01[i] * np.exp(-1j * 0.035696 * q52.t[i])
        record["raw_tomography"][i]["density_matrix_real"][0][1] = z.real
        record["raw_tomography"][i]["density_matrix_imag"][0][1] = z.imag
    rotating = late_phase_drift(Q52(record))
    assert abs(rotating.slope) > 1.0 and rotating.pvalue < 1e-6
    # late samples turned onto the fixed point's direction no longer sit 4.4 standard errors from it
    record = copy.deepcopy(q52.record)
    r_minus = fixed_point_r_minus(q52)
    turn = np.exp(1j * (np.angle(r_minus) - np.angle(q52.r01[q52.late].mean())))
    for i in np.flatnonzero(q52.late):
        z = q52.r01[i] * turn
        record["raw_tomography"][i]["density_matrix_real"][0][1] = z.real
        record["raw_tomography"][i]["density_matrix_imag"][0][1] = z.imag
    assert abs(late_direction_distance(Q52(record), r_minus)) < 1e-6
    # a stored T2* that is not the proxy fails the proxy gate
    qubits, _ = march
    verdict = dict(qubits[80]["verdict"])
    verdict["T2_star_us"] = 11.01
    assert not stored_t2star_is_proxy(verdict)
    # a Q102 sample moved into Q80's quadrant changes the quadrant list
    q102 = copy.deepcopy(qubits[102])
    q102["points"][2]["rho01_re"], q102["points"][2]["rho01_im"] = 0.1, 0.1
    assert march_quadrants(q102) != [3, 2, 1, 1, 4, 3, 3, 2]
    # an MC value far from its estimate fails the standard-error law
    with pytest.raises(AssertionError):
        assert_mc(0.00859, 1e-5, 0.0090, 5, "mutation")
