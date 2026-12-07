"""Full-weight parities and in-circuit Ramsey phases from the Kingston ab_test flight of 2026-07-05
(data/ibm_ab_test_july2026/, three runs: chain [109..105] twice, chain [50, 51, 58, 71, 72] once).

Circuit (external runner run_ab_test.py, read only): |+>^5, then Trotter steps of rxx(1) ryy(1) rzz(1) on each
bond, read at steps 2, 4, 6, 8, 10 in 9 checkerboard bases; index 0 = XXXXX, 1 = XYXYX, 3 = YXYXY, 4 = YYYYY.
Y basis by sdg then h. Readout corrected per qubit from the run's all-zero / all-one calibration.

Prediction checked: <Y^5> = 0 at every step. It starts at zero (X^5 and Y^5 anticommute at odd N and |+>^5 is
an X^5 eigenstate) and stays there because Y^5 commutes with every Trotter gate and decays under local noise as
one exponential. |+>^5 is moreover stationary under the ideal circuit (ferromagnetic multiplet), so every
deviation comes from the device.
Second reading on the same counts: per-qubit phase atan2(<Y_q>, <X_q>), the in-circuit two-quadrature Ramsey.
"""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data" / "ibm_ab_test_july2026"
FILES = ["ab_test_hardware_20260705_174007.json", "ab_test_hardware_20260705_181107.json",
         "ab_test_hardware_20260705_203200.json"]
N = 5
OUT = ROOT / "simulations" / "results" / "verification" / "kingston_ab_full_weight.txt"


def assignment(cal):
    """Per-qubit p(1|0), p(0|1) from the all-zero / all-one calibration marginals (qubit 0 = rightmost bit)."""
    e0 = np.zeros(N); e1 = np.zeros(N)
    for name, arr, flip in (("cal0_all_zero", e0, '1'), ("cal1_all_one", e1, '0')):
        c = cal[name]; tot = sum(c.values())
        for bs, n in c.items():
            b = bs.replace(' ', '')[::-1]
            for q in range(N):
                if b[q] == flip:
                    arr[q] += n
        arr /= tot
    return e0, e1


def parity(counts, e0, e1):
    """Readout-corrected full-weight parity and its shot-noise sigma (raw sigma times the correction gain)."""
    tot = sum(counts.values())
    p = np.zeros(2**N)
    for bs, n in counts.items():
        p[int(bs.replace(' ', ''), 2)] += n / tot  # qiskit order: qubit 0 is the least significant bit
    p = p.reshape([2] * N)  # axis a holds qubit N-1-a
    for q in range(N):
        A = np.array([[1 - e0[q], e1[q]], [e0[q], 1 - e1[q]]])
        ax = N - 1 - q
        p = np.moveaxis(np.tensordot(np.linalg.inv(A), p, axes=([1], [ax])), 0, ax)
    p = p.reshape(-1)
    par = np.array([(-1) ** bin(i).count('1') for i in range(2**N)])
    raw = sum(n * (-1) ** bs.replace(' ', '').count('1') for bs, n in counts.items()) / tot
    gain = np.prod([1 / (1 - e0[q] - e1[q]) for q in range(N)])
    return p @ par, np.sqrt(max(1 - raw**2, 0) / tot) * gain


def marginal(counts, q, e0, e1):
    """Readout-corrected single-qubit expectation in the measured basis, and its sigma."""
    tot = sum(counts.values())
    p1 = sum(n for bs, n in counts.items() if bs.replace(' ', '')[::-1][q] == '1') / tot
    a = 1 - e0[q] - e1[q]; raw = 1 - 2 * p1
    return (raw - (e1[q] - e0[q])) / a, np.sqrt(max(1 - raw**2, 1e-12) / tot) / a


lines = []
for f in FILES:
    d = json.load(open(D / f))
    assert d["basis_list"][0] == ['X'] * 5 and d["basis_list"][4] == ['Y'] * 5
    assert d["basis_list"][1] == ['X', 'Y', 'X', 'Y', 'X'] and d["basis_list"][3] == ['Y', 'X', 'Y', 'X', 'Y']
    e0, e1 = assignment(d["readout_cal_counts"])
    lines.append(f"=== {f}  chain {d['chain']}")
    for cfg in ("no_dd", "uniform_dd", "selective_dd"):
        lines.append(f"  {cfg}: full-weight strings (readout-corrected, +- shot sigma)")
        rc = d["configurations"][cfg]["raw_counts"]
        for ti, entry in enumerate(rc):
            cs = entry["counts"]
            row = []
            for idx, lab in ((0, "X5"), (4, "Y5"), (1, "XYXYX"), (3, "YXYXY")):
                v, s = parity(cs[idx], e0, e1)
                row.append(f"{lab}={v:+.3f}+-{s:.3f}")
            lines.append(f"    step {2*(ti+1):2d}: " + "  ".join(row))
        if cfg == "selective_dd":
            continue
        lines.append(f"  {cfg}: per-qubit phase atan2(<Y_q>,<X_q>) in degrees +- sigma (amplitude)")
        for ti, entry in enumerate(rc):
            row = []
            for q in range(N):
                x, sx = marginal(entry["counts"][0], q, e0, e1)
                y, sy = marginal(entry["counts"][4], q, e0, e1)
                amp = np.hypot(x, y)
                row.append(f"{np.degrees(np.arctan2(y, x)):+6.1f}+-{np.degrees(np.hypot(sx, sy)/amp):3.1f}({amp:.2f})")
            lines.append(f"    step {2*(ti+1):2d}: " + "  ".join(row))
text = "\n".join(lines)
print(text)
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(text + "\n", encoding="utf-8", newline="\n")
