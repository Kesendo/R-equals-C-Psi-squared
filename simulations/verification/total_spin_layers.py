"""The total-spin check with noise after each gate: the layer rule, and whether the bend can be seen.

Part 1, exact (Heisenberg picture): one step of a qubit Heisenberg circuit (a uniform field along z, isotropic bonds
of random strength, the gates arranged in layers, the programmed Z light gamma as one layer at the end), with device
noise after each bond gate on that gate's two qubits and, where stated, on each qubit idle in that layer. The adjoint
step is applied to X_tot, Y_tot, Z_tot and the residual off span{X_tot, Y_tot, Z_tot, 1} is printed. For one-qubit
noise the form is kept when every qubit receives the same channel over the step and the two qubits of each bond gate
receive the same composed channel, order included, from that gate to the end of the step: walked backward, each gate
then meets two qubits whose images of X, Y, Z are the same combinations with the same constant, and a Heisenberg bond commutes with the pair's total spin. A bond gate
that is neither a swap nor the identity and meets unequal coefficients carries aX1 + bX2 into two-site strings.

Part 2, the dynamics over 60 steps at 1e4 shots, n = 4 and 6: the largest deviation from the programmed law in units
of the shot noise, and the same with the rate and the frequency fitted freely (the form test, a grid over rate 0 to 3
and frequency -6 to 8 refined by Nelder-Mead), noise-free values, from |+> and |+i> on alternate sites; the largest
of 60 values of pure noise has its 95 % point near 3.33.

Part 3, the start |+> and |-> on alternate sites (n even), every sum zero: the law then predicts sum X_j = 0 for every
error that keeps the form and adds no constant term, and for T1 alone, whose constant term stays on S_z; T1 beside an
X over-rotation tilts it into the sum. The largest |<sum X_j>| over the shot noise reads a bend with nothing fitted,
noise-free, and with unit Gaussian noise added in 20000 runs the share of runs crossing the 95 % point of noise alone. Part 4, five draws of the phases and of
the gate factors from the zero start (n = 4); under the layer rule, the mean and the variance of sum X_j with every
bond gate removed, against the circuit with them; one draw of the phases against four draws of the couplings and with
its sign turned; and the start's signs against the doses of noise placed with brickwork ring gates.

Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/total_spin_layers.py
"""
import numpy as np, scipy.linalg as sla
from functools import reduce
from scipy.optimize import minimize

X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)
dt, gam, hz, steps, shots = 0.05, 0.5, 0.7, 60, 1e4


def emb(op, k, n):
    return reduce(np.kron, [op if j == k else I2 for j in range(n)])


def emb2(A, k, l, n):
    return reduce(np.kron, [A if j in (k, l) else I2 for j in range(n)])


def kraus(kind, rate):
    if kind == "phi":
        p = (1 - np.exp(-2 * rate * dt)) / 2
        return [np.sqrt(1 - p) * I2, np.sqrt(p) * Z]
    if kind == "t1":
        p = 1 - np.exp(-rate * dt)
        return [np.array([[1, 0], [0, np.sqrt(1 - p)]], complex), np.array([[0, np.sqrt(p)], [0, 0]], complex)]
    if kind == "zrot":
        return [np.diag([np.exp(-0.5j * rate), np.exp(0.5j * rate)])]
    if kind == "xrot":
        c, s = np.cos(rate / 2), np.sin(rate / 2)
        return [np.array([[c, -1j * s], [-1j * s, c]])]
    raise ValueError(kind)


def ring(n):
    return [(k, (k + 1) % n) for k in range(n)]


def brick_even_ring(n):
    return [[(k, k + 1) for k in range(0, n, 2)], [(k, (k + 1) % n) for k in range(1, n, 2)]]


def brick_chain(n):
    return [[(k, k + 1) for k in range(0, n - 1, 2)], [(k, k + 1) for k in range(1, n - 1, 2)]]


def one_per_layer(bonds):
    return [[b] for b in bonds]


def step_ops(n, layers, gate_noise, idle_noise, gate_scale=None, qubit_zrot=None, light_layer=True, seed=3, layer_noise=()):
    """The step in Schroedinger order: ('U', G) or ('K', kraus_list, qubit)."""
    rng = np.random.default_rng(seed)
    Js = {b: rng.uniform(0.5, 1.5) for L in layers for b in L}
    ops = [("U", sla.expm(-1j * dt * hz * emb(Z, k, n))) for k in range(n)]
    for L in layers:
        busy = set()
        for b in L:
            ops.append(("U", sla.expm(-1j * dt * Js[b] * sum(emb2(P, *b, n) for P in (X, Y, Z)))))
            sc = 1.0 if gate_scale is None else gate_scale[b]
            for kind, r in gate_noise:
                for q in b:
                    ops.append(("K", kraus(kind, r * sc), q))
            busy |= set(b)
        for q in range(n):
            if q not in busy:
                for kind, r in idle_noise:
                    ops.append(("K", kraus(kind, r), q))
    if light_layer:
        ops += [("K", kraus("phi", gam), q) for q in range(n)]
    if qubit_zrot is not None:
        ops += [("K", kraus("zrot", qubit_zrot[q]), q) for q in range(n)]
    for kind, r in layer_noise:
        ops += [("K", kraus(kind, r), q) for q in range(n)]
    return ops


def residual(n, ops):
    T = [sum(emb(P, k, n) for k in range(n)) for P in (X, Y, Z)]
    B = np.array([b.reshape(-1) for b in T + [np.eye(2 ** n)]]).T
    res = 0.0
    for O in T:
        for op in reversed(ops):
            if op[0] == "U":
                O = op[1].conj().T @ O @ op[1]
            else:
                O = sum(emb(K, op[2], n).conj().T @ O @ emb(K, op[2], n) for K in op[1])
        c, *_ = np.linalg.lstsq(B, O.reshape(-1), rcond=None)
        res = max(res, np.linalg.norm(O.reshape(-1) - B @ c) / np.linalg.norm(O.reshape(-1)))
    return res


def start_states(n, start):
    if start == "alternate":
        return [np.array([1, 1]) / np.sqrt(2) if k % 2 == 0 else np.array([1, 1j]) / np.sqrt(2) for k in range(n)]
    if start == "zero":  # |+> and |-> on alternate sites: every sum of the start is zero
        return [np.array([1, 1]) / np.sqrt(2) if k % 2 == 0 else np.array([1, -1]) / np.sqrt(2) for k in range(n)]
    rs = np.random.default_rng(11)
    out = []
    for _ in range(n):
        th, ph = rs.uniform(0.3, np.pi - 0.3), rs.uniform(0, 2 * np.pi)
        out.append(np.array([np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)]))
    return out


def dynamics(n, ops, start):
    psi = reduce(np.kron, start_states(n, start))
    rho = np.outer(psi, psi.conj())
    XT = sum(emb(X, k, n) for k in range(n)); YT = sum(emb(Y, k, n) for k in range(n)); XT2 = XT @ XT
    X0, Y0 = np.real(np.trace(rho @ XT)), np.real(np.trace(rho @ YT))
    full = [op[1] if op[0] == "U" else [emb(K, op[2], n) for K in op[1]] for op in ops]
    kinds = [op[0] for op in ops]
    Ms, Vs = [], []
    for st in range(steps + 1):
        m = np.real(np.trace(rho @ XT)); Ms.append(m); Vs.append(np.real(np.trace(rho @ XT2)) - m * m)
        if st == steps:
            break
        for kd, A in zip(kinds, full):
            rho = A @ rho @ A.conj().T if kd == "U" else sum(K @ rho @ K.conj().T for K in A)
    return np.array(Ms), np.array(Vs), X0, Y0


def zscores(M, V, X0, Y0):
    t = dt * np.arange(steps + 1)
    sig = np.sqrt(np.maximum(V, 1e-300) / shots)
    law = lambda r, w: np.exp(-r * t) * (X0 * np.cos(w * t) - Y0 * np.sin(w * t))
    zprog = np.max(np.abs(M - law(2 * gam, 2 * hz))[1:] / sig[1:])
    f = lambda p: np.max(np.abs(M - law(*p))[1:] / sig[1:])
    grid = sorted(((f((r, w)), r, w) for r in np.arange(0.0, 3.0001, 0.05) for w in np.arange(-6.0, 8.0001, 0.05)))
    starts = [[r, w] for _, r, w in grid[:8]] + [[2 * gam, 2 * hz]]
    best = min((minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-6, "maxiter": 4000})
                for x0 in starts), key=lambda r: r.fun)
    return zprog, best.fun, best.x


if __name__ == "__main__":
    dev = [("phi", 0.01)]
    print("Part 1. Residual per step off span{X_tot, Y_tot, Z_tot, 1}; device dephasing 0.01 after each bond gate on its two qubits")
    rows = [("ring 4, one gate per layer, idle qubits noiseless", 4, one_per_layer(ring(4)), dev, []),
            ("ring 4, one gate per layer, idle noise = gate noise", 4, one_per_layer(ring(4)), dev, dev),
            ("ring 4, brickwork", 4, brick_even_ring(4), dev, []),
            ("ring 6, brickwork", 6, brick_even_ring(6), dev, []),
            ("ring 3, one gate per layer, idle qubits noiseless", 3, one_per_layer(ring(3)), dev, []),
            ("ring 3, one gate per layer, idle noise = gate noise", 3, one_per_layer(ring(3)), dev, dev),
            ("chain 4, brickwork, end qubits idle in layer 2, noiseless", 4, brick_chain(4), dev, []),
            ("chain 4, brickwork, idle noise half the gate noise", 4, brick_chain(4), dev, [("phi", 0.005)]),
            ("chain 4, brickwork, idle noise = gate noise", 4, brick_chain(4), dev, dev),
            ("chain 5, brickwork, idle qubits noiseless", 5, brick_chain(5), dev, []),
            ("chain 5, brickwork, idle noise = gate noise", 5, brick_chain(5), dev, dev),
            ("chain 4, brickwork, the end qubits' missing dose given in layer 1 after their gate", 4, None, None, None)]
    for name, n, L, gn, idn in rows:
        if L is None:  # layer 1: (0,1),(2,3) with a second dose on 0 and 3 right after their gate; layer 2: (1,2), no idle noise
            ops = step_ops(n, brick_chain(n), dev, [])
            ops2 = []
            for op in ops:
                ops2.append(op)
                if op[0] == "K" and op[2] in (0, 3) and not any(o[0] == "K" and o[2] == op[2] for o in ops2[:-1]):
                    ops2.append(("K", kraus("phi", 0.01), op[2]))
            print(f"  {name:60s} {residual(n, ops2):.1e}  (doses at the boundary: ends 2, middle 1)")
            continue
        print(f"  {name:60s} {residual(n, step_ops(n, L, gn, idn)):.1e}")
    for kind, r in [("t1", 0.01), ("zrot", -0.005), ("xrot", 0.005)]:
        print(f"  {kind} {r:+.3f} after each gate: ring 4 brickwork {residual(4, step_ops(4, brick_even_ring(4), [(kind, r)], [])):.1e}"
              f" | ring 6 brickwork {residual(6, step_ops(6, brick_even_ring(6), [(kind, r)], [])):.1e}"
              f" | chain 4 brickwork, idle noiseless {residual(4, step_ops(4, brick_chain(4), [(kind, r)], [])):.1e}"
              f" | ring 4 one gate per layer {residual(4, step_ops(4, one_per_layer(ring(4)), [(kind, r)], [])):.1e}")
    for n in (4, 6):
        print(f"  programmed light itself after each gate at gamma/2 (two gates per qubit and step), ring {n} brickwork, no light layer: "
              f"{residual(n, step_ops(n, brick_even_ring(n), [('phi', gam / 2)], [], light_layer=False)):.1e}")
    # a coherent rotation exp(-0.01 i Z Z) after each bond gate on its two qubits: noise on two qubits at once, outside the rule
    rng = np.random.default_rng(3)
    L = brick_even_ring(4)
    Js = {b: rng.uniform(0.5, 1.5) for l in L for b in l}
    opsz = [("U", sla.expm(-1j * dt * hz * emb(Z, k, 4))) for k in range(4)]
    for l in L:
        for b in l:
            opsz.append(("U", sla.expm(-1j * dt * Js[b] * sum(emb2(P, *b, 4) for P in (X, Y, Z)))))
            opsz.append(("U", sla.expm(-1j * 0.01 * emb2(Z, *b, 4))))
    opsz += [("K", kraus("phi", gam), q) for q in range(4)]
    print(f"  coherent rotation exp(-0.01 i ZZ) after each bond gate on its two qubits (two-qubit noise), ring 4 brickwork: {residual(4, opsz):.1e}")
    for n in (4, 6):
        L = brick_even_ring(n)
        sc = dict(zip([b for l in L for b in l], np.random.default_rng(7).uniform(0.5, 1.5, n)))
        print(f"  ring {n} brickwork, gate dephasing 0.01 times a factor 0.5 to 1.5 per gate (seed 7): "
              f"{residual(n, step_ops(n, L, dev, [], gate_scale=sc)):.1e}")

    print(f"\nPart 2. Dynamics, {steps} steps, {shots:.0e} shots: largest z against the programmed law | with rate and frequency freed")
    for start in ("alternate",):
        print(f"  start: {start}")
        for n in (4, 6):
            L = brick_even_ring(n)
            sc = dict(zip([b for l in L for b in l], np.random.default_rng(7).uniform(0.5, 1.5, n)))
            zr = np.random.default_rng(5).uniform(0.075, 0.13, n)
            cases = [("ring brickwork, gate dephasing 0.01, the same on every gate", step_ops(n, L, dev, [])),
                     ("ring brickwork, gate dephasing 0.05 times factors 0.5 to 1.5", step_ops(n, L, [("phi", 0.05)], [], gate_scale=sc)),
                     ("chain brickwork, gate dephasing 0.05, idle qubits noiseless", step_ops(n, brick_chain(n), [("phi", 0.05)], [])),
                     ("ring brickwork, a Z phase per qubit 0.075 to 0.13 per step", step_ops(n, L, [], [], qubit_zrot=zr))]
            for name, ops in cases:
                M, V, X0, Y0 = dynamics(n, ops, start)
                zp, zf, p = zscores(M, V, X0, Y0)
                print(f"    n={n} {name:62s} X0 {X0:+.2f} Y0 {Y0:+.2f} | {zp:7.2f} | {zf:5.2f} (rate {p[0]:.4f}, frequency {p[1]:.4f})")

    print("\nPart 3. Start |+> and |-> on alternate sites (n even), every sum zero: the law predicts sum X_j = 0 for every error that keeps")
    print("the form and adds no constant term (and for T1 alone); largest |<sum X_j>| over the shot noise, nothing fitted, and the share")
    print("of 20000 runs with unit noise added that cross the 95 % point of the largest of 60 values of noise alone")
    null95 = np.quantile(np.abs(np.random.default_rng(0).standard_normal((200000, steps))).max(1), 0.95)
    print(f"    95 % point {null95:.2f}")

    def share(zsig):
        return np.mean(np.abs(zsig + np.random.default_rng(1).standard_normal((20000, steps))).max(1) > null95)
    for n in (4, 6):
        L = brick_even_ring(n)
        sc = dict(zip([b for l in L for b in l], np.random.default_rng(7).uniform(0.5, 1.5, n)))
        zr = np.random.default_rng(5).uniform(0.075, 0.13, n)
        cases = [("no device noise", step_ops(n, L, [], [])),
                 ("T1 0.01 as one layer", step_ops(n, L, [], [], layer_noise=[("t1", 0.01)])),
                 ("Z rotation 0.10 per step as one layer", step_ops(n, L, [], [], layer_noise=[("zrot", 0.10)])),
                 ("X over-rotation 0.005 as one layer", step_ops(n, L, [], [], layer_noise=[("xrot", 0.005)])),
                 ("T1 0.01 and X over-rotation 0.005 as one layer", step_ops(n, L, [], [], layer_noise=[("t1", 0.01), ("xrot", 0.005)])),
                 ("ring brickwork, gate dephasing 0.01, the same on every gate", step_ops(n, L, dev, [])),
                 ("ring brickwork, gate dephasing 0.05 times factors 0.5 to 1.5", step_ops(n, L, [("phi", 0.05)], [], gate_scale=sc)),
                 ("chain brickwork, gate dephasing 0.05, idle qubits noiseless", step_ops(n, brick_chain(n), [("phi", 0.05)], [])),
                 ("ring brickwork, a Z phase per qubit 0.075 to 0.13 per step", step_ops(n, L, [], [], qubit_zrot=zr))]
        for name, ops in cases:
            M, V, X0, Y0 = dynamics(n, ops, "zero")
            sig = np.sqrt(np.maximum(V, 1e-300) / shots)
            zsig = M[1:] / sig[1:]
            print(f"    n={n} {name:62s} X0 {X0:+.2f} Y0 {Y0:+.2f} | max |M| {np.abs(M).max():.1e} | z {np.abs(zsig).max():6.2f} | crossing {share(zsig):.2f}")


    print("\nPart 4. Zero start, n = 4, five draws: the phase spread (seeds 5 to 9; its staggered part sum_k x_k phi_k, x_k the")
    print("start's signs) and the gate factors at 0.05 (seeds 7, 1, 2, 3, 4): largest z, crossing share")
    n = 4
    L = brick_even_ring(n)
    xs = np.array([1, -1] * (n // 2))
    for sd in (5, 6, 7, 8, 9):
        zr = np.random.default_rng(sd).uniform(0.075, 0.13, n)
        M, V, _, _ = dynamics(n, step_ops(n, L, [], [], qubit_zrot=zr), "zero")
        z = M[1:] / np.sqrt(V[1:] / shots)
        print(f"    phases seed {sd}: staggered part {xs @ zr:+.4f} | z {np.abs(z).max():5.2f} | crossing {share(z):.2f}")
    bl = [b for l in L for b in l]
    for sd in (7, 1, 2, 3, 4):
        sc = dict(zip(bl, np.random.default_rng(sd).uniform(0.5, 1.5, n)))
        M, V, _, _ = dynamics(n, step_ops(n, L, [("phi", 0.05)], [], gate_scale=sc), "zero")
        z = M[1:] / np.sqrt(V[1:] / shots)
        print(f"    gate factors seed {sd}: z {np.abs(z).max():5.2f} | crossing {share(z):.2f}")
    print("  under the layer rule, ring 4 brickwork: largest difference of mean and variance of sum X_j with the bond gates removed")
    for name, gn in [("dephasing 0.01 after each gate", [("phi", 0.01)]), ("T1 0.01 then X over-rotation 0.005 after each gate", [("t1", 0.01), ("xrot", 0.005)])]:
        ops = step_ops(n, L, gn, [])
        ops0 = [("U", np.eye(2 ** n)) if (op[0] == "U" and not np.allclose(op[1], np.diag(np.diag(op[1])))) else op for op in ops]
        for st in ("alternate", "zero"):
            M, V, _, _ = dynamics(n, ops, st)
            M0, V0, _, _ = dynamics(n, ops0, st)
            print(f"    {name:52s} start {st:9s}: mean {np.abs(M - M0).max():.1e}, variance {np.abs(V - V0).max():.1e}")
    print("  the phase spread of seed 5 from the zero start, n = 4, against other draws of the couplings and with its sign flipped:")
    zr = np.random.default_rng(5).uniform(0.075, 0.13, n)
    for cseed in (3, 1, 2, 4):
        for sgn in (1, -1):
            M, V, _, _ = dynamics(n, step_ops(n, L, [], [], qubit_zrot=sgn * zr, seed=cseed), "zero")
            z = M[1:] / np.sqrt(V[1:] / shots)
            print(f"    couplings seed {cseed}, phases {'+' if sgn > 0 else '-'}: z {np.abs(z).max():5.2f} | crossing {share(z):.2f}")
    print("  the start's signs against the doses of noise placed with brickwork ring gates (each gate joins a + and a - site):")
    for sd in (7, 1, 2, 3, 4):
        sc = dict(zip(bl, np.random.default_rng(sd).uniform(0.5, 1.5, n)))
        dose = np.zeros(n)
        for b in bl:
            dose[list(b)] += sc[b]
        print(f"    gate factors seed {sd}: sum_k x_k dose_k = {xs @ dose:+.1e}")
