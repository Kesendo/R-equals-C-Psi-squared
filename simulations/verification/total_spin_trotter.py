"""The total-spin check on a Trotter circuit: n spin-3/2 nuclei, exact relaxation channel per nucleus, device noise
per qubit; deviation of the sum from its prediction in units of the shot noise, n = 1..4 (longitudinal) and
n = 1..3 (transverse); then the qubit Heisenberg chain itself under programmed Z light, n = 1..6.
Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/total_spin_trotter.py [--shots 1e4] [--nmax 4] [--vmax 3] [--qmax 6]
"""
import argparse
import numpy as np
from scipy.optimize import minimize_scalar
from total_spin_model import run, run_vector, rate_Iz


def free_rate_z(M, sig, shape, t):
    """Largest z when the rate is fitted freely instead of programmed: what a fit with a free rate would see."""
    f = lambda r: np.max(np.abs(M - shape * np.exp(-r * t))[1:] / sig[1:])
    res = minimize_scalar(f, bounds=(0.2, 2.0), method="bounded")
    return res.x, res.fun


def vector_main(nmax, shots, steps=60, dt=0.05, omega=2.0):
    u = 1 / 12
    J = (u, u, u)
    r, _ = rate_Iz(J)
    t = dt * np.arange(steps + 1)
    cases = [("model only", {}), ("device T1 0.01", {"dev_t1": 0.01}), ("device dephasing 0.01", {"dev_phi": 0.01}),
             ("device bit flip 0.01", {"dev_flip": 0.01}), ("couplings 10% off", {"c_scale": 1.1}),
             ("nucleus 0 offset +0.05", {"shift_err": 0.05}), ("nucleus 0 splitting 0.05", {"q_err": 0.05}),
             ("control: off the line J0 = J2, J = (1,1,0.6)", {"J": (u, u, 0.6 * u)}),
             ("Z rotation -0.005 rad per qubit and step, every qubit", {"zrot": -0.005})]
    for name, kw in cases:
        Jc = kw.pop("J", J)
        print(f"\n[vector] {name}:")
        for n in range(1, nmax + 1):
            M, V = run_vector(n, Jc, steps, dt, omega=omega, **kw)
            pred = 1.5 * n * np.cos(omega * t) * np.exp(-r * t)
            dev = M - pred
            sig = np.sqrt(np.maximum(V, 1e-300) / shots)
            z = np.abs(dev[1:]) / sig[1:]
            rf, zf = free_rate_z(M, sig, 1.5 * n * np.cos(omega * t), t)
            print(f"  n={n}: max|M - pred| = {np.abs(dev).max():.3e}, per nucleus {np.abs(dev).max()/n:.3e}, "
                  f"max z at {shots:.0e} shots = {z.max():.2f}; free rate {rf:.3f}: max z {zf:.2f}")


def qubit_main(nmax, shots, steps=60, dt=0.05, gamma=0.5, h=0.7, start="plus"):
    """The qubit Heisenberg chain itself: programmed Z light gamma on every site, a uniform field h along z, random
    isotropic bonds; read sum_j X_j and its shot noise; prediction e^(-2 gamma t) (X0 cos 2ht - Y0 sin 2ht), X0, Y0 the
    start's sums. Starts: "plus" |+>^n, "alternate" |+> and |+i> in turn, "moving" each site along its own random
    direction (seed 11, the first n - 1 directions kept as n grows)."""
    import scipy.linalg as sla
    from total_spin_model import apply_local
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0, -1.0]).astype(complex)
    I2 = np.eye(2)

    def kr(kind, rate):
        if kind == "t1":
            p_ = 1 - np.exp(-rate * dt)
            return [np.array([[1, 0], [0, np.sqrt(1 - p_)]]), np.array([[0, np.sqrt(p_)], [0, 0]])]
        if kind in ("phi", "flip"):
            p_ = (1 - np.exp(-2 * rate * dt)) / 2
            return [np.sqrt(1 - p_) * I2, np.sqrt(p_) * (Z if kind == "phi" else X)]
        if kind == "zrot":
            return [np.diag([np.exp(-0.5j * rate), np.exp(0.5j * rate)])]
        c_, s_ = np.cos(rate / 2), np.sin(rate / 2)
        return [np.array([[c_, -1j * s_], [-1j * s_, c_]])]
    t = dt * np.arange(steps + 1)
    model = kr("phi", gamma)
    cases = [("model only", {}), ("device T1 0.01", {"dev": ("t1", 0.01)}), ("device dephasing 0.01", {"dev": ("phi", 0.01)}),
             ("device dephasing 0.01, couplings off", {"dev": ("phi", 0.01), "cscale": 0.0}),
             ("device X flips 0.01", {"dev": ("flip", 0.01)}), ("device Z rotation -0.005 per step", {"dev": ("zrot", -0.005)}),
             ("device X over-rotation 0.005 per step", {"dev": ("xrot", 0.005)}),
             ("device dephasing 0.05 on qubit 0 only", {"dev": ("phi", 0.05), "only0": True}),
             ("couplings 10% off", {"cscale": 1.1}), ("stray ZZ 0.05 on every bond", {"zz": 0.05})]
    null = np.abs(np.random.default_rng(0).standard_normal((200000, steps))).max(1)
    null95 = np.quantile(null, 0.95)
    print("\n[qubit chain] programmed Z light, start " + {"plus": "|+>^n", "alternate": "|+>, |+i> in turn"}.get(start, "each site along its own direction") + ", read sum X_j")
    print(f"  largest of {steps} values of pure noise: median {np.median(null):.2f}, 95 % point {null95:.2f}")
    for name, kw in cases:
        print(f"\n[qubit chain, start {start}] {name}:")
        for n in range(1, nmax + 1):
            def site(P, k):
                out = np.array([[1.0]])
                for j in range(n):
                    out = np.kron(out, P if j == k else I2)
                return out
            rh = np.random.default_rng(0)
            Js = rh.uniform(0.5, 1.5, max(n - 1, 0))
            gates = [sla.expm(-1j * dt * h * site(Z, k)) for k in range(n)]
            for k in range(n - 1):
                Hb = kw.get("cscale", 1.0) * Js[k] * sum(site(P, k) @ site(P, k + 1) for P in (X, Y, Z))
                Hb = Hb + kw.get("zz", 0.0) * site(Z, k) @ site(Z, k + 1)
                gates.append(sla.expm(-1j * dt * Hb))
            dev = kr(*kw["dev"]) if "dev" in kw else None
            devsites = [0] if kw.get("only0") else range(n)
            if start == "plus":
                states = [np.ones(2) / np.sqrt(2)] * n
            elif start == "alternate":  # |+> and |+i> in turn: the coupling moves it, and the sum grows with n
                states = [np.array([1, 1]) / np.sqrt(2) if k % 2 == 0 else np.array([1, 1j]) / np.sqrt(2) for k in range(n)]
            else:  # each site along its own direction: not an identical product, so the coupling moves it
                rs = np.random.default_rng(11)
                states = []
                for _ in range(n):
                    th, ph_ = rs.uniform(0.3, np.pi - 0.3), rs.uniform(0, 2 * np.pi)
                    states.append(np.array([np.cos(th / 2), np.exp(1j * ph_) * np.sin(th / 2)]))
            psi = states[0]
            for st_ in states[1:]:
                psi = np.kron(psi, st_)
            rho = np.outer(psi, psi.conj())
            XT = sum(site(X, k) for k in range(n))
            YT = sum(site(Y, k) for k in range(n))
            X0, Y0 = np.real(np.trace(rho @ XT)), np.real(np.trace(rho @ YT))
            xk0 = [np.real(np.trace(rho @ site(X, k))) for k in range(n)]
            yk0 = [np.real(np.trace(rho @ site(Y, k))) for k in range(n)]
            Xks = [site(X, k) for k in range(n)]
            per_site = []
            XT2 = XT @ XT
            Ms, Vs = [], []
            for st in range(steps + 1):
                m_ = np.real(np.trace(rho @ XT))
                Ms.append(m_); Vs.append(np.real(np.trace(rho @ XT2)) - m_ ** 2)
                per_site.append([np.real(np.trace(rho @ Xk)) for Xk in Xks])
                if st == steps:
                    break
                for G in gates:
                    rho = G @ rho @ G.conj().T
                for k in range(n):
                    rho = apply_local(rho, model, k, [2] * n)
                if dev is not None:
                    for k in devsites:
                        rho = apply_local(rho, dev, k, [2] * n)
            M, V = np.array(Ms), np.array(Vs)
            shape = X0 * np.cos(2 * h * t) - Y0 * np.sin(2 * h * t)
            pred = shape * np.exp(-2 * gamma * t)
            if start != "plus" and not kw and n > 1:
                ps = np.array(per_site)
                free = np.array([(xk0[k] * np.cos(2 * h * t) - yk0[k] * np.sin(2 * h * t)) * np.exp(-2 * gamma * t)
                                 for k in range(n)]).T
                print(f"  n={n}: single sites leave their own law by up to {np.abs(ps - free).max():.3f} (the coupling moves them)")
            sig = np.sqrt(np.maximum(V, 1e-300) / shots)
            zsig = (M - pred)[1:] / sig[1:]
            z = np.abs(zsig)
            rf, zf = free_rate_z(M, sig, shape, t)
            noisy = np.abs(zsig + np.random.default_rng(1).standard_normal((20000, steps))).max(1)
            print(f"  n={n}: max|M - pred| = {np.abs(M - pred).max():.3e}, per site {np.abs(M - pred).max()/n:.3e}, "
                  f"max z at {shots:.0e} shots = {z.max():.2f}; free rate {rf:.3f}: max z {zf:.2f}; "
                  f"runs with shot noise crossing {null95:.2f}: {np.mean(noisy > null95):.2f}")


def longitudinal_main(a):

    rng = np.random.default_rng(1)
    print("adjoint on Iz: rate, residual off Iz")
    for J in [(1, 1, 1), (2.0, 1, 1), (1, 1, 0.6)]:
        r, res = rate_Iz(J)
        print(f"  J={J}: rate {r:.12f}, residual {res:.2e}")
    u = 1 / 12  # units: the programmed I_z rate is 1
    J = (u, u, u)
    r, _ = rate_Iz(J)
    print("programmed rate", r)
    t = a.dt * np.arange(a.steps + 1)
    cases = [("model only", {}), ("model, J0=2 (J1=J2)", {"J": (2 * u, u, u)}),
             ("control: J1 != J2 (1,1,0.6)", {"J": (u, u, 0.6 * u)}),
             ("device T1 0.01", {"dev_t1": 0.01}), ("device dephasing 0.01", {"dev_phi": 0.01}), ("device bit flip 0.01", {"dev_flip": 0.01}),
             ("coupling 10% off", {"d_scale": 1.1}), ("Ising crosstalk 0.05", {"ising_err": 0.05}),
             ("X over-rotation 0.005 rad/qubit/step", {"x_err": 0.005})]
    for name, kw in cases:
        Jc = kw.pop("J", J)
        print(f"\n{name}:")
        for n in range(1, a.nmax + 1):
            M, V = run(n, Jc, a.steps, a.dt, rng, **kw)
            pred = M[0] * np.exp(-r * t)
            dev = M - pred
            sig = np.sqrt(np.maximum(V, 1e-300) / a.shots)
            z = np.abs(dev[1:]) / sig[1:]
            rf, zf = free_rate_z(M, sig, M[0], t)
            print(f"  n={n}: max|M - pred| = {np.abs(dev).max():.3e}, per nucleus {np.abs(dev).max()/n:.3e}, "
                  f"max z at {a.shots:.0e} shots = {z.max():.2f}; free rate {rf:.3f}: max z {zf:.2f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots", type=float, default=1e4)
    ap.add_argument("--steps", type=int, default=60)
    ap.add_argument("--dt", type=float, default=0.05)
    ap.add_argument("--nmax", type=int, default=4)
    ap.add_argument("--vmax", type=int, default=3)
    ap.add_argument("--qmax", type=int, default=6)
    a = ap.parse_args()
    longitudinal_main(a)
    vector_main(a.vmax, a.shots, steps=a.steps, dt=a.dt)
    qubit_main(a.qmax, a.shots, steps=a.steps, dt=a.dt)
    qubit_main(a.qmax, a.shots, steps=a.steps, dt=a.dt, start="alternate")
    qubit_main(a.qmax, a.shots, steps=a.steps, dt=a.dt, start="moving")
