using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The odd half of the trace (F174, <c>docs/proofs/PROOF_ODD_HALF_OF_THE_TRACE.md</c>): for H Hermitian and a jump
/// part 𝒥 = Σγ J·J† (rates γ > 0) with (i) Σγ J†J a multiple of 1, (ii) 𝒥 self-adjoint and (iii) Tr 𝒥 = 0,
/// Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} ≥ 0 at every t ≥ 0, so the first odd centred power sum p_k = Tr(L − μ)^k that is not zero
/// is positive. Read live and exactly over ℚ(i) on two qubits, the 16 × 16 generator built from the matrices: the first odd
/// p_k that is not zero, its order k and its sign, each gated. In the class, positive: Pauli strings (k = 3, 5, 7, 9),
/// traceless Hermitian involutions (P + Q)/√2 that are no string (k = 3, 5, 7), and loss with gain on one qubit at one rate,
/// no single jump of which has J†J ∝ 1, while the pair, X and Y dephasing at half the rate, meets all three. With one
/// premise broken, negative: Hermitian jumps with J² not a multiple of 1 (i), unitary jumps without their adjoints (ii), the
/// Hermitian involution diag(1, 1, 1, −1) with its trace (iii); and loss on one qubit with gain on another, (i) and (ii).
/// One more reading: p_k does not change under H ↦ −H for the Pauli-string setting whose first odd moment is at k = 5.
///
/// <para>Without the premises (the proof's §2 and §3): under cooling and heating, Tr 𝒥 = 0, p₃ splits by the number of jumps
/// as Tr L_K³ + 3·Tr(L_K²𝒥) + 3·Tr(L_K𝒥²) + Tr 𝒥³, L_K the generator without its jump term, built from H′ = H − iK′/2,
/// K′ = K − Tr K/d. <see cref="Splits"/> reads the four terms exactly and gates them: the term without a jump equal to
/// 3d·Tr(H²K′) − (d/4)·Tr K′³ and to F137's arrow term −3·2^(N−1)·Σ_l (γ↓_l − γ↑_l)·Tr(Z_l H²), the one-jump term equal
/// to F137's field term 12·4^(N−1)·Σ_l s_l·(h_{X,l}² + h_{Y,l}²), the terms with two and three jumps zero, and their sum p₃;
/// in the first setting p₃ is negative and carried by the history without a jump alone.</para>
///
/// <para>The settings are the first found, in a seeded search, of each class and order; the witness reads them, and the
/// proof covers every H. Typed home <see cref="OddHalfOfTheTraceClaim"/>.</para></summary>
public sealed class OddHalfOfTheTraceWitness : IInspectable
{
    /// <summary>One setting: the first odd centred power sum that is not zero, up to <see cref="KMax"/>, and the sign the
    /// theorem (or its counter-class) gives.</summary>
    public sealed record Reading(string Label, int K, BigRational Value, int ExpectedK, int ExpectedSign)
    {
        public bool Holds => K == ExpectedK && Value.Sign == ExpectedSign;
    }

    public const int KMax = 9;

    public IReadOnlyList<Reading> Readings { get; }

    /// <summary>p_k at H and at −H for one Pauli-string setting (k the first odd order that is not zero).</summary>
    public (BigRational AtH, BigRational AtMinusH) Reversal { get; }

    /// <summary>p₃ under cooling and heating, split by the number of jumps, beside the closed forms it is gated against.</summary>
    public sealed record Split(string Label, BigRational P3, BigRational NoJump, BigRational OneJump, BigRational TwoJumps,
        BigRational ThreeJumps, BigRational ClosedNoJump, BigRational Arrow, BigRational Field)
    {
        public bool Holds => NoJump == ClosedNoJump && NoJump == Arrow && OneJump == Field && TwoJumps.IsZero
                             && ThreeJumps.IsZero && P3 == NoJump + OneJump + TwoJumps + ThreeJumps;
    }

    public IReadOnlyList<Split> Splits { get; }

    public bool Holds => Readings.All(r => r.Holds) && Reversal.AtH == Reversal.AtMinusH && !Reversal.AtH.IsZero
                         && Splits.All(x => x.Holds) && Splits[0].P3.Sign < 0 && Splits[0].P3 == Splits[0].NoJump
                         && Splits.Any(x => !x.Field.IsZero);

    private const int Dim = 4, Ops = 16;

    private static readonly GaussianRational I = GaussianRational.I;

    public OddHalfOfTheTraceWitness()
    {
        var r = new List<Reading>();
        void Strings(string label, (string, int)[] h, (string, int)[] jumps, int k) =>
            r.Add(Read(label, h, jumps.Select(j => (Op(j.Item1), BigRational.One, (BigRational)j.Item2)).ToArray(), k, +1));
        Strings("in the class, Pauli strings: H = 2·IZ + XX, jump XX", new[] { ("IZ", 2), ("XX", 1) }, new[] { ("XX", 1) }, 3);
        Strings("in the class, Pauli strings: H = −XI − 2·XY + 2·XZ, jumps IY (rate 2), YZ", new[] { ("XI", -1), ("XY", -2), ("XZ", 2) }, new[] { ("IY", 2), ("YZ", 1) }, 5);
        Strings("in the class, Pauli strings: H = −2·YZ + 2·ZZ + 2·ZY, jumps YY (rate 2), XY", new[] { ("YZ", -2), ("ZZ", 2), ("ZY", 2) }, new[] { ("YY", 2), ("XY", 1) }, 7);
        Strings("in the class, Pauli strings: H = −2·XX − 2·XI + 2·YZ, jumps YY, YI (rate 2)", new[] { ("XX", -2), ("XI", -2), ("YZ", 2) }, new[] { ("YY", 1), ("YI", 2) }, 9);
        void Involution(string label, (string, int)[] h, string p, string q, int k) =>
            r.Add(Read(label, h, new[] { (Plus(Op(p), Op(q), GaussianRational.One), (BigRational)2, BigRational.One) }, k, +1));
        Involution("in the class, traceless Hermitian involution (YX + XX)/√2: H = 2·IY + XX", new[] { ("IY", 2), ("XX", 1) }, "YX", "XX", 3);
        Involution("in the class, traceless Hermitian involution (YX + XI)/√2: H = −IX + 2·XX − XZ", new[] { ("IX", -1), ("XX", 2), ("XZ", -1) }, "YX", "XI", 5);
        Involution("in the class, traceless Hermitian involution (XX + IZ)/√2: H = 2·XZ + XY − 2·IY", new[] { ("XZ", 2), ("XY", 1), ("IY", -2) }, "XX", "IZ", 7);
        var lower = Zeros(2, 2); lower[0, 1] = 1;           // σ⁻ = |0⟩⟨1|
        var raise = Zeros(2, 2); raise[1, 0] = 1;           // σ⁺ = |1⟩⟨0|
        r.Add(Read("in the class as a dissipator, loss and gain on qubit 0 at one rate (X and Y dephasing at half the rate): H = XI + 2·ZX",
            new[] { ("XI", 1), ("ZX", 2) },
            new[] { (Kron(lower, Op("I")), BigRational.One, BigRational.One), (Kron(raise, Op("I")), BigRational.One, BigRational.One) }, KLossGainSame, +1));
        r.Add(Read("premise (i) broken alone, Hermitian jumps with J² not a multiple of 1: H = IZ, jumps 2·IZ + 2·XI (rate 2), 2·IX − 2·XX",
            new[] { ("IZ", 1) },
            new[] { (Plus(Scale(Op("IZ"), 2), Scale(Op("XI"), 2), GaussianRational.One), BigRational.One, (BigRational)2),
                    (Plus(Scale(Op("IX"), 2), Scale(Op("XX"), -2), GaussianRational.One), BigRational.One, BigRational.One) }, 3, -1));
        r.Add(Read("premise (ii) broken alone, unitary jumps without their adjoints: H = −2·YY − 2·YX − 2·XZ, jumps (ZX + i·YZ)/√2 (rate 3), (ZX + i·XZ)/√2",
            new[] { ("YY", -2), ("YX", -2), ("XZ", -2) },
            new[] { (Plus(Op("ZX"), Op("YZ"), I), (BigRational)2, (BigRational)3),
                    (Plus(Op("ZX"), Op("XZ"), I), (BigRational)2, BigRational.One) }, 3, -1));
        var cz = Zeros(Dim, Dim); cz[0, 0] = 1; cz[1, 1] = 1; cz[2, 2] = 1; cz[3, 3] = -1;
        r.Add(Read("premise (iii) broken alone, the Hermitian involution diag(1, 1, 1, −1) with trace 2: H = 0",
            Array.Empty<(string, int)>(), new[] { (cz, BigRational.One, BigRational.One) }, 3, -1));
        r.Add(Read("premises (i) and (ii) broken, loss on qubit 0 and gain on qubit 1: H = IX + ZX",
            new[] { ("IX", 1), ("ZX", 1) },
            new[] { (Kron(lower, Op("I")), BigRational.One, BigRational.One), (Kron(Op("I"), raise), BigRational.One, BigRational.One) }, 3, -1));
        Readings = r;

        var hs = new[] { ("XI", -1), ("XY", -2), ("XZ", 2) };
        var js = new[] { (Op("IY"), BigRational.One, (BigRational)2), (Op("YZ"), BigRational.One, BigRational.One) };
        var at = FirstOdd(Generator(hs, js));
        var atMinus = Moment(Generator(hs.Select(t => (t.Item1, -t.Item2)).ToArray(), js), at.K);
        Reversal = (at.Value, atMinus);

        Splits = new[]
        {
            ReadSplit("cooling at rate 2 and heating at rate 1 on qubit 1: H = ZI + ZZ + XX + YY",
                new[] { ("ZI", 1), ("ZZ", 1), ("XX", 1), ("YY", 1) }, new BigRational[] { 0, 2 }, new BigRational[] { 0, 1 }),
            ReadSplit("cooling alone at rate 1 on qubit 0, cooling at rate 3 and heating at rate 2 on qubit 1: H = 2·XI − IY + ZI + 2·ZZ + XZ − YX",
                new[] { ("XI", 2), ("IY", -1), ("ZI", 1), ("ZZ", 2), ("XZ", 1), ("YX", -1) }, new BigRational[] { 1, 3 }, new BigRational[] { 0, 2 }),
        };
    }

    /// <summary>The four terms of p₃ by the number of jumps, for cooling at rates <paramref name="down"/> and heating at rates
    /// <paramref name="up"/> on the two qubits (σ⁻ = |0⟩⟨1|, the excited state |1⟩), beside the closed forms.</summary>
    private static Split ReadSplit(string label, (string, int)[] h, BigRational[] down, BigRational[] up)
    {
        var lower = Zeros(2, 2); lower[0, 1] = 1;
        var raise = Zeros(2, 2); raise[1, 0] = 1;
        GaussianRational[,] At(GaussianRational[,] m, int l) => l == 0 ? Kron(m, Op("I")) : Kron(Op("I"), m);
        var jumps = new List<(GaussianRational[,] J, BigRational S, BigRational G)>();
        for (int l = 0; l < 2; l++)
        {
            if (!down[l].IsZero) jumps.Add((At(lower, l), BigRational.One, down[l]));
            if (!up[l].IsZero) jumps.Add((At(raise, l), BigRational.One, up[l]));
        }
        var js = jumps.ToArray();
        var M = Centred(Generator(h, js));
        var J = JumpPart(js);
        if (!TraceOf(J, Ops).IsZero) throw new InvalidOperationException("the split below needs Tr 𝒥 = 0");
        var LK = Plus(M, J, -1);                                       // L − μ = L_K + 𝒥 with c = 0
        var LK2 = Mul(LK, LK);
        BigRational t0 = Trace(Mul(LK2, LK)), t1 = 3 * Trace(Mul(LK2, J)), t2 = 3 * Trace(Mul(Mul(LK, J), J)), t3 = Trace(Mul(Mul(J, J), J));
        var p3 = Trace(Mul(Mul(M, M), M));

        var H = Zeros(Dim, Dim);
        foreach (var (str, c) in h) H = Plus(H, Op(str), c);
        var K = Zeros(Dim, Dim);
        foreach (var (j, sc, g) in js) K = PlusScaled(K, Mul(Dagger(j), j), g / sc);
        var kMean = TraceOf(K, Dim) / Dim;
        var Kp = (GaussianRational[,])K.Clone();
        for (int i = 0; i < Dim; i++) Kp[i, i] = Kp[i, i] - kMean;
        var H2 = Mul(H, H);
        var closed = 3 * Dim * TraceOf(Mul(H2, Kp), Dim) - (BigRational)Dim / 4 * TraceOf(Mul(Mul(Kp, Kp), Kp), Dim);
        BigRational arrow = BigRational.Zero, field = BigRational.Zero;
        var zs = new[] { "ZI", "IZ" }; var xs = new[] { "XI", "IX" }; var ys = new[] { "YI", "IY" };
        for (int l = 0; l < 2; l++)
        {
            arrow += -3 * 2 * (down[l] - up[l]) * TraceOf(Mul(Op(zs[l]), H2), Dim);
            BigRational hx = h.Where(t => t.Item1 == xs[l]).Sum(t => t.Item2), hy = h.Where(t => t.Item1 == ys[l]).Sum(t => t.Item2);
            field += 12 * 4 * (down[l] + up[l]) / 2 * (hx * hx + hy * hy);
        }
        return new Split(label, p3, t0, t1, t2, t3, closed, arrow, field);
    }

    private static GaussianRational[,] JumpPart((GaussianRational[,] J, BigRational S, BigRational G)[] jumps)
    {
        var m = Zeros(Ops, Ops);
        foreach (var (j, s, g) in jumps)
        {
            var jc = Zeros(Dim, Dim);
            for (int a = 0; a < Dim; a++) for (int b = 0; b < Dim; b++) jc[a, b] = Conj(j[a, b]);
            m = PlusScaled(m, Kron(j, jc), g / s);
        }
        return m;
    }

    private static GaussianRational[,] Dagger(GaussianRational[,] a)
    {
        int n = a.GetLength(0); var t = Zeros(n, n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t[j, i] = Conj(a[i, j]);
        return t;
    }

    private static GaussianRational[,] PlusScaled(GaussianRational[,] a, GaussianRational[,] b, BigRational c)
    {
        int n = a.GetLength(0); var m = Zeros(n, n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i, j] = a[i, j] + (GaussianRational)c * b[i, j];
        return m;
    }

    private static BigRational TraceOf(GaussianRational[,] a, int n)
    {
        var t = GaussianRational.Zero; for (int i = 0; i < n; i++) t += a[i, i];
        if (!t.Im.IsZero) throw new InvalidOperationException("a trace that should be real came out not real");
        return t.Re;
    }

    // ===== matrices over ℚ(i) =====

    private static GaussianRational[,] Op(string s)
    {
        var m = Zeros(1, 1); m[0, 0] = 1;
        foreach (char c in s)
        {
            var l = Zeros(2, 2);
            switch (c)
            {
                case 'I': l[0, 0] = 1; l[1, 1] = 1; break;
                case 'X': l[0, 1] = 1; l[1, 0] = 1; break;
                case 'Y': l[0, 1] = -I; l[1, 0] = I; break;
                case 'Z': l[0, 0] = 1; l[1, 1] = -1; break;
            }
            m = Kron(m, l);
        }
        return m;
    }

    private static GaussianRational[,] Kron(GaussianRational[,] a, GaussianRational[,] b)
    {
        int ra = a.GetLength(0), ca = a.GetLength(1), rb = b.GetLength(0), cb = b.GetLength(1);
        var m = Zeros(ra * rb, ca * cb);
        for (int i = 0; i < ra; i++) for (int j = 0; j < ca; j++) for (int k = 0; k < rb; k++) for (int l = 0; l < cb; l++)
            m[i * rb + k, j * cb + l] = a[i, j] * b[k, l];
        return m;
    }

    private static GaussianRational[,] Plus(GaussianRational[,] a, GaussianRational[,] b, GaussianRational c)
    {
        int n = a.GetLength(0); var m = Zeros(n, n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i, j] = Z(a[i, j]) + c * Z(b[i, j]);
        return m;
    }

    private static GaussianRational[,] Scale(GaussianRational[,] a, int c)
    {
        int n = a.GetLength(0); var m = Zeros(n, n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i, j] = c * Z(a[i, j]);
        return m;
    }

    private static GaussianRational Z(GaussianRational x) => x;

    private static GaussianRational[,] Zeros(int n, int m)
    {
        var a = new GaussianRational[n, m];
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) a[i, j] = GaussianRational.Zero;
        return a;
    }

    private static GaussianRational Conj(GaussianRational x) => new(x.Re, -x.Im);

    private static GaussianRational[,] Mul(GaussianRational[,] a, GaussianRational[,] b)
    {
        int n = a.GetLength(0), m = b.GetLength(1), p = a.GetLength(1);
        var c = Zeros(n, m);
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++)
        {
            var s = GaussianRational.Zero;
            for (int k = 0; k < p; k++) { var x = Z(a[i, k]); if (!x.IsZero) s += x * Z(b[k, j]); }
            c[i, j] = s;
        }
        return c;
    }

    /// <summary>L on vec(ρ), row-major: −i(H⊗1 − 1⊗Hᵀ) + Σ g·(J⊗J̄ − ½(J†J⊗1 + 1⊗(J†J)ᵀ)), the jump J = J′/√s given as
    /// (J′, s, g), so that J⊗J̄ = J′⊗J̄′/s and J†J = J′†J′/s stay in ℚ(i).</summary>
    private static GaussianRational[,] Generator((string, int)[] h, (GaussianRational[,] J, BigRational S, BigRational G)[] jumps)
    {
        var H = Zeros(Dim, Dim);
        for (int i = 0; i < Dim; i++) for (int j = 0; j < Dim; j++) H[i, j] = GaussianRational.Zero;
        foreach (var (s, c) in h) H = Plus(H, Op(s), c);
        var one = Op("II");
        var ht = Transpose(H);
        var L = Plus(Kron(H, one), Kron(one, ht), -1);
        for (int i = 0; i < Ops; i++) for (int j = 0; j < Ops; j++) L[i, j] = -I * L[i, j];
        foreach (var (j, s, g) in jumps)
        {
            var jc = Zeros(Dim, Dim); var jd = Zeros(Dim, Dim);
            for (int a = 0; a < Dim; a++) for (int b = 0; b < Dim; b++) { jc[a, b] = Conj(Z(j[a, b])); jd[b, a] = Conj(Z(j[a, b])); }
            var jdj = Mul(jd, j);
            var k1 = Kron(j, jc); var k2 = Kron(jdj, one); var k3 = Kron(one, Transpose(jdj));
            GaussianRational f = g / s, half = g / s / 2;
            for (int a = 0; a < Ops; a++) for (int b = 0; b < Ops; b++)
                L[a, b] = L[a, b] + f * k1[a, b] - half * (k2[a, b] + k3[a, b]);
        }
        return L;
    }

    private static GaussianRational[,] Transpose(GaussianRational[,] a)
    {
        int n = a.GetLength(0); var t = Zeros(n, n);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) t[j, i] = Z(a[i, j]);
        return t;
    }

    private static GaussianRational[,] Centred(GaussianRational[,] L)
    {
        var tr = GaussianRational.Zero; for (int i = 0; i < Ops; i++) tr += L[i, i];
        var mu = tr / Ops;
        var m = (GaussianRational[,])L.Clone();
        for (int i = 0; i < Ops; i++) m[i, i] = m[i, i] - mu;
        return m;
    }

    private static BigRational Trace(GaussianRational[,] a)
    {
        var t = GaussianRational.Zero; for (int i = 0; i < Ops; i++) t += a[i, i];
        if (!t.Im.IsZero) throw new InvalidOperationException("a power sum of the spectrum came out not real");
        return t.Re;
    }

    private static (int K, BigRational Value) FirstOdd(GaussianRational[,] L)
    {
        var m = Centred(L); var p = m;
        for (int k = 2; k <= KMax; k++)
        {
            p = Mul(p, m);
            if (k % 2 == 1) { var v = Trace(p); if (!v.IsZero) return (k, v); }
        }
        return (0, BigRational.Zero);
    }

    private static BigRational Moment(GaussianRational[,] L, int k)
    {
        var m = Centred(L); var p = m;
        for (int e = 2; e <= k; e++) p = Mul(p, m);
        return Trace(p);
    }

    private static Reading Read(string label, (string, int)[] h, (GaussianRational[,] J, BigRational S, BigRational G)[] jumps, int k, int sign)
    {
        var (kr, v) = FirstOdd(Generator(h, jumps));
        return new Reading(label, kr, v, k, sign);
    }

    /// <summary>The order of the first odd power sum for loss and gain on one qubit at one rate.</summary>
    private const int KLossGainSame = 3;

    // ===== IInspectable =====

    public string DisplayName => "OddHalfOfTheTraceWitness (F174: the first odd centred power sum is positive where Σγ J†J ∝ 1, the jump part is self-adjoint and traceless)";

    public string Summary =>
        $"{(Holds ? "every reading as the theorem and its counter-classes say" : "NOT as stated")}: " +
        string.Join("; ", Readings.Select(r => $"{r.Label}: p_{r.K} = {r.Value} (expected order {r.ExpectedK}, sign {(r.ExpectedSign > 0 ? "+" : "−")}){(r.Holds ? "" : " NOT AS STATED")}")) +
        $"; p_k at H and at −H: {Reversal.AtH}, {Reversal.AtMinusH}" +
        "; p₃ under cooling and heating by the number of jumps (0, 1, 2, 3 jumps; F137's arrow and field terms): " +
        string.Join("; ", Splits.Select(x => $"{x.Label}: p₃ = {x.P3} = {x.NoJump} + {x.OneJump} + {x.TwoJumps} + {x.ThreeJumps}, arrow {x.Arrow}, field {x.Field}{(x.Holds ? "" : " NOT AS STATED")}")) + ".";

    public IEnumerable<IInspectable> Children => Array.Empty<IInspectable>();

    public InspectablePayload Payload => InspectablePayload.Empty;
}
