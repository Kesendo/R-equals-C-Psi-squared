using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using Model = RCPsiSquared.Diagnostics.Foundation.SodiumTopOrdersWitness.Model;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The odd centred moments p_k = Tr(L − μ)^k, μ = Tr L / dim, as sums over closed walks, live
/// (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>, the section on the odd moments). A pairing of the whole spectrum has the mean
/// as its only possible centre and makes every odd p_k vanish, so the first odd p_k that does not vanish is where the
/// mirror is seen to break, the t^k term of the trace of the centred propagator.
///
/// <para>The third moment for Hermitian Pauli-string jumps P_j at rates γ_j and H = Σ_α h_α·P_α: p₃ = 6M·[Σ γ_i·γ_j·γ_l over
/// unordered triples of distinct jump strings with P_i·P_j·P_l ∝ 1 + Σ_α h_α²·γ(P_α)], M = 4^N, γ(P) the summed rate of the
/// jumps equal to P. Read exactly on four settings of two and three qubits, jumps on several sites among them, one with a
/// jump string given twice, one with the triple XII, YII, ZII, one where the formula gives zero.</para>
///
/// <para>On the sodium pair, exactly over ℚ(i) through <see cref="SodiumTopOrdersWitness.Build"/> and
/// <see cref="SodiumTurnMirrorWitness"/>'s moment routine: p₃ = 9·16ⁿ·Σ_k J₀,k·q_k² under the full coupling at drawn points,
/// zero at J₀ = 0; J₂ alone on one nucleus, J₁ alone on the other, b ≠ 0 and J₀ = 0: p₃ = p₅ = 0 and
/// p₇ = 7838208·b⁴·J₂·J₁², with no splitting, Ising coupling or offset in it; both rates on both nuclei at J₀ = 0:
/// p₃ = p₅ = 0. At J₀ = 0, p₇ = κ₂·b² + κ₄·b⁴ exactly (even in b, zero at b = 0, no b⁶), both parts read from p₇ at b and 2b
/// and checked at 3b in every setting, at one drawn point of the rates with J₁ on both nuclei: with J₂ on nucleus 1 alone and no
/// diagonal term κ₂ = 0 and κ₄ = 7838208·J₂,1·J₁,0²; a splitting on nucleus 1 alone keeps κ₂ = 0, one on nucleus 0 alone, or J₂ on
/// both nuclei with no diagonal term, makes it non-zero.</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumMomentWordsWitness : IInspectable
{
    /// <summary>One reading: a value read exactly beside what the count says (null: not zero).</summary>
    public sealed record Reading(string Label, GaussianRational Read, GaussianRational? Expected)
    {
        public bool Holds => Expected is { } e ? Read == e : !Read.IsZero;
    }

    public SodiumMomentWordsWitness()
    {
        StringReadings = new[]
        {
            ReadString("two qubits: jumps ZZ, XI, IY; H with ZZ and XI among its strings", 2,
                new[] { ("ZZ", (BigRational)2), ("XI", (BigRational)3), ("IY", (BigRational)1) },
                new[] { ("ZZ", new BigRational(1, 2)), ("XX", (BigRational)2), ("ZI", (BigRational)(-1)), ("XI", new BigRational(3, 2)), ("YZ", new BigRational(5, 3)) }),
            ReadString("three qubits: jumps XII, YII, ZII (a triple), IZZ, ZXY; H with ZII and IZZ among its strings", 3,
                new[] { ("XII", (BigRational)1), ("YII", (BigRational)2), ("ZII", (BigRational)3), ("IZZ", (BigRational)2), ("ZXY", (BigRational)1) },
                new[] { ("IZZ", new BigRational(3, 2)), ("XXI", (BigRational)1), ("ZII", (BigRational)(-2)), ("YZX", new BigRational(1, 2)), ("IIX", (BigRational)4) }),
            ReadString("two qubits: the jump XZ given twice, ZY, and XY; H with XZ among its strings (jumps on one string merged)", 2,
                new[] { ("XZ", (BigRational)2), ("XZ", (BigRational)3), ("ZY", (BigRational)1), ("XY", (BigRational)4) },
                new[] { ("XZ", new BigRational(2, 3)), ("ZZ", (BigRational)1), ("YX", new BigRational(-1, 2)) }),
            ReadString("three qubits: jumps IZZ, XXI; no string of H a jump (the formula gives zero)", 3,
                new[] { ("IZZ", (BigRational)1), ("XXI", (BigRational)2) },
                new[] { ("XYZ", (BigRational)1), ("ZIZ", (BigRational)2), ("XIX", new BigRational(1, 3)) }),
        };

        var list = new List<Reading>();
        var d = new DeterministicRationals(20261214);
        var bond = new[] { (0, 1) };
        for (int point = 0; point < 2; point++)
        {
            var m = Drawn(d);
            var p = SodiumTurnMirrorWitness.ReadMoments("", m);
            var expected = (BigRational)9 * 256 * (m.Rates[0].J0 * m.Q[0] * m.Q[0] + m.Rates[1].J0 * m.Q[1] * m.Q[1]);
            list.Add(new Reading($"pair, full coupling, point {point + 1}: p₃ against 9·16ⁿ·Σ_k J₀,k·q_k²", p.P3, expected));
        }
        {
            var m = Drawn(d);
            m = m with { Rates = m.Rates.Select(r => (0L, r.J1, r.J2)).ToArray() };
            list.Add(new Reading("pair, full coupling, J₀ = 0: p₃", SodiumTurnMirrorWitness.ReadMoments("", m).P3, GaussianRational.Zero));
        }
        for (int point = 0; point < 2; point++)
        {
            var m = Drawn(d);
            long j2 = m.Rates[0].J2, j1 = m.Rates[1].J1;
            m = m with { Rates = new[] { (0L, 0L, j2), (0L, j1, 0L) } };
            var p = SodiumTurnMirrorWitness.ReadMoments("", m);
            var b = m.B[0];
            list.Add(new Reading($"pair, J₂ alone on nucleus 0, J₁ alone on nucleus 1, J₀ = 0, point {point + 1}: p₃", p.P3, GaussianRational.Zero));
            list.Add(new Reading($"pair, J₂ alone on nucleus 0, J₁ alone on nucleus 1, J₀ = 0, point {point + 1}: p₅", p.P5, GaussianRational.Zero));
            list.Add(new Reading($"pair, J₂ alone on nucleus 0, J₁ alone on nucleus 1, J₀ = 0, point {point + 1}: p₇ against 7838208·b⁴·J₂·J₁²",
                p.P7, (BigRational)7838208 * b * b * b * b * j2 * j1 * j1));
        }
        {
            var m = Drawn(d);
            m = m with { Rates = m.Rates.Select(r => (0L, r.J1, r.J2)).ToArray() };
            var p = SodiumTurnMirrorWitness.ReadMoments("", m);
            list.Add(new Reading("pair, both rates on both nuclei, J₀ = 0: p₃", p.P3, GaussianRational.Zero));
            list.Add(new Reading("pair, both rates on both nuclei, J₀ = 0: p₅", p.P5, GaussianRational.Zero));
        }
        {
            // the b² part κ₂ of p₇ with both J₁ rates on, read from p₇ at b and 2b
            var m = Drawn(d);
            long j10 = m.Rates[0].J1, j11 = m.Rates[1].J1, j20 = m.Rates[0].J2, j21 = m.Rates[1].J2;
            var zero = new BigRational[] { 0, 0 };
            var bare = m with { Q = zero, Omega = zero, A = new BigRational[] { 0 } };
            var oneJ2 = bare with { Rates = new[] { (0L, j10, 0L), (0L, j11, j21) } };
            var (c2, c4, miss) = BParts(oneJ2);
            list.Add(new Reading("pair, J₁ on both nuclei, J₂ on nucleus 1 alone, no splitting, Ising term or offset: p₇ at 3b against κ₂·9b² + κ₄·81b⁴ from b and 2b (difference)", miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₁ on both nuclei, J₂ on nucleus 1 alone, no splitting, Ising term or offset: the b² part κ₂ of p₇", c2, GaussianRational.Zero));
            list.Add(new Reading("the same: the b⁴ part κ₄ of p₇ against 7838208·J₂,1·J₁,0², the word of J₂ alone on one nucleus and J₁ alone on the other",
                c4, (BigRational)7838208 * j21 * j10 * j10));
            var bothJ2 = BParts(bare with { Rates = new[] { (0L, j10, j20), (0L, j11, j21) } });
            list.Add(new Reading("pair, both rates on both nuclei, no splitting, Ising term or offset: p₇ at 3b against κ₂, κ₄ (difference)", bothJ2.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, both rates on both nuclei, no splitting, Ising term or offset: the b² part κ₂ of p₇ (not zero)", bothJ2.C2, null));
            var q0 = BParts(oneJ2 with { Q = new[] { m.Q[0], BigRational.Zero } });
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, a splitting on nucleus 0 alone: p₇ at 3b against κ₂, κ₄ (difference)", q0.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, a splitting on nucleus 0 alone: the b² part κ₂ of p₇ (not zero)", q0.C2, null));
            var q1 = BParts(oneJ2 with { Q = new[] { BigRational.Zero, m.Q[1] } });
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, a splitting on nucleus 1 alone: p₇ at 3b against κ₂, κ₄ (difference)", q1.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, a splitting on nucleus 1 alone: the b² part κ₂ of p₇", q1.C2, GaussianRational.Zero));
        }
        ChainReadings = list;
    }

    public IReadOnlyList<Reading> StringReadings { get; }

    public IReadOnlyList<Reading> ChainReadings { get; }

    public bool Holds => StringReadings.All(r => r.Holds) && ChainReadings.All(r => r.Holds)
                         && StringReadings.Any(r => !r.Read.IsZero) && StringReadings.Any(r => r.Read.IsZero);

    /// <summary>q, offsets, a, b drawn, every rate on.</summary>
    private static Model Drawn(DeterministicRationals d) =>
        new(2, new[] { (0, 1) }, new[] { d.NonZero(29, 7), d.NonZero(29, 7) }, new[] { d.NonZero(20, 7), d.NonZero(20, 7) },
            new[] { (d.Next(2, 20), d.Next(2, 20), d.Next(2, 20)), (d.Next(2, 20), d.Next(2, 20), d.Next(2, 20)) },
            new[] { d.NonZero(20, 7) }, new[] { d.NonZero(20, 5) });

    /// <summary>p₇ = κ₂·b² + κ₄·b⁴ (even in b, zero at b = 0, no b⁶), read from p₇ at b and at 2b; the third value is the
    /// difference between p₇ at 3b and what κ₂, κ₄ predict there, zero where the form holds.</summary>
    private static (GaussianRational C2, GaussianRational C4, GaussianRational Miss) BParts(Model m)
    {
        var b = m.B[0];
        var y1 = SodiumTurnMirrorWitness.ReadMoments("", m).P7;
        var y2 = SodiumTurnMirrorWitness.ReadMoments("", m with { B = new[] { 2 * b } }).P7;
        var y3 = SodiumTurnMirrorWitness.ReadMoments("", m with { B = new[] { 3 * b } }).P7;
        var b2 = (GaussianRational)(b * b);
        var c2 = (16 * y1 - y2) / (12 * b2);
        var c4 = (y1 - c2 * b2) / (b2 * b2);
        return (c2, c4, y3 - (9 * c2 * b2 + 81 * c4 * b2 * b2));
    }

    // ===== the third moment for Pauli-string jumps =====

    private static GaussianRational[,] Letter(char c) => c switch
    {
        'I' => GaussianRationalMatrix.Identity(2),
        'X' => new GaussianRational[,] { { 0, 1 }, { 1, 0 } },
        'Y' => new GaussianRational[,] { { 0, -GaussianRational.I }, { GaussianRational.I, 0 } },
        'Z' => new GaussianRational[,] { { 1, 0 }, { 0, -1 } },
        _ => throw new ArgumentException($"no Pauli letter {c}"),
    };

    private static GaussianRational[,] Kron(GaussianRational[,] a, GaussianRational[,] b)
    {
        int ra = a.GetLength(0), rb = b.GetLength(0);
        var r = GaussianRationalMatrix.Zero(ra * rb);
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ra; j++)
                for (int k = 0; k < rb; k++)
                    for (int l = 0; l < rb; l++)
                        r[i * rb + k, j * rb + l] = a[i, j] * b[k, l];
        return r;
    }

    private static GaussianRational[,] StringMatrix(string s) => s.Select(Letter).Aggregate(Kron);

    private static GaussianRational Trace(GaussianRational[,] a)
    {
        var t = GaussianRational.Zero;
        for (int i = 0; i < a.GetLength(0); i++) t += a[i, i];
        return t;
    }

    /// <summary>Whether a matrix is a multiple of the identity.</summary>
    private static bool IsScalar(GaussianRational[,] a)
    {
        int n = a.GetLength(0);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i != j ? !a[i, j].IsZero : a[i, i] != a[0, 0]) return false;
        return true;
    }

    private static Reading ReadString(string label, int n, (string S, BigRational Rate)[] jumps, (string S, BigRational H)[] h)
    {
        int dim = 1 << n;
        var strings = Enumerable.Range(0, 1 << (2 * n))
            .Select(i => new string(Enumerable.Range(0, n).Select(k => "IXYZ"[(i >> (2 * (n - 1 - k))) & 3]).ToArray())).ToArray();
        var mats = strings.Select(StringMatrix).ToArray();
        var hm = GaussianRationalMatrix.Zero(dim);
        foreach (var (s, c) in h) hm = GaussianRationalMatrix.Add(hm, GaussianRationalMatrix.Scale(StringMatrix(s), c));
        var jm = jumps.Select(j => (M: StringMatrix(j.S), j.Rate)).ToArray();
        int count = strings.Length;
        var l = GaussianRationalMatrix.Zero(count);
        var minusI = -GaussianRational.I;
        for (int t = 0; t < count; t++)
        {
            var x = mats[t];
            var lx = GaussianRationalMatrix.Scale(GaussianRationalMatrix.Subtract(GaussianRationalMatrix.Multiply(hm, x), GaussianRationalMatrix.Multiply(x, hm)), minusI);
            foreach (var (p, g) in jm)
                lx = GaussianRationalMatrix.Add(lx, GaussianRationalMatrix.Scale(
                    GaussianRationalMatrix.Subtract(GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Multiply(p, x), p), x), g));
            for (int s = 0; s < count; s++)
                l[s, t] = Trace(GaussianRationalMatrix.Multiply(mats[s], lx)) / dim;
        }
        var mu = Trace(l) / count;
        var a = GaussianRationalMatrix.Subtract(l, GaussianRationalMatrix.Scale(GaussianRationalMatrix.Identity(count), mu));
        var exact = Trace(GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Multiply(a, a), a));

        // the formula: jumps merged by string
        var merged = jumps.GroupBy(j => j.S).Select(g => (S: g.Key, Rate: g.Aggregate(BigRational.Zero, (acc, j) => acc + j.Rate))).ToArray();
        var triples = BigRational.Zero;
        for (int i = 0; i < merged.Length; i++)
            for (int j = i + 1; j < merged.Length; j++)
                for (int k = j + 1; k < merged.Length; k++)
                    if (IsScalar(GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Multiply(StringMatrix(merged[i].S), StringMatrix(merged[j].S)), StringMatrix(merged[k].S))))
                        triples += merged[i].Rate * merged[j].Rate * merged[k].Rate;
        var fields = BigRational.Zero;
        foreach (var g in h.GroupBy(t => t.S))
        {
            var coeff = g.Aggregate(BigRational.Zero, (acc, t) => acc + t.H);
            var rate = merged.Where(j => j.S == g.Key).Select(j => j.Rate).Aggregate(BigRational.Zero, (acc, r) => acc + r);
            fields += coeff * coeff * rate;
        }
        var formula = (GaussianRational)((BigRational)(6 * count) * (triples + fields));
        return new Reading(label, exact, formula);
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumMomentWordsWitness (the odd centred moments as sums over closed walks)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"the third moment for Pauli-string jumps {Verdict(StringReadings.All(r => r.Holds), "is 6M·[triples + Σ h_α²·γ(P_α)] on every setting read", "is NOT as stated")}; " +
        $"the sodium pair {Verdict(ChainReadings.All(r => r.Holds), "reads as the closed walks say", "does NOT read as stated")}: " +
        string.Join("; ", StringReadings.Concat(ChainReadings).Select(r => $"{r.Label}: {r.Read}{(r.Expected is { } e ? $" (expected {e})" : " (expected not zero)")}{Verdict(r.Holds, "", " NOT AS STATED")}")) + ".";

    public IEnumerable<IInspectable> Children => Array.Empty<IInspectable>();

    public InspectablePayload Payload => InspectablePayload.Empty;
}
