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
/// both nuclei with no diagonal term, makes it non-zero. Read beside the page's derivation of the partners: an offset on nucleus 0 alone or an
/// Ising term alone makes κ₂ non-zero, an offset on nucleus 1 alone keeps it zero; with both rates on both nuclei and every
/// diagonal term on, κ₄ = 7838208·(J₂,1·J₁,0² + J₂,0·J₁,1²); with every rate of nucleus 0 zero p₃ = p₅ = p₇ = 0; and every side
/// word of J₂ and two J₁ jumps on nucleus 1 with one, two or three flip-flops, 816 of them, has zero trace, beside the control of
/// J₂ on nucleus 1 and both J₁ on nucleus 0, where 40 side words of two flip-flops are not zero. Of the 816, those
/// with one or three flip-flops vanish since the flip-flops alone touch nucleus 0 and an odd number cannot close it. The steps
/// of the page's derivation for the 240 with two, read: in either direction of the two flip-flops none is non-zero on the 160
/// whose flip-flops do not interleave the J₁ jumps; with the flip-flop written as 2(I_x⊗I_x + I_y⊗I_y), at each α = x, y apart,
/// no part at nucleus 1 with the central transition, or the satellite, at both flip-flops is non-zero, and on the 80 that
/// interleave the part central at the first flip-flop of the word and satellite at the second is non-zero on exactly the 40
/// with equal J₁ letters under XI or unequal ones under YI, the part satellite first its negative. Beyond the derivation, as a
/// control: of the 80 that interleave, a direction is non-zero on exactly the 40 with an odd number of YI and ZX letters.</para>
///
/// <para>C = 7838208 as a count of walks, read on the words themselves (a route apart from the generator: Pauli letters
/// at 3/2 their rate, XI and YI for J₂ on nucleus 0, ZX and ZY for J₁ on nucleus 1, and the flip-flop F, exact in the gauge
/// σ = (1, √3, 2√3, 6) on each nucleus with every jump letter scaled by √3, which makes every entry rational and multiplies
/// each term by 27): in the plain letters, Σ over the 13440 words of one J₂, two J₁ and four flip-flops, each on the ket or
/// the bra, of (−i)^#ket flip-flops·i^#bra flip-flops·Tr(ket word)·Tr(bra word) is (8/27)·C; exactly 336 = 7·12·4 words are
/// not zero, exactly those whose ket and bra words each carry a flip-flop between the two J₁ jumps and the other on either
/// side of the J₂ jump, with an even number of Y letters, and every one contributes the same, (48√3)² (27 times that in the
/// scaled letters); the ket trace of J₂ F J₁ F J₁ (XI, ZX, ZX) is 8 level paths of one value, and on every side word of the
/// two forms the paths are 8, of one value ±6√3 (±54 in the scaled letters) where the Y letters are even, the trace zero where they are odd; and C needs the satellite part
/// of the flip-flop on both nuclei and the part central on nucleus 0, satellite on nucleus 1, either alone giving zero, and the
/// first with the roles of the nuclei exchanged in the second giving zero too.</para>
///
/// <para>At three nuclei, the first odd moment set by the distance between a J₂ and a J₁ nucleus: the child
/// <see cref="SodiumMomentDistanceWitness"/>.</para>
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
            // the partners: offsets on either nucleus and the Ising term for κ₂, κ₄ with every diagonal term on, one nucleus without rates
            var w0 = BParts(oneJ2 with { Omega = new[] { m.Omega[0], BigRational.Zero } });
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an offset on nucleus 0 alone: p₇ at 3b against κ₂, κ₄ (difference)", w0.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an offset on nucleus 0 alone: the b² part κ₂ of p₇ (not zero)", w0.C2, null));
            var w1 = BParts(oneJ2 with { Omega = new[] { BigRational.Zero, m.Omega[1] } });
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an offset on nucleus 1 alone: p₇ at 3b against κ₂, κ₄ (difference)", w1.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an offset on nucleus 1 alone: the b² part κ₂ of p₇", w1.C2, GaussianRational.Zero));
            var ising = BParts(oneJ2 with { A = m.A });
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an Ising term alone: p₇ at 3b against κ₂, κ₄ (difference)", ising.Miss, GaussianRational.Zero));
            list.Add(new Reading("pair, J₂ on nucleus 1 alone, an Ising term alone: the b² part κ₂ of p₇ (not zero)", ising.C2, null));
            var all = BParts(m with { Rates = new[] { (0L, j10, j20), (0L, j11, j21) } });
            list.Add(new Reading("pair, both rates on both nuclei, splittings, Ising term and offsets on: p₇ at 3b against κ₂, κ₄ (difference)", all.Miss, GaussianRational.Zero));
            list.Add(new Reading("the same: the b⁴ part κ₄ of p₇ against 7838208·(J₂,1·J₁,0² + J₂,0·J₁,1²), free of the diagonal terms",
                all.C4, (BigRational)7838208 * (j21 * j10 * j10 + j20 * j11 * j11)));
            var onlyOne = SodiumTurnMirrorWitness.ReadMoments("", m with { Rates = new[] { (0L, 0L, 0L), (0L, j11, j21) } });
            list.Add(new Reading("pair, every rate of nucleus 0 zero (J₁ and J₂ on nucleus 1), splittings, Ising term and offsets on: p₃", onlyOne.P3, GaussianRational.Zero));
            list.Add(new Reading("the same: p₅", onlyOne.P5, GaussianRational.Zero));
            list.Add(new Reading("the same: p₇", onlyOne.P7, GaussianRational.Zero));
        }
        ChainReadings = list;
        WordReadings = ReadWords();
    }

    public IReadOnlyList<Reading> StringReadings { get; }

    public IReadOnlyList<Reading> ChainReadings { get; }

    /// <summary>C = 7838208 read on the words of seven terms: the sum, the count of words, their one value, the level paths, the parts of the flip-flop.</summary>
    public IReadOnlyList<Reading> WordReadings { get; }

    public bool Holds => StringReadings.All(r => r.Holds) && ChainReadings.All(r => r.Holds) && WordReadings.All(r => r.Holds)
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

    // ===== C as a count of walks =====

    /// <summary>A sparse 16 × 16 matrix on the pair's levels, state 4·l₀ + l₁ (l = 3/2 − m), in the gauge σ = (1, √3, 2√3, 6).</summary>
    private sealed record Sparse((int R, int C, GaussianRational V)[] E)
    {
        public GaussianRational[] Apply(GaussianRational[] v)
        {
            var o = new GaussianRational[16];
            for (int i = 0; i < 16; i++) o[i] = GaussianRational.Zero;
            foreach (var (r, c, x) in E) if (!v[c].IsZero) o[r] += x * v[c];
            return o;
        }
    }

    /// <summary>One nucleus's 4 × 4 operator (entries (r, c, v)) on nucleus 0 or 1 of the pair.</summary>
    private static Sparse OnNucleus(int k, (int R, int C, GaussianRational V)[] a) =>
        new(a.SelectMany(e => Enumerable.Range(0, 4).Select(o => k == 0 ? (4 * e.R + o, 4 * e.C + o, e.V) : (4 * o + e.R, 4 * o + e.C, e.V))).ToArray());

    /// <summary>The flip-flop I₊⊗I₋ + I₋⊗I₊ in the gauge (I₊ → 1, 1, 1 above the diagonal; I₋ → 3, 4, 3 below), the transitions
    /// of each nucleus kept by kind: on a level pair (l − 1, l) the central one is l = 2, the satellites l = 1, 3.</summary>
    private static Sparse FlipFlop(Func<bool, bool, bool> keep)
    {
        var lower = new GaussianRational[] { 0, 3, 4, 3 };
        var e = new List<(int, int, GaussianRational)>();
        for (int l0 = 1; l0 < 4; l0++)
            for (int l1 = 1; l1 < 4; l1++)
            {
                if (!keep(l0 == 2, l1 == 2)) continue;
                // I₊ on nucleus 0 (l0 → l0 − 1), I₋ on nucleus 1 (l1 − 1 → l1), and the reverse
                e.Add((4 * (l0 - 1) + l1, 4 * l0 + (l1 - 1), lower[l1]));
                e.Add((4 * l0 + (l1 - 1), 4 * (l0 - 1) + l1, lower[l0]));
            }
        return new(e.ToArray());
    }

    /// <summary>One direction of the flip-flop, every transition kept: I₊ on nucleus 0 and I₋ on nucleus 1 (raise0), or the reverse.</summary>
    private static Sparse FlipFlopDirected(bool raise0)
    {
        var lower = new GaussianRational[] { 0, 3, 4, 3 };
        var e = new List<(int, int, GaussianRational)>();
        for (int l0 = 1; l0 < 4; l0++)
            for (int l1 = 1; l1 < 4; l1++)
                e.Add(raise0 ? (4 * (l0 - 1) + l1, 4 * l0 + (l1 - 1), lower[l1]) : (4 * l0 + (l1 - 1), 4 * (l0 - 1) + l1, lower[l0]));
        return new(e.ToArray());
    }

    /// <summary>I₊⊗I₊ + I₋⊗I₋ in the gauge, with the transitions kept as in <see cref="FlipFlop"/>: with the flip-flop F it gives
    /// F + this = 4·I_x⊗I_x and F − this = 4·I_y⊗I_y.</summary>
    private static Sparse FlipFlopSame(Func<bool, bool, bool> keep)
    {
        var lower = new GaussianRational[] { 0, 3, 4, 3 };
        var e = new List<(int, int, GaussianRational)>();
        for (int l0 = 1; l0 < 4; l0++)
            for (int l1 = 1; l1 < 4; l1++)
            {
                if (!keep(l0 == 2, l1 == 2)) continue;
                e.Add((4 * (l0 - 1) + (l1 - 1), 4 * l0 + l1, GaussianRational.One));
                e.Add((4 * l0 + l1, 4 * (l0 - 1) + (l1 - 1), lower[l0] * lower[l1]));
            }
        return new(e.ToArray());
    }

    private static Sparse Plus(Sparse a, Sparse b, int sign) => new(a.E.Concat(b.E.Select(e => (e.R, e.C, sign * e.V))).ToArray());

    private static readonly GaussianRational I = GaussianRational.I;

    /// <summary>The jump letters scaled by √3 in the gauge: XI and YI flip the first bit of nucleus 0 (l ↔ l + 2), ZX and ZY the
    /// second bit of nucleus 1 (l ↔ l + 1 on the satellites) with the sign of its first.</summary>
    private static readonly Dictionary<string, Sparse> Jumps = new()
    {
        ["XI"] = OnNucleus(0, new (int, int, GaussianRational)[] { (0, 2, new BigRational(1, 2)), (2, 0, 6), (1, 3, new BigRational(1, 2)), (3, 1, 6) }),
        ["YI"] = OnNucleus(0, new (int, int, GaussianRational)[] { (0, 2, -I / 2), (2, 0, 6 * I), (1, 3, -I / 2), (3, 1, 6 * I) }),
        ["ZX"] = OnNucleus(1, new (int, int, GaussianRational)[] { (0, 1, 1), (1, 0, 3), (2, 3, -1), (3, 2, -3) }),
        ["ZY"] = OnNucleus(1, new (int, int, GaussianRational)[] { (0, 1, -I), (1, 0, 3 * I), (2, 3, I), (3, 2, -3 * I) }),
    };

    /// <summary>Tr of the product of the letters, the first letter applied first.</summary>
    private static GaussianRational WordTrace(IReadOnlyList<Sparse> letters)
    {
        var t = GaussianRational.Zero;
        for (int s = 0; s < 16; s++)
        {
            var v = new GaussianRational[16];
            for (int i = 0; i < 16; i++) v[i] = i == s ? GaussianRational.One : GaussianRational.Zero;
            foreach (var m in letters) v = m.Apply(v);
            t += v[s];
        }
        return t;
    }

    /// <summary>The words of seven terms: one J₂ letter, two J₁ letters (on both sides), four flip-flops each on the ket ('K') or
    /// the bra ('B'), in every order; each word with its term (−i)^#K·i^#B·Tr(ket word)·Tr(bra word).</summary>
    private static List<(string[] Word, GaussianRational Term)> Words(Sparse f)
    {
        var memo = new Dictionary<string, GaussianRational>();
        GaussianRational Tr(IEnumerable<string> side)
        {
            var key = string.Join(",", side);
            if (!memo.TryGetValue(key, out var v))
                memo[key] = v = WordTrace(side.Select(x => x == "F" ? f : Jumps[x]).ToList());
            return v;
        }
        var outList = new List<(string[], GaussianRational)>();
        var types = new List<string>();
        void Types(string acc, int fs, int js, int ks)
        {
            if (acc.Length == 7) { types.Add(acc); return; }
            if (fs > 0) Types(acc + "F", fs - 1, js, ks);
            if (js > 0) Types(acc + "J", fs, js - 1, ks);
            if (ks > 0) Types(acc + "j", fs, js, ks - 1);
        }
        Types("", 4, 1, 2);
        foreach (var t in types)
            for (int sides = 0; sides < 16; sides++)
                foreach (var a in new[] { "XI", "YI" })
                    foreach (var b1 in new[] { "ZX", "ZY" })
                        foreach (var b2 in new[] { "ZX", "ZY" })
                        {
                            var word = new string[7];
                            int fi = 0, ji = 0;
                            for (int i = 0; i < 7; i++)
                                word[i] = t[i] switch
                                {
                                    'F' => ((sides >> fi++) & 1) == 0 ? "K" : "B",
                                    'J' => a,
                                    _ => ji++ == 0 ? b1 : b2,
                                };
                            var ket = word.Where(x => x != "B").Select(x => x == "K" ? "F" : x);
                            var bra = word.Where(x => x != "K").Select(x => x == "B" ? "F" : x).Reverse();
                            int onKet = word.Count(x => x == "K"), onBra = word.Count(x => x == "B");
                            var phase = Power(-I, onKet) * Power(I, onBra);
                            outList.Add((word, phase * Tr(ket) * Tr(bra)));
                        }
        return outList;
    }

    /// <summary>The distinct orders of the letters of a string.</summary>
    private static IEnumerable<string> Orders(string letters)
    {
        if (letters.Length <= 1) { yield return letters; yield break; }
        foreach (var c in letters.Distinct())
        {
            int i = letters.IndexOf(c);
            foreach (var rest in Orders(letters.Remove(i, 1))) yield return c + rest;
        }
    }

    private static GaussianRational Power(GaussianRational x, int k)
    {
        var r = GaussianRational.One;
        for (int i = 0; i < k; i++) r *= x;
        return r;
    }

    /// <summary>The rule: on each side one flip-flop between the two J₁ letters and the other between a J₁ letter and the J₂
    /// letter (cyclically), with an even number of Y letters among the jumps.</summary>
    private static bool ByTheRule(string[] w)
    {
        var jumps = w.Where(x => x != "K" && x != "B").ToArray();
        if (jumps.Count(x => x.Contains('Y')) % 2 != 0) return false;
        int start = Array.FindIndex(w, x => x == "XI" || x == "YI");
        var rot = w.Skip(start).Concat(w.Take(start)).ToArray();     // J₂ first: J₂, gap 1, J₁, gap 2, J₁, gap 3
        foreach (var side in new[] { "K", "B" })
        {
            int gap = 0; var count = new int[4];
            foreach (var x in rot.Skip(1))
            {
                if (x == "ZX" || x == "ZY") gap++;
                else if (x == side) count[gap + 1]++;
            }
            if (!(count[2] == 1 && count[1] + count[3] == 1)) return false;
        }
        return true;
    }

    private static List<Reading> ReadWords()
    {
        var r = new List<Reading>();
        var full = FlipFlop((c0, c1) => true);
        var words = Words(full);
        var sum = words.Aggregate(GaussianRational.Zero, (acc, w) => acc + w.Term);
        r.Add(new Reading("the words of seven terms: the sum of their terms over 8 (the letters scaled by √3, 27 times each plain term, which carries the rates (3/2)³) against 7838208", sum / 8, (BigRational)7838208));
        var nonZero = words.Where(w => !w.Term.IsZero).ToList();
        r.Add(new Reading("the words of seven terms that are not zero, against 7·12·4 = 336", nonZero.Count, (BigRational)336));
        r.Add(new Reading("the words not zero that the rule does not name, and the words the rule names that are zero",
            nonZero.Count(w => !ByTheRule(w.Word)) + words.Count(w => w.Term.IsZero && ByTheRule(w.Word)), GaussianRational.Zero));
        r.Add(new Reading("the words not zero whose term differs from 27·(48√3)² = 186624", nonZero.Count(w => w.Term != (BigRational)186624), GaussianRational.Zero));
        // the level paths of the ket word J₂ F J₁ F J₁ (XI, ZX, ZX)
        var letters = new[] { Jumps["XI"], full, Jumps["ZX"], full, Jumps["ZX"] };
        var paths = new List<GaussianRational>();
        void Walk(int start, int at, int step, GaussianRational v)
        {
            if (step == letters.Length) { if (at == start) paths.Add(v); return; }
            foreach (var (row, col, x) in letters[step].E) if (col == at) Walk(start, row, step + 1, v * x);
        }
        for (int s = 0; s < 16; s++) Walk(s, s, 0, GaussianRational.One);
        var nz = paths.Where(p => !p.IsZero).ToList();
        r.Add(new Reading("the ket word J₂ F J₁ F J₁ (XI, ZX, ZX): closed level paths, against 8", nz.Count, (BigRational)8));
        r.Add(new Reading("the same: paths whose value differs from 6√3·(√3)³ = 54 (the scaled letters)", nz.Count(p => p != (BigRational)54), GaussianRational.Zero));
        r.Add(new Reading("the same: the ket trace against 8·54 = 432 = 48√3·(√3)³", WordTrace(letters), (BigRational)432));
        // every side word of the two forms J₂ F J₁ F J₁ and J₂ J₁ F J₁ F, each choice of letters: 8 paths of one value
        // ±54 and trace ±432 where the Y letters are even, trace 0 where they are odd
        int off = 0;
        foreach (var form in new[] { new[] { "J", "F", "j", "F", "j" }, new[] { "J", "j", "F", "j", "F" } })
            foreach (var a in new[] { "XI", "YI" })
                foreach (var b1 in new[] { "ZX", "ZY" })
                    foreach (var b2 in new[] { "ZX", "ZY" })
                    {
                        int ji = 0;
                        var side = form.Select(x => x == "F" ? full : x == "J" ? Jumps[a] : Jumps[ji++ == 0 ? b1 : b2]).ToArray();
                        bool even = new[] { a, b1, b2 }.Count(x => x.Contains('Y')) % 2 == 0;
                        var tr = WordTrace(side);
                        var ps = new List<GaussianRational>();
                        void W(int start, int at, int step, GaussianRational v)
                        {
                            if (step == side.Length) { if (at == start) ps.Add(v); return; }
                            foreach (var (row, col, x) in side[step].E) if (col == at) W(start, row, step + 1, v * x);
                        }
                        for (int st = 0; st < 16; st++) W(st, st, 0, GaussianRational.One);
                        var nzp = ps.Where(x => !x.IsZero).ToList();
                        bool ok = even
                            ? (tr == (BigRational)432 || tr == (BigRational)(-432)) && nzp.Count == 8 && nzp.All(x => x == nzp[0]) && (nzp[0] == (BigRational)54 || nzp[0] == (BigRational)(-54))
                            : tr.IsZero && nzp.Count == 8;
                        if (!ok) off++;
                    }
        // the side words of J₂ and both J₁ jumps on nucleus 1, one to three flip-flops, every order and letter choice
        var xiV = OnNucleus(1, new (int, int, GaussianRational)[] { (0, 2, new BigRational(1, 2)), (2, 0, 6), (1, 3, new BigRational(1, 2)), (3, 1, 6) });
        var yiV = OnNucleus(1, new (int, int, GaussianRational)[] { (0, 2, -I / 2), (2, 0, 6 * I), (1, 3, -I / 2), (3, 1, 6 * I) });
        int sameNucleus = 0, sameNucleusWords = 0;
        for (int nF = 1; nF <= 3; nF++)
        {
            foreach (var order in Orders("Jjj" + new string('F', nF)))
                foreach (var a in new[] { xiV, yiV })
                    foreach (var b1 in new[] { "ZX", "ZY" })
                        foreach (var b2 in new[] { "ZX", "ZY" })
                        {
                            int ji = 0;
                            var side = order.Select(ch => ch == 'F' ? full : ch == 'J' ? a : Jumps[ji++ == 0 ? b1 : b2]).ToArray();
                            sameNucleusWords++;
                            if (!WordTrace(side).IsZero) sameNucleus++;
                        }
        }
        r.Add(new Reading("the side words of the J₂ jump and both J₁ jumps on nucleus 1 with one, two or three flip-flops, every order and letter choice, against 8·(12 + 30 + 60) = 816", sameNucleusWords, (BigRational)816));
        // the control: the same letters of J₂ on nucleus 1 with both J₁ jumps on nucleus 0, two flip-flops (the first case's side words, nuclei exchanged)
        var zxU = OnNucleus(0, new (int, int, GaussianRational)[] { (0, 1, 1), (1, 0, 3), (2, 3, -1), (3, 2, -3) });
        var zyU = OnNucleus(0, new (int, int, GaussianRational)[] { (0, 1, -I), (1, 0, 3 * I), (2, 3, I), (3, 2, -3 * I) });
        int control = 0;
        foreach (var order in Orders("JjjFF"))
            foreach (var a in new[] { xiV, yiV })
                foreach (var b1 in new[] { zxU, zyU })
                    foreach (var b2 in new[] { zxU, zyU })
                    {
                        int ji = 0;
                        var side = order.Select(ch => ch == 'F' ? full : ch == 'J' ? a : (ji++ == 0 ? b1 : b2)).ToArray();
                        if (!WordTrace(side).IsZero) control++;
                    }
        r.Add(new Reading("the control: J₂ on nucleus 1 with both J₁ jumps on nucleus 0 and two flip-flops, side words not zero, against 40 (5 rotations of 2 forms, 4 letter choices)", control, (BigRational)40));
        r.Add(new Reading($"the {sameNucleusWords} side words of the J₂ jump and both J₁ jumps on nucleus 1 with one, two or three flip-flops, every order and letter choice: traces not zero", sameNucleus, GaussianRational.Zero));
        // why the two-flip-flop side words vanish: each direction of the flip-flops, and their parts at nucleus 1, central or satellite there
        var cen1 = FlipFlop((c0, c1) => c1);
        var sat1 = FlipFlop((c0, c1) => !c1);
        var up = FlipFlopDirected(true);
        var down = FlipFlopDirected(false);
        // one α at a time: 4·I_α⊗I_α with the central (c) or satellite (s) transition of nucleus 1
        var alphaC = new[] { Plus(cen1, FlipFlopSame((c0, c1) => c1), 1), Plus(cen1, FlipFlopSame((c0, c1) => c1), -1) };
        var alphaS = new[] { Plus(sat1, FlipFlopSame((c0, c1) => !c1), 1), Plus(sat1, FlipFlopSame((c0, c1) => !c1), -1) };
        int sameKind = 0, csOff = 0, cs = 0, scOpposite = 0, pathsOff = 0, pathsOn = 0, evenOn = 0, alphaOpposite = 0, alphaRuleOff = 0, twoWords = 0;
        foreach (var order in Orders("JjjFF"))
            foreach (var a in new[] { "XI", "YI" })
                foreach (var b1 in new[] { "ZX", "ZY" })
                    foreach (var b2 in new[] { "ZX", "ZY" })
                    {
                        twoWords++;
                        int f1 = order.IndexOf('F'), f2 = order.LastIndexOf('F'), j1 = order.IndexOf('j'), j2 = order.LastIndexOf('j');
                        bool interleaved = (f1 < j1 && j1 < f2) != (f1 < j2 && j2 < f2);
                        bool rule = a == "XI" ? b1 == b2 : b1 != b2;
                        Sparse[] Side(Sparse first, Sparse second)
                        {
                            int ji = 0, fi = 0;
                            return order.Select(ch => ch == 'F' ? (fi++ == 0 ? first : second) : ch == 'J' ? (a == "XI" ? xiV : yiV) : Jumps[ji++ == 0 ? b1 : b2]).ToArray();
                        }
                        for (int al = 0; al < 2; al++)
                        {
                            if (!WordTrace(Side(alphaC[al], alphaC[al])).IsZero || !WordTrace(Side(alphaS[al], alphaS[al])).IsZero) sameKind++;
                            if (interleaved && WordTrace(Side(alphaC[al], alphaS[al])).IsZero == rule) alphaRuleOff++;
                        }
                        var partCS = WordTrace(Side(cen1, sat1));
                        if (!partCS.IsZero) cs++;
                        if (partCS.IsZero == (rule && interleaved)) csOff++;
                        if (rule && interleaved && WordTrace(Side(sat1, cen1)) == -partCS) scOpposite++;
                        bool anyDirected = !WordTrace(Side(up, down)).IsZero || !WordTrace(Side(down, up)).IsZero;
                        if (!interleaved && anyDirected) pathsOff++;
                        if (interleaved && anyDirected && !rule) pathsOn++;
                        if (interleaved && anyDirected && rule) evenOn++;
                        if (interleaved && rule)
                            for (int al = 0; al < 2; al++)
                            {
                                var cFirst = WordTrace(Side(alphaC[al], alphaS[al]));
                                if (!cFirst.IsZero && WordTrace(Side(alphaS[al], alphaC[al])) == -cFirst) alphaOpposite++;
                            }
                    }
        r.Add(new Reading("the two-flip-flop side words of the J₂ jump and both J₁ jumps on nucleus 1, against 30 orders · 8 letter choices = 240", twoWords, (BigRational)240));
        r.Add(new Reading("of them, at each α = x, y apart, those whose part with the central transition of nucleus 1 at both flip-flops, or the satellite at both, is not zero (one central part must undo the J₂ letter's first bit)", sameKind, GaussianRational.Zero));
        r.Add(new Reading("those whose part of the whole flip-flop (summed over α) central at the first flip-flop, satellite at the second, is not zero, against 2 J₂ letters · 2 J₁ letter pairs · 10 interleaved orders = 40", cs, (BigRational)40));
        r.Add(new Reading("those where that part of the whole flip-flop is not zero and the rule (XI with equal J₁ letters, YI with unequal ones, the flip-flops interleaving the J₁ jumps) fails, or the reverse", csOff, GaussianRational.Zero));
        r.Add(new Reading("of these 40, those whose part of the whole flip-flop satellite first, central second, is minus it, against 40", scOpposite, (BigRational)40));
        r.Add(new Reading("the 160 words with the flip-flops not interleaving the J₁ jumps (20 orders · 8 letter choices) with a direction of the two flip-flops not zero, against 0", pathsOff, GaussianRational.Zero));
        r.Add(new Reading("the control: the 80 words with the flip-flops interleaving them, those with an odd number of YI and ZX letters and a direction not zero, against the 40 with an odd number of YI and ZX letters (2 · 2 · 10)", pathsOn, (BigRational)40));
        r.Add(new Reading("the 40 interleaving words with an even number of YI and ZX letters with a direction not zero, against 0", evenOn, GaussianRational.Zero));
        r.Add(new Reading("the 80 interleaving words at each α apart where the part central first is not zero against the letters (equal J₁ letters under XI, unequal under YI), or zero with them", alphaRuleOff, GaussianRational.Zero));
        r.Add(new Reading("on these 40, at each α = x, y apart, the part central at nucleus 1 at the first flip-flop not zero and the part satellite first its negative, against 2 · 40 = 80", alphaOpposite, (BigRational)80));
        r.Add(new Reading("the 16 side words of the two forms, each choice of letters: those with even Y letters not of trace ±432 with 8 paths of one value ±54, and those with odd Y letters not of trace 0 over 8 paths", off, GaussianRational.Zero));
        // the parts of the flip-flop: (central on nucleus 0, central on nucleus 1)
        GaussianRational C(Func<bool, bool, bool> keep) => Words(FlipFlop(keep)).Aggregate(GaussianRational.Zero, (acc, w) => acc + w.Term) / 8;
        r.Add(new Reading("the flip-flop's satellite part on both nuclei with its part central on nucleus 0, satellite on nucleus 1: C against 7838208",
            C((c0, c1) => !c1), (BigRational)7838208));
        r.Add(new Reading("the satellite part alone: C", C((c0, c1) => !c0 && !c1), GaussianRational.Zero));
        r.Add(new Reading("the part central on nucleus 0, satellite on nucleus 1, alone: C", C((c0, c1) => c0 && !c1), GaussianRational.Zero));
        r.Add(new Reading("the satellite part with the part satellite on nucleus 0, central on nucleus 1: C", C((c0, c1) => !c0), GaussianRational.Zero));
        return r;
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumMomentWordsWitness (the odd centred moments as sums over closed walks)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"the third moment for Pauli-string jumps {Verdict(StringReadings.All(r => r.Holds), "is 6M·[triples + Σ h_α²·γ(P_α)] on every setting read", "is NOT as stated")}; " +
        $"the sodium pair {Verdict(ChainReadings.All(r => r.Holds), "reads as the closed walks say", "does NOT read as stated")}; " +
        $"C = 7838208 {Verdict(WordReadings.All(r => r.Holds), "is the count of walks as stated", "is NOT the count as stated")}: " +
        string.Join("; ", StringReadings.Concat(ChainReadings).Concat(WordReadings).Select(r => $"{r.Label}: {r.Read}{(r.Expected is { } e ? $" (expected {e})" : " (expected not zero)")}{Verdict(r.Holds, "", " NOT AS STATED")}")) + ".";

    private SodiumMomentDistanceWitness? _distance;

    /// <summary>The first odd moment at three nuclei, set by the distance between a J₂ and a J₁ nucleus.</summary>
    public SodiumMomentDistanceWitness Distance => _distance ??= new SodiumMomentDistanceWitness();

    public IEnumerable<IInspectable> Children => new IInspectable[] { Distance };

    public InspectablePayload Payload => InspectablePayload.Empty;
}
