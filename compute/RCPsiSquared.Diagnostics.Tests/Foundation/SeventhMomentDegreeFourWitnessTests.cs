using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using B = RCPsiSquared.Core.Symmetry.FluxAreaFifthMomentClaim.Bond;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The live witness of <see cref="SeventhMomentDegreeFourClaim"/> (Theorem 1 of
/// PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE, Theorem 2 of PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING, F137): the part of degree four in the rates of Tr((2L + c)⁷), read from
/// the generator in exact Gaussian integers as the words with four rate letters, against the sum over the triangles.
/// Every comparison is exact.</summary>
public class SeventhMomentDegreeFourWitnessTests
{
    private static readonly SeventhMomentDegreeFourWitness W = new();

    [Fact]
    public void EveryRow_Holds()
    {
        foreach (var x in W.Readings)
            Assert.True(x.Holds, $"{x.Row.Label}: degree four {x.DegreeFour}, sum over the triangles {x.Law}, trace {x.Trace}, together {x.WholeLaw}");
    }

    [Fact]
    public void Rows_AreNotVacuous()
    {
        Assert.True(W.NotVacuous, W.Summary);
        // the silent rows are silent in the generator, not only in the closed form
        Assert.All(W.Readings.Where(x => !x.Row.IsControl && x.Law.IsZero), x => Assert.True(x.DegreeFour.IsZero, x.Row.Label));
        // and the speaking rows carry a part of degree two as well somewhere, so "the whole trace" is not degree four alone
        Assert.Contains(W.Readings, x => !x.Row.IsControl && !x.Law.IsZero && x.Trace != x.DegreeFour);
    }

    /// <summary>The recorded values as numbers written here: F137's 430080 and the transport proof's 322560, all of
    /// degree four.</summary>
    [Fact]
    public void RecordedValues_AreReproduced()
    {
        SeventhMomentDegreeFourWitness.Reading Row(string start) => W.Readings.Single(x => x.Row.Label.StartsWith(start));
        var gradient = Row("F137's temperature gradient");
        Assert.Equal((BigInteger)430080 * 128, gradient.DegreeFour);
        Assert.Equal(gradient.DegreeFour, gradient.Trace);
        var skew = Row("hoppings 1, 1 + i, 2i");
        Assert.Equal((BigInteger)322560 * 128, skew.DegreeFour);
        Assert.Equal(skew.DegreeFour, skew.Trace);
    }

    /// <summary>On the triangle the sum over the triangles is the proof's other written form,
    /// 13440·Im·Σ_cyc ω_{l,l+1}·(s_l² + s_{l+1}² + 2·s_{l+2}²), here times 128 with s = S/2:
    /// 430080·Im·Σ_cyc ω_{l,l+1}·(S_l² + S_{l+1}² + 2·S_{l+2}²), written out independently.</summary>
    [Fact]
    public void Triangle_IsTheSecondWrittenForm()
    {
        int checkedRows = 0;
        foreach (var row in SeventhMomentDegreeFourWitness.Rows.Where(r => r.N == 3 && !r.IsControl))
        {
            var t = FluxAreaFifthMomentClaim.HopAmplitudes(3, row.Bonds);
            var im = (t[0, 1] * t[1, 2] * t[2, 0]).Im;
            BigInteger S(int l) => (BigInteger)row.Cool[l] + row.Heat[l];
            BigInteger Om(int a, int b) => (BigInteger)row.Cool[a] * row.Heat[b] - (BigInteger)row.Cool[b] * row.Heat[a];
            var sum = BigInteger.Zero;
            for (int l = 0; l < 3; l++)
            {
                int k = (l + 1) % 3, j = (l + 2) % 3;
                sum += Om(l, k) * (S(l) * S(l) + S(k) * S(k) + 2 * S(j) * S(j));
            }
            Assert.Equal(430080 * im * sum, SeventhMomentDegreeFourClaim.SeventhDegreeFour(3, row.Bonds, row.Cool, row.Heat));
            if (!sum.IsZero && !im.IsZero) checkedRows++;
        }
        Assert.True(checkedRows >= 3, $"{checkedRows}");
    }

    /// <summary>Theorem 2 by hand on the transport proof's triangle (Im = 2, ⟨γ↓, b⟩ = 0 at this point): on γ↑ = γ↓ − 2
    /// (e = −2, m = 1) the whole seventh trace is −e·3360·Im·(1 + m)²·V(γ↓) = 2·3360·2·4·6 = 322560 at γ↓ = (3, 5, 2).</summary>
    [Fact]
    public void LineForm_GivesThe322560()
    {
        var skew = new[] { new B(0, 1, 1, 0, 0), new B(1, 2, 1, 1, 0), new B(2, 0, 0, 2, 0) };
        long e = -2, m = 1, im = 2;
        long[] gd = { 3, 5, 2 };
        long v = (gd[0] - gd[1]) * (gd[1] - gd[2]) * (gd[2] - gd[0]);
        Assert.Equal(6, v);
        Assert.Equal((BigInteger)(-e * 3360 * im * (1 + m) * (1 + m) * v) * 128,
            SeventhMomentDegreeFourClaim.SeventhCentredTrace(3, skew, gd, new long[] { 1, 3, 0 }));
    }

    /// <summary>Theorem 2 with the flow b not zero, against the generator: the proof's triangle t₀₁ = t₁₂ = 2 + i,
    /// t₂₀ = 3 + 4i with ZZ 2, 2 and 3 (Im = 24, b = Im·(473⁄3, 0, −473⁄3) = (3784, 0, −3784)) on the line γ↑ = 1 + γ↓
    /// (e = 1, m = 1) at γ↓ = (1, 4, 2): −e·[3360·Im·(1 + m)²·V(γ↓) + 10752·⟨γ↓, b⟩] with V = −6 and ⟨γ↓, b⟩ = −3784,
    /// times 128, written out here from the proof's numbers.</summary>
    [Fact]
    public void LineForm_WithAFlow()
    {
        var bonds = new[] { new B(0, 1, 2, 1, 2), new B(1, 2, 2, 1, 2), new B(0, 2, 3, -4, 3) };
        long[] gd = { 1, 4, 2 }, gu = { 2, 5, 3 };
        BigInteger e = 1, m = 1, im = 24, v = -6, flow = 3784 * 1 + 0 * 4 - 3784 * 2;
        var want = -e * (3360 * im * (1 + m) * (1 + m) * v + 10752 * flow) * 128;
        var reading = SeventhMomentDegreeFourWitness.Read(new("the proof's triangle with a flow, on a line", 3, bonds, gd, gu));
        Assert.True(reading.Holds);
        Assert.Equal(want, reading.Trace);
        Assert.NotEqual(reading.Trace, reading.DegreeFour);   // the part of degree two speaks here
    }

    /// <summary>The constants can fail: the sum over the triangles with 630, 420 or 210 moved by one misses the
    /// generator's part of degree four on some speaking row (written here as an independent helper, checked to equal the
    /// claim at the right constants).</summary>
    [Fact]
    public void WrongForms_MissARow()
    {
        BigInteger Form(SeventhMomentDegreeFourWitness.Row r, int p, int q, int w)
        {
            var t = FluxAreaFifthMomentClaim.HopAmplitudes(r.N, r.Bonds);
            var s = Enumerable.Range(0, r.N).Select(x => (BigInteger)r.Cool[x] + r.Heat[x]).ToArray();
            var all = s.Aggregate(BigInteger.Zero, (acc, x) => acc + x * x);
            var total = BigInteger.Zero;
            for (int u = 0; u < r.N; u++)
                for (int v = u + 1; v < r.N; v++)
                    for (int x = v + 1; x < r.N; x++)
                    {
                        var im = (t[u, v] * t[v, x] * t[x, u]).Im;
                        int[] c = { u, v, x };
                        for (int i = 0; i < 3; i++)
                        {
                            int l = c[i], k = c[(i + 1) % 3], j = c[(i + 2) % 3];
                            var om = (BigInteger)r.Cool[l] * r.Heat[k] - (BigInteger)r.Cool[k] * r.Heat[l];
                            total += im * om * (p * all - q * (s[l] * s[l] + s[k] * s[k]) - w * s[j] * s[j]);
                        }
                    }
            return 32 * BigInteger.Pow(4, r.N) * total;
        }
        var speaking = W.Readings.Where(x => !x.Row.IsControl && !x.Law.IsZero).ToArray();
        Assert.All(speaking, x => Assert.Equal(x.DegreeFour, Form(x.Row, 630, 420, 210)));
        foreach (var (p, q, w) in new[] { (631, 420, 210), (630, 421, 210), (630, 420, 211) })
            Assert.Contains(speaking, x => x.DegreeFour != Form(x.Row, p, q, w));
    }

    /// <summary>The two controls read differently on the part of degree four: 3·X₀X₁ moves it off the sum over the
    /// triangles, a Z field on one site leaves it there at this row (both move the whole trace).</summary>
    [Fact]
    public void Controls_ReadOnDegreeFour()
    {
        Assert.True(W.Readings.Single(x => x.Row.Label.Contains("X₀X₁")).DegreeFourMisses);
        Assert.False(W.Readings.Single(x => x.Row.Label.Contains("Z field")).DegreeFourMisses);
    }

    /// <summary>The shear δ_l → δ_l + ν·s_l at ν = −1, in the rates γ↓ → γ↓ − S/2 and γ↑ → γ↑ + S/2 with S = γ↓ + γ↑
    /// (even here, and γ↓ ≥ γ↑, so the sheared rates are rates), keeps every S and every ω, so the closed forms of degree
    /// two and four do not move; the generator agrees on the whole seventh trace and on its part of degree four, and its
    /// ninth trace moves.</summary>
    [Fact]
    public void Shear_KeepsTheSeventhTrace()
    {
        var bonds = new[] { new B(0, 1, 2, 1, 3), new B(1, 2, 1, -2, -1), new B(2, 0, 3, 1, 2) };
        long[] cool = { 3, 5, 4 }, heat = { 1, 1, 2 };
        long[] cool2 = { 1, 2, 1 }, heat2 = { 3, 4, 5 };   // γ↓ − S/2, γ↑ + S/2 with S = 4, 6, 6
        var before = SeventhMomentDegreeFourWitness.Read(new("before", 3, bonds, cool, heat));
        var after = SeventhMomentDegreeFourWitness.Read(new("sheared", 3, bonds, cool2, heat2));
        Assert.False(before.Trace.IsZero);
        Assert.False(before.DegreeFour.IsZero);
        Assert.Equal(before.Trace, after.Trace);
        Assert.Equal(before.DegreeFour, after.DegreeFour);
        var terms = FluxAreaFifthMomentClaim.Terms(3, bonds);
        var ninth = (System.Func<long[], long[], BigInteger>)((c, h) =>
            ExactThermalGenerator.OddPowerSums(ExactThermalGenerator.Build(terms, c, h), 9)[9]);
        Assert.NotEqual(ninth(cool, heat), ninth(cool2, heat2));
    }

    /// <summary>The bond's direction: (a, b, J, D) and (b, a, J, −D) are the same bond, in the closed form and in the
    /// generator.</summary>
    [Fact]
    public void ReversedBond_IsTheSameBond()
    {
        var cool = new long[] { 3, 1, 4 };
        var heat = new long[] { 1, 5, 2 };
        var listed = new[] { new B(0, 1, 2, 1, 3), new B(1, 2, 1, -2, -1), new B(2, 0, 3, 1, 2) };
        var reversed = new[] { new B(1, 0, 2, -1, 3), new B(2, 1, 1, 2, -1), new B(2, 0, 3, 1, 2) };
        var one = SeventhMomentDegreeFourClaim.SeventhDegreeFour(3, listed, cool, heat);
        Assert.False(one.IsZero);
        Assert.Equal(one, SeventhMomentDegreeFourClaim.SeventhDegreeFour(3, reversed, cool, heat));
        Assert.Equal(one, SeventhMomentDegreeFourWitness.Read(new("reversed listing", 3, reversed, cool, heat)).DegreeFour);
    }

    /// <summary>Five sites, past the witness's generator: the proof's gate row (K) with two spectators, one joined by
    /// hopping and one by ZZ alone, at γ↓ = (2, 1, 3, 1, 4), γ↑ = (1, 3, 1, 2, 1). The number is what that gate's generator
    /// gives for the part of degree four (its <c>rate_parts</c>, times 128), computed once and written here.</summary>
    [Fact]
    public void FiveSites_IsTheGatesValue()
    {
        var bonds = new[] { new B(0, 1, 1, 1, 0), new B(1, 2, 1, 0, 0), new B(2, 0, 0, 2, 0), new B(3, 1, 1, 0, 0), new B(2, 4, 0, 0, 1), new B(0, 2, 0, 0, 1) };
        Assert.Equal(BigInteger.Parse(FiveSiteValue),
            SeventhMomentDegreeFourClaim.SeventhDegreeFour(5, bonds, new long[] { 2, 1, 3, 1, 4 }, new long[] { 1, 3, 1, 2, 1 }));
    }

    private const string FiveSiteValue = "-3605790720";

    /// <summary>Theorem 4 (b): a Z field on every site leaves the part of degree four of every row, speaking and silent,
    /// on N = 3 and 4, and moves the whole trace on some.</summary>
    [Fact]
    public void ZFields_LeaveDegreeFour()
    {
        Assert.True(W.FieldReadings.Count >= 9, $"{W.FieldReadings.Count}");
        Assert.All(W.FieldReadings, x => Assert.True(x.KeepsDegreeFour, $"{x.Row.Label}: {x.Lit.DegreeFour} against {x.Bare.DegreeFour}"));
        Assert.Contains(W.FieldReadings, x => x.MovesTrace && !x.Bare.DegreeFour.IsZero);
    }

    /// <summary>Theorem 4 (c): on the triangle without ZZ the part cubic in the arrows is
    /// 128·(−114688)·Re(loop)·(h₀ + h₁ + h₂)·D₀D₁D₂, written out here for the first row (flux 0, hoppings 1, 2, 1, so
    /// Re = 2; fields summing to 4; arrows (1, 1, 1)), and nothing even in the arrows, nothing of degree five or seven.</summary>
    [Fact]
    public void ZFields_CubicPart_IsTheorem4()
    {
        Assert.All(W.CubicReadings, x => Assert.True(x.Holds, $"{x.Label}: {string.Join(", ", x.Coefficients)} against {x.Predicted}"));
        Assert.Equal((BigInteger)128 * -114688 * 2 * 4, W.CubicReadings[0].Coefficients[3]);
        Assert.Contains(W.CubicReadings, x => x.Predicted is BigInteger p && p.IsZero);      // an arrow zero: the δ₀δ₁δ₂ shape
        Assert.True(W.FieldsHold, W.Summary);
    }

    /// <summary>The form can fail: with ZZ on one bond further words enter and the cubic part misses the no-ZZ
    /// prediction (the claim refuses ZZ, the reading carries no prediction there).</summary>
    [Fact]
    public void ZFields_CubicPart_CanFail()
    {
        var withZZ = new[] { new B(0, 1, 1, 0, 1), new B(1, 2, 2, 0, 0), new B(2, 0, 1, 0, 0) };
        Assert.Throws<System.ArgumentException>(() => SeventhMomentDegreeFourClaim.FieldCubicCoefficient(withZZ, new long[] { 2, -1, 3 }));
        var noZZ = new[] { new B(0, 1, 1, 0, 0), new B(1, 2, 2, 0, 0), new B(2, 0, 1, 0, 0) };
        var read = SeventhMomentDegreeFourWitness.ReadCubic("with ZZ 1 on (0, 1)", withZZ, new long[] { 2, -1, 3 }, new long[] { 1, 1, 1 });
        Assert.Null(read.Predicted);
        Assert.NotEqual(SeventhMomentDegreeFourClaim.FieldCubicCoefficient(noZZ, new long[] { 2, -1, 3 }), read.Coefficients[3]);
    }

    /// <summary>Theorem 5: with ZZ the generator's part cubic in the arrows is the sum over the walks on the classes, on a
    /// bond, a triangle with hops, ZZ and fields, and Ising alone in the frame of mean field zero (not zero there).</summary>
    [Fact]
    public void ZZ_CubicPart_IsTheWalkSum()
    {
        Assert.All(W.WalkReadings, x => Assert.True(x.Holds, $"{x.Label}: {x.Coefficients[3]} against {x.Walks}"));
        Assert.All(W.WalkReadings, x => Assert.False(x.Walks.IsZero, x.Label));
        Assert.All(W.CubicReadings, x => Assert.Equal(x.Coefficients[3], x.Walks));
    }

    /// <summary>Theorem 5 (ii): one bond, written out here, against the walks at N = 2 and, four times, with a site
    /// beside it; in the frame of mean field zero, Ising alone, 3584·Δ³·h_a·(δ_b³ − δ_a³), times 128.</summary>
    [Fact]
    public void Bond_IsTheorem5ii()
    {
        foreach (var (j, dm, dz, ha, hb, da, db) in new[] { (2L, 1L, 3L, 2L, -1L, 1L, 2L), (1L, -2L, -1L, 0L, 3L, 2L, -1L), (0L, 0L, 2L, 1L, -1L, 1L, 2L) })
        {
            var bond = new[] { new B(0, 1, j, dm, dz) };
            var t2 = (BigInteger)(j * j + dm * dm);
            BigInteger want = 3584 * dz * (dz * dz * (ha * db * db * db + hb * da * da * da) + t2 * da * db * (ha * (da + 2 * db) + hb * (db + 2 * da)));
            Assert.Equal(want, SeventhMomentDegreeFourClaim.BondCubic(t2, dz, ha, hb, da, db));
            Assert.Equal(128 * want, SeventhMomentDegreeFourClaim.ClassWalkCubic(2, bond, new[] { ha, hb }, new[] { da, db }));
            Assert.Equal(4 * 128 * want, SeventhMomentDegreeFourClaim.ClassWalkCubic(3, bond, new[] { ha, hb, 5L }, new[] { da, db, 1L }));
        }
        Assert.Equal((BigInteger)128 * 3584 * 8 * (8 - 1), SeventhMomentDegreeFourClaim.ClassWalkCubic(2, new[] { new B(0, 1, 0, 0, 2) }, new[] { 1L, -1L }, new[] { 1L, 2L }));
    }

    /// <summary>Theorem 5 (iii): a star of ZZ bonds 1, 2, 3 from site 0 with the field there, no hops, the interleaving count
    /// written out here, Σ 7!/Π(2n_k)!·2^(partners reached)·256·4^(sites untouched)·Π(Δ_k·δ_k)^(n_k), against the walks.</summary>
    [Fact]
    public void Star_IsTheInterleavingCount()
    {
        var star = new[] { new B(0, 1, 0, 0, 1), new B(0, 2, 0, 0, 2), new B(0, 3, 0, 0, 3) };
        long[] dz = { 1, 2, 3 };
        foreach (var d in new[] { new long[] { 0, 1, 1, 0 }, new long[] { 0, 2, -1, 1 }, new long[] { 1, 1, 1, 1 } })
        {
            BigInteger want = 0;
            for (int a = 0; a <= 3; a++)
                for (int b = 0; a + b <= 3; b++)
                {
                    int c = 3 - a - b;
                    int[] nk = { a, b, c };
                    BigInteger term = 5040 / nk.Aggregate(1, (acc, k) => acc * Fact(2 * k));
                    term *= BigInteger.Pow(2, nk.Count(k => k > 0)) * 256 * BigInteger.Pow(4, nk.Count(k => k == 0));
                    for (int k = 0; k < 3; k++) term *= BigInteger.Pow(dz[k] * d[k + 1], nk[k]);
                    want += term;
                }
            Assert.NotEqual(BigInteger.Zero, want);
            Assert.Equal(128 * want, SeventhMomentDegreeFourClaim.ClassWalkCubic(4, star, new long[] { 1, 0, 0, 0 }, d));
        }
        static int Fact(int k) => k <= 1 ? 1 : k * Fact(k - 1);
    }

    /// <summary>The frame of Theorem 4 (c): the part cubic in the arrows of Im Tr((2L + c)⁶) on the coherence orders d = ±1, ±2 is
    /// 64·(10752, 768)·Re(loop)·D₀D₁D₂ (opposite at −d) and zero elsewhere, without fields, with a uniform field and with
    /// fields of mean zero.</summary>
    [Fact]
    public void Frame_SectorMoments()
    {
        Assert.All(W.FrameReadings, x => Assert.True(x.Holds, $"{x.Label}: {string.Join(", ", x.ImCubic.Select(kv => $"{kv.Key}: {kv.Value} vs {x.Predicted[kv.Key]}"))}"));
        Assert.Equal((BigInteger)64 * 10752 * 9 * -2, W.FrameReadings[0].ImCubic[1]);
        Assert.Equal(W.FrameReadings[0].ImCubic[1], W.FrameReadings[1].ImCubic[1]);   // a uniform field does not reach it
        Assert.True(W.FieldsHold, W.Summary);
    }

    /// <summary>Theorem 5 (v): on graphs of two to five sites the closed form by the bonds the walks touch is the walks' value,
    /// and the generator's on the three walk readings; each of its six terms is not zero on some reading.</summary>
    [Fact]
    public void AnyGraph_IsTheWalkSum()
    {
        Assert.All(W.GraphReadings, x => Assert.True(x.Holds, $"{x.Label}: form {x.Form}, walks {x.Walks}, generator {x.Generator}"));
        Assert.True(W.GraphReadings.Count(x => x.Generator is not null) >= 3);
        var terms = new (string Name, System.Func<SeventhMomentDegreeFourClaim.CubicTerms, BigInteger> Of)[]
        {
            ("bonds", p => p.Bonds), ("two bonds at a site", p => p.TwoBonds), ("triangles", p => p.Triangles),
            ("three ZZ bonds at a site", p => p.ThreeAtASite), ("three ZZ bonds end to end", p => p.EndToEnd), ("clusters with no site in common", p => p.Disjoint),
        };
        foreach (var (name, of) in terms)
        {
            var x = W.GraphReadings.FirstOrDefault(r => !of(r.Terms).IsZero);
            Assert.True(x is not null, $"no reading where {name} is not zero");
        }
        Assert.True(W.FieldsHold, W.Summary);
    }

    /// <summary>The values the proof's gate reads off the generator (its part of Tr((L + c/2)⁷) cubic in the arrows) on three ZZ
    /// bonds end to end, three ZZ bonds at a site, two bonds with no site in common, a ring of four and, at N = 5, a bond with no
    /// site in common with two ZZ bonds at a site, against the closed form.</summary>
    [Fact]
    public void AnyGraph_IsTheGatesGeneratorValue()
    {
        var want = new (string Prefix, long Value)[]
        {
            ("three ZZ bonds end to end", -14536704), ("three ZZ bonds at site 0", 359088128), ("two bonds with no site in common", -6737920),
            ("a ring of four", -59609088), ("a bond with no site in common", -155975680),
        };
        foreach (var (prefix, value) in want)
        {
            var x = Assert.Single(W.GraphReadings, r => r.Label.StartsWith(prefix));
            Assert.Equal(128 * (BigInteger)value, x.Form);
        }
    }

    /// <summary>Random graphs of four sites with hops on two in three and ZZ: the closed form is the walks' value.</summary>
    [Fact]
    public void AnyGraph_RandomGraphs()
    {
        var rng = new System.Random(20261217);
        int nonzero = 0;
        for (int trial = 0; trial < 12; trial++)
        {
            var bonds = new System.Collections.Generic.List<B>();
            for (int a = 0; a < 4; a++)
                for (int b = a + 1; b < 4; b++)
                    if (rng.NextDouble() < 0.6)
                        bonds.Add(trial % 3 == 0
                            ? new B(a, b, 0, 0, rng.Next(-2, 3))
                            : new B(a, b, rng.Next(-2, 3), rng.Next(-2, 3), rng.Next(-2, 3)));
            var h = Enumerable.Range(0, 4).Select(_ => (long)rng.Next(-3, 4)).ToArray();
            var d = Enumerable.Range(0, 4).Select(_ => (long)(rng.Next(-2, 3) is var v && v != 0 ? v : 1)).ToArray();
            var walks = SeventhMomentDegreeFourClaim.ClassWalkCubic(4, bonds, h, d);
            Assert.Equal(walks, SeventhMomentDegreeFourClaim.AnyGraphCubic(4, bonds, h, d));
            if (!walks.IsZero) nonzero++;
        }
        Assert.True(nonzero >= 6, $"{nonzero} of 12 not zero");
    }

    /// <summary>The fourth trace's part quadratic in the arrows, read off the generator with fields on a bond, on two ZZ bonds at a
    /// site and on a triangle, is 16 times −128·|t|²·δ_aδ_b − 64·Δ²·(δ_a² + δ_b²) per bond, times 4^(N−2), and −768·Δ_luΔ_lv·δ_uδ_v per
    /// two ZZ bonds at a site, times 4^(N−3), with nothing odd in the arrows.</summary>
    [Fact]
    public void FourthTrace_IsTheClosedForm()
    {
        Assert.All(W.FourthReadings, x => Assert.True(x.Holds, $"{x.Label}: {string.Join(", ", x.Coefficients)} against {x.Predicted}"));
        Assert.Equal(16 * (-128 * (BigInteger)5 * 1 * 2 - 64 * (BigInteger)9 * (1 + 4)), W.FourthReadings[0].Predicted);
        Assert.Equal(16 * (4 * (-64 * (BigInteger)4 * (1 + 4) - 64 * (BigInteger)9 * (1 + 1)) - 768 * (BigInteger)2 * -3 * 2 * -1),
            W.FourthReadings[1].Predicted);
    }

    /// <summary>The touch rule at one site of the time circle (the proof's §3): the height's part in s², a hopping bond's two hops and a hanging ZZ's two terms,
    /// read from the one-site maps (the rate part from the dissipator itself), against the claim at every reading.</summary>
    [Fact]
    public void TouchRule_OneSite_IsTheClaim()
    {
        Assert.All(W.TouchReadings, x => Assert.True(x.Holds,
            $"{x.Label}: height {x.Height}, ket {x.Ket}, bra {x.Bra} against {x.Claimed}; ZZ {x.ZzKet}, {x.ZzBra} (mixed {x.ZzMixed}) against {x.ClaimedZz}"));
        Assert.Equal(72, W.TouchReadings.Count);
        Assert.Contains(W.TouchReadings, x => x.KetHops == 2 && x.Height != new BigRational(1, 4));
        Assert.Contains(W.TouchReadings, x => x.KetHops == 1 && x.BraHops == 1);
        Assert.Contains(W.TouchReadings, x => x.KetHops == 2 && x.Letters['Z'].Ket != x.Letters['X'].Ket);
    }

    /// <summary>The letter rule at one site by hand, at w = 1/3 (docs/proofs/PROOF_TOUCH_RULE_LETTERS.md): on the side the loop
    /// changes, ½(1/9 + 4/9) + ε·2/9, so X and Y 5/18, Z 1/18, I ½; where the site jumps 1/3 + ε/6; a side left alone ½. A
    /// hopping bond's side is (X + Y)/4 and a ZZ bond's Z/4 of these, and X and Y less Z give I's ½ everywhere.</summary>
    [Fact]
    public void LetterRule_ByHand_AtOneThird_AndTheBondsAsLetters()
    {
        var third = new BigRational(1, 3);
        var half = new BigRational(1, 2);
        Assert.Equal((new BigRational(5, 18), half), SeventhMomentDegreeFourClaim.LetterAtOneSite('X', 2, 0, third));
        Assert.Equal((new BigRational(1, 18), half), SeventhMomentDegreeFourClaim.LetterAtOneSite('Z', 2, 0, third));
        Assert.Equal((half, half), SeventhMomentDegreeFourClaim.LetterAtOneSite('I', 2, 0, third));
        Assert.Equal((new BigRational(1, 6), new BigRational(1, 6)), SeventhMomentDegreeFourClaim.LetterAtOneSite('Z', 1, 1, third));
        Assert.Throws<ArgumentException>(() => SeventhMomentDegreeFourClaim.LetterAtOneSite('Q', 2, 0, third));
        foreach (var (kh, bh) in new[] { (0, 0), (2, 0), (0, 2), (1, 1) })
            foreach (var w in new[] { third, new BigRational(2, 7), new BigRational(3, 4) })
            {
                var x = SeventhMomentDegreeFourClaim.LetterAtOneSite('X', kh, bh, w);
                var y = SeventhMomentDegreeFourClaim.LetterAtOneSite('Y', kh, bh, w);
                var z = SeventhMomentDegreeFourClaim.LetterAtOneSite('Z', kh, bh, w);
                var i = SeventhMomentDegreeFourClaim.LetterAtOneSite('I', kh, bh, w);
                var hop = SeventhMomentDegreeFourClaim.TouchAtOneSite(kh, bh, w);
                var zz = SeventhMomentDegreeFourClaim.ZzAtOneSite(kh, bh, w);
                Assert.Equal((hop.Ket, hop.Bra), ((x.Ket + y.Ket) / 4, (x.Bra + y.Bra) / 4));
                Assert.Equal(zz, (z.Ket / 4, z.Bra / 4));
                Assert.Equal(i, (x.Ket + y.Ket - z.Ket, x.Bra + y.Bra - z.Bra));
            }
    }

    /// <summary>The claim's counts by hand at w = 1/3 (stretches 1/3 and 2/3): the changed side a quarter of 1/9 + 4/9, the
    /// other side ¼; at a site that jumps the height (1/27 + 8/27)/6 = 1/18 and 1/6 on each side; a hanging ZZ an eighth of (∮z)².</summary>
    [Fact]
    public void TouchRule_ByHand_AtOneThird_AndTheRatePartIsTheLetters()
    {
        var third = new BigRational(1, 3);
        var onKet = SeventhMomentDegreeFourClaim.TouchAtOneSite(2, 0, third);
        Assert.Equal((new BigRational(5, 36), new BigRational(5, 36), new BigRational(1, 4)), onKet);
        var onBra = SeventhMomentDegreeFourClaim.TouchAtOneSite(0, 2, third);
        Assert.Equal((new BigRational(5, 36), new BigRational(1, 4), new BigRational(5, 36)), onBra);
        var jumps = SeventhMomentDegreeFourClaim.TouchAtOneSite(1, 1, third);
        Assert.Equal((new BigRational(1, 18), new BigRational(1, 6), new BigRational(1, 6)), jumps);
        Assert.Throws<ArgumentException>(() => SeventhMomentDegreeFourClaim.TouchAtOneSite(1, 0, third));
        // a hanging ZZ: (∮z)²/8, the changed side (1/3 − 2/3)²/8 = 1/72 = 5/36 − 1/8, a side left alone 1/8, a site that jumps 1/24
        Assert.Equal((new BigRational(1, 72), new BigRational(1, 8)), SeventhMomentDegreeFourClaim.ZzAtOneSite(2, 0, third));
        Assert.Equal((new BigRational(1, 8), new BigRational(1, 8)), SeventhMomentDegreeFourClaim.ZzAtOneSite(0, 0, third));
        Assert.Equal((new BigRational(1, 24), new BigRational(1, 24)), SeventhMomentDegreeFourClaim.ZzAtOneSite(1, 1, third));
        // the rate part, read off the dissipator, is s·diag(1, 0, 0, −1) + 2δ·|Z⟩⟨I| on I, X, Y, Z
        foreach (var (cool, heat) in new[] { (5L, 1L), (2L, 3L) })
        {
            var g = SeventhMomentDegreeFourWitness.SiteRates(cool, heat);
            var s = new BigRational(cool + heat, 2);
            var d = new BigRational(cool - heat, 2);
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                {
                    BigRational want = (i, j) switch { (0, 0) => s, (3, 3) => -s, (3, 0) => 2 * d, _ => BigRational.Zero };
                    Assert.Equal(new GaussianRational(want, BigRational.Zero), g[i, j]);
                }
        }
    }

    /// <summary>Theorem 5 (vi): without hops the Kronecker sum gives Tr((2L + c)^m) for m = 1..9 exactly as the generator does,
    /// the seventh not zero on some reading.</summary>
    [Fact]
    public void HopFree_KroneckerSum_IsTheGenerator()
    {
        Assert.All(W.KroneckerReadings, x => Assert.True(x.Holds,
            $"{x.Label}: generator {string.Join(", ", x.Generator)}, Kronecker {string.Join(", ", x.Kronecker)}"));
        Assert.Contains(W.KroneckerReadings, x => !x.Kronecker[6].IsZero);
    }

    /// <summary>Theorem 5 (vi): T(7, 3) and T(4, 2) are (v)'s form and the fourth trace's form without hops, and the generator's
    /// where read; three ZZ bonds at a site, end to end and clusters with no site in common each not zero on some row.</summary>
    [Fact]
    public void HopFree_TopPart_IsTheFormAndTheGenerator()
    {
        Assert.All(W.TopReadings, x => Assert.True(x.Holds,
            $"{x.Label}: T(7,3) {x.Top7}, form {x.Terms.Total}, gen {x.Generator7}; T(4,2) {x.Top4}, form {x.Fourth}, gen {x.Generator4}"));
        Assert.Contains(W.TopReadings, x => x.Generator7 is BigInteger g && !g.IsZero);
        Assert.Contains(W.TopReadings, x => x.Generator4 is BigInteger g && !g.IsZero);
        Assert.Contains(W.TopReadings, x => !x.Terms.ThreeAtASite.IsZero);
        Assert.Contains(W.TopReadings, x => !x.Terms.EndToEnd.IsZero);
        Assert.Contains(W.TopReadings, x => !x.Terms.Disjoint.IsZero);
    }

    /// <summary>Theorem 5 (vi): the constants of (v) without hops as Taylor coefficients, one term alone at a time: three ZZ bonds
    /// at a site, the part odd in each of the three partners' arrows (the mean over their eight sign patterns, each weighted by
    /// its signs), 1290240·h·ΔΔΔ·δδδ at N = 4; one bond, 3584·Δ³·h_a·δ_b³ at N = 2; the fourth trace on one bond, −64·Δ²·δ_b².</summary>
    [Fact]
    public void HopFree_TopPart_GivesTheConstants()
    {
        var star = new[] { new B(0, 1, 0, 0, 2), new B(0, 2, 0, 0, -1), new B(0, 3, 0, 0, 3) };
        BigInteger odd = 0;
        foreach (var e in new[] { 1, -1 }.SelectMany(e1 => new[] { 1, -1 }.SelectMany(e2 => new[] { 1, -1 }.Select(e3 => (e1, e2, e3)))))
            odd += e.e1 * e.e2 * e.e3 * SeventhMomentDegreeFourClaim.HopFreeArrowTop(4, star, new long[] { 1, 0, 0, 0 },
                new long[] { 0, e.e1 * 1, e.e2 * 2, e.e3 * -1 }, 7);
        Assert.Equal(8 * 1290240 * (BigInteger)1 * 2 * -1 * 3 * 1 * 2 * -1, odd);
        var bond = new[] { new B(0, 1, 0, 0, 3) };
        Assert.Equal(3584 * (BigInteger)27 * 2 * 8,
            SeventhMomentDegreeFourClaim.HopFreeArrowTop(2, bond, new long[] { 2, 0 }, new long[] { 0, 2 }, 7));
        Assert.Equal(-64 * (BigInteger)9 * 4,
            SeventhMomentDegreeFourClaim.HopFreeArrowTop(2, bond, new long[] { 0, 0 }, new long[] { 0, 2 }, 4));
    }

    /// <summary>Theorem 5 (vi): for m = 3..11 the Kronecker trace has no part above degree ⌊m/2⌋ in the arrows, the top one is
    /// T(m, k), zero at m ≡ 1, 2 mod 4 and not zero at m ≡ 0, 3.</summary>
    [Fact]
    public void HopFree_EveryPower_HasTheTopPart()
    {
        Assert.All(W.PowerReadings, x => Assert.True(x.Holds, $"m = {x.M}: {string.Join(", ", x.Coefficients)} against {x.Top}"));
        Assert.All(W.PowerReadings.Where(x => x.M % 4 is 0 or 3), x => Assert.False(x.Top.IsZero, $"m = {x.M}"));
        Assert.All(W.PowerReadings.Where(x => x.M % 4 is 1 or 2), x => Assert.True(x.Coefficients[x.K].IsZero, $"m = {x.M}"));
    }

    /// <summary>ZZ reversed alone (Δ → −Δ) gives a Kronecker trace that misses the generator's: with fields it is no symmetry. ZZ and
    /// fields reversed together meet it, but that is the relabelling ξ ↦ −ξ of the sum, true of the Kronecker sum by itself; the
    /// third map on the generator, with hops, is the proof's gate's.</summary>
    [Fact]
    public void HopFree_DeltaReversed_MissesUnlessTheFieldsTurnToo()
    {
        var x = W.KroneckerReadings[0];
        var flipped = x.Bonds.Select(b => b with { Delta = -b.Delta }).ToArray();
        Assert.NotEqual(x.Generator[6], SeventhMomentDegreeFourClaim.HopFreeTrace(3, flipped, x.Fields, x.Cool, x.Heat, 7));
        Assert.Equal(x.Generator[6], SeventhMomentDegreeFourClaim.HopFreeTrace(3, flipped, x.Fields.Select(h => -h).ToArray(), x.Cool, x.Heat, 7));
    }

    /// <summary>Theorem 5 (v)'s form, its own monomials: on every graph reading, with every Δ reversed, the loop term stays and every
    /// other term changes sign (three ZZ letters, one or none); the loop not zero on some reading. The generator's side is the
    /// proof's gate's.</summary>
    [Fact]
    public void AnyGraph_TheLoopIsTheOnlyTermEvenInDelta()
    {
        foreach (var x in W.GraphReadings)
        {
            var flipped = x.Bonds.Select(b => b with { Delta = -b.Delta }).ToArray();
            var t = SeventhMomentDegreeFourClaim.AnyGraphCubicTerms(x.N, flipped, x.Fields, x.D);
            Assert.Equal(x.Terms.Triangles, t.Triangles);
            Assert.Equal(-x.Terms.Bonds, t.Bonds);
            Assert.Equal(-x.Terms.TwoBonds, t.TwoBonds);
            Assert.Equal(-x.Terms.ThreeAtASite, t.ThreeAtASite);
            Assert.Equal(-x.Terms.EndToEnd, t.EndToEnd);
            Assert.Equal(-x.Terms.Disjoint, t.Disjoint);
        }
        Assert.Contains(W.GraphReadings, x => !x.Terms.Triangles.IsZero);
    }

    [Fact]
    public void HopFree_RefusesAHop()
    {
        Assert.Throws<System.ArgumentException>(() => SeventhMomentDegreeFourClaim.HopFreeTrace(2, new[] { new B(0, 1, 1, 0, 2) },
            new long[] { 1, 0 }, new long[] { 1, 1 }, new long[] { 0, 0 }, 7));
        Assert.Throws<System.ArgumentException>(() => SeventhMomentDegreeFourClaim.HopFreeArrowTop(2, new[] { new B(0, 1, 0, 1, 2) },
            new long[] { 1, 0 }, new long[] { 1, 1 }, 7));
    }

    [Fact]
    public void BadInput_Throws()
    {
        Assert.Throws<System.ArgumentException>(() => SeventhMomentDegreeFourClaim.SeventhDegreeFour(3, new[] { new B(0, 3, 1, 0, 0) }, new long[] { 1, 1, 1 }, new long[] { 0, 0, 0 }));
        Assert.Throws<System.ArgumentException>(() => SeventhMomentDegreeFourClaim.SeventhDegreeFour(3, new[] { new B(0, 1, 1, 0, 0) }, new long[] { 1, 1 }, new long[] { 0, 0, 0 }));
    }
}
