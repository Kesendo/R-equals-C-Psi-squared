using System.Numerics;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using RCPsiSquared.Diagnostics.Knowledge;
using Xunit;
using W = RCPsiSquared.Diagnostics.Foundation.IsingChainCascadeWitness;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>From-below pins for <see cref="IsingChainCascadeWitness"/> and <see cref="IsingChainCascadeClaim"/>
/// (<c>experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md</c>). All comparisons are exact except the order in which the integral of (3) falls onto the fraction.</summary>
public class IsingChainCascadeWitnessTests
{
    private static Dictionary<int, BigInteger> Field(int site, int size = 1) => new() { [site] = size };

    // Theorem 1 at lengths up to the 64 sites a mask holds, and at N = 3 on every pattern of vanishing couplings. One sign
    // turned, or a Z field one site before the last, leaves strings in the commutator, so the zero can fail.
    [Fact]
    public void The_Element_Commutes_And_Is_Lit_At_Every_Length_And_Every_Pattern_Of_Zeros()
    {
        foreach (int n in new[] { 1, 2, 3, 4, 7, 16, 33, 63, 64 })
        {
            var r = W.ReadElement(W.Uneven(n));
            Assert.True(r.Holds, r.ToString());
            Assert.Equal(n + 1, r.Strings);
            // turning the last sign leaves only T_{N−1}; the inner field is felt by the last two strings
            Assert.Equal((1, n > 1 ? 2 : 0), (r.LeftWithASignTurned, r.LeftWithAnInnerField));
        }
        // the other two readings can say no as well: T₀ commutes with Y₀, and Z₀ commutes with Z₀Z₁, so (Z₀ + Z₀Z₁)² is no number
        var c3 = W.Uneven(3); var withT0 = W.Element(c3); withT0[W.Place(1, 3)] = 1;
        Assert.False(W.ReadElement(c3, withT0).Lit);
        Assert.False(W.ReadElement(c3, new() { [new PauliMask(0, 1)] = 1, [new PauliMask(0, 3)] = 1 }).SquareIsScalar);
        var full = W.Uneven(3); var lengths = new HashSet<int>();
        for (int m = 0; m < 64; m++)
        {
            BigInteger Keep(BigInteger x, int bit) => (m >> bit & 1) == 1 ? x : 0;
            var c = new W.Chain(full.J.Select((x, i) => Keep(x, i)).ToArray(), full.H.Select((x, i) => Keep(x, 2 + i)).ToArray(), Keep(full.A, 5), 5);
            var r = W.ReadElement(c);
            Assert.True(r.Holds, $"pattern {m}: {r}");
            lengths.Add(r.Strings);
        }
        Assert.Equal(new[] { 1, 2, 3, 4 }, lengths.Order());
    }

    // The matrix read off the commutators is (1), its null space with the light on T₀ is W's line, and what the light
    // reaches is all 2N directions across W; light along Z on the first site reaches all 2N + 1 with the end field and
    // misses one, S_N, without it. Held against another chain's couplings, neither (1) nor (2) is met.
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(5)]
    [InlineData(12)]
    public void The_Hopping_Matrix_Read_Off_The_Commutators_Has_W_As_Its_Only_Null_Vector(int n)
    {
        var r = W.ReadHopping(W.Uneven(n));
        Assert.True(r.IsFormulaOne);
        Assert.Equal((1, true), (r.NullDimension, r.NullVectorIsW));
        Assert.Equal((2 * n, 2 * n + 1), (r.ReachedFromT0, r.ReachedFromS0));
        var open = W.ReadHopping(W.Uneven(n, endField: false));
        Assert.Equal((1, true, 2 * n, 2 * n), (open.NullDimension, open.NullVectorIsW, open.ReachedFromT0, open.ReachedFromS0));
        var other = W.ReadHopping(W.Uneven(n), written: W.Equal(n));
        Assert.Equal((false, false), (other.IsFormulaOne, other.NullVectorIsW));
        Assert.Throws<ArgumentException>(() => W.ReadHopping(W.Uneven(n), written: W.Uneven(n + 1)));
        // a Z field before the last site takes the commutator out of the 2N + 1 strings; the one on the last site does not
        if (n > 1) Assert.Null(W.MeasuredHopping(W.Uneven(n), Field(n - 2)));
        Assert.NotNull(W.MeasuredHopping(W.Uneven(n), Field(n - 1)));
    }

    // The even sums as an operator identity on all 4^N strings, for light along Y and along Z on the first site. On odd
    // products the damping is the other way round and every string differs; a Z field inside breaks the form.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(5)]
    public void On_Even_Products_L_Is_One_Particles_Matrix_On_Each_Factor(int n)
    {
        int all = 1 << (2 * n);
        foreach (bool end in new[] { true, false })
            foreach (int jump in new[] { 0, 1 })
            {
                var c = W.Uneven(n, end);
                Assert.Equal(new W.OneParticleReading(n, all, 0), W.ReadOneParticleForm(c, jump));
                Assert.Equal(new W.OneParticleReading(n, all, all), W.ReadOneParticleForm(c, jump, odd: true));
                Assert.Equal(all / 2, W.ReadOneParticleForm(c, jump, zFields: Field(0)).Misses);   // the strings that anticommute with Z₀
                Assert.Throws<ArgumentException>(() => W.ReadOneParticleForm(c, jump, zFields: Field(n - 1)));
            }
    }

    // Both ends exactly: (1, 1) for the lit end with and without the end field, (1, 0) for the other two lights with it and
    // (1, 1) at a = 0. More Z field on the last site only changes a: held against the W of the old a the far 1 is a bound and
    // is not called exact, held against its own W it is.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void The_Two_Ends_Under_Three_Lights(int n)
    {
        foreach (var (jumps, end, far) in new[]
        {
            (W.YOnTheFirst, true, 1), (W.YOnTheFirst, false, 1), (W.ZOnTheFirst, true, 0), (W.ZOnTheFirst, false, 1),
            (W.YOnEvery(n), true, 0), (W.YOnEvery(n), false, 1),
        })
        {
            var e = W.CountEnds(W.Uneven(n, end), jumps);
            Assert.True(e.Exact, e.ToString());
            Assert.Equal(new W.EndCounts(1, far, far == 1), e);
        }
        // two ends of more than one dimension are bounds only, W or not: here the first bond is off
        var loose = W.CountEnds(W.Uneven(n) with { J = W.Uneven(n).J.Select((x, k) => k == 0 ? 0 : x).ToArray() }, W.YOnTheFirst);
        Assert.True(loose.WAtTheFarEnd && loose.NearUpper > 1 && loose.NearUpper == loose.FarUpper && !loose.Exact, loose.ToString());
        Assert.False(new W.EndCounts(2, 0, false).Exact);
        var chain = W.Uneven(n);
        Assert.Equal(new W.EndCounts(1, 1, false), W.CountEnds(chain, W.YOnTheFirst, Field(n - 1)));
        Assert.False(new W.EndCounts(1, 1, false).Exact);
        Assert.Equal(new W.EndCounts(1, 1, true), W.CountEnds(chain with { A = chain.A + 1 }, W.YOnTheFirst));
    }

    // Theorem 2 on every choice of sites before the last and of signs, fields of different sizes or as large as the bond,
    // with and without the end field: 4(3^(N−1) − 1) rows, each another H, each (1, 0) exactly. And its hypothesis is needed: without a
    // transverse field on site 0 a Z field there leaves W at the far end.
    [Theory]
    [InlineData(2, 8)]
    [InlineData(3, 32)]
    [InlineData(4, 104)]
    [InlineData(5, 320)]
    public void A_Z_Field_Before_The_Last_Site_Empties_The_Far_End(int n, int rows)
    {
        Assert.Equal((rows, rows, 0), W.ReadBrokenRows(n));
        var cut = W.CountEnds(W.CutAtSiteZero(n), W.YOnTheFirst, Field(0));
        Assert.Equal(new W.EndCounts(1, 1, true), cut);
        Assert.False(W.CountEnds(W.Uneven(n), W.YOnTheFirst, Field(0)).WAtTheFarEnd);
    }

    // The coefficient of ε² is one positive fraction from two linear systems, each read as a product and as a square. With
    // the end field both systems have C(2N + 1, 2s + 2) unknowns, a product of 2s + 2 strings being up to a factor the
    // product of the other 2(N − s) − 1. At a = 0 nothing hops to or from S_N, W is that string alone, and the strings
    // reached from VW all keep it: C(2N, 2s + 1).
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void The_Shift_Is_One_Positive_Fraction_On_Both_Routes(int n)
    {
        foreach (var c in new[] { W.Uneven(n), W.Uneven(n, endField: false), W.Equal(n), W.Equal(n, endField: false) })
            for (int s = 0; s < n - 1; s++)
            {
                var r = W.ReadShift(c, s);
                Assert.True(r.AllEqual, $"N = {n}, s = {s}: {r.OnStrings} {r.OnStringsAsSquare} {r.OnTheChain} {r.OnTheChainAsSquare}");
                Assert.Equal(1, r.OnStrings.Sign);
                Assert.False((r with { OnStringsAsSquare = 0 }).AllEqual || (r with { OnTheChain = 0 }).AllEqual || (r with { OnTheChainAsSquare = 0 }).AllEqual);
                static int Choose(int m, int k) { int b = 1; for (int i = 1; i <= k; i++) b = b * (m + 1 - i) / i; return b; }
                Assert.Equal(c.A.IsZero ? Choose(2 * n, 2 * s + 1) : Choose(2 * n + 1, 2 * s + 2), r.StringUnknowns);
                Assert.Equal(Choose(2 * n + 1, 2 * s + 2), r.ChainUnknowns);
            }
    }

    // The same fractions by another route, sharing the second-order formula alone: on dense matrices over the rationals
    // (sympy), ρ stacked row by row, K = −i(H⊗1 − 1⊗Hᵀ) + γ(Y₀⊗Y₀ᵀ − 1) + 2γ, W the null vector of K, V = −i(Z_s⊗1 − 1⊗Z_s),
    // K u = VW, ⟨VW, u⟩/⟨W, W⟩; no strings and no formula (2).
    [Theory]
    [InlineData(false, 2, true, 0, "980", "160859")]
    [InlineData(false, 2, false, 0, "490", "1013")]
    [InlineData(true, 2, true, 0, "20250", "2129197")]
    [InlineData(true, 2, false, 0, "250", "587")]
    [InlineData(false, 3, true, 0, "14560", "1038841")]
    [InlineData(false, 3, true, 1, "2373330128000", "4085837211063301")]
    [InlineData(false, 3, false, 0, "23030", "38011")]
    [InlineData(false, 3, false, 1, "35146729318750", "35080584439111")]
    [InlineData(true, 3, true, 0, "32268375", "1842349007")]
    [InlineData(true, 3, true, 1, "7472287806236156250", "5497654519776013889929")]
    [InlineData(true, 3, false, 0, "40250", "78307")]
    [InlineData(true, 3, false, 1, "153195793375000", "136145857004631")]
    public void The_Shift_Meets_Dense_Matrices_Over_The_Rationals(bool equal, int n, bool end, int s, string numerator, string denominator) =>
        Assert.Equal(new BigRational(BigInteger.Parse(numerator), BigInteger.Parse(denominator)), W.ReadShift(equal ? W.Equal(n, end) : W.Uneven(n, end), s).OnStrings);

    // The elimination under the shift against the library's own on small integer systems, holes and signs included, and its
    // refusal of a singular one.
    [Fact]
    public void The_Sparse_Elimination_Meets_The_Dense_One()
    {
        var rng = new Random(1);
        for (int trial = 0, solved = 0; solved < 40; trial++)
        {
            Assert.True(trial < 400);
            int n = 1 + trial % 7; var entries = new List<(int, int, BigInteger)>(); var a = new BigRational[n, n]; var b = new BigRational[n, 1]; var rhs = new BigInteger[n];
            for (int i = 0; i < n; i++)
            {
                rhs[i] = rng.Next(-9, 10); b[i, 0] = rhs[i];
                for (int j = 0; j < n; j++) { BigInteger x = rng.Next(3) == 0 ? 0 : rng.Next(-9, 10); a[i, j] = x; if (!x.IsZero) entries.Add((i, j, x)); }
            }
            if (BigRationalLinearAlgebra.Nullspace(a).Count > 0) { Assert.Throws<InvalidOperationException>(() => W.Solve(n, entries, rhs)); continue; }
            var dense = BigRationalLinearAlgebra.Solve(a, b);
            Assert.Equal(Enumerable.Range(0, n).Select(i => dense[i, 0]), W.Solve(n, entries, rhs));
            solved++;
        }
        Assert.Throws<InvalidOperationException>(() => W.Solve(2, new (int, int, BigInteger)[] { (0, 0, 1), (0, 1, 2), (1, 0, 2), (1, 1, 4) }, new BigInteger[] { 1, 1 }));
    }

    // Formula (3) as the page writes it, orthonormal directions, determinant and integral, in floats. The distance to the
    // fraction falls with the derived order: Simpson's own 4 at s = 0 and 4s + 2 = 6 at s = 1.
    [Theory]
    [InlineData(0, 4)]
    [InlineData(1, 6)]
    public void The_Integral_Falls_Onto_The_Fraction_With_The_Derived_Order(int s, int order)
    {
        foreach (var c in new[] { W.Equal(3), W.Uneven(3) })
        {
            var r = W.ReadIntegral(c, s, 36, 1800);
            Assert.Equal(order, r.ExpectedOrder);
            Assert.True(Math.Abs(r.Order - order) < 0.1, r.ToString());
            // what the cut at T leaves out does not reach the distance the order is read from
            Assert.True(Math.Abs(r.Tail) < 1e-3 * Math.Abs(r.Fine - r.Fraction), r.ToString());
        }
        // the one rate at which the order at s = 0 is not 4: (2γ)² = 8h₀²/w₀, here 36 = 8·4/(8/9)
        var at = new W.Chain(new BigInteger[] { 1 }, new BigInteger[] { 2, 1 }, 1, 6);
        Assert.Equal(new BigRational(4, 81), W.ReadShift(at, 0).OnStrings);
        Assert.True(W.ReadIntegral(at, 0, 24, 1200).Order > 5.5);
        Assert.True(Math.Abs(W.ReadIntegral(at with { TwoGamma = 5 }, 0, 24, 1200).Order - 4) < 0.1);
    }

    [Fact]
    public void The_Claim_Stands_On_F158_And_Holds_The_Six_Site_Example()
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.Get<IsingChainCascadeClaim>();
        Assert.Equal(Tier.Tier1Derived, claim.Tier);
        Assert.Same(registry.Get<PalindromeTwoEndCountClaim>(), claim.TwoEndCount);
        Assert.Contains("THE_CASCADE_ON_THE_ISING_CHAIN.md", claim.Anchor);
        // compute/MirrorWorld/instruments/ENDCOUNT.md: 100·ZIIIII + 30·YZIIII + 9·YXZIII, X and Y exchanged on the first site.
        // That row has no transverse field from site 2 on and a Z field of 3 there, which the cut leaves free
        BigInteger[] j = { 10, 10, 10, 10, 10 }, h = { 3, 3, 0, 0, 0, 0 };
        Assert.Equal(new BigInteger[] { 100, 30, 9, 0, 0, 0, 0 }, IsingChainCascadeClaim.Coefficients(j, h, 0));
        var row = new W.Chain(j, h, 0, 2);
        Assert.Empty(W.Commutator(W.Hamiltonian(row, Field(2, 3)), W.Element(row)));
        Assert.NotEmpty(W.Commutator(W.Hamiltonian(row, Field(1, 3)), W.Element(row)));
        // cut at the last site: the end field, 7, multiplies nothing
        Assert.Equal(new BigInteger[] { 100, 30, 27, 0 }, IsingChainCascadeClaim.Coefficients(new BigInteger[] { 10, 10 }, new BigInteger[] { 3, 9, 0 }, 7));
        Assert.Throws<ArgumentException>(() => IsingChainCascadeClaim.Coefficients(j, h.Take(5).ToArray(), 0));
    }

    [Fact]
    public void The_Object_Says_What_It_Read_And_Refuses_What_It_Cannot()
    {
        var w = new IsingChainCascadeWitness(3);
        Assert.Contains("at 7/7 lengths up to 64 sites", w.Summary);
        Assert.Contains("in 32/32 rows at N = 3", w.Summary);
        Assert.Contains("in 8/8 rows", w.Summary);
        Assert.Equal(7, w.Children.Count());
        foreach (var node in w.Children) { Assert.NotEmpty(node.Children); Assert.All(node.Children, x => Assert.NotEmpty(x.Summary)); }
        var ends = w.Children.Single(x => x.DisplayName.StartsWith("the two ends")).Children.Select(x => x.Summary).ToList();
        Assert.Equal(new[] { "(1, 1), exact", "(1, 1), exact", "(1, 0), exact", "(1, 0), exact", "(1, 1), exact", "(1, 0), exact", "(1, 1), exact", "(1, 1), exact" },
            ends.Select(x => x[..13]));
        Assert.Contains("in 32 of 32 rows, 32 different H", ends[2]);
        string Line(string group, string row) => w.Children.Single(x => x.DisplayName.StartsWith(group)).Children.Single(x => x.DisplayName == row).Summary;
        Assert.EndsWith("controls, strings left: 1 with the last sign of (2) turned, 2 with a Z field on site 1", Line("the element", "N = 3"));
        Assert.EndsWith("light on T₀ reaches 8 directions and spares 1, light along Z on the first site, on S₀, reaches 9 and spares 0", Line("the hopping chain", "N = 4"));
        Assert.StartsWith("of all 64 Pauli strings L differs from that on 0, with light along Z on the first site on 0; controls: on 64 ", Line("L on a product", "N = 3"));
        Assert.StartsWith("0.01401561933, a fraction of 5 digits over 7; solved on 21 strings and on 21 sets", Line("the shift", "uneven, s = 0"));
        Assert.Throws<ArgumentOutOfRangeException>(() => new IsingChainCascadeWitness(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new IsingChainCascadeWitness(IsingChainCascadeWitness.MaxN + 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.ReadShift(W.Uneven(3), 2));
        Assert.Throws<ArgumentException>(() => W.ReadShift(W.CutAtSiteZero(3), 1));
        Assert.Throws<ArgumentException>(() => W.ReadShift(W.Uneven(3) with { J = new BigInteger[] { 7, 0 } }, 1));
        Assert.Throws<ArgumentException>(() => W.ReadShift(W.Uneven(3) with { TwoGamma = -5 }, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.ReadIntegral(W.Uneven(3), 1, 24, 101));
        // a string holds 64 sites, and a field stands on a site of the chain
        Assert.Throws<ArgumentOutOfRangeException>(() => W.ReadElement(W.Uneven(65)));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.Hamiltonian(W.Uneven(3), Field(3)));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.CountEnds(W.Uneven(IsingChainCascadeWitness.MaxN + 1), W.YOnTheFirst));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.ReadOneParticleForm(W.Uneven(7)));
        Assert.Throws<ArgumentOutOfRangeException>(() => W.ReadOneParticleForm(W.Uneven(3), jumpPlace: 2));
    }
}
