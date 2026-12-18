using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using B = RCPsiSquared.Core.Symmetry.FluxAreaFifthMomentClaim.Bond;
using T = RCPsiSquared.Core.Symmetry.ThermalThirdMomentClaim.Term;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live lab for <see cref="SeventhMomentDegreeFourClaim"/> (Theorem 1 of
/// <c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md</c>, Theorem 2 of <c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING.md</c>; F137): the part of degree four in the rates of
/// Tr((2L + c)⁷), read from the generator in exact Gaussian integers (<see cref="ExactThermalGenerator"/>) against the
/// claim's sum over the triangles, and the whole trace against the two closed forms together.
///
/// <para>The road: 2L + c = A + B with A the generator at zero rates and B its part linear in the rates. The part of
/// degree four of Tr((A + B)⁷) is the sum of the 35 words with four letters B and three letters A; seven being prime,
/// each word has seven distinct rotations, and the classes are the five necklaces A·B^g₁·A·B^g₂·A·B^g₃ with the gaps
/// (4, 0, 0), (3, 1, 0), (3, 0, 1), (2, 2, 0), (2, 1, 1), so the part is 7 times the sum of their traces. The proof's
/// gate scales the rates and solves a small linear system instead, and its fit and walk sum are other roads again.</para>
///
/// <para>The rows, at N = 3 and 4: the two recorded values (F137's temperature gradient, 430080, and the transport
/// proof's triangle with unequal weights, 322560, both all of degree four), a triangle with DM and ZZ, a site hanging
/// on a triangle by a hopping bond with ZZ to another corner, two triangles sharing an edge, the complete graph on four
/// sites (four triangles); three settings where the part is zero (a ring of four with no triangle, one ratio on every
/// site, flux 0); and two controls that leave the class, whose whole trace must miss the closed forms together. Read
/// there: 3·X₀X₁ moves the part of degree four off the sum over the triangles, while a Z field 3 on one site leaves it
/// on it and adds parts of odd degree to the trace.</para>
///
/// <para>Theorem 4 of the proof, with Z fields: every speaking and silent row read again with a field on every site
/// keeps its part of degree four (<see cref="FieldReadings"/>; degree six, zero with or without fields, is the proof's
/// gate's), and on two triangles without ZZ the part of
/// Tr((2L + c)⁷) cubic in the arrows, read off eight rate points γ↓ = S + x·D, γ↑ = S − x·D by exact interpolation in
/// x, is <see cref="SeventhMomentDegreeFourClaim.FieldCubicCoefficient"/>·D₀D₁D₂ with no part even in x and none of
/// degree five or seven (<see cref="CubicReadings"/>).</para>
///
/// <para>Theorem 5, ZZ and fields: on a bond and on two triangles with ZZ the generator's part cubic in the arrows against
/// <see cref="SeventhMomentDegreeFourClaim.ClassWalkCubic"/>, the sum over walks on the classes I, Z and C of the sites,
/// no generator (<see cref="WalkReadings"/>); on graphs of two to five sites the closed form by the bonds the walks touch,
/// <see cref="SeventhMomentDegreeFourClaim.AnyGraphCubic"/>, against the walks and, on the walk readings, against the generator
/// (<see cref="GraphReadings"/>), with its fourth-trace piece, the part of Tr((2L + c)⁴) quadratic in the arrows, read off the
/// generator (<see cref="FourthReadings"/>); and the frame of Theorem 4 (c): the part cubic in the arrows of
/// Im Tr((2L + c)⁶) on each coherence order d against the frame's constants (<see cref="FrameReadings"/>).</para>
///
/// <para>Theorem 5 (vi), without hops: the Kronecker sum's traces of every power to nine against the generator
/// (<see cref="KroneckerReadings"/>); its part of top degree in the arrows, T(7, 3) and T(4, 2), against (v)'s form and the
/// fourth trace's form on graphs of three to six sites and against the generator where read (<see cref="TopReadings"/>); and
/// for m = 3..11 the Kronecker trace split by degree in the arrows, the top one T(m, k) (<see cref="PowerReadings"/>).</para>
///
/// <para>The touch rule at one site of the time circle (the proof's §3): the height's part in s², a hopping bond's two hops,
/// a hanging ZZ's two terms and a Pauli term's two insertions of each letter on the ket and on the bra, read from the one-site
/// maps on the letters and integrated over the placements, against <see cref="SeventhMomentDegreeFourClaim.TouchAtOneSite"/>,
/// <see cref="SeventhMomentDegreeFourClaim.ZzAtOneSite"/> and <see cref="SeventhMomentDegreeFourClaim.LetterAtOneSite"/> at four
/// positions of the loop's hops (each count a polynomial of degree at most three in the position)
/// (<see cref="TouchReadings"/>).</para></summary>
public sealed class SeventhMomentDegreeFourWitness : IInspectable
{
    public sealed record Row(string Label, int N, IReadOnlyList<B> Bonds, IReadOnlyList<long> Cool, IReadOnlyList<long> Heat,
        BigInteger? RecordedTrace = null, IReadOnlyList<T>? Extra = null)
    {
        /// <summary>A control: H carries a term outside the class, and the closed form of the bonds alone must miss.</summary>
        public bool IsControl => Extra is not null;
    }

    public sealed record Reading(Row Row, BigInteger DegreeFour, BigInteger Trace, BigInteger Law, BigInteger WholeLaw)
    {
        /// <summary>The generator's part of degree four equals the sum over the triangles, the whole trace equals the
        /// closed forms of degree two and four together, and the recorded value where there is one; a control's whole
        /// trace is not zero and misses the closed forms together (its part of degree four may or may not miss: the Z
        /// field below leaves it at the sum over the triangles, Theorem 4, and adds parts of odd degree).</summary>
        public bool Holds => Row.IsControl
            ? Trace != WholeLaw && !Trace.IsZero
            : DegreeFour == Law && Trace == WholeLaw && (Row.RecordedTrace is not BigInteger r || Trace == r);

        public bool DegreeFourMisses => DegreeFour != Law;
    }

    public static IReadOnlyList<Row> Rows { get; } = BuildRows();

    private static IReadOnlyList<Row> BuildRows()
    {
        var unit = new[] { new B(0, 1, 1, 0, 0), new B(1, 2, 1, 0, 0), new B(2, 0, 0, 1, 0) };
        var skew = new[] { new B(0, 1, 1, 0, 0), new B(1, 2, 1, 1, 0), new B(2, 0, 0, 2, 0) };
        var dmZZ = new[] { new B(0, 1, 2, 1, 3), new B(1, 2, 1, -2, -1), new B(2, 0, 3, 1, 2) };
        var hanging = new[] { new B(0, 1, 1, 1, 0), new B(1, 2, 2, 0, 1), new B(2, 0, 0, 1, 0), new B(3, 0, 1, -1, 0), new B(3, 2, 0, 0, 2) };
        var shared = new[] { new B(0, 1, 1, 0, 2), new B(1, 2, 2, 1, 0), new B(2, 0, 0, 1, -1), new B(1, 3, 1, 2, 1), new B(3, 2, 2, -1, 0) };
        var k4 = new[]
        {
            new B(0, 1, 1, 2, 1), new B(0, 2, 2, -1, -2), new B(0, 3, 1, 1, 3),
            new B(1, 2, 3, 1, 2), new B(3, 1, -1, 2, -1), new B(2, 3, 2, 3, 4),
        };
        var ring = new[]
        {
            new B(0, 1, 1, 0, 3), new B(1, 2, 2, 1, -1), new B(2, 3, 1, -1, 2), new B(3, 0, 0, 2, 5),
            new B(0, 2, 0, 0, 7), new B(1, 3, 0, 0, -4),
        };
        var real = new[] { new B(0, 1, 1, 0, 1), new B(1, 2, 2, 0, 0), new B(2, 0, 3, 0, 2) };
        long[] c4 = { 2, 1, 3, 1 }, h4 = { 1, 3, 1, 2 };
        return new[]
        {
            new Row("F137's temperature gradient on the unit triangle, γ↓ = 2(n̄ + 1), γ↑ = 2n̄, n̄ = (1, 2, 3): 430080, all of degree four", 3, unit,
                new long[] { 4, 6, 8 }, new long[] { 2, 4, 6 }, 430080 * (BigInteger)128),
            new Row("hoppings 1, 1 + i, 2i at γ↓ = (3, 5, 2), γ↑ = γ↓ − 2: 322560, all of degree four", 3, skew,
                new long[] { 3, 5, 2 }, new long[] { 1, 3, 0 }, 322560 * (BigInteger)128),
            new Row("a triangle with DM on every bond and ZZ 3, −1, 2", 3, dmZZ, new long[] { 3, 1, 4 }, new long[] { 1, 5, 2 }),
            new Row("a triangle with a site hanging on corner 0 by a hopping bond and ZZ to corner 2", 4, hanging, c4, h4),
            new Row("two triangles sharing the edge 1–2, ZZ on three bonds", 4, shared, new long[] { 3, 1, 2, 1 }, new long[] { 1, 2, 4, 3 }),
            new Row("the complete graph on four sites: four triangles, complex hoppings, six ZZ", 4, k4, c4, h4),
            new Row("a ring of four with flux and ZZ on its edges and diagonals, no triangle: degree four zero", 4, ring, c4, h4),
            new Row("one ratio on every site of the complete graph: every ω zero, the whole trace zero", 4, k4,
                new long[] { 2, 4, 6, 8 }, new long[] { 1, 2, 3, 4 }, BigInteger.Zero),
            new Row("flux 0 (real hoppings 1, 2, 3) with ZZ, three ratios: degree four zero", 3, real, new long[] { 2, 1, 3 }, new long[] { 1, 3, 1 }),
            new Row("control: the triangle with DM and ZZ and a Z field 3 on site 0", 3, dmZZ, new long[] { 3, 1, 4 }, new long[] { 1, 5, 2 },
                Extra: new[] { new T("ZII", 3) }),
            new Row("control: the triangle with DM and ZZ and 3·X₀X₁ (the excitation number not conserved)", 3, dmZZ, new long[] { 3, 1, 4 }, new long[] { 1, 5, 2 },
                Extra: new[] { new T("XXI", 3) }),
        };
    }

    /// <summary>The five necklaces of three A and four B, as the gaps of B between the three A.</summary>
    public static IReadOnlyList<(int, int, int)> Necklaces { get; } = new[] { (4, 0, 0), (3, 1, 0), (3, 0, 1), (2, 2, 0), (2, 1, 1) };

    public IReadOnlyList<Reading> Readings { get; }

    /// <summary>A row read without and with a Z field on every site (h_l = ±(l + 1), alternating).</summary>
    public sealed record FieldReading(Row Row, Reading Bare, Reading Lit)
    {
        public bool KeepsDegreeFour => Lit.DegreeFour == Bare.DegreeFour;
        public bool MovesTrace => Lit.Trace != Bare.Trace;
    }

    /// <summary>The coefficients c₀..c₇ of Tr((2L + c)⁷) as a polynomial in x at γ↓ = S + x·D, γ↑ = S − x·D, with fields.</summary>
    public sealed record CubicReading(string Label, IReadOnlyList<B> Bonds, IReadOnlyList<long> Fields, IReadOnlyList<long> D,
        IReadOnlyList<BigInteger> Coefficients, BigInteger? Predicted, BigInteger Walks)
    {
        /// <summary>The cubic coefficient is Theorem 5's sum over the walks on the classes (no generator), and, where no
        /// bond carries ZZ, Theorem 4 (c)'s closed form (null otherwise); nothing even in x, nothing of degree five or seven.</summary>
        public bool Holds => (Predicted is not BigInteger p || Coefficients[3] == p) && Coefficients[3] == Walks
            && Enumerable.Range(0, 8).All(k => k == 1 || k == 3 || Coefficients[k].IsZero);
    }

    /// <summary>The frame of Theorem 4 (c): the part cubic in the arrows of Im Tr((2L + c)⁶) on each coherence order
    /// d = p − q (the union of the joint-popcount blocks with p − q = d), against 64·<see cref="SeventhMomentDegreeFourClaim.FrameSixthConstant"/>·Re(loop)·D₀D₁D₂.</summary>
    public sealed record FrameReading(string Label, IReadOnlyDictionary<int, BigInteger> ImCubic, IReadOnlyDictionary<int, BigInteger> Predicted)
    {
        public bool Holds => ImCubic.All(kv => kv.Value == Predicted[kv.Key]);
    }

    public IReadOnlyList<FieldReading> FieldReadings { get; }
    public IReadOnlyList<CubicReading> CubicReadings { get; }
    public IReadOnlyList<CubicReading> WalkReadings { get; }
    public IReadOnlyList<FrameReading> FrameReadings { get; }

    /// <summary>Theorem 5 (v): the closed form on a graph against the walks on the classes, and against the generator where
    /// one was read.</summary>
    public sealed record GraphReading(string Label, int N, IReadOnlyList<B> Bonds, IReadOnlyList<long> Fields, IReadOnlyList<long> D,
        SeventhMomentDegreeFourClaim.CubicTerms Terms, BigInteger Walks, BigInteger? Generator)
    {
        public BigInteger Form => 128 * Terms.Total;
        public bool Holds => Form == Walks && (Generator is not BigInteger g || g == Form);
    }

    public IReadOnlyList<GraphReading> GraphReadings { get; }

    /// <summary>Theorem 5 (v), its fourth-trace piece: the coefficients c₀..c₄ of Tr((2L + c)⁴) as a polynomial in x at
    /// γ↓ = S + x·D, γ↑ = S − x·D, with fields, against 16·<see cref="SeventhMomentDegreeFourClaim.FourthArrowQuadratic"/>.</summary>
    public sealed record FourthReading(string Label, IReadOnlyList<B> Bonds, IReadOnlyList<long> Fields, IReadOnlyList<long> D,
        IReadOnlyList<BigInteger> Coefficients, BigInteger Predicted)
    {
        public bool Holds => Coefficients[2] == Predicted && Coefficients[1].IsZero && Coefficients[3].IsZero;
    }

    public IReadOnlyList<FourthReading> FourthReadings { get; }

    /// <summary>Theorem 5 (vi): without hops, Tr((2L + c)^m) for m = 1..9 by the Kronecker sum
    /// (<see cref="SeventhMomentDegreeFourClaim.HopFreeTrace"/>, no generator) against the generator's.</summary>
    public sealed record KroneckerReading(string Label, IReadOnlyList<B> Bonds, IReadOnlyList<long> Fields, IReadOnlyList<long> Cool,
        IReadOnlyList<long> Heat, IReadOnlyList<BigInteger> Generator, IReadOnlyList<BigInteger> Kronecker)
    {
        public bool Holds => Generator.SequenceEqual(Kronecker);
    }

    /// <summary>Theorem 5 (vi): the part of top degree k in the arrows without hops, T(7, 3) and T(4, 2)
    /// (<see cref="SeventhMomentDegreeFourClaim.HopFreeArrowTop"/>), against (v)'s form and the fourth trace's form, and against
    /// the generator's coefficients in Tr((2L + c)⁷) and Tr((2L + c)⁴) where one was read.</summary>
    public sealed record TopReading(string Label, int N, IReadOnlyList<B> Bonds, IReadOnlyList<long> Fields, IReadOnlyList<long> D,
        BigInteger Top7, SeventhMomentDegreeFourClaim.CubicTerms Terms, BigInteger Top4, BigInteger Fourth,
        BigInteger? Generator7, BigInteger? Generator4)
    {
        public bool Holds => Top7 == Terms.Total && Top4 == Fourth
            && (Generator7 is not BigInteger g7 || g7 == 128 * Top7) && (Generator4 is not BigInteger g4 || g4 == 16 * Top4);
    }

    /// <summary>Theorem 5 (vi): for one power m, the coefficients in x of the Kronecker trace at γ↓ = S + x·D, γ↑ = S − x·D,
    /// none above k = ⌊m/2⌋, the top one 2^m·T(m, k), zero at m ≡ 1, 2 mod 4.</summary>
    public sealed record PowerReading(int M, IReadOnlyList<BigInteger> Coefficients, BigInteger Top)
    {
        public int K => M / 2;
        public bool Holds => Coefficients.Skip(K + 1).All(c => c.IsZero) && Coefficients[K] == BigInteger.Pow(2, M) * Top
            && (M % 4 is 0 or 3 || Coefficients[K].IsZero);
    }

    public IReadOnlyList<KroneckerReading> KroneckerReadings { get; }
    public IReadOnlyList<TopReading> TopReadings { get; }
    public IReadOnlyList<PowerReading> PowerReadings { get; }

    /// <summary>The touch rule at one site (the proof's §3) on the time circle of its §2 at τ = 1: one site's maps on its
    /// Pauli letters, read from the operators (left and right multiplication by σ⁻ = |0⟩⟨1| and σ⁺, the rate part from the
    /// dissipator itself), the loop's two hops at the positions 0 and W, and the rate part's own maps (the height's part in s², at
    /// a site that jumps with the jump), a hopping bond's two hops or a hanging ZZ's two terms on one side (with the jump where
    /// the site jumps) at uniform positions, integrated exactly over the placements; against
    /// <see cref="SeventhMomentDegreeFourClaim.TouchAtOneSite"/> and <see cref="SeventhMomentDegreeFourClaim.ZzAtOneSite"/>, the
    /// far site's ZZ terms on different sides nothing; each letter's two insertions against
    /// <see cref="SeventhMomentDegreeFourClaim.LetterAtOneSite"/>, two different letters among X, Y and Z on one side nothing.</summary>
    public sealed record TouchReading(string Label, int KetHops, int BraHops, BigRational W, BigRational Height, BigRational Ket,
        BigRational Bra, (BigRational Height, BigRational Ket, BigRational Bra) Claimed, BigRational ZzKet, BigRational ZzBra,
        BigRational ZzMixed, (BigRational Ket, BigRational Bra) ClaimedZz,
        IReadOnlyDictionary<char, (BigRational Ket, BigRational Bra)> Letters, IReadOnlyList<BigRational> LetterCross)
    {
        public bool LettersHold => "IXYZ".All(l => Letters[l] == SeventhMomentDegreeFourClaim.LetterAtOneSite(l, KetHops, BraHops, W))
                                   && LetterCross.All(c => c.IsZero);

        public bool Holds => Height == Claimed.Height && Ket == Claimed.Ket && Bra == Claimed.Bra
                             && ZzKet == ClaimedZz.Ket && ZzBra == ClaimedZz.Bra && ZzMixed.IsZero && LettersHold;
    }

    public IReadOnlyList<TouchReading> TouchReadings { get; }

    private static GaussianRational[,] Two(GaussianRational a, GaussianRational b, GaussianRational c, GaussianRational d)
        => new[,] { { a, b }, { c, d } };

    private static readonly GaussianRational[][,] Paulis =
    {
        Two(1, 0, 0, 1), Two(0, 1, 1, 0), Two(0, -GaussianRational.I, GaussianRational.I, 0), Two(1, 0, 0, -1),
    };

    /// <summary>A one-site map as a 4 × 4 matrix on the letters I, X, Y, Z: entry (i, j) is Tr(P_i·f(P_j))/2.</summary>
    private static GaussianRational[,] OnLetters(Func<GaussianRational[,], GaussianRational[,]> f)
    {
        var m = new GaussianRational[4, 4];
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
            {
                var p = GaussianRationalMatrix.Multiply(Paulis[i], f(Paulis[j]));
                m[i, j] = (p[0, 0] + p[1, 1]) * new GaussianRational(new BigRational(1, 2), BigRational.Zero);
            }
        return m;
    }

    private static GaussianRational TraceOf(IEnumerable<GaussianRational[,]> inTimeOrder)
    {
        var m = GaussianRationalMatrix.Identity(4);
        foreach (var op in inTimeOrder)
            m = GaussianRationalMatrix.Multiply(op, m);
        return m[0, 0] + m[1, 1] + m[2, 2] + m[3, 3];
    }

    /// <summary>One site on the circle of length 1: the loop's maps at 0 and w (or none), the maps <paramref name="free"/> at
    /// independent uniform positions and nothing between them (the rate part enters only as such maps, Duhamel); the integral
    /// over the positions of Tr of the time-ordered product, exact: each free map on one of the arcs, in an order there,
    /// volume (arc)^k/k! for k maps on an arc.</summary>
    private static BigRational Placements(GaussianRational[,]? atZero, GaussianRational[,]? atW,
        IReadOnlyList<GaussianRational[,]> free, BigRational w)
    {
        int k = free.Count;
        var arcs = atZero is null || atW is null ? new[] { BigRational.One } : new[] { w, 1 - w };
        GaussianRational total = GaussianRational.Zero;
        var assign = new int[k];
        void Assign(int i)
        {
            if (i == k)
            {
                var onArc = Enumerable.Range(0, arcs.Length).Select(a => Enumerable.Range(0, k).Where(j => assign[j] == a).ToArray()).ToArray();
                foreach (var orders in Orders(onArc, 0))
                {
                    var vol = BigRational.One;
                    for (int a = 0; a < arcs.Length; a++)
                    {
                        var len = BigRational.One;
                        for (int m = 0; m < orders[a].Length; m++) len *= arcs[a];
                        BigInteger fact = 1;
                        for (int m = 2; m <= orders[a].Length; m++) fact *= m;
                        vol *= len / new BigRational(fact);
                    }
                    var seq = new List<GaussianRational[,]>();
                    if (atZero is not null) seq.Add(atZero);
                    seq.AddRange(orders[0].Select(j => free[j]));
                    if (atW is not null)
                    {
                        seq.Add(atW);
                        seq.AddRange(orders[1].Select(j => free[j]));
                    }
                    total += TraceOf(seq) * new GaussianRational(vol, BigRational.Zero);
                }
                return;
            }
            for (int a = 0; a < arcs.Length; a++) { assign[i] = a; Assign(i + 1); }
        }
        Assign(0);
        if (!total.Im.IsZero) throw new InvalidOperationException("a one-site touch integral has an imaginary part");
        return total.Re;
    }

    private static IEnumerable<int[][]> Orders(int[][] onArc, int a)
    {
        if (a == onArc.Length) { yield return new int[onArc.Length][]; yield break; }
        foreach (var perm in Permutations(onArc[a]))
            foreach (var rest in Orders(onArc, a + 1))
            {
                var all = (int[][])rest.Clone();
                all[a] = perm;
                yield return all;
            }
    }

    private static IEnumerable<int[]> Permutations(int[] items)
    {
        if (items.Length <= 1) { yield return items; yield break; }
        for (int i = 0; i < items.Length; i++)
        {
            var rest = items.Where((_, j) => j != i).ToArray();
            foreach (var p in Permutations(rest))
                yield return new[] { items[i] }.Concat(p).ToArray();
        }
    }

    /// <summary>One site's rate part read off the dissipator: loss <paramref name="cool"/> and gain <paramref name="heat"/>
    /// on the letters, plus their share of c/2.</summary>
    public static GaussianRational[,] SiteRates(long cool, long heat)
    {
        var loss = Two(0, 1, 0, 0);
        var gain = Two(0, 0, 1, 0);
        GaussianRational[,] M(GaussianRational[,] a, GaussianRational[,] b) => GaussianRationalMatrix.Multiply(a, b);
        var half = new GaussianRational(new BigRational(1, 2), BigRational.Zero);
        return OnLetters(q =>
        {
            var down = GaussianRationalMatrix.Subtract(M(M(loss, q), gain), GaussianRationalMatrix.Scale(
                GaussianRationalMatrix.Add(M(M(gain, loss), q), M(q, M(gain, loss))), half));
            var up = GaussianRationalMatrix.Subtract(M(M(gain, q), loss), GaussianRationalMatrix.Scale(
                GaussianRationalMatrix.Add(M(M(loss, gain), q), M(q, M(loss, gain))), half));
            return GaussianRationalMatrix.Add(GaussianRationalMatrix.Add(GaussianRationalMatrix.Scale(down, new GaussianRational(new BigRational(cool), BigRational.Zero)),
                GaussianRationalMatrix.Scale(up, new GaussianRational(new BigRational(heat), BigRational.Zero))), GaussianRationalMatrix.Scale(q, new GaussianRational(new BigRational(cool + heat, 2), BigRational.Zero)));
        });
    }

    /// <summary>Reads the touch rule at one site: the loop's maps <paramref name="atZero"/> and <paramref name="atW"/> (both
    /// null for a site without the loop's hops), loss <paramref name="cool"/> and gain <paramref name="heat"/> (5 and 1 or 2 and 7 below). The height's part in s² is the rate part's
    /// own maps at second order (at third where the site jumps, its leading term one jump), over 2! or 3!, over s²; a bond's
    /// two hops on the ket and on the bra are their integral times the far site's ½ (its trace, 2 of 4, computed); a hanging
    /// ZZ's two terms on one side their integral over the two ordered positions times a quarter and the far site's 1 (z², 4 of
    /// 4, computed; on different sides it gives nothing, also computed); a Pauli term's two insertions of each letter I, X, Y,
    /// Z on the ket and on the bra, over the two ordered positions (½ of the independent ones) times the far site's 1, against
    /// <see cref="SeventhMomentDegreeFourClaim.LetterAtOneSite"/>, and on each side X with Y, X with Z and Y with Z, both
    /// orders, nothing; each against the leading term.</summary>
    public static TouchReading ReadTouch(string label, GaussianRational[,]? atZero, GaussianRational[,]? atW, int ketHops, int braHops,
        BigRational w, long cool = 5, long heat = 1)
    {
        var loss = Two(0, 1, 0, 0);
        var gain = Two(0, 0, 1, 0);
        GaussianRational[,] Left(GaussianRational[,] a) => OnLetters(q => GaussianRationalMatrix.Multiply(a, q));
        GaussianRational[,] Right(GaussianRational[,] a) => OnLetters(q => GaussianRationalMatrix.Multiply(q, a));
        var g = SiteRates(cool, heat);
        var s = new BigRational(cool + heat, 2);
        var s2 = s * s;
        var jump = ketHops == 1 && braHops == 1 ? new[] { g } : Array.Empty<GaussianRational[,]>();
        var lead = Placements(atZero, atW, jump, w);
        int order = jump.Length + 2;
        BigInteger fact = order == 3 ? 6 : 2;
        // the far site q: the bond's two hops on one side of it, both orders, against its 4 without hops
        var far = (TraceOf(new[] { Left(gain), Left(loss) }).Re + TraceOf(new[] { Left(loss), Left(gain) }).Re) / 2 / new BigRational(4);
        // a ZZ bond hanging here: at q its two terms on one side (z² over q's cells) and on different sides (z of the ket's state times z of the bra's);
        // on one side −a²/4 = (∓iΔ)² per a² = (2Δ)², and the two ordered positions half of the independent ones
        var z = Two(1, 0, 0, -1);
        var farZz = TraceOf(new[] { Left(z), Left(z) }).Re / new BigRational(4);
        var farZzMixed = TraceOf(new[] { Left(z), Right(z) }).Re / new BigRational(4);
        var zzScale = new BigRational(1, 8) * farZz;
        // a Pauli term's letter at the site: its two insertions on one side, the far site's Tr(Q·Q)·Tr(I)/4 = 1 (computed with Q = X)
        var x = Two(0, 1, 1, 0);
        var farLetter = TraceOf(new[] { Left(x), Left(x) }).Re / new BigRational(4);
        var half = new BigRational(1, 2);
        var letters = new Dictionary<char, (BigRational Ket, BigRational Bra)>();
        for (int i = 0; i < 4; i++)
        {
            var p = Paulis[i];
            letters["IXYZ"[i]] = (half * farLetter * Placements(atZero, atW, jump.Concat(new[] { Left(p), Left(p) }).ToArray(), w) / lead,
                                  half * farLetter * Placements(atZero, atW, jump.Concat(new[] { Right(p), Right(p) }).ToArray(), w) / lead);
        }
        var cross = new List<BigRational>();
        foreach (var (a, b) in new[] { (1, 2), (1, 3), (2, 3) })
        {
            cross.Add(Placements(atZero, atW, jump.Concat(new[] { Left(Paulis[a]), Left(Paulis[b]) }).ToArray(), w));
            cross.Add(Placements(atZero, atW, jump.Concat(new[] { Right(Paulis[a]), Right(Paulis[b]) }).ToArray(), w));
        }
        return new TouchReading(label, ketHops, braHops, w,
            Placements(atZero, atW, Enumerable.Repeat(g, order).ToArray(), w) / new BigRational(fact) / lead / s2,
            far * Placements(atZero, atW, jump.Concat(new[] { Left(loss), Left(gain) }).ToArray(), w) / lead,
            far * Placements(atZero, atW, jump.Concat(new[] { Right(loss), Right(gain) }).ToArray(), w) / lead,
            SeventhMomentDegreeFourClaim.TouchAtOneSite(ketHops, braHops, w),
            zzScale * Placements(atZero, atW, jump.Concat(new[] { Left(z), Left(z) }).ToArray(), w) / lead,
            zzScale * Placements(atZero, atW, jump.Concat(new[] { Right(z), Right(z) }).ToArray(), w) / lead,
            farZzMixed,
            SeventhMomentDegreeFourClaim.ZzAtOneSite(ketHops, braHops, w),
            letters, cross);
    }

    /// <summary>The loop's two maps at a site: <paramref name="zeroOnKet"/> and <paramref name="wOnKet"/> say on which side
    /// each hop acts; the site is the source of one bond (σ⁻) and the target of the other (σ⁺); <paramref name="sourceFirst"/>
    /// puts σ⁻ at 0.</summary>
    public static (GaussianRational[,] AtZero, GaussianRational[,] AtW) LoopMaps(bool zeroOnKet, bool wOnKet, bool sourceFirst)
    {
        var loss = Two(0, 1, 0, 0);
        var gain = Two(0, 0, 1, 0);
        GaussianRational[,] Side(bool onKet, GaussianRational[,] a) => onKet
            ? OnLetters(q => GaussianRationalMatrix.Multiply(a, q))
            : OnLetters(q => GaussianRationalMatrix.Multiply(q, a));
        return sourceFirst ? (Side(zeroOnKet, loss), Side(wOnKet, gain)) : (Side(zeroOnKet, gain), Side(wOnKet, loss));
    }

    public static KroneckerReading ReadKronecker(string label, IReadOnlyList<B> bonds, IReadOnlyList<long> fields,
        IReadOnlyList<long> cool, IReadOnlyList<long> heat)
    {
        int n = fields.Count;
        var m = ExactThermalGenerator.Build(FieldTerms(n, bonds, fields), cool, heat);
        var gen = new List<BigInteger>();
        var p = m;
        for (int k = 1; k <= 9; k++)
        {
            if (k > 1) p = ExactThermalGenerator.Multiply(p, m);
            var tr = ExactThermalGenerator.Trace(p);
            if (!tr.Im.IsZero) throw new InvalidOperationException("Tr((2L + c)^m) not real");
            gen.Add(tr.Re);
        }
        var kron = Enumerable.Range(1, 9).Select(k => SeventhMomentDegreeFourClaim.HopFreeTrace(n, bonds, fields, cool, heat, k)).ToArray();
        return new KroneckerReading(label, bonds, fields, cool, heat, gen, kron);
    }

    public static TopReading ReadTop(string label, int n, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d,
        BigInteger? generator7 = null, BigInteger? generator4 = null) =>
        new(label, n, bonds, fields, d,
            SeventhMomentDegreeFourClaim.HopFreeArrowTop(n, bonds, fields, d, 7),
            SeventhMomentDegreeFourClaim.AnyGraphCubicTerms(n, bonds, fields, d),
            SeventhMomentDegreeFourClaim.HopFreeArrowTop(n, bonds, fields, d, 4),
            SeventhMomentDegreeFourClaim.FourthArrowQuadratic(n, bonds, d), generator7, generator4);

    /// <summary>The Kronecker trace of power m at γ↓ = S + x·D, γ↑ = S − x·D, S_l = (⌊m/2⌋ + 2)·|D_l| + 1 so every rate is
    /// nonnegative, for m + 1 values of x, interpolated exactly.</summary>
    public static PowerReading ReadPower(int n, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d, int m)
    {
        var xs = Enumerable.Range(-(m / 2) - 1, m + 1).ToArray();
        var heights = d.Select(x => (m / 2 + 2) * Math.Abs(x) + 1).ToArray();
        var values = xs.Select(x => SeventhMomentDegreeFourClaim.HopFreeTrace(n, bonds, fields,
            Enumerable.Range(0, n).Select(l => heights[l] + x * d[l]).ToArray(),
            Enumerable.Range(0, n).Select(l => heights[l] - x * d[l]).ToArray(), m)).ToArray();
        return new PowerReading(m, Interpolate(xs, values), SeventhMomentDegreeFourClaim.HopFreeArrowTop(n, bonds, fields, d, m));
    }

    /// <summary>The fourth trace read off the generator at x = −2..2, S_l = 2·|D_l| + 1, interpolated exactly.</summary>
    public static FourthReading ReadFourth(string label, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null || fields.Count < 2 || fields.Count > 3) throw new ArgumentException("two or three fields, one per site", nameof(fields));
        int n = fields.Count;
        if (d is null || d.Count != n) throw new ArgumentException("one arrow per site", nameof(d));
        var terms = FieldTerms(n, bonds, fields);
        var heights = d.Select(x => 2 * Math.Abs(x) + 1).ToArray();
        var xs = Enumerable.Range(-2, 5).ToArray();
        var values = xs.Select(x =>
        {
            var cool = Enumerable.Range(0, n).Select(l => heights[l] + x * d[l]).ToArray();
            var heat = Enumerable.Range(0, n).Select(l => heights[l] - x * d[l]).ToArray();
            var m = ExactThermalGenerator.Build(terms, cool, heat);
            var m2 = ExactThermalGenerator.Multiply(m, m);
            var tr = ExactThermalGenerator.TraceOfProduct(m2, m2);
            if (!tr.Im.IsZero) throw new InvalidOperationException("Tr((2L + c)⁴) not real");
            return tr.Re;
        }).ToArray();
        return new FourthReading(label, bonds, fields, d, Interpolate(xs, values),
            16 * SeventhMomentDegreeFourClaim.FourthArrowQuadratic(n, bonds, d));
    }

    public static GraphReading ReadGraph(string label, int n, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d,
        BigInteger? generator = null) =>
        new(label, n, bonds, fields, d, SeventhMomentDegreeFourClaim.AnyGraphCubicTerms(n, bonds, fields, d),
            SeventhMomentDegreeFourClaim.ClassWalkCubic(n, bonds, fields, d), generator);

    public SeventhMomentDegreeFourWitness()
    {
        Readings = Rows.Select(Read).ToArray();
        FieldReadings = Readings.Where(x => !x.Row.IsControl).Select(x => new FieldReading(x.Row, x, Read(WithFields(x.Row)))).ToArray();
        var zero = new[] { new B(0, 1, 1, 0, 0), new B(1, 2, 2, 0, 0), new B(2, 0, 1, 0, 0) };
        var complexLoop = new[] { new B(0, 1, 2, 1, 0), new B(1, 2, 1, -1, 0), new B(2, 0, 3, 0, 0) };
        CubicReadings = new[]
        {
            ReadCubic("flux 0, hoppings 1, 2, 1, fields (2, −1, 3), arrows (1, 1, 1)", zero, new long[] { 2, -1, 3 }, new long[] { 1, 1, 1 }),
            ReadCubic("hoppings 2 + i, 1 − i, 3, fields (1, 0, 2), arrows (2, −1, 1)", complexLoop, new long[] { 1, 0, 2 }, new long[] { 2, -1, 1 }),
            ReadCubic("hoppings 2 + i, 1 − i, 3, fields (1, 0, 2), arrows (1, 2, 0): one arrow zero", complexLoop, new long[] { 1, 0, 2 }, new long[] { 1, 2, 0 }),
        };
        var withZZ = new[] { new B(0, 1, 2, 1, 2), new B(1, 2, 1, -1, -1), new B(2, 0, 3, 0, 1) };
        var ising = new[] { new B(0, 1, 0, 0, 1), new B(1, 2, 0, 0, 2), new B(2, 0, 0, 0, -1) };
        WalkReadings = new[]
        {
            ReadCubic("one bond, hop 2 + i, ZZ 3, fields (2, −1), arrows (1, 2)", new[] { new B(0, 1, 2, 1, 3) }, new long[] { 2, -1 }, new long[] { 1, 2 }),
            ReadCubic("a triangle with hops 2 + i, 1 − i, 3, ZZ 2, −1, 1, fields (2, −1, 3), arrows (1, −2, 1)", withZZ, new long[] { 2, -1, 3 }, new long[] { 1, -2, 1 }),
            ReadCubic("Ising alone, ZZ 1, 2, −1, fields (1, −1, 0) (mean zero), arrows (1, 2, −1)", ising, new long[] { 1, -1, 0 }, new long[] { 1, 2, -1 }),
        };
        GraphReadings = WalkReadings.Select(x => ReadGraph("the closed form on " + x.Label, x.Fields.Count, x.Bonds, x.Fields, x.D, x.Coefficients[3]))
            .Concat(new[]
            {
                ReadGraph("three ZZ bonds end to end, (0, 1), (1, 2), (2, 3), ZZ 2, −1, 3, fields (2, −1, 1, 3), arrows (1, 2, −1, 2)", 4,
                    new[] { new B(0, 1, 0, 0, 2), new B(1, 2, 0, 0, -1), new B(2, 3, 0, 0, 3) }, new long[] { 2, -1, 1, 3 }, new long[] { 1, 2, -1, 2 }),
                ReadGraph("three ZZ bonds at site 0, ZZ 2, −1, 3, fields (2, −1, 1, 3), arrows (1, 2, −1, 2)", 4,
                    new[] { new B(0, 1, 0, 0, 2), new B(0, 2, 0, 0, -1), new B(0, 3, 0, 0, 3) }, new long[] { 2, -1, 1, 3 }, new long[] { 1, 2, -1, 2 }),
                ReadGraph("two bonds with no site in common, ZZ 2 on (0, 1), hop 1 + 2i and ZZ −1 on (2, 3)", 4,
                    new[] { new B(0, 1, 0, 0, 2), new B(2, 3, 1, 2, -1) }, new long[] { 2, -1, 1, 3 }, new long[] { 1, 2, -1, 2 }),
                ReadGraph("a ring of four, hops 1 − i, 2, i, −1 + i, ZZ 1, −2, 1, 2", 4,
                    new[] { new B(0, 1, 1, -1, 1), new B(1, 2, 2, 0, -2), new B(2, 3, 0, 1, 1), new B(3, 0, -1, 1, 2) },
                    new long[] { 1, -2, 3, 1 }, new long[] { 2, 1, -1, 1 }),
                ReadGraph("a triangle with a pendant site, hops and ZZ on every bond", 4,
                    new[] { new B(0, 1, 1, 1, 2), new B(1, 2, 2, -1, -1), new B(2, 0, 0, 1, 1), new B(2, 3, 1, 0, 3) },
                    new long[] { 1, 2, -1, 2 }, new long[] { 2, -1, 1, 1 }),
                ReadGraph("a bond with no site in common with two ZZ bonds at site 2", 5,
                    new[] { new B(0, 1, 1, 1, 2), new B(2, 3, 0, 0, -1), new B(2, 4, 0, 0, 3) },
                    new long[] { 2, -1, 1, 0, 3 }, new long[] { 1, 2, -1, 2, 1 }),
            }).ToArray();
        FourthReadings = new[]
        {
            ReadFourth("the fourth trace on one bond, hop 2 + i, ZZ 3, fields (2, −1), arrows (1, 2)", new[] { new B(0, 1, 2, 1, 3) }, new long[] { 2, -1 }, new long[] { 1, 2 }),
            ReadFourth("the fourth trace on two ZZ bonds at site 0, ZZ 2, −3, fields (1, 2, −1), arrows (1, 2, −1)",
                new[] { new B(0, 1, 0, 0, 2), new B(0, 2, 0, 0, -3) }, new long[] { 1, 2, -1 }, new long[] { 1, 2, -1 }),
            ReadFourth("the fourth trace on a triangle with hops 2 + i, 1 − i, 3, ZZ 2, −1, 1, fields (2, −1, 3), arrows (1, −2, 1)",
                withZZ, new long[] { 2, -1, 3 }, new long[] { 1, -2, 1 }),
        };
        var path = new[] { new B(0, 1, 0, 0, 2), new B(1, 2, 0, 0, -3) };
        KroneckerReadings = new[]
        {
            ReadKronecker("Ising alone, ZZ 1, 2, −1, fields (1, −1, 0), cooling (3, 1, 2), heating (1, 2, 0)", ising,
                new long[] { 1, -1, 0 }, new long[] { 3, 1, 2 }, new long[] { 1, 2, 0 }),
            ReadKronecker("two ZZ bonds at site 1, ZZ 2, −3, fields (2, 1, −1), cooling (2, 0, 3), heating (1, 3, 1)", path,
                new long[] { 2, 1, -1 }, new long[] { 2, 0, 3 }, new long[] { 1, 3, 1 }),
            ReadKronecker("one ZZ bond 3, fields (2, −1), cooling (2, 1), heating (0, 3)", new[] { new B(0, 1, 0, 0, 3) },
                new long[] { 2, -1 }, new long[] { 2, 1 }, new long[] { 0, 3 }),
        };
        var isingWalk = WalkReadings[2];
        var twoAtZero = FourthReadings[1];
        TopReadings = new[]
        {
            ReadTop("Ising alone, ZZ 1, 2, −1, fields (1, −1, 0), arrows (1, 2, −1)", 3, ising, isingWalk.Fields, isingWalk.D,
                generator7: isingWalk.Coefficients[3]),
            ReadTop("two ZZ bonds at site 0, ZZ 2, −3, fields (1, 2, −1), arrows (1, 2, −1)", 3, twoAtZero.Bonds, twoAtZero.Fields, twoAtZero.D,
                generator4: twoAtZero.Coefficients[2]),
            ReadTop("three ZZ bonds end to end, ZZ 2, −1, 3, fields (2, −1, 1, 3), arrows (1, 2, −1, 2)", 4,
                new[] { new B(0, 1, 0, 0, 2), new B(1, 2, 0, 0, -1), new B(2, 3, 0, 0, 3) }, new long[] { 2, -1, 1, 3 }, new long[] { 1, 2, -1, 2 }),
            ReadTop("three ZZ bonds at site 0, ZZ 2, −1, 3, fields (2, −1, 1, 3), arrows (1, 2, −1, 2)", 4,
                new[] { new B(0, 1, 0, 0, 2), new B(0, 2, 0, 0, -1), new B(0, 3, 0, 0, 3) }, new long[] { 2, -1, 1, 3 }, new long[] { 1, 2, -1, 2 }),
            ReadTop("a ZZ bond with no site in common with two ZZ bonds at site 2", 5,
                new[] { new B(0, 1, 0, 0, 2), new B(2, 3, 0, 0, -1), new B(2, 4, 0, 0, 3) }, new long[] { 2, -1, 1, 0, 3 }, new long[] { 1, 2, -1, 2, 1 }),
            ReadTop("a ring of six with ZZ 1, −2, 3, 1, −1, 2", 6,
                Enumerable.Range(0, 6).Select(l => new B(l, (l + 1) % 6, 0, 0, new long[] { 1, -2, 3, 1, -1, 2 }[l])).ToArray(),
                new long[] { 2, -1, 0, 1, 3, -2 }, new long[] { 1, -1, 2, 1, -2, 1 }),
        };
        PowerReadings = Enumerable.Range(3, 9).Select(m => ReadPower(3, ising, new long[] { 1, -1, 2 }, new long[] { 1, 2, -1 }, m)).ToArray();
        var touch = new List<TouchReading>();
        foreach (var (cool, heat) in new[] { (5L, 1L), (2L, 7L) })
        foreach (var w in new[] { new BigRational(1, 3), new BigRational(2, 7), new BigRational(5, 11), new BigRational(3, 4) })
        {
            touch.Add(ReadTouch($"no hop of the loop, w = {w}, loss {cool}, gain {heat}", null, null, 0, 0, w, cool, heat));
            foreach (var (name, z, wk, src, kh, bh) in new[]
            {
                ("both on the ket, σ⁻ at 0", true, true, true, 2, 0), ("both on the ket, σ⁺ at 0", true, true, false, 2, 0),
                ("both on the bra, σ⁻ at 0", false, false, true, 0, 2), ("both on the bra, σ⁺ at 0", false, false, false, 0, 2),
                ("σ⁻ on the ket at 0, σ⁺ on the bra", true, false, true, 1, 1), ("σ⁻ on the bra at 0, σ⁺ on the ket", false, true, true, 1, 1),
                ("σ⁺ on the ket at 0, σ⁻ on the bra", true, false, false, 1, 1), ("σ⁺ on the bra at 0, σ⁻ on the ket", false, true, false, 1, 1),
            })
            {
                var (m0, mw) = LoopMaps(z, wk, src);
                touch.Add(ReadTouch($"the loop's hops {name}, w = {w}, loss {cool}, gain {heat}", m0, mw, kh, bh, w, cool, heat));
            }
        }
        TouchReadings = touch;
        FrameReadings = new[]
        {
            ReadFrame("the frame on hoppings 2 + i, 1 − i, 3, no fields, arrows (1, −2, 1)", complexLoop, new long[] { 0, 0, 0 }, new long[] { 1, -2, 1 }),
            ReadFrame("the frame on hoppings 2 + i, 1 − i, 3, a uniform field 1, arrows (1, −2, 1)", complexLoop, new long[] { 1, 1, 1 }, new long[] { 1, -2, 1 }),
            ReadFrame("the frame on hoppings 1, 2, 1, fields (3, −5, 2), arrows (2, −1, 3)", zero, new long[] { 3, -5, 2 }, new long[] { 2, -1, 3 }),
        };
    }

    /// <summary>The frame read off the generator: Tr((2L + c)⁶) on each coherence order d = p − q at γ↓ = S + x·D, γ↑ = S − x·D for
    /// x = −3..3, its imaginary part interpolated to the coefficient of x³.</summary>
    public static FrameReading ReadFrame(string label, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d)
    {
        int n = fields.Count, dd = 1 << n;
        var terms = FieldTerms(n, bonds, fields);
        var heights = d.Select(x => 3 * Math.Abs(x) + 1).ToArray();
        var xs = Enumerable.Range(-3, 7).ToArray();
        var orders = Enumerable.Range(-n, 2 * n + 1).ToDictionary(s => s, s => Enumerable.Range(0, dd * dd)
            .Where(col => BitOperations.PopCount((uint)(col % dd)) - BitOperations.PopCount((uint)(col / dd)) == s).ToArray());
        var im = orders.Keys.ToDictionary(s => s, _ => new BigInteger[xs.Length]);
        for (int k = 0; k < xs.Length; k++)
        {
            int x = xs[k];
            var m = ExactThermalGenerator.Build(terms, Enumerable.Range(0, n).Select(l => heights[l] + x * d[l]).ToArray(),
                Enumerable.Range(0, n).Select(l => heights[l] - x * d[l]).ToArray());
            foreach (var (s, ix) in orders)
            {
                var sub = new GaussianInteger[ix.Length, ix.Length];
                for (int a = 0; a < ix.Length; a++)
                    for (int b = 0; b < ix.Length; b++) sub[a, b] = m[ix[a], ix[b]];
                var sq = ExactThermalGenerator.Multiply(sub, sub);
                var cube = ExactThermalGenerator.Multiply(sq, sub);
                im[s][k] = ExactThermalGenerator.TraceOfProduct(cube, cube).Im;
            }
        }
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(n, bonds);
        var re = (t[0, 1] * t[1, 2] * t[2, 0]).Re;
        return new FrameReading(label, im.ToDictionary(kv => kv.Key, kv => Interpolate(xs, kv.Value)[3]),
            orders.Keys.ToDictionary(s => s, s => 64 * SeventhMomentDegreeFourClaim.FrameSixthConstant(s) * re * d[0] * d[1] * d[2]));
    }

    private static T[] FieldTerms(int n, IReadOnlyList<B> bonds, IReadOnlyList<long> fields) =>
        FluxAreaFifthMomentClaim.Terms(n, bonds).Concat(Enumerable.Range(0, n).Where(l => fields[l] != 0).Select(l =>
        {
            var s = new string('I', n).ToCharArray();
            s[l] = 'Z';
            return new T(new string(s), fields[l]);
        })).ToArray();

    /// <summary>The row with h_l·Z_l added, h_l = (l + 1) on even l and −(l + 1) on odd l. The fields go in as
    /// <see cref="Row.Extra"/>, so the row is typed a control (outside the class of Theorems 1 and 2); the field reading
    /// uses only its part of degree four and its trace.</summary>
    public static Row WithFields(Row row)
    {
        var extra = Enumerable.Range(0, row.N).Select(l =>
        {
            var s = new string('I', row.N).ToCharArray();
            s[l] = 'Z';
            return new T(new string(s), l % 2 == 0 ? l + 1 : -(l + 1));
        }).ToArray();
        return row with { Label = row.Label + ", with Z fields", Extra = extra };
    }

    /// <summary>Theorem 4 (c) read off the generator: Tr((2L + c)⁷) at γ↓ = S + x·D, γ↑ = S − x·D for x = −4..3, with
    /// S_l = 4·|D_l| + 1 so that every rate is nonnegative, interpolated exactly to its eight coefficients in x.</summary>
    public static CubicReading ReadCubic(string label, IReadOnlyList<B> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> d)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null || fields.Count < 2 || fields.Count > 3) throw new ArgumentException("two or three fields, one per site", nameof(fields));
        int n = fields.Count;
        if (d is null || d.Count != n) throw new ArgumentException("one arrow per site", nameof(d));
        var terms = FieldTerms(n, bonds, fields);
        var heights = d.Select(x => 4 * Math.Abs(x) + 1).ToArray();
        var xs = Enumerable.Range(-4, 8).ToArray();
        var values = xs.Select(x =>
        {
            var cool = Enumerable.Range(0, n).Select(l => heights[l] + x * d[l]).ToArray();
            var heat = Enumerable.Range(0, n).Select(l => heights[l] - x * d[l]).ToArray();
            return ExactThermalGenerator.OddPowerSums(ExactThermalGenerator.Build(terms, cool, heat), 7)[7];
        }).ToArray();
        var coefficients = Interpolate(xs, values);
        BigInteger? predicted = n == 3 && bonds.All(b => b.Delta == 0)
            ? SeventhMomentDegreeFourClaim.FieldCubicCoefficient(bonds, fields) * d[0] * d[1] * d[2]
            : null;
        return new CubicReading(label, bonds, fields, d, coefficients, predicted,
            SeventhMomentDegreeFourClaim.ClassWalkCubic(n, bonds, fields, d));
    }

    /// <summary>The coefficients of the polynomial of degree below xs.Length through the points, exactly; a coefficient
    /// that is not an integer throws.</summary>
    private static BigInteger[] Interpolate(int[] xs, BigInteger[] ys)
    {
        int n = xs.Length;
        var num = new BigInteger[n, n + 1];
        var den = new BigInteger[n];
        for (int i = 0; i < n; i++)
        {
            for (int k = 0; k < n; k++) num[i, k] = BigInteger.Pow(xs[i], k);
            num[i, n] = ys[i];
        }
        // fraction-free Gauss-Jordan
        for (int c = 0; c < n; c++)
        {
            int piv = Enumerable.Range(c, n - c).First(r => !num[r, c].IsZero);
            if (piv != c)
                for (int k = 0; k <= n; k++) (num[c, k], num[piv, k]) = (num[piv, k], num[c, k]);
            for (int r = 0; r < n; r++)
            {
                if (r == c || num[r, c].IsZero) continue;
                var f = num[r, c];
                var g = num[c, c];
                for (int k = 0; k <= n; k++) num[r, k] = num[r, k] * g - num[c, k] * f;
            }
        }
        var result = new BigInteger[n];
        for (int i = 0; i < n; i++)
        {
            var q = BigInteger.DivRem(num[i, n], num[i, i], out var rem);
            if (!rem.IsZero) throw new InvalidOperationException("a coefficient in x is not an integer");
            result[i] = q;
        }
        return result;
    }

    public static Reading Read(Row row)
    {
        var terms = FluxAreaFifthMomentClaim.Terms(row.N, row.Bonds).Concat(row.Extra ?? Array.Empty<T>()).ToArray();
        var m = ExactThermalGenerator.Build(terms, row.Cool, row.Heat);
        var a = ExactThermalGenerator.Build(terms, new long[row.N], new long[row.N]);
        int dim = m.GetLength(0);
        var b = new GaussianInteger[dim, dim];
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++) b[i, j] = m[i, j] - a[i, j];

        var pow = new GaussianInteger[5][,];
        pow[1] = b;
        for (int g = 2; g <= 4; g++) pow[g] = ExactThermalGenerator.Multiply(pow[g - 1], b);
        GaussianInteger[,] Times(GaussianInteger[,] x, int g) => g == 0 ? x : ExactThermalGenerator.Multiply(x, pow[g]);

        var four = GaussianInteger.Zero;
        foreach (var (g1, g2, g3) in Necklaces)
        {
            var x = Times(a, g1);
            x = Times(ExactThermalGenerator.Multiply(x, a), g2);
            x = ExactThermalGenerator.Multiply(x, a);
            four += g3 == 0 ? ExactThermalGenerator.Trace(x) : ExactThermalGenerator.TraceOfProduct(x, pow[g3]);
        }
        if (!four.Im.IsZero) throw new InvalidOperationException($"{row.Label}: the part of degree four has an imaginary part");

        var m2 = ExactThermalGenerator.Multiply(m, m);
        var m3 = ExactThermalGenerator.Multiply(m2, m);
        var m4 = ExactThermalGenerator.Multiply(m3, m);
        var seventh = ExactThermalGenerator.TraceOfProduct(m3, m4);
        if (!seventh.Im.IsZero) throw new InvalidOperationException($"{row.Label}: Tr(M⁷) has an imaginary part");

        return new Reading(row, 7 * four.Re, seventh.Re,
            SeventhMomentDegreeFourClaim.SeventhDegreeFour(row.N, row.Bonds, row.Cool, row.Heat),
            SeventhMomentDegreeFourClaim.SeventhCentredTrace(row.N, row.Bonds, row.Cool, row.Heat));
    }

    public bool AllHold => Readings.All(x => x.Holds) && FieldsHold;

    /// <summary>Theorem 4: every field reading keeps its part of degree four, some move the trace, and every cubic reading
    /// holds, at least one of them not zero.</summary>
    public bool FieldsHold => FieldReadings.All(x => x.KeepsDegreeFour) && FieldReadings.Any(x => x.MovesTrace)
        && CubicReadings.All(x => x.Holds) && CubicReadings.Any(x => x.Predicted is BigInteger p && !p.IsZero)
        && WalkReadings.All(x => x.Holds) && WalkReadings.All(x => !x.Walks.IsZero)
        && GraphReadings.All(x => x.Holds) && GraphReadings.All(x => !x.Walks.IsZero)
        && FourthReadings.All(x => x.Holds) && FourthReadings.All(x => !x.Predicted.IsZero)
        && FrameReadings.All(x => x.Holds) && FrameReadings.Any(x => x.ImCubic.Values.Any(v => !v.IsZero))
        && KroneckerReadings.All(x => x.Holds) && KroneckerReadings.Any(x => !x.Kronecker[6].IsZero)
        && TopReadings.All(x => x.Holds) && TopReadings.Any(x => x.Generator7 is BigInteger g && !g.IsZero)
        && TopReadings.Any(x => x.Generator4 is BigInteger g4 && !g4.IsZero)
        && TopReadings.Any(x => !x.Terms.ThreeAtASite.IsZero) && TopReadings.Any(x => !x.Terms.EndToEnd.IsZero)
        && TopReadings.Any(x => !x.Terms.Disjoint.IsZero)
        && PowerReadings.All(x => x.Holds) && PowerReadings.Where(x => x.M % 4 is 0 or 3).All(x => !x.Top.IsZero)
        && TouchReadings.All(x => x.Holds) && TouchReadings.Any(x => x.KetHops == 2 && x.Height != new BigRational(1, 4));
    public int Speaking => Readings.Count(x => !x.Row.IsControl && !x.Law.IsZero);
    public int Silent => Readings.Count(x => !x.Row.IsControl && x.Law.IsZero);
    public int Controls => Readings.Count(x => x.Row.IsControl);
    public int Recorded => Readings.Count(x => x.Row.RecordedTrace is not null);
    public bool NotVacuous => Speaking >= 6 && Silent >= 3 && Controls >= 2 && Recorded >= 2;

    public string DisplayName => "SeventhMomentDegreeFourWitness (the part of degree four of Tr((2L + c)⁷) against the sum over the triangles)";

    public string Summary =>
        $"{Readings.Count(x => x.Holds)} of {Readings.Count} rows: the generator's part of degree four of Tr((2L + c)⁷), as the words with four rate " +
        $"letters, {(AllHold ? "equals" : "does NOT always equal")} the sum over the triangles on {Speaking} speaking rows (the 430080 and the 322560 " +
        $"among them, graphs with one, two and four triangles) and on {Silent} silent ones, the whole trace equals the closed forms of degree two and " +
        $"four together, and the whole trace misses them on {Controls} controls outside the class {(NotVacuous ? "(not vacuous)" : "(VACUOUS)")}; " +
        $"with Z fields on every site the part of degree four {(FieldReadings.All(x => x.KeepsDegreeFour) ? "stays" : "MOVES")} on all {FieldReadings.Count} " +
        $"rows, and the part cubic in the arrows {(CubicReadings.All(x => x.Holds) ? "is" : "is NOT")} Theorem 4's on {CubicReadings.Count} readings (two triangles without ZZ); " +
        $"with ZZ the generator's cubic part {(WalkReadings.All(x => x.Holds) ? "is" : "is NOT")} Theorem 5's sum over the walks on {WalkReadings.Count} readings, " +
        $"the closed form on any graph {(GraphReadings.All(x => x.Holds) ? "is" : "is NOT")} the walks' value on {GraphReadings.Count} graphs of two to five sites, " +
        $"its fourth-trace piece {(FourthReadings.All(x => x.Holds) ? "is" : "is NOT")} the generator's on {FourthReadings.Count} readings, " +
        $"the coherence orders' sixth moments {(FrameReadings.All(x => x.Holds) ? "are" : "are NOT")} the frame's on {FrameReadings.Count}; " +
        $"without hops the Kronecker sum's traces m = 1..9 {(KroneckerReadings.All(x => x.Holds) ? "are" : "are NOT")} the generator's on {KroneckerReadings.Count} graphs, " +
        $"its part of top degree in the arrows {(TopReadings.All(x => x.Holds) ? "is" : "is NOT")} the form's on {TopReadings.Count} graphs of three to six sites, " +
        $"and on {PowerReadings.Count} powers m = 3..11 the top part {(PowerReadings.All(x => x.Holds) ? "is" : "is NOT")} T(m, k), zero at m ≡ 1, 2 mod 4; " +
        $"at one site of the time circle the touch rule's counts, the height's, a hopping bond's, a hanging ZZ's and a Pauli term's by its letter, {(TouchReadings.All(x => x.Holds) ? "are" : "are NOT")} the claim's on {TouchReadings.Count} readings.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            foreach (var x in Readings)
                yield return new InspectableNode(
                    displayName: x.Row.Label,
                    summary: $"degree four {x.DegreeFour}, sum over the triangles {x.Law}, the whole trace {x.Trace}, the closed forms together {x.WholeLaw}: " +
                             (x.Row.IsControl
                                 ? (x.Holds ? $"the whole trace different, as a control must be; degree four {(x.DegreeFourMisses ? "off" : "on")} the sum over the triangles" : "EQUAL, the control does not discriminate")
                                 : (x.Holds ? "equal" : "DIFFERENT")) + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in FieldReadings)
                yield return new InspectableNode(
                    displayName: x.Row.Label + ", with Z fields",
                    summary: $"degree four {x.Lit.DegreeFour} with the fields, {x.Bare.DegreeFour} without: {(x.KeepsDegreeFour ? "equal" : "DIFFERENT")}; " +
                             $"the whole trace {x.Lit.Trace} against {x.Bare.Trace}.",
                    provenance: NodeProvenance.Live);
            foreach (var x in CubicReadings)
                yield return new InspectableNode(
                    displayName: x.Label,
                    summary: $"coefficients in x: {string.Join(", ", x.Coefficients)}; the cubic one against Theorem 4's {x.Predicted}: " +
                             (x.Holds ? "equal, nothing even in x, nothing of degree five or seven" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in WalkReadings)
                yield return new InspectableNode(
                    displayName: x.Label,
                    summary: $"the generator's cubic coefficient {x.Coefficients[3]} against Theorem 5's walks {x.Walks}: " +
                             (x.Holds ? "equal, nothing even in x, nothing of degree five or seven" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in GraphReadings)
                yield return new InspectableNode(
                    displayName: x.Label,
                    summary: $"in Tr((2L + c)⁷) the closed form {x.Form} (bonds {128 * x.Terms.Bonds}, two bonds at a site {128 * x.Terms.TwoBonds}, " +
                             $"triangles {128 * x.Terms.Triangles}, three ZZ bonds at a site {128 * x.Terms.ThreeAtASite}, three ZZ bonds end to end {128 * x.Terms.EndToEnd}, " +
                             $"clusters with no site in common {128 * x.Terms.Disjoint}) against the walks {x.Walks}" + (x.Generator is BigInteger g ? $" and the generator {g}" : "") + ": " +
                             (x.Holds ? "equal" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in FourthReadings)
                yield return new InspectableNode(
                    displayName: x.Label,
                    summary: $"coefficients in x of Tr((2L + c)⁴): {string.Join(", ", x.Coefficients)}; the quadratic one against 16 times the closed form, {x.Predicted}: " +
                             (x.Holds ? "equal, nothing odd in x" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in KroneckerReadings)
                yield return new InspectableNode(
                    displayName: "the Kronecker sum on " + x.Label,
                    summary: $"Tr((2L + c)^m), m = 1..9, by the Kronecker sum: {string.Join(", ", x.Kronecker)}; " +
                             (x.Holds ? "the generator's, every one" : "NOT the generator's") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in TopReadings)
                yield return new InspectableNode(
                    displayName: "the top part without hops on " + x.Label,
                    summary: $"in Tr((2L + c)⁷) T(7, 3) gives {128 * x.Top7} against the form's {128 * x.Terms.Total}" +
                             (x.Generator7 is BigInteger g7 ? $" and the generator's {g7}" : "") +
                             $"; in Tr((2L + c)⁴) T(4, 2) gives {16 * x.Top4} against the form's {16 * x.Fourth}" +
                             (x.Generator4 is BigInteger g4 ? $" and the generator's {g4}" : "") + ": " + (x.Holds ? "equal" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in PowerReadings)
                yield return new InspectableNode(
                    displayName: $"the Kronecker trace of power {x.M} by degree in the arrows",
                    summary: $"coefficients in x: {string.Join(", ", x.Coefficients)}; degree {x.K} against 2^{x.M}·T({x.M}, {x.K}) = {BigInteger.Pow(2, x.M) * x.Top}: " +
                             (x.Holds ? "equal, nothing above it" : "DIFFERENT") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in TouchReadings)
                yield return new InspectableNode(
                    displayName: "the touch rule at one site, " + x.Label,
                    summary: $"against the leading term, the height's part in s² {x.Height}, the bond's two hops on the ket {x.Ket} and on the bra {x.Bra}, " +
                             $"a hanging ZZ's two terms on the ket {x.ZzKet} and on the bra {x.ZzBra} per a² (at the far site on different sides {x.ZzMixed}); " +
                             $"a Pauli term's letter, ket/bra per g², I {x.Letters['I'].Ket}/{x.Letters['I'].Bra}, X {x.Letters['X'].Ket}/{x.Letters['X'].Bra}, " +
                             $"Y {x.Letters['Y'].Ket}/{x.Letters['Y'].Bra}, Z {x.Letters['Z'].Ket}/{x.Letters['Z'].Bra}, two different letters among X, Y and Z {(x.LetterCross.All(c => c.IsZero) ? "nothing" : "NOT nothing")}; " +
                             (x.Holds ? "the claim's" : "NOT the claim's") + ".",
                    provenance: NodeProvenance.Live);
            foreach (var x in FrameReadings)
                yield return new InspectableNode(
                    displayName: x.Label,
                    summary: $"cubic part of Im Tr((2L + c)⁶) by coherence order: {string.Join(", ", x.ImCubic.OrderBy(kv => kv.Key).Select(kv => $"d = {kv.Key}: {kv.Value}"))}; " +
                             (x.Holds ? "the frame's constants" : "NOT the frame's constants") + ".",
                    provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
