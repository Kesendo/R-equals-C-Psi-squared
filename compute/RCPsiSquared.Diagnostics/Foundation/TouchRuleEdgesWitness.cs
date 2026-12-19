using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using Split = RCPsiSquared.Core.Symmetry.TouchRuleEdges.Split;
using Place = RCPsiSquared.Core.Symmetry.TouchRuleEdges.Place;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live lab for <see cref="TouchRuleEdges"/> (docs/proofs/PROOF_TOUCH_RULE_EDGES.md, §2; typed beside
/// <see cref="SeventhMomentDegreeFourClaim"/>): the hopping bonds walked there and back on and beside the triangle (l, k, j),
/// each word of a class read on two exact routes that do not use each other.
///
/// <para>The operators: the transport proof's g_n, the order-n part of the amplitude Tr(σ⁺_l·e^(−iHx)·σ⁻_k·e^(−iHy))
/// without its (−i)ⁿ, on five sites (κ = 2³) at order four or three, with H the sum of the word's distinct hops each carrying a coupling of its own; the coefficient of the
/// word's monomial in the couplings, from integer 32 × 32 matrices whose entries are polynomials in the couplings, so that
/// each distinct sequence of hops counts once by the expansion itself, as a polynomial in x and y with weight 1/(p!·q!).
/// Only the long side's amplitude is computed. Divided by κ it is the transport proof's §5 column, g₄'s with one hop against
/// four and g₃'s with two against three; the class is g₄'s column, against the lone hop's g₁ = κ·τ, and half g₃'s column,
/// against the two-step part of g₂, κ/2: these shares, and the minus of the word with φ₂, whose loop runs the other way
/// (the operators carry no couplings' phases), are this route's inputs, from the transport proof's §3 and §5. On the edge
/// l–k the column is φ₁/2 for the detour with the bond and φ₂/2 for the word with φ₂, at every y (<see cref="Operators"/>).</para>
///
/// <para>The orders: the labelled hops and the two marks, σ⁺_l at 0 and σ⁻_k at y, placed round the circle in every order,
/// q hops on the arc y and p on the arc x weighing x^p·y^q/(p!·q!), a site counted when its σ^± alternate. The page's rule
/// is this route's input: a bond's end on a site of the side's walk doubles the value and asks that site's four σ^± to
/// alternate, a hop standing twice on its side halves it, so a class's value is the bond off the triangle's 1/8 times
/// 2^(ends) times the chance that the ends alternate, halved where a hop stands twice on its side, with the same minus for
/// the word with φ₂. On the twelve words with an end on the walk the two routes meet as polynomials at every y; on the three
/// with none this route is the base 1/8, and the operators read them. Each instance against the transport proof's fraction,
/// and Theorem B's five weights from the operators (<see cref="Classes"/>, <see cref="Weights"/>). Variants of the rule that
/// must miss: without its halving, without its factor per end, and halving wherever a hop stands twice in the whole term
/// rather than on its side, read on the edge l–k with one hop against four, where it makes the detour with the bond 7/240
/// (<see cref="HalvingAnywhereDetourLk"/>).</para>
///
/// <para>The joint terms, on four readings in three classes: ⟨θ·θ′⟩ = 1 − 2c − 2c′ + 4c_both, c and c′ the chances of the
/// two ends, c_both theirs together, and the value per the bond off the triangle's 1/8 is 4c_both, halved where a hop stands
/// twice: the joint term is 1/3 at every y on the edges l–j and j–k with one hop against four and (x − y)² on the edge l–k
/// with two against three, both halved back to the touch count (<see cref="TouchRuleEdges.TouchCount"/>), the second after
/// the integral over y; on the edge l–k with one hop against four, in the terms of the detour with the bond, it is
/// <see cref="TouchRuleEdges.JointLkOneAgainstFour"/>, read at seven points y for a polynomial of degree four, nothing halving
/// there, 120 times 1/8 times its integral the +2; it is zero at y = 1/2 and at none of the other six points read (that it
/// vanishes only there follows from the form, 1 + 2xy being positive) (<see cref="Joints"/>). Every compared polynomial is
/// symmetric in x and y, so which arc is called x is not tested.</para></summary>
public sealed class TouchRuleEdgesWitness : IInspectable
{
    // ---- polynomials in x and y, keyed by the exponents (of x, of y) ----
    private sealed class Poly
    {
        public readonly Dictionary<(int X, int Y), BigRational> C = new();

        public static Poly Of(IReadOnlyDictionary<(int X, int Y), BigRational> d)
        {
            var p = new Poly();
            foreach (var kv in d) p.Add(kv.Key, kv.Value);
            return p;
        }

        public static Poly Constant(BigRational c)
        {
            var p = new Poly();
            p.Add((0, 0), c);
            return p;
        }

        public void Add((int X, int Y) k, BigRational v)
        {
            var s = (C.TryGetValue(k, out var old) ? old : BigRational.Zero) + v;
            if (s.IsZero) C.Remove(k); else C[k] = s;
        }

        public Poly Scaled(BigRational c)
        {
            var p = new Poly();
            foreach (var kv in C) p.Add(kv.Key, kv.Value * c);
            return p;
        }

        public Poly Plus(Poly o)
        {
            var p = new Poly();
            foreach (var kv in C) p.Add(kv.Key, kv.Value);
            foreach (var kv in o.C) p.Add(kv.Key, kv.Value);
            return p;
        }

        public Poly Times(Poly o)
        {
            var p = new Poly();
            foreach (var a in C)
                foreach (var b in o.C)
                    p.Add((a.Key.X + b.Key.X, a.Key.Y + b.Key.Y), a.Value * b.Value);
            return p;
        }

        /// <summary>The coefficients in y alone, x = 1 − y, trailing zeros dropped.</summary>
        public BigRational[] InY()
        {
            int deg = C.Count == 0 ? 0 : C.Keys.Max(k => k.X + k.Y);
            var r = new BigRational[deg + 1];
            for (int i = 0; i <= deg; i++) r[i] = BigRational.Zero;
            foreach (var kv in C)
                for (int i = 0; i <= kv.Key.X; i++)       // (1 − y)^X = Σ binom(X, i)·(−y)^i
                    r[kv.Key.Y + i] += kv.Value * Binom(kv.Key.X, i) * (i % 2 == 0 ? 1 : -1);
            int n = r.Length;
            while (n > 1 && r[n - 1].IsZero) n--;
            return r.Take(n).ToArray();
        }

        public bool SameAs(Poly o) => InY().SequenceEqual(o.InY());

        public BigRational At(BigRational y) => InY().Select((c, i) => c * Pow(y, i)).Aggregate(BigRational.Zero, (s, v) => s + v);

        /// <summary>∫₀¹ dy with x = 1 − y: x^i·y^j integrates to i!·j!/(i + j + 1)!.</summary>
        public BigRational Integral() =>
            C.Aggregate(BigRational.Zero, (s, kv) => s + kv.Value * new BigRational(Fact(kv.Key.X) * Fact(kv.Key.Y), Fact(kv.Key.X + kv.Key.Y + 1)));

        public override string ToString() => "[" + string.Join(", ", InY().Select(v => v.ToString())) + "] in powers of y";
    }

    private static BigRational Pow(BigRational b, int e)
    {
        var r = BigRational.One;
        for (int i = 0; i < e; i++) r *= b;
        return r;
    }

    private static long Fact(int n) => n <= 1 ? 1 : n * Fact(n - 1);
    private static long Binom(int n, int k) => Fact(n) / (Fact(k) * Fact(n - k));

    private static IEnumerable<int[]> Permutations(int n)
    {
        var a = Enumerable.Range(0, n).ToArray();
        return Permute(a, 0);

        static IEnumerable<int[]> Permute(int[] a, int i)
        {
            if (i == a.Length) { yield return (int[])a.Clone(); yield break; }
            for (int j = i; j < a.Length; j++)
            {
                (a[i], a[j]) = (a[j], a[i]);
                foreach (var p in Permute(a, i + 1)) yield return p;
                (a[i], a[j]) = (a[j], a[i]);
            }
        }
    }

    private const int L = 0, K = 1, J = 2, M = 3, Q = 4;    // the pair l, k, the third corner j, two sites off the triangle
    private const int Sites = 5;
    private static readonly BigRational Kappa = 1 << (Sites - 2);

    // ---- the operators: five sites, a site's state 1 = excited, the hop a → b lowers a and raises b ----
    private static long[,] SiteOp(long[,] op, int site)
    {
        if (site < 0 || site >= Sites) throw new ArgumentOutOfRangeException(nameof(site));
        long[,] m = { { 1 } };
        for (int s = 0; s < Sites; s++)
            m = Kron(m, s == site ? op : new long[,] { { 1, 0 }, { 0, 1 } });
        return m;
    }

    private static long[,] Kron(long[,] a, long[,] b)
    {
        int ra = a.GetLength(0), rb = b.GetLength(0);
        var r = new long[ra * rb, ra * rb];
        for (int i = 0; i < ra; i++) for (int j = 0; j < ra; j++)
            for (int p = 0; p < rb; p++) for (int q = 0; q < rb; q++)
                r[i * rb + p, j * rb + q] = a[i, j] * b[p, q];
        return r;
    }

    private static long[,] Mul(long[,] a, long[,] b)
    {
        int n = a.GetLength(0);
        var r = new long[n, n];
        for (int i = 0; i < n; i++) for (int k = 0; k < n; k++)
        {
            if (a[i, k] == 0) continue;
            for (int j = 0; j < n; j++) r[i, j] += a[i, k] * b[k, j];
        }
        return r;
    }

    private static readonly long[,] Raise = { { 0, 0 }, { 1, 0 } };
    private static readonly long[,] Lower = { { 0, 1 }, { 0, 0 } };

    private static long[,] Hop(int a, int b) => Mul(SiteOp(Raise, b), SiteOp(Lower, a));

    /// <summary>The coefficient of the word's monomial in the couplings of Σ_(p+q=n) Tr(σ⁺_l·H^p·σ⁻_k·H^q)·x^p·y^q/(p!·q!),
    /// H = Σ c_h·(the hop h) over the word's distinct hops: matrices with polynomial entries in the c_h, exponents above the
    /// word's multiplicities dropped, so each distinct sequence of hops counts once.</summary>
    private static Poly Amplitude(IReadOnlyList<(int A, int B)> hops)
    {
        var distinct = hops.Distinct().ToList();
        var mult = distinct.Select(h => hops.Count(x => x == h)).ToArray();
        int d = distinct.Count, n = hops.Count, dim = 1 << Sites;
        const int Base = 8;
        int Digit(int key, int i) { for (int s = 0; s < i; s++) key /= Base; return key % Base; }
        int Unit(int i) { int u = 1; for (int s = 0; s < i; s++) u *= Base; return u; }
        int target = Enumerable.Range(0, d).Sum(i => mult[i] * Unit(i));
        var hopMats = distinct.Select(h => Hop(h.A, h.B)).ToArray();

        Dictionary<int, long>[,] FromScalar(long[,] s)
        {
            var r = new Dictionary<int, long>[dim, dim];
            for (int i = 0; i < dim; i++) for (int j = 0; j < dim; j++)
                if (s[i, j] != 0) r[i, j] = new Dictionary<int, long> { [0] = s[i, j] };
            return r;
        }

        Dictionary<int, long>[,] TimesScalar(Dictionary<int, long>[,] m, long[,] s)
        {
            var r = new Dictionary<int, long>[dim, dim];
            for (int i = 0; i < dim; i++) for (int k = 0; k < dim; k++)
            {
                if (m[i, k] is null) continue;
                for (int j = 0; j < dim; j++)
                {
                    if (s[k, j] == 0) continue;
                    r[i, j] ??= new Dictionary<int, long>();
                    foreach (var kv in m[i, k]) r[i, j][kv.Key] = r[i, j].GetValueOrDefault(kv.Key) + kv.Value * s[k, j];
                }
            }
            return r;
        }

        Dictionary<int, long>[,] TimesH(Dictionary<int, long>[,] m)
        {
            var r = new Dictionary<int, long>[dim, dim];
            for (int h = 0; h < d; h++)
            {
                var s = hopMats[h];
                for (int i = 0; i < dim; i++) for (int k = 0; k < dim; k++)
                {
                    if (m[i, k] is null) continue;
                    for (int j = 0; j < dim; j++)
                    {
                        if (s[k, j] == 0) continue;
                        foreach (var kv in m[i, k])
                        {
                            if (Digit(kv.Key, h) >= mult[h]) continue;          // beyond the word's multiplicity
                            r[i, j] ??= new Dictionary<int, long>();
                            int key = kv.Key + Unit(h);
                            r[i, j][key] = r[i, j].GetValueOrDefault(key) + kv.Value * s[k, j];
                        }
                    }
                }
            }
            return r;
        }

        var poly = new Poly();
        for (int p = 0; p <= n; p++)
        {
            var m = FromScalar(SiteOp(Raise, L));
            for (int i = 0; i < p; i++) m = TimesH(m);
            m = TimesScalar(m, SiteOp(Lower, K));
            for (int i = p; i < n; i++) m = TimesH(m);
            long tr = 0;
            for (int i = 0; i < dim; i++) if (m[i, i] is not null) tr += m[i, i].GetValueOrDefault(target);
            if (tr != 0) poly.Add((p, n - p), new BigRational(tr, Fact(p) * Fact(n - p)));
        }
        return poly;
    }

    // ---- the orders: the chance that the given sites' σ^± alternate round the circle ----
    private static Poly Alternate(IReadOnlyList<(int A, int B)> hops, IReadOnlyList<int> sites)
    {
        var poly = new Poly();
        int n = hops.Count;
        foreach (var perm in Permutations(n))
            for (int q = 0; q <= n; q++)
            {
                var ev = new Dictionary<int, List<int>>();
                void Put(int s, int sign) { if (!ev.TryGetValue(s, out var l)) ev[s] = l = new List<int>(); l.Add(sign); }
                Put(L, +1);                                                     // σ⁺_l at 0
                for (int i = 0; i < q; i++) { Put(hops[perm[i]].A, -1); Put(hops[perm[i]].B, +1); }
                Put(K, -1);                                                     // σ⁻_k at y
                for (int i = q; i < n; i++) { Put(hops[perm[i]].A, -1); Put(hops[perm[i]].B, +1); }
                bool ok = sites.All(s => ev.TryGetValue(s, out var e) && Enumerable.Range(0, e.Count).All(i => e[i] != e[(i + 1) % e.Count]));
                if (ok) poly.Add((n - q, q), new BigRational(1, Fact(q) * Fact(n - q)));
            }
        return poly;
    }

    // ---- the classes ----
    /// <summary>A word of a class: the long side's walk with the bond, the ends of the bond on that walk, whether a hop
    /// stands twice on that side, the sign of its loop, and the instance it belongs to (the parts of one instance add up).
    /// The other side's hops, as the operators write them (the lone hop l → k with one hop against four, the detour
    /// l → j → k with two against three), are read only by the variant of the rule that halves wherever a hop stands twice
    /// in the whole term.</summary>
    public sealed record ClassCase(Split Split, Place Place, string Instance, string Label, (int A, int B)[] Hops, int[] Ends, bool Twice, int Sign)
    {
        public (int A, int B)[] OtherSide => Split == Split.OneAgainstFour ? new[] { (L, K) } : new[] { (L, J), (J, K) };
        public bool TwiceInTheWholeTerm => Hops.Concat(OtherSide).GroupBy(h => h).Any(g => g.Count() > 1);
    }

    private static readonly (int, int)[] Detour = { (L, J), (J, K) };
    private static readonly (int, int)[] Direct = { (L, K) };

    private static (int, int)[] With((int, int)[] walk, params (int, int)[] bond) => walk.Concat(bond).ToArray();

    public static IReadOnlyList<ClassCase> Cases { get; } = new[]
    {
        new ClassCase(Split.OneAgainstFour, Place.OffTheTriangle, "off", "a bond off the triangle, one hop against four", With(Detour, (M, Q), (Q, M)), new int[0], false, 1),
        new ClassCase(Split.OneAgainstFour, Place.HangingAtLOrK, "at l", "a bond hanging at l, one hop against four", With(Detour, (L, M), (M, L)), new[] { L }, false, 1),
        new ClassCase(Split.OneAgainstFour, Place.HangingAtLOrK, "at k", "a bond hanging at k, one hop against four", With(Detour, (K, M), (M, K)), new[] { K }, false, 1),
        new ClassCase(Split.OneAgainstFour, Place.HangingAtJ, "at j", "a bond hanging at j, one hop against four", With(Detour, (J, M), (M, J)), new[] { J }, false, 1),
        new ClassCase(Split.OneAgainstFour, Place.EdgeThroughJ, "l–j", "the edge l–j, one hop against four (l → j twice)", With(Detour, (L, J), (J, L)), new[] { L, J }, true, 1),
        new ClassCase(Split.OneAgainstFour, Place.EdgeThroughJ, "j–k", "the edge j–k, one hop against four (j → k twice)", With(Detour, (J, K), (K, J)), new[] { J, K }, true, 1),
        new ClassCase(Split.OneAgainstFour, Place.EdgeLk, "l–k", "the edge l–k, one hop against four, the detour with the bond", With(Detour, (L, K), (K, L)), new[] { L, K }, false, 1),
        new ClassCase(Split.OneAgainstFour, Place.EdgeLk, "l–k", "the edge l–k, one hop against four, the word with φ₂ (l → k twice)", new[] { (L, K), (K, J), (J, L), (L, K) }, new[] { L, K }, true, -1),
        new ClassCase(Split.TwoAgainstThree, Place.OffTheTriangle, "off", "a bond off the triangle, two hops against three", With(Direct, (M, Q), (Q, M)), new int[0], false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.HangingAtLOrK, "at l", "a bond hanging at l, two hops against three", With(Direct, (L, M), (M, L)), new[] { L }, false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.HangingAtLOrK, "at k", "a bond hanging at k, two hops against three", With(Direct, (K, M), (M, K)), new[] { K }, false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.HangingAtJ, "at j", "a bond hanging at j, two hops against three (j a spectator)", With(Direct, (J, M), (M, J)), new int[0], false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.EdgeThroughJ, "l–j", "the edge l–j, two hops against three (j a spectator)", With(Direct, (L, J), (J, L)), new[] { L }, false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.EdgeThroughJ, "j–k", "the edge j–k, two hops against three (j a spectator)", With(Direct, (J, K), (K, J)), new[] { K }, false, 1),
        new ClassCase(Split.TwoAgainstThree, Place.EdgeLk, "l–k", "the edge l–k, two hops against three (l → k twice)", With(Direct, (L, K), (K, L)), new[] { L, K }, true, 1),
    };

    /// <summary>One word's value per the class, on the two routes, as polynomials in y and integrated.</summary>
    public sealed record ClassReading(ClassCase Case, string Operators, BigRational ByOperators, string Chance, BigRational ByOrders,
        bool PolynomialsMeet)
    {
        public bool RoutesMeet => PolynomialsMeet && ByOperators == ByOrders;
    }

    /// <summary>One instance of a class: its words added up, on both routes, against the transport proof's fraction.</summary>
    public sealed record SumReading(Split Split, Place Place, string Instance, BigRational ByOperators, BigRational ByOrders, BigRational Expected)
    {
        public bool Holds => ByOperators == Expected && ByOrders == Expected;
    }

    public sealed record WeightReading(Place Place, BigRational Weight, int Expected)
    {
        public bool Holds => Weight == Expected;
    }

    public sealed record OperatorReading(string Label, string Polynomial, string Expected, bool Holds);

    public enum Halving { AtEveryY, AfterTheIntegral, None }

    public sealed record JointReading(string Label, string Joint, string Expected, bool JointHolds, Halving Halving,
        string ValueAgainstTouch, bool ValueHolds)
    {
        public bool Holds => JointHolds && ValueHolds;
    }

    public IReadOnlyList<OperatorReading> Operators { get; }
    public IReadOnlyList<ClassReading> ClassValues { get; }
    public IReadOnlyList<SumReading> Classes { get; }
    public IReadOnlyList<WeightReading> Weights { get; }
    public IReadOnlyList<JointReading> Joints { get; }
    public bool ControlNoHalvingMisses { get; }
    public bool ControlNoFactorPerEndMisses { get; }
    public bool ControlHalvingAnywhereMisses { get; }
    /// <summary>The detour with the bond on the edge l–k, one hop against four, under the variant that halves wherever a
    /// hop stands twice in the whole term: 7/240 against the rule's 7/120.</summary>
    public BigRational HalvingAnywhereDetourLk { get; }
    public bool JointZeroOnlyAtOppositeMarks { get; }
    public BigRational PlusTwo { get; }
    public BigRational WordPhi2 { get; }

    public TouchRuleEdgesWitness()
    {
        var phi1 = Poly.Of(TouchRuleEdges.Phi1);
        var phi2 = Poly.Of(TouchRuleEdges.Phi2);
        var eighth = new BigRational(1, 8);

        // the classes on both routes
        var values = new List<ClassReading>();
        var amplitudes = new Dictionary<string, Poly>();
        foreach (var c in Cases)
        {
            var a = Amplitude(c.Hops).Scaled(1 / Kappa);
            amplitudes[c.Label] = a;
            var share = c.Split == Split.OneAgainstFour ? BigRational.One : new BigRational(1, 2);
            var opClass = a.Scaled(share * c.Sign);
            var chance = c.Ends.Length == 0 ? Poly.Constant(BigRational.One) : Alternate(c.Hops, c.Ends);
            var orderClass = chance.Scaled(eighth * (1 << c.Ends.Length) / (c.Twice ? 2 : 1) * c.Sign);
            values.Add(new ClassReading(c, a.ToString(), opClass.Integral(), chance.ToString(), orderClass.Integral(), opClass.SameAs(orderClass)));
        }
        ClassValues = values;
        Classes = values.GroupBy(v => (v.Case.Split, v.Case.Place, v.Case.Instance)).Select(g =>
            new SumReading(g.Key.Split, g.Key.Place, g.Key.Instance,
                g.Aggregate(BigRational.Zero, (s, v) => s + v.ByOperators), g.Aggregate(BigRational.Zero, (s, v) => s + v.ByOrders),
                TouchRuleEdges.Fraction(g.Key.Split, g.Key.Place))).ToList();
        Weights = Enum.GetValues<Place>().Select(pl =>
            new WeightReading(pl, 120 * Enum.GetValues<Split>().Aggregate(BigRational.Zero, (s, sp) =>
                s + Classes.First(x => x.Split == sp && x.Place == pl).ByOperators), TouchRuleEdges.Weight(pl))).ToList();

        // variants of the order route's rule that must miss the fractions: without its halving, without its factor per
        // end, and halving wherever a hop stands twice in the whole term instead of on its own side, the last read on the
        // edge l–k with one hop against four, the instance the +2 stands on
        BigRational OrdersWith(ClassCase c, Func<ClassCase, bool> halve, bool keepFactor) =>
            (c.Ends.Length == 0 ? Poly.Constant(BigRational.One) : Alternate(c.Hops, c.Ends)).Integral() * eighth
            * (keepFactor ? 1 << c.Ends.Length : 1) / (halve(c) ? 2 : 1) * c.Sign;
        bool Misses(IEnumerable<ClassCase> cases, Func<ClassCase, bool> halve, bool keepFactor) =>
            cases.GroupBy(c => (c.Split, c.Place, c.Instance)).Any(g =>
                g.Aggregate(BigRational.Zero, (s, c) => s + OrdersWith(c, halve, keepFactor)) != TouchRuleEdges.Fraction(g.Key.Split, g.Key.Place));
        ControlNoHalvingMisses = Misses(Cases, c => false, keepFactor: true);
        ControlNoFactorPerEndMisses = Misses(Cases, c => c.Twice, keepFactor: false);
        var edgeLk = Cases.Where(c => c.Split == Split.OneAgainstFour && c.Place == Place.EdgeLk).ToList();
        ControlHalvingAnywhereMisses = Misses(edgeLk, c => c.TwiceInTheWholeTerm, keepFactor: true);
        HalvingAnywhereDetourLk = OrdersWith(edgeLk.Single(c => c.Sign > 0), c => c.TwiceInTheWholeTerm, keepFactor: true);

        // the operators on the edge l–k at every y: φ₁/2 and φ₂/2
        var aPhi1 = amplitudes["the edge l–k, one hop against four, the detour with the bond"];
        var aPhi2 = amplitudes["the edge l–k, one hop against four, the word with φ₂ (l → k twice)"];
        Operators = new[]
        {
            new OperatorReading("the detour with the bond l–k walked there and back, over κ", aPhi1.ToString(), phi1.Scaled(new BigRational(1, 2)).ToString(), aPhi1.SameAs(phi1.Scaled(new BigRational(1, 2)))),
            new OperatorReading("the word with the direct hop twice, over κ", aPhi2.ToString(), phi2.Scaled(new BigRational(1, 2)).ToString(), aPhi2.SameAs(phi2.Scaled(new BigRational(1, 2)))),
        };
        WordPhi2 = 120 * values.Single(v => v.Case.Label.Contains("the word with φ₂")).ByOrders;

        // the joint terms
        var touch = TouchRuleEdges.TouchCount(2) / eighth;          // the touch count of an edge, per the bond off the triangle's 1/8
        var xmy = new Poly();
        xmy.Add((1, 0), 1);
        xmy.Add((0, 1), -1);
        var jointCases = new (string Label, (int, int)[] Hops, int E1, int E2, Halving Halving, Poly? Expected)[]
        {
            ("the edge l–j, one hop against four", With(Detour, (L, J), (J, L)), L, J, Halving.AtEveryY, Poly.Constant(new BigRational(1, 3))),
            ("the edge j–k, one hop against four", With(Detour, (J, K), (K, J)), J, K, Halving.AtEveryY, Poly.Constant(new BigRational(1, 3))),
            ("the edge l–k, two hops against three", With(Direct, (L, K), (K, L)), L, K, Halving.AfterTheIntegral, xmy.Times(xmy)),
            ("the edge l–k, one hop against four, the detour with the bond", With(Detour, (L, K), (K, L)), L, K, Halving.None, null),
        };
        var ys = new[] { BigRational.Zero, new BigRational(1, 7), new BigRational(2, 9), new BigRational(1, 3), new BigRational(1, 2), new BigRational(5, 6), BigRational.One };
        var joints = new List<JointReading>();
        foreach (var (label, hops, e1, e2, halving, expected) in jointCases)
        {
            var c1 = Alternate(hops, new[] { e1 });
            var c2 = Alternate(hops, new[] { e2 });
            var cb = Alternate(hops, new[] { e1, e2 });
            var joint = Poly.Constant(1).Plus(c1.Scaled(-2)).Plus(c2.Scaled(-2)).Plus(cb.Scaled(4));
            var third = Poly.Constant(new BigRational(1, 3));
            bool ends = c1.SameAs(third) && c2.SameAs(third);
            // the value per the bond off the triangle's 1/8: ⟨(1 − θ)(1 − θ′)⟩ = 4c_both, halved where a hop stands twice
            var value = cb.Scaled(halving == Halving.None ? 4 : 2);
            bool jointHolds;
            bool valueHolds;
            string against;
            switch (halving)
            {
                case Halving.AtEveryY:
                    jointHolds = ends && joint.SameAs(expected!);
                    valueHolds = value.SameAs(Poly.Constant(touch));
                    against = $"halved, the touch count {touch} per the off bond's 1/8 at every y";
                    break;
                case Halving.AfterTheIntegral:
                    jointHolds = ends && joint.SameAs(expected!);
                    valueHolds = value.Integral() == touch && !value.SameAs(Poly.Constant(touch));
                    against = $"halved, the touch count {touch} per the off bond's 1/8 after the integral over y, not at every y";
                    break;
                default:
                    jointHolds = ends && ys.All(y => joint.At(y) == TouchRuleEdges.JointLkOneAgainstFour(y)) && cb.SameAs(phi1);
                    valueHolds = value.Integral() - touch == new BigRational(2, 15);
                    against = $"nothing halved in these terms, {value.Integral()} per the off bond's 1/8 against the touch count {touch}: " +
                              "the joint term's 2/15 stands, the chance that both ends alternate being φ₁";
                    PlusTwo = 120 * eighth * joint.Integral();
                    JointZeroOnlyAtOppositeMarks = ys.All(y => (joint.At(y) == BigRational.Zero) == (y == new BigRational(1, 2)));   // at the seven points read
                    break;
            }
            joints.Add(new JointReading(label, joint.ToString(), expected?.ToString() ?? "(x − y)²·(1 + 2xy)/3", jointHolds, halving, against, valueHolds));
        }
        Joints = joints;
    }

    public bool AllHold =>
        Operators.All(x => x.Holds) && ClassValues.All(x => x.RoutesMeet) && Classes.All(x => x.Holds) && Weights.All(x => x.Holds)
        && Joints.All(x => x.Holds) && ControlNoHalvingMisses && ControlNoFactorPerEndMisses && ControlHalvingAnywhereMisses
        && JointZeroOnlyAtOppositeMarks
        && PlusTwo == TouchRuleEdges.JointTermInTheWeight && WordPhi2 == TouchRuleEdges.WordPhi2InTheWeight;

    public string DisplayName => "TouchRuleEdgesWitness (the hopping bonds on and beside the triangle: their classes, the joint terms and the +2)";

    public string Summary =>
        $"the long side's g_n on five sites, read with the operators and the couplings, over κ and times the class's share of the " +
        $"column (all of g₄'s, half of g₃'s) and the minus of the word with φ₂, and counting the orders round the circle with the " +
        $"base 1/8, the page's factor per end and halving and the same minus, give the same polynomial in y " +
        $"{(ClassValues.All(x => x.RoutesMeet) ? "on every word" : "NOT on every word")} of the {ClassValues.Count} (on the " +
        $"{ClassValues.Count(x => x.Case.Ends.Length > 0)} with an end on the walk a count, on the others the base 1/8); the {Classes.Count} instances {(Classes.All(x => x.Holds) ? "are" : "are NOT")} " +
        $"the transport proof's fractions and the five weights {(Weights.All(x => x.Holds) ? "are" : "are NOT")} Theorem B's 30, 20, 25, 15, 8; on the " +
        $"edge l–k the operators {(Operators.All(x => x.Holds) ? "are" : "are NOT")} φ₁/2 and φ₂/2 at every y; the joint terms " +
        $"{(Joints.All(x => x.JointHolds) ? "are" : "are NOT")} 1/3, 1/3, (x − y)² and (x − y)²·(1 + 2xy)/3, the halved ones " +
        $"{(Joints.Where(x => x.Halving != Halving.None).All(x => x.ValueHolds) ? "giving back" : "NOT giving back")} the touch count (the third after the " +
        $"integral over y); in the terms of the detour with the bond on the edge l–k nothing halves and the joint term gives {Signed(PlusTwo)}, " +
        $"{(JointZeroOnlyAtOppositeMarks ? "zero at y = 1/2 and at none of the other points read" : "NOT zero only at y = 1/2")}, and the word with φ₂, " +
        $"halved, gives {Signed(WordPhi2)}; the rule without its halving {(ControlNoHalvingMisses ? "misses" : "does NOT miss")}, without its factor " +
        $"per end {(ControlNoFactorPerEndMisses ? "misses" : "does NOT miss")}, halving wherever a hop stands twice in the whole term " +
        $"{(ControlHalvingAnywhereMisses ? "misses" : "does NOT miss")} on the edge l–k, the detour with the bond {HalvingAnywhereDetourLk}.";

    private static string Signed(BigRational v) => v.IsZero ? "0" : v.Numerator.Sign > 0 ? "+" + v : "−" + (-v);

    private static string Words(Split s, Place p) =>
        (p switch
        {
            Place.OffTheTriangle => "a bond off the triangle",
            Place.HangingAtLOrK => "a bond hanging at l or k",
            Place.HangingAtJ => "a bond hanging at j",
            Place.EdgeThroughJ => "an edge through j",
            _ => "the edge l–k",
        }) + (s == Split.OneAgainstFour ? ", one hop against four" : ", two hops against three");

    public IEnumerable<IInspectable> Children
    {
        get
        {
            foreach (var x in Operators)
                yield return new InspectableNode(displayName: "operators: " + x.Label,
                    summary: $"{x.Polynomial} against {x.Expected}: {(x.Holds ? "equal" : "DIFFERENT")}.", provenance: NodeProvenance.Live);
            foreach (var x in ClassValues)
                yield return new InspectableNode(displayName: x.Case.Label,
                    summary: $"the operators' column over κ {x.Operators}, the class " + (x.Case.Split == Split.TwoAgainstThree ? "half of it" : "it") +
                             (x.Case.Sign < 0 ? " with a minus" : "") + $", integrated over y {x.ByOperators}; the chance that the ends on the walk alternate {x.Chance}, " +
                             $"times 1/8·2^{x.Case.Ends.Length}" + (x.Case.Twice ? ", halved" : "") + (x.Case.Sign < 0 ? ", with a minus" : "") +
                             $", integrated over y {x.ByOrders}; {(x.RoutesMeet ? "the routes meet at every y" : "the routes DIFFER")}.",
                    provenance: NodeProvenance.Live);
            foreach (var x in Classes)
                yield return new InspectableNode(displayName: $"{Words(x.Split, x.Place)} ({x.Instance})",
                    summary: $"{x.ByOperators} by the operators, {x.ByOrders} by the orders, against the transport proof's {x.Expected}: {(x.Holds ? "equal" : "DIFFERENT")}.",
                    provenance: NodeProvenance.Live);
            foreach (var x in Weights)
                yield return new InspectableNode(displayName: $"Theorem B's weight, {Words(Split.OneAgainstFour, x.Place).Split(',')[0]}",
                    summary: $"{x.Weight} against {x.Expected}: {(x.Holds ? "equal" : "DIFFERENT")}.", provenance: NodeProvenance.Live);
            foreach (var x in Joints)
                yield return new InspectableNode(displayName: "joint term, " + x.Label,
                    summary: $"⟨θ·θ′⟩ {x.Joint} against {x.Expected}: {(x.JointHolds ? "equal" : "DIFFERENT")}; {x.ValueAgainstTouch}: {(x.ValueHolds ? "so" : "NOT so")}.",
                    provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
