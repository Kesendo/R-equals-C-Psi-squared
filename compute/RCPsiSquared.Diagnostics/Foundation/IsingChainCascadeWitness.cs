using System.Globalization;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The cascade on the Ising chain live (claim <see cref="IsingChainCascadeClaim"/>, page
/// <c>experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md</c>): a transverse-field Ising chain with a Z field on its last
/// site and one jump on its first, couplings and 2γ integers.
///
/// <para><b>Beside the page's gate.</b> The first and the fourth reading take the gate's own route, integer strings and
/// ranks modulo a prime, in a second implementation. The second has no counterpart there. For the third the gate compares
/// spectra and for the fifth it solves in floats; here both are exact, the integral of (3) excepted.</para>
/// <list type="number">
///   <item>Formula (2) against the commutator, string by string with phases, at lengths up to 64 sites
///   (<see cref="ReadElement"/>).</item>
///   <item>The other direction: the hopping matrix is read off the commutators of H with the 2N + 1 strings, not written
///   down, and the null space over ℚ of that matrix with the light on T₀ is compared with (2) (<see cref="ReadHopping"/>). With C₀ the hopping without the
///   light and e the place T₀, the vectors C₀ⁿe have rank 2N modulo a prime, which bounds the rank from below, and all of
///   them stand across W, which bounds it from above. So W is the only mode the light spares, and with the even sums that
///   leaves each end one dimension.</item>
///   <item>The even sums as an operator identity: on each of the 4^N strings, written as a product of an even number of
///   the S_k and T_k, L is the one-particle matrix on each factor (<see cref="ReadOneParticleForm"/>). The spectrum
///   follows without an eigensolver.</item>
///   <item>Both ends counted on the spans of strings (<see cref="CountEnds"/>): the ranks modulo a prime bound each end
///   from above, the identity and, where it stands there, W from below, so a far count of 0 is exact and so is a count of 1 at an end where one of them stands.</item>
///   <item>The coefficient of ε² in the shift as a fraction, twice (<see cref="ReadShift"/>): from K u = VW on the strings
///   that VW reaches, a matrix of commutators that does not use the hopping chain, and from the chain on products of
///   2(N − s) − 1 of its 2N + 1 places, a matrix with no string in it. The two are one linear problem written twice
///   (Jacobi's rule for complementary minors, up to a sign on every second place), so what meets is the step between them and two codes. Beside them the
///   determinant and the integral of (3) as the page writes them, in floats (<see cref="ReadIntegral"/>).</item>
/// </list>
///
/// <para>Args: <c>--N</c> (2..<see cref="MaxN"/>, default 4): the ends and the shift are read at this length, the even
/// sums at every length from 2 up to it. The other readings have lengths of their own: the element up to 64 sites, the
/// hopping matrix up to 12, the integral at 3.</para></summary>
public sealed class IsingChainCascadeWitness : IInspectable
{
    /// <summary>A cost guard for the counts and the shift; the claim carries no such bound.</summary>
    public const int MaxN = 5;

    private const long P = 998244353;

    /// <summary>One chain: the N − 1 bonds, the N transverse fields, the Z field on the last site and 2γ, all integers.</summary>
    public sealed record Chain(BigInteger[] J, BigInteger[] H, BigInteger A, BigInteger TwoGamma)
    {
        public int N => H.Length;

        /// <summary>b_k: the bond to the next site, and on the last site the Z field.</summary>
        public BigInteger Bond(int k) => k < N - 1 ? J[k] : A;

        public BigInteger[] Coefficients => IsingChainCascadeClaim.Coefficients(J, H, A);
    }

    /// <summary>Uneven couplings of both signs, none zero except as asked.</summary>
    public static Chain Uneven(int n, bool endField = true) =>
        new(Enumerable.Range(0, n - 1).Select(k => UnevenJ[k % UnevenJ.Length]).ToArray(),
            Enumerable.Range(0, n).Select(k => UnevenH[k % UnevenH.Length]).ToArray(), endField ? 6 : 0, 5);

    private static readonly BigInteger[] UnevenJ = { 7, -5, 9, 4, -11, 6, 8 }, UnevenH = { 3, 4, -2, 5, -6 };

    /// <summary>Equal couplings, h/J = 3/5 and γ/J = 1/2 as on the page, in units where J = 5.</summary>
    public static Chain Equal(int n, bool endField = true) =>
        new(Enumerable.Repeat((BigInteger)5, n - 1).ToArray(), Enumerable.Repeat((BigInteger)3, n).ToArray(), endField ? 5 : 0, 5);

    // ---- strings ----

    private static void CheckLength(int n)
    {
        if (n < 1 || n > PauliMask.MaxSites) throw new ArgumentOutOfRangeException(nameof(n), n, $"a string holds 1 to {PauliMask.MaxSites} sites");
    }

    private static ulong Low(int k) => k >= 64 ? ulong.MaxValue : (1UL << k) - 1;

    /// <summary>The string on place p of the hopping chain: S_k at p = 2k, T_k at p = 2k + 1.</summary>
    public static PauliMask Place(int p, int n)
    {
        CheckLength(n);
        int k = p / 2;
        if (p < 0 || p > 2 * n) throw new ArgumentOutOfRangeException(nameof(p), p, $"places run from 0 to {2 * n}");
        if (p == 2 * n) return new PauliMask(Low(n), 0);
        return new PauliMask(Low(k) | (p % 2 == 1 ? 1UL << k : 0), 1UL << k);
    }

    /// <summary>H as strings and integers, with Z fields added on the sites named.</summary>
    public static List<(PauliMask S, BigInteger C)> Hamiltonian(Chain c, IReadOnlyDictionary<int, BigInteger>? zFields = null)
    {
        CheckLength(c.N);
        if (zFields?.Keys.Any(k => k < 0 || k >= c.N) == true)
            throw new ArgumentOutOfRangeException(nameof(zFields), string.Join(", ", zFields.Keys), $"the sites run from 0 to {c.N - 1}");
        var h = new List<(PauliMask, BigInteger)>();
        for (int k = 0; k < c.N; k++)
        {
            if (!c.H[k].IsZero) h.Add((new PauliMask(1UL << k, 0), c.H[k]));
            if (k < c.N - 1 && !c.J[k].IsZero) h.Add((new PauliMask(0, 3UL << k), c.J[k]));
            var z = (k == c.N - 1 ? c.A : BigInteger.Zero) + (zFields is not null && zFields.TryGetValue(k, out var e) ? e : BigInteger.Zero);
            if (!z.IsZero) h.Add((new PauliMask(0, 1UL << k), z));
        }
        return h;
    }

    /// <summary>−i[H, op] in the string basis, exactly: an anticommuting pair gives −i·2·i^k·(product) with k odd.</summary>
    public static Dictionary<PauliMask, BigInteger> Commutator(IReadOnlyList<(PauliMask S, BigInteger C)> h, IReadOnlyDictionary<PauliMask, BigInteger> op)
    {
        var r = new Dictionary<PauliMask, BigInteger>();
        foreach (var (p, x) in op)
            foreach (var (t, c) in h)
            {
                if (PauliMask.Commute(t, p)) continue;
                var (prod, k) = PauliMask.Multiply(t, p);
                r[prod] = r.GetValueOrDefault(prod) + (k == 1 ? 2 : -2) * c * x;
            }
        foreach (var z in r.Where(kv => kv.Value.IsZero).Select(kv => kv.Key).ToList()) r.Remove(z);
        return r;
    }

    private static Dictionary<PauliMask, BigInteger> One(PauliMask p) => new() { [p] = BigInteger.One };

    /// <summary>W of formula (2) as strings and integers.</summary>
    public static Dictionary<PauliMask, BigInteger> Element(Chain c)
    {
        var k = c.Coefficients;
        return Enumerable.Range(0, c.N + 1).Where(i => !k[i].IsZero).ToDictionary(i => Place(2 * i, c.N), i => k[i]);
    }

    // ---- reading 1: formula (2) against the commutator ----

    /// <summary>Terms left in [H, W]; whether every string of W anticommutes with Y₀; whether W² is Σc² times 1; and the
    /// terms left with one sign of (2) turned, and with a Z field added one site before the last.</summary>
    public sealed record ElementReading(int N, int Strings, int Left, bool Lit, bool SquareIsScalar, int LeftWithASignTurned, int LeftWithAnInnerField)
    {
        public bool Holds => Left == 0 && Lit && SquareIsScalar;
    }

    /// <param name="candidate">another operator to put in W's place.</param>
    public static ElementReading ReadElement(Chain c, Dictionary<PauliMask, BigInteger>? candidate = null)
    {
        var h = Hamiltonian(c); var w = candidate ?? Element(c); var light = Place(1, c.N);
        var square = new Dictionary<PauliMask, GaussianInteger>();
        foreach (var (p, x) in w)
            foreach (var (q, y) in w)
            {
                var (prod, k) = PauliMask.Multiply(p, q);
                GaussianInteger v = x * y;
                for (int i = 0; i < k; i++) v *= GaussianInteger.I;
                square[prod] = (square.TryGetValue(prod, out var old) ? old : GaussianInteger.Zero) + v;
            }
        BigInteger norm = w.Values.Aggregate(BigInteger.Zero, (s, x) => s + x * x);
        bool scalar = !norm.IsZero && square.All(kv => kv.Value == (kv.Key.IsIdentity ? (GaussianInteger)norm : GaussianInteger.Zero));
        var turned = new Dictionary<PauliMask, BigInteger>(w);
        var last = w.Keys.Last(); turned[last] = -turned[last];
        int inner = c.N < 2 ? 0 : Commutator(Hamiltonian(c, new Dictionary<int, BigInteger> { [c.N - 2] = 1 }), w).Count;
        return new ElementReading(c.N, w.Count, Commutator(h, w).Count, w.Keys.All(p => !PauliMask.Commute(p, light)), scalar,
            Commutator(h, turned).Count, inner);
    }

    // ---- reading 2: the hopping matrix off the commutators, its null space, and what the light reaches ----

    /// <summary>The matrix of −i[H, ·] on the 2N + 1 strings, column = source, read off the commutators; null when some
    /// commutator leaves their span, as it does under a Z field before the last site.</summary>
    public static BigInteger[,]? MeasuredHopping(Chain c, IReadOnlyDictionary<int, BigInteger>? zFields = null)
    {
        int d = 2 * c.N + 1; var h = Hamiltonian(c, zFields);
        var at = Enumerable.Range(0, d).ToDictionary(p => Place(p, c.N), p => p);
        var m = new BigInteger[d, d];
        for (int p = 0; p < d; p++)
            foreach (var (s, x) in Commutator(h, One(Place(p, c.N))))
            {
                if (!at.TryGetValue(s, out int row)) return null;
                m[row, p] = x;
            }
        return m;
    }

    /// <summary>The page's (1): one particle on 2N + 1 places, S_k → −2h_k T_k + 2b_{k−1} T_{k−1}, T_k → 2h_k S_k − 2b_k S_{k+1}.</summary>
    public static BigInteger[,] Hopping(Chain c)
    {
        int d = 2 * c.N + 1; var m = new BigInteger[d, d];
        for (int k = 0; k < c.N; k++)
        {
            m[2 * k + 1, 2 * k] = -2 * c.H[k]; m[2 * k, 2 * k + 1] = 2 * c.H[k];
            m[2 * k + 2, 2 * k + 1] = -2 * c.Bond(k); m[2 * k + 1, 2 * k + 2] = 2 * c.Bond(k);
        }
        return m;
    }

    /// <summary>Whether the measured matrix is (1); the dimension of the null space of that matrix with −2γ added on T₀, which
    /// is what the hopping and the light both send to zero; whether it is the line of W; and the rank of what the hopping
    /// reaches from T₀, where light along Y stands, and from S₀, where light along Z on the first site stands.</summary>
    public sealed record HoppingReading(int N, bool IsFormulaOne, int NullDimension, bool NullVectorIsW, int ReachedFromT0, int ReachedFromS0);

    /// <param name="written">the chain whose (1) and (2) the measured matrix is held against, c itself if left out.</param>
    public static HoppingReading ReadHopping(Chain c, Chain? written = null)
    {
        written ??= c;
        if (written.N != c.N) throw new ArgumentException($"both chains need one length; got {c.N} and {written.N}", nameof(written));
        int d = 2 * c.N + 1; var m = MeasuredHopping(c) ?? throw new InvalidOperationException("the commutator left the strings");
        var f = Hopping(written); bool same = true;
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) same &= m[i, j] == f[i, j];
        // the null space of the one-particle generator: hopping plus −2γ on T₀
        var g = new BigRational[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) g[i, j] = m[i, j] - (i == 1 && j == 1 ? c.TwoGamma : 0);
        var ker = BigRationalLinearAlgebra.Nullspace(g);
        var k = written.Coefficients; var w = new BigInteger[d];
        for (int i = 0; i <= c.N; i++) w[2 * i] = k[i];
        bool isW = ker.Count == 1;
        if (isW)
            for (int i = 0; i < d; i++) for (int j = 0; j < i; j++) isW &= (ker[0][i] * w[j] - ker[0][j] * w[i]).IsZero;
        return new HoppingReading(c.N, same, ker.Count, isW, Reached(m, 1), Reached(m, 0));
    }

    // rank modulo a prime of e, Ce, C²e, …: a lower bound on the dimension that C carries the place e into
    private static int Reached(BigInteger[,] m, int place)
    {
        int d = m.GetLength(0); var v = new long[d]; v[place] = 1;
        var hop = new long[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) hop[i, j] = (long)(((m[i, j] % P) + P) % P);
        var rows = new List<Dictionary<int, long>>();
        for (int n = 0; n < d; n++)
        {
            rows.Add(Enumerable.Range(0, d).Where(i => v[i] != 0).ToDictionary(i => i, i => v[i]));
            var next = new long[d];
            for (int i = 0; i < d; i++) for (int j = Math.Max(0, i - 1); j <= Math.Min(d - 1, i + 1); j++) next[i] = (next[i] + hop[i, j] * v[j]) % P;
            v = next;
        }
        return PalindromeStringSpanWitness.SparseRank(rows, P);
    }

    // ---- reading 3: the even sums as an operator identity ----

    /// <summary>How many of the 4^N strings are products of the asked parity, and on how many L differs from the
    /// one-particle matrix acting on each factor.</summary>
    public sealed record OneParticleReading(int N, int Strings, int Misses);

    /// <param name="jumpPlace">1 for light along Y on site 0, 0 for light along Z there.</param>
    /// <param name="zFields">Z fields before the last site, which the one-particle matrix, built from c alone, does not know;
    /// one on the last site is c's a.</param>
    /// <param name="odd">reads the products of an odd number of strings instead, on which the damping is the other way round.</param>
    public static OneParticleReading ReadOneParticleForm(Chain c, int jumpPlace = 1, bool odd = false, IReadOnlyDictionary<int, BigInteger>? zFields = null)
    {
        int n = c.N, d = 2 * n + 1;
        if (n > 6) throw new ArgumentOutOfRangeException(nameof(c), n, "4^N strings are enumerated; guarded at N <= 6");
        if (jumpPlace is not (0 or 1)) throw new ArgumentOutOfRangeException(nameof(jumpPlace), jumpPlace, "0 (Z on site 0) or 1 (Y on site 0)");
        if (zFields?.ContainsKey(n - 1) == true) throw new ArgumentException("a Z field on the last site is the chain's a", nameof(zFields));
        var h = Hamiltonian(c, zFields); var hop = Hopping(c); var jump = Place(jumpPlace, n);
        // every product, its factors in the order of the places: i^Phase times a string
        var product = new (PauliMask S, int Phase)[1 << d];
        for (int a = 1; a < 1 << d; a++)
        {
            int top = BitOperations.Log2((uint)a); var (s, ph) = product[a ^ (1 << top)];
            var (q, k) = PauliMask.Multiply(s, Place(top, n));
            product[a] = (q, (ph + k) % 4);
        }
        var seen = new HashSet<PauliMask>(); int misses = 0;
        for (int a = 0; a < 1 << d; a++)
        {
            if ((BitOperations.PopCount((uint)a) % 2 == 1) != odd) continue;
            var (s, phase) = product[a]; seen.Add(s);
            var left = Commutator(h, One(s));
            if (!PauliMask.Commute(s, jump)) left[s] = left.GetValueOrDefault(s) - c.TwoGamma;
            // the prediction: each factor hops to a free neighbour (the order of the factors stays), −2γ if the lit place is filled
            void Subtract(int b, BigInteger x)
            {
                var (t, ph) = product[b]; int turn = ((ph - phase) % 4 + 4) % 4;
                if (turn % 2 == 1) throw new InvalidOperationException("two products of equally many strings differ by an odd power of i");
                left[t] = left.GetValueOrDefault(t) - (turn == 0 ? x : -x);
            }
            for (int p = 0; p < d; p++)
            {
                if ((a >> p & 1) == 0) continue;
                foreach (int q in new[] { p - 1, p + 1 })
                    if (q >= 0 && q < d && (a >> q & 1) == 0 && !hop[q, p].IsZero) Subtract(a ^ (1 << p) ^ (1 << q), hop[q, p]);
                if (p == jumpPlace) Subtract(a, -c.TwoGamma);
            }
            if (left.Values.Any(x => !x.IsZero)) misses++;
        }
        return new OneParticleReading(n, seen.Count, misses);
    }

    // ---- reading 4: the two ends ----

    /// <summary>Upper bounds by the rank modulo a prime; from below the identity at the near end, and at the far end W where
    /// it commutes with H and anticommutes with every jump.</summary>
    public sealed record EndCounts(int NearUpper, int FarUpper, bool WAtTheFarEnd)
    {
        /// <summary>Both counts known exactly: the near one is 1 and the far one is 0, or 1 by W.</summary>
        public bool Exact => NearUpper == 1 && (FarUpper == 0 || FarUpper == 1 && WAtTheFarEnd);
        public override string ToString() => $"({NearUpper}, {FarUpper})";
    }

    /// <param name="zFields">Z fields added to c's H. The element held against the far end stays that of c without them.</param>
    public static EndCounts CountEnds(Chain c, IReadOnlyList<PauliMask> jumps, IReadOnlyDictionary<int, BigInteger>? zFields = null)
    {
        int n = c.N;
        if (n > MaxN) throw new ArgumentOutOfRangeException(nameof(c), n, $"the spans hold up to 2·4^(N−1) strings; guarded at N <= {MaxN}");
        var h = Hamiltonian(c, zFields);
        int Kernel(bool lit)
        {
            var span = new List<PauliMask>();
            for (ulong x = 0; x < 1UL << n; x++)
                for (ulong z = 0; z < 1UL << n; z++)
                    if (jumps.All(j => PauliMask.Commute(j, new PauliMask(x, z)) != lit)) span.Add(new PauliMask(x, z));
            var cols = span.Select(s => Commutator(h, One(s)).ToDictionary(kv => (int)(kv.Key.X << n | kv.Key.Z), kv => (long)(((kv.Value % P) + P) % P))).ToList();
            return span.Count - PalindromeStringSpanWitness.SparseRank(cols, P);
        }
        var w = Element(c);
        bool atFarEnd = Commutator(h, w).Count == 0 && w.Keys.All(p => jumps.All(j => !PauliMask.Commute(p, j)));
        return new EndCounts(Kernel(false), Kernel(true), atFarEnd);
    }

    public static PauliMask[] YOnTheFirst => new[] { new PauliMask(1, 1) };
    public static PauliMask[] ZOnTheFirst => new[] { new PauliMask(0, 1) };
    public static PauliMask[] YOnEvery(int n) => Enumerable.Range(0, n).Select(k => new PauliMask(1UL << k, 1UL << k)).ToArray();

    /// <summary>Theorem 2 at length n: every nonempty choice of sites before the last and of signs, the field on site k of
    /// size k + 2 or as large as its bond, with and without the end field. The rows, how many different H they hold, and
    /// how many are not read as (1, 0).</summary>
    public static (int Rows, int Distinct, int Missed) ReadBrokenRows(int n)
    {
        int rows = 0, missed = 0, patterns = 1; var met = new HashSet<string>();
        for (int k = 0; k < n - 1; k++) patterns *= 3;
        foreach (bool end in new[] { true, false })
            foreach (bool likeBond in new[] { false, true })
            {
                var c = Uneven(n, end);
                for (int m = 1; m < patterns; m++)
                {
                    var f = new Dictionary<int, BigInteger>();
                    for (int k = 0, r = m; k < n - 1; k++, r /= 3)
                        if (r % 3 != 0) f[k] = (r % 3 == 1 ? 1 : -1) * (likeBond ? c.J[k] : k + 2);
                    met.Add(string.Join(";", Hamiltonian(c, f)));
                    var e = CountEnds(c, YOnTheFirst, f);
                    rows++; if (!(e.Exact && e.FarUpper == 0)) missed++;
                }
            }
        return (rows, met.Count, missed);
    }

    // ---- reading 5: the coefficient of ε² ----

    /// <summary>The coefficient of ε² in the shift of W's eigenvalue under ε·Z_s. OnStrings and OnTheChain are the two linear
    /// systems; each is read once as a scalar product and once as the square 2γ‖·‖² of the part the light leaves alone
    /// (strings) or stands on (chain).</summary>
    public sealed record ShiftReading(int N, int Site, BigRational OnStrings, BigRational OnStringsAsSquare, int StringUnknowns,
        BigRational OnTheChain, BigRational OnTheChainAsSquare, int ChainUnknowns)
    {
        public bool AllEqual => OnStrings == OnStringsAsSquare && OnStrings == OnTheChain && OnStrings == OnTheChainAsSquare;
        public double Value => ToDouble(OnStrings);
    }

    public static ShiftReading ReadShift(Chain c, int s)
    {
        if (c.N < 2 || c.N > MaxN) throw new ArgumentOutOfRangeException(nameof(c), c.N, $"the shift is solved at N in 2..{MaxN}");
        if (s < 0 || s > c.N - 2) throw new ArgumentOutOfRangeException(nameof(s), s, "the field stands on a site before the last");
        if (c.J.Any(x => x.IsZero) || c.H.Any(x => x.IsZero)) throw new ArgumentException("formula (3) asks every J_k and h_k to be nonzero", nameof(c));
        if (c.TwoGamma.Sign <= 0) throw new ArgumentException("the light has a positive rate", nameof(c));
        var (a, a2, na) = ShiftOnStrings(c, s);
        var (b, b2, nb) = ShiftOnTheChain(c, s);
        return new ShiftReading(c.N, s, a, a2, na, b, b2, nb);
    }

    // K u = VW with K = L + 2γ, V = −i[Z_s, ·], on the strings that K reaches from VW; ⟨VW, u⟩/⟨W, W⟩ and 2γ‖u₀‖²/⟨W, W⟩
    private static (BigRational, BigRational, int) ShiftOnStrings(Chain c, int s)
    {
        var h = Hamiltonian(c); var w = Element(c); var light = Place(1, c.N);
        var vw = Commutator(new[] { (new PauliMask(0, 1UL << s), BigInteger.One) }, w);
        var index = new Dictionary<PauliMask, int>(); var order = new List<PauliMask>();
        void Meet(PauliMask p) { if (index.TryAdd(p, order.Count)) order.Add(p); }
        foreach (var p in vw.Keys) Meet(p);
        var entries = new List<(int Row, int Col, BigInteger X)>();
        for (int i = 0; i < order.Count; i++)
        {
            var image = Commutator(h, One(order[i]));
            if (PauliMask.Commute(order[i], light)) image[order[i]] = image.GetValueOrDefault(order[i]) + c.TwoGamma;
            foreach (var (p, x) in image) { Meet(p); entries.Add((index[p], i, x)); }
        }
        var rhs = new BigInteger[order.Count];
        foreach (var (p, x) in vw) rhs[index[p]] = x;
        var u = Solve(order.Count, entries, rhs);
        BigInteger norm = w.Values.Aggregate(BigInteger.Zero, (t, x) => t + x * x);
        BigRational product = BigRational.Zero, square = BigRational.Zero;
        for (int i = 0; i < order.Count; i++)
        {
            product += u[i] * rhs[i];
            if (PauliMask.Commute(order[i], light)) square += u[i] * u[i];
        }
        return (product / norm, square * c.TwoGamma / norm, order.Count);
    }

    // C on antisymmetrised products of p = 2(N − s) − 1 places, C y = e, with e the product of the directions of the block
    // T_s, S_{s+1}, …, S_N across the part of W in it: on the block without S_k it is c_k times (−1)^(place of S_k in the
    // block), and that place is 2(k − s) − 1, odd for every k, so the sign is common and drops out. The two readings are
    // −4⟨e, y⟩/Σc² and 4·2γ‖y on the sets holding T₀‖²/Σc²
    private static (BigRational, BigRational, int) ShiftOnTheChain(Chain c, int s)
    {
        int d = 2 * c.N + 1, p = 2 * (c.N - s) - 1; var hop = Hopping(c); var coeff = c.Coefficients;
        var sets = Enumerable.Range(0, 1 << d).Where(a => BitOperations.PopCount((uint)a) == p).ToArray();
        var index = sets.Select((a, i) => (a, i)).ToDictionary(t => t.a, t => t.i);
        var entries = new List<(int, int, BigInteger)>();
        for (int i = 0; i < sets.Length; i++)
            for (int q = 0; q < d; q++)
            {
                if ((sets[i] >> q & 1) == 0) continue;
                foreach (int r in new[] { q - 1, q + 1 })
                    if (r >= 0 && r < d && (sets[i] >> r & 1) == 0 && !hop[r, q].IsZero)
                        entries.Add((index[sets[i] ^ (1 << q) ^ (1 << r)], i, hop[r, q]));
                if (q == 1) entries.Add((i, i, -c.TwoGamma));
            }
        int block = ((1 << d) - 1) & ~((1 << (2 * s + 1)) - 1);
        var e = new BigInteger[sets.Length];
        for (int k = s + 1; k <= c.N; k++) e[index[block ^ (1 << (2 * k))]] = coeff[k];
        var y = Solve(sets.Length, entries, e);
        BigInteger norm = coeff.Aggregate(BigInteger.Zero, (t, x) => t + x * x);
        BigRational product = BigRational.Zero, square = BigRational.Zero;
        for (int i = 0; i < sets.Length; i++)
        {
            product += y[i] * e[i];
            if ((sets[i] >> 1 & 1) == 1) square += y[i] * y[i];
        }
        return (-(product * 4) / norm, square * 4 * c.TwoGamma / norm, sets.Length);
    }

    /// <summary>A square integer system solved over ℚ: rows eliminated in integers, each divided by the common divisor of
    /// its entries.</summary>
    internal static BigRational[] Solve(int n, IEnumerable<(int Row, int Col, BigInteger X)> entries, BigInteger[] rhs)
    {
        var rows = new SortedDictionary<int, BigInteger>[n];
        for (int i = 0; i < n; i++) { rows[i] = new SortedDictionary<int, BigInteger>(); if (!rhs[i].IsZero) rows[i][n] = rhs[i]; }
        foreach (var (r, col, x) in entries) rows[r][col] = rows[r].GetValueOrDefault(col) + x;
        foreach (var row in rows) foreach (int k in row.Where(kv => kv.Value.IsZero).Select(kv => kv.Key).ToList()) row.Remove(k);
        var pivots = new SortedDictionary<int, BigInteger>[n];
        var open = new HashSet<int>(Enumerable.Range(0, n));
        for (int col = 0; col < n; col++)
        {
            var holders = open.Where(i => rows[i].ContainsKey(col)).ToList();
            if (holders.Count == 0) throw new InvalidOperationException("the system is singular");
            int piv = holders.OrderBy(i => rows[i].Count).ThenBy(i => i).First();
            open.Remove(piv); pivots[col] = rows[piv]; BigInteger lead = rows[piv][col];
            foreach (int i in holders)
            {
                if (i == piv) continue;
                BigInteger f = rows[i][col], g = BigInteger.GreatestCommonDivisor(f, lead), up = lead / g, down = f / g;
                var next = new SortedDictionary<int, BigInteger>();
                foreach (var (k, x) in rows[i]) next[k] = x * up;
                foreach (var (k, x) in rows[piv]) { var v = next.GetValueOrDefault(k) - x * down; if (v.IsZero) next.Remove(k); else next[k] = v; }
                BigInteger content = BigInteger.Zero;
                foreach (var x in next.Values) { content = BigInteger.GreatestCommonDivisor(content, x); if (content.IsOne) break; }
                if (content > BigInteger.One) foreach (int k in next.Keys.ToList()) next[k] /= content;
                rows[i] = next;
            }
        }
        var sol = new BigRational[n];
        for (int col = n - 1; col >= 0; col--)
        {
            var v = BigRational.Zero; BigRational lead = BigRational.One;
            foreach (var (k, x) in pivots[col])
                if (k == col) lead = x; else if (k == n) v += x; else v -= sol[k] * x;
            sol[col] = v / lead;
        }
        return sol;
    }

    internal static double ToDouble(BigRational x)
    {
        if (x.IsZero) return 0;
        // 80 bits of the quotient, then the shift undone
        int shift = 80 - (int)(BigInteger.Abs(x.Numerator).GetBitLength() - x.Denominator.GetBitLength());
        var q = shift >= 0 ? (x.Numerator << shift) / x.Denominator : x.Numerator / (x.Denominator << -shift);
        return Math.ScaleB((double)q, -shift);
    }

    // ---- the integral of (3), as the page writes it ----

    /// <summary>4w_s·∫₀^T det[Eᵀe^{Ct}E]dt by Simpson's rule at a number of steps and at twice as many, against the fraction,
    /// and the determinant at T. Order is the base-2 logarithm of the ratio of the two distances.
    ///
    /// <para>The determinant is gone at T, so Simpson's error is a series in its odd derivatives at t = 0, the third first
    /// (the rule cancels the first). Without the light the hopping is antisymmetric and the determinant even in t. The light
    /// enters once the block has reached T₀ and come back, 2s hops each way, so for s ≥ 1 the first odd power of t is
    /// 4s + 1, with a coefficient that is never zero, and the order is 4s + 2. At s = 0 the third derivative is
    /// 2γ·(8h₀²/w₀ − (2γ)²): the order is Simpson's own 4 at every rate but the one where this vanishes.</para></summary>
    public sealed record IntegralReading(int N, int Site, double Fraction, double Coarse, double Fine, double Tail)
    {
        public double Order => Math.Log2(Math.Abs(Coarse - Fraction) / Math.Abs(Fine - Fraction));
        /// <summary>The derived order, at s = 0 away from the rate named above.</summary>
        public int ExpectedOrder => Site == 0 ? 4 : 4 * Site + 2;
    }

    /// <param name="until">T; long enough for the determinant to be gone, and T/steps small against one over the couplings and 2γ.</param>
    /// <param name="steps">an even number, as Simpson's rule asks.</param>
    public static IntegralReading ReadIntegral(Chain c, int s, double until, int steps)
    {
        if (steps < 2 || steps % 2 != 0) throw new ArgumentOutOfRangeException(nameof(steps), steps, "an even number of steps, 2 or more");
        double fraction = ReadShift(c, s).Value;
        int d = 2 * c.N + 1, first = 2 * s + 1, b = d - first; var build = Matrix<double>.Build;
        var hop = Hopping(c);
        var one = build.Dense(d, d, (i, j) => (double)hop[i, j] - (i == 1 && j == 1 ? (double)c.TwoGamma : 0));
        var coeff = c.Coefficients.Select(x => (double)x).ToArray();
        double all = coeff.Sum(x => x * x), behind = coeff.Skip(s + 1).Sum(x => x * x);
        // E: the block T_s … S_N turned by the reflection that carries W's part of it to the last axis, that axis left out
        var v = new double[b]; for (int k = s + 1; k <= c.N; k++) v[2 * k - first] = coeff[k] / Math.Sqrt(behind);
        v[b - 1] += v[b - 1] >= 0 ? 1 : -1; double vv = v.Sum(x => x * x);
        var e = build.Dense(d, b - 1, (row, col) => row < first ? 0 : (row - first == col ? 1 : 0) - 2 * v[row - first] * v[col] / vv);
        double Simpson(int n, out double tail)
        {
            var step = Exponential(one * (until / n)); var moved = e; double sum = 0; tail = 0;
            for (int t = 0; t <= n; t++)
            {
                tail = e.TransposeThisAndMultiply(moved).Determinant();
                sum += (t == 0 || t == n ? 1 : t % 2 == 1 ? 4 : 2) * tail;
                moved = step * moved;
            }
            return 4 * behind / all * sum * until / n / 3;
        }
        double coarse = Simpson(steps, out _), fine = Simpson(2 * steps, out double last);
        return new IntegralReading(c.N, s, fraction, coarse, fine, last);
    }

    // the exponential's series for a matrix halved until it is small, then squared back
    private static Matrix<double> Exponential(Matrix<double> a)
    {
        int halvings = 0; for (double size = a.InfinityNorm(); size > 0.25; size /= 2) halvings++;
        var x = a * Math.Pow(2, -halvings); var sum = Matrix<double>.Build.DenseIdentity(a.RowCount); var term = sum;
        for (int k = 1; k <= 16; k++) { term = term * x / k; sum += term; }
        for (int i = 0; i < halvings; i++) sum *= sum;
        return sum;
    }

    // ---- the object ----

    private static readonly int[] Lengths = { 1, 2, 3, 8, 16, 32, 64 };

    private readonly int _n;
    private readonly Lazy<List<ElementReading>> _elements;
    private readonly Lazy<(int Rows, int Distinct, int Missed)> _broken;
    private readonly Lazy<List<(string Chain, ShiftReading Reading)>> _shifts;

    public IsingChainCascadeWitness(int n = 4)
    {
        if (n < 2 || n > MaxN)
            throw new ArgumentOutOfRangeException(nameof(n), n,
                $"--root isingcascade counts the ends and solves for the shift at N in 2..{MaxN}; got {n}. The claim carries no N.");
        _n = n;
        _elements = new(() => Lengths.Select(k => ReadElement(Uneven(k))).ToList());
        _broken = new(() => ReadBrokenRows(n));
        _shifts = new(() => (from c in new[] { ("uneven", Uneven(n)), ("uneven, a = 0", Uneven(n, endField: false)), ("equal", Equal(n)), ("equal, a = 0", Equal(n, endField: false)) }
                             from s in Enumerable.Range(0, n - 1)
                             select (c.Item1, ReadShift(c.Item2, s))).ToList());
    }

    public int N => _n;

    public string DisplayName => "The cascade on the Ising chain, live: the element, the even sums, the two ends, the shift";

    public string Summary
    {
        get
        {
            var e = _elements.Value; var b = _broken.Value; var shift = _shifts.Value;
            return $"W commutes with H and stands at the far end at {e.Count(x => x.Holds)}/{e.Count} lengths up to {Lengths[^1]} sites; with every bond and transverse " +
                   $"field on, a Z field before the last site empties the far end in {b.Rows - b.Missed}/{b.Rows} rows at N = {_n}; the coefficient of ε² in the shift is one " +
                   $"positive fraction on both routes in {shift.Count(x => x.Reading.AllEqual && x.Reading.OnStrings.Sign > 0)}/{shift.Count} rows";
        }
    }

    private static InspectableNode Live(string name, string summary) => new(name, summary: summary, provenance: NodeProvenance.Live);

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode("the setting", children: Setting());
            yield return new InspectableNode("the element against the commutator (Theorem 1), uneven couplings", children: _elements.Value.Select(r =>
                Live($"N = {r.N}", $"{r.Strings} strings, all of them anticommuting with Y₀: {r.Lit}; [H, W] leaves {r.Left} strings; W² is Σc² times 1: {r.SquareIsScalar}; " +
                    $"controls, strings left: {r.LeftWithASignTurned} with the last sign of (2) turned" + (r.N < 2 ? "" : $", {r.LeftWithAnInnerField} with a Z field on site {r.N - 2}"))));
            yield return new InspectableNode("the hopping chain read off the commutators, uneven couplings", children: new[] { 2, 4, 8, 12 }.Select(n =>
            {
                var r = ReadHopping(Uneven(n)); int d = 2 * n + 1;
                return Live($"N = {n}", $"the matrix of −i[H, ·] on the {d} strings is (1): {r.IsFormulaOne}; with the light on T₀ its null space has dimension {r.NullDimension} and is W's line: " +
                    $"{r.NullVectorIsW}; light on T₀ reaches {r.ReachedFromT0} directions and spares {d - r.ReachedFromT0}, light along Z on the first site, on S₀, reaches {r.ReachedFromS0} and spares {d - r.ReachedFromS0}");
            }));
            yield return new InspectableNode("L on a product of an even number of the strings acts on each factor as C, uneven couplings", children:
                Enumerable.Range(2, _n - 1).Select(n =>
                {
                    var c = Uneven(n); var y = ReadOneParticleForm(c); var z = ReadOneParticleForm(c, jumpPlace: 0);
                    var odd = ReadOneParticleForm(c, odd: true); var broken = ReadOneParticleForm(c, zFields: new Dictionary<int, BigInteger> { [0] = 1 });
                    return Live($"N = {n}", $"of all {y.Strings} Pauli strings L differs from that on {y.Misses}, with light along Z on the first site on {z.Misses}; controls: on {odd.Misses} when the " +
                        $"strings are written as products of an odd number, on {broken.Misses} with a Z field on site 0");
                }));
            yield return new InspectableNode($"the two ends at N = {_n}, uneven couplings: (near, far)", children: Ends());
            yield return new InspectableNode($"the shift of W's eigenvalue under ε·Z_s, over ε², at N = {_n} (formula (3) of the page)", children: _shifts.Value.Select(x =>
                Live($"{x.Chain}, s = {x.Reading.Site}", string.Format(CultureInfo.InvariantCulture,
                    "{0:G10}, a fraction of {1} digits over {2}; solved on {3} strings and on {4} sets of places of the hopping chain, each solution read as a scalar product and as a square; all four equal: {5}",
                    x.Reading.Value, x.Reading.OnStrings.Numerator.ToString().Length, x.Reading.OnStrings.Denominator.ToString().Length, x.Reading.StringUnknowns, x.Reading.ChainUnknowns, x.Reading.AllEqual))));
            yield return new InspectableNode("the integral of (3) as the page writes it, in floats, at N = 3, equal couplings", children: new[] { 0, 1 }.Select(s =>
            {
                const double until = 24; const int steps = 1600;
                var q = ReadIntegral(Equal(3), s, until, steps);
                return Live($"s = {s}", string.Format(CultureInfo.InvariantCulture,
                    "{0:G12} at {5} steps of Simpson's rule up to t = {7}, where the determinant is {4:E0}, against the fraction {1:G12}; from {6} steps to {5} the distance falls by 2^{2:F2} " +
                    "(derived for Simpson's rule at this distance from the light: 2^{3})",
                    q.Fine, q.Fraction, q.Order, q.ExpectedOrder, q.Tail, 2 * steps, steps, until));
            }));
        }
    }

    private IEnumerable<IInspectable> Setting()
    {
        static string List(BigInteger[] x) => string.Join(", ", x.Select(v => v.ToString().Replace("-", "−")));
        var u = Uneven(_n); var q = Equal(_n);
        yield return new InspectableNode("the chain", summary: "H = Σ J_k Z_k Z_{k+1} + Σ h_k X_k + a·Z_{N−1} on the sites 0 to N − 1, light along Y on site 0: L(ρ) = −i[H, ρ] + γ(Y₀ρY₀ − ρ)");
        yield return new InspectableNode("the strings", summary: "S_k = X₀…X_{k−1} Z_k, S_N = X₀…X_{N−1}, T_k = X₀…X_{k−1} Y_k, 2N + 1 of them; with b_k = J_k and b_{N−1} = a, (1) reads " +
            "−i[H, S_k] = −2h_k T_k + 2b_{k−1} T_{k−1}, −i[H, T_k] = 2h_k S_k − 2b_k S_{k+1}, and T₀ = Y₀ is the light. C is this hopping with −2γ on the place T₀");
        yield return new InspectableNode("the even sums", summary: "every Pauli string is a product of an even number of these strings, up to a factor, and there L acts on each factor as C. So the 4^N eigenvalues of L are " +
            "the sums over an even number of the 2N + 1 eigenvalues of C, counted with multiplicity; C's eigenvectors are the chain's modes. A mode is spared by the light if it has no part on the light's place: it then does not fade");
        yield return new InspectableNode("the element", summary: "W = Σ c_k S_k, c_k = h₀⋯h_{k−1}·b_k⋯b_{N−1} (formula (2) where no h_k is zero): it commutes with H and anticommutes with Y₀");
        yield return new InspectableNode("the two ends", summary: "near: the operators L sends to 0, the identity always among them; far: those it sends to −2γ times themselves. The spectrum is a " +
            "palindrome, every eigenvalue λ beside one at −2γ − λ, exactly when they are equally many (F158). With light on every site −2Nγ stands in place of −2γ");
        yield return new InspectableNode("the shift", summary: "with every bond and transverse field on, a field ε·Z_s before the last site moves W's eigenvalue from −2γ to −2γ + δ, with (3): δ/ε² → 4w_s·∫₀^∞ det[Eᵀe^{Ct}E]dt, w_s = Σ_{k>s}c_k²/Σc_k², " +
            "E an orthonormal basis of the places from T_s to S_N orthogonal to W. It is read from (L + 2γ)u = VW, V = −i[Z_s, ·], as ⟨VW, u⟩/⟨W, W⟩ and as 2γ‖u₀‖²/⟨W, W⟩, u₀ the part of u that commutes with Y₀; " +
            "and from the same problem written on sets of places of the hopping chain");
        yield return new InspectableNode("the couplings", summary: $"uneven: along the chain J repeats {List(UnevenJ)} and h repeats {List(UnevenH)}, a = {u.A}; equal: J = {q.J[0]}, h = {q.H[0]}, a = {q.A}; a = 0 where said; " +
            $"2γ = {u.TwoGamma} everywhere. For the equal chain δ/ε² times {q.J[0]} is its value in the page's units, J = 1, h/J = 0.6, γ = 0.5");
        yield return new InspectableNode("page and claim", summary: "experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md, inspect --claim IsingChainCascadeClaim");
    }

    private IEnumerable<IInspectable> Ends()
    {
        var full = Uneven(_n); var open = Uneven(_n, endField: false); var b = _broken.Value;
        IInspectable Node(string name, EndCounts e) => Live(name, $"{e}{(e.Exact ? ", exact" : $", upper bounds; W at the far end: {e.WAtTheFarEnd}")}");
        yield return Node("light along Y on the first site", CountEnds(full, YOnTheFirst));
        yield return Node("the same at a = 0", CountEnds(open, YOnTheFirst));
        yield return Live("the same with Z fields before the last site (Theorem 2)", $"(1, 0), exact, in {b.Rows - b.Missed} of {b.Rows} rows, {b.Distinct} different H: every choice of sites and signs, " +
            "the fields of different sizes or each as large as its bond, with and without the end field");
        yield return Node("light along Z on the first site", CountEnds(full, ZOnTheFirst));
        yield return Node("the same at a = 0", CountEnds(open, ZOnTheFirst));
        yield return Node("light along Y on every site", CountEnds(full, YOnEvery(_n)));
        yield return Node("the same at a = 0", CountEnds(open, YOnEvery(_n)));
        yield return Node("light along Y on the first site, no transverse field on site 0 and a Z field there: outside Theorem 2",
            CountEnds(CutAtSiteZero(_n), YOnTheFirst, new Dictionary<int, BigInteger> { [0] = 1 }));
    }

    /// <summary>The uneven chain without a transverse field on site 0: W is Z₀, and a Z field there leaves it alone.</summary>
    public static Chain CutAtSiteZero(int n) { var c = Uneven(n); var h = (BigInteger[])c.H.Clone(); h[0] = 0; return c with { H = h }; }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
