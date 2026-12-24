namespace MirrorWorld;

/// <summary>The world's exact arithmetic, in one place (adopted 2026-09-06 from the arc
/// mirrorworld_what_is_missing, NextStep (6)).
///
/// Several objects here walk past the wall by refusing floating point: Seed's nullity surplus,
/// Divisor's multiplicity, BlindSeat's blind count, LevelCollision's cyclotomic levels, Crack's
/// characteristic-polynomial identity, CollisionGap's comb readings and EndCount's two ends are all EXACT
/// ranks and residues over GF(p) at two primes (EndCount's at ten, these two first), with no eigensolver
/// anywhere. This is the arithmetic all seven of them are written in.
///
/// ONE PRIME LIST, and the choice is forced rather than preferred: both primes are 1 mod 4, so -1
/// is a square at each, and the GAUSSIAN ranks (Divisor works over Z[i], embedding i as a square
/// root of -1) can therefore share the list with the plain integer ranks. A list headed by
/// 2^31 - 1, which is 3 mod 4, cannot do that job at both of its primes, and a shared list is
/// exactly a list that must serve at both.
///
/// The trap this file exists to guard in one place: a reduction such as (a % p + p) evaluated in
/// int before it is widened, which for p near 2^30 wraps silently and returns a plausible wrong
/// residue. Everything below but Word takes and returns long, reduces before it multiplies, refuses a
/// non-positive modulus and a ragged row set rather than returning a plausible number for them,
/// and multiplies through UInt128, which the list's own primes never need (both are below 2^30, so
/// a reduced product fits a long) but which is a contract of the primitive and is read where it
/// bites, at a modulus near 2^61 where a long product wraps.
///
/// ModPTests judges each method against a route independent of it: BigInteger for the modular
/// atoms, trial division for primality, a membership question over all primes for factorisation, a
/// rank known by construction for the elimination. The modular atoms are read at the top residues
/// p-1 and p-2, which are sufficient to separate an int path from a long one; they are not the only
/// inputs that do.
///
/// Deliberately NOT a GameObject: it states no physics, prints nothing and appears in no Own or
/// Inherited bucket. It is machinery the objects are written in, the shape Formulas and Topology
/// already have in this world.</summary>
public static class ModP
{
    /// <summary>The two primes, both 1 mod 4 (so SqrtMinusOne exists at each) and both below 2^31,
    /// so a reduced product stays inside long even before the UInt128 route.</summary>
    public static readonly long[] Primes = { WordPrime, 1004535809L };

    /// <summary>The first of the two as a constant, for loops that work in one 64-bit word: it is below 2^30, so the
    /// product of two residues fits the word (Word), and a division by a constant compiles to a multiplication.</summary>
    public const long WordPrime = 998244353L;

    /// <summary>a*b mod WordPrime for two residues in [0, WordPrime), in one 64-bit word: the product is below 2^60.
    /// It reduces nothing beforehand, the caller keeps the residues reduced; MulMod reduces first and takes any positive modulus.</summary>
    public static ulong Word(ulong a, ulong b) => a * b % (ulong)WordPrime;

    /// <summary>x reduced into [0, p), for either sign and for x far outside the range.</summary>
    public static long Mod(long x, long p)
    {
        if (p <= 0) throw new ArgumentOutOfRangeException(nameof(p), p, "a modulus must be positive");
        long r = x % p;
        return r < 0 ? r + p : r;
    }

    /// <summary>a*b mod p, through UInt128 so two top residues cannot wrap.</summary>
    public static long MulMod(long a, long b, long p)
        => (long)((UInt128)(ulong)Mod(a, p) * (ulong)Mod(b, p) % (ulong)p);

    /// <summary>a+b mod p, widening before addition so two top residues cannot wrap.</summary>
    public static long AddMod(long a, long b, long p)
        => (long)(((UInt128)(ulong)Mod(a, p) + (ulong)Mod(b, p)) % (ulong)p);

    /// <summary>b^e mod p by square-and-multiply.</summary>
    public static long ModPow(long b, long e, long p)
    {
        if (p <= 0) throw new ArgumentOutOfRangeException(nameof(p), p, "a modulus must be positive");
        if (e < 0) throw new ArgumentOutOfRangeException(nameof(e), e, "the exponent must be nonnegative");
        long r = 1 % p;
        b = Mod(b, p);
        while (e > 0)
        {
            if ((e & 1) == 1) r = MulMod(r, b, p);
            b = MulMod(b, b, p);
            e >>= 1;
        }
        return r;
    }

    /// <summary>The inverse of x mod p by Fermat, p prime. Inputs of either sign.</summary>
    public static long ModInverse(long x, long p)
    {
        long r = Mod(x, p);
        if (r == 0) throw new ArgumentOutOfRangeException(nameof(x), x, $"0 has no inverse mod {p}");
        return ModPow(r, p - 2, p);
    }

    /// <summary>A square root of -1 mod p, which exists exactly when p = 1 mod 4. This is what lets
    /// a Gaussian-integer matrix be ranked over GF(p): a + b*i maps to a + b*r.</summary>
    public static long SqrtMinusOne(long p)
    {
        if (Mod(p, 4) != 1)
            throw new InvalidOperationException($"no square root of -1 mod {p}: p must be 1 mod 4, this is {Mod(p, 4)} mod 4");
        for (long t = 2; t < 200; t++)
        {
            long r = ModPow(t, (p - 1) / 4, p);
            if (MulMod(r, r, p) == p - 1) return r;
        }
        throw new InvalidOperationException($"no square root of -1 mod {p} found below t = 200");
    }

    /// <summary>Deterministic Miller-Rabin: the twelve bases below decide primality exactly for
    /// every m under 3.3 * 10^24, so this is a proof and not a probable-prime test in our range.</summary>
    public static bool IsPrime(long m)
    {
        if (m < 2) return false;
        long[] bases = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
        foreach (long b in bases) { if (m % b == 0) return m == b; }
        long d = m - 1;
        int s = 0;
        while ((d & 1) == 0) { d >>= 1; s++; }
        foreach (long b in bases)
        {
            long x = ModPow(b, d, m);
            if (x == 1 || x == m - 1) continue;
            bool witness = true;
            for (int i = 1; i < s; i++)
            {
                x = MulMod(x, x, m);
                if (x == m - 1) { witness = false; break; }
            }
            if (witness) return false;
        }
        return true;
    }

    /// <summary>The distinct prime factors of m, ascending.</summary>
    public static int[] PrimeFactors(int m)
    {
        var qs = new List<int>();
        // long, because q*q in int wraps from q = 46341 and floor(sqrt(int.MaxValue)) is 46340, so for
        // m near the top of int an int bound goes NEGATIVE, stays <= m, and the loop scans far past the
        // root. It is a cost and not a wrong answer: m % q is an honest divisibility test at every q,
        // wrapped bound or not, so no false divisor is ever reported. Stated rather than gated for that
        // reason, since the only thing a gate here could read is the clock.
        for (int q = 2; (long)q * q <= m; q++)
            if (m % q == 0) { qs.Add(q); while (m % q == 0) m /= q; }
        if (m > 1) qs.Add(m);
        return qs.ToArray();
    }

    /// <summary>An element of EXACT multiplicative order `order` mod p (the cyclotomic atom: it is
    /// the zeta the level and resonance counts evaluate their cosines at). Requires prime p and order | p-1;
    /// returns 0 if no such element is found below t = 500.</summary>
    public static long RootOfOrder(int order, long p)
    {
        if (order <= 0) throw new ArgumentOutOfRangeException(nameof(order), order, "a root has a positive order");
        if (p <= 1) throw new ArgumentOutOfRangeException(nameof(p), p, "a field modulus exceeds one");
        if (!IsPrime(p)) throw new ArgumentException("the field modulus must be prime", nameof(p));
        if ((p - 1) % order != 0)
            throw new ArgumentException("the order must divide p - 1", nameof(order));
        if (order == 1) return 1;
        var qs = PrimeFactors(order);
        for (long x = 2; x < 500; x++)
        {
            long z = ModPow(x, (p - 1) / order, p);
            if (z == 1) continue;
            bool full = true;
            foreach (int q in qs)
                if (ModPow(z, order / q, p) == 1) { full = false; break; }
            if (full) return z;
        }
        return 0;
    }

    /// <summary>A field the comb can be evaluated in: the first prime p &gt; max(above, 10^6) usable
    /// by the bounded x &lt; 500 root search, with p = 1 (mod order) and a root of EXACT order.
    /// This is the setting the cosine readings live in, since 2cos(m pi / n) = zeta^m + zeta^-m once
    /// zeta has order 2n. Pass the first prime as `above` to get a second, independent one.
    ///
    /// It is here rather than in one of the objects because two of them need it: the level census
    /// carried the search privately, and the collision gap's ladder reads the same combs under an
    /// integer multiplier. Copying it would have been a SECOND copy of this search, in the file that
    /// exists because five copies of the GF(p) routines had to be collected first; the two counts are
    /// different and merging them would misreport what was actually prevented here.</summary>
    public static (long P, long Zeta) CyclotomicPrime(int order, long above)
    {
        if (order <= 0) throw new ArgumentOutOfRangeException(nameof(order), order, "a root has a positive order");
        if (above < 0) throw new ArgumentOutOfRangeException(nameof(above), above, "the floor is a prime already found, or zero");
        long floor = Math.Max(above, 1_000_000L);
        long lastK = (long.MaxValue - 1) / order;
        long firstK = floor / order;
        if (floor % order != 0) firstK++;
        if (firstK > lastK)
            throw new InvalidOperationException("no representable cyclotomic prime remains above the floor");
        for (long k = firstK; k <= lastK; k++)
        {
            long p = (long)order * k + 1;
            if (!IsPrime(p)) continue;
            long zeta = RootOfOrder(order, p);
            if (zeta == 0) continue;
            return (p, zeta);
        }
        throw new InvalidOperationException("no representable cyclotomic prime was found above the floor");
    }

    /// <summary>The rank of the row set over GF(p), by Gaussian elimination. Rows may be longer or
    /// shorter in number than the column count; entries may be of either sign and unreduced.</summary>
    public static int Rank(IReadOnlyList<long[]> rows, long p)
    {
        if (p <= 1) throw new ArgumentOutOfRangeException(nameof(p), p, "a field modulus exceeds one");
        if (!IsPrime(p))
            throw new ArgumentException("the field modulus must be prime", nameof(p));
        int n = rows.Count;
        if (n == 0) return 0;
        int cols = rows[0].Length;
        for (int i = 1; i < n; i++)
            if (rows[i].Length != cols)
                throw new ArgumentException($"ragged input: row 0 has {cols} entries, row {i} has {rows[i].Length}", nameof(rows));

        var a = new long[n][];
        for (int i = 0; i < n; i++)
        {
            a[i] = new long[cols];
            for (int j = 0; j < cols; j++) a[i][j] = Mod(rows[i][j], p);
        }

        int rank = 0;
        for (int c = 0; c < cols && rank < n; c++)
        {
            int piv = -1;
            for (int r = rank; r < n; r++)
                if (a[r][c] != 0) { piv = r; break; }
            if (piv < 0) continue;

            (a[rank], a[piv]) = (a[piv], a[rank]);
            long inv = ModInverse(a[rank][c], p);
            for (int j = c; j < cols; j++) a[rank][j] = MulMod(a[rank][j], inv, p);
            for (int r = 0; r < n; r++)
            {
                if (r == rank || a[r][c] == 0) continue;
                long f = a[r][c];
                for (int j = c; j < cols; j++)
                    a[r][j] = Mod(a[r][j] - MulMod(f, a[rank][j], p), p);
            }
            rank++;
        }
        return rank;
    }

    /// <summary>The rank over the integers (or over Z[i] once i has been embedded), as the MAXIMUM
    /// of the GF(p) ranks at the two primes. One-sided and sound: reduction can only drop the rank,
    /// never raise it, so the larger reading is the one closer to the truth and a rank certified
    /// here is a lower bound that no prime can inflate.</summary>
    public static int Rank(IReadOnlyList<long[]> rows) => Primes.Max(p => Rank(rows, p));

    /// <summary>The rank over GF(p) of SPARSE rows, each a map column -> entry (absent = zero;
    /// entries of either sign and unreduced). The same elimination as Rank, pivoting each incoming row
    /// on its smallest surviving column against the pivot rows found so far, so the work follows the
    /// nonzeros rather than the column count. It exists for ranks whose columns are indexed by
    /// something sparse, such as the Pauli strings a commutator can reach, where a dense row would be
    /// mostly zeros; SparseRank and Rank agree wherever both apply (ModPTests reads them against each
    /// other on dense matrices, and against a rank known by construction).</summary>
    public static int SparseRank(IReadOnlyList<IReadOnlyDictionary<int, long>> rows, long p)
    {
        if (p <= 1) throw new ArgumentOutOfRangeException(nameof(p), p, "a field modulus exceeds one");
        if (!IsPrime(p))
            throw new ArgumentException("the field modulus must be prime", nameof(p));

        var pivots = new Dictionary<int, (int[] Cols, long[] Vals)>();
        var work = new SortedDictionary<int, long>();
        foreach (var row in rows)
        {
            work.Clear();
            foreach (var (c, v) in row)
            {
                long r = Mod(v, p);
                if (r != 0) work[c] = r;
            }
            while (work.Count > 0)
            {
                int c = work.Keys.First();
                long v = work[c];
                if (!pivots.TryGetValue(c, out var piv))
                {
                    long inv = ModInverse(v, p);
                    var cols = new int[work.Count];
                    var vals = new long[work.Count];
                    int i = 0;
                    foreach (var (cc, vv) in work) { cols[i] = cc; vals[i] = MulMod(vv, inv, p); i++; }
                    pivots[c] = (cols, vals);
                    break;
                }
                for (int j = 0; j < piv.Cols.Length; j++)
                {
                    int cc = piv.Cols[j];
                    long nv = Mod((work.TryGetValue(cc, out long old) ? old : 0) - MulMod(v, piv.Vals[j], p), p);
                    if (nv == 0) work.Remove(cc); else work[cc] = nv;
                }
            }
        }
        return pivots.Count;
    }

    /// <summary>SparseRank as the maximum over the two primes: the same one-sided reading as Rank.</summary>
    public static int SparseRank(IReadOnlyList<IReadOnlyDictionary<int, long>> rows) => Primes.Max(p => SparseRank(rows, p));
    // ---- lifting from residues to the rationals ----

    /// <summary>The residue mod m·p that is a mod m and b mod p, for m coprime to the prime p, a in
    /// [0, m): a + m·((b − a)·m⁻¹ mod p), the inverse by Fermat.</summary>
    public static System.Numerics.BigInteger Crt(System.Numerics.BigInteger a, System.Numerics.BigInteger m, long b, long p)
    {
        if (p <= 1 || m.Sign <= 0) throw new ArgumentOutOfRangeException(nameof(p), "a positive modulus and a prime are needed");
        var mp = m % p;
        if (mp.IsZero) throw new ArgumentException($"the modulus is not coprime to {p}", nameof(m));
        var mInv = System.Numerics.BigInteger.ModPow(mp, p - 2, p);
        var t = ((b - a) % p + p) % p * mInv % p;
        return a + m * t;
    }

    /// <summary>The fraction n/d with |n|, d ≤ ⌊√(m/2)⌋ and n ≡ d·x mod m (Wang's bound, under which such a
    /// fraction is unique), by the extended Euclidean algorithm; null when none exists. d is positive.</summary>
    public static (System.Numerics.BigInteger Num, System.Numerics.BigInteger Den)? RationalReconstruct(
        System.Numerics.BigInteger x, System.Numerics.BigInteger m)
    {
        var bound = ISqrt(m / 2);
        System.Numerics.BigInteger r0 = m, r1 = ((x % m) + m) % m, t0 = 0, t1 = 1;
        while (r1 > bound)
        {
            var q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        if (t1.IsZero || System.Numerics.BigInteger.Abs(t1) > bound) return null;
        return t1.Sign < 0 ? (-r1, -t1) : (r1, t1);
    }

    /// <summary>⌊√n⌋ for n ≥ 0, by Newton's iteration from a start above the root.</summary>
    public static System.Numerics.BigInteger ISqrt(System.Numerics.BigInteger n)
    {
        if (n.Sign < 0) throw new ArgumentOutOfRangeException(nameof(n), "no square root of a negative number");
        if (n < 2) return n;
        var x = System.Numerics.BigInteger.One << (int)((n.GetBitLength() + 1) / 2);
        while (true)
        {
            var y = (x + n / x) >> 1;
            if (y >= x) return x;
            x = y;
        }
    }
}
