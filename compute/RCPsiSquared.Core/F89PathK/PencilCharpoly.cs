using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.F89PathK;

/// <summary>det(ΛI − (A + q·C)) for a pencil over ℤ[i], exact, as polynomials in q sorted by the power of Λ.
///
/// <para>It is read modulo primes p ≡ 1 (mod 4), under both embeddings i ↦ ±r with r² ≡ −1, at q = 0 … n (every
/// coefficient has degree at most n in q), interpolated there and joined over the primes. How many primes are enough
/// is known beforehand: each coefficient is a sum of products that take one of 1·Λ, −a_ij, −q·c_ij from every row, so
/// none is larger than ∏_i (1 + Σ_j |a_ij| + |c_ij|), with |x + iy| = |x| + |y|; the primes run until their product
/// exceeds twice that, and the residues symmetric about 0 are then the coefficients themselves.</para></summary>
internal static class PencilCharpoly
{
    public static GaussianInteger[][] Bivariate(GaussianInteger[,] a, GaussianInteger[,] c)
    {
        int n = a.GetLength(0);
        var bound = BigInteger.One;
        for (int i = 0; i < n; i++)
        {
            var row = BigInteger.One;
            for (int j = 0; j < n; j++)
                row += BigInteger.Abs(a[i, j].Re) + BigInteger.Abs(a[i, j].Im) + BigInteger.Abs(c[i, j].Re) + BigInteger.Abs(c[i, j].Im);
            bound *= row;
        }

        var primes = new List<(int P, int Root)>();
        var product = BigInteger.One;
        for (long candidate = (1L << 30) + 1; product <= 2 * bound; candidate += 4)     // 2³⁰ + 1 ≡ 1 (mod 4)
        {
            if (!FoldResultantCertificate.IsPrime(candidate) || FoldResultantCertificate.SqrtMinusOneFast((int)candidate) is not int root) continue;
            primes.Add(((int)candidate, root));
            product *= candidate;
        }

        // the pencil under each embedding, then its characteristic polynomial at every node
        int embeddings = 2 * primes.Count, nodes = n + 1;
        (int P, int Root) At(int e) => (primes[e / 2].P, e % 2 == 0 ? primes[e / 2].Root : primes[e / 2].P - primes[e / 2].Root);
        var reduced = new (uint[] A, uint[] C)[embeddings];
        Parallel.For(0, embeddings, e => reduced[e] = (Reduce(a, At(e)), Reduce(c, At(e))));
        var atNode = new int[embeddings * nodes][];
        Parallel.For(0, atNode.Length, k =>
        {
            var (ra, rc) = reduced[k / nodes];
            uint p = (uint)At(k / nodes).P;
            ulong q = (ulong)(k % nodes);
            var m = new uint[ra.Length];
            for (int i = 0; i < m.Length; i++) m[i] = (uint)((ra[i] + q * rc[i]) % p);
            atNode[k] = ModP(m, n, p);
        });

        // the coefficient of Λ^l has degree at most n − l in q
        var inQ = new int[embeddings * nodes][];
        Parallel.For(0, inQ.Length, k =>
        {
            int e = k / nodes, l = k % nodes;
            var values = new int[n - l + 1];
            for (int node = 0; node < values.Length; node++) values[node] = atNode[e * nodes + node][l];
            inQ[k] = FoldResultantCertificate.InterpolateAtIntegerNodes(values, At(e).P);
        });

        var below = new BigInteger[primes.Count];                                       // the product of the primes before
        var step = new int[primes.Count];
        for (int k = 0; k < primes.Count; k++)
        {
            below[k] = k == 0 ? BigInteger.One : below[k - 1] * primes[k - 1].P;
            step[k] = FoldResultantCertificate.InvModP(FoldResultantCertificate.BigIntMod(below[k], primes[k].P), primes[k].P);
        }
        var chi = new GaussianInteger[nodes][];
        Parallel.For(0, nodes, l =>
        {
            var coefficients = new GaussianInteger[n - l + 1];
            for (int d = 0; d < coefficients.Length; d++)
            {
                BigInteger re = BigInteger.Zero, im = BigInteger.Zero;
                for (int k = 0; k < primes.Count; k++)
                {
                    var (p, r) = primes[k];
                    long half = (p + 1) / 2, halfOverR = p - half * r % p;              // 1/r = −r
                    int[] plus = inQ[2 * k * nodes + l], minus = inQ[(2 * k + 1) * nodes + l];
                    long u = d < plus.Length ? plus[d] : 0, v = d < minus.Length ? minus[d] : 0;
                    re = FoldResultantCertificate.JoinPrime(re, (u + v) % p * half % p, below[k], step[k], p);
                    im = FoldResultantCertificate.JoinPrime(im, (u - v + p) % p * halfOverR % p, below[k], step[k], p);
                }
                coefficients[d] = new GaussianInteger(re, im);
            }
            chi[l] = GaussianPolynomial.Trim(coefficients);
        });
        return chi;
    }

    private static uint[] Reduce(GaussianInteger[,] m, (int P, int Root) at)
    {
        int n = m.GetLength(0);
        var r = new uint[n * n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                r[i * n + j] = (uint)FoldResultantCertificate.BigIntMod(m[i, j].Re + m[i, j].Im * at.Root, at.P);
        return r;
    }

    /// <summary>det(xI − H) mod p, lowest power first, of the n×n matrix stored row by row in <paramref name="h"/>, which
    /// is overwritten: similarity steps bring it to upper Hessenberg form, whose leading minors obey a recursion.
    /// Sums run up to eight products long before they are reduced, hence p below 1.2·10⁹.</summary>
    internal static int[] ModP(uint[] h, int n, uint p)
    {
        if (p > 1_200_000_000) throw new ArgumentOutOfRangeException(nameof(p), p, "the sums would overflow.");
        ulong inverse = ulong.MaxValue / p;
        uint Mod(ulong x)
        {
            uint r = (uint)(x - Math.BigMul(x, inverse, out _) * p);                    // the quotient is at most 1 too small
            return r >= p ? r - p : r;
        }

        var f = new uint[n];
        void AddColumns(int row, int k)                                                 // column k+1 += Σ_i f_i · column i
        {
            var line = h.AsSpan(row * n, n);
            ulong s = line[k + 1];
            for (int i = k + 2; i < n;)
            {
                int stop = Math.Min(n, i + 8);
                for (; i < stop; i++) s += (ulong)f[i] * line[i];
                s = Mod(s);
            }
            line[k + 1] = (uint)s;
        }
        for (int k = 0; k + 2 < n; k++)
        {
            int pivot = k + 1;
            while (pivot < n && h[pivot * n + k] == 0) pivot++;
            if (pivot == n) continue;
            if (pivot != k + 1)
            {
                for (int j = 0; j < n; j++) (h[pivot * n + j], h[(k + 1) * n + j]) = (h[(k + 1) * n + j], h[pivot * n + j]);
                for (int i = 0; i < n; i++) (h[i * n + pivot], h[i * n + k + 1]) = (h[i * n + k + 1], h[i * n + pivot]);
            }
            ulong over = (ulong)FoldResultantCertificate.InvModP((int)h[(k + 1) * n + k], (int)p);
            for (int i = k + 2; i < n; i++) f[i] = Mod(h[i * n + k] * over);

            var top = h.AsSpan((k + 1) * n, n);
            for (int i = k + 2; i < n; i++)
            {
                if (f[i] != 0)                                                          // row i −= f_i · row k+1
                {
                    var line = h.AsSpan(i * n, n);
                    ulong minus = p - f[i];
                    for (int j = k; j < n; j++) line[j] = Mod(line[j] + minus * top[j]);
                }
                AddColumns(i, k);
            }
            for (int i = 0; i <= k + 1; i++) AddColumns(i, k);
        }

        // P_m = (x − h_mm)·P_{m−1} − Σ_i h_im · (the subdiagonal entries from i to m) · P_{i−1}
        var minors = new uint[n + 1][];
        minors[0] = new uint[] { 1 };
        for (int m = 1; m <= n; m++)
        {
            var sum = new ulong[m + 1];
            for (int d = 0; d < m; d++) sum[d + 1] = minors[m - 1][d];
            ulong chain = 1;
            int open = 1;
            for (int i = m; i >= 1; i--)
            {
                if (i < m) chain = Mod(chain * h[i * n + i - 1]);
                if (chain == 0) break;
                ulong factor = Mod(chain * h[(i - 1) * n + m - 1]);
                if (factor == 0) continue;
                factor = p - factor;
                var minor = minors[i - 1];
                for (int d = 0; d < minor.Length; d++) sum[d] += factor * minor[d];
                if (++open == 8)
                {
                    for (int d = 0; d <= m; d++) sum[d] = Mod(sum[d]);
                    open = 1;
                }
            }
            minors[m] = sum.Select(Mod).ToArray();
        }
        return minors[n].Select(x => (int)x).ToArray();
    }
}
