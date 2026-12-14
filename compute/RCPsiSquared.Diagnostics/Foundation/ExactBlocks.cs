using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Numerics;
using Mat = RCPsiSquared.Core.Numerics.GaussianRational[,];

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Exact readings of a generator over ℚ(i) shared by the sodium chain's witnesses: connected components,
/// characteristic polynomials of blocks scaled to Gaussian integers, the palindrome test about a centre, and the
/// largest invariant subspace inside a set of coordinates and a common kernel (Krylov stabilisation of the constraint
/// rows). Lifted from <see cref="SodiumChainWitness"/>, which calls it.</summary>
internal static class ExactBlocks
{
    /// <summary>The connected components of the union graph of the matrices (an edge where any entry is nonzero).</summary>
    public static List<int[]> Components(params Mat[] ms)
    {
        int n = ms[0].GetLength(0);
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; }
        foreach (var m in ms)
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++)
                    if (a != b && !m[a, b].IsZero) parent[Find(a)] = Find(b);
        return Enumerable.Range(0, n).GroupBy(Find).Select(g => g.ToArray()).ToList();
    }

    public static Mat Submatrix(Mat l, int[] idx)
    {
        var r = GaussianRationalMatrix.Zero(idx.Length);
        for (int a = 0; a < idx.Length; a++)
            for (int b = 0; b < idx.Length; b++) r[a, b] = l[idx[a], idx[b]];
        return r;
    }

    public static BigInteger DenominatorLcm(Mat m)
    {
        BigInteger c = BigInteger.One;
        foreach (var z in m) c = BigRational.Lcm(BigRational.Lcm(c, z.Re.Denominator), z.Im.Denominator);
        return c;
    }

    public static BigInteger CommonScale(IEnumerable<Mat> ms)
    {
        BigInteger scale = BigInteger.One;
        foreach (var mm in ms) scale = BigRational.Lcm(scale, DenominatorLcm(mm));
        return scale;
    }

    /// <summary>det(x − scale·M) over the Gaussian integers; <paramref name="scale"/> must clear every denominator.</summary>
    public static GaussianInteger[] ScaledCharpoly(Mat m, BigInteger scale)
    {
        int n = m.GetLength(0);
        var g = new GaussianInteger[n, n];
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
            {
                var re = m[a, b].Re * scale;
                var im = m[a, b].Im * scale;
                if (!re.IsInteger || !im.IsInteger) throw new InvalidOperationException("scale does not clear the denominators");
                g[a, b] = new GaussianInteger(re.Numerator, im.Numerator);
            }
        return GaussianPolynomial.Trim(GaussianMatrixCharpoly.Characteristic(g));
    }

    /// <summary>det(x − scale·M) for the direct sum of the blocks <paramref name="ms"/>.</summary>
    public static GaussianInteger[] Chi(IEnumerable<Mat> ms, BigInteger scale)
    {
        var chi = new[] { GaussianInteger.One };
        foreach (var mm in ms) chi = GaussianPolynomial.Multiply(chi, ScaledCharpoly(mm, scale));
        return chi;
    }

    /// <summary>det(x − scale·L) on the coordinates <paramref name="idx"/>, block by connected block.</summary>
    public static GaussianInteger[] BlockCharpoly(Mat l, int[] idx, out BigInteger scale)
    {
        var sub = Submatrix(l, idx);
        scale = DenominatorLcm(sub);
        var chi = new[] { GaussianInteger.One };
        foreach (var comp in Components(sub))
            chi = GaussianPolynomial.Multiply(chi, ScaledCharpoly(Submatrix(sub, comp), scale));
        return chi;
    }

    /// <summary>Whether χ(x) = (−1)^deg·χ(−x − shift): the roots symmetric about −shift/2 (χ of scale·L, shift = scale·2s).</summary>
    public static bool IsPalindromic(GaussianInteger[] chi, BigInteger shift) => Reflects(chi, chi, shift);

    /// <summary>Whether a(x) = (−1)^deg·b(−x − shift): the roots of a are those of b carried by λ ↦ −λ − shift.</summary>
    public static bool Reflects(GaussianInteger[] a, GaussianInteger[] b, BigInteger shift)
    {
        a = GaussianPolynomial.Trim(a);
        var mirrored = GaussianPolynomial.Trim(GaussianPolynomial.ComposeLinear(GaussianPolynomial.Trim(b), -GaussianInteger.One,
            new GaussianInteger(-shift, BigInteger.Zero)));
        if (mirrored.Length != a.Length) return false;
        bool odd = (a.Length - 1) % 2 == 1;
        for (int i = 0; i < a.Length; i++)
            if (!mirrored[i].Equals(odd ? -a[i] : a[i])) return false;
        return true;
    }

    /// <summary>On the coordinates <paramref name="comp"/> of <paramref name="l"/> (a set L keeps), the largest
    /// L-invariant subspace inside the coordinates where <paramref name="inside"/> holds and the common kernel of
    /// <paramref name="annihilators"/> (their rows restricted to comp): its dimension, L restricted to it (in a basis
    /// that is the identity on its free coordinates), and whether L·B = B·restriction holds exactly.</summary>
    public static (int Dim, Mat? Restriction, bool Invariant) Hull(Mat l, int[] comp, Func<int, bool> inside, Mat[] annihilators)
    {
        var (k, restriction, invariant, _) = HullWithBasis(l, comp, inside, annihilators);
        return (k, restriction, invariant);
    }

    /// <summary><see cref="Hull"/> with the basis B (comp.Length × k, k the hull's dimension, on the coordinates comp) returned as well.</summary>
    public static (int Dim, Mat? Restriction, bool Invariant, Mat? Basis) HullWithBasis(Mat l, int[] comp, Func<int, bool> inside,
        Mat[] annihilators)
    {
        int s = comp.Length;
        var lc = Submatrix(l, comp);
        var basis = new List<GaussianRational[]>();
        var pivots = new List<int>();
        var queue = new Queue<GaussianRational[]>();

        void Offer(GaussianRational[] row)
        {
            var v = (GaussianRational[])row.Clone();
            for (int t = 0; t < basis.Count; t++)
            {
                var f = v[pivots[t]];
                if (f.IsZero) continue;
                for (int col = 0; col < s; col++)
                    if (!basis[t][col].IsZero) v[col] -= f * basis[t][col];
            }
            int piv = Array.FindIndex(v, z => !z.IsZero);
            if (piv < 0) return;
            var inv = GaussianRational.One / v[piv];
            for (int col = 0; col < s; col++) v[col] *= inv;
            foreach (var b in basis)                              // keep the basis fully reduced
            {
                var f = b[piv];
                if (f.IsZero) continue;
                for (int col = 0; col < s; col++)
                    if (!v[col].IsZero) b[col] -= f * v[col];
            }
            basis.Add(v);
            pivots.Add(piv);
            queue.Enqueue(v);
        }

        for (int p = 0; p < s; p++)
            if (!inside(comp[p]))
            {
                var e = ZeroRow(s);
                e[p] = GaussianRational.One;
                Offer(e);
            }
        foreach (var x in annihilators)
            for (int g = 0; g < x.GetLength(0); g++)
            {
                var row = ZeroRow(s);
                bool any = false;
                for (int p = 0; p < s; p++)
                    if (!x[g, comp[p]].IsZero) { row[p] = x[g, comp[p]]; any = true; }
                if (any) Offer(row);
            }
        while (queue.Count > 0)
        {
            var v = queue.Dequeue();
            var w = ZeroRow(s);
            for (int i = 0; i < s; i++)
            {
                if (v[i].IsZero) continue;
                for (int j = 0; j < s; j++)
                    if (!lc[i, j].IsZero) w[j] += v[i] * lc[i, j];
            }
            Offer(w);
        }

        var free = Enumerable.Range(0, s).Where(c => !pivots.Contains(c)).ToArray();
        int k = free.Length;
        if (k == 0) return (0, null, true, null);
        var basisMat = GaussianRationalMatrix.Zero(s, k);
        for (int f = 0; f < k; f++)
        {
            basisMat[free[f], f] = GaussianRational.One;
            for (int t = 0; t < basis.Count; t++) basisMat[pivots[t], f] = -basis[t][free[f]];
        }
        var lb = GaussianRationalMatrix.Multiply(lc, basisMat);
        var restriction = GaussianRationalMatrix.Zero(k, k);
        for (int a = 0; a < k; a++)
            for (int b = 0; b < k; b++) restriction[a, b] = lb[free[a], b];  // the basis is the identity on the free rows
        return (k, restriction, GaussianRationalMatrix.AreEqual(lb, GaussianRationalMatrix.Multiply(basisMat, restriction)), basisMat);
    }

    public static GaussianRational[] ZeroRow(int n)
    {
        var r = new GaussianRational[n];
        for (int i = 0; i < n; i++) r[i] = GaussianRational.Zero;
        return r;
    }
}
