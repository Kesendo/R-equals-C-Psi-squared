using System;
using System.Linq;

namespace RCPsiSquared.Core.Numerics;

/// <summary>The characteristic polynomial det(λI − A) of a square matrix over Z[i], via the
/// division-free Samuelson-Berkowitz algorithm (valid over any commutative ring, so it keeps the
/// coefficients exact in Z[i] with no p&gt;n constraint — unlike Faddeev-LeVerrier, which divides
/// by 1..n). Coefficients are returned lowest-first (index = power), monic (leading = 1).
/// This is the F89 path-k charpoly engine feeding the AT-factor division and the DDF.</summary>
public static class GaussianMatrixCharpoly
{
    /// <summary>det(λI − A) as coefficients lowest-first (length n+1, leading coefficient 1).</summary>
    public static GaussianInteger[] Characteristic(GaussianInteger[,] matrix)
    {
        int n = matrix.GetLength(0);
        if (matrix.GetLength(1) != n) throw new ArgumentException("matrix must be square.");
        if (n == 0) return new[] { GaussianInteger.One };

        // each row as its nonzero entries, columns ascending: the matrices met here are sparse
        var rows = new (int Col, GaussianInteger Value)[n][];
        for (int r = 0; r < n; r++)
            rows[r] = Enumerable.Range(0, n).Select(col => (Col: col, Value: matrix[r, col]))
                .Where(e => !e.Value.Equals(GaussianInteger.Zero)).ToArray();

        // p = C_1 · C_2 · … · C_n, each C_i a lower-triangular Toeplitz matrix built from the
        // bottom-right principal submatrix M_i. Built right-to-left; result is highest-first.
        var p = new[] { GaussianInteger.One };
        for (int i = n; i >= 1; i--)
        {
            int m = n - i + 1;                              // size of M_i (bottom-right block)
            int sub = m - 1;                                // size of M_{i+1} / R / S
            GaussianInteger aii = matrix[i - 1, i - 1];

            // row r times a vector on the indices i … n−1
            GaussianInteger RowTimes(int r, GaussianInteger[] v)
            {
                var s = GaussianInteger.Zero;
                foreach (var (col, value) in rows[r])
                    if (col >= i) s += value * v[col - i];
                return s;
            }

            // q[0]=1, q[1]=−a_ii, q[t]=−(R · M_{i+1}^{t−2} · S) for t = 2..m
            var q = new GaussianInteger[m + 1];
            q[0] = GaussianInteger.One;
            q[1] = -aii;
            if (sub > 0)
            {
                var vec = new GaussianInteger[sub];         // M_{i+1}^k · S, starting at k=0 (= S)
                for (int row = 0; row < sub; row++) vec[row] = matrix[i + row, i - 1];
                for (int k = 0; k < sub; k++)
                {
                    q[k + 2] = -RowTimes(i - 1, vec);                   // R · (M_{i+1}^k · S)
                    if (k < sub - 1)
                    {
                        var next = new GaussianInteger[sub];            // M_{i+1} · vec
                        for (int row = 0; row < sub; row++) next[row] = RowTimes(i + row, vec);
                        vec = next;
                    }
                }
            }

            // pNew = C_i · p, with C_i the (m+1)×m Toeplitz C_i[r,c] = q[r−c] (0 ≤ r−c ≤ m).
            var pNew = new GaussianInteger[m + 1];
            for (int r = 0; r <= m; r++)
            {
                GaussianInteger s = GaussianInteger.Zero;
                for (int c = 0; c < m; c++)
                {
                    int d = r - c;
                    if (d >= 0 && d <= m) s += q[d] * p[c];
                }
                pNew[r] = s;
            }
            p = pNew;
        }

        Array.Reverse(p);                                   // highest-first → lowest-first
        return p;
    }
}
