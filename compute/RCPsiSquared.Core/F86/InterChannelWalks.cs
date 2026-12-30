using MathNet.Numerics.LinearAlgebra;

namespace RCPsiSquared.Core.F86;

/// <summary>The inter-channel coupling V of the coherence block (n, n+1) of the uniform XY chain, read as walks
/// (<c>docs/proofs/PROOF_F86E_INTER_CHANNEL_LIMIT.md</c>). V leads from the coherences whose two sides differ at three
/// sites to those that differ at one. Write one of these [S; e] = |S⟩⟨S ∪ {e}|: S the excitations both sides share, e the
/// extra one. V moves one shared excitation by a step and leaves the extra one standing.
///
/// <para>At c = 2, V·Vᵀ is an orthogonal sum of N − 2 pieces, one for each site i that is not an end, and two zeros.
/// Piece i is two walks that start at i: to the left with the extra excitation at i + 1 (i steps), to the right with it
/// at i − 1 (N − 1 − i steps). One operator, |i⟩⟨{i−1, i+1}|, reads the first step of both; that joins them.</para>
///
/// <para>The matrices are V·Vᵀ at J = 1 with the signs (−1)^(sum of the sites in S) taken off, in integers; no entry is
/// negative.</para></summary>
public static class InterChannelWalks
{
    /// <summary>The limit of σ_0 at c = 2: √(3 + 3√3) = 2.8628923177.</summary>
    public static double LimitC2 => Math.Sqrt(3.0 + 3.0 * Math.Sqrt(3.0));

    /// <summary>The limit of σ_0(c, N) is at least √(8(c − 2) + 3 + 3√3): one excitation held at the extra one,
    /// c − 2 walking free. At c = 2 this is the limit itself.</summary>
    public static double LimitAtLeast(int c) => Math.Sqrt(8.0 * (Chromatic(c) - 2) + 3.0 + 3.0 * Math.Sqrt(3.0));

    /// <summary>The limit of σ_0(c, N) is at most √((c − 1)(3 + 3√3)), since σ_0(c, N) ≤ √(c − 1)·σ_0(2, N) at every N.</summary>
    public static double LimitAtMost(int c) => Math.Sqrt(Chromatic(c) - 1) * LimitC2;

    /// <summary>One piece at c = 2, on (x_0..x_left, y_0..y_right): the quadratic form
    /// (p + q)² + p² + q² + 2·(every further step)², with p and q the first steps of the two walks.</summary>
    public static int[,] Piece(int left, int right)
    {
        if (left < 1 || right < 1)
            throw new ArgumentOutOfRangeException(left < 1 ? nameof(left) : nameof(right), "each walk needs at least one step");
        int y = left + 1;
        var m = new int[left + right + 2, left + right + 2];
        AddSquare(m, 1, 0, 1, y, y + 1);
        AddSquare(m, 1, 0, 1);
        AddSquare(m, 1, y, y + 1);
        for (int k = 1; k < left; k++) AddSquare(m, 2, k, k + 1);
        for (int k = 1; k < right; k++) AddSquare(m, 2, y + k, y + k + 1);
        return m;
    }

    /// <summary>V·Vᵀ of the whole block (n, n+1): the operator |T ∪ {a}⟩⟨T ∪ {b, c}| reads the step of a shared excitation
    /// between a and b beside c when a and b are neighbours, and the step between a and c beside b when a and c are.</summary>
    public static int[,] Form(int N, int n)
    {
        if (N < 3 || n < 1 || n > N - 1) throw new ArgumentOutOfRangeException(nameof(n), $"no such block: N = {N}, n = {n}");
        var index = new Dictionary<(int Shared, int Extra), int>();
        for (int s = 0; s < 1 << N; s++)
            if (System.Numerics.BitOperations.PopCount((uint)s) == n)
                for (int e = 0; e < N; e++)
                    if ((s >> e & 1) == 0) index[(s, e)] = index.Count;

        var m = new int[index.Count, index.Count];
        for (int t = 0; t < 1 << N; t++)
        {
            if (System.Numerics.BitOperations.PopCount((uint)t) != n - 1) continue;
            for (int a = 0; a < N; a++)
                for (int b = 0; b < N; b++)
                    for (int c = b + 1; c < N; c++)
                    {
                        if (a == b || a == c || (t >> a & 1) + (t >> b & 1) + (t >> c & 1) != 0) continue;
                        var sites = new List<int>(4);
                        if (Math.Abs(a - b) == 1) { sites.Add(index[(t | 1 << b, c)]); sites.Add(index[(t | 1 << a, c)]); }
                        if (Math.Abs(a - c) == 1) { sites.Add(index[(t | 1 << c, b)]); sites.Add(index[(t | 1 << a, b)]); }
                        AddSquare(m, 1, sites.ToArray());
                    }
        }
        return m;
    }

    /// <summary>At c = 2 the square roots of all N(N − 1) eigenvalues of V·Vᵀ, from the pieces and the two zeros, largest
    /// first. From N = 4 on these are the singular values of V; at N = 3 V has only three columns, and three zeros are extra.</summary>
    public static double[] SingularValues(int N)
    {
        if (N < 3) throw new ArgumentOutOfRangeException(nameof(N), N, "the block has no coherence that differs at three sites below N = 3");
        return Enumerable.Range(1, N - 2)
            .SelectMany(i => Levels(Piece(i, N - 1 - i)))
            .Concat(new[] { 0.0, 0.0 })
            .Select(x => Math.Sqrt(Math.Max(x, 0.0)))
            .OrderByDescending(x => x)
            .ToArray();
    }

    /// <summary>σ_0(c = 2, N), from the piece whose two walks are as equal as they can be.</summary>
    public static double SigmaZero(int N)
    {
        if (N < 3) throw new ArgumentOutOfRangeException(nameof(N), N, "the block has no coherence that differs at three sites below N = 3");
        int left = (N - 1) / 2;
        return Math.Sqrt(Levels(Piece(left, N - 1 - left)).Max());
    }

    /// <summary>The eigenvalues of one of the integer matrices.</summary>
    public static double[] Levels(int[,] m) =>
        Matrix<double>.Build.Dense(m.GetLength(0), m.GetLength(1), (i, j) => m[i, j])
            .Evd(Symmetricity.Symmetric).EigenValues.Select(z => z.Real).ToArray();

    private static int Chromatic(int c) =>
        c >= 2 ? c : throw new ArgumentOutOfRangeException(nameof(c), c, "at c = 1 there is one rate and nothing to couple");

    private static void AddSquare(int[,] m, int weight, params int[] sites)
    {
        foreach (int i in sites)
            foreach (int j in sites)
                m[i, j] += weight;
    }
}
