using System.Numerics;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.F87;

/// <summary>The branch of the girth ladder a windowed diagonal-cell pair sits on
/// (<see cref="GirthLadder.Forecast"/>).</summary>
public enum GirthLadderBranch
{
    /// <summary>The hopping graph has no odd cycle and H has no diagonal lift: every odd power sum
    /// vanishes exactly, the spectrum is symmetric, the pair is SOFT.</summary>
    Bipartite,

    /// <summary>t_ℓ ≠ 0 at some site: the first asymmetric moment is the deg-1 rung,
    /// m* = 2ℓ+1, with the positive monomial p_{m*} = P_{2ℓ+1,1}·γ where
    /// P_{2ℓ+1,1} = (2ℓ+1)·C(2ℓ,ℓ)·Σ_l (t_ℓ^(l))² &gt; 0. A positive monomial has no positive
    /// root, so the pair is HARD at EVERY γ &gt; 0 outright, no residual.</summary>
    Deg1Outright,

    /// <summary>t_ℓ ≡ 0 at every site: the γ¹ class is dead at 2ℓ+1 (and at 2ℓ+3), so the first odd moment
    /// comes at 2ℓ+3 (then a γ³) or later (at 2ℓ+5 a γ⁵ for XIY+XXZ at k = 3 and for IIXY+ZXZY at k = 4).
    /// The reported m* = 2ℓ+3 is a LOWER BOUND. Pascal-Gram
    /// positivity (F117) still closes hardness at whatever rung fires; only the exact rung needs
    /// the exact engine.</summary>
    HigherRung,
}

/// <summary>The girth-ladder reading of one windowed diagonal-cell pair: where the first
/// asymmetric moment of the recentred Liouvillian M = A + γQ sits, and whether positivity
/// is already explicit at the deg-1 rung.</summary>
/// <param name="Ell">The effective odd-cycle order ℓ: 1 for a diagonal lift, the hopping graph's
/// unsigned odd-girth for a pure cycle, 0 for bipartite.</param>
/// <param name="EllKind">"diagonal-lift", "{ℓ}-cycle" (e.g. "3-cycle"), or "bipartite";
/// mirrors the Python anchor's <c>effective_ell</c> kind strings.</param>
/// <param name="Branch">The ladder branch (see <see cref="GirthLadderBranch"/>).</param>
/// <param name="MStar">The first nonvanishing odd power sum: exact 2ℓ+1 for
/// <see cref="GirthLadderBranch.Deg1Outright"/>; the lower bound 2ℓ+3 for
/// <see cref="GirthLadderBranch.HigherRung"/>; 0 for bipartite (no odd moment ever fires).</param>
/// <param name="MStarIsLowerBound">True only on the <see cref="GirthLadderBranch.HigherRung"/>
/// branch, where the actual rung may sit higher (deg odd ≥ 3).</param>
/// <param name="Coefficient">P_{2ℓ+1,1} = (2ℓ+1)·C(2ℓ,ℓ)·Σ_l (t_ℓ^(l))² for
/// <see cref="GirthLadderBranch.Deg1Outright"/>, positive there though the double can round it to 0; 0
/// otherwise.</param>
/// <param name="GirthMoments">The per-site girth moments t_ℓ^(l) = Tr(Z_l·H^ℓ), l = 0..N−1
/// (real for Hermitian H); empty for bipartite (ℓ = 0 has no girth level).</param>
public sealed record GirthLadderForecast(
    int Ell,
    string EllKind,
    GirthLadderBranch Branch,
    int MStar,
    bool MStarIsLowerBound,
    double Coefficient,
    IReadOnlyList<double> GirthMoments);

/// <summary>The girth-ladder predictor: for THIS windowed diagonal-cell pair, where does the first
/// asymmetric moment sit, and is it hard at all γ outright? Answered WITHOUT any Liouvillian, from the 2^N
/// columns of the chain Hamiltonian alone: its hopping graph and ℓ applications of H to each bitstring. The
/// coefficients are scaled to integers by one common power of two
/// (<see cref="PalindromeSoftCertifier.PlacedColumns"/>), so every entry and every moment is a whole number
/// compared with zero, and the branch does not move with the unit H is written in nor miss a small term. Only
/// the reported moments and coefficient are rounded, to doubles in the input's unit.
///
/// <para><b>The girth dichotomy</b> (the ladder that retired R-deg, 2026-06-10;
/// <c>simulations/f87_girth_dichotomy.py</c>, anchored on
/// <c>simulations/f87_windowed_monomial_converse.py</c>; proof
/// <c>docs/proofs/PROOF_F87_WINDOWED_MONOMIAL_CONVERSE.md</c> §4–§5): let ℓ be the effective
/// odd-cycle order of H (a nonzero diagonal ⟹ ℓ = 1 diagonal lift; else the unsigned odd-girth of
/// the basis-state hopping graph; no odd cycle ⟹ bipartite ⟹ soft). The dichotomy holds in the
/// setting F H F = −H with F = X^⊗N, which diagonal-cell terms (#Y + #Z odd) give term by term and
/// which is all its argument uses; the forecast refuses any other template. The girth moments
/// t_ℓ^(l) = Tr(Z_l·H^ℓ) decide the branch:</para>
///
/// <list type="bullet">
///   <item>t_ℓ ≠ 0 somewhere ⟹ m* = 2ℓ+1, deg 1, and the first odd power sum is the positive
///   monomial P_{2ℓ+1,1}·γ with P_{2ℓ+1,1} = (2ℓ+1)·C(2ℓ,ℓ)·Σ_l (t_ℓ^(l))² &gt; 0. A positive
///   monomial has no positive root ⟹ HARD at EVERY γ &gt; 0 outright, no residual. The
///   single-site-Z lift is the ℓ = 1 face: t_1^(l) = 2^N·c_l reproduces
///   P_{3,1} = 6·4^N·Σ_l c_l² bit-exactly.</item>
///   <item>t_ℓ ≡ 0 everywhere ⟹ the deg-1 rung is dead and m* is 2ℓ+3 or later (the
///   forecast reports that lower bound). Hardness at the firing rung is closed by the
///   Pascal-Gram positivity theorem (F117, <c>simulations/f87_pascal_gram_positivity.py</c>):
///   every #Q class at m* is a sum of squares or exactly zero, so hard at one γ ⟹ hard at ALL γ.
///   The typed carrier of the closed converse is <see cref="WindowedConverseAllGammaClaim"/>
///   (Tier1Derived, no residual).</item>
/// </list>
/// </summary>
public static class GirthLadder
{
    /// <summary>Forecast the girth-ladder branch for the k-body template set placed on an N-site
    /// chain (sliding-window sum, the input shape <see cref="PauliPairTrichotomy"/>'s k-body overload
    /// takes).</summary>
    /// <param name="termTemplates">The templates (each <see cref="PauliTerm.Letters"/> of length
    /// k ≤ n plus a real coefficient); mixed spans are allowed.</param>
    /// <param name="n">The chain length N; H has 2^N columns.</param>
    /// <exception cref="ArgumentException">A template has a complex coefficient or more than n letters, or one
    /// with nonzero coefficient has #Y + #Z even.
    /// The dichotomy needs F H F = −H with F = X^⊗N, which holds exactly when every term has
    /// #Y + #Z odd; outside it an even rung can fire below the girth (the bipartite witness
    /// X₀ + X₀Z₁ + 0.7·X₁X₂ of PROOF_MOMENT_TOWER_PUMP_CHANNEL §4 has ℓ = 0 yet is hard at m* = 5),
    /// so no branch here would be right.</exception>
    public static GirthLadderForecast Forecast(IReadOnlyList<PauliTerm> termTemplates, int n)
    {
        if (termTemplates is null) throw new ArgumentNullException(nameof(termTemplates));
        foreach (var t in termTemplates)
            if (t.Coefficient != Complex.Zero && t.Pi2Parity == 0)
                throw new ArgumentException(
                    $"template {PauliLabel.Format(t.Letters)} has #Y + #Z even, so F H F = −H fails " +
                    "(F = X^⊗N) and the girth dichotomy does not apply", nameof(termTemplates));

        var h = PalindromeSoftCertifier.PlacedColumns(termTemplates, n, out int shift);   // H·2^shift

        // Effective ℓ: a diagonal lift short-circuits to ℓ = 1 (no hopping cycle needed);
        // otherwise the unsigned odd-girth of the basis-state hopping graph.
        int ell;
        string kind;
        if (Enumerable.Range(0, h.Length).Any(x => h[x].ContainsKey(x)))
        {
            ell = 1;
            kind = "diagonal-lift";
        }
        else
        {
            ell = ShortestOddCycle(h);
            if (ell == 0)
                return new GirthLadderForecast(0, "bipartite", GirthLadderBranch.Bipartite,
                    MStar: 0, MStarIsLowerBound: false, Coefficient: 0.0,
                    GirthMoments: Array.Empty<double>());
            kind = $"{ell}-cycle";
        }

        BigInteger[] exact = GirthMoments(h, n, ell);
        double[] moments = exact.Select(t => ToDouble(t, -shift * ell)).ToArray();

        if (exact.Any(t => !t.IsZero))
        {
            var coefficient = (2 * ell + 1) * CentralBinomial(ell)
                              * exact.Aggregate(BigInteger.Zero, (sum, t) => sum + t * t);
            return new GirthLadderForecast(ell, kind, GirthLadderBranch.Deg1Outright,
                MStar: 2 * ell + 1, MStarIsLowerBound: false, ToDouble(coefficient, -2 * shift * ell), moments);
        }

        return new GirthLadderForecast(ell, kind, GirthLadderBranch.HigherRung,
            MStar: 2 * ell + 3, MStarIsLowerBound: true, Coefficient: 0.0, moments);
    }

    /// <summary>The unsigned odd-girth of the basis-state hopping graph, an edge wherever H has an off-diagonal
    /// entry (h has no diagonal here): BFS from every start vertex s; every edge (u, v) whose
    /// endpoints share a BFS layer (dist_s(u) == dist_s(v)) closes an odd walk of length
    /// 2·dist_s(u) + 1 through s, and the global minimum over s and edges is exactly the shortest
    /// odd cycle (for any shortest odd cycle C and any s on C, BFS from s exposes such an edge at
    /// length |C|). Returns 0 if no odd cycle exists (bipartite).</summary>
    private static int ShortestOddCycle(Dictionary<int, GaussianInteger>[] h)
    {
        int d = h.Length;
        int best = int.MaxValue;
        var dist = new int[d];
        var queue = new Queue<int>();
        for (int s = 0; s < d; s++)
        {
            Array.Fill(dist, -1);
            dist[s] = 0;
            queue.Clear();
            queue.Enqueue(s);
            while (queue.Count > 0)
            {
                int u = queue.Dequeue();
                foreach (int v in h[u].Keys)
                {
                    if (dist[v] < 0)
                    {
                        dist[v] = dist[u] + 1;
                        queue.Enqueue(v);
                    }
                    else if (dist[v] == dist[u])
                    {
                        int candidate = dist[u] + dist[v] + 1;
                        if (candidate < best) best = candidate;
                    }
                }
            }
        }
        return best == int.MaxValue ? 0 : best;
    }

    /// <summary>The per-site girth moments t_ℓ^(l) = Tr(Z_l·H^ℓ) of the integer H: the diagonal of H^ℓ summed
    /// with the sign of bit l. Each diagonal entry is ⟨H^a x | H^b x⟩ with a + b = ℓ, H being Hermitian, and so
    /// real.</summary>
    private static BigInteger[] GirthMoments(Dictionary<int, GaussianInteger>[] h, int n, int ell)
    {
        var moments = new BigInteger[n];
        int a = ell / 2, b = ell - a;
        for (int x = 0; x < h.Length; x++)
        {
            var walks = new List<Dictionary<int, GaussianInteger>> { new() { [x] = GaussianInteger.One } };   // H^p|x>
            for (int p = 1; p <= b; p++)
            {
                var next = new Dictionary<int, GaussianInteger>();
                foreach (var (y, v) in walks[p - 1])
                    foreach (var (z, entry) in h[y])
                        next[z] = (next.TryGetValue(z, out var old) ? old : GaussianInteger.Zero) + entry * v;
                walks.Add(next);
            }
            var diagonal = BigInteger.Zero;
            foreach (var (y, u) in walks[a])
                if (walks[b].TryGetValue(y, out var v)) diagonal += u.Re * v.Re + u.Im * v.Im;
            for (int l = 0; l < n; l++) moments[l] += ((x >> l) & 1) == 0 ? diagonal : -diagonal;
        }
        return moments;
    }

    /// <summary>v·2^exponent as a double.</summary>
    private static double ToDouble(BigInteger v, int exponent)
    {
        int drop = (int)Math.Max(0, BigInteger.Abs(v).GetBitLength() - 64);
        return Math.ScaleB((double)(v >> drop), drop + exponent);
    }

    /// <summary>C(2ℓ, ℓ) by the multiplicative formula (every prefix is the integer C(ℓ+i, i),
    /// so the integer division is exact).</summary>
    private static BigInteger CentralBinomial(int ell)
    {
        var c = BigInteger.One;
        for (int i = 1; i <= ell; i++)
            c = c * (ell + i) / i;
        return c;
    }
}
