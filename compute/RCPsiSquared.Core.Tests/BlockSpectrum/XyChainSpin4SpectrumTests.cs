using System.Diagnostics;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Tests.TestHelpers;
using Xunit;
using Xunit.Abstractions;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Tests.BlockSpectrum;

/// <summary>The XY chain's spectrum one component of its two SU(2)s at a time
/// (<see cref="XyChainSpin4Spectrum"/>) against the per-block eigensolve of the same L. Generic
/// inputs: per-bond hops and per-site rates that are not uniform and not mirror-symmetric, so no
/// symmetry beyond the two ladders can make it pass.
///
/// <para><b>Tolerances.</b> Both routes solve matrices that an orthogonal change of basis carries
/// into each other, so they differ by the eigensolver's rounding: about ε·‖L‖ times the condition
/// number of the eigenvalue. The spectral gates sit at 100·ε·S, S the largest Frobenius norm among
/// the joint-popcount blocks, the factor 100 the allowance for the condition number the model leaves
/// open; each test prints how much of it was used, and
/// <see cref="SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling"/> reads the same law with the hops
/// scaled by Q = 0.01 to 100. The basis checks split by unit: orthonormality is dimensionless and gates at 100·ε; the
/// invariance residual and the assembled matrix against Cᵀ·L·C carry the units of L and gate at
/// 100·ε·S.</para></summary>
public class XyChainSpin4SpectrumTests
{
    private const double Eps = 2.220446049250313e-16;
    private readonly ITestOutputHelper _out;
    public XyChainSpin4SpectrumTests(ITestOutputHelper output) => _out = output;

    private static readonly double[] BondJ = { 0.83, 1.17, 0.94, 1.31, 0.72, 1.06, 0.88, 1.12, 0.79, 1.21, 0.67 };
    private static readonly double[] Gammas = { 0.21, 0.07, 0.29, 0.13, 0.18, 0.11, 0.26, 0.09, 0.16, 0.23, 0.14, 0.19 };

    private static double[] Hops(int N) => BondJ.Take(N - 1).ToArray();
    private static double[] Rates(int N) => Gammas.Take(N).ToArray();

    /// <summary>H = Σ_b (J_b/2)(XX + YY): hop element J_b.</summary>
    private static ComplexMatrix Xy(int N) => PauliHamiltonian.XYChain(N, Hops(N)).ToMatrix();

    private static int[] BlockFlats(int N, int ketPopcount, int braPopcount)
    {
        int d = 1 << N;
        var kets = Enumerable.Range(0, d).Where(x => BitOperations.PopCount((uint)x) == ketPopcount).ToArray();
        var bras = Enumerable.Range(0, d).Where(x => BitOperations.PopCount((uint)x) == braPopcount).ToArray();
        return kets.SelectMany(a => bras.Select(b => a * d + b)).ToArray();
    }

    private static double LargestBlockNorm(ComplexMatrix H, double[] gammas, int N)
    {
        double worst = 0;
        for (int p = 0; p <= N; p++)
            for (int q = 0; q <= N; q++)
                worst = Math.Max(worst, PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, BlockFlats(N, p, q)).FrobeniusNorm());
        return worst;
    }

    /// <summary>Greedy nearest-neighbour matching; asserts the worst distance below 100·ε·scale and
    /// returns it.</summary>
    private double AssertSpectraAgree(IReadOnlyList<Complex> actual, IReadOnlyList<Complex> expected, double scale, string context)
    {
        double law = 100.0 * Eps * scale;
        Assert.Equal(expected.Count, actual.Count);
        double worst = 0;
        var taken = new bool[expected.Count];
        foreach (var x in actual)
        {
            int best = -1; double dist = double.MaxValue;
            for (int j = 0; j < expected.Count; j++)
                if (!taken[j] && (x - expected[j]).Magnitude < dist) { dist = (x - expected[j]).Magnitude; best = j; }
            taken[best] = true;
            worst = Math.Max(worst, dist);
        }
        _out.WriteLine($"{context}: deviation {worst:G3}, law {law:G3} ({worst / law:P1} of it)");
        Assert.True(worst < law, $"[{context}] greedy nearest-neighbour deviation {worst:G3} ≥ law {law:G3}");
        return worst;
    }

    [Fact]
    public void Components_CountEveryEigenvalue_AndMatchTheCentreLinePage()
    {
        for (int N = 1; N <= 12; N++)
        {
            long total = XyChainSpin4Spectrum.Components(N).Sum(c => (long)c.Dimension * c.Multiplicity);
            Assert.Equal(1L << (2 * N), total);
        }
        // the six components the block (2,2) meets at N = 6, in (2j_η, 2j_spin)
        var n6 = XyChainSpin4Spectrum.Components(6).ToDictionary(c => (c.TwoJEta, c.TwoJSpin), c => c.Dimension);
        Assert.Equal(84, n6[(2, 0)]);
        Assert.Equal(20, n6[(4, 0)]);
        Assert.Equal(1, n6[(6, 0)]);
        Assert.Equal(90, n6[(2, 2)]);
        Assert.Equal(15, n6[(4, 2)]);
        Assert.Equal(15, n6[(2, 4)]);
        Assert.Equal(13_860, XyChainSpin4Spectrum.Components(10).Max(c => c.Dimension));
        Assert.Equal(47_190, XyChainSpin4Spectrum.Components(11).Max(c => c.Dimension));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(5)]
    [InlineData(8)]
    [InlineData(9)]
    public void Layout_BuildsTheClosedFormDimension(int N)
    {
        foreach (var c in XyChainSpin4Spectrum.Components(N))
            Assert.Equal(c.Dimension, XyChainSpin4Spectrum.ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin).Dimension);
    }

    /// <summary>The basis is orthonormal, L keeps its span, and the matrix assembled set by set is
    /// Cᵀ·L·C of the block: the route's three claims, read against the block itself.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    public void Basis_IsOrthonormal_Invariant_AndCarriesTheAssembledMatrix(int N)
    {
        var H = Xy(N);
        var hops = Hops(N); var gammas = Rates(N);
        double law = 100.0 * Eps * LargestBlockNorm(H, gammas, N);
        double worstOrtho = 0, worstInvariance = 0, worstAssembly = 0;
        foreach (var c in XyChainSpin4Spectrum.Components(N))
        {
            var (p, q, columns) = XyChainSpin4Spectrum.BasisColumns(N, c.TwoJEta, c.TwoJSpin);
            var flats = BlockFlats(N, p, q);
            var rowOf = flats.Select((f, i) => (f, i)).ToDictionary(t => t.f, t => t.i);
            var block = PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, flats);
            int m = columns.Length;
            var C = Matrix<Complex>.Build.Dense(flats.Length, m);
            for (int j = 0; j < m; j++)
                foreach (var (flat, value) in columns[j]) C[rowOf[flat], j] = value;
            var ctc = C.ConjugateTranspose() * C;
            worstOrtho = Math.Max(worstOrtho, (ctc - Matrix<Complex>.Build.DenseIdentity(m)).Enumerate().Max(z => z.Magnitude));
            var lc = C.ConjugateTranspose() * block * C;
            worstInvariance = Math.Max(worstInvariance, (block * C - C * lc).Enumerate().Max(z => z.Magnitude));
            var assembled = XyChainSpin4Spectrum.ComponentMatrixColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            for (int j = 0; j < m; j++)
                for (int i = 0; i < m; i++)
                    worstAssembly = Math.Max(worstAssembly, (assembled[(long)j * m + i] - lc[i, j]).Magnitude);
        }
        double orthoLaw = 100.0 * Eps;
        _out.WriteLine($"N={N}: orthonormality {worstOrtho:G3} (law {orthoLaw:G3}), invariance {worstInvariance:G3}, assembly {worstAssembly:G3} (law {law:G3})");
        Assert.True(worstOrtho < orthoLaw, $"orthonormality {worstOrtho:G3} ≥ {orthoLaw:G3}");
        Assert.True(worstInvariance < law, $"invariance {worstInvariance:G3} ≥ {law:G3}");
        Assert.True(worstAssembly < law, $"assembly {worstAssembly:G3} ≥ {law:G3}");
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    public void ComputeSpectrum_MatchesThePerBlockSpectrum(int N)
    {
        var H = Xy(N);
        var gammas = Rates(N);
        var expected = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N);
        var actual = XyChainSpin4Spectrum.ComputeSpectrum(H, gammas, N);
        AssertSpectraAgree(actual, expected, LargestBlockNorm(H, gammas, N), $"N={N}");
    }

    /// <summary>The scope's edge cases through the public entry: N = 2, a zero hop that cuts the chain,
    /// and hops of mixed sign.</summary>
    [Theory]
    [InlineData(2, new[] { 0.9 })]
    [InlineData(5, new[] { 0.83, 0.0, 0.94, 1.31 })]
    [InlineData(5, new[] { -0.83, 1.17, -0.94, -1.31 })]
    public void ComputeSpectrum_EdgeHops_MatchThePerBlockSpectrum(int N, double[] bondJ)
    {
        var H = PauliHamiltonian.XYChain(N, bondJ).ToMatrix();
        var gammas = Rates(N);
        Assert.True(XyChainSpin4Spectrum.TryReadHops(H, N, out var hops));
        Assert.Equal(bondJ, hops);
        AssertSpectraAgree(XyChainSpin4Spectrum.ComputeSpectrum(H, gammas, N),
            LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N),
            LargestBlockNorm(H, gammas, N), $"N={N} hops [{string.Join(", ", bondJ)}]");
    }

    /// <summary>The spectral law read over four decades of the coupling (five points): hops scaled by
    /// Q from 0.01 to 100 at fixed rates, so the structure of L changes and S moves by more than two
    /// decades. The deviation stays inside 100·ε·S at every Q, and its ratio to ε·S stays within a
    /// factor 30 of itself. The 30 is an allowance, not a calibration: the ratio's own spread over these
    /// five points was 1.9 on 2026-12-19, and nothing else measures how far zgeev's rounding prefactor
    /// wanders for this matrix family. A deviation of fixed size, or one following another law, would
    /// move the ratio by about the factor S moves, 231 here.</summary>
    [Fact]
    public void SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling()
    {
        const int N = 5;
        var gammas = Rates(N);
        var ratios = new List<double>();
        foreach (double Q in new[] { 0.01, 0.1, 1.0, 10.0, 100.0 })
        {
            var bondJ = Hops(N).Select(j => Q * j).ToArray();
            var H = PauliHamiltonian.XYChain(N, bondJ).ToMatrix();
            double scale = LargestBlockNorm(H, gammas, N);
            double dev = AssertSpectraAgree(XyChainSpin4Spectrum.ComputeSpectrum(H, gammas, N),
                LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N), scale, $"N={N} Q={Q}");
            ratios.Add(dev / (Eps * scale));
        }
        _out.WriteLine($"ratios to ε·S: {string.Join(", ", ratios.Select(r => r.ToString("G3")))}; spread {ratios.Max() / ratios.Min():G3}");
        Assert.True(ratios.Min() > 0, "a deviation of exactly zero carries no law");
        Assert.True(ratios.Max() <= 30 * ratios.Min(), $"the ratio to ε·S spreads by {ratios.Max() / ratios.Min():G3} > 30");
    }

    /// <summary>A budget that holds only the largest matrix: no solves hold more than it at once, the
    /// others wait while the largest runs, and the result is the same bit for bit (the same matrices
    /// through zgeev on the same thread count; only the order of the solves differs); a budget one byte below the
    /// largest matrix is refused before any solve. N = 8, so that the largest solve lasts long enough
    /// for the next to find it running.</summary>
    [SkippableFact]
    public void MemoryBudget_WaitsWhenTight_AndRefusesWhenTooSmall()
    {
        Skip.If(BlockSolveParallelism.Outer < 2, "one solve at a time: nothing can wait");
        const int N = 8;
        var hops = Hops(N); var gammas = Rates(N);
        long largest = (long)XyChainSpin4Spectrum.Components(N).Max(c => c.Dimension);
        long budget = largest * largest * 16L;
        int solves = 0;
        var tight = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, budget, log: _ => Interlocked.Increment(ref solves));
        var (peak, waits) = XyChainSpin4Spectrum.LastBudgetUse;
        _out.WriteLine($"N={N}: budget {budget} bytes, peak held {peak}, waits {waits}, solves {solves}");
        Assert.True(peak <= budget, $"the solves held {peak} bytes at once, more than the budget {budget}");
        Assert.True(waits > 0, "no solve waited although the budget holds only the largest matrix");
        var roomy = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, log: null)
            .ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        foreach (var c in tight)
        {
            var other = roomy[(c.TwoJEta, c.TwoJSpin)].Eigenvalues;
            Assert.Equal(other.Length, c.Eigenvalues.Length);
            for (int i = 0; i < other.Length; i++)
                Assert.True(c.Eigenvalues[i] == other[i],
                    $"budget ({c.TwoJEta}/2, {c.TwoJSpin}/2): eigenvalue {i} differs, {c.Eigenvalues[i]} against {other[i]}");
        }
        int before = solves;
        Assert.Throws<InvalidOperationException>(() =>
            XyChainSpin4Spectrum.ComputeComponents(hops, gammas, budget - 1, log: _ => Interlocked.Increment(ref solves)));
        Assert.Equal(before, solves);
    }

    /// <summary>The fold against the solve: every component solved directly agrees with the one read
    /// off its partner as −2σ − λ.</summary>
    [Theory]
    [InlineData(6)]
    [InlineData(7)]
    public void Fold_AgreesWithSolvingEveryComponent(int N)
    {
        var hops = Hops(N); var gammas = Rates(N);
        var folded = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, useFold: true,
            XyChainSpin4Spectrum.DefaultMemoryBudgetBytes(), log: null);
        var direct = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, useFold: false,
            XyChainSpin4Spectrum.DefaultMemoryBudgetBytes(), log: null)
            .ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        Assert.Contains(folded, c => c.FromFold);
        Assert.DoesNotContain(direct.Values, c => c.FromFold);
        double scale = LargestBlockNorm(Xy(N), gammas, N);
        foreach (var c in folded.Where(c => c.FromFold))
            AssertSpectraAgree(c.Eigenvalues, direct[(c.TwoJEta, c.TwoJSpin)].Eigenvalues, scale,
                $"N={N} fold ({c.TwoJEta}/2, {c.TwoJSpin}/2)");
    }

    [Fact]
    public void TryReadHops_ReadsTheXyChain_AndRefusesEverythingElse()
    {
        const int N = 5;
        Assert.True(XyChainSpin4Spectrum.TryReadHops(Xy(N), N, out var hops));
        Assert.Equal(Hops(N), hops);

        var terms = new List<PauliTerm>();
        for (int b = 0; b < N - 1; b++)
        {
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.X, b + 1, PauliLetter.X, 0.5));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Y, b + 1, PauliLetter.Y, 0.5));
        }
        ComplexMatrix With(params PauliTerm[] extra) => new PauliHamiltonian(N, terms.Concat(extra).ToList()).ToMatrix();
        Assert.True(XyChainSpin4Spectrum.TryReadHops(With(), N, out _));
        Assert.False(XyChainSpin4Spectrum.TryReadHops(With(PauliTerm.TwoSite(N, 1, PauliLetter.Z, 2, PauliLetter.Z, 0.3)), N, out _));
        Assert.False(XyChainSpin4Spectrum.TryReadHops(With(PauliTerm.SingleSite(N, 2, PauliLetter.Z, 0.4)), N, out _));
        Assert.False(XyChainSpin4Spectrum.TryReadHops(With(PauliTerm.TwoSite(N, 0, PauliLetter.X, N - 1, PauliLetter.X, 0.5),
            PauliTerm.TwoSite(N, 0, PauliLetter.Y, N - 1, PauliLetter.Y, 0.5)), N, out _)); // ring bond
        Assert.False(XyChainSpin4Spectrum.TryReadHops(With(PauliTerm.TwoSite(N, 1, PauliLetter.X, 2, PauliLetter.Y, 0.2),
            PauliTerm.TwoSite(N, 1, PauliLetter.Y, 2, PauliLetter.X, -0.2)), N, out _)); // complex hop
        var xxOnly = new PauliHamiltonian(N, Enumerable.Range(0, N - 1)
            .Select(b => PauliTerm.TwoSite(N, b, PauliLetter.X, b + 1, PauliLetter.X, 1.0)).ToList()).ToMatrix();
        Assert.False(XyChainSpin4Spectrum.TryReadHops(xxOnly, N, out _));
        // one hop of bond 0 whose amplitude depends on site 2, as from (XX + YY)₀₁·Z₂: every entry
        // is a nearest-neighbour hop, but not one amplitude per bond
        var siteDependent = Xy(N);
        int x = 0b01100, y = 0b10100;   // sites 0, 1 swapped (site l on bit N − 1 − l), site 2 occupied
        siteDependent[y, x] = siteDependent[x, y] = 0.5 * siteDependent[y, x];
        Assert.False(XyChainSpin4Spectrum.TryReadHops(siteDependent, N, out _));
        Assert.Throws<ArgumentException>(() =>
            XyChainSpin4Spectrum.ComputeSpectrum(With(PauliTerm.TwoSite(N, 1, PauliLetter.Z, 2, PauliLetter.Z, 0.3)), Rates(N), N));
    }

    [Fact]
    [Trait("Category", "SLOW_N8")]
    public void SLOW_N8_WholeSpectrum_TimedAgainstThePerBlockSpectrum()
    {
        const int N = 8;
        var H = Xy(N);
        var gammas = Rates(N);
        var sw = Stopwatch.StartNew();
        var actual = XyChainSpin4Spectrum.ComputeSpectrum(H, gammas, N);
        double tSpin4 = sw.Elapsed.TotalSeconds;
        sw.Restart();
        var expected = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N);
        double tBlock = sw.Elapsed.TotalSeconds;
        _out.WriteLine($"N=8: components {tSpin4:F1} s, per-block {tBlock:F1} s");
        AssertSpectraAgree(actual, expected, LargestBlockNorm(H, gammas, N), "N=8");
    }
}
