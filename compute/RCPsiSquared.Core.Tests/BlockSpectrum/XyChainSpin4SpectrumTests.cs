using System.Diagnostics;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.BlockSpectrum.Prosen;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Tests.TestHelpers;
using Xunit;
using Xunit.Abstractions;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Tests.BlockSpectrum;

/// <summary>The XY chain's spectrum one component of its two SU(2)s at a time
/// (<see cref="XyChainSpin4Spectrum"/>) against the per-block eigensolve of the same L, and, up to
/// N = 12, its single-height components (2j_η + 2j_spin = N), which hold the one-sided blocks,
/// against free fermions (<see cref="SingleHeightComponents_AreFreeFermions"/>). The per-block
/// comparisons take generic inputs, per-bond hops and per-site rates that are not uniform and not
/// mirror-symmetric, so no symmetry beyond the two ladders can make them pass, except where a test
/// names mirror-symmetric or uniform ones.
///
/// <para><b>Tolerances.</b> Both routes solve matrices that an orthogonal change of basis carries
/// into each other, so they differ by the eigensolver's rounding: about ε·‖L‖ times the condition
/// number of the eigenvalue. The spectral gates sit at 100·ε·S, S the largest Frobenius norm among
/// the joint-popcount blocks, the factor 100 the allowance for the condition number the model leaves
/// open; each test prints how much of it was used, and
/// <see cref="SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling"/> reads the same law with the hops
/// scaled by Q = 0.01 to 100. The basis checks split by unit: orthonormality is dimensionless and gates at 100·ε; the
/// invariance residual and the assembled matrix against Cᵀ·L·C carry the units of L and gate at
/// 100·ε·S. The free-fermion gates scale by the matrices they solve instead (S_k, in their summary),
/// since S needs every block.</para></summary>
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
        double worst = GreedyWorst(actual, expected);
        _out.WriteLine($"{context}: deviation {worst:G3}, law {law:G3} ({worst / law:P1} of it)");
        Assert.True(worst < law, $"[{context}] greedy nearest-neighbour deviation {worst:G3} ≥ law {law:G3}");
        return worst;
    }

    /// <summary>The worst distance of the greedy nearest-neighbour matching, two lists of one length.</summary>
    private static double GreedyWorst(IReadOnlyList<Complex> actual, IReadOnlyList<Complex> expected)
    {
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
    /// and hops of mixed sign; on generic rates the real form, on mirror-symmetric ones the reflection's
    /// routes (at N = 2 the complex half of (1/2, 1/2) is one entry, −2γ + i·t across the centre bond).</summary>
    [Theory]
    [InlineData(2, new[] { 0.9 })]
    [InlineData(5, new[] { 0.83, 0.0, 0.94, 1.31 })]
    [InlineData(5, new[] { -0.83, 1.17, -0.94, -1.31 })]
    [InlineData(2, new[] { 0.9 }, true)]
    [InlineData(6, new[] { 0.83, -1.17, 0.0, -1.17, 0.83 }, true)]
    [InlineData(6, new[] { -0.83, 1.17, -0.94, 1.17, -0.83 }, true)]
    public void ComputeSpectrum_EdgeHops_MatchThePerBlockSpectrum(int N, double[] bondJ, bool mirrorRates = false)
    {
        var H = PauliHamiltonian.XYChain(N, bondJ).ToMatrix();
        var gammas = mirrorRates ? MirrorRates(N) : Rates(N);
        if (mirrorRates)
            Assert.Contains(XyChainSpin4Spectrum.ComputeComponents(bondJ, gammas, log: null),
                c => c.Route == XyChainSpin4Spectrum.Route.ComplexHalf);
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
    /// five points is printed (1.9 on the complex route on 2026-12-19; 1.5 on the real and 1.6 on the
    /// reflected route at N = 5, 1.7 at N = 6 with the complex half, on 2026-12-20), and nothing else
    /// measures how far the eigensolvers' rounding prefactor wanders for this matrix family. A deviation
    /// of fixed size, or one following another law, would move the ratio by about the factor S moves
    /// (printed; 193 to 231 on these inputs).
    /// The generic inputs take the real route (dgeev against the per-block zgeev), the mirror-symmetric
    /// ones the reflected halves, and at N = 6 the complex half beside them on the components with 2j_η
    /// odd.</summary>
    [Theory]
    [InlineData(5, false)]
    [InlineData(5, true)]
    [InlineData(6, true)]
    public void SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling(int N, bool mirror)
    {
        var gammas = mirror ? MirrorRates(N) : Rates(N);
        var ratios = new List<double>();
        var scales = new List<double>();
        foreach (double Q in new[] { 0.01, 0.1, 1.0, 10.0, 100.0 })
        {
            var bondJ = (mirror ? MirrorHops(N) : Hops(N)).Select(j => Q * j).ToArray();
            var H = PauliHamiltonian.XYChain(N, bondJ).ToMatrix();
            double scale = LargestBlockNorm(H, gammas, N);
            double dev = AssertSpectraAgree(XyChainSpin4Spectrum.ComputeSpectrum(H, gammas, N),
                LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N), scale, $"N={N} Q={Q}");
            ratios.Add(dev / (Eps * scale));
            scales.Add(scale);
        }
        _out.WriteLine($"S moves by {scales.Max() / scales.Min():G3}; ratios to ε·S: {string.Join(", ", ratios.Select(r => r.ToString("G3")))}; spread {ratios.Max() / ratios.Min():G3}");
        Assert.True(ratios.Min() > 0, "a deviation of exactly zero carries no law");
        Assert.True(ratios.Max() <= 30 * ratios.Min(), $"the ratio to ε·S spreads by {ratios.Max() / ratios.Min():G3} > 30");
    }

    /// <summary>A second solve waits while the first holds the bytes it needs, and goes on once they are
    /// free. Two threads of the test's own: whether two solves of a real run meet is up to the machine's
    /// load.</summary>
    [Fact]
    public void ByteBudget_ASolveWaitsUntilItsBytesAreFree()
    {
        var patience = TimeSpan.FromMinutes(1);
        var budget = new XyChainSpin4Spectrum.ByteBudget(100);
        budget.Acquire(70);
        budget.Acquire(30);
        Assert.Equal((100L, 0), (budget.PeakBytes, budget.Waits));
        budget.Release(30);

        using var through = new ManualResetEventSlim();
        var second = new Thread(() => { budget.Acquire(31); through.Set(); }) { IsBackground = true };
        second.Start();
        Assert.True(SpinWait.SpinUntil(() => budget.Waits == 1, patience), "31 bytes were asked for with 30 free, and nobody waited");
        Assert.False(through.IsSet);

        budget.Release(70);
        Assert.True(through.Wait(patience), "the bytes are free and the solve still waits");
        Assert.Equal(100L, budget.PeakBytes);
    }

    /// <summary>A budget that holds only the largest matrix (real, 8·n² bytes, the generic hops taking
    /// the real route): what the solves hold at once peaks at exactly that matrix, and the result is the
    /// same bit for bit (the same matrices through dgeev on the same thread count; only the order of the
    /// solves differs); a budget one byte below the largest matrix is refused before any solve. That a
    /// solve keeps its bytes until it has ended is read in ComputeComponents, not measured here.</summary>
    [Fact]
    public void MemoryBudget_HoldsTheLargestMatrix_AndRefusesWhenTooSmall()
    {
        const int N = 8;
        var hops = Hops(N); var gammas = Rates(N);
        long largest = (long)XyChainSpin4Spectrum.Components(N).Max(c => c.Dimension);
        long budget = largest * largest * 8L;
        int solves = 0;
        using var oneCount = BlockSolveParallelism.LeaseSolveThreads(BlockSolveParallelism.Outer);   // over both runs
        var tight = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, budget, log: _ => Interlocked.Increment(ref solves));
        var (peak, waits) = XyChainSpin4Spectrum.LastBudgetUse;
        _out.WriteLine($"N={N}: budget {budget} bytes, peak held {peak}, waits {waits}, solves {solves}");
        Assert.Equal(budget, peak);
        var roomy = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, log: null)
            .ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        foreach (var c in tight)
        {
            var other = roomy[(c.TwoJEta, c.TwoJSpin)].Eigenvalues;
            Assert.Equal(other.Length, c.Eigenvalues.Length);
            Assert.Equal(XyChainSpin4Spectrum.Route.Real, c.Route);
            for (int i = 0; i < other.Length; i++)
                Assert.True(c.Eigenvalues[i] == other[i],
                    $"budget ({c.TwoJEta}/2, {c.TwoJSpin}/2): eigenvalue {i} differs, {c.Eigenvalues[i]} against {other[i]}");
        }
        int before = solves;
        Assert.Throws<InvalidOperationException>(() =>
            XyChainSpin4Spectrum.ComputeComponents(hops, gammas, budget - 1, log: _ => Interlocked.Increment(ref solves)));
        Assert.Equal(before, solves);
    }

    /// <summary>The budget on the reflection's routes: a solve is counted at 8·max(n₊², n₋²) bytes on
    /// the real halves and 16·n₊² on the complex half. At N = 8 on mirror-symmetric inputs a budget of
    /// the largest such count runs, the budget's count of what the solves hold at once stays within it,
    /// and the eigenvalues are the roomy run's bit for bit (the same matrices through the same
    /// eigensolvers on the same thread count); one byte less is refused before any solve. That the real
    /// halves are allocated one after the other, which the count assumes, is read in Solve, not measured
    /// here.</summary>
    [Fact]
    public void MemoryBudget_OnTheReflectionsRoutes_HoldsTheLargerHalf()
    {
        const int N = 8;
        var hops = MirrorHops(N); var gammas = MirrorRates(N);
        long largest = 0;
        foreach (var c in XyChainSpin4Spectrum.Components(N).Where(c => c.TwoJEta <= c.TwoJSpin))
        {
            var layout = XyChainSpin4Spectrum.ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin, reflected: true);
            long np = layout.NPlus, nm = layout.NMinus;
            largest = Math.Max(largest, XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, c.TwoJEta)
                ? 8 * Math.Max(np * np, nm * nm) : 16 * np * np);
        }
        using var oneCount = BlockSolveParallelism.LeaseSolveThreads(BlockSolveParallelism.Outer);   // over both runs
        var tight = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, largest, log: null);
        var (peak, waits) = XyChainSpin4Spectrum.LastBudgetUse;
        _out.WriteLine($"N={N}: budget {largest} bytes, peak held {peak}, waits {waits}");
        Assert.True(peak <= largest, $"the solves held {peak} bytes at once, more than the budget {largest}");
        Assert.Contains(tight, c => c.Route == XyChainSpin4Spectrum.Route.ComplexHalf);
        Assert.Contains(tight, c => c.Route == XyChainSpin4Spectrum.Route.RealReflected);
        var roomy = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, log: null).ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        foreach (var c in tight)
        {
            var other = roomy[(c.TwoJEta, c.TwoJSpin)].Eigenvalues;
            Assert.Equal(other.Length, c.Eigenvalues.Length);
            for (int i = 0; i < other.Length; i++)
                Assert.True(c.Eigenvalues[i] == other[i],
                    $"budget ({c.TwoJEta}/2, {c.TwoJSpin}/2): eigenvalue {i} differs, {c.Eigenvalues[i]} against {other[i]}");
        }
        int solves = 0;
        Assert.Throws<InvalidOperationException>(() =>
            XyChainSpin4Spectrum.ComputeComponents(hops, gammas, largest - 1, log: _ => Interlocked.Increment(ref solves)));
        Assert.Equal(0, solves);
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

    /// <summary>Mirror-symmetric hops and rates: the coupling and the rate of a site read the same from
    /// both ends, so the site reflection commutes with L and the reflected route applies.</summary>
    private static double[] MirrorHops(int N) => Enumerable.Range(0, N - 1).Select(b => BondJ[Math.Min(b, N - 2 - b)]).ToArray();
    private static double[] MirrorRates(int N) => Enumerable.Range(0, N).Select(l => Gammas[Math.Min(l, N - 1 - l)]).ToArray();

    /// <summary>The real eigensolver against itself on the other integer width and against zgeev on
    /// the same matrix taken complex: three routes to one spectrum, at the eigensolver's law.</summary>
    [Fact]
    public unsafe void RealEigenvalues_Ilp64AndLp64AndComplexAgree()
    {
        const int n = 80;
        var rng = new Random(20261220);
        var m = new double[n * n];
        for (int i = 0; i < m.Length; i++) m[i] = rng.NextDouble() * 2 - 1;
        double fro = Math.Sqrt(m.Sum(x => x * x));
        Complex[] Lp64() { var c = (double[])m.Clone(); fixed (double* p = c) return MklDirect.RealEigenvaluesOnlyNative((IntPtr)p, n); }
        Complex[] Ilp64() { var c = (double[])m.Clone(); fixed (double* p = c) return MklDirect.RealEigenvaluesOnlyNative((IntPtr)p, n, forceIlp64: true); }
        var z = m.Select(x => new Complex(x, 0)).ToArray();
        var complex = MklDirect.EigenvaluesOnlyRaw(z, n);
        var lp = Lp64();
        AssertSpectraAgree(lp, Ilp64(), fro, "LP64 against ILP64");
        AssertSpectraAgree(lp, complex, fro, "dgeev against zgeev");
    }

    /// <summary>The real form is the complex component matrix in F151's gauge, entry by entry and bit
    /// for bit: the diagonal equal, an off-diagonal entry minus the complex one's imaginary part where
    /// its row's lit set is odd and plus it where even, the complex entry's real part 0.0. Both are the
    /// same accumulation, sign for sign, so the comparison is exact.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    public void RealForm_IsTheGaugedComplexMatrix_BitForBit(int N)
    {
        var hops = Hops(N); var gammas = Rates(N);
        int checkedEntries = 0;
        foreach (var c in XyChainSpin4Spectrum.Components(N))
        {
            var layout = XyChainSpin4Spectrum.ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin);
            int n = layout.Dimension;
            var rowOdd = new bool[n];
            foreach (var set in layout.Sets)
                for (int y = 0; y < set.Spin.Count * set.Eta.Count; y++) rowOdd[set.Offset + y] = set.Parity != 0;
            var complex = XyChainSpin4Spectrum.ComponentMatrixColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            var real = XyChainSpin4Spectrum.RealComponentMatrixColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            for (int col = 0; col < n; col++)
                for (int row = 0; row < n; row++)
                {
                    var z = complex[(long)col * n + row];
                    double r = real[(long)col * n + row];
                    if (row == col)
                        Assert.True(r == z.Real && z.Imaginary == 0.0, $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) diagonal {row}: {r} against {z}");
                    else
                    {
                        Assert.True(z.Real == 0.0, $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) [{row},{col}]: real part {z.Real}");
                        double expected = rowOdd[row] ? -z.Imaginary : z.Imaginary;
                        Assert.True(r == expected, $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) [{row},{col}]: {r} against {expected}");
                        if (z.Imaginary != 0.0)
                        {
                            Assert.True(rowOdd[row] != rowOdd[col], $"N={N}: a hop joins two lit sets of one parity at [{row},{col}]");
                            checkedEntries++;
                        }
                    }
                }
        }
        _out.WriteLine($"N={N}: {checkedEntries} hop entries compared exactly");
        Assert.True(checkedEntries > 0);
    }

    /// <summary>The reflected halves split the real component: their sizes add up to it, and their
    /// spectra together are its spectrum, at the eigensolver's law; where F151's gauge anticommutes with
    /// the reflection (even N, 2j_η odd) the route is refused.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    public unsafe void ReflectedHalves_SplitTheRealComponent(int N)
    {
        var hops = MirrorHops(N); var gammas = MirrorRates(N);
        double scale = LargestBlockNorm(PauliHamiltonian.XYChain(N, hops).ToMatrix(), gammas, N);
        int split = 0;
        foreach (var c in XyChainSpin4Spectrum.Components(N))
        {
            if (!XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, c.TwoJEta))
            {
                Assert.True(N % 2 == 0 && c.TwoJEta % 2 == 1);
                Assert.Throws<ArgumentException>(() => XyChainSpin4Spectrum.ReflectedHalvesColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas));
                continue;
            }
            var (plus, np, minus, nm) = XyChainSpin4Spectrum.ReflectedHalvesColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            Assert.Equal(c.Dimension, np + nm);
            var real = XyChainSpin4Spectrum.RealComponentMatrixColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            Complex[] Solve(double[] a, int n) { var copy = (double[])a.Clone(); fixed (double* p = copy) return MklDirect.RealEigenvaluesOnlyNative((IntPtr)p, n); }
            var halves = Solve(plus, np).Concat(Solve(minus, nm)).ToArray();
            AssertSpectraAgree(halves, Solve(real, c.Dimension), scale, $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) halves {np} + {nm}");
            // the halves are an orthogonal change of basis of the real component, block by block, so
            // their squared Frobenius norms add up to its own, to the rounding of the entries (relative
            // ε per entry); the spectrum alone would not see the √2 and 1/√2 factors dropped together
            double halvesNorm = plus.Sum(x => x * x) + minus.Sum(x => x * x), realNorm = real.Sum(x => x * x);
            Assert.True(Math.Abs(halvesNorm - realNorm) <= 100 * Eps * realNorm,
                $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2): ‖L₊‖² + ‖L₋‖² = {halvesNorm:R} against ‖L‖² = {realNorm:R}");
            if (np > 0 && nm > 0) split++;
        }
        Assert.True(split > 0, "no component was split in two");
    }

    /// <summary>Where F151's gauge anticommutes with the reflection (even N, 2j_η odd, mirror-symmetric
    /// inputs) no lit set is palindromic and the two halves have n/2 rows each; the R = −1 half is the
    /// R = +1 half conjugated and signed, L₋ = s·conj(L₊)·s with s = (−1) to the sum of the lit site
    /// indices of each pair's first set, entry by entry and bit for bit (one accumulation, the second
    /// set's terms with the other sign, and each entry fed by one of the pair's two sets only, since a
    /// hop flips the parity). That identity reads the pairing's bookkeeping, signs and offsets, and
    /// would hold for any error the two halves share; the gate is the spectral comparison: the R = +1
    /// half's spectrum with its conjugate against the real form's, at the eigensolver's law, which shares
    /// with it the highest-weight factors, the first sets' gauged bases, the rates and the way hops are
    /// enumerated, but not the reflection's layout, the pairing, the assembly of L₊ or the eigensolver (a
    /// hop error both share is left to EveryRoute, against the per-block spectrum). On these
    /// inputs the half's spectrum is not closed under conjugation by itself, so the appended conjugate is
    /// read too.</summary>
    [Theory]
    [InlineData(4)]
    [InlineData(6)]
    public void ComplexHalf_CarriesTheOtherHalfAsItsConjugate(int N)
    {
        var hops = MirrorHops(N); var gammas = MirrorRates(N);
        double scale = LargestBlockNorm(PauliHamiltonian.XYChain(N, hops).ToMatrix(), gammas, N);
        int components = 0, hopEntries = 0;
        foreach (var c in XyChainSpin4Spectrum.Components(N))
        {
            if (XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, c.TwoJEta)) continue;
            var layout = XyChainSpin4Spectrum.ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin, reflected: true);
            Assert.DoesNotContain(layout.Sets, s => s.Kind == XyChainSpin4Spectrum.SetKind.Fixed);
            Assert.Equal(c.Dimension, 2 * layout.NPlus);
            Assert.Equal(layout.NPlus, layout.NMinus);
            var (plus, minus, n) = XyChainSpin4Spectrum.ComplexHalvesColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            var q = new int[n]; // s, per row
            foreach (var s in layout.Sets.Where(s => s.Kind == XyChainSpin4Spectrum.SetKind.Rep))
            {
                Assert.Equal(s.OffPlus, s.OffMinus);
                for (int y = 0; y < s.Spin.Count * s.Eta.Count; y++) q[s.OffPlus + y] = s.Parity != 0 ? -1 : 1;
            }
            Assert.DoesNotContain(0, q);
            for (int col = 0; col < n; col++)
                for (int row = 0; row < n; row++)
                {
                    var z = plus[(long)col * n + row];
                    var expected = q[row] * q[col] * Complex.Conjugate(z);
                    var w = minus[(long)col * n + row];
                    Assert.True(w.Real == expected.Real && w.Imaginary == expected.Imaginary,
                        $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) [{row},{col}]: {w} against s·conj(L₊)·s = {expected}");
                    if (row != col && z.Imaginary != 0.0) hopEntries++;
                }
            var half = MklDirect.EigenvaluesOnlyRaw((Complex[])plus.Clone(), n);
            var real = XyChainSpin4Spectrum.RealComponentMatrixColumnMajor(N, c.TwoJEta, c.TwoJSpin, hops, gammas);
            AssertSpectraAgree(half.Concat(half.Select(Complex.Conjugate)).ToArray(), RealEigenvalues(real, c.Dimension), scale,
                $"N={N} ({c.TwoJEta}/2, {c.TwoJSpin}/2) complex half {n} of {c.Dimension}");
            components++;
        }
        _out.WriteLine($"N={N}: {components} components, {hopEntries} hop entries of L₊ compared exactly");
        Assert.True(components > 0 && hopEntries > 0);
    }

    /// <summary>Which route each component takes: generic hops and rates the real form everywhere;
    /// mirror-symmetric ones the reflected halves wherever F151's gauge commutes with the reflection
    /// (every component at odd N, the ones with 2j_η even at even N), else the complex half. Forcing
    /// a reflected route on generic inputs is refused.</summary>
    [Theory]
    [InlineData(6)]
    [InlineData(7)]
    public void Routes_FollowTheMirrorAndF151(int N)
    {
        var generic = XyChainSpin4Spectrum.ComputeComponents(Hops(N), Rates(N), log: null);
        Assert.All(generic, c => Assert.Equal(XyChainSpin4Spectrum.Route.Real, c.Route));
        var mirrored = XyChainSpin4Spectrum.ComputeComponents(MirrorHops(N), MirrorRates(N), log: null);
        foreach (var c in mirrored)
        {
            // F151's rule written out, not read off the predicate: the gauge commutes with the
            // reflection at odd N, and at even N where 2j_η of the solved component is even
            int solvedEta = c.FromFold ? c.TwoJSpin : c.TwoJEta;
            var expected = N % 2 == 1 || solvedEta % 2 == 0
                ? XyChainSpin4Spectrum.Route.RealReflected : XyChainSpin4Spectrum.Route.ComplexHalf;
            Assert.Equal(expected, c.Route);
            Assert.Equal(expected == XyChainSpin4Spectrum.Route.RealReflected, XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, solvedEta));
        }
        if (N % 2 == 1) Assert.All(mirrored, c => Assert.Equal(XyChainSpin4Spectrum.Route.RealReflected, c.Route));
        if (N % 2 == 0) Assert.Contains(mirrored, c => c.Route == XyChainSpin4Spectrum.Route.ComplexHalf);
        foreach (var forced in new[] { XyChainSpin4Spectrum.Route.RealReflected, XyChainSpin4Spectrum.Route.ComplexHalf })
            Assert.Throws<ArgumentException>(() => XyChainSpin4Spectrum.ComputeComponents(Hops(N), Rates(N),
                new XyChainSpin4Spectrum.Options(ForceRoute: forced)));
    }

    /// <summary>Every route against the per-block spectrum, on mirror-symmetric inputs where the
    /// reflected routes are the default; a forced RealReflected or ComplexHalf takes, at even N, the
    /// real halves and the complex half side by side.</summary>
    [Theory]
    [InlineData(3, XyChainSpin4Spectrum.Route.Complex)]
    [InlineData(5, XyChainSpin4Spectrum.Route.Real)]
    [InlineData(4, XyChainSpin4Spectrum.Route.ComplexHalf)]
    [InlineData(5, XyChainSpin4Spectrum.Route.RealReflected)]
    [InlineData(6, XyChainSpin4Spectrum.Route.RealReflected)]
    [InlineData(7, XyChainSpin4Spectrum.Route.RealReflected)]
    public void EveryRoute_MatchesThePerBlockSpectrum(int N, XyChainSpin4Spectrum.Route route)
    {
        var hops = MirrorHops(N); var gammas = MirrorRates(N);
        var H = PauliHamiltonian.XYChain(N, hops).ToMatrix();
        var components = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, new XyChainSpin4Spectrum.Options(ForceRoute: route));
        AssertSpectraAgree(XyChainSpin4Spectrum.Expand(components), LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N),
            LargestBlockNorm(H, gammas, N), $"N={N} {route}");
    }

    /// <summary>The callback sees every component once, the solved ones and the ones read off the
    /// fold, with all 4^N eigenvalues among them: what a run cut short has written is a part of the
    /// whole and nothing twice.</summary>
    [Fact]
    public void OnComponent_SeesEveryComponentOnce()
    {
        const int N = 7;
        var seen = new System.Collections.Concurrent.ConcurrentBag<XyChainSpin4Spectrum.Component>();
        var result = XyChainSpin4Spectrum.ComputeComponents(MirrorHops(N), MirrorRates(N),
            new XyChainSpin4Spectrum.Options(OnComponent: seen.Add));
        Assert.Equal(result.Count, seen.Count);
        Assert.Equal(result.Select(c => (c.TwoJEta, c.TwoJSpin)).OrderBy(t => t), seen.Select(c => (c.TwoJEta, c.TwoJSpin)).OrderBy(t => t));
        Assert.Equal(1L << (2 * N), seen.Sum(c => (long)c.Eigenvalues.Length * c.Multiplicity));
        var byLabel = result.ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        foreach (var c in seen)
        {
            var r = byLabel[(c.TwoJEta, c.TwoJSpin)];
            Assert.Equal(r.FromFold, c.FromFold);
            Assert.Equal(r.Route, c.Route);
            Assert.True(r.Eigenvalues.SequenceEqual(c.Eigenvalues), $"({c.TwoJEta}/2, {c.TwoJSpin}/2): the callback saw other eigenvalues");
        }
    }

    // ------------------------------------------------------------------ the single-height components

    /// <summary>The two arms of the single-height gate: uniform hops and rates (J = 0.9 on every bond,
    /// γ = 0.13 on every site), where the typed closed form applies, or the class's generic ones.</summary>
    private static (double[] Hops, double[] Rates) Arm(int N, bool uniform) => uniform
        ? (Enumerable.Repeat(0.9, N - 1).ToArray(), Enumerable.Repeat(0.13, N).ToArray())
        : (Hops(N), Rates(N));

    /// <summary>The eigenvalues of the single-particle matrix m = −i·T − 2·diag(γ), T the hops on the
    /// open chain.</summary>
    private static Complex[] SingleParticleEigenvalues(double[] hops, double[] gammas)
    {
        int N = gammas.Length;
        var m = new Complex[N * N];
        for (int l = 0; l < N; l++) m[l * N + l] = -2.0 * gammas[l];
        for (int b = 0; b < N - 1; b++) m[b * N + b + 1] = m[(b + 1) * N + b] = new Complex(0, -hops[b]);
        return MklDirect.EigenvaluesOnlyRaw(m, N);
    }

    /// <summary>The sums of μ over the k-element index sets, one per set.</summary>
    private static Complex[] SubsetSums(Complex[] mu, int k)
    {
        var sums = new List<Complex>();
        for (int mask = 0; mask < 1 << mu.Length; mask++)
        {
            if (BitOperations.PopCount((uint)mask) != k) continue;
            Complex s = Complex.Zero;
            for (int i = 0; i < mu.Length; i++) if (((mask >> i) & 1) != 0) s += mu[i];
            sums.Add(s);
        }
        return sums.ToArray();
    }

    /// <summary>The directed Hausdorff distance, max over x of the distance from x to the nearest y: a
    /// lower bound on the worst distance of every one-to-one matching of the two lists.</summary>
    private static double DirectedHausdorff(IReadOnlyList<Complex> actual, IReadOnlyList<Complex> expected) =>
        actual.Max(x => expected.Min(y => (x - y).Magnitude));

    private static unsafe Complex[] RealEigenvalues(double[] a, int n)
    {
        if (n == 0) return Array.Empty<Complex>();
        var copy = (double[])a.Clone();
        fixed (double* p = copy) return MklDirect.RealEigenvaluesOnlyNative((IntPtr)p, n);
    }

    /// <summary>A component's eigenvalues straight from its matrix, on the route ComputeComponents
    /// takes by default (on mirror-symmetric hops and rates the reflected halves where F151's gauge
    /// commutes with the reflection and the complex half where it anticommutes, else the real form):
    /// the same fill and the same eigensolver, without the rest of the spectrum. Beside them the
    /// Frobenius norm of the component's matrix (on the complex half both halves', equal).</summary>
    private static (Complex[] Values, XyChainSpin4Spectrum.Route Route, double Norm) SolveOnItsRoute(
        int N, int twoJEta, int twoJSpin, int dimension, double[] hops, double[] gammas)
    {
        bool mirror = XyChainSpin4Spectrum.IsMirrorSymmetric(hops, gammas);
        if (mirror && !XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, twoJEta))
        {
            var (plus, _, rows) = XyChainSpin4Spectrum.ComplexHalvesColumnMajor(N, twoJEta, twoJSpin, hops, gammas);
            var half = MklDirect.EigenvaluesOnlyRaw((Complex[])plus.Clone(), rows);
            return (half.Concat(half.Select(Complex.Conjugate)).ToArray(), XyChainSpin4Spectrum.Route.ComplexHalf,
                Math.Sqrt(2 * plus.Sum(z => z.Real * z.Real + z.Imaginary * z.Imaginary)));
        }
        if (mirror)
        {
            var (plus, np, minus, nm) = XyChainSpin4Spectrum.ReflectedHalvesColumnMajor(N, twoJEta, twoJSpin, hops, gammas);
            return (RealEigenvalues(plus, np).Concat(RealEigenvalues(minus, nm)).ToArray(),
                XyChainSpin4Spectrum.Route.RealReflected, Math.Sqrt(plus.Sum(x => x * x) + minus.Sum(x => x * x)));
        }
        var real = XyChainSpin4Spectrum.RealComponentMatrixColumnMajor(N, twoJEta, twoJSpin, hops, gammas);
        return (RealEigenvalues(real, dimension), XyChainSpin4Spectrum.Route.Real, Math.Sqrt(real.Sum(x => x * x)));
    }

    /// <summary>Every single-height component at N solved on its route, beside what free fermions
    /// give for it (the closed form on the uniform arm, the subset sums of m's eigenvalues on the
    /// generic one) and the scale S_k of its law (<see cref="SingleHeightComponents_AreFreeFermions"/>).</summary>
    private static List<(int K, int TwoJEta, Complex[] Values, XyChainSpin4Spectrum.Route Route, Complex[] Expected, double Scale)>
        ReadSingleHeight(int N, double[] hops, double[] gammas, bool uniform)
    {
        var mu = SingleParticleEigenvalues(hops, gammas);
        double mNorm = Math.Sqrt(4 * gammas.Sum(g => g * g) + 2 * hops.Sum(t => t * t));
        var solved = new Dictionary<int, (int TwoJEta, Complex[] Values, XyChainSpin4Spectrum.Route Route, double Norm)>();
        foreach (var c in XyChainSpin4Spectrum.Components(N).Where(c => c.TwoJEta + c.TwoJSpin == N))
        {
            var (values, route, norm) = SolveOnItsRoute(N, c.TwoJEta, c.TwoJSpin, c.Dimension, hops, gammas);
            solved[c.TwoJSpin] = (c.TwoJEta, values, route, norm);
        }
        return solved.OrderByDescending(e => e.Key).Select(e =>
        {
            int k = e.Key;
            var expected = uniform ? OneSidedSectorClosedForm.Build(N, k, hops[0], gammas[0]).Eigenvalues : SubsetSums(mu, k);
            double scale = Math.Max(e.Value.Norm, solved[N - k].Norm) + N * mNorm;
            return (k, e.Value.TwoJEta, e.Value.Values, e.Value.Route, expected, scale);
        }).ToList();
    }

    private static long Choose(int n, int k)
    {
        long c = 1;
        for (int i = 0; i < k; i++) c = c * (n - i) / (i + 1);
        return c;
    }

    /// <summary>The single-height components (2j_η + 2j_spin = N) against free fermions, up to N
    /// where the whole spectrum is out of the per-block route's reach.
    ///
    /// <para><b>Why they are free fermions.</b> Such a component, k = 2j_spin, meets the one-sided
    /// block of the cells |x⟩⟨0|, x with k particles, in its whole dimension. Every such cell lights
    /// exactly the k occupied sites of x, |1⟩⟨0| on each, the top spin weight k lit sites can carry, and
    /// leaves the other N − k empty on both sides, the bottom η weight; so the block lies in the one
    /// component ((N − k)/2, k/2), whose dimension C(N, k) it has. The component has one spectrum in
    /// every block it meets, the solved highest-weight block included (class summary of
    /// <see cref="XyChainSpin4Spectrum"/>): the ladders commute with L at any rates
    /// (docs/proofs/PROOF_FROZEN_BAND_SO4.md, Lemmas 2.1 to 2.3) and carry the one-sided block one to
    /// one into every block (p, q) whose window holds k (docs/proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md
    /// §3, a step that does not use the rates), and under equal light the images are F171's grey rooms
    /// (GreyRoomLadderImagesClaim, in Diagnostics). On the cells |x⟩⟨0|, −i[H, ·] is −iH on the ket alone, since H kills the empty
    /// bra, and the rate is −2·Σγ_l over the occupied sites of x, a single-particle potential. As
    /// fermions, Jordan-Wigner hops between neighbours of an open chain carrying no sign, the block is
    /// the operator that m = −i·T − 2·diag(γ), T the hops, induces on k particles, and its eigenvalues
    /// are the sums of m's eigenvalues μ over the k-element index sets, with algebraic multiplicity
    /// (triangularize m; no diagonalizability is needed): at uniform hops and rates the typed closed form
    /// <see cref="OneSidedSectorClosedForm"/>, the subset sums of the rapidities −2γ − i·2J·cos(πq/(N + 1)),
    /// q = 1..N; at k = 2 and every rate profile docs/proofs/PROOF_R90_FROZEN_DIVISOR.md §9.2, which
    /// writes m recentred by the mean rate; at every k the same two facts. The k = 2 component under
    /// equal light carries the frozen band at −4γ, the sums of the chiral pairs μ and −4γ − μ
    /// (PROOF_FROZEN_BAND_SO4, the band in the component (N/2 − 1, 1)). At generic rates and 1 ≤ k ≤ N − 1 the component is not
    /// of one price: the rate moves with the cell.</para>
    ///
    /// <para><b>The arms and the control.</b> The uniform inputs are mirror-symmetric, take the reflected
    /// halves where F151's gauge commutes with the reflection and the complex half where it does not, and
    /// are compared with the closed form; the generic ones take the real form and are compared with the
    /// subset sums. Uniform inputs cannot show a rate on the wrong site, so the control sits on the
    /// generic arm: the subset sums built with the rate profile reversed against the hops, the mistake
    /// the convention site l on bit N − 1 − l invites, must lie more than a thousand laws away
    /// (directed Hausdorff distance, a lower bound on any matching) at every 1 ≤ k ≤ N − 1; at k = 0 and
    /// k = N both sides are one number, 0 and −2σ. Where the whole spectrum is cheap (N ≤ 7) the
    /// components also come through ComputeComponents, which reads the route choice and the fold (those
    /// with k &lt; N/2 are read off their partners as −2σ − λ); beyond, the route asserted is this test's
    /// own reading of that choice.</para>
    ///
    /// <para><b>What it does not read.</b> In the highest-weight block, ket full and bra with N − k
    /// particles, every lit set of these components carries one configuration and one highest-weight
    /// vector on each factor (asserted), so the S⁻S⁺ eigenvectors the other components are built from
    /// never enter. With one column per lit set the ladders' ±1 gauge is a diagonal similarity, and so
    /// are the signs of the hops and of i on the open chain, so the eigenvalues see none of them. The
    /// gate reads the rates, the hops up to their signs, F151's parity up to a flip on every set at once
    /// (wrong on some sets, it flips their rows of the real form, which is no similarity; wrong on all,
    /// as counting the sites from 1 would make it, it is the other real gauge and harmless), the
    /// reflection, the fold and the eigensolver.</para>
    ///
    /// <para><b>The law.</b> 100·ε·S_k per component, S_k = max(‖M_k‖_F, ‖M_(N−k)‖_F) + N·‖m‖_F: the
    /// Frobenius norm of the matrix solved for the component or for its fold partner, whichever is
    /// larger, since through ComputeComponents half of them come from the partner, and N·‖m‖_F for the
    /// single-particle eigenvalues summed on the other side; the class's S needs every joint-popcount
    /// block. The eigenvalue's condition number is 1 on the uniform arm, where the rate −2γk is one
    /// number on the component and its matrix is normal, and is left to the factor 100 on the generic
    /// arm, as in the class's law; <see cref="SingleHeightLaw_HoldsAcrossFourDecadesOfTheCoupling"/>
    /// reads it.</para></summary>
    [Theory]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(11)]
    [InlineData(12)]
    public void SingleHeightComponents_AreFreeFermions(int N)
    {
        var labels = XyChainSpin4Spectrum.Components(N).Where(c => c.TwoJEta + c.TwoJSpin == N).ToList();
        Assert.Equal(N + 1, labels.Count);
        foreach (var c in labels)
        {
            int k = c.TwoJSpin;
            Assert.Equal(Choose(N, k), (long)c.Dimension);
            Assert.Equal((N - k + 1) * (k + 1), c.Multiplicity);
            var layout = XyChainSpin4Spectrum.ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin);
            Assert.Equal(Choose(N, k), (long)layout.Sets.Length);
            Assert.All(layout.Sets, s => Assert.True(s.Spin.Configs.Length == 1 && s.Spin.Count == 1
                && s.Eta.Configs.Length == 1 && s.Eta.Count == 1, $"N={N} k={k}: a lit set with more than one configuration"));
        }
        foreach (bool uniform in new[] { true, false })
        {
            var (hops, gammas) = Arm(N, uniform);
            string arm = uniform ? "uniform" : "generic";
            XyChainSpin4Spectrum.Route RouteOf(int solvedTwoJEta) => !uniform ? XyChainSpin4Spectrum.Route.Real
                : XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, solvedTwoJEta)
                    ? XyChainSpin4Spectrum.Route.RealReflected : XyChainSpin4Spectrum.Route.ComplexHalf;
            var components = ReadSingleHeight(N, hops, gammas, uniform);
            foreach (var c in components)
            {
                Assert.Equal(RouteOf(c.TwoJEta), c.Route);
                AssertSpectraAgree(c.Values, c.Expected, c.Scale, $"N={N} {arm} k={c.K} {c.Route}");
            }
            if (uniform) Assert.Contains(components, c => c.Route == XyChainSpin4Spectrum.Route.RealReflected);
            if (uniform && N % 2 == 0) Assert.Contains(components, c => c.Route == XyChainSpin4Spectrum.Route.ComplexHalf);
            if (N <= 7)
            {
                var byK = components.ToDictionary(c => c.K);
                var whole = XyChainSpin4Spectrum.ComputeComponents(hops, gammas, log: null)
                    .Where(c => c.TwoJEta + c.TwoJSpin == N).ToList();
                Assert.Equal(N + 1, whole.Count);
                Assert.Contains(whole, c => c.FromFold);
                foreach (var c in whole)
                {
                    Assert.Equal(RouteOf(c.FromFold ? c.TwoJSpin : c.TwoJEta), c.Route);
                    AssertSpectraAgree(c.Eigenvalues, byK[c.TwoJSpin].Expected, byK[c.TwoJSpin].Scale,
                        $"N={N} {arm} k={c.TwoJSpin} through ComputeComponents{(c.FromFold ? ", from the fold" : "")}");
                }
            }
            if (!uniform)
            {
                var reversed = SingleParticleEigenvalues(hops, gammas.Reverse().ToArray());
                double weakest = components.Where(c => c.K >= 1 && c.K <= N - 1)
                    .Min(c => DirectedHausdorff(c.Values, SubsetSums(reversed, c.K)) / (100.0 * Eps * c.Scale));
                _out.WriteLine($"N={N} control, the rates reversed against the hops: at every 1 ≤ k ≤ N − 1 at least {weakest:G3} laws away");
                Assert.True(weakest > 1000, $"N={N}: the control lies only {weakest:G3} laws away");
            }
        }
    }

    /// <summary>The single-height gate's law read over four decades of the coupling, as
    /// <see cref="SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling"/> reads the class's: hops scaled by
    /// Q = 0.01 to 100 at fixed rates, N = 8, every single-height component on its route against free
    /// fermions. The rates set the floor of S_k, so it moves by a factor of about 250 while Q moves by
    /// 10⁴ (printed). The deviation stays inside 100·ε·S_k at every Q, and the worst ratio to ε·S_k stays
    /// within a factor 30 of itself, the allowance taken over from there; a deviation of fixed size
    /// would move the ratio by about the factor S_k moves. The ratio's spread is printed.</summary>
    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void SingleHeightLaw_HoldsAcrossFourDecadesOfTheCoupling(bool uniform)
    {
        const int N = 8;
        var ratios = new List<double>();
        var scales = new List<double>();
        foreach (double Q in new[] { 0.01, 0.1, 1.0, 10.0, 100.0 })
        {
            var (hops0, gammas) = Arm(N, uniform);
            var hops = hops0.Select(t => Q * t).ToArray();
            var components = ReadSingleHeight(N, hops, gammas, uniform);
            ratios.Add(components.Max(c => AssertSpectraAgree(c.Values, c.Expected, c.Scale,
                $"N={N} {(uniform ? "uniform" : "generic")} Q={Q} k={c.K}") / (Eps * c.Scale)));
            scales.Add(components.Max(c => c.Scale));
        }
        _out.WriteLine($"largest S_k: {string.Join(", ", scales.Select(s => s.ToString("G3")))}; it moves by {scales.Max() / scales.Min():G3}");
        _out.WriteLine($"worst ratios to ε·S_k: {string.Join(", ", ratios.Select(r => r.ToString("G3")))}; spread {ratios.Max() / ratios.Min():G3}");
        Assert.True(ratios.Min() > 0, "a deviation of exactly zero carries no law");
        Assert.True(ratios.Max() <= 30 * ratios.Min(), $"the ratio to ε·S_k spreads by {ratios.Max() / ratios.Min():G3} > 30");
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
