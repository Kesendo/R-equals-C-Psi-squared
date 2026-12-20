using System.Diagnostics;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.Numerics;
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
    /// five points is printed (1.9 on the complex route on 2026-12-19; 1.5 on the real and 1.6 on the
    /// reflected route on 2026-12-20), and nothing else measures
    /// how far the eigensolvers' rounding prefactor wanders for this matrix family. A deviation of fixed
    /// size, or one following another law, would move the ratio by about the factor S moves, 231 here.
    /// The generic inputs take the real route (dgeev against the per-block zgeev), the mirror-symmetric
    /// ones the reflected halves.</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SpectralLaw_HoldsAcrossFourDecadesOfTheCoupling(bool mirror)
    {
        const int N = 5;
        var gammas = mirror ? MirrorRates(N) : Rates(N);
        var ratios = new List<double>();
        foreach (double Q in new[] { 0.01, 0.1, 1.0, 10.0, 100.0 })
        {
            var bondJ = (mirror ? MirrorHops(N) : Hops(N)).Select(j => Q * j).ToArray();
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

    /// <summary>A budget that holds only the largest matrix (real, 8·n² bytes, the generic hops taking
    /// the real route): no solves hold more than it at once, the
    /// others wait while the largest runs, and the result is the same bit for bit (the same matrices
    /// through dgeev on the same thread count; only the order of the solves differs); a budget one byte below the
    /// largest matrix is refused before any solve. N = 8, so that the largest solve lasts long enough
    /// for the next to find it running.</summary>
    [SkippableFact]
    public void MemoryBudget_WaitsWhenTight_AndRefusesWhenTooSmall()
    {
        Skip.If(BlockSolveParallelism.Outer < 2, "one solve at a time: nothing can wait");
        const int N = 8;
        var hops = Hops(N); var gammas = Rates(N);
        long largest = (long)XyChainSpin4Spectrum.Components(N).Max(c => c.Dimension);
        long budget = largest * largest * 8L;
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

    /// <summary>Which route each component takes: generic hops and rates the real form everywhere;
    /// mirror-symmetric ones the reflected halves wherever F151's gauge commutes with the reflection
    /// (every component at odd N, the ones with 2j_η even at even N), else the real form. Forcing the
    /// reflected route on generic inputs is refused.</summary>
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
                ? XyChainSpin4Spectrum.Route.RealReflected : XyChainSpin4Spectrum.Route.Real;
            Assert.Equal(expected, c.Route);
            Assert.Equal(expected == XyChainSpin4Spectrum.Route.RealReflected, XyChainSpin4Spectrum.GaugeCommutesWithReflection(N, solvedEta));
        }
        if (N % 2 == 1) Assert.All(mirrored, c => Assert.Equal(XyChainSpin4Spectrum.Route.RealReflected, c.Route));
        Assert.Throws<ArgumentException>(() => XyChainSpin4Spectrum.ComputeComponents(Hops(N), Rates(N),
            new XyChainSpin4Spectrum.Options(ForceRoute: XyChainSpin4Spectrum.Route.RealReflected)));
    }

    /// <summary>Every route against the per-block spectrum, on mirror-symmetric inputs where the
    /// reflected route is the default.</summary>
    [Theory]
    [InlineData(3, XyChainSpin4Spectrum.Route.Complex)]
    [InlineData(5, XyChainSpin4Spectrum.Route.Real)]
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
