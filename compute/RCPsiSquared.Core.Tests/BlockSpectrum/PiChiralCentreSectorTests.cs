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

/// <summary>The Π-fixed centre (N/2, N/2) solved through Π's chiral split
/// (<see cref="PiChiralCentreSector"/>) against the direct eigensolve of the same block, and the
/// wired <see cref="LiouvillianBlockSpectrum.SectorPairing.PiOrbitChiralCentre"/> against the
/// default pairing. Generic inputs: per-bond couplings, an anisotropy and per-site rates that are
/// not uniform, so no symmetry beyond the ones the route uses can make it pass.
///
/// <para><b>Tolerances.</b> The route squares, so an eigenvalue at distance δ from the centre −Σγ
/// carries an error of about η/(2δ), η the error of μ = δ² in the product A·B (class summary). The
/// spectral comparisons therefore gate at <see cref="SquaringLaw"/>: 100·ε·S/(2·δ_min), with
/// S = max_ω ‖A‖_F·‖B‖_F and δ_min the direct spectrum's smallest distance from the centre; the
/// factor 100 is the allowance for the condition number of μ in the non-normal A·B, which the
/// model leaves open, and each test prints how much of the bound it used.</para></summary>
public class PiChiralCentreSectorTests
{
    private const double Eps = 2.220446049250313e-16;
    private readonly ITestOutputHelper _out;
    public PiChiralCentreSectorTests(ITestOutputHelper output) => _out = output;

    private static readonly double[] BondJ = { 0.83, 1.17, 0.94, 1.31, 0.72, 1.06, 0.88 };
    private static readonly double[] Gammas = { 0.21, 0.07, 0.29, 0.13, 0.18, 0.11, 0.26, 0.09 };
    private const double Delta = 0.7;

    /// <summary>XXZ chain Σ_b (J_b/4)(XX + YY + Δ·ZZ) with the per-bond couplings above: real,
    /// popcount-conserving, commuting with X^⊗N.</summary>
    private static ComplexMatrix Xxz(int N)
    {
        var terms = new List<PauliTerm>();
        for (int b = 0; b < N - 1; b++)
        {
            Complex c = BondJ[b] / 4.0;
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.X, b + 1, PauliLetter.X, c));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Y, b + 1, PauliLetter.Y, c));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Z, b + 1, PauliLetter.Z, c * Delta));
        }
        return new PauliHamiltonian(N, terms).ToMatrix();
    }

    private static double[] Rates(int N) => Gammas.Take(N).ToArray();

    private static int[] CentreFlatIndices(int N)
    {
        int d = 1 << N;
        var states = Enumerable.Range(0, d).Where(x => BitOperations.PopCount((uint)x) == N / 2).ToArray();
        return states.SelectMany(r => states.Select(c => r * d + c)).ToArray();
    }

    private static Complex[] DirectCentre(ComplexMatrix H, double[] gammas, int N) =>
        PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, CentreFlatIndices(N)).Evd().EigenValues.ToArray();

    private static double BlockNormProduct(ComplexMatrix H, double[] gammas, int N) =>
        new[] { Complex.One, Complex.ImaginaryOne }
            .Select(w => PiChiralCentreSector.BuildChiralBlocks(H, gammas, N, w))
            .Max(ab => ab.A.FrobeniusNorm() * ab.B.FrobeniusNorm());

    /// <summary>The squaring error law (class summary): 100·ε·S/(2·δ_min) over the given direct
    /// eigenvalues, with δ_min their smallest distance from −Σγ.</summary>
    private static (double Tolerance, double DeltaMin) SquaringLaw(
        ComplexMatrix H, double[] gammas, int N, IEnumerable<Complex> direct)
    {
        double centre = -gammas.Sum();
        double deltaMin = direct.Min(z => (z - centre).Magnitude);
        Assert.True(deltaMin > 0, "the generic inputs must keep the centre free of eigenvalues");
        return (100.0 * Eps * BlockNormProduct(H, gammas, N) / (2.0 * deltaMin), deltaMin);
    }

    private static double MaxNearestDeviation(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b)
    {
        var taken = new bool[b.Count];
        double worst = 0;
        foreach (var x in a)
        {
            int best = -1; double dist = double.MaxValue;
            for (int j = 0; j < b.Count; j++)
                if (!taken[j] && (x - b[j]).Magnitude < dist) { dist = (x - b[j]).Magnitude; best = j; }
            taken[best] = true;
            worst = Math.Max(worst, dist);
        }
        return worst;
    }

    private void AssertWithinSquaringLaw(IReadOnlyList<Complex> actual, IReadOnlyList<Complex> expected,
        (double Tolerance, double DeltaMin) law, string context)
    {
        double dev = MaxNearestDeviation(actual, expected);
        _out.WriteLine($"{context}: δ_min = {law.DeltaMin:G3}, deviation {dev:G3}, law {law.Tolerance:G3} ({dev / law.Tolerance:P1} of it)");
        MultisetAssert.NearestNeighbourEqual(actual, expected, tolerance: law.Tolerance, context: context);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(6)]
    [InlineData(8)]
    public void Layout_EveryOrbitHasFourMembers(int N)
    {
        var layout = PiChiralCentreSector.CentreLayout.Build(N);
        int centre = layout.M0 * layout.M0;
        Assert.Equal(centre, 4 * layout.OrbitCount);
        var sizes = layout.OrbitOf.GroupBy(o => o).Select(g => g.Count()).Distinct().ToArray();
        Assert.Equal(new[] { 4 }, sizes);
    }

    [Theory]
    [InlineData(4)]
    [InlineData(6)]
    public void ComputeSpectrum_GenericXxz_MatchesDirectCentreEigensolve(int N)
    {
        var H = Xxz(N);
        var gammas = Rates(N);
        Assert.True(PiChiralCentreSector.Applies(H, N));
        var direct = DirectCentre(H, gammas, N);
        AssertWithinSquaringLaw(PiChiralCentreSector.ComputeSpectrum(H, gammas, N), direct,
            SquaringLaw(H, gammas, N, direct), $"N={N}");
    }

    /// <summary>The managed-array route that N = 10 needs (m above MathNet's ceiling), forced at small N.</summary>
    [Theory]
    [InlineData(4)]
    [InlineData(6)]
    public void ComputeSpectrum_RawProductRoute_MatchesDirectCentreEigensolve(int N)
    {
        var H = Xxz(N);
        var gammas = Rates(N);
        var direct = DirectCentre(H, gammas, N);
        AssertWithinSquaringLaw(PiChiralCentreSector.ComputeSpectrum(H, gammas, N, forceRawProduct: true), direct,
            SquaringLaw(H, gammas, N, direct), $"raw N={N}");
    }

    /// <summary>L_c couples E_ω only to E_{−ω}: the blocks are the whole of it. The chiral matrix
    /// [[0, A], [B, 0]] built from them, solved without squaring, has the centre spectrum shifted by Σγ.</summary>
    [Fact]
    public void ChiralBlocks_ReassembleTheCentreSpectrum_AtN4()
    {
        const int N = 4;
        var H = Xxz(N);
        var gammas = Rates(N);
        double sumGamma = gammas.Sum();
        var assembled = new List<Complex>();
        foreach (var omega in new[] { Complex.One, Complex.ImaginaryOne })
        {
            var (A, B) = PiChiralCentreSector.BuildChiralBlocks(H, gammas, N, omega);
            int m = A.RowCount;
            var full = Matrix<Complex>.Build.Dense(2 * m, 2 * m);
            full.SetSubMatrix(0, m, A);
            full.SetSubMatrix(m, 0, B);
            assembled.AddRange(full.Evd().EigenValues.Select(z => z - sumGamma));
        }
        var direct = DirectCentre(H, gammas, N);
        AssertWithinSquaringLaw(assembled, direct, SquaringLaw(H, gammas, N, direct), "N=4 blocks");
    }

    /// <summary>The orientation of the blocks, which the spectrum alone cannot pin (spec(AB) =
    /// spec(BA)): A = V_ω†·L_c·V_{−ω} with V_ω the orbit vectors ½·Σ_t ω^(−t)·e_{Π^t k}. The two
    /// routes differ by the rounding of the dense triple product, bounded by n·ε·‖L_c‖_F per entry
    /// summed over the block (n = 36), and the gate is 16 times that.</summary>
    [Fact]
    public void ChiralBlocks_AreTheProjectionsOfTheCentreBlock_AtN4()
    {
        const int N = 4;
        var H = Xxz(N);
        var gammas = Rates(N);
        int n = CentreFlatIndices(N).Length;
        var Lc = PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, CentreFlatIndices(N))
                 + gammas.Sum() * Matrix<Complex>.Build.DenseIdentity(n);
        double gate = 16.0 * n * Eps * Lc.FrobeniusNorm();
        var layout = PiChiralCentreSector.CentreLayout.Build(N);
        ComplexMatrix V(Complex w)
        {
            var v = Matrix<Complex>.Build.Dense(n, layout.OrbitCount);
            for (int j = 0; j < n; j++)
                v[j, layout.OrbitOf[j]] = 0.5 * Complex.Pow(w, -layout.PowerOf[j]);
            return v;
        }
        foreach (var omega in new[] { Complex.One, Complex.ImaginaryOne })
        {
            var (A, B) = PiChiralCentreSector.BuildChiralBlocks(H, gammas, N, omega);
            var Vp = V(omega);
            var Vm = V(-omega);
            double dA = (Vp.ConjugateTranspose() * Lc * Vm - A).FrobeniusNorm();
            double dB = (Vm.ConjugateTranspose() * Lc * Vp - B).FrobeniusNorm();
            Assert.True(dA <= gate, $"A at ω={omega}: {dA:G3} > {gate:G3}");
            Assert.True(dB <= gate, $"B at ω={omega}: {dB:G3} > {gate:G3}");
            // Control: the transposed orientation is far off.
            Assert.True((Vm.ConjugateTranspose() * Lc * Vp - A).FrobeniusNorm() > 1e-3, "control: B's place differs from A's");
        }
    }

    /// <summary>The uniform XY chain at N = 4 has two eigenvalues exactly at the centre −Σγ in this
    /// sector. The route squares, so these two return as ±√μ₀, μ₀ the eigensolver's residue at an
    /// exact zero of A·B, of order ε·‖A‖·‖B‖ times an O(1) prefactor that varies with the rounding of
    /// the input (the condition number of μ₀ is 1 here, checked in a prototype). Gated as a law, not a
    /// number: over three decades of J, while √(ε·‖A‖_F·‖B‖_F) itself moves by more than two decades,
    /// the ratio of the pair's deviation to it stays below 1 and within one decade of itself, the
    /// square root of the prefactor's spread. A deviation that followed another law (ε·S, or one
    /// fixed size) would move the ratio by two decades and fail. The other 34 eigenvalues are gated by
    /// the squaring law away from the centre.</summary>
    [Fact]
    public void ComputeSpectrum_UniformXy_CentrePairFollowsTheSquareRootLaw()
    {
        const int N = 4;
        var gammas = Enumerable.Repeat(0.5, N).ToArray();
        double centre = -gammas.Sum();
        var ratios = new List<double>();
        foreach (double J in new[] { 0.1, 1.0, 10.0, 100.0 })
        {
            var H = PauliHamiltonian.XYChain(N, J).ToMatrix();
            var chiral = PiChiralCentreSector.ComputeSpectrum(H, gammas, N).OrderBy(z => (z - centre).Magnitude).ToArray();
            var direct = DirectCentre(H, gammas, N).OrderBy(z => (z - centre).Magnitude).ToArray();

            // The direct solver's pair at the centre is separated from the rest by many orders.
            double pair = (direct[1] - centre).Magnitude, next = (direct[2] - centre).Magnitude;
            Assert.True(next > 1e6 * pair, $"J={J}: no clean pair at the centre ({pair:G3} vs {next:G3})");

            double scale = BlockNormProduct(H, gammas, N);
            double root = Math.Sqrt(Eps * scale);
            double worst = Math.Max((chiral[0] - centre).Magnitude, (chiral[1] - centre).Magnitude);
            ratios.Add(worst / root);
            _out.WriteLine($"J={J}: √(ε·‖A‖_F·‖B‖_F) = {root:G3}, centre pair at {worst:G3}, ratio {worst / root:G3}");

            var rest = direct.Skip(2).ToArray();
            AssertWithinSquaringLaw(chiral.Skip(2).ToArray(), rest, SquaringLaw(H, gammas, N, rest), $"uniform XY J={J}, rest");
        }
        Assert.All(ratios, r => Assert.True(r <= 1.0, $"ratio {r:G3} above the square-root law"));
        Assert.True(ratios.Max() <= 10.0 * ratios.Min(), $"ratios {string.Join(", ", ratios.Select(r => r.ToString("G3")))} are not one law across J");
    }

    /// <summary>zgemm on column-major arrays against MathNet's product, on non-symmetric,
    /// non-commuting complex matrices, so a swapped or transposed product cannot pass. The gate is the
    /// standard dot-product bound 8·n·ε·Σ_k |a_ik|·|b_kj| at its largest entry.</summary>
    [Fact]
    public void MultiplySquareRaw_MatchesMathNetProduct()
    {
        const int n = 7;
        var rng = new Random(11);
        var a = Enumerable.Range(0, n * n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5)).ToArray();
        var b = Enumerable.Range(0, n * n).Select(_ => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5)).ToArray();
        var A = Matrix<Complex>.Build.Dense(n, n, (Complex[])a.Clone());
        var B = Matrix<Complex>.Build.Dense(n, n, (Complex[])b.Clone());
        var expected = (A * B).ToColumnMajorArray();
        var actual = MklDirect.MultiplySquareRaw(a, b, n);
        double bound = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                bound = Math.Max(bound, Enumerable.Range(0, n).Sum(k => A[i, k].Magnitude * B[k, j].Magnitude));
        double gate = 8.0 * n * Eps * bound;
        double dev = expected.Zip(actual, (x, y) => (x - y).Magnitude).Max();
        Assert.True(dev <= gate, $"zgemm deviates from MathNet by {dev:G3} > {gate:G3}");
        var swapped = (B * A).ToColumnMajorArray();
        Assert.True(swapped.Zip(actual, (x, y) => (x - y).Magnitude).Max() > 1e-3, "control: B·A differs from A·B");
    }

    [Theory]
    [InlineData(4)]
    [InlineData(6)]
    public void ComputeSpectrumPerBlock_ChiralCentre_MatchesDefaultPairing(int N)
    {
        var H = Xxz(N);
        var gammas = Rates(N);
        long before = PiChiralCentreSector.CentreSolveCount;
        var chiral = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(
            H, gammas, N, LiouvillianBlockSpectrum.SectorPairing.PiOrbitChiralCentre);
        Assert.True(PiChiralCentreSector.CentreSolveCount > before, "the wired pairing did not take the chiral route");
        var standard = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(
            H, gammas, N, LiouvillianBlockSpectrum.SectorPairing.PiOrbit);
        // Only the centre is computed differently; its law bounds the whole comparison.
        AssertWithinSquaringLaw(chiral, standard, SquaringLaw(H, gammas, N, DirectCentre(H, gammas, N)), $"wired N={N}");
    }

    /// <summary>An imaginary term that still commutes with X^⊗N and conserves popcount,
    /// (X₀Y₁ − Y₀X₁)·Z₂ (one Y and one Z): the linear Π does not anticommute with its L_c, so the
    /// route refuses it, and the wired pairing does not call it.</summary>
    [Fact]
    public void ComplexH_RouteRefuses_AndWiredPairingFallsBack()
    {
        const int N = 4;
        var terms = new List<PauliTerm>();
        for (int b = 0; b < N - 1; b++)
        {
            Complex c = BondJ[b] / 4.0;
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.X, b + 1, PauliLetter.X, c));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Y, b + 1, PauliLetter.Y, c));
        }
        var H = new PauliHamiltonian(N, terms).ToMatrix() + 0.3 * DmTimesZ(N);
        var gammas = Rates(N);
        Assert.True(LiouvillianBlockSpectrum.CommutesWithXN(H, N));
        Assert.False(PiChiralCentreSector.Applies(H, N));
        Assert.Throws<ArgumentException>(() => PiChiralCentreSector.ComputeSpectrum(H, gammas, N));
        long before = PiChiralCentreSector.CentreSolveCount;
        LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(
            H, gammas, N, LiouvillianBlockSpectrum.SectorPairing.PiOrbitChiralCentre);
        Assert.Equal(before, PiChiralCentreSector.CentreSolveCount);
    }

    [Fact]
    public void Applies_RefusesOddN_AZField_AndANonSymmetricH()
    {
        Assert.False(PiChiralCentreSector.Applies(Xxz(5), 5));
        var field = Xxz(4) + 0.4 * SiteOp(4, 1, Z2);
        Assert.False(PiChiralCentreSector.Applies(field, 4));
        // Real, X^⊗N-commuting, popcount-conserving, but not symmetric: refused.
        var skew = Xxz(4).Clone();
        int mask = 15;
        skew[3, 5] += 0.2; skew[3 ^ mask, 5 ^ mask] += 0.2;
        Assert.True(LiouvillianBlockSpectrum.CommutesWithXN(skew, 4));
        Assert.False(PiChiralCentreSector.Applies(skew, 4));
    }

    /// <summary>Timing at N = 8 (centre 4 900 rows): the chiral route against the direct centre
    /// eigensolve, same multiset under the squaring law.</summary>
    [Fact]
    [Trait("Category", "SLOW_N8")]
    public void SLOW_N8_ChiralRouteAgainstDirectCentre_TimedAndEqual()
    {
        const int N = 8;
        var H = Xxz(N);
        var gammas = Rates(N);
        var sw = Stopwatch.StartNew();
        var chiral = PiChiralCentreSector.ComputeSpectrum(H, gammas, N);
        double tChiral = sw.Elapsed.TotalSeconds;
        sw.Restart();
        var direct = DirectCentre(H, gammas, N);
        double tDirect = sw.Elapsed.TotalSeconds;
        _out.WriteLine($"N=8 centre: chiral {tChiral:F1} s, direct {tDirect:F1} s, ratio {tDirect / tChiral:F1}");
        AssertWithinSquaringLaw(chiral, direct, SquaringLaw(H, gammas, N, direct), "N=8");
    }

    private static readonly ComplexMatrix X2 = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, 1 }, { 1, 0 } });
    private static readonly ComplexMatrix Y2 = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, -Complex.ImaginaryOne }, { Complex.ImaginaryOne, 0 } });
    private static readonly ComplexMatrix Z2 = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 1, 0 }, { 0, -1 } });

    /// <summary>Single-site operator, site 0 the leftmost Kronecker factor.</summary>
    private static ComplexMatrix SiteOp(int N, int site, ComplexMatrix op) => Kron(N, new Dictionary<int, ComplexMatrix> { [site] = op });

    private static ComplexMatrix Kron(int N, IReadOnlyDictionary<int, ComplexMatrix> ops)
    {
        ComplexMatrix result = Matrix<Complex>.Build.DenseIdentity(1);
        for (int s = 0; s < N; s++)
            result = result.KroneckerProduct(ops.TryGetValue(s, out var op) ? op : Matrix<Complex>.Build.DenseIdentity(2));
        return result;
    }

    private static ComplexMatrix DmTimesZ(int N) =>
        Kron(N, new Dictionary<int, ComplexMatrix> { [0] = X2, [1] = Y2, [2] = Z2 })
        - Kron(N, new Dictionary<int, ComplexMatrix> { [0] = Y2, [1] = X2, [2] = Z2 });
}
