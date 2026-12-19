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

    private static readonly double[] BondJ = { 0.83, 1.17, 0.94, 1.31, 0.72, 1.06, 0.88, 1.12, 0.79 };
    private static readonly double[] Gammas = { 0.21, 0.07, 0.29, 0.13, 0.18, 0.11, 0.26, 0.09, 0.16, 0.23 };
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
    [InlineData(2)]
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
    /// number: over three decades of J, while √(ε·‖A‖_F·‖B‖_F) itself moves by more than two decades
    /// (a factor 170; S the norm of the blocks without the reflection, on both routes), the ratio of
    /// the pair's deviation to it stays below 1 and within a factor 30 of itself. The factor is the
    /// spread of the prefactor under the square root: over thirteen values of J from 0.1 to 100 the
    /// ratio stayed in [0.016, 0.27] on both routes, a factor 17, and a numpy copy with J moved by a
    /// few ulps reached 26, so the gate has little margin. A deviation that followed another law
    /// (ε·S, or one fixed size) would move the ratio by the factor 170 and fail. The uniform chain is reflection-symmetric, so
    /// both routes are run. The other 34 eigenvalues are gated by the squaring law away from the
    /// centre.</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void ComputeSpectrum_UniformXy_CentrePairFollowsTheSquareRootLaw(bool reflection)
    {
        const int N = 4;
        var gammas = Enumerable.Repeat(0.5, N).ToArray();
        double centre = -gammas.Sum();
        var ratios = new List<double>();
        foreach (double J in new[] { 0.1, 1.0, 10.0, 100.0 })
        {
            var H = PauliHamiltonian.XYChain(N, J).ToMatrix();
            Assert.True(PiChiralCentreSector.ReflectionApplies(H, gammas, N));
            var chiral = PiChiralCentreSector.ComputeSpectrum(H, gammas, N, allowReflection: reflection)
                .OrderBy(z => (z - centre).Magnitude).ToArray();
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
        Assert.True(ratios.Max() <= 30.0 * ratios.Min(), $"ratios {string.Join(", ", ratios.Select(r => r.ToString("G3")))} are not one law across J");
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

    // ----------------------------------------------------------------------
    // The chain reflection F71 beside Π
    // ----------------------------------------------------------------------

    /// <summary>XXZ chain with reflection-symmetric couplings (bond b and bond N − 2 − b equal),
    /// otherwise as <see cref="Xxz"/>, made exactly reflection-symmetric by averaging with its bit
    /// reversal. <see cref="PauliHamiltonian.ToMatrix"/> sums the bond terms in list order, so the
    /// entries at (i, j) and (Ri, Rj) hold the same numbers summed in another order and can differ in
    /// the last bit (they do at N = 10 with these couplings, where the exact check refused them);
    /// (H[i, j] + H[Ri, Rj])/2 is the same number at both places, a change of at most one rounding.</summary>
    private static ComplexMatrix XxzMirrored(int N)
    {
        var terms = new List<PauliTerm>();
        for (int b = 0; b < N - 1; b++)
        {
            Complex c = BondJ[Math.Min(b, N - 2 - b)] / 4.0;
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.X, b + 1, PauliLetter.X, c));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Y, b + 1, PauliLetter.Y, c));
            terms.Add(PauliTerm.TwoSite(N, b, PauliLetter.Z, b + 1, PauliLetter.Z, c * Delta));
        }
        var H = new PauliHamiltonian(N, terms).ToMatrix();
        int d = 1 << N;
        int Rev(int x) { int y = 0; for (int l = 0; l < N; l++) y |= ((x >> l) & 1) << (N - 1 - l); return y; }
        return Matrix<Complex>.Build.Dense(d, d, (i, j) => (H[i, j] + H[Rev(i), Rev(j)]) / 2.0);
    }

    private static double[] MirroredRates(int N) => Enumerable.Range(0, N).Select(l => Gammas[Math.Min(l, N - 1 - l)]).ToArray();

    [Fact]
    public void ReflectionApplies_OnlyForMirroredCouplingsAndRates()
    {
        Assert.True(PiChiralCentreSector.ReflectionApplies(XxzMirrored(6), MirroredRates(6), 6));
        Assert.False(PiChiralCentreSector.ReflectionApplies(Xxz(6), MirroredRates(6), 6));
        Assert.False(PiChiralCentreSector.ReflectionApplies(XxzMirrored(6), Rates(6), 6));
    }

    /// <summary>The orbits of ⟨Π, F71⟩ on the centre: eight members or four; a four-member orbit is
    /// fixed by F71 or by F71·Π² only (Build throws on any other stabiliser); and the partner
    /// characters (ω, s) and (−ω, s) are carried by the same orbits.</summary>
    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(6)]
    [InlineData(8)]
    public void LayoutWithReflection_OrbitsOfFourOrEight_PartnersEqual(int N)
    {
        var layout = PiChiralCentreSector.CentreLayout.Build(N, withReflection: true);
        var sizes = layout.OrbitOf.GroupBy(o => o).Select(g => g.Count()).ToArray();
        Assert.All(sizes, s => Assert.Contains(s, new[] { 4, 8 }));
        Assert.All(Enumerable.Range(0, layout.OrbitCount), o =>
            Assert.Equal(sizes[o] == 4 ? 2 : 1, layout.StabiliserOrder(o)));
        int covered = 0;
        foreach (int s in new[] { 1, -1 })
            foreach (var w in new[] { Complex.One, Complex.ImaginaryOne, -Complex.One, -Complex.ImaginaryOne })
            {
                int dim = Enumerable.Range(0, layout.OrbitCount).Count(o => layout.Supports(o, w, s));
                int partner = Enumerable.Range(0, layout.OrbitCount).Count(o => layout.Supports(o, -w, s));
                Assert.Equal(dim, partner);
                covered += dim;
            }
        Assert.Equal(layout.M0 * layout.M0, covered);
        _out.WriteLine($"N={N}: {layout.OrbitCount} orbits, {sizes.Count(s => s == 4)} of them with four members");
    }

    /// <summary>Mirrored couplings and rates: the route takes the reflection (counted), and its
    /// spectrum meets the direct centre and the route without the reflection under the squaring law.</summary>
    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(6)]
    public void ComputeSpectrum_WithReflection_MatchesDirectAndPiOnly(int N)
    {
        var H = XxzMirrored(N);
        var gammas = MirroredRates(N);
        var direct = DirectCentre(H, gammas, N);
        var law = SquaringLaw(H, gammas, N, direct);
        long before = PiChiralCentreSector.ReflectionSolveCount;
        var withF71 = PiChiralCentreSector.ComputeSpectrum(H, gammas, N);
        Assert.True(PiChiralCentreSector.ReflectionSolveCount > before, "the reflection was not used");
        var piOnly = PiChiralCentreSector.ComputeSpectrum(H, gammas, N, allowReflection: false);
        AssertWithinSquaringLaw(withF71, direct, law, $"F71 N={N}");
        AssertWithinSquaringLaw(withF71, piOnly, law, $"F71 against Π only N={N}");
    }

    /// <summary>Generic couplings: the reflection does not apply and is not used.</summary>
    [Fact]
    public void ComputeSpectrum_GenericCouplings_DoNotUseTheReflection()
    {
        long before = PiChiralCentreSector.ReflectionSolveCount;
        PiChiralCentreSector.ComputeSpectrum(Xxz(4), Rates(4), 4);
        Assert.Equal(before, PiChiralCentreSector.ReflectionSolveCount);
    }

    /// <summary>Timing at N = 8 with the reflection: the route with F71, the route with Π only, and
    /// the direct centre eigensolve, under the squaring law.</summary>
    [Fact]
    [Trait("Category", "SLOW_N8")]
    public void SLOW_N8_ReflectionRoute_TimedAgainstPiOnlyAndDirect()
    {
        const int N = 8;
        var H = XxzMirrored(N);
        var gammas = MirroredRates(N);
        Assert.True(PiChiralCentreSector.ReflectionApplies(H, gammas, N));
        long before = PiChiralCentreSector.ReflectionSolveCount;
        var sw = Stopwatch.StartNew();
        var withF71 = PiChiralCentreSector.ComputeSpectrum(H, gammas, N);
        double tF71 = sw.Elapsed.TotalSeconds;
        Assert.True(PiChiralCentreSector.ReflectionSolveCount > before, "the reflection was not used");
        sw.Restart();
        var piOnly = PiChiralCentreSector.ComputeSpectrum(H, gammas, N, allowReflection: false);
        double tPi = sw.Elapsed.TotalSeconds;
        sw.Restart();
        var direct = DirectCentre(H, gammas, N);
        double tDirect = sw.Elapsed.TotalSeconds;
        _out.WriteLine($"N=8 centre: with F71 {tF71:F1} s, Π only {tPi:F1} s, direct {tDirect:F1} s");
        var law = SquaringLaw(H, gammas, N, direct);
        AssertWithinSquaringLaw(withF71, direct, law, "N=8 F71");
        AssertWithinSquaringLaw(piOnly, direct, law, "N=8 Π only");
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

    /// <summary>N = 10: the centre (63 504 rows, about 64 GB as a dense block) through the chiral
    /// route: with generic couplings two products of m = 15 876, with
    /// mirrored couplings and rates four products of about 7 900 through the chain reflection. No
    /// direct eigensolve is affordable as a reference, so the power sums Σ(λ + Σγ)² and Σ(λ + Σγ)⁴
    /// meet it against the traces of (L + Σγ)² and (L + Σγ)⁴, read exactly from the sparse rows of the
    /// block, built here without Π and without squaring. Gate: 1e3·n·ε relative, the eigensolver's
    /// backward error summed over the n eigenvalues. The shift-invert Arnoldi of this assembly
    /// (<see cref="SparseShiftInvertArnoldi"/>) is not used: on this block its BiCGStab inner solves
    /// saturate at their iteration limit and the outer iteration does not converge.</summary>
    [Theory]
    [Trait("Category", "SLOW_N10")]
    [InlineData(false)]
    [InlineData(true)]
    public void SLOW_N10_ChiralCentre_AgainstPowerSums(bool mirrored)
    {
        const int N = 10;
        var H = mirrored ? XxzMirrored(N) : Xxz(N);
        var gammas = mirrored ? MirroredRates(N) : Rates(N);
        Assert.Equal(mirrored, PiChiralCentreSector.ReflectionApplies(H, gammas, N));
        double sumGamma = gammas.Sum();

        // The centre block of L as CSR, built here from H and the rates (BuildBlockZ's conventions).
        var sw = Stopwatch.StartNew();
        var (rowPtr, colIdx, values) = CentreCsr(H, gammas, N);
        int n = rowPtr.Length - 1;
        _out.WriteLine($"N=10 centre CSR: {n} rows, {values.Length} entries, {sw.Elapsed.TotalSeconds:F0} s");

        // The chiral route: two products of m = 15 876, or four of about 7 900 with the reflection.
        sw.Restart();
        var chiral = PiChiralCentreSector.ComputeSpectrum(H, gammas, N);
        _out.WriteLine($"N=10 centre: {chiral.Length} eigenvalues through the chiral route in {sw.Elapsed.TotalMinutes:F1} min");
        string dump = Path.Combine(Path.GetTempPath(), mirrored ? "pi_chiral_centre_N10_mirrored.csv" : "pi_chiral_centre_N10.csv");
        File.WriteAllLines(dump, chiral.Select(z => FormattableString.Invariant($"{z.Real:R},{z.Imaginary:R}")));
        _out.WriteLine($"  eigenvalues written to {dump}");
        Assert.Equal(63_504, chiral.Length);

        // Power sums against exact traces of (L + Σγ)^2 and (L + Σγ)^4.
        var shifted = values.ToArray();
        for (int k = 0; k < n; k++)
            for (int p = rowPtr[k]; p < rowPtr[k + 1]; p++)
                if (colIdx[p] == k) shifted[p] += sumGamma;
        var (sqPtr, sqIdx, sqVal) = SparseSquare(rowPtr, colIdx, shifted, n);
        Complex tr2 = 0, tr4 = 0;
        for (int k = 0; k < n; k++)
        {
            for (int p = sqPtr[k]; p < sqPtr[k + 1]; p++)
            {
                if (sqIdx[p] == k) tr2 += sqVal[p];
                tr4 += sqVal[p] * Lookup(sqPtr, sqIdx, sqVal, sqIdx[p], k);
            }
        }
        var lc = chiral.Select(z => z + sumGamma).ToArray();
        Complex p2 = lc.Aggregate(Complex.Zero, (s, z) => s + z * z);
        Complex p4 = lc.Aggregate(Complex.Zero, (s, z) => s + z * z * z * z);
        double rel2 = (p2 - tr2).Magnitude / lc.Sum(z => z.Magnitude * z.Magnitude);
        double rel4 = (p4 - tr4).Magnitude / lc.Sum(z => Math.Pow(z.Magnitude, 4));
        double gate = 1e3 * n * Eps;
        _out.WriteLine($"  Σλ_c² = {p2}, tr(L_c²) = {tr2}, relative {rel2:G3}");
        _out.WriteLine($"  Σλ_c⁴ = {p4}, tr(L_c⁴) = {tr4}, relative {rel4:G3}; gate {gate:G3}");
        Assert.True(rel2 <= gate, $"second power sum off by {rel2:G3} relative");
        Assert.True(rel4 <= gate, $"fourth power sum off by {rel4:G3} relative");
    }

    /// <summary>The machinery of the N = 10 check, run at N = 6 where the direct eigensolve exists:
    /// the CSR block equals <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>'s entry for entry
    /// (within the rounding of the diagonal's summation order, 4·N·ε·Σγ), and the direct power sums
    /// meet the traces within 1e3·n·ε. Here, where it converges at a shift among the slow modes,
    /// shift-invert Arnoldi on the CSR block also lands on direct eigenvalues within 1e-6.</summary>
    [Fact]
    public void SecondRoutes_AtN6_AgreeWithTheDirectCentre()
    {
        const int N = 6;
        var H = Xxz(N);
        var gammas = Rates(N);
        double sumGamma = gammas.Sum();
        var (rowPtr, colIdx, values) = CentreCsr(H, gammas, N);
        int n = rowPtr.Length - 1;
        var dense = PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, CentreFlatIndices(N));
        double entryGate = 4.0 * N * Eps * sumGamma;
        var fromCsr = Matrix<Complex>.Build.Dense(n, n);
        for (int k = 0; k < n; k++)
            for (int p = rowPtr[k]; p < rowPtr[k + 1]; p++) fromCsr[k, colIdx[p]] = values[p];
        double entryDev = (fromCsr - dense).Enumerate().Max(z => z.Magnitude);
        Assert.True(entryDev <= entryGate, $"CSR deviates from BuildBlockZ by {entryDev:G3}");

        var direct = dense.Evd().EigenValues.ToArray();
        foreach (var sigma in new[] { new Complex(-0.3, 0.2) })
        {
            var result = SparseShiftInvertArnoldi.Run(n, rowPtr, colIdx, values, sigma, numEig: 6, numIter: 120,
                randomSeed: 1, innerTolerance: 1e-10, innerMaxIter: 4000, preconditioner: PreconditionerKind.Jacobi);
            foreach (var e in result.Eigenvalues)
            {
                double dist = direct.Min(z => (z - e).Magnitude);
                _out.WriteLine($"σ={sigma}: Arnoldi λ = {e}, nearest direct at {dist:G3}");
                Assert.True(dist <= 1e-6, $"Arnoldi eigenvalue {e} off the direct spectrum by {dist:G3}");
            }
        }

        var shifted = values.ToArray();
        for (int k = 0; k < n; k++)
            for (int p = rowPtr[k]; p < rowPtr[k + 1]; p++)
                if (colIdx[p] == k) shifted[p] += sumGamma;
        var (sqPtr, sqIdx, sqVal) = SparseSquare(rowPtr, colIdx, shifted, n);
        Complex tr2 = 0, tr4 = 0;
        for (int k = 0; k < n; k++)
            for (int p = sqPtr[k]; p < sqPtr[k + 1]; p++)
            {
                if (sqIdx[p] == k) tr2 += sqVal[p];
                tr4 += sqVal[p] * Lookup(sqPtr, sqIdx, sqVal, sqIdx[p], k);
            }
        var lc = direct.Select(z => z + sumGamma).ToArray();
        double rel2 = (lc.Aggregate(Complex.Zero, (s, z) => s + z * z) - tr2).Magnitude / lc.Sum(z => z.Magnitude * z.Magnitude);
        double rel4 = (lc.Aggregate(Complex.Zero, (s, z) => s + z * z * z * z) - tr4).Magnitude / lc.Sum(z => Math.Pow(z.Magnitude, 4));
        _out.WriteLine($"N=6 power sums against traces: relative {rel2:G3} and {rel4:G3}, gate {1e3 * n * Eps:G3}");
        Assert.True(rel2 <= 1e3 * n * Eps && rel4 <= 1e3 * n * Eps, $"power sums off: {rel2:G3}, {rel4:G3}");
    }

    /// <summary>The centre block of L (not shifted) as CSR with sorted columns, flat = row·d + col,
    /// site l on bit N − 1 − l, as in <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>.</summary>
    private static (int[] RowPtr, int[] ColIdx, Complex[] Values) CentreCsr(ComplexMatrix H, double[] gammas, int N)
    {
        int d = 1 << N;
        var states = Enumerable.Range(0, d).Where(x => BitOperations.PopCount((uint)x) == N / 2).ToArray();
        int m0 = states.Length, n = m0 * m0;
        var rowPtr = new int[n + 1];
        var colIdx = new List<int>();
        var vals = new List<Complex>();
        for (int a = 0; a < m0; a++)
            for (int b = 0; b < m0; b++)
            {
                int r = states[a], c = states[b];
                var row = new SortedDictionary<int, Complex>();
                double diss = 0;
                int diff = r ^ c;
                for (int l = 0; l < N; l++)
                    if (((diff >> (N - 1 - l)) & 1) != 0) diss += -2.0 * gammas[l];
                row[a * m0 + b] = diss;
                for (int a2 = 0; a2 < m0; a2++)
                {
                    var h = H[r, states[a2]];
                    if (h != Complex.Zero) row[a2 * m0 + b] = row.GetValueOrDefault(a2 * m0 + b) + new Complex(0, -1) * h;
                }
                for (int b2 = 0; b2 < m0; b2++)
                {
                    var h = H[states[b2], c];
                    if (h != Complex.Zero) row[a * m0 + b2] = row.GetValueOrDefault(a * m0 + b2) + new Complex(0, 1) * h;
                }
                foreach (var (j, v) in row) { colIdx.Add(j); vals.Add(v); }
                rowPtr[a * m0 + b + 1] = colIdx.Count;
            }
        return (rowPtr, colIdx.ToArray(), vals.ToArray());
    }

    private static (int[] RowPtr, int[] ColIdx, Complex[] Values) SparseSquare(int[] rowPtr, int[] colIdx, Complex[] values, int n)
    {
        var ptr = new int[n + 1];
        var idx = new List<int>();
        var val = new List<Complex>();
        for (int k = 0; k < n; k++)
        {
            var row = new SortedDictionary<int, Complex>();
            for (int p = rowPtr[k]; p < rowPtr[k + 1]; p++)
                for (int q = rowPtr[colIdx[p]]; q < rowPtr[colIdx[p] + 1]; q++)
                    row[colIdx[q]] = row.GetValueOrDefault(colIdx[q]) + values[p] * values[q];
            foreach (var (j, v) in row) { idx.Add(j); val.Add(v); }
            ptr[k + 1] = idx.Count;
        }
        return (ptr, idx.ToArray(), val.ToArray());
    }

    private static Complex Lookup(int[] rowPtr, int[] colIdx, Complex[] values, int row, int col)
    {
        int at = Array.BinarySearch(colIdx, rowPtr[row], rowPtr[row + 1] - rowPtr[row], col);
        return at >= 0 ? values[at] : Complex.Zero;
    }

    private static readonly ComplexMatrix X2 =Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, 1 }, { 1, 0 } });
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
