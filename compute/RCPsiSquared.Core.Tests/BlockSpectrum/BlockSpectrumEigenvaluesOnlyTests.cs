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

/// <summary>The block path's eigensolves without eigenvectors
/// (<see cref="LiouvillianBlockSpectrum.EigenvaluesOnly"/>, zgeev through MklDirect's chain, OpenBLAS
/// here) against MathNet's <c>Evd()</c> on MKL, kept as
/// <see cref="LiouvillianBlockSpectrum.EigenPath.MathNet"/>. Each is backward stable: it returns the
/// eigenvalues of A + E with ‖E‖ of order n·ε·‖A‖, and an eigenvalue moves by its condition number
/// κ times that. The gates are this law, printed as the ratio of the deviation to it.</summary>
public class BlockSpectrumEigenvaluesOnlyTests
{
    private const double Eps = 2.220446049250313e-16;
    private readonly ITestOutputHelper _out;
    public BlockSpectrumEigenvaluesOnlyTests(ITestOutputHelper output) => _out = output;

    private static double MaxNearest(IReadOnlyList<Complex> a, IReadOnlyList<Complex> b)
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

    /// <summary>A random non-normal matrix at three scales (10⁻³, 1, 10³, none a power of two, so
    /// the rounding differs between them). Each eigenvalue λ_i of MathNet's Evd carries its
    /// condition number κ_i = ‖x_i‖·‖y_i‖ from the right eigenvector x_i and the row y_i of X⁻¹
    /// (y_i·x_i = 1); the nearest eigenvalue of the eigenvalues-only route must lie within
    /// n·ε·‖A‖_F·κ_i of it, the backward error of the two routes together.</summary>
    [Fact]
    public void EigenvaluesOnly_MatchesMathNetEvd_UnderTheConditionNumberLaw()
    {
        const int n = 60;
        var rng = new Random(3);
        var A0 = Matrix<Complex>.Build.Dense(n, n, (i, j) => new Complex(rng.NextDouble() - 0.5, rng.NextDouble() - 0.5));
        foreach (double scale in new[] { 1e-3, 1.0, 1e3 })
        {
            var A = A0 * scale;
            var evd = A.Evd();
            var lambda = evd.EigenValues.ToArray();
            var X = evd.EigenVectors;
            var Y = X.Inverse();
            var actual = LiouvillianBlockSpectrum.EigenvaluesOnly(A);
            double bound = n * Eps * A.FrobeniusNorm();
            double worstRatio = 0;
            var taken = new bool[n];
            foreach (var z in actual)
            {
                int best = -1; double dist = double.MaxValue;
                for (int i = 0; i < n; i++)
                    if (!taken[i] && (z - lambda[i]).Magnitude < dist) { dist = (z - lambda[i]).Magnitude; best = i; }
                taken[best] = true;
                double kappa = X.Column(best).L2Norm() * Y.Row(best).L2Norm();
                worstRatio = Math.Max(worstRatio, dist / (bound * kappa));
            }
            _out.WriteLine($"scale {scale:G3}: worst deviation / (n·ε·‖A‖_F·κ) = {worstRatio:G3}");
            Assert.True(worstRatio <= 1.0, $"scale {scale}: deviation {worstRatio:G3} times the law");
        }
    }

    [Fact]
    public void EigenvaluesOnly_EmptyAndNonSquare()
    {
        Assert.Empty(LiouvillianBlockSpectrum.EigenvaluesOnly(Matrix<Complex>.Build.Dense(0, 0)));
        Assert.Throws<ArgumentException>(() => LiouvillianBlockSpectrum.EigenvaluesOnly(Matrix<Complex>.Build.Dense(2, 3)));
    }

    /// <summary>The whole per-block spectrum at N = 5, Auto against the MathNet path, over three
    /// decades of the coupling. The law is n·ε·S with n = 100 the largest block and
    /// S = 2·√d·‖H‖_F + 2·d·Σγ ≥ ‖L‖_F; it leaves out the blocks' condition numbers, which are not
    /// computed here, so the printed ratio is what shows how much room they take.</summary>
    [Fact]
    public void ComputeSpectrumPerBlock_AutoMatchesMathNet_AtN5_OverThreeDecadesOfJ()
    {
        const int N = 5;
        int d = 1 << N;
        var gammas = new[] { 0.2, 0.05, 0.3, 0.15, 0.25 };
        foreach (double J in new[] { 0.1, 1.0, 10.0, 100.0 })
        {
            var H = PauliHamiltonian.HeisenbergChain(N, new[] { 0.9 * J, 1.2 * J, 0.7 * J, 1.1 * J }).ToMatrix();
            var auto = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N, LiouvillianBlockSpectrum.EigenPath.Auto);
            var mathNet = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N, LiouvillianBlockSpectrum.EigenPath.MathNet);
            double S = 2.0 * Math.Sqrt(d) * H.FrobeniusNorm() + 2.0 * d * gammas.Sum();
            double law = 100 * Eps * S;
            double ratio = MaxNearest(auto, mathNet) / law;
            _out.WriteLine($"N=5, J={J}: deviation / (n·ε·S) = {ratio:G3}");
            MultisetAssert.NearestNeighbourEqual(auto, mathNet, tolerance: law, context: $"N=5 J={J} Auto vs MathNet");
        }
    }

    /// <summary>Timing at N = 8, the whole per-block spectrum: Auto (eigenvalues only, OpenBLAS here)
    /// against the MathNet path (MKL, eigenvectors computed too). Its gate is the coarse n·ε·S with
    /// n = 4 900, the largest block; the N = 5 test carries the law across scales.</summary>
    [Fact]
    [Trait("Category", "SLOW_N8")]
    public void SLOW_N8_EigenvaluesOnlyAgainstEvd_Timed()
    {
        const int N = 8;
        int d = 1 << N;
        var H = PauliHamiltonian.HeisenbergChain(N, new[] { 0.9, 1.2, 0.7, 1.1, 0.8, 1.3, 1.0 }).ToMatrix();
        var gammas = new[] { 0.2, 0.05, 0.3, 0.15, 0.25, 0.1, 0.22, 0.12 };
        var sw = Stopwatch.StartNew();
        var auto = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N, LiouvillianBlockSpectrum.EigenPath.Auto);
        double tAuto = sw.Elapsed.TotalSeconds;
        sw.Restart();
        var mathNet = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N, LiouvillianBlockSpectrum.EigenPath.MathNet);
        double tMathNet = sw.Elapsed.TotalSeconds;
        double S = 2.0 * Math.Sqrt(d) * H.FrobeniusNorm() + 2.0 * d * gammas.Sum();
        double law = 4900 * Eps * S;
        double dev = MaxNearest(auto, mathNet);
        _out.WriteLine($"N=8 per-block spectrum: eigenvalues only {tAuto:F1} s, Evd {tMathNet:F1} s, deviation {dev:G3} = {dev / law:G3} of n·ε·S");
        MultisetAssert.NearestNeighbourEqual(auto, mathNet, tolerance: law, context: "N=8 Auto vs MathNet");
    }
}
