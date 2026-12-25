using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.F49;

namespace RCPsiSquared.Diagnostics.Tests.F49;

public class FrobeniusScalingTests
{
    [Fact]
    public void TrulyHamiltonian_Predicts_ZeroResidualNorm()
    {
        // XX+YY (truly) → all terms drop in F85 sum → predicted ‖M‖² = 0.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.X, PauliLetter.X),
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Y),
        };
        Assert.Equal(0.0, FrobeniusScaling.PredictNormSquaredFromTerms(chain, terms), 12);
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(0.7)]
    public void Pi2EvenNonTrulySoftHamiltonian_PredictsNorm_MatchesNumericalResidual(double J)
    {
        // YZ+ZY: bit_b(Y)+bit_b(Z) = 1+1 = 2 even per term → Π²-even. Each term has #Y=1 odd
        // → not truly. Π²-even non-truly, c=2; predicted ‖M‖² = 8·2^N·‖H_group‖²_F.
        var chain = new ChainSystem(N: 3, J: J, GammaZero: 0.05);
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Z),
            new PauliPairBondTerm(PauliLetter.Z, PauliLetter.Y),
        };
        AssertPredictedMatchesNumerical(chain, terms, machinePrecisionTolerance: 1e-9);
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(0.7)]
    public void Pi2OddNonTrulyHamiltonian_PredictsNorm_MatchesNumericalResidual(double J)
    {
        // XY+YX: bit_b(X)+bit_b(Y) = 0+1 = 1 odd per term → Π²-odd. Not truly (#Y=1 odd).
        // Π²-odd non-truly, c=1; predicted ‖M‖² = 4·2^N·‖H_group‖²_F.
        var chain = new ChainSystem(N: 3, J: J, GammaZero: 0.05);
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.X, PauliLetter.Y),
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.X),
        };
        AssertPredictedMatchesNumerical(chain, terms, machinePrecisionTolerance: 1e-9);
    }

    private static void AssertPredictedMatchesNumerical(ChainSystem chain,
        IReadOnlyList<PauliPairBondTerm> terms, double machinePrecisionTolerance)
    {
        double predicted = FrobeniusScaling.PredictNormSquaredFromTerms(chain, terms);
        Assert.True(predicted > 0, "non-truly Π²-class Hamiltonian must give nonzero ‖M‖²");

        var bilinearSpec = terms.Select(t =>
            (t.LetterA, t.LetterB, (System.Numerics.Complex)chain.J)).ToList();
        var H = PauliHamiltonian.Bilinear(chain.N, chain.Bonds, bilinearSpec).ToMatrix();
        var L = PauliDephasingDissipator.BuildZ(H, Enumerable.Repeat(chain.GammaZero, chain.N).ToArray());
        var M = PalindromeResidual.Build(L, chain.N, chain.SigmaGamma, PauliLetter.Z);
        double actual = Math.Pow(M.FrobeniusNorm(), 2);

        Assert.Equal(actual, predicted, precision: 9);
        // Belt-and-braces: relative error must also be small (catches absolute-tolerance leniency at large norms).
        Assert.True(Math.Abs(predicted - actual) / actual < machinePrecisionTolerance,
            $"predicted {predicted}, actual {actual}, rel-err {Math.Abs(predicted - actual) / actual:E3}");
    }

    [Fact]
    public void T1Contribution_IsHamiltonianIndependent()
    {
        // T1 part: 4^(N-1) · [3·Σγ² + 4·(Σγ)²], no Hamiltonian dependence.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        double[] gammaT1 = { 0.02, 0.03, 0.05 };
        double withTerms = FrobeniusScaling.PredictNormSquaredFromTerms(chain,
            new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.X),
                    new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Y) },
            gammaT1);
        double withoutTerms = FrobeniusScaling.PredictNormSquaredFromTerms(chain,
            Array.Empty<PauliPairBondTerm>(), gammaT1);
        // Both should equal the T1-only contribution since H is "truly" → z_part = 0.
        double sumG = gammaT1.Sum();
        double sumG2 = gammaT1.Sum(g => g * g);
        double expected = Math.Pow(4, chain.N - 1) * (3 * sumG2 + 4 * sumG * sumG);
        Assert.Equal(expected, withTerms, 10);
        Assert.Equal(expected, withoutTerms, 10);
    }

    [Fact]
    public void T1AndTheHamiltonian_AddInSquares_MatchesNumericalResidual()
    {
        // YZ+ZY leaves 2048 of its own at N = 3; T1 adds 4^(N-1)·[3·Σγ² + 4·(Σγ)²], and no cross term.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        double[] gammaT1 = { 0.2, 0.3, 0.5 };
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Z),
            new PauliPairBondTerm(PauliLetter.Z, PauliLetter.Y),
        };
        double predicted = FrobeniusScaling.PredictNormSquaredFromTerms(chain, terms, gammaT1);
        Assert.Equal(2048 + 16 * (3 * 0.38 + 4 * 1.0), predicted, 9);

        var H = PauliHamiltonian.Bilinear(chain.N, chain.Bonds, terms.ToBilinearSpec(chain.J)).ToMatrix();
        var L = T1Dissipator.Build(H, Enumerable.Repeat(chain.GammaZero, chain.N).ToArray(), gammaT1);
        var M = PalindromeResidual.Build(L, chain.N, chain.SigmaGamma, PauliLetter.Z);
        Assert.Equal(predicted, Math.Pow(M.FrobeniusNorm(), 2), 8);
    }

    [Theory]
    [InlineData(2, 1.0, 1.0)]
    [InlineData(3, 1.0, 8.0)]
    [InlineData(4, 1.0, 48.0)]
    [InlineData(4, 2.5, 120.0)]
    public void PredictNormSquared_WithCh_MatchesScalingFormula(int N, double cH, double expected)
    {
        var chain = new ChainSystem(N, J: 1.0, GammaZero: 0.05);
        Assert.Equal(expected, FrobeniusScaling.PredictNormSquared(chain, cH, HamiltonianClass.Main), 10);
    }

    [Theory]
    [InlineData(TopologyKind.Chain, HamiltonianClass.SingleBody, 80.0)]  // D2/2 = 5
    [InlineData(TopologyKind.Ring, HamiltonianClass.Main, 64.0)]         // B = 4
    [InlineData(TopologyKind.Ring, HamiltonianClass.SingleBody, 128.0)]  // D2/2 = 8
    [InlineData(TopologyKind.Star, HamiltonianClass.Main, 48.0)]         // B = 3
    [InlineData(TopologyKind.Star, HamiltonianClass.SingleBody, 96.0)]   // D2/2 = 6
    public void PredictNormSquared_ReadsTheBondGraph(TopologyKind topology, HamiltonianClass cls, double expectedFactor)
    {
        var system = new ChainSystem(N: 4, J: 1.0, GammaZero: 0.05, Topology: topology);
        Assert.Equal(expectedFactor, FrobeniusScaling.PredictNormSquared(system, cH: 1.0, cls), 10);
    }
}
