using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Diagnostics.F49;
using RCPsiSquared.Diagnostics.F80;

namespace RCPsiSquared.Diagnostics.Tests.F80;

public class BlochSignWalkTests
{
    [Fact]
    public void TrulyOnly_ReturnsTrivialSpectrum()
    {
        // All terms truly → spectrum is {0 → 4^N}.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.X, PauliLetter.X),
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Y),
        };
        var spec = BlochSignWalk.PredictMSpectrumImaginaryParts(chain, terms);
        Assert.Single(spec);
        Assert.Equal(64, spec[0.0]); // 4^3 = 64
    }

    [Fact]
    public void Pi2EvenNonTruly_IsRejected()
    {
        // YZ+ZY is Π²-even non-truly: rejected (richer cluster, not in F80 scope).
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        var terms = new[]
        {
            new PauliPairBondTerm(PauliLetter.Y, PauliLetter.Z),
            new PauliPairBondTerm(PauliLetter.Z, PauliLetter.Y),
        };
        Assert.Throws<ArgumentException>(() => BlochSignWalk.PredictMSpectrumImaginaryParts(chain, terms));
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(0.7)]
    public void XYAlone_GivesOpenChainSineSpectrumScaled(double J)
    {
        // For pure XY (Π²-odd), F80 says imaginary parts of M = ±2·λ_H, with multiplicity ×2^N
        // per H eigenvalue. Diagnostic: print the cluster contents on failure so the test
        // documents what the implementation actually produces.
        var chain = new ChainSystem(N: 3, J: J, GammaZero: 0.05);
        var terms = new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.Y) };
        var spec = BlochSignWalk.PredictMSpectrumImaginaryParts(chain, terms);

        string dump = string.Join(", ", spec.OrderBy(kv => kv.Key).Select(kv => $"{kv.Key:G6}→{kv.Value}"));

        int totalMult = spec.Values.Sum();
        Assert.True(totalMult == 64, $"expected total mult 4^N=64, got {totalMult}; spec = [{dump}]");

        // The two bonds anticommute, so H² = 2J² and the energies are ±√2·J, four times each.
        foreach (double value in new[] { 2 * Math.Sqrt(2) * J, -2 * Math.Sqrt(2) * J })
            Assert.True(spec.Count(kv => Math.Abs(kv.Key - value) < 1e-9 && kv.Value == 32) == 1,
                $"expected {value:G6}→32; spec = [{dump}]");

        // Spectrum must be ±-symmetric: every key k has its mirror −k with equal multiplicity.
        foreach (var (key, mult) in spec)
        {
            double mirror = Math.Round(-key, 10);
            Assert.True(spec.TryGetValue(mirror, out var mirrorMult) && mirrorMult == mult,
                $"asymmetric cluster: {key:G6}→{mult} but {mirror:G6}→{(spec.TryGetValue(mirror, out var m) ? m.ToString() : "missing")}; spec = [{dump}]");
        }
    }

    [Fact]
    public void NonTrulyIdentityLetter_IsRejected()
    {
        // (I, Y) has nY=1 odd → not truly → reaches the identity-leg check, which raises.
        // (I, X) is truly (nY=nZ=0 even) and is filtered earlier.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        var terms = new[] { new PauliPairBondTerm(PauliLetter.I, PauliLetter.Y) };
        var ex = Assert.Throws<ArgumentException>(
            () => BlochSignWalk.PredictMSpectrumImaginaryParts(chain, terms));
        // The wording carries a claim, that this is a bond term with an identity leg rather
        // than a single-body term, so it is pinned here as the Python twin pins it.
        Assert.Contains("identity leg", ex.Message);
    }

    [Fact]
    public void MixedSignSum_IsRejected_SameSignSumsAreNot()
    {
        // F80's identity holds for Π²-odd bonds sharing one Step-5 sign (s = +1 for XY, YX;
        // s = −1 for XZ, ZX). A mixed sum such as XY+XZ has M = −2i·H_Y⊗I + 2i·I⊗H_Zᵀ, whose
        // spectrum is in general not 2i·Spec(H) (the Python twin's test reads it for XY+XZ); the
        // predictor declines such sums as outside the proven scope.
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        foreach (var mixed in new[]
        {
            new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.Y), new PauliPairBondTerm(PauliLetter.X, PauliLetter.Z) },
            new[] { new PauliPairBondTerm(PauliLetter.Z, PauliLetter.X), new PauliPairBondTerm(PauliLetter.Y, PauliLetter.X) },
        })
        {
            var ex = Assert.Throws<ArgumentException>(
                () => BlochSignWalk.PredictMSpectrumImaginaryParts(chain, mixed));
            Assert.Contains("mix the Step-5 signs", ex.Message);
        }

        // The guard must not reach same-sign sums: both signs' pairs are still predicted.
        foreach (var same in new[]
        {
            new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.Y), new PauliPairBondTerm(PauliLetter.Y, PauliLetter.X) },
            new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.Z), new PauliPairBondTerm(PauliLetter.Z, PauliLetter.X) },
        })
        {
            var spec = BlochSignWalk.PredictMSpectrumImaginaryParts(chain, same);
            Assert.Equal(64, spec.Values.Sum());
            Assert.True(spec.Count > 1, "a same-sign Π²-odd sum must give a non-trivial spectrum");
        }
    }

    [Fact]
    public void Star_GivesTheSpokeLadder()
    {
        // H = X_hub·(Y_1 + Y_2 + Y_3): energies ±3 (twice each) and ±1 (six times each), so M has
        // ±6 with multiplicity 2·2^4 and ±2 with 6·2^4.
        var star = new ChainSystem(N: 4, J: 1.0, GammaZero: 0.05, Topology: TopologyKind.Star);
        var terms = new[] { new PauliPairBondTerm(PauliLetter.X, PauliLetter.Y) };
        var spec = BlochSignWalk.PredictMSpectrumImaginaryParts(star, terms);
        Assert.Equal(new[] { (-6.0, 32), (-2.0, 96), (2.0, 96), (6.0, 32) },
            spec.OrderBy(kv => kv.Key).Select(kv => (Math.Round(kv.Key, 9), kv.Value)).ToArray());
    }
}
