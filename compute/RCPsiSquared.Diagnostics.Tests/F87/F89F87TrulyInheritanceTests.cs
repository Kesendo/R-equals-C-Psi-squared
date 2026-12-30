using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Diagnostics.F87;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>Bridge claim verification: F89's bond Hamiltonian H_b = J·(XX+YY) is
/// F87-Truly across every chain N, and F89's AT-lock does not follow the class.</summary>
public class F89F87TrulyInheritanceTests
{
    private static ChainSystem MakeChain(int N) => new(N, J: 1.0, GammaZero: 0.05);

    // F87 trichotomy is N-invariant for Pauli-pair bond Hamiltonians (the per-bond
    // Π² eigenvalue is bit-pattern arithmetic, not L-spectral); we sample N=3..5 to
    // keep the full-L Evd cheap (each test builds a 4^N × 4^N complex Liouvillian).
    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void ClassifyF89Hamiltonian_AcrossN_IsTrulyEveryTime(int N)
    {
        Assert.Equal(TrichotomyClass.Truly,
            F89F87TrulyInheritance.ClassifyF89Hamiltonian(MakeChain(N)));
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    public void IsF89HamiltonianTruly_AtAnyN_True(int N)
    {
        Assert.True(F89F87TrulyInheritance.IsF89HamiltonianTruly(MakeChain(N)));
    }

    // The lock is the Absorption Theorem at one differing site, not the class: the soft XY+YX keeps as
    // many modes at Re λ = −2γ₀ as XX+YY, the truly XX+YY+ZZ does not.
    [Theory]
    [InlineData("XX YY", TrichotomyClass.Truly, 32)]
    [InlineData("XY YX", TrichotomyClass.Soft, 32)]
    [InlineData("XX YY ZZ", TrichotomyClass.Truly, 20)]
    public void ModesAtMinusTwoGamma_DoNotFollowTheClass(string words, TrichotomyClass expectedClass, int expectedModes)
    {
        var chain = MakeChain(4);
        var terms = words.Split(' ')
            .Select(w => new PauliPairBondTerm(Enum.Parse<PauliLetter>(w[..1]), Enum.Parse<PauliLetter>(w[1..])))
            .ToArray();
        Assert.Equal(expectedClass, PauliPairTrichotomy.Classify(chain, terms));
        var H = PauliHamiltonian.Bilinear(chain.N, chain.Bonds, terms.ToBilinearSpec(chain.J)).ToMatrix();
        var L = PauliDephasingDissipator.Build(H, Enumerable.Repeat(chain.GammaZero, chain.N).ToArray(), PauliLetter.Z);
        Assert.Equal(expectedModes, L.Evd().EigenValues.Count(z => Math.Abs(z.Real + 2 * chain.GammaZero) < 1e-9));
    }

    [Fact]
    public void F89BondTerms_ExpectedShape_XXPlusYY()
    {
        var terms = F89F87TrulyInheritance.F89BondTerms;
        Assert.Equal(2, terms.Count);
        Assert.Equal((Core.Pauli.PauliLetter.X, Core.Pauli.PauliLetter.X), (terms[0].LetterA, terms[0].LetterB));
        Assert.Equal((Core.Pauli.PauliLetter.Y, Core.Pauli.PauliLetter.Y), (terms[1].LetterA, terms[1].LetterB));
    }

    [Fact]
    public void Tier_IsTier1Derived()
    {
        var trichotomy = new F87TrichotomyClassification();
        var bridge = new F89F87TrulyInheritance(trichotomy);
        Assert.Equal(Tier.Tier1Derived, bridge.Tier);
    }

    [Fact]
    public void Constructor_NullTrichotomy_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => new F89F87TrulyInheritance(null!));
    }
}
