using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Diagnostics.F87;
using Xunit;
using Strategy = RCPsiSquared.Diagnostics.F87.PalindromeSoftCertifier.SoftStrategy;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>The Liouvillian-free soft-certifier: the σ± pure-pairing test, the colouring strategies, the
/// non-diagonal hidden-Q routing strategies (per-term Stufe A/B and the window-summed golden Stufe B′,
/// F116), the orchestration, and the safety property that a certificate is never a false positive.</summary>
public class PalindromeSoftCertifierTests
{
    private static PauliTerm T(string label) => new(PauliLabel.Parse(label), Complex.One);
    private static PauliTerm T(string label, Complex c) => new(PauliLabel.Parse(label), c);
    private static List<PauliTerm> H(params string[] labels) => labels.Select(l => T(l)).ToList();

    [Fact]
    public void IsPurePairing_TrueForTheSymmetricPairTerm()
    {
        Assert.True(PalindromeSoftCertifier.IsPurePairing(H("XY", "YX")));   // -2i(s+s+ - s-s-)
    }

    [Fact]
    public void IsPurePairing_FalseForHoppingMixedOrDiagonal()
    {
        Assert.False(PalindromeSoftCertifier.IsPurePairing(H("XY")));        // pair + hop
        Assert.False(PalindromeSoftCertifier.IsPurePairing(
            new List<PauliTerm> { T("XY"), T("YX", -Complex.One) }));        // XY - YX, pure hopping
        Assert.False(PalindromeSoftCertifier.IsPurePairing(H("XX", "YY")));  // symmetric hopping
        Assert.False(PalindromeSoftCertifier.IsPurePairing(H("ZI")));        // pure diagonal (no flip)
    }

    [Fact]
    public void LinearSiteColoring_TrueForChainBipartiteHopping_FalseForHardOrDiagonal()
    {
        // XY-YX is pure hopping; on the chain its flip-masks are bipartite -> certified.
        Assert.True(PalindromeSoftCertifier.CertifyByLinearSiteColoring(
            new List<PauliTerm> { T("XY"), T("YX", -Complex.One) }, 4));
        // XYI+YIX is the F87 windowed hard pair: non-bipartite flip-masks -> not certified.
        Assert.False(PalindromeSoftCertifier.CertifyByLinearSiteColoring(H("XYI", "YIX"), 4));
        // A pure-diagonal term (ZZ) lifts the diagonal, which the chiral K cannot negate -> not certified
        // even though the flip part (XX) is bipartite. (This guards against a false-positive certificate.)
        Assert.False(PalindromeSoftCertifier.CertifyByLinearSiteColoring(H("XX", "YY", "ZZ"), 4));
    }

    [Fact]
    public void Certify_PrefersExcitation_FallsBackToLinear_ElseNotCertified()
    {
        // Pure pairing in one Klein cell -> ExcitationPairing (the stronger, topology-independent certificate).
        Assert.Equal(Strategy.ExcitationPairing, PalindromeSoftCertifier.Certify(H("XY", "YX"), 4).Strategy);
        // Pure hopping, chain-bipartite, not a pairing -> LinearSiteColoring.
        Assert.Equal(Strategy.LinearSiteColoring, PalindromeSoftCertifier.Certify(
            new List<PauliTerm> { T("XY"), T("YX", -Complex.One) }, 4).Strategy);
        // F87 windowed hard pair -> neither strategy -> not certified.
        var hard = PalindromeSoftCertifier.Certify(H("XYI", "YIX"), 4);
        Assert.False(hard.Certified);
        Assert.Equal(Strategy.None, hard.Strategy);
    }

    [Fact]
    public void Certify_RejectsMixedCellAndNonPairingWitnesses()
    {
        // Bug 1: XX (bit_b=0) + XY (bit_b=1) is a mixed Klein cell and spectrally Hard -> not certified.
        Assert.False(PalindromeSoftCertifier.CertifyByLinearSiteColoring(H("XX", "XY"), 4));
        Assert.False(PalindromeSoftCertifier.Certify(H("XX", "XY"), 4).Certified);
        // Bug 2: a pairing plus an odd-flip term (|Δn| mixes 2 and 1) is not a pure pairing and is Hard.
        var pairingPlusOddFlip = new List<PauliTerm> { T("XY"), T("YX"), T("YZ") };
        Assert.False(PalindromeSoftCertifier.IsPurePairing(pairingPlusOddFlip));
        Assert.False(PalindromeSoftCertifier.Certify(pairingPlusOddFlip, 4).Certified);
    }

    [Fact]
    public void ExcitationPairing_NeedsOneKleinCell_AMixedPairingIsHard()
    {
        // XX − YY + ZXX − ZYY is a pure pairing (every piece Δn = ±2), but XX, YY have bit_b = 0 and ZXX, ZYY
        // bit_b = 1: X^⊗N neither commutes nor anticommutes with H, there is no lit chiral beside the ⌊n/2⌋
        // colouring, and the exact complement connection reads it hard on the open chain.
        var mixed = new List<PauliTerm> { T("XX"), T("YY", -Complex.One), T("ZXX"), T("ZYY", -Complex.One) };
        Assert.True(PalindromeSoftCertifier.IsPurePairing(mixed));
        Assert.False(PalindromeSoftCertifier.CertifyByExcitationPairing(mixed));
        foreach (int n in new[] { 3, 4, 5 })
            Assert.Equal(PalindromeSoftCertifier.Decision.Hard, PalindromeSoftCertifier.DecideAtN(mixed, n).Verdict);

        // The pairing is read on the PLACED H: XYI and YX share their masks, but on the open chain YX alone
        // reaches the last bond, where its hopping piece survives. One cell (all bit_b = 1), still hard.
        var padded = H("XYI", "YX", "XIY", "YIX");
        Assert.True(PalindromeMaskClassifier.IsBitBHomogeneous(padded));
        Assert.False(PalindromeSoftCertifier.IsPurePairing(padded));
        foreach (int n in new[] { 3, 4, 5 })
            Assert.Equal(PalindromeSoftCertifier.Decision.Hard, PalindromeSoftCertifier.DecideAtN(padded, n).Verdict);

        // Inside one Klein cell the pairing certifies, and the exact route agrees: bit_b = 1 (XY, YX, ZXX, ZYY;
        // the element X^⊗N·(−1)^⌊n/2⌋) and bit_b = 0 (XZY + YZX, soft and not truly; the element X^⊗N).
        var odd = new List<PauliTerm> { T("XY"), T("YX"), T("ZXX"), T("ZYY", -Complex.One) };
        var even = H("XZY", "YZX");
        foreach (var cell in new[] { odd, even })
        {
            Assert.Equal(Strategy.ExcitationPairing, PalindromeSoftCertifier.Certify(cell, 4).Strategy);
            foreach (int n in new[] { 3, 4, 5 })
                Assert.Equal(PalindromeSoftCertifier.Decision.Soft, PalindromeSoftCertifier.DecideAtN(cell, n).Verdict);
        }
    }

    [Fact]
    public void IsPurePairing_ReadsWhereTheZsStand()
    {
        // IZXX and ZIYY flip the same two sites and carry their Z on different ones, so their hopping halves do not
        // cancel. The sum pairs at N = 4 and 5 and breaks at N = 6.
        var apart = new List<PauliTerm> { T("IZXX"), T("ZIYY", -Complex.One), T("XIXZ"), T("YIYZ", -Complex.One) };
        Assert.False(PalindromeSoftCertifier.IsPurePairing(apart));
        Assert.True(PalindromeSoftCertifier.IsPurePairing(apart.Skip(2).ToList()));
        foreach (var (n, near, far) in new[] { (4, 8, 8), (5, 4, 4), (6, 2, 0) })
            Assert.Equal((near == far, near, far), PalindromeSoftCertifier.ComplementConnectionAtN(apart, n));
        Assert.Equal(PalindromeSoftCertifier.Decision.Hard, PalindromeSoftCertifier.DecideAtN(apart, 6).Verdict);
    }

    [Fact]
    public void ComplexCoefficients_AreOutsideTheHermitianScope()
    {
        // i·XY + YX is not Hermitian; the certificates are established for Hermitian H, so it is declined, and both
        // Decide and DecideAtN read it Undetermined instead of passing it to a strategy.
        var complex = new List<PauliTerm> { T("XY", Complex.ImaginaryOne), T("YX") };
        Assert.False(PalindromeSoftCertifier.IsHermitianScope(complex));
        Assert.False(PalindromeSoftCertifier.Certify(complex, 4).Certified);
        Assert.Equal(PalindromeSoftCertifier.Decision.Undetermined, PalindromeSoftCertifier.Decide(complex, 4).Verdict);
        Assert.Equal(PalindromeSoftCertifier.Decision.Undetermined, PalindromeSoftCertifier.DecideAtN(complex, 4).Verdict);
        Assert.True(PalindromeSoftCertifier.IsHermitianScope(H("XY", "YX")));

        // The hard certificate reads the masks and not the coefficients: Decide has to ask for the scope first.
        var imaginary = new List<PauliTerm> { T("XXZ", Complex.ImaginaryOne), T("XZX", Complex.ImaginaryOne) };
        Assert.True(PalindromeSoftCertifier.CertifyHardByDiagonalCellValuation(imaginary));
        Assert.Equal(PalindromeSoftCertifier.Decision.Undetermined, PalindromeSoftCertifier.Decide(imaginary, 4).Verdict);
    }

    [Fact]
    public void ExcitationParity_CertifiesAllOddFlip_TopologyIndependent()
    {
        // Every term flips an odd number of sites (here one), so every basis-edge has odd Δn and the
        // excitation parity n mod 2 two-colours the basis graph -> soft on any topology.
        Assert.True(PalindromeSoftCertifier.IsAllOddFlip(H("XZ", "ZX")));
        Assert.Equal(Strategy.ExcitationParity, PalindromeSoftCertifier.Certify(H("XZ", "ZX"), 4).Strategy);
        Assert.Equal(Strategy.ExcitationParity, PalindromeSoftCertifier.Certify(H("XZ", "ZX"), 40).Strategy);
        // Even or mixed k_xy is not the parity strategy.
        Assert.False(PalindromeSoftCertifier.IsAllOddFlip(H("XY", "YX")));               // k_xy = 2 (even)
        Assert.False(PalindromeSoftCertifier.IsAllOddFlip(H("XY", "YX", "XZ", "ZX")));   // mixed even + odd
        Assert.False(PalindromeSoftCertifier.IsAllOddFlip(H("ZZ")));                     // k_xy = 0 (diagonal)
    }

    [Fact]
    public void IsReversalSymmetric_TrueWhenReversingEachLabelFixesTheMultiset()
    {
        // {XY, YX}: reversing each label maps XY -> YX and YX -> XY, the multiset is unchanged.
        Assert.True(PalindromeSoftCertifier.IsReversalSymmetric(H("XY", "YX")));
        // {XX, XY, YX}: XX is its own reversal; XY <-> YX swap; multiset preserved.
        Assert.True(PalindromeSoftCertifier.IsReversalSymmetric(H("XX", "XY", "YX")));
        // {XX, XY}: XY reverses to YX, which is absent -> not symmetric.
        Assert.False(PalindromeSoftCertifier.IsReversalSymmetric(H("XX", "XY")));
        // {XY} alone reverses to {YX}, a different multiset -> not symmetric.
        Assert.False(PalindromeSoftCertifier.IsReversalSymmetric(H("XY")));
    }

    [Fact]
    public void SiteSwapSymmetry_CertifiesMixedBipartiteReversalSymmetric2Body()
    {
        // The Tom case: XX (bit_b=0) + XY,YX (bit_b=1) is bit_b-MIXED, so the three colourings decline it,
        // but it is 2-body, mask-bipartite, and reversal-symmetric -> certified by the site-swap strategy.
        Assert.True(PalindromeSoftCertifier.CertifyBySiteSwapSymmetry(H("XX", "XY", "YX"), 4));
        Assert.Equal(Strategy.SiteSwapSymmetry, PalindromeSoftCertifier.Certify(H("XX", "XY", "YX"), 4).Strategy);
        // YY (bit_b=0) + XY,YX (bit_b=1) is the same shape -> also certified by the site-swap strategy.
        Assert.Equal(Strategy.SiteSwapSymmetry, PalindromeSoftCertifier.Certify(H("YY", "XY", "YX"), 4).Strategy);
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(8)]
    [InlineData(10)]
    public void SiteSwapSymmetry_BothBondShapes_PairAtAnyWeights(int n)
    {
        // a·XX + b·YY + c·(XY + YX) and d·(XZ + ZX) + e·(YZ + ZY): one turn about Z carries each onto a paired
        // bond, at any weights; the exact complement connection agrees, and with c on XY alone it reads hard.
        var twoFlips = new List<PauliTerm> { T("XX", 3), T("YY", -0.5), T("XY", 0.75), T("YX", 0.75) };
        var oneFlip = new List<PauliTerm> { T("XZ", 1.25), T("ZX", 1.25), T("YZ", -3), T("ZY", -3) };
        foreach (var bond in new[] { twoFlips, oneFlip })
        {
            Assert.Equal(Strategy.SiteSwapSymmetry, PalindromeSoftCertifier.Certify(bond, n).Strategy);
            Assert.True(PalindromeSoftCertifier.ComplementConnectionAtN(bond, n).Palindrome);
        }
        var lopsided = new List<PauliTerm> { T("XX", 3), T("YY", -0.5), T("XY", 0.75) };
        Assert.False(PalindromeSoftCertifier.Certify(lopsided, n).Certified);
        Assert.False(PalindromeSoftCertifier.ComplementConnectionAtN(lopsided, n).Palindrome);
    }

    [Fact]
    public void SiteSwapSymmetry_RejectsPaddedLabels()
    {
        // XYI slides over one window less than XY, so the bond at one end of the chain lacks it. The sets below
        // are reversal-symmetric, bit_b-MIXED and mask-bipartite, and the exact count reads them hard.
        foreach (var padded in new[] { H("XX", "XYI", "IYX"), H("YY", "XYI", "IYX"), H("XXI", "XYI", "IXX", "IYX") })
        {
            Assert.True(PalindromeSoftCertifier.IsReversalSymmetric(padded));
            Assert.True(PalindromeSoftCertifier.ComplementConnectionAtN(padded, 3).Palindrome);
            foreach (int n in new[] { 4, 5, 6 })
            {
                Assert.False(PalindromeSoftCertifier.ComplementConnectionAtN(padded, n).Palindrome);
                Assert.False(PalindromeSoftCertifier.Certify(padded, n).Certified);
                Assert.Equal(PalindromeSoftCertifier.Decision.Hard, PalindromeSoftCertifier.DecideAtN(padded, n).Verdict);
            }
        }

        // XI + IX is a field, on the two end sites at half the strength. Only the letter I gives this sum away.
        var field = new List<PauliTerm> { T("XI"), T("IX"), T("XZ", -Complex.One), T("ZX", -Complex.One) };
        Assert.True(PalindromeSoftCertifier.IsReversalSymmetric(field));
        foreach (int n in new[] { 3, 4, 5, 6 })
        {
            Assert.False(PalindromeSoftCertifier.CertifyBySiteSwapSymmetry(field, n));
            Assert.Equal((false, 2, 0), PalindromeSoftCertifier.ComplementConnectionAtN(field, n));
            Assert.Equal(PalindromeSoftCertifier.Decision.Hard, PalindromeSoftCertifier.DecideAtN(field, n).Verdict);
        }
    }

    [Theory]
    [InlineData("XX")]
    [InlineData("YY")]
    public void SiteSwapSymmetry_NeedsOneWeightOnAWordAndItsReversal(string even)
    {
        var skew = new List<PauliTerm> { T(even), T("XY"), T("YX", 2) };
        foreach (int n in new[] { 4, 5 })
        {
            Assert.False(PalindromeSoftCertifier.Certify(skew, n).Certified);
            Assert.Equal((false, 2, 0), PalindromeSoftCertifier.ComplementConnectionAtN(skew, n));
        }
    }

    [Theory]
    [InlineData("IXI", "ZYZ")]
    [InlineData("XXX", "XYX")]
    public void ASoftSumWithoutAPerSiteMirror_StaysUncertified(string a, string b)
    {
        // Paired at every N, and by no product of one-site maps from N = 4 on, IXI + ZYZ not at N = 3 either
        // (PROOF_CEILING_GOLDEN_ROUTER.md §6).
        // Each routing strategy exhibits such a product, so none may certify these two; the graph decides them.
        foreach (int n in new[] { 4, 5, 6 })
        {
            Assert.Equal((true, 4, 4), PalindromeSoftCertifier.ComplementConnectionAtN(H(a, b), n));
            Assert.False(PalindromeSoftCertifier.Certify(H(a, b), n).Certified);
            Assert.Equal(Strategy.ComplementConnection, PalindromeSoftCertifier.DecideAtN(H(a, b), n).SoftStrategy);
        }
    }

    [Fact]
    public void TheValuationRule_ReadsPairsOnly()
    {
        // IXY + XIY breaks; −XYI beside it pairs the chain at N = 4 and 6 and not at 5. Two of three terms with
        // different valuations therefore prove nothing.
        Assert.True(PalindromeSoftCertifier.CertifyHardByDiagonalCellValuation(H("IXY", "XIY")));
        var three = new List<PauliTerm> { T("IXY"), T("XIY"), T("XYI", -1) };
        foreach (var (n, verdict) in new[] { (4, PalindromeSoftCertifier.Decision.Soft),
                     (5, PalindromeSoftCertifier.Decision.Hard), (6, PalindromeSoftCertifier.Decision.Soft) })
            Assert.Equal(verdict, PalindromeSoftCertifier.DecideAtN(three, n).Verdict);
    }

    [Fact]
    public void ATermWithCoefficientZero_ObstructsNothing()
    {
        var alone = new List<PauliTerm> { T("XXZ"), T("XZX", 0) };
        Assert.False(PalindromeSoftCertifier.CertifyHardByDiagonalCellValuation(alone));
        Assert.Equal(PalindromeSoftCertifier.Decision.Soft, PalindromeSoftCertifier.DecideAtN(alone, 4).Verdict);
        Assert.True(PalindromeSoftCertifier.CertifyHardByDiagonalCellValuation(H("XXZ", "XZX")));
    }

    [Fact]
    public void SiteSwapSymmetry_RejectsThe3BodyKiller_NonAdjacent2Body_AndAsymmetricHardPair()
    {
        // The 2-body gate rejects the 3-body killer XXX+XXY+YXX: reversal-symmetric, bit_b-MIXED, and
        // mask-bipartite, yet spectrally HARD at N=4,5. It is 3-body, so it must not be certified.
        Assert.False(PalindromeSoftCertifier.CertifyBySiteSwapSymmetry(H("XXX", "XXY", "YXX"), 4));
        Assert.False(PalindromeSoftCertifier.Certify(H("XXX", "XXY", "YXX"), 4).Certified);
        // It rejects {XIIX, XY, YX} as well: every term has exactly two non-identity letters, the set is
        // bit_b-MIXED, mask-bipartite, and reversal-symmetric, yet XIIX's two X's are 3 sites apart and the
        // set is spectrally HARD at N=5.
        Assert.False(PalindromeSoftCertifier.CertifyBySiteSwapSymmetry(H("XIIX", "XY", "YX"), 5));
        Assert.False(PalindromeSoftCertifier.Certify(H("XIIX", "XY", "YX"), 5).Certified);
        // The asymmetric pair XX+XY is bit_b-MIXED but not reversal-symmetric (XY reverses to absent YX)
        // and is spectrally hard -> not certified by the site-swap strategy either.
        Assert.False(PalindromeSoftCertifier.CertifyBySiteSwapSymmetry(H("XX", "XY"), 4));
        Assert.False(PalindromeSoftCertifier.Certify(H("XX", "XY"), 4).Certified);
    }

    [Fact]
    public void TryGetUniformFamilyMask_RecognizedBilinearsReturnTheirMask_UnknownLabelsReturnFalse()
    {
        // fam(XX) = {P1, P4} = 1 | 2 = 3 (both crossovers route a same-letter bilinear).
        Assert.True(TwoTermPalindromeRouting.TryGetUniformFamilyMask("XX", out int xx));
        Assert.Equal(3, xx);
        // fam(XZ) = {P4} = 2 (only the Y-router survives the X·Z mix).
        Assert.True(TwoTermPalindromeRouting.TryGetUniformFamilyMask("XZ", out int xz));
        Assert.Equal(2, xz);
        // fam(XY) = {} = 0, but XY is RECOGNIZED, so it returns true with an empty family.
        Assert.True(TwoTermPalindromeRouting.TryGetUniformFamilyMask("XY", out int xy));
        Assert.Equal(0, xy);
        // A non-bilinear single-letter-ish label and a 3-body template are not recognized: false, mask 0.
        Assert.False(TwoTermPalindromeRouting.TryGetUniformFamilyMask("XI", out int xi));
        Assert.Equal(0, xi);
        Assert.False(TwoTermPalindromeRouting.TryGetUniformFamilyMask("XZX", out int xzx));
        Assert.Equal(0, xzx);
    }

    [Fact]
    public void CertifyByRouting_CertifiesSharedUniformFamilyAndTwoTermEscapes()
    {
        // XX (fam {P1,P4}) + XZ (fam {P4}) share {P4}: one uniform Q palindromizes both -> certified.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("XX", "XZ")));
        // Multi-term uniform: XX,XZ,ZX all admit P4 (XX={P1,P4}, XZ=ZX={P4}); intersection {P4} -> certified.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("XX", "XZ", "ZX")));
        // YY (fam {P1,P4}) + YZ (fam {P1}) share {P1} -> certified.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("YY", "YZ")));
        // XY + ZZ: no shared uniform family, but it is a two-term alternating escape -> certified via Classify.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("XY", "ZZ")));
    }

    [Fact]
    public void CertifyByRouting_DeclinesNoSharedFamily_AllMother_AndKBodyLabels()
    {
        // XY (fam {}) + XZ (fam {P4}): no shared family AND not a two-term soft escape (spectrally hard).
        Assert.False(PalindromeSoftCertifier.CertifyByRouting(H("XY", "XZ")));
        // XX + YY is all-Mother: TRULY (canonical Π pairs the spectrum), not soft -> must decline.
        Assert.False(PalindromeSoftCertifier.CertifyByRouting(H("XX", "YY")));
        // A 3-body set has non-recognized labels: out of the 2-body scope (Stufe B) -> decline, no throw.
        Assert.False(PalindromeSoftCertifier.CertifyByRouting(H("XZX", "XZY", "YZX")));
    }

    [Fact]
    public void CertifyByRouting_SingleNonMotherBilinearIsInScope_SingleMotherIsExcluded()
    {
        // A single recognized non-Mother bilinear routes via its own uniform family: XZ alone -> {P4}.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("XZ")));
        // A single Mother bilinear is excluded by the all-Mother gate: ZZ alone is truly, not soft.
        Assert.False(PalindromeSoftCertifier.CertifyByRouting(H("ZZ")));
    }

    [Fact]
    public void CertifyByRouting_IsCoefficientIndependent()
    {
        // The routing strategy reads LABELS only: one uniform Q palindromizes any real linear combination.
        // XX (fam {P1,P4}) + XZ (fam {P4}) share {P4}; varying the coefficients does not change the verdict.
        var terms = new List<PauliTerm> { T("XX", new Complex(2, 0)), T("XZ", new Complex(-3, 0)) };
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(terms));
        Assert.Equal(Strategy.Routing, PalindromeSoftCertifier.Certify(terms, 4).Strategy);
    }

    [Fact]
    public void CertifyByRouting_CertifiesP1NarrowingMultiTerm()
    {
        // The existing routing positives all land on {P4}; this 3-term set narrows to the OTHER family bit.
        // YY={P1,P4} ∩ YZ={P1} ∩ ZY={P1} = {P1}: one uniform Q palindromizes all three -> certified.
        Assert.True(PalindromeSoftCertifier.CertifyByRouting(H("YY", "YZ", "ZY")));
        Assert.Equal(Strategy.Routing, PalindromeSoftCertifier.Certify(H("YY", "YZ", "ZY"), 4).Strategy);
    }

    [Fact]
    public void Certify_LabelsUniformRoutingAsRouting()
    {
        // XX+XZ: non-diagonal hidden-Q soft, missed by all four colourings, certified by Routing.
        Assert.Equal(Strategy.Routing, PalindromeSoftCertifier.Certify(H("XX", "XZ"), 4).Strategy);
        // The multi-term uniform case is also labelled Routing.
        Assert.Equal(Strategy.Routing, PalindromeSoftCertifier.Certify(H("XX", "XZ", "ZX"), 4).Strategy);
    }

    [Fact]
    public void CertifyByRoutingKBody_CertifiesRoutableKBodyWitnesses()
    {
        // XIX+XXY+YXX: a 3-body routed-soft set the 2-body table cannot reach; the derived per-term
        // k-site routing certifies it (it routes via the P4 pattern).
        Assert.True(PalindromeSoftCertifier.CertifyByRoutingKBody(H("XIX", "XXY", "YXX"), 4));
        // IYI+XZY+YZX: a routed-soft set of three-letter words, one of them a field on the middle site;
        // the same candidate Q routes every term (P4 ⊗ M2).
        Assert.True(PalindromeSoftCertifier.CertifyByRoutingKBody(H("IYI", "XZY", "YZX"), 4));
    }

    [Fact]
    public void CertifyByRoutingKBody_DeclinesZMiddlePerTerm_Hard_AndOverMaxBody()
    {
        // The Z-middle XZX+XZY+YZX fails the PER-TERM condition (each template's anticommutator alone is
        // nonzero), so the per-term Stufe B correctly declines it. It IS per-site routable, via the golden
        // window-summed router (Stufe B′, F116, docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md), and is
        // certified there: see CertifyByRoutingWindowSummed_CertifiesTheTwoZMiddleCases below.
        Assert.False(PalindromeSoftCertifier.CertifyByRoutingKBody(H("XZX", "XZY", "YZX"), 4));
        // XXX+XXY+YXX is spectrally HARD; no Q routes it, so the constructive certifier declines it.
        Assert.False(PalindromeSoftCertifier.CertifyByRoutingKBody(H("XXX", "XXY", "YXX"), 4));
        // The span gate declines any term wider than MaxBody (=5): a span-6 term makes the 4^k check large.
        Assert.False(PalindromeSoftCertifier.CertifyByRoutingKBody(H("XXXXXX", "XXY", "YXX"), 6));
    }

    [Fact]
    public void CertifyByRoutingWindowSummed_CertifiesTheTwoZMiddleCases()
    {
        // The 2 to 0 step (Stufe B′, F116): the golden period-4 router certifies both Z-middle sets under
        // the WINDOW-SUMMED anticommutator condition; the cancellation is cross-template inside one window,
        // which is exactly why every per-term strategy (incl. Stufe B, asserted above) fails on them.
        Assert.True(PalindromeSoftCertifier.CertifyByRoutingWindowSummed(H("XZX", "XZY", "YZX"), 4));
        Assert.True(PalindromeSoftCertifier.CertifyByRoutingWindowSummed(H("YZY", "XZY", "YZX"), 4));
        // The full chain labels them RoutingWindowSummed (LAST in the chain, so every pre-existing
        // certificate keeps its strategy label).
        Assert.Equal(Strategy.RoutingWindowSummed, PalindromeSoftCertifier.Certify(H("XZX", "XZY", "YZX"), 4).Strategy);
        Assert.Equal(Strategy.RoutingWindowSummed, PalindromeSoftCertifier.Certify(H("YZY", "XZY", "YZX"), 4).Strategy);
    }

    [Fact]
    public void CertifyByRoutingWindowSummed_DeclinesHardSets()
    {
        // The golden candidates must not falsely certify a known-hard set: a vanishing window-summed
        // anticommutator plus class-swap would PROVE the palindrome, so it cannot vanish on a hard set.
        // The frustrated 3-body XXX+XXY+YXX and the F87 windowed hard pair XYI+YIX are both declined.
        Assert.False(PalindromeSoftCertifier.CertifyByRoutingWindowSummed(H("XXX", "XXY", "YXX"), 4));
        Assert.False(PalindromeSoftCertifier.CertifyByRoutingWindowSummed(H("XYI", "YIX"), 4));
        Assert.False(PalindromeSoftCertifier.Certify(H("XXX", "XXY", "YXX"), 4).Certified);
    }

    [Fact]
    public void Certify_LabelsRoutableKBodyAsRoutingKBody()
    {
        // XIX+XXY+YXX falls through every earlier strategy (3-body, the 2-body table declines it) and is
        // caught by the derived k-body per-term routing -> labelled RoutingKBody.
        Assert.Equal(Strategy.RoutingKBody, PalindromeSoftCertifier.Certify(H("XIX", "XXY", "YXX"), 4).Strategy);
    }

    [Fact]
    public void Certify_NeverFalsePositive_AgainstTheSpectralVerdict()
    {
        // A certificate must imply not-hard. Check against the actual trichotomy at N=4.
        var chain = new ChainSystem(N: 4, J: 1.0, GammaZero: 0.05);
        var battery = new[]
        {
            H("XY", "YX"),          // pairing, soft
            H("XX", "YY"),          // truly
            H("XY", "YX", "XX"),    // mixed cell-ish; whatever it is, certificate must not lie
            H("XYI", "YIX"),        // hard
            H("XIY", "IXY"),        // hard
            H("XZ", "ZX"),          // all-odd-flip, soft (parity strategy)
            H("XZ", "ZX", "YZ", "ZY"),  // all-odd-flip but bit_b-MIXED, soft: the parity gate declines it, site-swap certifies it
            H("XX", "XY"),          // mixed Klein cell, hard (Bug 1 witness)
            new List<PauliTerm> { T("XY"), T("YX"), T("YZ") },  // pairing + odd-flip, hard (Bug 2 witness)
            new List<PauliTerm> { T("XY"), T("YX"), T("XZ"), T("ZX") },  // pairing + odd mix, hard on chain
            H("XZ", "ZXZ"),         // all-odd-flip but bit_b-MIXED ({1,0}) and hard (Bug 3 witness): the
                                    // parity strategy needs the bit_b-homogeneity gate or it false-positives
            H("XX", "XY", "YX"),    // bit_b-MIXED, mask-bipartite, reversal-symmetric, soft (site-swap strategy)
            H("YY", "XY", "YX"),    // same shape, soft (site-swap strategy)
            H("XY", "YX", "XZ", "ZX"),  // bit_b-homogeneous but non-mask-bipartite on the chain: hard, declined
            H("XXX", "XXY", "YXX"), // 3-body killer: reversal-symmetric, mask-bipartite, yet spectrally hard
            H("XIIX", "XY", "YX"),  // non-adjacent 2-body killer: every term 2 non-I letters but XIIX spans 4 sites; hard
            H("XX", "XYI", "IYX"),  // padded: XYI and IYX each miss a bond at one end of the chain; hard
            H("XX", "XZ"),          // hidden-Q routing: non-bipartite-soft, certified by Routing (shared {P4})
            H("XX", "XZ", "ZX"),    // multi-term uniform routing-soft (intersection {P4})
            H("YY", "YZ", "ZY"),    // multi-term uniform routing-soft narrowing to the OTHER bit (intersection {P1})
            H("XY", "XZ"),          // routing-declined: no shared family, not a two-term escape, spectrally hard
            H("XIX", "XXY", "YXX"), // k-body routing-soft (Stufe B): certified by RoutingKBody (the P4 pattern)
            H("XZX", "XZY", "YZX"), // the Z-middle golden case: soft, per-term declines it, certified by RoutingWindowSummed (Stufe B′, F116)
            H("YZY", "XZY", "YZX"), // the X↔Y golden sibling: soft, certified by RoutingWindowSummed (the mirror candidate)
            H("XXX", "XXY", "YXX"), // 3-body hard: no Q routes it -> RoutingKBody AND RoutingWindowSummed decline it (must not lie)
        };
        foreach (var terms in battery)
        {
            var cert = PalindromeSoftCertifier.Certify(terms, 4);
            if (cert.Certified)
            {
                var spectral = PauliPairTrichotomy.Classify(chain, terms, dephaseLetter: PauliLetter.Z);
                Assert.NotEqual(TrichotomyClass.Hard, spectral);   // certified => not hard
            }
        }
    }

    [Fact]
    public void Certify_CoversEverySoftPairOfTwoLetterTerms_AndNotEverySoftSum()
    {
        var chain = new ChainSystem(N: 3, J: 1.0, GammaZero: 0.05);
        TrichotomyClass Spectral(List<PauliTerm> terms) =>
            PauliPairTrichotomy.Classify(chain, terms, dephaseLetter: PauliLetter.Z);

        string[] words = { "XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY", "ZZ" };
        var certified = new List<string>();
        for (int i = 0; i < words.Length; i++)
            for (int j = i + 1; j < words.Length; j++)
            {
                var pair = H(words[i], words[j]);
                bool byRule = PalindromeSoftCertifier.Certify(pair, chain.N).Certified;
                Assert.True(byRule == (Spectral(pair) != TrichotomyClass.Hard), $"{words[i]}+{words[j]}");
                if (byRule) certified.Add(words[i] + "+" + words[j]);
            }
        Assert.Equal(22, certified.Count);   // 3 truly, 19 soft

        // On two sites every one of the 36 pairs, and ten are not certified.
        var declined = (from i in Enumerable.Range(0, words.Length) from j in Enumerable.Range(i + 1, words.Length - i - 1)
                        let pair = H(words[i], words[j])
                        where PalindromeSoftCertifier.ComplementConnectionAtN(pair, 2).Palindrome
                              && !PalindromeSoftCertifier.Certify(pair, 2).Certified
                        select words[i] + "+" + words[j]).ToList();
        Assert.Equal(10, declined.Count);
        Assert.Contains("XX+XY", declined);
        Assert.All(from a in words from b in words select H(a, b),
            pair => Assert.True(PalindromeSoftCertifier.ComplementConnectionAtN(pair, 2).Palindrome));

        // The gap: XX+XZ+YY+YZ is unchanged under X ↔ Y, so (X−Y)^⊗N commutes with it and reverses
        // every Z; it is soft, and no strategy of the certifier looks for that operator.
        var sum = H("XX", "XZ", "YY", "YZ");
        Assert.Equal(TrichotomyClass.Soft, Spectral(sum));
        Assert.False(PalindromeSoftCertifier.Certify(sum, chain.N).Certified);
    }

    [Fact]
    public void Certify_ScalesToLargeN_WithNoLiouvillian()
    {
        // Pure pairing certified at N=40 (excitation strategy is N-independent; no 2^40 matrix).
        var cert = PalindromeSoftCertifier.Certify(H("XY", "YX"), 40);
        Assert.True(cert.Certified);
        Assert.Equal(Strategy.ExcitationPairing, cert.Strategy);
    }
}
