using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Diagnostics.F87;
using Xunit;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>Witnesses for the soft-certifier's structural ceiling (PROOF_F103 §7.12), now CLOSED at zero
/// (the 6 → 4 → 2 → 0 arc). The colouring strategies are all 2-colourings of the basis-state graph, so
/// they reach only SOFT cases whose graph is bipartite. XX+XZ is soft yet its basis-state graph is
/// NON-bipartite, so no colouring can express it; but the non-diagonal routing CERTIFIES it (the shared
/// uniform family {P4}). The derived k-body per-term routing (Stufe B) then reaches the routable k-body
/// cases; the two I-heavy cases IXI+IIY+YII, IYI+IIX+XII are LOCAL (certified by the SingleSiteField
/// strategy, a sum of single-site transverse fields, the 4 to 2 step); and the last 2 Z-middle cases
/// XZX+XZY+YZX, YZY+XZY+YZX, once read as "palindromized only by a non-local Π", route after all via the
/// golden period-4 router under the WINDOW-SUMMED anticommutator condition (Stufe B′, certified by
/// RoutingWindowSummed; docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md + F116, the 2 to 0 step). These tests
/// pin each step down with the spectral authority, and also pin that XY+YX+XZ+ZX is HARD on the chain.</summary>
public class PalindromeSoftCertifierCeilingTests
{
    private static PauliTerm T(string label) => new(PauliLabel.Parse(label), Complex.One);
    private static List<PauliTerm> H(params string[] labels) => labels.Select(l => T(l)).ToList();

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    public void NonBipartiteSoft_XXxz_IsCertifiedByRouting(int n)
    {
        // XX+XZ is soft by the spectral authority, yet its basis-state graph is non-bipartite, so no chiral
        // K = diag(±1) exists and no colouring can certify it. The hidden-Q routing reaches it anyway
        // (the shared uniform family {P4}): the ceiling has receded, this is now certified, not the wall.
        var terms = H("XX", "XZ");
        var chain = new ChainSystem(n, 1.0, 0.05);
        var bc = BipartiteChirality.Classify(chain, terms);
        Assert.Equal(TrichotomyClass.Soft, bc.ActualClass);   // genuinely soft
        Assert.False(bc.IsBipartite);                         // non-bipartite basis-state graph
        // The non-diagonal routing certifies it; the colourings could not (and the certifier never lies).
        var cert = PalindromeSoftCertifier.Certify(terms, n);
        Assert.True(cert.Certified);
        Assert.Equal(PalindromeSoftCertifier.SoftStrategy.Routing, cert.Strategy);
    }

    public static IEnumerable<object[]> LocalViaGoldenWindowRouting() => new[]
    {
        new object[] { new[] { "XZX", "XZY", "YZX" } },
        new object[] { new[] { "YZY", "XZY", "YZX" } },
    };

    [Theory]
    [MemberData(nameof(LocalViaGoldenWindowRouting))]
    public void KBodyRoutedSoft_TheTwoZMiddleCases_AreSoftAndCertifiedByWindowSummedRouting(string[] labels)
    {
        // The 2 Z-middle 3-body cases: soft by the spectral authority AND certified by the golden period-4
        // router under the WINDOW-SUMMED anticommutator condition (Stufe B′, F116). The old verdict "admits
        // no per-site product Q (palindromized only by a non-local Π)" is overturned by
        // docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md: the per-site router exists, it just cancels the
        // templates CROSS-TEMPLATE inside one window, which the per-term lens cannot see. The ceiling
        // closes 6 → 4 → 2 → 0. (The formerly-counted XIX+XIY+YIX, YIY+XIY+YIX and the two I-heavy
        // IXI+IIY+YII, IYI+IIX+XII are LOCAL too: see the I-heavy theory below, KBodyPalindromeRoutingTests,
        // and experiments/mirror/CEILING_FOUR_NONLOCAL_CASES.md.) Checked at N=4 and N=5.
        var terms = H(labels);
        foreach (var n in new[] { 4, 5 })
        {
            var chain = new ChainSystem(n, 1.0, 0.05);
            Assert.Equal(TrichotomyClass.Soft, PauliPairTrichotomy.Classify(chain, terms));
            var cert = PalindromeSoftCertifier.Certify(terms, n);
            Assert.True(cert.Certified);
            Assert.Equal(PalindromeSoftCertifier.SoftStrategy.RoutingWindowSummed, cert.Strategy);
        }
    }

    [Theory]
    [InlineData(4)]
    [InlineData(1000)]
    [InlineData(1_000_000)]
    public void Certify_ZMiddle_IsRoutingWindowSummed_AtAnyN_TheGoldenRouterIsNFree(int n)
    {
        // Same N-freedom as the SingleSiteField million-site test: the window-summed check is a 4^k
        // object (k = 3: one 64 × 64 anticommutator per window offset), and n enters only the span gate
        // k ≤ n. The window lemma gives the palindrome at EVERY N ≥ 3 by additivity
        // (PROOF_CEILING_GOLDEN_ROUTER.md §2/§3), so the golden certificate for a million-site chain
        // costs the same few milliseconds as for four sites; the verdict and the strategy never change.
        foreach (var labels in new[] { new[] { "XZX", "XZY", "YZX" }, new[] { "YZY", "XZY", "YZX" } })
        {
            var cert = PalindromeSoftCertifier.Certify(H(labels), n);
            Assert.True(cert.Certified);
            Assert.Equal(PalindromeSoftCertifier.SoftStrategy.RoutingWindowSummed, cert.Strategy);
        }
    }

    public static IEnumerable<object[]> IHeavyLocal() => new[]
    {
        new object[] { new[] { "IXI", "IIY", "YII" } },
        new object[] { new[] { "IYI", "IIX", "XII" } },
    };

    [Theory]
    [MemberData(nameof(IHeavyLocal))]
    public void IHeavy_NowCertifiedLocal_BySingleSiteField(string[] labels)
    {
        // The 4 to 2 correction: the I-heavy are sums of single-site transverse fields, certified LOCAL by
        // the SingleSiteField strategy (the constructive per-site crossover product). They left the ceiling.
        var terms = H(labels);
        foreach (var n in new[] { 4, 5 })
        {
            var chain = new ChainSystem(n, 1.0, 0.05);
            Assert.Equal(TrichotomyClass.Soft, PauliPairTrichotomy.Classify(chain, terms));
            var cert = PalindromeSoftCertifier.Certify(terms, n);
            Assert.True(cert.Certified);
            Assert.Equal(PalindromeSoftCertifier.SoftStrategy.SingleSiteField, cert.Strategy);
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    public void PairPlusOddMix_IsHardOnTheChain(int n)
    {
        // XY+YX+XZ+ZX is soft only off-chain (e.g. a triangle); on the chain it is HARD. NotCertified here
        // is correct because it is hard, not because of the ceiling. (Corrects an earlier example.)
        var terms = H("XY", "YX", "XZ", "ZX");
        var chain = new ChainSystem(n, 1.0, 0.05);
        Assert.Equal(TrichotomyClass.Hard, PauliPairTrichotomy.Classify(chain, terms));
        Assert.False(PalindromeSoftCertifier.Certify(terms, n).Certified);
    }
}
