using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Diagnostics.F87;
using Xunit;
using Verdict = RCPsiSquared.Diagnostics.F87.PalindromeMaskClassifier.Verdict;

namespace RCPsiSquared.Diagnostics.Tests.F87;

/// <summary>The Liouvillian-free <see cref="PalindromeMaskClassifier"/> gives the correct soft/hard
/// verdict for bit_b-homogeneous hopping Hamiltonians (matching the trichotomy at N = 4, and the exact count on
/// every one or two flipping words of up to three letters), flags the out-of-scope cases (mixed Klein cell, a
/// pure diagonal alone or beside a hopping word), and reads chains and words of any length.</summary>
public class PalindromeMaskClassifierTests
{
    private static PauliTerm T(string label) => new(PauliLabel.Parse(label), Complex.One);
    private static PauliTerm T(string label, Complex c) => new(PauliLabel.Parse(label), c);
    private static List<PauliTerm> H(params string[] labels) => labels.Select(l => T(l)).ToList();

    [Fact]
    public void Classify_MatchesTrichotomy_OnBitBHomogeneousHopping()
    {
        var chain = new ChainSystem(N: 4, J: 1.0, GammaZero: 0.05);
        var inScope = new[]
        {
            H("XX", "YY"),          // XY model: truly -> not hard
            H("XY", "YX"),          // soft
            H("XZ", "ZX"),          // soft
            H("XXI", "YYI"),        // truly -> not hard
            H("XYI", "YIX"),        // hard
            H("XIY", "IXY"),        // hard
            H("XYI", "YIX", "IXY"), // hard, three bit_b-homogeneous terms
            H("XXI", "XIX"),        // bit_b = 0 with an odd mask relation: X^N colours it, not hard
        };
        foreach (var terms in inScope)
        {
            var spectral = PauliPairTrichotomy.Classify(chain, terms, dephaseLetter: PauliLetter.Z);
            var expected = spectral == TrichotomyClass.Hard ? Verdict.Hard : Verdict.Soft;
            Assert.Equal(expected, PalindromeMaskClassifier.Classify(terms, 4));
        }
    }

    [Fact]
    public void Classify_ReturnsOutOfScope_ForMixedCellOrPureDiagonal()
    {
        Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(H("ZI"), 4));              // pure diagonal
        Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(H("XX", "YY", "XY"), 4));  // mixed cell
        Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(H("XX", "XZ"), 4));        // mixed cell
    }

    [Theory]
    [InlineData("XXZ", "ZZZ")]
    [InlineData("XXZ", "IIZ")]
    [InlineData("XY", "IZ")]
    [InlineData("XZ", "IZ")]
    public void APureZWordBesideAHoppingOne_IsOutOfScope(string hop, string diagonal)
    {
        // One parity of #(Y+Z), odd, and masks with no odd relation: the hopping word alone pairs. The Z word puts
        // entries on the diagonal of H, which no diagonal K reverses, and the sum does not pair.
        foreach (int n in new[] { 3, 4, 5 })
        {
            var sum = H(hop, diagonal);
            Assert.True(PalindromeMaskClassifier.MaskSetIsBipartite(PalindromeMaskClassifier.FlipMasks(sum, n)));
            Assert.False(PalindromeSoftCertifier.ComplementConnectionAtN(sum, n).Palindrome);
            Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(sum, n));
            Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(H(hop), n));
        }
    }

    [Fact]
    public void ForOneOrTwoFlippingWords_OnTheChain_TheVerdictIsExact()
    {
        // Every word of one to three letters with #(Y+Z) odd and a flip, alone and in pairs at three weights,
        // against the two kernels of L counted exactly.
        var words = new List<string>();
        for (int k = 1; k <= 3; k++)
            for (int code = 0; code < 1 << (2 * k); code++)
            {
                var letters = Enumerable.Range(0, k).Select(p => "IXYZ"[(code >> (2 * p)) & 3]).ToArray();
                if (letters.Count(c => c is 'Y' or 'Z') % 2 == 1 && letters.Any(c => c is 'X' or 'Y'))
                    words.Add(new string(letters));
            }
        Assert.Equal(35, words.Count);
        int soft = 0, hard = 0;
        for (int a = 0; a < words.Count; a++)
            for (int b = a; b < words.Count; b++)
                foreach (double weight in a == b ? new[] { 1.0 } : new[] { 1.0, -1.0, 0.3 })
                {
                    var sum = a == b ? H(words[a]) : new List<PauliTerm> { T(words[a]), T(words[b], weight) };
                    foreach (int n in new[] { 3, 4, 5 })
                    {
                        bool pairs = PalindromeSoftCertifier.ComplementConnectionAtN(sum, n).Palindrome;
                        Assert.True((pairs ? Verdict.Soft : Verdict.Hard) == PalindromeMaskClassifier.Classify(sum, n),
                            $"{words[a]} + {weight}·{words[b]} at n = {n}: pairs = {pairs}");
                        if (pairs) soft++; else hard++;
                    }
                }
        Assert.True(soft > 1000 && hard > 1000, $"{soft} soft, {hard} hard");
    }

    [Fact]
    public void WhereWordsCancelOnOneMask_HardCanMiss()
    {
        // Each of the two masks carries two words whose hops cancel and whose pairings add, so H joins only
        // bitstrings whose number of ones differs by two, and ⌊n/2⌋ mod 2 colours them. The masks show a triangle.
        var pairing = H("XY", "YX", "XIY", "YIX");
        Assert.Equal(Verdict.Hard, PalindromeMaskClassifier.Classify(pairing, 4));
        Assert.True(PalindromeSoftCertifier.ComplementConnectionAtN(pairing, 4).Palindrome);
        Assert.Equal(PalindromeSoftCertifier.SoftStrategy.ExcitationPairing,
            PalindromeSoftCertifier.Certify(pairing, 4).Strategy);
    }

    [Fact]
    public void TheVerdict_StopsChangingAt2kMinus1Sites()
    {
        // All sets of one to three masks of four letters. The classifier places them on seven sites at most; here
        // each stands on the whole chain, and from seven sites on the set is soft exactly when 1 + x divides every
        // mask equally often.
        static string Word(int mask) => new(Enumerable.Range(0, 4).Select(p =>
            ((mask >> p) & 1) == 0 ? 'I' : (mask & ((1 << p) - 1)) == 0 ? 'Y' : 'X').ToArray());
        int sets = 0, changedBefore = 0;
        for (int a = 1; a < 16; a++)
            for (int b = a; b < 16; b++)
                for (int c = b; c < 16; c++)
                {
                    var masks = new[] { a, b, c }.Distinct().ToArray();
                    var sum = H(masks.Select(Word).ToArray());
                    bool level = masks.Select(m => WindowedObstructionScan.ValuationAtOnePlusX((ulong)m)).Distinct().Count() == 1;
                    for (int n = 4; n <= 12; n++)
                    {
                        var whole = masks.SelectMany(m => Enumerable.Range(0, n - 3).Select(w => (BigInteger)m << w)).ToHashSet();
                        bool bipartite = PalindromeMaskClassifier.MaskSetIsBipartite(whole);
                        Assert.Equal(bipartite ? Verdict.Soft : Verdict.Hard, PalindromeMaskClassifier.Classify(sum, n));
                        if (n >= 7) Assert.Equal(level, bipartite);
                        else if (level != bipartite) changedBefore++;
                    }
                    sets++;
                }
        Assert.Equal(680, sets);
        Assert.True(changedBefore > 0, "no set changes its verdict below seven sites, so the bound was not tested");
    }

    [Fact]
    public void ChainsAndWordsOver64Sites_KeepEveryBit()
    {
        foreach (int n in new[] { 40, 64, 65, 200 })
        {
            Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(H("XZ"), n));
            Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(H("XY", "YX"), n));
            Assert.Equal(Verdict.Hard, PalindromeMaskClassifier.Classify(H("XYI", "YIX"), n));
        }
        // X on site 0 and Y on site 64: the 64 bonds between them add up to the same flip, 65 masks in all.
        Assert.Equal(Verdict.Hard, PalindromeMaskClassifier.Classify(H("X" + new string('I', 63) + "Y", "XY"), 65));
        // 1 + x divides 1 + x + x⁶⁴ + x⁶⁶ once, as it does 1 + x.
        Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(H("XX" + new string('I', 62) + "XIY", "XY"), 67));
    }

    [Fact]
    public void OnlyWordsThatStandInH_Count()
    {
        Assert.Equal(Verdict.Hard, PalindromeMaskClassifier.Classify(H("XXZ", "XZX"), 4));
        Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(new List<PauliTerm> { T("XXZ"), T("XZX", 0) }, 4));
        Assert.Equal(Verdict.Hard, PalindromeMaskClassifier.Classify(H("XY", "XZX"), 3));
        Assert.Equal(Verdict.Soft, PalindromeMaskClassifier.Classify(H("XY", "XZX", "XXX"), 2));     // only XY fits
        Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(H("XXZ"), 2));     // H = 0
        Assert.Equal(Verdict.OutOfScope, PalindromeMaskClassifier.Classify(
            new List<PauliTerm> { T("XY"), T("YX", Complex.ImaginaryOne) }, 4));              // H not Hermitian
        foreach (double c in new[] { double.NaN, double.PositiveInfinity })
            Assert.Throws<ArgumentException>(() => PalindromeMaskClassifier.Classify(
                new List<PauliTerm> { T("XXZ", c), T("XZX") }, 4));
    }
}
