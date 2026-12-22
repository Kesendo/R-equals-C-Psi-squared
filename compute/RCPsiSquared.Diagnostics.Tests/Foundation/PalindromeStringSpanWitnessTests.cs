using System.Numerics;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.Foundation;
using D = RCPsiSquared.Diagnostics.Foundation.PalindromeStringSpanWitness.Decision;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>From-below pins for <see cref="PalindromeStringSpanWitness"/>, F158's string route
/// (proof <c>docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md</c>, second corollary to Lemma 1 and
/// section (f5)).
///
/// <para>The first test and the one on topologies judge the two upper counts and the verdict against
/// <see cref="PalindromeTwoEndCountWitness"/>, which ranks the Liouvillian itself and never forms a span,
/// so each meeting is two constructions agreeing; the first test's first seven rows are that witness's
/// own test rows. The decision each row takes is derived, not
/// read off: a Heisenberg bond forces one colour per component, which the fields must accept; the
/// Z-field row's word is Tr(H Z_0) = 2^3 · 3 at fields 3; a global pi rotation about an axis
/// orthogonal to a jump's letter fixes the Heisenberg chain and flips the jump, so every one-jump
/// word vanishes on the XYZ row and the far bound 0 decides; on (.X., X.X) H^1 A has no X_1 to pick up
/// and H^2 A picks up 2 · (10 · 3) from each bond, 120, times 2^3.</para>
///
/// <para>The two rows the lifted kernels decide come out of a scan of all 4032 N = 3 chain rows of this
/// family (numpy ranks of the integer ad matrices and fw.odd_word_obstruction, 2026-09-30, and an
/// independent review scan): twelve rows carry no colouring, fire no one-jump word up to H^4 and have a
/// far bound not below the near lower bound, so without the lifted kernels only the ranks decide. Six
/// are broken at (2, 1), such as (.X., YZY),
/// where the dense witness's characteristic polynomial separates the two sides at a point, a proof over
/// Q(i); six pair at (1, 1), such as (.X., Y.Z), where the polynomial identity holds at the sampled
/// points. These rows carry fields of EQUAL magnitude, which the colouring page's census (distinct
/// magnitudes) did not cover. The review scan took exact rational ranks and found the same twelve;
/// on the broken six no one-jump word fires up to H^12 either, nor a three-jump word up to power 4,
/// so on them no word decides at any budget tried; the lifted kernels decide all twelve, every row of
/// the family being decided by an exact reading (No_Row_Of_The_Three_Site_Chain_Family_Is_Left_To_The_Ranks).</para>
///
/// <para>One property of the bounds is stated rather than gated: keeping the smaller nullity over TWO primes.
/// On every row of these families tried here the two primes agree, none was found whose commutator
/// reduces badly at one prime, and a witness reading its nullities at the first prime alone passes
/// these tests, as MirrorWorld's CollisionGap
/// records for its own second prime. The order of the readings changes whether a row reads as pairing
/// only where both primes read a bound too large; the Hamiltonian's coefficients are fixed (bonds 10,
/// fields 3), so no such row can be built by choosing them, and the order is held on the bounds as the
/// decision receives them (The_Exact_Readings_Come_Before_The_Ranks), where it also names which exact
/// reading decides where two apply. Lemma 3's place in the count, the element at a bound
/// above 1 and a far vector's square at the near end decide also where a lift falls short of its kernel
/// on bounds the primes read right, the element on a row of these families at a lift budget of one prime
/// (A_Row_One_Lift_Prime_Leaves_Short_Is_Counted_At_Two).</para></summary>
public class PalindromeStringSpanWitnessTests
{
    [Theory]
    [InlineData("ZZZ", "...", 4, 4, D.PalindromeByColour)]
    [InlineData("ZZZ", "Z..", 4, 0, D.BrokenByWord)]
    [InlineData("ZZZ", "X.X", 1, 1, D.PalindromeByColour)]
    [InlineData("XZZ", "..Y", 1, 1, D.PalindromeByColour)]
    [InlineData("Z.Z", "X.X", 1, 1, D.PalindromeByColour)]
    [InlineData("XYZ", "...", 1, 0, D.BrokenByCount)]
    [InlineData(".X.", "X.X", 6, 2, D.BrokenByWord)]
    [InlineData(".X.", "YZY", 2, 1, D.BrokenByCount)]
    [InlineData(".X.", "Y.Z", 1, 1, D.PalindromeByElement)]
    public void The_String_Route_Meets_The_Dense_Witness(string deph, string field, int near, int far, D decision)
    {
        var r = new PalindromeStringSpanWitness(3, deph, field).Read();
        var dense = new PalindromeTwoEndCountWitness(3, deph, field).Read();
        Assert.Equal((dense.NearCount, dense.FarCount), (r.NearUpper, r.FarUpper));
        Assert.Equal((near, far), (r.NearUpper, r.FarUpper));
        Assert.Equal(decision, r.Verdict);
        Assert.Equal(dense.PolynomialSaysPalindrome, PalindromeStringSpanWitness.IsPalindrome(r.Verdict));
        Assert.InRange(r.NearLower, 1, r.NearUpper);
        Assert.InRange(r.FarLower, 0, r.FarUpper);
        if (r.FarLower > 0) Assert.Equal(r.NearLower, r.FarLower);
    }

    [Fact]
    public void The_Word_Traces_Are_The_Derived_Integers()
    {
        var z = new PalindromeStringSpanWitness(3, "ZZZ", "Z..").Read();
        Assert.Equal("H^1·ZII", z.Word);
        Assert.Equal(new GaussianInteger(24, 0), z.WordTrace);
        var x = new PalindromeStringSpanWitness(3, ".X.", "X.X").Read();
        Assert.Equal("H^2·IXI", x.Word);
        Assert.Equal(new GaussianInteger(960, 0), x.WordTrace);
        Assert.Null(new PalindromeStringSpanWitness(3, "XYZ", "...").Read().Word);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(6)]
    [InlineData(8)]
    [InlineData(10)]
    public void The_Canonical_Chain_Holds_N_Plus_One_At_Both_Ends_Past_The_Dense_Guard(int n)
    {
        var r = new PalindromeStringSpanWitness(n).Read();
        int expected = PalindromeTwoEndCountClaim.CanonicalChainCount(n);
        Assert.Equal((expected, expected), (r.NearUpper, r.FarUpper));
        Assert.Equal(1 << n, r.DarkStrings);
        Assert.Equal(1 << n, r.LitStrings);
        Assert.Equal(new[] { new string('X', n), new string('Y', n) }, r.Colourings.OrderBy(s => s));
        Assert.Equal(D.PalindromeByColour, r.Verdict);
    }

    [Theory]
    [InlineData("ring")]
    [InlineData("complete")]
    public void Topology_Is_Carried_And_Meets_The_Dense_Witness(string topology)
    {
        foreach (var (deph, field) in new[] { ("ZZZZ", "...."), ("ZZZZ", "X..."), (".X.Z", "Y.Y.") })
        {
            var r = new PalindromeStringSpanWitness(4, deph, field, topology).Read();
            var dense = new PalindromeTwoEndCountWitness(4, deph, field, topology).Read();
            Assert.Equal((dense.NearCount, dense.FarCount), (r.NearUpper, r.FarUpper));
            Assert.Equal(dense.PolynomialSaysPalindrome, PalindromeStringSpanWitness.IsPalindrome(r.Verdict));
        }
    }

    // The two rank rows, decided once the kernels are lifted: on (.X., YZY) two exactly checked near
    // vectors stand against a far bound of 1; on (.X., Y.Z) the far end's one vector is the element
    // PREDICTED by the row's symmetry, the mirror 0 <-> 2 composed with the pi rotation about (0,1,1)
    // (which carries the field Y on site 0 to Z on site 2 and fixes every Heisenberg bond), that is
    // (II - XX + YZ + ZY)/2 on sites 0, 2, times the lit circle colour Y + Z on site 1, the rotation's axis
    // (the eight strings below are twice that operator).
    [Fact]
    public void Lifting_Decides_The_Rank_Rows_And_Finds_The_Symmetry_Element()
    {
        var broken = new PalindromeStringSpanWitness(3, ".X.", "YZY").Read();
        Assert.Equal((2, 1), (broken.NearLifted, broken.FarLifted));
        Assert.Equal(D.BrokenByRank, new PalindromeStringSpanWitness(3, ".X.", "YZY", liftKernels: false).Read().Verdict);

        var pairs = new PalindromeStringSpanWitness(3, ".X.", "Y.Z").Read();
        Assert.Equal(D.PalindromeByRank, new PalindromeStringSpanWitness(3, ".X.", "Y.Z", liftKernels: false).Read().Verdict);
        var predicted = new[] { "+1 IYI", "+1 IZI", "-1 XYX", "-1 XZX", "+1 YYZ", "+1 YZZ", "+1 ZYY", "+1 ZZY" };
        var flipped = predicted.Select(t => (t[0] == '+' ? "-" : "+") + t[1..]).ToArray();
        var got = pairs.FarElement!.Split(' ').Chunk(2).Select(c => $"{c[0]} {c[1]}").ToArray();
        Assert.True(got.SequenceEqual(predicted) || got.SequenceEqual(flipped), pairs.FarElement);
        var node = new PalindromeStringSpanWitness(3, ".X.", "Y.Z").Children.ElementAt(3).Summary;
        Assert.Contains("PalindromeByElement: a lifted far vector squares to a nonzero multiple of 1", node, StringComparison.Ordinal);
    }

    // Every row of the N = 3 chain family at each bond set (a dephasing letter or none per site, at least
    // one, and a field letter or none per site: 63 x 64 rows) is decided by an exact reading. The tally at
    // XYZ is the one MirrorWorld's EndCountTests pins for the same family
    // (No_Row_Of_The_Three_Site_Family_Is_Left_To_The_Ranks), a route that shares no code with this one, its lift
    // the same algorithm written twice.
    [Theory]
    [InlineData("XYZ", 603, 6, 0, 252, 3171)]
    [InlineData("XY", 603, 24, 2, 302, 3101)]
    [InlineData("ZZ", 1323, 0, 62, 208, 2439)]
    public void No_Row_Of_The_Three_Site_Chain_Family_Is_Left_To_The_Ranks(string bonds, int colour, int element,
                                                                          int count, int brokenByCount, int word)
    {
        const string letters = ".XYZ";
        string Pattern(int code) => new(Enumerable.Range(0, 3).Select(l => letters[(code >> (2 * l)) & 3]).ToArray());
        var verdicts = Enumerable.Range(1, 63).AsParallel().AsOrdered()
            .SelectMany(dc => Enumerable.Range(0, 64).Select(fc =>
                new PalindromeStringSpanWitness(3, Pattern(dc), Pattern(fc), bonds: bonds).Read().Verdict))
            .ToList();
        Assert.Equal(4032, verdicts.Count);
        Assert.All(verdicts, v => Assert.True(PalindromeStringSpanWitness.IsExact(v), v.ToString()));
        Assert.Equal(colour, verdicts.Count(v => v == D.PalindromeByColour));
        Assert.Equal(element, verdicts.Count(v => v == D.PalindromeByElement));
        Assert.Equal(count, verdicts.Count(v => v == D.PalindromeByCount));
        Assert.Equal(brokenByCount, verdicts.Count(v => v == D.BrokenByCount));
        Assert.Equal(word, verdicts.Count(v => v == D.BrokenByWord));
    }

    // A row the count decides, at ZZ bonds: no colouring, and the far end's lower bound with the lifted vectors
    // meets the near end's upper bound of two, the near end's lifted bound being two as well.
    [Fact]
    public void A_ZZ_Row_Pairs_By_The_Lifted_Count()
    {
        var r = new PalindromeStringSpanWitness(3, "X..", "YXZ", bonds: "ZZ").Read();
        Assert.Equal((2, 2), (r.NearUpper, r.FarUpper));
        Assert.Equal((2, 0), (r.NearLower, r.FarLower));
        Assert.Equal((2, 2), (r.NearLifted, r.FarLifted));
        Assert.Equal(D.PalindromeByCount, r.Verdict);
    }

    // A row of this witness's families that is left to the ranks: no colouring, no word up to H^4 and no single-string count
    // decides it, and its spans hold 2048 strings, past what the lift takes, so nothing is lifted and the
    // node on the lifted kernels says so. MirrorWorld's EndCount reads this row exactly by its grammar's
    // element (PalindromeByGrammar), a step this witness does not take.
    [Fact]
    public void A_Row_Past_The_Lift_Is_Left_To_The_Ranks()
    {
        var w = new PalindromeStringSpanWitness(6, "X.....", "YXZ...", bonds: "ZZ");
        var r = w.Read();
        Assert.Equal((2048, 2048), (r.DarkStrings, r.LitStrings));
        Assert.Equal((40, 40), (r.NearUpper, r.FarUpper));
        Assert.Equal((16, 0), (r.NearLower, r.FarLower));
        Assert.Null(r.Word);
        Assert.Equal(D.PalindromeByRank, r.Verdict);
        Assert.Contains("Not lifted on this row: its spans hold 2048 strings", w.Children.ElementAt(4).Summary,
            StringComparison.Ordinal);
    }

    // A row one lift prime leaves short: at ZZ bonds on five sites one of the far end's sixteen kernel vectors
    // carries rationals past the bound one prime reconstructs (a denominator of 91,000 against 22,341), so one
    // prime returns other fractions and the vector they make fails the exact check. At a lift budget of one prime
    // the far end keeps fifteen against the near end's upper bound of sixteen, the count does not decide, and a kept vector
    // squaring to a nonzero multiple of 1 does: W = 3·YZIII + 10·ZIIII anticommutes with the jump X on site 0,
    // commutes with H (of the terms of H, W's term YZIII anticommutes only with the bond ZZIII and its term ZIIII
    // only with the field YIIII, the two commutators, W's term first, 60i·XIIII and −60i·XIIII) and squares to
    // 109, its two terms anticommuting. With a second prime the sixteenth vector lifts and the count decides, the
    // reading the default budget gives, which prints no far element: one is printed only where the element decides,
    // or where the smaller upper bound is 1 and one far vector is kept.
    [Fact]
    public void A_Row_One_Lift_Prime_Leaves_Short_Is_Counted_At_Two()
    {
        var one = new PalindromeStringSpanWitness(5, "X....", "YZXYX", bonds: "ZZ", liftPrimes: 1);
        var r1 = one.Read();
        Assert.Equal((512, 512), (r1.DarkStrings, r1.LitStrings));
        Assert.Equal((16, 16), (r1.NearUpper, r1.FarUpper));
        Assert.Equal((16, 15), (r1.NearLifted, r1.FarLifted));
        Assert.Equal(D.PalindromeByElement, r1.Verdict);
        Assert.True(r1.FarCertifies);
        Assert.Equal("+3 YZIII +10 ZIIII", r1.FarElement);
        string node = one.Children.ElementAt(4).Summary;
        Assert.Contains("at the first prime alone", node, StringComparison.Ordinal);
        Assert.Contains("A far vector that certifies is +3 YZIII +10 ZIIII.", node, StringComparison.Ordinal);

        var two = new PalindromeStringSpanWitness(5, "X....", "YZXYX", bonds: "ZZ", liftPrimes: 2).Read();
        Assert.Equal((16, 16), (two.NearLifted, two.FarLifted));
        Assert.Equal(D.PalindromeByCount, two.Verdict);

        var all = new PalindromeStringSpanWitness(5, "X....", "YZXYX", bonds: "ZZ");
        var r = all.Read();
        Assert.Equal((16, 16), (r.NearLifted, r.FarLifted));
        Assert.Equal(D.PalindromeByCount, r.Verdict);
        Assert.True(r.FarCertifies);
        Assert.Null(r.FarElement);
        Assert.Contains("reading up to 10 primes in all", all.Children.ElementAt(4).Summary, StringComparison.Ordinal);
    }

    // The lift's primes: the two primes of the upper bounds, then the eight primes just below the first, the list
    // MirrorWorld's EndCount.LiftPrimes derives by the same rule (no test project references both MirrorWorld and
    // Diagnostics, so no test sees both lists; compute/MirrorWorld/instruments/ENDCOUNT.md names this copy).
    [Fact]
    public void The_Lift_Primes_Are_The_Two_And_The_Eight_Below_The_First() =>
        Assert.Equal(new[] { 998244353L, 1004535809L, 998244341L, 998244311L, 998244277L, 998244263L, 998244259L,
                             998244251L, 998244227L, 998244209L }, PalindromeStringSpanWitness.LiftPrimes);

    // The anchor rule on integer matrices built to reduce badly at one prime, each with the vectors kept below the
    // budget at which its kernel first lifts in full and those kept at it. The one-row matrix (q, 1), kernel
    // (−1, q): with q the first lift prime, that prime keeps the rank and only moves the pivot to the second column,
    // so the second prime, of equal rank and an earlier pivot, becomes the anchor; with q the third lift prime, the
    // first prime anchors and the third, whose pivot comes later, is skipped. Either way the rational −1/q, q near
    // 10^9, lies past the bound √(m/2) of a modulus m of two primes (about 7.1·10^8) and inside that of three, so
    // the vector lifts at a budget of four primes and not of three: of the four, one reduces badly and three build
    // the modulus. The one-row matrix (p, 2p), p the first lift prime, vanishes there, so the second prime, of
    // larger rank, becomes the anchor and (−2, 1) lifts at once; the two rows (p, 0, 1) and (0, p, 1), p the third
    // lift prime, lose a rank there, a prime of smaller rank that is skipped, and (−1, −1, p) lifts at four. With
    // an empty third column added to (q, 1), q the first lift prime, the bad first prime keeps (0, 0, 1), and the
    // second prime, taking the anchor over, drops it before keeping it again, so it is kept once. With a third
    // column 1 instead, the bad first prime keeps (0, −1, 1) and the second drops it, while the new anchor's
    // vectors carry q: two and three primes keep fewer vectors than one, until four keep both.
    [Fact]
    public void A_Prime_That_Reduces_Badly_Hands_On_The_Anchor_Or_Is_Skipped()
    {
        long p0 = PalindromeStringSpanWitness.LiftPrimes[0], p2 = PalindromeStringSpanWitness.LiftPrimes[2];
        var none = Array.Empty<long[]>();
        var cases = new (List<Dictionary<int, long>> Cols, int First, long[][] Before, long[][] At)[]
        {
            (new() { new() { [0] = p0 }, new() { [0] = 1 } }, 4, none, new[] { new[] { -1L, p0 } }),
            (new() { new() { [0] = p2 }, new() { [0] = 1 } }, 4, none, new[] { new[] { -1L, p2 } }),
            (new() { new() { [0] = p0 }, new() { [0] = 2 * p0 } }, 2, none, new[] { new[] { -2L, 1 } }),
            (new() { new() { [0] = p2 }, new() { [1] = p2 }, new() { [0] = 1, [1] = 1 } }, 4, none,
                new[] { new[] { -1L, -1, p2 } }),
            (new() { new() { [0] = p0 }, new() { [0] = 1 }, new() }, 4, new[] { new[] { 0L, 0, 1 } },
                new[] { new[] { 0L, 0, 1 }, new[] { -1L, p0, 0 } }),
        };
        foreach (var (cols, first, before, at) in cases)
        {
            int rows = cols.Max(c => c.Count == 0 ? 0 : c.Keys.Max() + 1);
            bool Exact(long[] v) => Enumerable.Range(0, rows).All(r =>
                cols.Select((c, j) => (BigInteger)c.GetValueOrDefault(r) * v[j]).Aggregate(BigInteger.Zero, (a, x) => a + x).IsZero);
            for (int budget = 1; budget < first; budget++)
                Assert.Equal(before, PalindromeStringSpanWitness.LiftKernel(cols, budget, Exact));
            Assert.Equal(at, PalindromeStringSpanWitness.LiftKernel(cols, first, Exact));
        }
        var fewer = new List<Dictionary<int, long>> { new() { [0] = p0 }, new() { [0] = 1 }, new() { [0] = 1 } };
        bool OnFewer(long[] v) => (BigInteger)p0 * v[0] + v[1] + v[2] == 0;
        Assert.Equal(new[] { new[] { 0L, -1, 1 } }, PalindromeStringSpanWitness.LiftKernel(fewer, 1, OnFewer));
        for (int budget = 2; budget <= 3; budget++)
            Assert.Empty(PalindromeStringSpanWitness.LiftKernel(fewer, budget, OnFewer));
        Assert.Equal(new[] { new[] { -1L, p0, 0 }, new[] { -1L, 0, p0 } },
            PalindromeStringSpanWitness.LiftKernel(fewer, 4, OnFewer));
    }

    // Class S of the N = 3 proposition with a planar field on d in docs/proofs/PROOF_ONE_DEPHASED_SEAT.md, on the triangle of
    // this witness's families: Z light on site 0 (d), the field X there and Y on sites 1 and 2 (u, v), every bond
    // Heisenberg. The far end is the multiples of X_d ⊗ (σ_u·σ_v − 1), singular, so the lifted vector does not certify,
    // and the near end holds 1 and σ_u·σ_v, the second direction being that vector's square up to its identity part.
    [Fact]
    public void Class_S_Lifts_A_Far_Vector_That_Does_Not_Certify()
    {
        var r = new PalindromeStringSpanWitness(3, "Z..", "XYY", "complete").Read();
        Assert.Equal((2, 1), (r.NearUpper, r.FarUpper));
        Assert.Equal((1, 0), (r.NearLower, r.FarLower));
        Assert.Equal((2, 1), (r.NearLifted, r.FarLifted));
        Assert.False(r.FarCertifies);
        var predicted = new[] { "-1 XII", "+1 XXX", "+1 XYY", "+1 XZZ" };
        var flipped = predicted.Select(t => (t[0] == '+' ? "-" : "+") + t[1..]).ToArray();
        var got = r.FarElement!.Split(' ').Chunk(2).Select(c => $"{c[0]} {c[1]}").ToArray();
        Assert.True(got.SequenceEqual(predicted) || got.SequenceEqual(flipped), r.FarElement);
        Assert.Equal(D.BrokenByCount, r.Verdict);
    }

    // The decision on bounds as it receives them. In the first four rows both primes read a bound too large,
    // which this witness takes no coefficients to build (the first, third and fourth are the bounds of
    // MirrorWorld's constructed settings, EndCountTests,
    // Where_The_Primes_Read_The_Far_End_Larger_Lemma_3_Holds_It_At_The_Near_Bound): the element and the count
    // decide before the ranks, and the ranks read the bounds as read, the fourth Undecided, its far bound above the
    // near one. The next four hold what the code reads:
    // the count fires where the far end's lifted bound meets the near end's upper bound, the near lift short of
    // it, and not where the far end meets only its own bound; a certifying far vector at a bound above 1
    // decides after the count, which keeps every row it meets. Every row is consistent with F158: a certifying
    // vector only on a row that pairs, and a lifted far vector that does not certify squaring to an operator
    // that is not a multiple of 1, so nearLift holds that square (NearWithSquares). The last three are the
    // ordinary kinds.
    [Theory]
    //          nearUp farUp farLo word   nearLift farLift certifies verdict
    [InlineData(1,     2,    0,    false, 1,       1,      true,     D.PalindromeByElement)]  // the far end read larger
    [InlineData(2,     1,    0,    false, 1,       1,      true,     D.PalindromeByElement)]  // the near end read larger
    [InlineData(4,     8,    0,    false, 4,       4,      true,     D.PalindromeByCount)]    // beside a free site
    [InlineData(1,     2,    0,    false, 1,       0,      false,    D.Undecided)]            // broken, far read larger: no evidence
    [InlineData(3,     3,    0,    false, 2,       3,      false,    D.PalindromeByCount)]    // the near lift short
    [InlineData(3,     2,    0,    false, 2,       2,      false,    D.BrokenByRank)]         // far end meets only its own bound
    [InlineData(2,     2,    0,    false, 1,       1,      true,     D.PalindromeByElement)]  // the element at a bound above 1
    [InlineData(3,     3,    0,    false, 3,       3,      true,     D.PalindromeByCount)]    // the count before it
    [InlineData(2,     1,    0,    false, 2,       1,      false,    D.BrokenByCount)]
    [InlineData(4,     4,    2,    false, 2,       2,      false,    D.PalindromeByColour)]
    [InlineData(4,     0,    0,    true,  4,       0,      false,    D.BrokenByWord)]
    public void The_Exact_Readings_Come_Before_The_Ranks(int nearUp, int farUp, int farLo, bool word, int nearLift,
                                                          int farLift, bool certifies, D verdict) =>
        Assert.Equal(verdict, PalindromeStringSpanWitness.Decide(nearUp, farUp, farLo, word, nearLift, farLift, certifies));

    // A lifted far vector whose square is not a multiple of 1 puts that square at the near end beside 1: with the
    // far end read at one dimension the row breaks, where a near lift keeping 1 alone would leave it to the ranks.
    // No row of these tests has a near lift short of a far square, so the square is held here on bounds, and its place
    // in Read on no row.
    [Fact]
    public void A_Far_Square_Counts_At_The_Near_End()
    {
        Assert.Equal(2, PalindromeStringSpanWitness.NearWithSquares(1, squareOutside: true));
        Assert.Equal(1, PalindromeStringSpanWitness.NearWithSquares(1, squareOutside: false));
        Assert.Equal(3, PalindromeStringSpanWitness.NearWithSquares(3, squareOutside: true));
        Assert.Equal(D.BrokenByCount, PalindromeStringSpanWitness.Decide(2, 1, 0, false,
            PalindromeStringSpanWitness.NearWithSquares(1, squareOutside: true), 1, false));
    }

    [Fact]
    public void Exactness_Is_Labelled_Per_Decision()
    {
        Assert.True(PalindromeStringSpanWitness.IsExact(D.PalindromeByColour));
        Assert.True(PalindromeStringSpanWitness.IsExact(D.BrokenByWord));
        Assert.True(PalindromeStringSpanWitness.IsExact(D.BrokenByCount));
        Assert.False(PalindromeStringSpanWitness.IsExact(D.PalindromeByRank));
        Assert.False(PalindromeStringSpanWitness.IsExact(D.BrokenByRank));
        Assert.False(PalindromeStringSpanWitness.IsExact(D.Undecided));
        Assert.False(PalindromeStringSpanWitness.IsPalindrome(D.Undecided));
        Assert.True(PalindromeStringSpanWitness.IsExact(D.PalindromeByElement));
        Assert.True(PalindromeStringSpanWitness.IsExact(D.PalindromeByCount));
        Assert.Contains("a rank reading", new PalindromeStringSpanWitness(3, ".X.", "YZY", liftKernels: false).Summary, StringComparison.Ordinal);
        Assert.Contains("an exact reading", new PalindromeStringSpanWitness(3, ".X.", "YZY").Summary, StringComparison.Ordinal);
        Assert.Contains("an exact reading", new PalindromeStringSpanWitness(3).Summary, StringComparison.Ordinal);
    }

    [Fact]
    public void The_Guards_Are_Guards()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new PalindromeStringSpanWitness(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PalindromeStringSpanWitness(PalindromeStringSpanWitness.MaxN + 1));
        Assert.Throws<ArgumentException>(() => new PalindromeStringSpanWitness(3, deph: "..."));
        Assert.Throws<ArgumentException>(() => new PalindromeStringSpanWitness(3, deph: "ZQZ"));
        Assert.Throws<ArgumentException>(() => new PalindromeStringSpanWitness(3, deph: "ZZ"));
        Assert.Throws<ArgumentException>(() => new PalindromeStringSpanWitness(3, topology: "star"));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PalindromeStringSpanWitness(3, liftPrimes: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PalindromeStringSpanWitness(3, liftPrimes: 11));
        var cols = new List<Dictionary<int, long>> { new() { [0] = 1 } };
        Assert.Throws<ArgumentOutOfRangeException>(() => PalindromeStringSpanWitness.LiftKernel(cols, 0, _ => true));
        Assert.Throws<ArgumentOutOfRangeException>(() => PalindromeStringSpanWitness.LiftKernel(cols, 11, _ => true));
        // one jump on twelve sites leaves 2^23 dark strings: refused, not enumerated
        Assert.Throws<InvalidOperationException>(() =>
            new PalindromeStringSpanWitness(12, deph: "Z" + new string('.', 11)).Read());
    }

    [Fact]
    public void The_Children_Recompute_And_The_Dense_Meeting_Is_Printed()
    {
        var w = new PalindromeStringSpanWitness(3, ".X.", "YZY");
        var children = w.Children.ToList();
        Assert.Equal(8, children.Count);
        Assert.All(children, c => Assert.False(string.IsNullOrWhiteSpace(c.Summary)));
        Assert.Contains("2 at the near end and 1 at the far end", children[4].Summary, StringComparison.Ordinal);
        // the canonical row is decided by its colourings, and the lift is not run there
        Assert.Contains("Not lifted on this row", new PalindromeStringSpanWitness(3).Children.ElementAt(4).Summary, StringComparison.Ordinal);
        Assert.Contains("They meet.", children[5].Summary, StringComparison.Ordinal);
        Assert.Contains("Not run", new PalindromeStringSpanWitness(6).Children.ElementAt(5).Summary, StringComparison.Ordinal);
        // the falsifier row beside the canonical one, at a size the dense witness cannot reach
        var beside = new PalindromeStringSpanWitness(6).Children.ElementAt(6).Summary;
        Assert.Contains("near 7, far 7", beside, StringComparison.Ordinal);
        Assert.Contains("near 7, far 0, BrokenByWord by the word H^1·ZIIIII", beside, StringComparison.Ordinal);
    }
}
