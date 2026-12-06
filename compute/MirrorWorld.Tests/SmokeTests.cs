using MirrorWorld;

namespace MirrorWorldTests;

// From-below smoke test: every number MirrorWorld adopted from Tier-1 is recomputed or checked here,
// so a regression or a wrong adopted constant fails loudly. Nothing interpreted, just the numbers.
public class SmokeTests
{
    [Fact]
    public void Pair_Rejects_Negative_Basis_Indices_Before_Popcount()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new Pair(W, -1, 0, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => new Pair(W, 0, -1, 0.5));
        Assert.Equal(31, new Pair(W, int.MaxValue, 0, 0.5).Disagreement);
    }

    [Fact]
    public void Pauli_Enumerators_Reject_Shift_Wrap_In_String_Length()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => PauliMode.Enumerate(W, 16, 0.5).ToArray());
        Assert.Throws<ArgumentOutOfRangeException>(() => new MirrorGroup(W, 16));
    }

    [Fact]
    public void Other_Dense_Worlds_Reject_Unrepresentable_Dimensions()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new AntilinearTriangle(W, 32));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GammaFold(W, 32));
        Assert.Throws<ArgumentOutOfRangeException>(() => new Lattice(W, 32));
    }
    [Fact]
    public void Closed_Forms_Keep_Representable_Values_Past_Intermediate_Power_Limits()
    {
        Assert.Equal(Math.ScaleB(513.0, -1024), Formulas.F23_XorFraction(512));
        Assert.Equal(Math.ScaleB(Math.Sqrt(511.0 / 513.0), -512), Formulas.F49_CrossTerm(513));
        Assert.Equal(Math.ScaleB(Math.Sqrt(512.0 / 513.0), -512), Formulas.F49c_CrossTermCrossing(513));

        double f49b = Formulas.F49b_CenteredDissipatorNormSq(400, 1e-200);
        double f49bExpected = Math.Exp(2 * Math.Log(1e-200) + 400 * Math.Log(4) + Math.Log(400));
        Assert.InRange(f49b / f49bExpected, 1 - 1e-11, 1 + 1e-11);
        double f49bOverflow = Formulas.F49b_CenteredDissipatorNormSq(513, 1e-150);
        double f49bOverflowExpected = Math.Exp(2 * Math.Log(1e-150) + 513 * Math.Log(4) + Math.Log(513));
        Assert.InRange(f49bOverflow / f49bOverflowExpected, 1 - 1e-11, 1 + 1e-11);

        double t1 = Formulas.F1_T1Residual(513, 1e-150, 1e-300);
        double depol = Formulas.F1_DepolResidual(513, 1e-150, 1e-300);
        double scale = Math.Exp(1024 * Math.Log(2) + Math.Log(1e-300));
        Assert.InRange(t1 / (7 * scale), 1 - 1e-11, 1 + 1e-11);
        Assert.InRange(depol / ((16.0 / 9.0) * scale), 1 - 1e-11, 1 + 1e-11);
        double tinyT1 = Formulas.F1_T1Residual(400, 1e-200, 0.0);
        Assert.InRange(tinyT1 / Math.Exp(2 * Math.Log(1e-200) + 400 * Math.Log(4)), 1 - 1e-11, 1 + 1e-11);

        double n = (double)int.MaxValue + 1.0;
        double endWeight = Formulas.F124_EndWeight(int.MaxValue);
        Assert.InRange(endWeight / (4 * Math.PI * Math.PI / (n * n * n)), 1 - 1e-11, 1 + 1e-11);
    }
    [Fact]
    public void AdoptedF1DepolarizingResidual_UsesTheCenteredOwner()
    {
        // N=4, uniform gamma=0.5: sum(gamma^2)=1.  F1 centering removes
        // the bare residual's entire cross-site sum(gamma)^2 contribution.
        Assert.Equal(1024.0 / 9.0, Formulas.F1_DepolResidual(4, sg: 2.0, sg2: 1.0), 12);
    }

    const double G = 0.5;
    static readonly World W = new();

    // --- the base: own (left) vs inherited (right) ---
    [Fact]
    public void World_Owns_The_Frame()
    {
        Assert.Equal(new[] { "x", "y", "z" }, W.Own);
        Assert.Empty(W.Inherited);                              // the root, no parent
    }

    [Fact]
    public void Pair_Reads_Disagreement_And_Inherits_The_Frame()
    {
        var p = new Pair(W, 0b011, 0b101, G);                   // popcount(011 ^ 101) = popcount(110) = 2
        Assert.Equal(2, p.Disagreement);
        Assert.Equal(-2.0 * G * 2, p.Rate, 12);
        Assert.Equal(new[] { "x", "y", "z" }, p.Inherited);     // inherited from the World
    }

    // --- Grading A: bare sectors 2^N C(N,k); the two bases (pairs, Pauli strings) agree in count ---
    [Theory]
    [InlineData(2, new[] { 4, 8, 4 })]
    [InlineData(3, new[] { 8, 24, 24, 8 })]
    [InlineData(4, new[] { 16, 64, 96, 64, 16 })]
    public void BareSectors_Match_And_Agree_Across_Bases(int n, int[] expected)
    {
        Assert.Equal(expected, Redistribution.Bare(n));
        var modes = PauliMode.Enumerate(W, n, G).ToList();
        for (int k = 0; k <= n; k++)
            Assert.Equal(expected[k], modes.Count(m => m.K == k));
    }

    // --- the superposition: each inner sector splits into four equal Klein cells ---
    [Theory]
    [InlineData(2, 1)]
    [InlineData(3, 1)]
    [InlineData(4, 2)]
    public void KleinQuartering_Four_Equal_Cells(int n, int k)
    {
        var cells = PauliMode.Enumerate(W, n, G).Where(m => m.K == k).GroupBy(m => m.Klein).ToList();
        Assert.Equal(4, cells.Count);
        int each = (1 << n) * (int)Block.Binomial(n, k) / 4;
        Assert.All(cells, c => Assert.Equal(each, c.Count()));
    }

    // --- H on: the on-grid d_total folds (DEGENERACY_PALINDROME), palindromic, edges N+1 ---
    [Theory]
    [InlineData(2, new[] { 3, 10, 3 }, 16)]
    [InlineData(3, new[] { 4, 14, 14, 4 }, 36)]
    [InlineData(4, new[] { 5, 20, 152, 20, 5 }, 202)]
    public void OnGridFold_Palindrome_Edges_Sum(int n, int[] expected, int sum)
    {
        var g = Redistribution.OnGrid(n)!;
        Assert.Equal(expected, g);
        Assert.Equal(sum, g.Sum());
        Assert.Equal(n + 1, g[0]);                             // kernel
        Assert.Equal(n + 1, g[n]);                             // drain
        for (int k = 0; k <= n; k++) Assert.Equal(g[k], g[n - k]);
    }

    // --- Grading B: blocks C(N,p)C(N,q) sum to 4^N ---
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void Blocks_Sum_To_4N(int n)
    {
        long total = 0;
        for (int p = 0; p <= n; p++)
            for (int q = 0; q <= n; q++)
            {
                var b = new Block(W, n, p, q);
                Assert.Equal(Block.Binomial(n, p) * Block.Binomial(n, q), b.Size);
                total += b.Size;
            }
        Assert.Equal(1L << (2 * n), total);
    }

    [Fact]
    public void Binomial_Keeps_Representable_Results_When_Intermediates_Exceed_Int64()
    {
        const long exact = 349_615_716_557_887_465L; // C(62,28), independent integer value
        Assert.Equal(exact, Block.Binomial(62, 28));
        Assert.Equal(exact, new Block(W, 62, 28, 0).Size);
    }

    [Fact]
    public void Block_Counts_Refuse_Results_Outside_Int64()
    {
        Assert.Throws<OverflowException>(() => Block.Binomial(67, 33));
        Assert.Throws<OverflowException>(() => _ = new Block(W, 35, 17, 17).Size);
    }

    [Fact]
    public void Binomial_Agrees_With_Independent_BigInteger_Row_Through_N70()
    {
        for (int n = 0; n <= 70; n++)
        {
            System.Numerics.BigInteger exact = 1;
            for (int k = 0; k <= n; k++)
            {
                if (exact <= long.MaxValue)
                    Assert.Equal((long)exact, Block.Binomial(n, k));
                else
                    Assert.Throws<OverflowException>(() => Block.Binomial(n, k));
                if (k < n) exact = exact * (n - k) / (k + 1);
            }
        }
    }

    // --- the coherence horizon Q*(N) and the coherence hand omega_mem ---
    [Fact]
    public void Qstar_Exact()
    {
        Assert.Equal(1.0, Formulas.Qstar(2), 4);
        Assert.Equal(Math.Sqrt(2), Formulas.Qstar(3), 4);
        Assert.True(Formulas.Qstar(4) == 1.878738, "Q*(4) table row is not the census value");
        Assert.True(Formulas.Qstar(5) == 2.373671, "Q*(5) table row is not the census value");
        // N=6..8: the exact SE-EP (coherence_horizon_se_block.py qstar_se), NOT the 2N/pi asymptote.
        Assert.Equal(2.889253, Formulas.Qstar(6), 4);
        Assert.Equal(3.419782, Formulas.Qstar(7), 4);
        Assert.Equal(3.961618, Formulas.Qstar(8), 4);
        // N=9..24: the consecutive SE-EP census (qstar_se, 2026-09-05), pinned EXACTLY: the table IS the
        // number, so a digit tolerance here would only hide a mistyped row. Prior scattered values
        // (N=9, 11, 13, 16, 20, 24) all reproduced to six digits by the same run.
        double[] census = { 4.512298, 5.070085, 5.633710, 6.202221, 6.774887, 7.351131, 7.930495, 8.512605,
                            9.097154, 9.683887, 10.272587, 10.863071, 11.455180, 12.048780, 12.643749, 13.239985 };
        for (int n = 9; n <= 24; n++)
            Assert.True(Formulas.Qstar(n) == census[n - 9], $"Q*({n}) table row is not the census value");
        // the finite-N EP sits strictly BELOW the asymptote it approaches (the bug returned the asymptote),
        // and the residual 2N/pi - Q* GROWS with N (1.13 at N=8 -> 2.04 at N=24), so the asymptote is a
        // ceiling, not an approximation that improves within the table:
        for (int n = 4; n <= 24; n++)
            Assert.True(Formulas.Qstar(n) < 2.0 * n / Math.PI, $"Q*({n}) must be below the 2N/pi asymptote");
        for (int n = 8; n < 24; n++)
            Assert.True(2.0 * n / Math.PI - Formulas.Qstar(n) < 2.0 * (n + 1) / Math.PI - Formulas.Qstar(n + 1),
                $"the residual 2N/pi - Q* stopped growing at N={n}");
        // monotone increasing across the exact->asymptote splice at N=24->25 (used by any horizon sweep):
        for (int n = 2; n <= 24; n++)
            Assert.True(Formulas.Qstar(n) < Formulas.Qstar(n + 1), $"Q*(N) not monotone at N={n}");
    }

    [Fact]
    public void OmegaMem_Sqrt2_Phi_Sqrt3()
    {
        Assert.Equal(Math.Sqrt(2), Formulas.OmegaMem(3, 1, 0), 6);
        Assert.Equal((1 + Math.Sqrt(5)) / 2, Formulas.OmegaMem(4, 1, 0), 6);   // phi
        Assert.Equal(Math.Sqrt(3), Formulas.OmegaMem(5, 1, 0), 6);
    }

    // --- the dispersions ---
    [Fact]
    public void F2_Dispersion_N3_Is_2_6()
    {
        var w = Formulas.F2_Dispersion(3, 1.0);
        Assert.Equal(2.0, w[0], 6);
        Assert.Equal(6.0, w[1], 6);
    }

    [Fact]
    public void F2b_Is_Chiral_Paired()                          // E_k = -E_{N+1-k}
    {
        var e = Formulas.F2b_SingleExcitation(5, 1.0);
        for (int k = 0; k < 5; k++) Assert.Equal(e[k], -e[4 - k], 10);
    }

    [Fact]
    public void F7_Spread_Is_Cot2()
    {
        var (_, _, _, spread) = Formulas.F7_QSpectrum(4, 1.0, 0.5);
        double cot = 1.0 / Math.Tan(Math.PI / 8);
        Assert.Equal(cot * cot, spread, 6);
    }

    [Fact]
    public void F33_N3_Rates_Are_1_4over3_5over3()
    {
        var r = Formulas.F33_N3Rates(0.5);
        Assert.Equal(1.0, r[0], 10);
        Assert.Equal(4.0 / 3, r[1], 10);
        Assert.Equal(5.0 / 3, r[2], 10);
    }

    [Fact]
    public void F25_Crossing_Satisfies_3half()                  // f*(1+f*^2) = 3/2
    {
        double f = Formulas.F25_CrossingF;
        Assert.Equal(1.5, f * (1 + f * f), 3);
    }

    // --- the simple closed forms in one place ---
    [Fact]
    public void SimpleClosedForms()
    {
        Assert.Equal(5, Formulas.F4_KernelDim(4));                          // N+1
        Assert.Equal(5.0 / 256, Formulas.F23_XorFraction(4), 10);          // (N+1)/4^N
        Assert.Equal(8, Formulas.F50_Weight1Degeneracy(4));                // 2N
        Assert.Equal(8, Formulas.F50_Weight1Degeneracy(3, triangleK3: true));
        Assert.Equal(new[] { 0, 2 }, Formulas.F34_QubitNecessity());       // d^2-2d=0
        var f8 = Formulas.F8_DecayLaw(4, 0.5);
        Assert.Equal(4.0, f8.FullWidth, 10);
        Assert.Equal(2.0, f8.Centre, 10);
        Assert.Equal(2.0, f8.FullWidth / f8.Centre, 10);                    // the range/centre ratio
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(0, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(-1, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(4, -0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(4, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(4, double.PositiveInfinity));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F8_DecayLaw(4, double.NegativeInfinity));
        Assert.Throws<OverflowException>(() => Formulas.F8_DecayLaw(2, double.MaxValue));
        var (mn, mx, bw) = Formulas.F3_RateBounds(4, 0.5);
        Assert.Equal(1.0, mn, 10);
        Assert.Equal(3.0, mx, 10);
        Assert.Equal(2.0, bw, 10);
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F3_RateBounds(1, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F3_RateBounds(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F3_RateBounds(4, double.NaN));
        Assert.Throws<OverflowException>(() => Formulas.F3_RateBounds(int.MaxValue, double.MaxValue));
        Assert.Equal(0.25, Formulas.F16_FoldBoundary);                     // the 1/4 fold
        Assert.Equal(Math.Log(2) / 8, Formulas.F27_KX, 10);               // K_X = ln2/8
        Assert.Equal(+1, Formulas.F38_PiSquared(0, 0));                    // Pi^2 parity
        Assert.Equal(-1, Formulas.F38_PiSquared(1, 0));
        Assert.Equal(-1, Formulas.F61_PiSquaredX(1, 0));                   // the k-parity
        Assert.Equal(8.0, Formulas.D1_Bandwidth(1000, 1.0), 1);           // -> 8J at large N
        Assert.Equal(0.5, Formulas.D4_CrossingRhs(2), 10);
        Assert.Equal(1.5, Formulas.D4_CrossingRhs(4), 10);
        Assert.Equal(1.0, Formulas.D6_Gap(0.5), 10);                       // gap = 2g
        // D6's time is ln(4^N)/gap = N ln(4)/(2g). Error model for the value checks: each reference is
        // N ln(4)/(2g) of the exact double inputs at 40 digits (mpmath), rounded once; the evaluation
        // costs one log, one product and one quotient (2g is exact), a few ulps, so the bound is 4 ε
        // relative. Then what the number is: at that time e^(-gap·t) = 4^(-N). The exponent N ln(4)
        // carries a few ulps of relative error, which the exponential turns into that many ulps times
        // N ln(4), so the bound grows with N: (4·N·ln(4) + 2) ε relative.
        (int n, double g, double time)[] d6 =
        {
            (4, 0.5, 5.545177444479562),
            (5, 0.05, 69.31471805599453),                      // D06's verification rate (inexact double)
            (3, 0.3, 6.931471805599453),
            (2, 0.001, 1386.2943611198905),
            (7, 123.456, 0.039301696668607576),
        };
        foreach (var (n, g, time) in d6)
        {
            double t = Formulas.D6_MixingTime(n, g);
            Assert.True(Math.Abs(t - time) <= 4 * 2.220446049250313e-16 * time,
                $"D6_MixingTime({n}, {g}) = {t:R}, reference {time:R}");
            double fallen = Math.Exp(-Formulas.D6_Gap(g) * t), onePart = Math.Pow(4.0, -n);
            Assert.True(Math.Abs(fallen - onePart) <= (4 * n * Math.Log(4.0) + 2) * 2.220446049250313e-16 * onePart,
                $"e^(-gap·t) at D6's time, N = {n}, g = {g}: {fallen:R}, 4^(-N) = {onePart:R}");
        }
    }

    [Fact]
    public void CrossTerm_Determinant_PalindromicTime_Family()
    {
        Assert.Equal(-1, Formulas.F39_DetPi(1));
        Assert.Equal(+1, Formulas.F39_DetPi(4));
        Assert.Equal(0.0, Formulas.F49_CrossTerm(2), 10);                  // exact Pythagorean at N=2
        Assert.Equal(1.0 / Math.Sqrt(48), Formulas.F49_CrossTerm(3), 10);
        Assert.Equal(1.0 / Math.Sqrt(128), Formulas.F49_CrossTerm(4), 10);
        Assert.Equal(0.25 * 256 * 4, Formulas.F49b_CenteredDissipatorNormSq(4, 0.5), 6);   // g^2 4^N N = 256
        Assert.Equal(Math.PI / (4 * Math.Pow(Math.Sin(Math.PI / 8), 2)), Formulas.F41_PalindromicTime(4, 1.0), 9);
        // F44: the pair determines Sg = (d_fast + d_slow)/2. Error model for the value checks: each
        // reference is ln(d_fast/d_slow) of the exact double inputs at 40 digits (mpmath), rounded
        // once; the evaluation costs at most two correctly rounded logs and one subtraction, a few
        // ulps, so the bound is 4 ε relative. The pairs span the equal pair, one ulp apart, the
        // Sterbenz boundary, r = 1e-16 (where the artanh route returned 37.43) and the double range.
        (double f, double s, double lnRatio)[] f44 =
        {
            (1.5, 0.5, 1.0986122886681098),                    // ln 3
            (0.075, 0.025, 1.0986122886681096),                // F68 N=3 pair, Sg = 0.05 (inexact doubles)
            (1.0, 1.0 - Math.Pow(2, -52), 2.220446049250313e-16),
            (1.0, 0.5, 0.6931471805599453),
            (1.0, 1e-16, 36.841361487904734),
            (2.0, 1e-300, 691.4686750787737),
            (1e300, 1e-300, 1381.5510557964274),
        };
        foreach (var (fast, slow, lnRatio) in f44)
        {
            double v = Formulas.F44_LogRatio(fast, slow);
            Assert.True(Math.Abs(v - lnRatio) <= 4 * 2.220446049250313e-16 * lnRatio,
                $"F44({fast}, {slow}) = {v:R}, reference {lnRatio:R}");
        }
        Assert.Equal(0.0, Formulas.F44_LogRatio(0.7, 0.7));                                    // equal pair: exactly 0
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F44_LogRatio(0.5, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F44_LogRatio(2.0, 0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F44_LogRatio(double.NaN, 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F44_LogRatio(0.5, -0.25));
        Assert.Equal(Math.Sqrt(2.0 / 48), Formulas.F49c_CrossTermCrossing(3), 10);          // shadow-crossing
        Assert.Equal(Math.Log(10), Formulas.F55_KDeath, 9);                                 // K_death
        Assert.Equal(5, Formulas.F55_ImmortalModes(4));                                     // N+1 immortal
    }

    [Fact]
    public void F18_FoldThreshold_MatchesTheProducer()
    {
        // simulations/results/fold_threshold_universality.txt, AUFGABE A, N = 2..5.
        // |+>^N: 0.00247 / 0.00250 / 0.00252 / 0.00247, mean 0.00249, spread 1.0218.
        double[] product = { 0.00247, 0.00250, 0.00252, 0.00247 };
        Assert.Equal(Formulas.F18_FoldThresholdProduct, product.Average(), 10);

        // GHZ carries exactly one threshold, at N = 2, and the producer reports the other
        // three as "below-cusp" rather than as numbers.
        Assert.Equal(0.00038, Formulas.F18_FoldThresholdBellN2, 10);
        Assert.True(Formulas.F18_FoldThresholdProduct > Formulas.F18_FoldThresholdBellN2);
    }

    [Fact]
    public void F18_GhzStartsBelowTheFold_FromThreeQubitsUp()
    {
        // This is the reason there is no GHZ threshold to be flat or unflat in, and it is
        // arithmetic rather than a measurement: purity 1, off-diagonal l1 norm 1, and the
        // normalisation d - 1, so CPsi(0) = 1/(2^N - 1). It clears the 1/4 fold only at N = 2.
        Assert.Equal(1.0 / 3.0, Formulas.F18_GhzInitialCPsi(2), 12);
        Assert.True(Formulas.F18_GhzInitialCPsi(2) > 0.25, "N = 2 is the one that crosses");
        foreach (int n in new[] { 3, 4, 5, 6, 10, 30 })
            Assert.True(Formulas.F18_GhzInitialCPsi(n) < 0.25,
                $"GHZ at N = {n} starts at {Formulas.F18_GhzInitialCPsi(n)}, already past the fold");

        // Against the producer's own printed CPsi(0) column, exactly.
        Assert.Equal(0.14285714285714285, Formulas.F18_GhzInitialCPsi(3), 14);
        Assert.Equal(0.06666666666666667, Formulas.F18_GhzInitialCPsi(4), 14);
        Assert.Equal(0.03225806451612903, Formulas.F18_GhzInitialCPsi(5), 14);

        // The old search floor is provenance in the producer output, not a live MirrorWorld gate.
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F18_GhzInitialCPsi(0));
    }

    [Fact]
    public void Dwell_And_InitialCPsi_Family()
    {
        Assert.Equal(1.0 / 3, Formulas.F60_GhzCPsi0(2), 10);
        Assert.Equal(1.0 / 7, Formulas.F60_GhzCPsi0(3), 10);
        Assert.Equal(1.0 / 15, Formulas.F60_GhzCPsi0(4), 10);                               // GHZ_4 below 1/4
        Assert.Equal(Formulas.F18_GhzInitialCPsi(31), Formulas.F60_GhzCPsi0(31));
        Assert.Equal(Formulas.F18_GhzInitialCPsi(32), Formulas.F60_GhzCPsi0(32));
        Assert.Equal(Math.Pow(2.0, -1024), Formulas.F18_GhzInitialCPsi(1024));
        Assert.Equal(Math.Pow(2.0, -1024), Formulas.F60_GhzCPsi0(1024));
        Assert.Equal(double.Epsilon, Formulas.F60_GhzCPsi0(1074));
        Assert.Equal(double.Epsilon, Formulas.F18_GhzInitialCPsi(1075));
        Assert.Equal(double.Epsilon, Formulas.F60_GhzCPsi0(1075));
        Assert.Equal(0.0, Formulas.F60_GhzCPsi0(1076));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F60_GhzCPsi0(0));
        Assert.Equal(1.0 / 3, Formulas.F62_WstateCPsi0(2), 10);                             // W_2 = Bell+, 1/3
        Assert.Equal(10.0 / 81, Formulas.F62_WstateCPsi0(3), 10);
        double largeN = 46_341;
        double wExpected = 2.0 / (3.0 * largeN) - 8.0 / (3.0 * largeN * largeN)
            + 16.0 / (3.0 * largeN * largeN * largeN);
        Assert.Equal(wExpected, Formulas.F62_WstateCPsi0((int)largeN), 12);
        Assert.Equal(1.080, Formulas.F59_DwellPrefactor(2, 0.5, 0.3709), 3);               // reduces to F57
    }

    [Fact]
    public void SingleExcitation_And_BlockStructure()
    {
        Assert.Equal(64L, Formulas.F63_BlockDim(4));                                        // 4^(N-1)
        Assert.Equal(1L << 62, Formulas.F63_BlockDim(32));
        Assert.Throws<OverflowException>(() => Formulas.F63_BlockDim(33));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F63_BlockDim(0));
        Assert.Equal((3, 2), Formulas.F63_ConservedPerSector(4));
        Assert.Equal((2, 1), Formulas.F63_ConservedPerSector(2));
        var a3 = Formulas.F65_SingleExcitationRates(3);
        Assert.Equal(0.5, a3[0], 10); Assert.Equal(1.0, a3[1], 10); Assert.Equal(0.5, a3[2], 10);
        var a5 = Formulas.F65_SingleExcitationRates(5);
        Assert.Equal(1.0 / 6, a5[0], 10); Assert.Equal(0.5, a5[1], 10); Assert.Equal(2.0 / 3, a5[2], 10);
        Assert.True(Formulas.F65_RatesRational(3));
        Assert.False(Formulas.F65_RatesRational(4));                                        // golden-irrational
        Assert.Equal(5, Formulas.F66_PoleMultiplicity(4));
    }

    [Fact]
    public void Partner_Optimum_Kinematic_Family()
    {
        Assert.Equal(2 * 0.05 - 0.0138, Formulas.F68_PartnerRate(0.0138, 0.05), 10);        // alpha_p = 2 g0 - alpha_b
        Assert.True(Formulas.F69_N3Optimum > 0.25);                                          // above the fold
        Assert.Equal(1, Formulas.F70_MaxVisibleDeltaN(1));
        Assert.Equal(2, Formulas.F70_MaxVisibleDeltaN(2));
        Assert.Equal(2, Formulas.F71_C1IndependentComponents(5));
        Assert.Equal(1, Formulas.F71_C1IndependentComponents(2));
        Assert.Equal(+1, Formulas.F71_ReflectionParity(1));
        Assert.Equal(-1, Formulas.F71_ReflectionParity(2));
    }

    [Fact]
    public void Dicke_Qudit_StructuralCeiling_Family()
    {
        Assert.Equal(0.3, Formulas.F98_DickeAsymptote(4), 10);                              // (N+2)/(4(N+1))
        Assert.Equal(8.0 / 28, Formulas.F98_DickeAsymptote(6), 10);
        Assert.Equal(16, Formulas.F121_PairedCeiling(2, 2));                                // d=2: fully paired = 2^(2N)
        Assert.Equal(54, Formulas.F121_PairedCeiling(3, 2));                                // d=3: 54/81 partial
        Assert.Equal(9, Formulas.F121_CoherenceCount(3, 2, 0));
        Assert.Equal(36, Formulas.F121_CoherenceCount(3, 2, 1));
        Assert.Equal((1L << 32) * 601_080_390L, Formulas.F121_CoherenceCount(2, 32, 16));
        Assert.Throws<OverflowException>(() => Formulas.F121_CoherenceCount(2, 33, 16));
        Assert.Equal(1L << 62, Formulas.F121_PairedCeiling(2, 31));
        Assert.Throws<OverflowException>(() => Formulas.F121_PairedCeiling(2, 32));
        Assert.Equal(0.8, Formulas.F122_CompleteCeiling(5), 10);                            // K_5 = 4/5
        Assert.Equal(2.0 / 3, Formulas.F122_StarCeiling(7), 10);                            // star_7 = 4/6
        Assert.Equal(2 - 2 / Math.Sqrt(3), Formulas.F122_K4Ceiling(), 10);
        Assert.Equal(1.6, Formulas.F122_RingCommutant(5), 10);                              // ring-5 (1,1)
        Assert.Equal(1.0, Formulas.F122_RingCommutant(4), 10);                              // ring-4 co-occupies the band edge
    }

    // --- the even/odd self-mirror: with the ZZ term the half-filling survivor exists only at even N, and at odd N
    //     the two central fillings hold it together; the world's XY chain ties every filling ---
    [Theory]
    [InlineData(2, true)]
    [InlineData(3, false)]
    [InlineData(4, true)]
    [InlineData(5, false)]
    public void HalfFillingSurvivor_Iff_Even_With_ZZ(int n, bool expected)
    {
        var s = new Survivor(W, n, zz: 1.0);
        Assert.Equal(expected, s.HasHalfFillingSurvivor);
        Assert.Equal(!expected, s.HasCentralPairSurvivor);
        Assert.Equal(n == 3, s.FillingDegenerate);   // at N = 3 the central pair is every filling
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void XyChain_Ties_Every_Filling(int n)
    {
        var s = new Survivor(W, n);
        Assert.True(s.FillingDegenerate);
        Assert.False(s.HasHalfFillingSurvivor);
        Assert.False(s.HasCentralPairSurvivor);
    }

    [Fact]
    public void AtN2_The_Half_Is_The_Only_Filling()
    {
        foreach (var s in new[] { new Survivor(W, 2), new Survivor(W, 2, zz: 1.0) })
        {
            Assert.True(s.HasHalfFillingSurvivor);
            Assert.False(s.HasCentralPairSurvivor);
            Assert.False(s.FillingDegenerate);
        }
    }

    // From below, Theorem E (d) of PROOF_WEIGHT1_DEGENERACY: the detuning form's quotient on the lifted density wave,
    // built here from the configurations, sum over the hops of dV^2 (v(S) - v(S'))^2 over sum_S v(S)^2, with
    // v(S) = sum over the occupied sites of the lowest Neumann cosine and dV the change of sum_b zz_b z_b z_(b+1)
    // across the hop. The constants of the form (|t|^2, the rates) are the same for every hop of a uniform chain and
    // drop out of the comparison between blocks.
    private static double[] DetuningQuotients(int n, double[] zz)
    {
        var f = Enumerable.Range(0, n).Select(l => Math.Cos(Math.PI * (l + 0.5) / n)).ToArray();
        double V(int s) => Enumerable.Range(0, n).Where(l => ((s >> l) & 1) == 1).Sum(l => f[l]);
        double E(int s) => Enumerable.Range(0, n - 1).Sum(b => zz[b] * (1 - 2 * ((s >> b) & 1)) * (1 - 2 * ((s >> (b + 1)) & 1)));
        var q = new double[n + 1];
        for (int p = 1; p < n; p++)
        {
            double num = 0, den = 0;
            for (int s = 0; s < (1 << n); s++)
            {
                if (System.Numerics.BitOperations.PopCount((uint)s) != p) continue;
                double vs = V(s);
                den += vs * vs;
                for (int b = 0; b < n - 1; b++)
                {
                    if (((s >> b) & 1) != 1 || ((s >> (b + 1)) & 1) != 0) continue;   // each hop once, from its left end
                    int t = s ^ (1 << b) ^ (1 << (b + 1));
                    double dv = E(t) - E(s), dw = vs - V(t);
                    num += dv * dv * dw * dw;
                }
            }
            q[p] = num / den;
        }
        return q;
    }

    // The named blocks agree to the sums' rounding (X^N carries one onto the other, a few hundred terms each, so a part
    // in 10^12 of the top), and every other block lies below by more than a part in a thousand (the closed form's gap is
    // at least a tenth of the top through N = 8).
    [Theory]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(8)]
    public void TheDetuningQuotient_Is_Largest_In_The_Blocks_The_Rule_Names(int n)
    {
        var q = DetuningQuotients(n, Enumerable.Repeat(1.0, n - 1).ToArray());
        var s = new Survivor(W, n, zz: 1.0);
        var named = s.HasHalfFillingSurvivor ? new[] { n / 2 } : new[] { n / 2, n / 2 + 1 };
        Assert.Equal(n % 2 == 1, s.HasCentralPairSurvivor);
        double top = named.Min(p => q[p]);
        Assert.True(named.Max(p => q[p]) - top <= 1e-12 * top, $"N={n}: the named blocks differ");
        for (int p = 1; p < n; p++)
            if (!named.Contains(p)) Assert.True(q[p] < top * (1 - 1e-3), $"N={n}: block {p} is not below the named blocks");
    }

    // The control through the same quotient: the rule needs the two bonds beside a hop to carry ZZ of one sign. With
    // the couplings (+1, +1, -1, -1, +1) at N = 6 a bulk hop is detuned when its outer neighbours agree, and the
    // quotient is then largest at the ends.
    [Fact]
    public void TheDetuningQuotient_With_ZZ_Of_Both_Signs_Picks_The_Ends()
    {
        var q = DetuningQuotients(6, new[] { 1.0, 1.0, -1.0, -1.0, 1.0 });
        double top = Math.Min(q[1], q[5]);
        Assert.True(Math.Abs(q[1] - q[5]) <= 1e-12 * top);
        for (int p = 2; p <= 4; p++) Assert.True(q[p] < top * (1 - 1e-3), $"block {p} is not below the ends");
    }

    // The full-generator floor crossing is a second event from N=4 onward. These values
    // are the Q_h rows of CoherenceHorizonClaim, not the SE exceptional points Q*.
    [Fact]
    public void Survivor_Handover_Is_Distinct_From_The_Ep_At_N4_And_N5()
    {
        Assert.Equal(new Survivor(W, 2).Qstar, new Survivor(W, 2).HandoverQ!.Value);
        Assert.Equal(new Survivor(W, 3).Qstar, new Survivor(W, 3).HandoverQ!.Value);

        var n4 = new Survivor(W, 4);
        var n5 = new Survivor(W, 5);
        Assert.Equal(1.87854, n4.HandoverQ!.Value, 5);
        Assert.Equal(2.37217, n5.HandoverQ!.Value, 5);
        Assert.True(n4.HandoverQ < n4.Qstar);
        Assert.True(n5.HandoverQ < n5.Qstar);
        Assert.Null(new Survivor(W, 6).HandoverQ); // this object carries no later full-L census
        Assert.Null(new Survivor(W, 4, zz: 1.0).HandoverQ); // nor any census with the ZZ term
        Assert.Null(new Survivor(W, 4, zz: 1.0).Qstar);
    }

    [Fact]
    public void BareMultiplicity_Refuses_The_First_Int_Overflow()
    {
        Assert.Equal(843_448_320, Redistribution.Bare(16)[8]);
        Assert.Throws<ArgumentOutOfRangeException>(() => Redistribution.Bare(17));
    }

    // --- F85: the k-body residual trichotomy. c(truly)=0, c(Pi^2-odd)=1, c(Pi^2-even non-truly)=2;
    // truly iff #Y even AND #Z even; ||M||^2 per term = 4 c ||H_k||^2 2^N. For k>=3 only the
    // Pi^2-class matters (YYY has n_YZ=3 but c=1, the registry's own flag example). ---
    [Fact]
    public void F85_KBody_Trichotomy_Counts_And_Residual()
    {
        Assert.Equal(0, Formulas.F85_FrobeniusFactor("YY"));                    // truly: both parities even
        Assert.Equal(1, Formulas.F85_FrobeniusFactor("XY"));                    // Pi^2-odd
        Assert.Equal(2, Formulas.F85_FrobeniusFactor("YZ"));                    // Pi^2-even, not truly
        Assert.Equal(1, Formulas.F85_FrobeniusFactor("YYY"));                   // n_YZ=3 yet c=1

        // the trichotomy enumeration over {X,Y,Z}^k, pinned to the registry table
        var expected = new Dictionary<int, (int Truly, int Odd, int Even)>
        {
            [2] = (3, 4, 2), [3] = (7, 14, 6), [4] = (21, 40, 20),
        };
        foreach (var (k, (truly, odd, even)) in expected)
        {
            int cTruly = 0, cOdd = 0, cEven = 0;
            foreach (var tuple in Tuples("XYZ", k))
                switch (Formulas.F85_FrobeniusFactor(tuple))
                {
                    case 0: cTruly++; break;
                    case 1: cOdd++; break;
                    default: cEven++; break;
                }
            Assert.Equal((truly, odd, even), (cTruly, cOdd, cEven));
            Assert.Equal(odd, Formulas.F85_Pi2OddCount(k));                     // (3^k - (-1)^k)/2
        }

        Assert.Equal(6_078_832_729_528_464_400L, Formulas.F85_Pi2OddCount(40));
        Assert.Throws<OverflowException>(() => Formulas.F85_Pi2OddCount(41));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F85_Pi2OddCount(-1));

        Assert.Equal(4.0 * 32, Formulas.F85_ResidualNormSqPerTerm(5, 1.0, 1), 10);   // 4 c ||H||^2 2^N
        Assert.Equal(8.0 * 32, Formulas.F85_ResidualNormSqPerTerm(5, 1.0, 2), 10);
        Assert.Equal(0.0, Formulas.F85_ResidualNormSqPerTerm(5, 3.7, 0), 12);
        Assert.Equal(Math.Pow(2.0, 65), Formulas.F85_ResidualNormSqPerTerm(63, 1.0, 1));
        Assert.Equal(Math.Pow(2.0, 66), Formulas.F85_ResidualNormSqPerTerm(64, 1.0, 1));
        Assert.Equal(0.0, Formulas.F85_ResidualNormSqPerTerm(1024, 1.0, 0));
        Assert.Equal(0.0, Formulas.F85_ResidualNormSqPerTerm(1024, 0.0, 1));
        double scaledExpected = 4e-300 * Math.Pow(2.0, 1000) * Math.Pow(2.0, 24);
        double scaledActual = Formulas.F85_ResidualNormSqPerTerm(1024, 1e-300, 1);
        Assert.InRange(scaledActual / scaledExpected, 1.0 - 1e-14, 1.0 + 1e-14);
    }

    static IEnumerable<string> Tuples(string alphabet, int k)
        => k == 0 ? new[] { "" } : Tuples(alphabet, k - 1).SelectMany(t => alphabet.Select(c => t + c));

    // --- F97: the Mandelbrot main cardioid at b = 1/2. c(phi) = z*(1-z*) with z* = (1/2) e^{i phi};
    // cusp c(0) = 1/4 (the fold boundary F16 re-seen), tail c(pi) = -3/4, top c(pi/2) = 1/4 + i/2. ---
    [Fact]
    public void F97_Cardioid_Anchors_And_Identity()
    {
        Assert.Equal(0.25, Formulas.F97_Cardioid(0.0).Real, 12);
        Assert.Equal(0.0, Formulas.F97_Cardioid(0.0).Imaginary, 12);
        Assert.Equal(-0.75, Formulas.F97_Cardioid(Math.PI).Real, 12);
        Assert.Equal(0.25, Formulas.F97_Cardioid(Math.PI / 2).Real, 12);
        Assert.Equal(0.5, Formulas.F97_Cardioid(Math.PI / 2).Imaginary, 12);
        for (int s = 0; s < 1000; s++)
        {
            double phi = 2.0 * Math.PI * s / 1000.0;
            var z = Formulas.F97_FixedPoint(phi);
            Assert.Equal(0.5, z.Magnitude, 12);                                 // pinned to b = 1/2
            Assert.True((Formulas.F97_Cardioid(phi) - z * (System.Numerics.Complex.One - z)).Magnitude < 1e-15,
                $"the algebraic identity c = z*(1-z*) broke at phi={phi}");
        }
    }

    // --- F74: chromaticity of the (n, n+1) popcount coherence block at J = 0 -- the count
    // c(n, N) = min(n, N-1-n) + 1 and the odd rate ladder 2*gamma0*{1,3,..,2c-1}, pinned by DIRECT
    // ENUMERATION of all popcount-(n, n+1) basis pairs (HD = the Pair disagreement, rate -2*gamma0*HD).
    [Fact]
    public void F74_Chromaticity_And_Ladder_Match_Enumeration()
    {
        for (int N = 4; N <= 9; N++)
            for (int n = 0; n < N; n++)
            {
                var hds = new SortedSet<int>();
                for (int x = 0; x < (1 << N); x++)
                {
                    if (System.Numerics.BitOperations.PopCount((uint)x) != n) continue;
                    for (int y = 0; y < (1 << N); y++)
                        if (System.Numerics.BitOperations.PopCount((uint)y) == n + 1)
                            hds.Add(System.Numerics.BitOperations.PopCount((uint)(x ^ y)));
                }
                int c = Formulas.F74_Chromaticity(n, N);
                Assert.Equal(c, hds.Count);
                Assert.Equal(Enumerable.Range(0, c).Select(i => 2 * i + 1), hds);
                var ladder = Formulas.F74_RateLadder(n, N, 0.05);
                Assert.Equal(c, ladder.Length);
                Assert.Equal(0.1, ladder[0], 12);
                Assert.Equal(2 * 0.05 * (2 * c - 1), ladder[c - 1], 12);
            }
    }

    // --- F94 + F96: the Born-deviation table -- recomputed FROM BELOW by exact dyadic arithmetic
    // on the 16x16 setup (|0+0+>, N = 4 Heisenberg ring at J = gamma = 1, pair (0, 2)): the sym3
    // signature (+8, -4, -4, 0), the unitary normalizations U_2^(01) = 3/4 and U_4^(11) = 3/2, the
    // sym5 element M_5^(11) = -20, then the closed forms: 8/3! = 4/3 = c(2) (F94), the slopes
    // -16/9 and -8/3 via M/((2k+1)U) (F96), and the qudit curve's shape (peak at d = 4, decay
    // back toward 4/3). All entries are dyadic rationals, so the equalities are machine-exact.
    [Fact]
    public void F94_F96_BornDeviationTable_From_Exact_Dyson()
    {
        const int dim = 16;
        var h = new System.Numerics.Complex[dim, dim];          // H at J = 1: (1/4) sum_bonds XX+YY+ZZ, ring
        foreach (var (a, b) in Topology.Ring(4))
            for (int s = 0; s < dim; s++)
            {
                int za = 1 - 2 * ((s >> a) & 1), zb = 1 - 2 * ((s >> b) & 1);
                h[s, s] += 0.25 * za * zb;                                        // ZZ
                if (((s >> a) & 1) != ((s >> b) & 1))
                    h[s, s ^ (1 << a) ^ (1 << b)] += 0.5;                         // (XX+YY)/4 = flip-flop/2
            }
        var rho0 = new System.Numerics.Complex[dim, dim];       // |0+0+><0+0+|: psi[s] = 1/2 iff bits 0, 2 clear
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                if ((i & 0b0101) == 0 && (j & 0b0101) == 0) rho0[i, j] = 0.25;

        System.Numerics.Complex[,] Mul(System.Numerics.Complex[,] a, System.Numerics.Complex[,] b)
        {
            var r = new System.Numerics.Complex[dim, dim];
            for (int i = 0; i < dim; i++)
                for (int m = 0; m < dim; m++)
                    if (a[i, m] != System.Numerics.Complex.Zero)
                        for (int j = 0; j < dim; j++) r[i, j] += a[i, m] * b[m, j];
            return r;
        }
        System.Numerics.Complex[,] LH(System.Numerics.Complex[,] x)     // -i[H, x]
        {
            var hx = Mul(h, x); var xh = Mul(x, h);
            var r = new System.Numerics.Complex[dim, dim];
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++) r[i, j] = -System.Numerics.Complex.ImaginaryOne * (hx[i, j] - xh[i, j]);
            return r;
        }
        System.Numerics.Complex[,] LD(System.Numerics.Complex[,] x)     // sum_l (Z_l x Z_l - x) = -2 Ham(i,j) x_ij
        {
            var r = new System.Numerics.Complex[dim, dim];
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++)
                    r[i, j] = -2.0 * System.Numerics.BitOperations.PopCount((uint)(i ^ j)) * x[i, j];
            return r;
        }
        // pair (0, 2) outcome (a, c): P = sum over bits 1, 3 of the diagonal
        double Outcome(System.Numerics.Complex[,] x, int a, int c)
        {
            double p = 0;
            for (int q1 = 0; q1 < 2; q1++)
                for (int q3 = 0; q3 < 2; q3++)
                { int s = a | (q1 << 1) | (c << 2) | (q3 << 3); p += x[s, s].Real; }
            return p;
        }
        // sym_n^1: the n orderings of (n-1) LH and one LD, applied to rho0
        System.Numerics.Complex[,] Sym(int n)
        {
            var sum = new System.Numerics.Complex[dim, dim];
            for (int pos = 0; pos < n; pos++)                   // LD at position pos from the right
            {
                var x = rho0;
                for (int step = 0; step < n; step++) x = step == pos ? LD(x) : LH(x);
                for (int i = 0; i < dim; i++)
                    for (int j = 0; j < dim; j++) sum[i, j] += x[i, j];
            }
            return sum;
        }

        var sym3 = Sym(3);
        Assert.Equal(8.0, Outcome(sym3, 0, 0), 10);             // the F94 count: 32 diagrams x 1/4
        Assert.Equal(-4.0, Outcome(sym3, 1, 0), 10);            // M_3 singly-flipped |10>
        Assert.Equal(-4.0, Outcome(sym3, 0, 1), 10);            // M_3 singly-flipped |01>, the 0<->2 twin
        Assert.Equal(0.0, Outcome(sym3, 1, 1), 10);             // M_3^(11) = 0, |11> waits for sym5

        var lh2 = LH(LH(rho0));
        Assert.Equal(0.75, Outcome(lh2, 1, 0), 10);             // U_2 singly-flipped = 3/4
        var lh4 = LH(LH(lh2));
        double u4 = Outcome(lh4, 1, 1), m5 = Outcome(Sym(5), 1, 1);
        Assert.Equal(1.5, u4, 10);                              // U_4^(11) = 3/2
        Assert.Equal(-20.0, m5, 10);                            // M_5^(11)

        Assert.Equal(4.0 / 3.0, Outcome(sym3, 0, 0) / 6.0, 12);                 // F94: 8 / 3! = 4/3
        Assert.Equal(4.0 / 3.0, Formulas.F94_QuditCoefficient(2), 12);          // = c(2)
        Assert.Equal(1e-6 * 4.0 / 3.0, Formulas.F94_DominantDeviation(1, 0.01), 12);
        Assert.Equal(-16.0 / 9.0, Formulas.F96_SlopeFromDyson(Outcome(sym3, 1, 0), 1, Outcome(lh2, 1, 0)), 12);
        Assert.Equal(Formulas.F96_SubdominantSlopeSingle(),
                     Formulas.F96_SlopeFromDyson(-4.0, 1, 0.75), 12);
        Assert.Equal(-8.0 / 3.0, Formulas.F96_SlopeFromDyson(m5, 2, u4), 12);
        Assert.Equal(-2.0 * (4.0 / 3.0), Formulas.F96_SubdominantSlopeDouble(), 12);

        Assert.Equal(1.5, Formulas.F94_QuditCoefficient(4), 12);                // the finite-d peak
        Assert.Equal(40.0 / 27.0, Formulas.F94_QuditCoefficient(3), 12);        // refutes c -> d^2/3
        Assert.True(Math.Abs(Formulas.F94_QuditCoefficient(10000) - 4.0 / 3.0) < 1e-3,
            "c(d) must decay back to 4/3 as d -> inf");
    }

    // --- F72: the DD + CC block split of per-site purity -- pinned FROM BELOW on a deterministic
    // dense Hermitian unit-trace rho at N = 5 with ALL joint-popcount sectors populated (NOT
    // positive-semidefinite: the split is a purely kinematic identity, deliberately pinned beyond
    // physical states). The site marginals are computed by a GENERIC partial trace that scans every
    // (u, v) entry and knows nothing about popcount blocks; the block content enters only through
    // projected COPIES of rho. The one-site invisibility of |DeltaN| >= 2 blocks is STRUCTURAL to
    // the single-site trace (that IS F70's proof: |Dpc| >= 2 forces a difference at another site),
    // so its zero is asserted together with the DISCRIMINATING contrast the registry's own k = 2
    // line supplies: the SAME |DeltaN| = 2 content is NONZERO in a two-site marginal -- the zero is
    // the physics of k = 1, not an artifact of the harness. Load-bearing coefficient pin: the
    // assembled 1/2 + DD + CC equals the directly computed Tr(rho_i^2) with both sectors active.
    // No dynamics run, any rho.
    [Fact]
    public void F72_SitePurity_Splits_Blockwise_With_No_Cross_Term()
    {
        int N = 5, dim = 1 << N;
        var rho = new System.Numerics.Complex[dim, dim];        // deterministic pseudo-dense Hermitian
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
            {
                var a = new System.Numerics.Complex((i * 3 + j * 7) % 11 - 5, (i * 5 + j * 2) % 7 - 3);
                var b = new System.Numerics.Complex((j * 3 + i * 7) % 11 - 5, (j * 5 + i * 2) % 7 - 3);
                rho[i, j] = (a + System.Numerics.Complex.Conjugate(b)) / 2.0;
            }
        double tr = 0;
        for (int i = 0; i < dim; i++) tr += rho[i, i].Real;
        for (int i = 0; i < dim; i++) rho[i, i] += (1.0 - tr) / dim;   // unit trace, still Hermitian

        int Dpc(int u, int v) => System.Numerics.BitOperations.PopCount((uint)u)
                               - System.Numerics.BitOperations.PopCount((uint)v);

        // generic partial trace over all sites but `site`: scans EVERY (u, v) pair of the projected
        // rho and keeps rho[u, v] iff u and v agree everywhere except possibly at `site`. No popcount
        // logic in here; `keep` projects rho onto a block class before tracing.
        System.Numerics.Complex[,] Marginal(int site, Func<int, int, bool> keep)
        {
            var m = new System.Numerics.Complex[2, 2];
            for (int u = 0; u < dim; u++)
                for (int v = 0; v < dim; v++)
                    if ((u & ~(1 << site)) == (v & ~(1 << site)) && keep(u, v))
                        m[(u >> site) & 1, (v >> site) & 1] += rho[u, v];
            return m;
        }

        int populatedHigh = 0;                                   // the |DeltaN| >= 2 sectors are genuinely there
        for (int u = 0; u < dim; u++)
            for (int v = 0; v < dim; v++)
                if (Math.Abs(Dpc(u, v)) >= 2 && rho[u, v].Magnitude > 0) populatedHigh++;
        Assert.True(populatedHigh > 100, "the pin needs a rho with real |DeltaN| >= 2 content");

        // the discriminating contrast (the registry's k = 2 doorway): the |DeltaN| = 2 content the
        // single site cannot see IS visible to a two-site marginal (pairs may differ at both sites,
        // so |Dpc| = 2 entries survive the trace). Sites 0 and 1, generic pair partial trace.
        double pairHigh = 0;
        int pairMask = ~((1 << 0) | (1 << 1));
        for (int u = 0; u < dim; u++)
            for (int v = 0; v < dim; v++)
                if ((u & pairMask) == (v & pairMask) && Math.Abs(Dpc(u, v)) == 2)
                    pairHigh += rho[u, v].Magnitude;
        Assert.True(pairHigh > 0.1, "|DeltaN| = 2 content must be visible to a two-site marginal");

        for (int site = 0; site < N; site++)
        {
            var full = Marginal(site, (u, v) => true);
            var dd = Marginal(site, (u, v) => Dpc(u, v) == 0);
            var cc = Marginal(site, (u, v) => Math.Abs(Dpc(u, v)) == 1);
            var high = Marginal(site, (u, v) => Math.Abs(Dpc(u, v)) >= 2);

            for (int a = 0; a < 2; a++)
                for (int b = 0; b < 2; b++)
                {
                    Assert.Equal(0.0, high[a, b].Magnitude, 15);            // F70: >= 2 steps invisible to one site
                    Assert.Equal(0.0, (full[a, b] - dd[a, b] - cc[a, b] - high[a, b]).Magnitude, 12);
                }
            Assert.Equal(0.0, dd[0, 1].Magnitude, 15);                      // DD carries only the diagonal (z)
            Assert.Equal(0.0, cc[0, 0].Magnitude + cc[1, 1].Magnitude, 15); // CC carries only the off-diagonal (x, y)

            double x = 2.0 * full[0, 1].Real, y = -2.0 * full[0, 1].Imaginary;
            double z = (full[0, 0] - full[1, 1]).Real;
            double direct = full[0, 0].Real * full[0, 0].Real + full[1, 1].Real * full[1, 1].Real
                          + 2.0 * full[0, 1].Magnitude * full[0, 1].Magnitude;
            Assert.Equal(direct, Formulas.F72_SitePurity(x, y, z), 9);      // 1/2 + DD + CC, no cross term
            Assert.True(Math.Abs(x) + Math.Abs(y) > 1e-3 && Math.Abs(z) > 1e-3,
                "the pin must exercise both sectors");
        }
    }

    // --- F73: the spatial-sum coherence closure -- sum_i 2*|(rho_i)_{01}(t)|^2 = (1/2) e^{-4 gamma0 t}
    // on the vac-SE coherent probe, pinned FROM BELOW by running the living world (Restless RK4) with a
    // deliberately asymmetric |alpha> under three different U(1) Hamiltonians (XY chain, XXZ chain
    // at zz = 1 i.e. Delta = 2, XY ring): the closure must be blind to all of them. The site-i marginal's
    // off-diagonal is computed inline by partial trace (sum over basis states with bit i = 0). Cross-dock:
    // the (vac, SE) block is F74's n = 0 mono-chromatic block, c(0, N) = 1, whose single Pair rate
    // -2*gamma0 the squared magnitude pays twice.
    [Fact]
    public void F73_SpatialSum_Closure_HBlind_Under_Restless()
    {
        int N = 5, dim = 1 << N;
        double gamma = 0.05;
        Assert.Equal(1, Formulas.F74_Chromaticity(0, N));       // the mono-chromatic end F73 rides
        double[] alpha = { 0.6, -0.3, 0.5, 0.2, -0.51 };        // asymmetric, no XY eigenmode
        double norm = Math.Sqrt(alpha.Sum(a => a * a));
        foreach (var (bonds, zz) in new[] { (Topology.Chain(N), 0.0), (Topology.Chain(N), 1.0), (Topology.Ring(N), 0.0) })
        {
            var w = new Restless(W, N, 1.0, gamma, bonds, zz: zz);
            for (int l = 0; l < N; l++)
                w.SeedCoherence(0, 1 << l, alpha[l] / norm / 2);    // rho0 = (|vac><alpha| + h.c.)/2
            for (int tick = 0; tick <= 1600; tick++)
            {
                if (tick % 400 == 0)
                {
                    double sum = 0, moved = 0;
                    for (int site = 0; site < N; site++)
                    {
                        var m01 = System.Numerics.Complex.Zero; // (rho_site)_{01} = sum_{s: bit site of s = 0} rho[s, s | bit]
                        for (int s = 0; s < dim; s++)
                            if (((s >> site) & 1) == 0) m01 += w[s, s | (1 << site)];
                        sum += 2.0 * m01.Magnitude * m01.Magnitude;
                        double atJ0 = alpha[site] * alpha[site] / (norm * norm)
                                    * Formulas.F73_SpatialSumClosure(gamma, w.T);  // the J = 0 per-site prediction
                        moved += Math.Abs(2.0 * m01.Magnitude * m01.Magnitude - atJ0);
                    }
                    Assert.Equal(Formulas.F73_SpatialSumClosure(gamma, w.T), sum, 9);
                    // the H-rotation must actually happen for "H-blind" to mean anything: at the final
                    // time the per-site pattern has left the J = 0 shape even though the sum has not.
                    if (tick == 1600) Assert.True(moved > 1e-3, "H did not redistribute the per-site coherence");
                }
                if (tick < 1600) w.Step(0.0025);
            }
        }
    }

    // --- F77: the multi-drop MM(0) saturates at 1 bit -- the closed asymptotic pinned against the
    // EXACT F75 mirror-pair sum at full best-k search (the registry's own verified rows), and the
    // rescaled deviation (MM-1)(N+1) descending toward 3/(4 ln 2) = 1.0820.
    [Fact]
    public void F77_MM0_Saturation_Against_Exact_F75_BestK()
    {
        Assert.Equal(1.0820, Formulas.F77_RescaledDeviationLimit(), 4);
        double prev = double.MaxValue;
        foreach (var (N, mm0, resc) in new[] { (101, 1.01078, 1.100), (201, 1.00540, 1.091), (1001, 1.00108, 1.084) })
        {
            double best = 0.0;
            for (int k = 1; k <= N; k++) best = Math.Max(best, Formulas.F75_MirrorPairSum(N, k));
            Assert.Equal(mm0, best, 5);
            Assert.Equal(resc, (best - 1.0) * (N + 1), 3);
            Assert.Equal(Formulas.F77_MMSaturation(N), best, 3);
            double dev = (best - 1.0) * (N + 1);
            Assert.True(dev > Formulas.F77_RescaledDeviationLimit() && dev < prev,
                "the rescaled deviation must descend toward 3/(4 ln 2) from above");
            prev = dev;
        }
    }

    // --- F75: mirror-pair mutual information for single-excitation mirror-symmetric states,
    // MI = 2 h(p) - h(2p) with p the site population; independent of the mirror sign; saturates at
    // 2 bits (a Bell pair) at p = 1/2. Bonding:k populations are the F65 amplitudes squared, and
    // MM(0) = the sum over mirror pairs is O(N), no propagation. Table pins from the registry. ---
    [Fact]
    public void F75_MirrorPair_MI_And_The_Bonding_Sum()
    {
        Assert.Equal(2.0, Formulas.F75_MirrorPairMI(0.5), 12);              // the Bell saturation
        Assert.Equal(0.0, Formulas.F75_MirrorPairMI(0.0), 12);
        Assert.Equal(0.25, Formulas.F75_BondingSitePopulation(5, 2, 0), 12); // (1/3) sin^2(pi/3) = 1/4
        Assert.Equal(0.800, Formulas.F75_MirrorPairSum(5, 1), 3);
        Assert.Equal(1.245, Formulas.F75_MirrorPairSum(5, 2), 3);           // the N=5 maximiser (even k: node at the centre)
        Assert.Equal(0.918, Formulas.F75_MirrorPairSum(5, 3), 3);
        Assert.Equal(1.245, Formulas.F75_MirrorPairSum(7, 4), 3);
        Assert.Equal(1.145, Formulas.F75_MirrorPairSum(11, 6), 3);
        Assert.Equal(0.961, Formulas.F75_MirrorPairSum(13, 7), 3);
    }

    // --- F76: pure-dephasing decay of the mirror-pair MI. The pair coherence decays at 4 gamma0
    // (lambda = e^{-4 gamma0 t}), populations stay; at lambda = 1 the pair entropy is h(2p) (F75
    // recovered), at lambda = 0 it is h(1-2p) + 2p. The 0.93 envelope at gamma0 = 0.05, t = 0.1 is
    // the gamma0 signature, not a hidden constant. ---
    [Fact]
    public void F76_Dephasing_Envelope_Recovers_F75_And_Explains_The_093()
    {
        foreach (double p in new[] { 0.1, 0.25, 0.4 })
        {
            Assert.Equal(Formulas.F75_MirrorPairMI(p), Formulas.F76_MirrorPairMI(p, 1.0), 12);
            Assert.Equal(2 * H2(p) - H2(1 - 2 * p) - 2 * p, Formulas.F76_MirrorPairMI(p, 0.0), 12);
        }
        // the registry table column, N=9/11/13 rows corrected 2026-07-04 against envelope_study.py
        // (the adoption's from-below pin caught the three stale cells; the exact column was right)
        Assert.Equal(0.936, Formulas.F76_Envelope(5, 2, 0.05, 0.1), 3);
        Assert.Equal(0.932, Formulas.F76_Envelope(7, 2, 0.05, 0.1), 3);
        Assert.Equal(0.929, Formulas.F76_Envelope(9, 4, 0.05, 0.1), 3);
        Assert.Equal(0.927, Formulas.F76_Envelope(11, 4, 0.05, 0.1), 3);
        Assert.Equal(0.926, Formulas.F76_Envelope(13, 4, 0.05, 0.1), 3);
        // the envelope is the gamma0 signature, monotone in the watching: gentler, higher
        Assert.Equal(0.964, Formulas.F76_Envelope(5, 2, 0.025, 0.1), 3);
        Assert.Equal(0.888, Formulas.F76_Envelope(5, 2, 0.10, 0.1), 3);
        Assert.True(Formulas.F76_Envelope(5, 2, 0.025, 0.1) > Formulas.F76_Envelope(5, 2, 0.05, 0.1));
        Assert.True(Formulas.F76_Envelope(5, 2, 0.05, 0.1) > Formulas.F76_Envelope(5, 2, 0.10, 0.1));
    }

    static double H2(double x) => x <= 0 || x >= 1 ? 0.0 : -x * Math.Log2(x) - (1 - x) * Math.Log2(1 - x);

    // --- F95: the theta-compass at the quadratic discriminant zero. For z^2 - 2bz + c = 0 the
    // complex-root angle is theta = arctan(sqrt(c/b^2 - 1)) above c = b^2; at b = 1/2 the threshold
    // is 1/4 and the Februar compass arctan(sqrt(4c-1)) is recovered (= the adopted F15); the
    // Lindblad specialization is theta = arctan(Q), the adopted Clock's angle. ---
    [Fact]
    public void F95_Theta_Compass_Docks_Onto_F15_And_The_Clock()
    {
        Assert.Equal(0.0, Formulas.F95_Theta(0.25, 0.5), 12);                       // the degenerate double root
        Assert.True(double.IsNaN(Formulas.F95_Theta(0.2, 0.5)));                    // below threshold: no angle
        foreach (double c in new[] { 1.0 / 3, 0.308, 0.5, 1.0 })
        {
            Assert.Equal(Formulas.F95_ThetaHalf(c), Formulas.F95_Theta(c, 0.5), 12);
            Assert.Equal(Formulas.F15_ThetaDeg(c), Formulas.F95_ThetaHalf(c) * 180.0 / Math.PI, 10);
        }
        foreach (var (j, g) in new[] { (1.0, 0.5), (2.0, 0.5), (0.3, 0.6) })        // theta = arctan(Q)
            Assert.Equal(new Clock(W, j, g).ThetaDeg, Formulas.F95_Theta(g * g + j * j, g) * 180.0 / Math.PI, 10);
        foreach (double b in new[] { -0.5, 0.0, double.NaN, double.PositiveInfinity })
            Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F95_Theta(1.0, b));
    }

    // --- The chain clock (ClockHandLadderClaim adopted): given N, the Clock owns the Takt hand 2 gamma (a
    // Pair's rate at one disagreement), the coherence hand OmegaMem, and the geared angle between them,
    // arctan(Q cos(pi/(N+1))) for N >= 3 and arctan(sqrt(Q^2 - 1)) at N = 2, where the ungeared one-mode
    // dial would read arctan(Q). The gearing is checked against the closed form of the claim; the F95 row
    // checks that the angle is the one between the two hands the object owns (b = Takt, c = Takt^2 +
    // coherence^2). The routes differ by a few ulp (residuals 0 or about 1e-14 degrees), so 10 decimals
    // hold them apart from any wrong gearing (63.43 vs 54.74 at N = 3, Q = 2). ---
    [Fact]
    public void Chain_Clock_Owns_Both_Hands_And_The_Geared_Angle()
    {
        const double g = 0.5;
        foreach (double gg in new[] { 0.5, 0.37 })                                // 0.37: 2 gamma is not 1, so a
        foreach (double q in new[] { 2.0, 3.0 })                                  // wrong gamma factor shows
        foreach (int n in new[] { 2, 3, 4, 5, 8 })
        {
            var c = new Clock(W, q * gg, gg, n);
            Assert.True(c.TaktHand == -new Pair(W, 0, 1, gg).Rate);               // exactly a Pair's k = 1 rate
            Assert.True(c.CoherenceHand == Formulas.OmegaMem(n, q * gg, gg));
            double takt = c.TaktHand!.Value, coh = c.CoherenceHand!.Value;
            Assert.Equal(c.ThetaDeg, Formulas.F95_Theta(takt * takt + coh * coh, takt) * 180.0 / Math.PI, 10);
            double geared = n >= 3 ? Math.Atan(c.Q * Math.Cos(Math.PI / (n + 1))) : Math.Atan(Math.Sqrt(c.Q * c.Q - 1.0));
            Assert.Equal(geared * 180.0 / Math.PI, c.ThetaDeg, 10);
            Assert.True(c.ThetaDeg < new Clock(W, q * gg, gg).ThetaDeg);           // the gearing slows the one-mode dial
            Assert.Equal(new[] { "Q", "theta", "takt", "coherence" }, c.Own);
        }
        Assert.True(new Clock(W, 2.0 * g, g, 2).HandsHeld);                        // N = 2 above its EP
        Assert.Equal(new[] { "Q", "theta" }, new Clock(W, 1.0, g).Own);
        Assert.Equal(0.0, new Clock(W, 0.8 * g, g, 2).ThetaDeg);                   // N = 2 below its EP: the pulled hand stopped
        Assert.False(new Clock(W, 0.8 * g, g, 2).HandsHeld);
        Assert.False(new Clock(W, 1.4 * g, g, 3).HandsHeld);                       // Q*(3) = sqrt 2
        Assert.True(new Clock(W, 1.5 * g, g, 3).HandsHeld);
        Assert.False(new Clock(W, 1.5 * g, g, 4).HandsHeld);                       // Q*(4) = 1.8787...
        Assert.True(new Clock(W, 2.0 * g, g, 4).HandsHeld);
        Assert.Null(new Clock(W, 1.0, g).HandsHeld);
        Assert.Throws<ArgumentOutOfRangeException>(() => new Clock(W, 1.0, g, 1));
    }

    // --- F99: the five canonical trig anchors. alpha(theta) = sin^2(theta)/2 at {0,30,45,60,90}
    // degrees gives the five Pi2 dyadic anchors {0, 1/8, 1/4, 3/8, 1/2}; the non-uniform Dicke
    // weight is c^2 = cos(theta)/(2 sin^2(theta/2)) with the silver ratio 1+sqrt2 at 45 degrees,
    // 2 sqrt3 + 3 at 30, and the uniform Dicke c = 1 at 60. ---
    [Fact]
    public void F99_Five_Canonical_Angles_Give_The_Dyadic_Anchors()
    {
        var anchors = new[] { (0.0, 0.0), (30.0, 0.125), (45.0, 0.25), (60.0, 0.375), (90.0, 0.5) };
        foreach (var (deg, alpha) in anchors)
            Assert.Equal(alpha, Formulas.F99_Alpha(deg * Math.PI / 180.0), 12);
        Assert.Equal(2.0 * Math.Sqrt(3.0) + 3.0, Formulas.F99_DickeWeightSq(30.0 * Math.PI / 180.0), 10);
        Assert.Equal(1.0 + Math.Sqrt(2.0), Formulas.F99_DickeWeightSq(45.0 * Math.PI / 180.0), 10);   // the silver ratio
        Assert.Equal(1.0, Formulas.F99_DickeWeightSq(60.0 * Math.PI / 180.0), 10);                    // uniform Dicke
        Assert.Equal(0.0, Formulas.F99_DickeWeightSq(90.0 * Math.PI / 180.0), 12);
        foreach (double deg in new[] { 30.0, 45.0, 60.0, 90.0 })                    // gamma = c^2/(1+c^2) = cos(theta)
        {
            double c2 = Formulas.F99_DickeWeightSq(deg * Math.PI / 180.0);
            Assert.Equal(Math.Cos(deg * Math.PI / 180.0), c2 / (1.0 + c2), 10);
        }
    }

    // --- F88b: the popcount-coherence Pi^2-odd / memory closed form for (|p> + |q>)/sqrt2. Three
    // alpha anchors from one Krawtchouk identity (0 at popcount-mirror, the K-intermediate ratio,
    // 1/2 generic), the static fraction s from the sector sizes, and the HD = N anchor (GHZ:
    // Pi^2-classical, zero odd content). The adjacent K-intermediate alpha IS the adopted F98. ---
    [Fact]
    public void F88b_Popcount_Coherence_Anchors_And_The_F98_Dock()
    {
        // the three alpha anchors
        Assert.Equal(0.0, Formulas.F88b_Alpha(6, 2, 4), 12);                        // popcount-mirror n_p + n_q = N
        Assert.Equal(0.0, Formulas.F88b_Alpha(6, 3, 3), 12);                        // intra-mirror at N/2 (even N)
        Assert.Equal(0.5, Formulas.F88b_Alpha(7, 1, 3), 12);                        // generic
        foreach (int n in new[] { 4, 6, 8 })                                        // adjacent K-intermediate = F98
            Assert.Equal(Formulas.F98_DickeAsymptote(n), Formulas.F88b_Alpha(n, n / 2, n / 2 + 1), 12);
        // the static fraction: inter- and intra-sector
        Assert.Equal(1.0 / (4 * 15) + 1.0 / (4 * 20), Formulas.F88b_StaticFraction(6, 2, 3), 12);
        Assert.Equal(1.0 / 20, Formulas.F88b_StaticFraction(6, 3, 3), 12);
        // HD = N is Pi^2-classical (GHZ_N, Bell at N=2): zero odd content in memory
        Assert.Equal(0.0, Formulas.F88b_Pi2OddInMemory(4, 0, 4, 4), 12);
        // Generic alpha=1/2 collapses to 1/2 for every s; the mirror case below must not.
        Assert.Equal(0.5, Formulas.F88b_Pi2OddInMemory(7, 1, 3, 2), 12);
        // N=6, (np,nq)=(2,4): alpha=0, s=1/30, so odd/memory=15/29.
        Assert.Equal(15.0 / 29.0, Formulas.F88b_Pi2OddInMemory(6, 2, 4, 2), 12);
        // K-intermediate: (3,4), HD=1 gives alpha=2/7 and s=7/240, hence 118/233.
        Assert.Equal(118.0 / 233.0, Formulas.F88b_Pi2OddInMemory(6, 3, 4, 1), 12);
        // the multi-state Dicke extension: alpha_total = (1 - gamma^2)/2, anchors {1/2, 3/8, 0}
        Assert.Equal(0.5, Formulas.F88b_DickeAlphaTotal(0.0), 12);
        Assert.Equal(0.375, Formulas.F88b_DickeAlphaTotal(0.5), 12);
        Assert.Equal(0.0, Formulas.F88b_DickeAlphaTotal(1.0), 12);
    }

    // --- F124 closed-form dock: E is the k=1 rung of F65 and the two scalar formulas are
    // 2-E and E. The independent transition-matrix and eigenvalue gates live in Diagnostics. ---
    [Fact]
    public void F124_Closed_Forms_Dock_On_The_F65_Rung()
    {
        Assert.Equal(0.5, Formulas.F124_EndWeight(3), 12);                      // sin^2(pi/4) = 1/2 exactly
        foreach (int n in new[] { 3, 4, 5, 8, 20 })
        {
            double edge = Formulas.F65_SingleExcitationRates(n)[0];
            Assert.Equal(edge, Formulas.F124_EndWeight(n), 12);
            Assert.Equal(2.0 - edge, Formulas.F124_FrobeniusNormSq(n), 12);
            Assert.Equal(edge, Formulas.F124_SpectralFloor(n), 12);
        }
        // the floor vanishes as (N+1)^-3: E (N+1)^3 -> 4 pi^2
        Assert.Equal(4.0 * Math.PI * Math.PI, Formulas.F124_EndWeight(2000) * Math.Pow(2001, 3), 3);
    }

    // --- F160: the cracked ring's exact quantization condition, the scalar faces of Crack's exact
    // polynomial. The from-below cross-pin against the matrix lives in CrackTests (the integer
    // identity, the Descartes count); here the faces are pinned against the object's own methods
    // and against the committed numbers of THE_CRACKED_BELL section E. ---
    [Fact]
    public void F160_Crack_Faces_Match_The_Object_And_The_Committed_Rows()
    {
        var comb = new Cyclotomy();
        // the road is Crack's curve, and its two ends vanish on the two combs. The model for the residual
        // at a comb point is the argument reduction of the largest argument, (N+1)k <= (N+1) pi, a few ulp
        // of it: 8 (N+1) pi (1+u^2) eps; measured 3e-14 at N = 12, m = 11, u = 0 against 7e-14
        const double eps = 2.220446049250313e-16;
        foreach (int n in new[] { 5, 12 })
        {
            for (int m = 1; m < n; m++) Assert.True(Math.Abs(Formulas.F160_Road(2.0 * Math.PI * m / n, n, 1.0)) <= 8 * (n + 1) * Math.PI * 2 * eps);
            for (int m = 1; m <= n; m++) Assert.True(Math.Abs(Formulas.F160_Road(Math.PI * m / (n + 1), n, 0.0)) <= 8 * (n + 1) * Math.PI * eps);
            // the face against the OTHER written form of the curve (F160_Road is Crack.G by definition, so
            // Crack.G is not the judge); the two forms part by the argument reduction of sin((N+1)k), an
            // error linear in N: |diff| <= 4 N (1+u^2) eps, the same model CrackTests gates as a law
            for (int i = 1; i < 50; i++)
                Assert.True(Math.Abs(Formulas.F160_Road(Math.PI * i / 50, n, 0.7) - Crack.GSecondForm(Math.PI * i / 50, n, 0.7)) <= 4.0 * n * (1 + 0.49) * 2.220446049250313e-16);
        }
        // the departure count: the law face against the object's Descartes count, both sides of the odd threshold
        foreach (int n in new[] { 8, 9, 12, 15 })
            foreach (long p in new long[] { 5, 10, 11, 12, 13, 15, 20 })
                Assert.Equal(new Crack(comb, n, p, 10).Departures, Formulas.F160_Departures(n, p, 10));
        Assert.Equal(1.25, Formulas.F160_OddThreshold(9));                   // u = (N+1)/(N-1) = 10/8 = 5/4 reduced, delta = 2/8
        Assert.Equal(1.5, Formulas.F160_OddThreshold(5));
        // the split's next order: c_m = 1/2 - 1/(N sin^2 k_m), positive at the band centre, negative at the
        // edge, the m = 1 zero between N = 19 and 20 (root 19.03)
        Assert.InRange(Formulas.F160_SplitCorrection(19, 1), 7.8e-4, 8.0e-4);   // committed +7.9e-4
        Assert.True(Formulas.F160_SplitCorrection(20, 1) < 0);
        Assert.True(0.25 == Formulas.F160_SplitCorrection(4, 1));                // N = 4, m = 1: sin(pi/2) = 1 exactly, so exact
    }

    // --- F161: the collision gap's integer faces. The census itself is pinned in
    // CollisionGapTests; here the faces are pinned against the documented numbers and against
    // the guards, so a facade that quietly stopped delegating would still have to produce them. ---
    [Fact]
    public void F161_Collision_Gap_Faces_Match_The_Documented_Numbers()
    {
        // the two ladders: X_2j = -M_{n+2j} and M_{2j+1}
        Assert.Equal(15, Formulas.F161_OddOrderMultiplier(9, 3));
        Assert.Equal(9, Formulas.F161_OddOrderMultiplier(9, 0));            // never an automorphism
        Assert.Equal(7, Formulas.F161_EvenOrderMultiplier(3));

        // three at every odd firing modulus, by the gcd; one at an even comb, where the gcd route
        // has no content and refuses; the ROT3 shape reaches the same three
        foreach (int n in new[] { 9, 15, 21, 27, 45, 99 })
            Assert.Equal(3, Formulas.F161_FirstUnforcedOddRungByGcd(n));
        foreach (int n in new[] { 12, 20, 24, 30 })
            Assert.Throws<ArgumentException>(() => Formulas.F161_FirstUnforcedOddRungByGcd(n));
        Assert.Equal(3, Formulas.F161_FirstUnforcedRungByShape());

        // what the pieces force at second order: families C and L, met inside the census at
        // n = 20 and n = 30 and a BOUND past it
        Assert.Equal(0L, Formulas.F161_SecondOrderZeroLowerBound(9));
        Assert.Equal(20L, Formulas.F161_SecondOrderZeroLowerBound(20));
        Assert.Equal(40L, Formulas.F161_SecondOrderZeroLowerBound(30));
        Assert.Equal(140L, Formulas.F161_SecondOrderZeroLowerBound(70));
        Assert.Equal(420L, Formulas.F161_SecondOrderZeroLowerBound(210));

        // n is the COMB modulus and a comb needs n >= 5, as the object requires
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F161_OddOrderMultiplier(4, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F161_SecondOrderZeroLowerBound(4));
        Assert.Throws<ArgumentOutOfRangeException>(() => Formulas.F161_FirstUnforcedOddRungByGcd(4));

        // the DELEGATION and not only the numbers: a face that stopped calling the object and answered
        // out of a table of its own would pass every row above
        for (int n = 9; n <= 60; n++)
        {
            Assert.Equal(CollisionGap.SecondOrderZeroLowerBound(n), Formulas.F161_SecondOrderZeroLowerBound(n));
            if (n % 2 == 1)
                Assert.Equal(CollisionGap.FirstUnforcedOddRungByGcd(n), Formulas.F161_FirstUnforcedOddRungByGcd(n));
            for (int j = 0; j <= 5; j++)
                Assert.Equal(CollisionGap.OddOrderMultiplier(n, j), Formulas.F161_OddOrderMultiplier(n, j));
        }
    }

    // --- F157: the blind seat's uniform-chain counts, the scalar faces of BlindSeat's Krylov
    // rank. Literals are the committed run's rows (simulations/results/seat_cut_blindness);
    // the from-below cross-pin against the rank itself lives in BlindSeatTests, so here the
    // faces are pinned against the literals and against the object's own law method. ---
    [Fact]
    public void F157_Blind_Seat_Uniform_Counts_Match_The_Committed_Rows()
    {
        int[] n15zz = { 0, 1, 2, 0, 1, 0, 0, 7, 0, 0, 1, 0, 2, 1, 0 };      // N = 15, ZZ on
        int[] n15xy = { 0, 1, 0, 3, 0, 1, 0, 7, 0, 1, 0, 3, 0, 1, 0 };      // N = 15, ZZ off
        int[] n9zz = { 0, 1, 0, 0, 4, 0, 0, 1, 0 };                          // N = 9, ZZ on
        int[] n9xy = { 0, 1, 0, 1, 4, 1, 0, 1, 0 };                          // N = 9, ZZ off
        for (int j = 0; j < 15; j++)
        {
            Assert.Equal(n15zz[j], Formulas.F157_BlindHeisenberg(15, j));
            Assert.Equal(n15xy[j], Formulas.F157_BlindXY(15, j));
        }
        for (int j = 0; j < 9; j++)
        {
            Assert.Equal(n9zz[j], Formulas.F157_BlindHeisenberg(9, j));
            Assert.Equal(n9xy[j], Formulas.F157_BlindXY(9, j));
        }
        // the odd-N centre carries (N-1)/2 on BOTH books (gcd(N,N) = N; gcd((N+1)/2, N+1) = (N+1)/2)
        foreach (int n in new[] { 5, 9, 15, 21, 199 })
        {
            Assert.Equal((n - 1) / 2, Formulas.F157_BlindHeisenberg(n, (n - 1) / 2));
            Assert.Equal((n - 1) / 2, Formulas.F157_BlindXY(n, (n - 1) / 2));
        }
        // the parity forcing is XY-only, odd seat of an odd chain, profile-free
        Assert.True(Formulas.F157_ParityForcedXY(9, 3));
        Assert.False(Formulas.F157_ParityForcedXY(9, 4));
        Assert.False(Formulas.F157_ParityForcedXY(12, 3));
        // and the faces agree with the object's own law method, both books, every seat
        var world = new World();
        long[] bonds = { 1, 1, 1, 1, 1, 1, 1, 1 };
        var heis = new BlindSeat(world, 9, bonds, heisenberg: true);
        var xy = new BlindSeat(world, 9, bonds, heisenberg: false);
        for (int j = 0; j < 9; j++)
        {
            Assert.Equal(Formulas.F157_BlindHeisenberg(9, j), heis.UniformLaw(j));
            Assert.Equal(Formulas.F157_BlindXY(9, j), xy.UniformLaw(j));
            Assert.Equal(Formulas.F157_ParityForcedXY(9, j), xy.ParityForced(j));
        }
    }
}
