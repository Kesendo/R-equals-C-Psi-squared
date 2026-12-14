using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;
using Mat = RCPsiSquared.Core.Numerics.GaussianRational[,];
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The top coherence orders of the sodium chain, live (<c>experiments/nmr/THE_SODIUM_CHAIN_TOP_ORDERS.md</c>, section
/// "The top coherence orders: one hole"), a child of <see cref="SodiumChainWitness"/> that does not depend on its user
/// point. n spins 3/2, each with its own quadrupolar relaxation, splitting q_k·ZZ_k and offset,
/// coupled on a graph by a_jk·I_z^j I_z^k + b_jk·(I₊^j I₋^k + I₋^j I₊^k). The cells of order 3n − 1 are the 2n holes
/// (|3/2⟩⟨−1/2| or |1/2⟩⟨−3/2| on one nucleus, the triple quantum on every other); with one offset ω and J₀, J₁ the same on
/// every nucleus, L on them, ordered by the hole's nucleus and then bra, ket, is
/// (C₀ − i(3n − 1)ω)·1 − 3J₁·(1 ⊗ [[1, 1], [1, 1]]) − i·K ⊗ diag(1, −1), K = diag(2q_k) + (3/2)·diag(Σ_j a_jk) − 3·(b_jk),
/// C₀ = −3Σ_j(J₁,j + J₂,j) + 3J₁ − 3J₀.
///
/// <para>A different road from the page's verifier (<c>simulations/sodium_top_orders.py</c>, hand-written jump matrices
/// and a table of ladder squares): the cells are acted on by <see cref="CoupledSpinCells"/>, whose one-site generators are
/// Core's <see cref="QuadrupolarGenerator"/> built from the rank-2 tensors T₂ₘ and whose flip-flops are the gauged ladders
/// of <see cref="SpinSpace"/>; exact over ℚ(i), every comparison ==. What is read. The cells, by enumeration: the 2n holes
/// are the whole block at n = 2, 3, 4, the top cell is alone, n(2n + 1) cells one order lower. On seven graphs from two to
/// six nuclei at deterministic rational points (splittings of both signs, every bond's a and b non-zero): the holes share
/// one gauge factor, the top cell's differing, so the block read is the physical one; no image leaves the block; the block
/// is the form entry by entry, beside a control the drawn points tell apart (H acting on both holes alike); what follows from the form is
/// read as well, K ⊗ 1 commuting with the block and (B − c)² = (9J₁² − K²) ⊗ 1, c = C₀ − i(3n − 1)ω − 3J₁, which with
/// K ⊗ 1 commuting gives the eigenvalues c ± √(9J₁² − κ²) and fails with K taken without the hop; only the satellite flip-flop acts on the holes
/// (ladder squares 9, at least one on every hole; the √3 steps, 12, are seen one order lower); the top cell is an
/// eigenoperator at −3Σ(J₁ + J₂) − 3iΣω and a hole is none; and the real part of the block's trace is 2n times −s_B for
/// one bright nucleus, read off <see cref="SodiumChainMirrorLadderClaim.TwiceCentre(IReadOnlyList{ValueTuple{long, long, long}}, int)"/>, not the rung with none. Offsets, J₀ or J₁ per
/// nucleus on the ring of four: the form with the first nucleus's values fails and K ⊗ 1 no longer commutes with the block,
/// while the top cell stays an eigenoperator. The truncations: equal splittings give the full coupling's block, distinct
/// ones the form with b = 0 and not the full block. One and two orders lower: the √3 steps act at 3n − 2, the central
/// flip-flop first at 3n − 3. Rings of three, four and six: χ(K) = Π(x − κ_k) exactly (control: the κ_k without the hop),
/// the uniform vector at κ₀, and at the dipolar point the band's edges. The pair at the page's point. The exceptional
/// point: at a pair tuned to κ = 3J₁ the block is the form, A = B − c has ranks 3, 2, 2 for A, A², A³ (4 off the point),
/// and each eigenvector of K carries a closed 2 × 2, read by <see cref="TwoByTwoExceptionalPointClaim.IsJordanBlock"/>:
/// a Jordan block at κ = 3J₁, not at the other κ. Spins ½ under XXZ couplings, one field, X and Y jumps at one rate and Z
/// jumps at one rate, the same on every site: their blocks
/// (1, N) and (0, N − 1) on three graphs, the same square identity, the corner cell an eigenoperator, and X and Y at unequal
/// rates leaking. Stays in the verifier: the float route (the spectrum from float spin matrices against the error model of
/// the eigensolver, the approach to the exceptional point, the blocks of order ±5, and of order 8 at three nuclei, from the
/// chain verifier's own builder).</para>
///
/// <para>Unequal up and down rates (the section of that name on its own page), gate 10: with one offset, J₀ and both J₁ rates the same on
/// every nucleus and the J₂ pair per nucleus and per direction the block is the form with −3J₁·(1 ⊗ [[1, 1], [1, 1]]) replaced by
/// 1 ⊗ R, R = −3·[[r₋₁, r₊₁], [r₋₁, r₊₁]] in the order bra hole, ket hole, and C₀ with each jump pair at the mean of its rates, on
/// the pair, the ring of three and the star of four, beside controls (r₊₁, r₋₁ or J₀ changed on one nucleus); at gate 8's point
/// with J₁'s two rates 5 and 3 the pair on (1, −1) has d = −72i and is no Jordan block.</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumTopOrdersWitness : IInspectable
{
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);
    private static readonly SpinSpace SpinHalf = SpinSpace.Of(1);

    /// <summary>The graphs of the main gate, as the page's verifier names them.</summary>
    public static readonly IReadOnlyList<(string Name, int Nuclei, (int A, int B)[] Bonds)> GraphList = new[]
    {
        ("pair", 2, new[] { (0, 1) }),
        ("ring of three", 3, new[] { (0, 1), (1, 2), (2, 0) }),
        ("open chain of four", 4, new[] { (0, 1), (1, 2), (2, 3) }),
        ("ring of four", 4, new[] { (0, 1), (1, 2), (2, 3), (3, 0) }),
        ("star of four", 4, new[] { (0, 1), (0, 2), (0, 3) }),
        ("all-to-all five", 5, Enumerable.Range(0, 5).SelectMany(i => Enumerable.Range(i + 1, 4 - i).Select(j => (i, j))).ToArray()),
        ("ring of six", 6, Enumerable.Range(0, 6).Select(i => (i, (i + 1) % 6)).ToArray()),
    };

    /// <summary>A setting on a graph: per nucleus a splitting q_k, an offset ω_k and the rates (J₀, J₁, J₂); per bond a and b;
    /// for unequal up and down rates the rates of the lowering jumps T₂,₋₁ and T₂,₋₂ per nucleus, J₁ and J₂ then being those
    /// of the raising ones.</summary>
    public sealed record Model(int N, (int A, int B)[] Bonds, BigRational[] Q, BigRational[] Omega,
        (long J0, long J1, long J2)[] Rates, BigRational[] A, BigRational[] B, (long J1, long J2)[]? Lowering = null)
    {
        /// <summary>Nucleus k's rates, the lowering ones included where they are given.</summary>
        public QuadrupolarRates RatesOf(int k) => Lowering is null
            ? new QuadrupolarRates(Rates[k].J0, Rates[k].J1, Rates[k].J2)
            : new QuadrupolarRates(Rates[k].J0, Rates[k].J1, Rates[k].J2) { J1Lowering = Lowering[k].J1, J2Lowering = Lowering[k].J2 };
    }

    /// <summary>Gate 8's point: two nuclei, q = 3 and ω = 7 on each, a = 2, b = 1, rates (6, 4, 2) and (6, 4, 5), so
    /// K = [[9, −3], [−3, 9]] has κ = 6 on (1, 1) and κ = 12 = 3J₁ on (1, −1); ω = 7 keeps the 2 × 2's entries Gaussian
    /// integers and is none of the other inputs or their squares.</summary>
    public static Model ExceptionalPointModel { get; } = new(2, new[] { (0, 1) }, new BigRational[] { 3, 3 },
        new BigRational[] { 7, 7 }, new[] { (6L, 4L, 2L), (6L, 4L, 5L) }, new BigRational[] { 2 }, new BigRational[] { 1 });

    /// <summary>One step off it: J₁ = 5 on both nuclei, K unchanged, 3J₁ = 15.</summary>
    public static Model OffExceptionalPointModel { get; } =
        ExceptionalPointModel with { Rates = new[] { (6L, 5L, 2L), (6L, 5L, 5L) } };

    /// <summary>The 2 × 2 that L carries on the plane u ⊗ ℂ² of the cells of order 3n − 1 (u over the nuclei, ℂ² the hole in
    /// the bra and the hole in the ket of <see cref="HoleCells"/>), read off the cells of <paramref name="m"/>, and whether L
    /// keeps that plane (and the cells of that order).</summary>
    public static (bool Closed, Mat Pair) HolePair(Model m, BigRational[] u)
    {
        ArgumentNullException.ThrowIfNull(m);
        ArgumentNullException.ThrowIfNull(u);
        var cells = Build(m);
        var block = cells.Restrict(HoleCells(cells), out int leak);
        var (closed, pair) = PairOf(block, u);
        return (closed && leak == 0, pair);
    }

    /// <summary>One graph of the main gate.</summary>
    public sealed record GraphReading(string Name, int Nuclei, int BondCount, bool OneGaugeFactor, bool TopCellFactorDiffers,
        int Leak, int EntriesThatDiffer, int ControlEntriesThatDiffer, bool CommutesWithKTimesOne, bool SquareIdentity,
        bool SquareControlFails, bool OnlySatelliteFlipFlops, bool TopCellEigenoperator, bool HoleIsNoEigenoperator,
        bool CentreIsTheRung, bool CentreMissesTheEmptyRung)
    {
        public bool Holds => OneGaugeFactor && TopCellFactorDiffers && Leak == 0 && EntriesThatDiffer == 0 && ControlEntriesThatDiffer > 0
            && CommutesWithKTimesOne && SquareIdentity && SquareControlFails && OnlySatelliteFlipFlops && TopCellEigenoperator
            && HoleIsNoEigenoperator && CentreIsTheRung && CentreMissesTheEmptyRung;
    }

    /// <summary>A control on the ring of four: one parameter per nucleus.</summary>
    public sealed record ControlReading(string Label, bool ValuesDiffer, int Leak, int EntriesThatDiffer, bool CommutesWithKTimesOne,
        bool TopCellEigenoperator)
    {
        public bool Holds => ValuesDiffer && Leak == 0 && EntriesThatDiffer > 0 && !CommutesWithKTimesOne && TopCellEigenoperator;
    }

    /// <summary>A ring with one coupling and one splitting: K's characteristic polynomial against Π(x − κ_k), the control
    /// against the κ_k without the hop, and the uniform vector at κ₀.</summary>
    public sealed record RingReading(int N, bool CharpolyMatches, bool ControlWithoutTheHopDiffers, bool UniformIsKappaZero)
    {
        public bool Holds => CharpolyMatches && ControlWithoutTheHopDiffers && UniformIsKappaZero;
    }

    /// <summary>The dipolar coupling on a ring (a = 2d, b = −d/2, d &gt; 0): K's characteristic polynomial against
    /// Π(x − κ_k) at that point, the band's top 2q + 9d, its bottom 2q + 3d reached at even n and above it at odd n.</summary>
    public sealed record BandReading(int N, bool CharpolyMatches, bool TopIs9d, bool BottomAsStated)
    {
        public bool Holds => CharpolyMatches && TopIs9d && BottomAsStated;
    }

    /// <summary>One graph at unequal up and down rates: the form with R = −3·[[r₋₁, r₊₁], [r₋₁, r₊₁]] (bra hole, ket hole) and
    /// its controls, r₊₁, r₋₁ or J₀ changed on the last nucleus.</summary>
    public sealed record UnequalReading(string Name, int Nuclei, int Leak, int EntriesThatDiffer, bool CommutesWithKTimesOne,
        bool TopCellEigenoperator, int RaisingControl, int LoweringControl, int J0Control)
    {
        public bool Holds => Leak == 0 && EntriesThatDiffer == 0 && CommutesWithKTimesOne && TopCellEigenoperator
                             && RaisingControl > 0 && LoweringControl > 0 && J0Control > 0;
    }

    /// <summary>Spins ½ on a graph.</summary>
    public sealed record QubitReading(string Name, int N, int Leak, int EntriesThatDiffer, bool SquareIdentity, bool CornerEigenoperator)
    {
        public bool Holds => Leak == 0 && EntriesThatDiffer == 0 && SquareIdentity && CornerEigenoperator;
    }

    public SodiumTopOrdersWitness()
    {
        // gate 1: the cells
        HoleCellsAreTheBlock = new[] { 2, 3, 4 }.All(n =>
        {
            var c = Empty(n);
            var block = c.CellsOfOrder(3 * n - 1).ToHashSet();
            return block.SetEquals(HoleCells(c)) && block.Count == 2 * n;
        });
        TopCellAlone = new[] { 2, 3, 4 }.All(n =>
        {
            var c = Empty(n);
            return c.CellsOfOrder(3 * n).SequenceEqual(new[] { TopCell(c) });
        });
        OrderBelowCounts = new[] { 2, 3, 4 }.Select(n => (n, Empty(n).CellsOfOrder(3 * n - 2).Count())).ToArray();

        // gate 2: the seven graphs
        var draw = new DeterministicRationals(20261211);
        var graphs = new List<GraphReading>();
        var drawnQ = new List<BigRational>();
        var drawnOmega = new List<BigRational>();
        foreach (var (name, n, bonds) in GraphList)
        {
            var m = RandomModel(n, bonds, draw);
            drawnQ.AddRange(m.Q);
            drawnOmega.Add(m.Omega[0]);
            graphs.Add(ReadGraph(name, m));
        }
        Graphs = graphs;
        SplittingsOfBothSigns = drawnQ.Any(q => q.Sign > 0) && drawnQ.Any(q => q.Sign < 0);
        OffsetsDrawnNonZero = drawnOmega.All(w => !w.IsZero);

        var rates = new QuadrupolarRates(5, 3, 7);
        var h = SecularHamiltonian.Of(new BigRational(-9, 7), new BigRational(4, 5));
        OneSiteGeneratorIsTheStringGenerator = GM.AreEqual(OneSite(rates, h), Spin32Strings.Generator(rates, h));

        // gate 3: the controls on the ring of four
        var (_, n4, ring4) = GraphList.Single(g => g.Name == "ring of four");
        var baseModel = RandomModel(n4, ring4, draw);
        Controls = new[]
        {
            ReadControl("offsets per nucleus", baseModel with { Omega = baseModel.Omega.Select((w, k) => w + new BigRational(k, 3)).ToArray() }),
            ReadControl("J₀ per nucleus", baseModel with { Rates = baseModel.Rates.Select((r, k) => (r.J0 + k, r.J1, r.J2)).ToArray() }),
            ReadControl("J₁ per nucleus", baseModel with { Rates = baseModel.Rates.Select((r, k) => (r.J0, r.J1 + k, r.J2)).ToArray() }),
        };

        // gate 4: the truncations on the ring of four
        var equal = baseModel with { Q = Enumerable.Repeat(baseModel.Q[0], n4).ToArray() };
        var equalFull = Build(equal).Restrict(HoleCells(Build(equal)), out _);
        var equalTrunc = Build(equal, secular: true).Restrict(HoleCells(Build(equal)), out int leakEqual);
        EqualTruncationIsTheFullCoupling = leakEqual == 0 && GM.AreEqual(equalTrunc, equalFull)
            && GM.AreEqual(equalTrunc, Predicted(equal, KMatrix(equal)));
        var distinct = baseModel with { Q = Enumerable.Range(0, n4).Select(k => baseModel.Q[0] + new BigRational(k, 3)).ToArray() };
        var distinctTrunc = Build(distinct, secular: true).Restrict(HoleCells(Build(distinct)), out int leakDistinct);
        var ising = distinct with { B = distinct.B.Select(_ => BigRational.Zero).ToArray() };
        UnequalTruncationIsTheIsingForm = leakDistinct == 0 && GM.AreEqual(distinctTrunc, Predicted(ising, KMatrix(ising)));
        UnequalTruncationDiffersFromTheFullCoupling =
            !GM.AreEqual(distinctTrunc, Build(distinct).Restrict(HoleCells(Build(distinct)), out _));

        // gate 5: one and two orders lower, the ring of three at its drawn point
        var (_, n3, ring3) = GraphList.Single(g => g.Name == "ring of three");
        var three = Build(RandomModel(n3, ring3, draw));
        var below = three.CellsOfOrder(3 * n3 - 2).SelectMany(c => three.FlipFlopLadderSquares(c)).ToList();
        var twoBelow = three.CellsOfOrder(3 * n3 - 3).SelectMany(c => three.FlipFlopLadderSquares(c)).ToList();
        SqrtThreeStepsOneOrderLower = below.Count(x => x == 12);
        CentralFlipFlopsOneOrderLower = below.Count(x => x == 16);
        CentralFlipFlopsTwoOrdersLower = twoBelow.Count(x => x == 16);

        // gate 6: rings and the dipolar band
        Rings = new[] { 3, 4, 6 }.Select(n => ReadRing(n, new BigRational(9, 10), new BigRational(7, 10), new BigRational(-2, 5))).ToArray();
        Bands = new[] { 3, 4, 6 }.Select(n => ReadBand(n, new BigRational(-3, 7), new BigRational(5, 3))).ToArray();

        // gate 7: two nuclei at the page's point
        var (pj0, pj1, pj2, pd) = SodiumChainWitness.PagePoint;
        var page = new Model(2, new[] { (0, 1) }, new[] { BigRational.Zero, BigRational.Zero },
            new BigRational[] { SodiumChainWitness.FullOmega, SodiumChainWitness.FullOmega },
            new[] { (pj0, pj1, pj2), (pj0, pj1, pj2) }, new BigRational[] { 2 * pd }, new[] { new BigRational(-pd, 2) });
        var pageK = KMatrix(page);
        PagePointK = pageK;
        var pageCells = Build(page);
        var pageBlock = pageCells.Restrict(HoleCells(pageCells), out int pageLeak);
        PagePointBlockIsTheForm = pageLeak == 0 && GM.AreEqual(pageBlock, Predicted(page, pageK)) && SquareIdentityHolds(pageBlock, page, pageK);
        PagePointKCharpoly = BigRationalMatrixCharpoly.Characteristic(pageK);
        PagePointCentre = Centre(page);

        // gate 8: the exceptional point; K = [[9, −3], [−3, 9]] has κ = 6 on (1, 1) and κ = 12 = 3J₁ on (1, −1)
        var ep = ExceptionalPointModel;
        var epK = KMatrix(ep);
        EpKCharpoly = BigRationalMatrixCharpoly.Characteristic(epK);
        var epCells = Build(ep);
        var epBlock = epCells.Restrict(HoleCells(epCells), out int epLeak);
        EpBlockIsTheForm = epLeak == 0 && GM.AreEqual(epBlock, Predicted(ep, epK));
        var shifted = Shifted(epBlock, ep);
        var shifted2 = GM.Multiply(shifted, shifted);
        (EpRankA, EpRankASquared, EpRankACubed) = (GM.Rank(shifted), GM.Rank(shifted2), GM.Rank(GM.Multiply(shifted2, shifted)));
        var off = OffExceptionalPointModel;
        var offCells = Build(off);
        OffEpRankA = GM.Rank(Shifted(offCells.Restrict(HoleCells(offCells), out _), off));
        var (closedAt12, pairAt12) = PairOf(epBlock, new BigRational[] { 1, -1 });
        var (closedAt6, pairAt6) = PairOf(epBlock, new BigRational[] { 1, 1 });
        EpPairsAreClosed = closedAt12 && closedAt6;
        EpJordanAtThreeJ1 = TwoByTwoExceptionalPointClaim.IsJordanBlock(pairAt12);
        EpRegularAtTheOtherKappa = !TwoByTwoExceptionalPointClaim.IsJordanBlock(pairAt6);

        // gate 9: spins 1/2
        var qubitDraw = new DeterministicRationals(1981);
        var qubits = new List<QubitReading>();
        bool fieldsAndZRatesNonZero = true;
        QubitModel? last = null;
        foreach (var name in new[] { "ring of three", "star of four", "ring of six" })
        {
            var (_, n, bonds) = GraphList.Single(g => g.Name == name);
            last = RandomQubitModel(n, bonds, qubitDraw);
            qubits.Add(ReadQubits(name, last));
            fieldsAndZRatesNonZero &= !last.H.IsZero && !last.Gz.IsZero;
        }
        Qubits = qubits;
        FieldsAndZRatesDrawnNonZero = fieldsAndZRatesNonZero;
        var unequal = last! with { Gy = last.Gx + 1 };
        var uc = BuildQubits(unequal);
        uc.Restrict(QubitHoleCells(uc), out int qubitLeak);
        UnequalXYLeak = qubitLeak;

        // gate 10: unequal up and down rates. J₀ and both J₁ rates common, the J₂ pair per nucleus and per direction.
        var upDown = new DeterministicRationals(20261213);
        var readings = new List<UnequalReading>();
        foreach (var name in new[] { "pair", "ring of three", "star of four" })
        {
            var (_, n, bonds) = GraphList.Single(g => g.Name == name);
            var m = RandomModel(n, bonds, upDown);
            long lower1 = m.Rates[0].J1 + upDown.Next(1, 9);
            m = m with
            {
                Rates = m.Rates.Select(r => (r.J0, r.J1, upDown.Next(2, 20))).ToArray(),
                Lowering = Enumerable.Range(0, n).Select(_ => (lower1, upDown.Next(2, 20))).ToArray(),
            };
            readings.Add(ReadUnequal(name, m));
        }
        UnequalRates = readings;
        // the exceptional point of gate 8 with J₁'s two rates 5 and 3 (mean 4, 3·4 = 12 = κ on (1, −1))
        var split = ExceptionalPointModel with
        {
            Rates = new[] { (6L, 5L, 2L), (6L, 5L, 5L) },
            Lowering = new[] { (3L, 2L), (3L, 5L) },
        };
        var splitCells = Build(split);
        var splitBlock = splitCells.Restrict(HoleCells(splitCells), out int splitLeak);
        var (splitClosed, splitPair) = PairOf(splitBlock, new BigRational[] { 1, -1 });
        UnequalEpBlockIsTheForm = splitLeak == 0 && GM.AreEqual(splitBlock, Predicted(split, KMatrix(split)));
        UnequalEpPairClosed = splitClosed;
        UnequalEpD = TwoByTwoExceptionalPointClaim.D(splitPair);
        UnequalEpIsNoJordanBlock = !TwoByTwoExceptionalPointClaim.IsJordanBlock(splitPair);
    }

    // gate 1
    public bool HoleCellsAreTheBlock { get; }
    public bool TopCellAlone { get; }
    public IReadOnlyList<(int N, int Count)> OrderBelowCounts { get; }
    public bool OrderBelowCountsAsStated => OrderBelowCounts.All(x => x.Count == x.N * (2 * x.N + 1));

    // gate 2
    public IReadOnlyList<GraphReading> Graphs { get; }
    public bool SplittingsOfBothSigns { get; }

    /// <summary>The drawn offset of every graph is non-zero, so "one offset" is read on an input that can break it.</summary>
    public bool OffsetsDrawnNonZero { get; }
    public bool OneSiteGeneratorIsTheStringGenerator { get; }
    public bool GraphsHold => Graphs.Count == 7 && Graphs.All(g => g.Holds) && SplittingsOfBothSigns && OffsetsDrawnNonZero
        && OneSiteGeneratorIsTheStringGenerator;

    // gate 3
    public IReadOnlyList<ControlReading> Controls { get; }

    // gate 4
    public bool EqualTruncationIsTheFullCoupling { get; }
    public bool UnequalTruncationIsTheIsingForm { get; }
    public bool UnequalTruncationDiffersFromTheFullCoupling { get; }
    public bool TruncationsHold => EqualTruncationIsTheFullCoupling && UnequalTruncationIsTheIsingForm && UnequalTruncationDiffersFromTheFullCoupling;

    // gate 5
    public int SqrtThreeStepsOneOrderLower { get; }
    public int CentralFlipFlopsOneOrderLower { get; }
    public int CentralFlipFlopsTwoOrdersLower { get; }
    public bool OrdersBelowAsStated => SqrtThreeStepsOneOrderLower > 0 && CentralFlipFlopsOneOrderLower == 0 && CentralFlipFlopsTwoOrdersLower > 0;

    // gate 6
    public IReadOnlyList<RingReading> Rings { get; }
    public IReadOnlyList<BandReading> Bands { get; }
    public bool RingsHold => Rings.All(r => r.Holds) && Bands.All(b => b.Holds);

    // gate 7
    public BigRational[,] PagePointK { get; }
    public BigRational[] PagePointKCharpoly { get; }
    public bool PagePointBlockIsTheForm { get; }
    public BigRational PagePointCentre { get; }
    public bool PagePointAsStated =>
        PagePointK[0, 0] == 12 && PagePointK[0, 1] == 6 && PagePointK[1, 0] == 6 && PagePointK[1, 1] == 12
        && PagePointKCharpoly.SequenceEqual(new BigRational[] { 108, -24, 1 })          // κ = 6 and 18
        && PagePointCentre == -54 && PagePointBlockIsTheForm;

    // gate 8
    public BigRational[] EpKCharpoly { get; }
    public bool EpBlockIsTheForm { get; }
    public int EpRankA { get; }
    public int EpRankASquared { get; }
    public int EpRankACubed { get; }
    public int OffEpRankA { get; }
    public bool EpPairsAreClosed { get; }
    public bool EpJordanAtThreeJ1 { get; }
    public bool EpRegularAtTheOtherKappa { get; }
    public bool ExceptionalPointIsAJordanBlock =>
        EpKCharpoly.SequenceEqual(new BigRational[] { 72, -18, 1 })                     // κ = 6 and 12 = 3J₁
        && EpBlockIsTheForm && EpRankA == 3 && EpRankASquared == 2 && EpRankACubed == 2 && OffEpRankA == 4
        && EpPairsAreClosed && EpJordanAtThreeJ1 && EpRegularAtTheOtherKappa;

    // gate 9
    public IReadOnlyList<QubitReading> Qubits { get; }
    public int UnequalXYLeak { get; }
    /// <summary>The drawn field and Z rate of every spin-½ graph are non-zero.</summary>
    public bool FieldsAndZRatesDrawnNonZero { get; }
    public bool QubitsHold => Qubits.All(q => q.Holds) && UnequalXYLeak > 0 && FieldsAndZRatesDrawnNonZero;

    // gate 10
    public IReadOnlyList<UnequalReading> UnequalRates { get; }
    public bool UnequalEpBlockIsTheForm { get; }
    public bool UnequalEpPairClosed { get; }
    public GaussianRational UnequalEpD { get; }
    public bool UnequalEpIsNoJordanBlock { get; }
    /// <summary>At J₁'s rates 5 and 3 the pair at κ = 12 has d = ((3(r₊ + r₋)/2)² − κ²) + 3iκ(r₋ − r₊) = −72i: no exceptional point.</summary>
    public bool UnequalRatesHold => UnequalRates.Count == 3 && UnequalRates.All(u => u.Holds) && UnequalEpBlockIsTheForm && UnequalEpPairClosed
                                    && UnequalEpD == new GaussianRational(0, -72) && UnequalEpIsNoJordanBlock;

    public bool Holds => HoleCellsAreTheBlock && TopCellAlone && OrderBelowCountsAsStated && GraphsHold && Controls.All(c => c.Holds)
        && TruncationsHold && OrdersBelowAsStated && RingsHold && PagePointAsStated && ExceptionalPointIsAJordanBlock && QubitsHold
        && UnequalRatesHold;

    // ===== the building blocks =====

    private static Mat OneSite(QuadrupolarRates rates, SecularHamiltonian h) => new QuadrupolarGenerator(Spin32, rates, h).Gauged();

    private static CoupledSpinCells Empty(int n) =>
        new(Spin32, Enumerable.Range(0, n).Select(_ => GM.Zero(16)).ToArray());

    /// <summary>The generator of a model, the full coupling or, with <paramref name="secular"/>, the coupling truncated to
    /// the shells of Σ q_k·m_k².</summary>
    public static CoupledSpinCells Build(Model m, bool secular = false)
    {
        ArgumentNullException.ThrowIfNull(m);
        var gens = Enumerable.Range(0, m.N)
            .Select(k => OneSite(m.RatesOf(k), SecularHamiltonian.Of(m.Q[k], m.Omega[k])))
            .ToArray();
        var ising = m.Bonds.Select((b, e) => CoupledSpinCells.DiagonalBond.Ising(Spin32, b.A, b.B, m.A[e])).ToArray();
        var flips = m.Bonds.Select((b, e) => new CoupledSpinCells.FlipFlop(b.A, b.B, m.B[e])).ToArray();
        return new CoupledSpinCells(Spin32, gens, diagonalBonds: ising, flipFlops: flips, secularSplittings: secular ? m.Q : null);
    }

    /// <summary>The 2n holes, ordered by nucleus and then the hole in the bra (|3/2⟩⟨−1/2|), the hole in the ket (|1/2⟩⟨−3/2|).</summary>
    public static Cell[] HoleCells(CoupledSpinCells c)
    {
        ArgumentNullException.ThrowIfNull(c);
        int n = c.Sites;
        var top = new int[n];
        var bottom = Enumerable.Repeat(3, n).ToArray();
        var cells = new List<Cell>();
        for (int k = 0; k < n; k++)
        {
            var braHole = (int[])bottom.Clone(); braHole[k] = 2;
            cells.Add(new Cell(c.StateOf(top), c.StateOf(braHole)));
            var ketHole = (int[])top.Clone(); ketHole[k] = 1;
            cells.Add(new Cell(c.StateOf(ketHole), c.StateOf(bottom)));
        }
        return cells.ToArray();
    }

    public static Cell TopCell(CoupledSpinCells c)
    {
        ArgumentNullException.ThrowIfNull(c);
        return new Cell(c.StateOf(new int[c.Sites]), c.StateOf(Enumerable.Repeat(3, c.Sites).ToArray()));
    }

    /// <summary>K = diag(2q_k) + (3/2)·diag(Σ_j a_jk) − 3·(b_jk).</summary>
    public static BigRational[,] KMatrix(Model m)
    {
        ArgumentNullException.ThrowIfNull(m);
        var k = Zeros(m.N);
        for (int i = 0; i < m.N; i++) k[i, i] = 2 * m.Q[i];
        for (int e = 0; e < m.Bonds.Length; e++)
        {
            var (a, b) = m.Bonds[e];
            k[a, a] += new BigRational(3, 2) * m.A[e];
            k[b, b] += new BigRational(3, 2) * m.A[e];
            k[a, b] -= 3 * m.B[e];
            k[b, a] -= 3 * m.B[e];
        }
        return k;
    }

    /// <summary>C₀ = −3Σ_j(J₁,j + J₂,j) + 3J₁ − 3J₀, with J₀ and J₁ read off the first nucleus; at unequal rates
    /// −(3/2)·Σ_j Σ_q (r₊q + r₋q)_j + (3/2)(r₊₁ + r₋₁) − 3J₀, each jump pair at the mean of its two rates.</summary>
    private static BigRational C0(Model m)
    {
        var sum = BigRational.Zero;
        for (int j = 0; j < m.N; j++)
            foreach (int q in new[] { 1, -1, 2, -2 }) sum += m.RatesOf(j).ByOrder(q);
        var r0 = m.RatesOf(0);
        return -new BigRational(3, 2) * sum + new BigRational(3, 2) * (r0.ByOrder(1) + r0.ByOrder(-1)) - 3 * r0.J0;
    }

    /// <summary>The real centre C₀ − 3J₁ of every 2 × 2, J₁ the mean of its pair's two rates where they differ.</summary>
    private static BigRational Centre(Model m) => C0(m) - new BigRational(3, 2) * (m.RatesOf(0).ByOrder(1) + m.RatesOf(0).ByOrder(-1));

    /// <summary>A = B − c·1, c = C₀ − i(3n − 1)ω − 3J₁.</summary>
    private static Mat Shifted(Mat block, Model m)
    {
        var c = Centre(m) - GaussianRational.I * ((3 * m.N - 1) * m.Omega[0]);
        return GM.Subtract(block, GM.Scale(GM.Identity(2 * m.N), c));
    }

    /// <summary>The page's form on the holes; with <paramref name="evenH"/> the control in which H acts on both holes alike.</summary>
    public static Mat Predicted(Model m, BigRational[,] k, bool evenH = false)
    {
        ArgumentNullException.ThrowIfNull(m);
        int n = m.N;
        var r0 = m.RatesOf(0);
        var c0 = C0(m);
        var phase = -GaussianRational.I * ((3 * n - 1) * m.Omega[0]);
        var p = GM.Zero(2 * n);
        for (int r = 0; r < 2 * n; r++)
            for (int c = 0; c < 2 * n; c++)
            {
                int site = r / 2, f = r % 2, site2 = c / 2, f2 = c % 2;
                var v = GaussianRational.Zero;
                if (site == site2)
                {
                    v += -3 * r0.ByOrder(f2 == 0 ? -1 : 1);   // the hole in the bra is left by T₂,₋₁, the hole in the ket by T₂,₊₁
                    if (f == f2) v += c0 + phase;
                }
                if (f == f2 && !k[site, site2].IsZero)
                {
                    int sign = f == 0 || evenH ? 1 : -1;
                    v += -GaussianRational.I * (sign * k[site, site2]);
                }
                p[r, c] = v;
            }
        return p;
    }

    /// <summary>K ⊗ 1 on the holes, ordered by nucleus and then bra, ket.</summary>
    private static Mat KTimesOne(BigRational[,] k)
    {
        int n = k.GetLength(0);
        var m = GM.Zero(2 * n);
        for (int r = 0; r < 2 * n; r++)
            for (int c = 0; c < 2 * n; c++)
                if (r % 2 == c % 2) m[r, c] = k[r / 2, c / 2];
        return m;
    }

    private static bool Commute(Mat a, Mat b) => GM.AreEqual(GM.Multiply(a, b), GM.Multiply(b, a));

    /// <summary>(B − c)² = (9J₁²·1 − K²) ⊗ 1: with A = B − c = −3J₁·(1 ⊗ X) − i·K ⊗ diag(1, −1), X and diag(1, −1)
    /// anticommute and each squares to 1, so A² = (9J₁² − K²) ⊗ 1; each eigenvector of K with eigenvalue κ carries a 2 × 2
    /// whose eigenvalues are c ± √(9J₁² − κ²).</summary>
    private static bool SquareIdentityHolds(Mat block, Model m, BigRational[,] k)
    {
        if (m.RatesOf(0).HasUnequalPair) throw new InvalidOperationException("the square identity is the equal-rate form.");
        int n = m.N;
        var j1 = (BigRational)m.Rates[0].J1;
        var a = Shifted(block, m);
        var target = GM.Zero(2 * n);
        var k2 = Multiply(k, k);
        for (int r = 0; r < 2 * n; r++)
            for (int col = 0; col < 2 * n; col++)
                if (r % 2 == col % 2)
                    target[r, col] = (r / 2 == col / 2 ? 9 * j1 * j1 : BigRational.Zero) - k2[r / 2, col / 2];
        return GM.AreEqual(GM.Multiply(a, a), target);
    }

    /// <summary>The 2 × 2 an eigenvector v of K carries, M[f, f′] = (v ⊗ e_f)ᵀ·B·(v ⊗ e_f′)/(vᵀv), and whether it is closed:
    /// B·(v ⊗ e_f′) = v ⊗ (M·e_f′) exactly.</summary>
    private static (bool Closed, Mat Pair) PairOf(Mat block, BigRational[] v)
    {
        int n = v.Length;
        var norm = v.Aggregate(BigRational.Zero, (s, x) => s + x * x);
        var pair = GM.Zero(2);
        for (int f = 0; f < 2; f++)
            for (int f2 = 0; f2 < 2; f2++)
            {
                var s = GaussianRational.Zero;
                for (int a = 0; a < n; a++)
                    for (int b = 0; b < n; b++) s += v[a] * block[2 * a + f, 2 * b + f2] * v[b];
                pair[f, f2] = s / norm;
            }
        bool closed = true;
        for (int f2 = 0; f2 < 2 && closed; f2++)
            for (int a = 0; a < n && closed; a++)
                for (int f = 0; f < 2 && closed; f++)
                {
                    var image = GaussianRational.Zero;
                    for (int b = 0; b < n; b++) image += block[2 * a + f, 2 * b + f2] * v[b];
                    closed = image == v[a] * pair[f, f2];
                }
        return (closed, pair);
    }

    private static bool IsEigenoperator(CoupledSpinCells cells, Cell cell, GaussianRational value)
    {
        var image = cells.Apply(cell);
        return image.Count == 1 && image.TryGetValue(cell, out var v) && v == value;
    }

    private static bool IsAnyEigenoperator(CoupledSpinCells cells, Cell cell)
    {
        var image = cells.Apply(cell);
        return image.Count == 1 && image.ContainsKey(cell);
    }

    private static GaussianRational TopValue(Model m) =>
        -new BigRational(3, 2) * Enumerable.Range(0, m.N).Aggregate(BigRational.Zero, (s, k) => s + new[] { 1, -1, 2, -2 }.Aggregate(BigRational.Zero, (t, q) => t + m.RatesOf(k).ByOrder(q)))
        - 3 * GaussianRational.I * m.Omega.Aggregate(BigRational.Zero, (s, w) => s + w);

    private GraphReading ReadGraph(string name, Model m)
    {
        var cells = Build(m);
        var holes = HoleCells(cells);
        var factor = cells.GaugeFactorSquared(holes[0]);
        bool oneFactor = holes.All(h => cells.GaugeFactorSquared(h) == factor);
        bool topFactorDiffers = cells.GaugeFactorSquared(TopCell(cells)) != factor;
        var block = cells.Restrict(holes, out int leak);
        var k = KMatrix(m);
        int differ = Differing(block, Predicted(m, k));
        int control = Differing(block, Predicted(m, k, evenH: true));
        bool commutes = Commute(block, KTimesOne(k));
        bool square = SquareIdentityHolds(block, m, k);
        bool squareControl = !SquareIdentityHolds(block, m, KMatrix(m with { B = m.B.Select(_ => BigRational.Zero).ToArray() }));
        bool satellite = holes.All(h =>
        {
            var squares = cells.FlipFlopLadderSquares(h);
            return squares.Count > 0 && squares.All(x => x == 9);
        });
        bool top = IsEigenoperator(cells, TopCell(cells), TopValue(m));
        bool holeNotEigen = holes.All(h => !IsAnyEigenoperator(cells, h));
        var rates = m.Rates;
        // the centre read off the block: Re tr B = 2n·(C₀ − 3J₁), and C₀ − 3J₁ = −s_B for one bright nucleus
        var reTrace = Enumerable.Range(0, 2 * m.N).Aggregate(BigRational.Zero, (s, i) => s + block[i, i].Re);
        BigRational TwiceRungTimesSize(int mask) => (BigRational)SodiumChainMirrorLadderClaim.TwiceCentre(rates, mask) * (2 * m.N);
        bool centre = Enumerable.Range(0, m.N).All(s => 2 * reTrace == -TwiceRungTimesSize(1 << s));
        bool centreControl = 2 * reTrace != -TwiceRungTimesSize(0);
        return new GraphReading(name, m.N, m.Bonds.Length, oneFactor, topFactorDiffers, leak, differ, control, commutes, square,
            squareControl, satellite, top, holeNotEigen, centre, centreControl);
    }

    private UnequalReading ReadUnequal(string name, Model m)
    {
        int Differ(Model x)
        {
            var c = Build(x);
            return Differing(c.Restrict(HoleCells(c), out _), Predicted(x, KMatrix(x)));   // the form with the first nucleus's values
        }
        var cells = Build(m);
        var block = cells.Restrict(HoleCells(cells), out int leak);
        var k = KMatrix(m);
        int last = m.N - 1;
        var raising = m with { Rates = m.Rates.Select((r, j) => j == last ? (r.J0, r.J1 + 1, r.J2) : r).ToArray() };
        var lowering = m with { Lowering = m.Lowering!.Select((r, j) => j == last ? (r.J1 + 1, r.J2) : r).ToArray() };
        var j0 = m with { Rates = m.Rates.Select((r, j) => j == last ? (r.J0 + 1, r.J1, r.J2) : r).ToArray() };
        return new UnequalReading(name, m.N, leak, Differing(block, Predicted(m, k)), Commute(block, KTimesOne(k)),
            IsEigenoperator(cells, TopCell(cells), TopValue(m)), Differ(raising), Differ(lowering), Differ(j0));
    }

    private ControlReading ReadControl(string label, Model m)
    {
        bool differ = m.Omega.Distinct().Count() > 1 || m.Rates.Select(r => r.J0).Distinct().Count() > 1
                      || m.Rates.Select(r => r.J1).Distinct().Count() > 1;
        var cells = Build(m);
        var block = cells.Restrict(HoleCells(cells), out int leak);
        var k = KMatrix(m);
        return new ControlReading(label, differ, leak, Differing(block, Predicted(m, k)), Commute(block, KTimesOne(k)),
            IsEigenoperator(cells, TopCell(cells), TopValue(m)));
    }

    private static RingReading ReadRing(int n, BigRational q, BigRational a, BigRational b)
    {
        var k = RingK(n, q, a, b);
        var kappas = Kappas(n, q, a, b);
        var charpoly = BigRationalMatrixCharpoly.Characteristic(k);
        var hopless = Enumerable.Repeat(2 * q + 3 * a, n).Aggregate(new[] { BigRational.One }, MultiplyByRoot);
        bool uniform = Enumerable.Range(0, n).All(i =>
            Enumerable.Range(0, n).Aggregate(BigRational.Zero, (s, j) => s + k[i, j]) == kappas[0]);
        return new RingReading(n, charpoly.SequenceEqual(kappas.Aggregate(new[] { BigRational.One }, MultiplyByRoot)),
            !charpoly.SequenceEqual(hopless), uniform);
    }

    private static BandReading ReadBand(int n, BigRational q, BigRational d)
    {
        var k = RingK(n, q, 2 * d, -d / 2);
        var kappas = Kappas(n, q, 2 * d, -d / 2);
        bool charpoly = BigRationalMatrixCharpoly.Characteristic(k).SequenceEqual(kappas.Aggregate(new[] { BigRational.One }, MultiplyByRoot));
        var top = kappas.Aggregate((x, y) => Compare(x, y) >= 0 ? x : y);
        var bottom = kappas.Aggregate((x, y) => Compare(x, y) <= 0 ? x : y);
        bool bottomAsStated = n % 2 == 0 ? bottom == 2 * q + 3 * d : Compare(bottom, 2 * q + 3 * d) > 0;
        return new BandReading(n, charpoly, top == 2 * q + 9 * d, bottomAsStated);
    }

    /// <summary>K of a ring of n nuclei with one splitting q and one coupling (a, b) on every bond.</summary>
    private static BigRational[,] RingK(int n, BigRational q, BigRational a, BigRational b)
    {
        var bonds = Enumerable.Range(0, n).Select(i => (i, (i + 1) % n)).ToArray();
        return KMatrix(new Model(n, bonds, Enumerable.Repeat(q, n).ToArray(), Enumerable.Repeat(BigRational.Zero, n).ToArray(),
            Enumerable.Repeat((1L, 1L, 1L), n).ToArray(), Enumerable.Repeat(a, n).ToArray(), Enumerable.Repeat(b, n).ToArray()));
    }

    /// <summary>κ_k = 2q + 3a − 6b·cos(2πk/n) for the rings whose cosines are rational (n = 3, 4, 6).</summary>
    private static BigRational[] Kappas(int n, BigRational q, BigRational a, BigRational b)
    {
        BigRational Cos(int k)
        {
            if (12 * k % n != 0) throw new ArgumentOutOfRangeException(nameof(n), "a ring whose cosines are rational: n = 3, 4, 6.");
            int t = (12 * k / n) % 12;          // 2πk/n in twelfths of a turn
            return t switch { 0 => 1, 2 or 10 => new BigRational(1, 2), 3 or 9 => 0, 4 or 8 => new BigRational(-1, 2), 6 => -1, _ => throw new InvalidOperationException() };
        }
        return Enumerable.Range(0, n).Select(k => 2 * q + 3 * a - 6 * b * Cos(k)).ToArray();
    }

    // ===== spins 1/2 =====

    /// <summary>Spins ½: XXZ couplings v·(XX + YY)/2 + Δ·ZZ on the bonds, one field h·ΣZ, and on every site the jumps
    /// X at Gx, Y at Gy, Z at Gz.</summary>
    public sealed record QubitModel(int N, (int A, int B)[] Bonds, BigRational[] V, BigRational[] Delta, BigRational H,
        BigRational Gx, BigRational Gy, BigRational Gz);

    public static CoupledSpinCells BuildQubits(QubitModel m)
    {
        ArgumentNullException.ThrowIfNull(m);
        var x = GM.Zero(2); x[0, 1] = 1; x[1, 0] = 1;
        var y = GM.Zero(2); y[0, 1] = -GaussianRational.I; y[1, 0] = GaussianRational.I;
        var z = GM.Zero(2); z[0, 0] = 1; z[1, 1] = -1;
        var one = GM.Identity(4);
        GaussianRational[,] Dephase(GaussianRational[,] p, BigRational rate) => GM.Scale(GM.Subtract(GM.Sandwich(p, p), one), rate);
        var local = GM.Add(GM.Add(Dephase(x, m.Gx), Dephase(y, m.Gy)), Dephase(z, m.Gz));
        var field = Enumerable.Range(0, m.N).Select(k => new CoupledSpinCells.SiteTerm(k, new[] { m.H, -m.H })).ToArray();
        var zz = m.Bonds.Select((b, e) =>
        {
            var t = new BigRational[2, 2];
            for (int l = 0; l < 2; l++)
                for (int l2 = 0; l2 < 2; l2++) t[l, l2] = (l == l2 ? 1 : -1) * m.Delta[e];
            return new CoupledSpinCells.DiagonalBond(b.A, b.B, t);
        }).ToArray();
        var flips = m.Bonds.Select((b, e) => new CoupledSpinCells.FlipFlop(b.A, b.B, m.V[e])).ToArray();
        return new CoupledSpinCells(SpinHalf, Enumerable.Repeat(local, m.N).ToArray(), field, zz, flips);
    }

    /// <summary>The 2N cells one step from the corner |0…0⟩⟨1…1|: the hole in the bra (block (0, N − 1)), then one
    /// excitation in the ket (block (1, N)), per site.</summary>
    public static Cell[] QubitHoleCells(CoupledSpinCells c)
    {
        ArgumentNullException.ThrowIfNull(c);
        int n = c.Sites;
        var zeros = new int[n];
        var ones = Enumerable.Repeat(1, n).ToArray();
        var cells = new List<Cell>();
        for (int k = 0; k < n; k++)
        {
            var bra = (int[])ones.Clone(); bra[k] = 0;
            cells.Add(new Cell(c.StateOf(zeros), c.StateOf(bra)));
            var ket = (int[])zeros.Clone(); ket[k] = 1;
            cells.Add(new Cell(c.StateOf(ket), c.StateOf(ones)));
        }
        return cells.ToArray();
    }

    private static BigRational[,] QubitK(QubitModel m)
    {
        var k = Zeros(m.N);
        for (int e = 0; e < m.Bonds.Length; e++)
        {
            var (a, b) = m.Bonds[e];
            k[a, a] += 2 * m.Delta[e];
            k[b, b] += 2 * m.Delta[e];
            k[a, b] -= m.V[e];
            k[b, a] -= m.V[e];
        }
        return k;
    }

    private static Mat QubitPredicted(QubitModel m, BigRational[,] k)
    {
        int n = m.N;
        var c = -2 * (m.Gx + m.Gz) * (n - 1) - GaussianRational.I * (2 * m.H * (n - 1));
        var p = GM.Zero(2 * n);
        for (int r = 0; r < 2 * n; r++)
            for (int col = 0; col < 2 * n; col++)
            {
                int site = r / 2, f = r % 2, site2 = col / 2, f2 = col % 2;
                var v = GaussianRational.Zero;
                if (site == site2)
                {
                    v += f == f2 ? -2 * m.Gx : 2 * m.Gx;
                    if (f == f2) v += c;
                }
                if (f == f2 && !k[site, site2].IsZero) v += -GaussianRational.I * ((f == 0 ? 1 : -1) * k[site, site2]);
                p[r, col] = v;
            }
        return p;
    }

    private static QubitReading ReadQubits(string name, QubitModel m)
    {
        var cells = BuildQubits(m);
        var block = cells.Restrict(QubitHoleCells(cells), out int leak);
        var k = QubitK(m);
        int differ = Differing(block, QubitPredicted(m, k));
        // (B − c)² = (4γ² − K²) ⊗ 1, c = −2(γ + γ_z)(N − 1) − 2ih(N − 1) − 2γ
        int n = m.N;
        var c = -2 * (m.Gx + m.Gz) * (n - 1) - 2 * m.Gx - GaussianRational.I * (2 * m.H * (n - 1));
        var a = GM.Subtract(block, GM.Scale(GM.Identity(2 * n), c));
        var k2 = Multiply(k, k);
        var target = GM.Zero(2 * n);
        for (int r = 0; r < 2 * n; r++)
            for (int col = 0; col < 2 * n; col++)
                if (r % 2 == col % 2) target[r, col] = (r / 2 == col / 2 ? 4 * m.Gx * m.Gx : BigRational.Zero) - k2[r / 2, col / 2];
        bool square = GM.AreEqual(GM.Multiply(a, a), target);
        var corner = new Cell(cells.StateOf(new int[n]), cells.StateOf(Enumerable.Repeat(1, n).ToArray()));
        bool cornerOk = IsEigenoperator(cells, corner, -2 * (m.Gx + m.Gz) * n - GaussianRational.I * (2 * m.H * n));
        return new QubitReading(name, n, leak, differ, square, cornerOk);
    }

    private static QubitModel RandomQubitModel(int n, (int A, int B)[] bonds, DeterministicRationals d)
    {
        var g = d.Fraction(1, 20, 5);
        return new QubitModel(n, bonds, bonds.Select(_ => d.NonZero(10, 5)).ToArray(), bonds.Select(_ => d.NonZero(10, 5)).ToArray(),
            d.Fraction(-10, 10, 5), g, g, d.Fraction(0, 20, 5));
    }

    // ===== helpers =====

    private static Model RandomModel(int n, (int A, int B)[] bonds, DeterministicRationals d)
    {
        long j0 = d.Next(2, 20), j1 = d.Next(2, 20);
        var rates = Enumerable.Range(0, n).Select(_ => (j0, j1, d.Next(2, 20))).ToArray();
        var w = d.Fraction(-20, 21, 7);
        var q = Enumerable.Range(0, n).Select(_ => d.NonZero(29, 7)).ToArray();
        var a = bonds.Select(_ => d.NonZero(20, 7)).ToArray();
        var b = bonds.Select(_ => d.NonZero(20, 5)).ToArray();
        return new Model(n, bonds, q, Enumerable.Repeat(w, n).ToArray(), rates, a, b);
    }

    private static BigRational[,] Zeros(int n)
    {
        var z = new BigRational[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) z[i, j] = BigRational.Zero;
        return z;
    }

    private static BigRational[,] Multiply(BigRational[,] a, BigRational[,] b)
    {
        int n = a.GetLength(0);
        var r = Zeros(n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                var s = BigRational.Zero;
                for (int k = 0; k < n; k++) s += a[i, k] * b[k, j];
                r[i, j] = s;
            }
        return r;
    }

    /// <summary>p·(x − root), lowest coefficient first.</summary>
    private static BigRational[] MultiplyByRoot(BigRational[] p, BigRational root)
    {
        var r = new BigRational[p.Length + 1];
        for (int i = 0; i < r.Length; i++) r[i] = BigRational.Zero;
        for (int i = 0; i < p.Length; i++)
        {
            r[i + 1] += p[i];
            r[i] -= root * p[i];
        }
        return r;
    }

    private static int Compare(BigRational x, BigRational y) => (x - y).Sign;

    private static int Differing(Mat a, Mat b)
    {
        int n = a.GetLength(0), bad = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (a[i, j] != b[i, j]) bad++;
        return bad;
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumTopOrdersWitness (the top coherence orders: one hole)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"n spins 3/2 on a graph under couplings a·I_zI_z + b(I₊I₋ + I₋I₊), flip-flops included, exact over ℚ(i), the cells acted on one at a " +
        $"time (CoupledSpinCells over Core's T₂ₘ generator): the cells of order 3n − 1 {Verdict(HoleCellsAreTheBlock, "are the 2n holes", "are NOT the 2n holes")} (n = 2, 3, 4); " +
        $"on seven graphs from two to six nuclei, with one offset and J₀, J₁ the same on every nucleus, the block " +
        $"{Verdict(GraphsHold, "is the page's form, one 2 × 2 per vector of an eigenbasis of K, with K ⊗ 1 commuting and (B − c)² = (9J₁² − K²) ⊗ 1", "is NOT the page's form")}; " +
        $"on the ring of four offsets, J₀ or J₁ per nucleus {Verdict(Controls.All(c => c.Holds), "break that splitting", "do NOT all break it")} and the truncations {Verdict(TruncationsHold, "act as stated", "do NOT act as stated")}; " +
        $"on the ring of three, one order lower, {Verdict(OrdersBelowAsStated, "the √3 steps act and the central flip-flop first acts one order further down", "the steps are NOT as stated")}; " +
        $"rings of three, four and six with one coupling and one splitting {Verdict(RingsHold, "κ_k = 2q + 3a − 6b·cos(2πk/n) exactly", "do NOT match")}; the page's pair {Verdict(PagePointAsStated, "K = [[12, 6], [6, 12]], centre −54", "is NOT as stated")}; " +
        $"the exceptional point {Verdict(ExceptionalPointIsAJordanBlock, "a 2 × 2 Jordan block, read by TwoByTwoExceptionalPointClaim", "is NOT a Jordan block as read")}; spins ½ " +
        $"under XXZ couplings, one field, X and Y jumps at one rate and Z jumps at one rate, the same on every site, " +
        $"{Verdict(QubitsHold, "carry the same form one step from the corner cell |0…0⟩⟨1…1|", "do NOT carry the same form")}; " +
        $"at unequal up and down rates, one offset, J₀ and both J₁ rates common, the block {Verdict(UnequalRatesHold, "is the form with R = −3[[r₋₁, r₊₁], [r₋₁, r₊₁]], and at gate 8's point with J₁'s two rates 5 and 3 no Jordan block remains (δ² = −72i)", "is NOT as stated")}.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode(
                displayName: "the gate: one 2 × 2 per vector of an eigenbasis of K on seven graphs",
                summary: $"the cells of order 3n − 1 {Verdict(HoleCellsAreTheBlock, "are exactly the 2n holes", "are NOT the 2n holes")} and the cell of order 3n " +
                         $"{Verdict(TopCellAlone, "is the top cell alone", "is NOT alone")} (n = 2, 3, 4); one order lower " +
                         $"{string.Join(", ", OrderBelowCounts.Select(x => $"{x.Count} cells at n = {x.N}"))} " +
                         $"({Verdict(OrderBelowCountsAsStated, "n(2n + 1)", "NOT n(2n + 1)")}). The one-site generator at 3/2 " +
                         $"{Verdict(OneSiteGeneratorIsTheStringGenerator, "is Spin32Strings' Pauli-string generator", "is NOT the string generator")}; splittings of both signs drawn: " +
                         $"{Verdict(SplittingsOfBothSigns, "yes", "NO")}. With one offset and J₀, J₁ the same on every nucleus: " +
                         string.Join("; ", Graphs.Select(g =>
                             $"{g.Name} (n = {g.Nuclei}, {g.BondCount} bonds): one gauge factor {Verdict(g.OneGaugeFactor && g.TopCellFactorDiffers, "yes (the top cell's differs)", "NO")}, leak {g.Leak}, " +
                             $"entries that differ {g.EntriesThatDiffer} (control with H on both holes alike {g.ControlEntriesThatDiffer}), K ⊗ 1 commutes {Verdict(g.CommutesWithKTimesOne, "yes", "NO")}, " +
                             $"(B − c)² = (9J₁² − K²) ⊗ 1 {Verdict(g.SquareIdentity, "yes", "NO")} (without the hop {Verdict(g.SquareControlFails, "fails", "HOLDS")}), " +
                             $"only satellite flip-flops {Verdict(g.OnlySatelliteFlipFlops, "yes", "NO")}, top cell {Verdict(g.TopCellEigenoperator && g.HoleIsNoEigenoperator, "an eigenoperator (a hole none)", "NOT as read")}, " +
                             $"the block's trace centred on −s_B {Verdict(g.CentreIsTheRung && g.CentreMissesTheEmptyRung, "yes (not on the rung with none)", "NO")}")) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the controls and the truncations",
                summary: string.Join("; ", Controls.Select(c =>
                             $"ring of four with {c.Label}: values differ {Verdict(c.ValuesDiffer, "yes", "NO")}, leak {c.Leak}, entries that differ from the form with the first nucleus's values {c.EntriesThatDiffer}, " +
                             $"K ⊗ 1 {Verdict(!c.CommutesWithKTimesOne, "no longer commutes", "STILL commutes")}, top cell {Verdict(c.TopCellEigenoperator, "still an eigenoperator at −3Σ(J₁ + J₂) − 3iΣω", "NOT an eigenoperator")}")) +
                         $". Truncations on the ring of four: equal splittings {Verdict(EqualTruncationIsTheFullCoupling, "give the full coupling's block, the form", "do NOT give the full block")}; " +
                         $"distinct splittings {Verdict(UnequalTruncationIsTheIsingForm, "give the form with b = 0", "do NOT give the form with b = 0")}, " +
                         $"{Verdict(UnequalTruncationDiffersFromTheFullCoupling, "not the full coupling's block", "the SAME as the full block")}.",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "below the top: the √3 steps and the central flip-flop",
                summary: $"on the ring of three, the flip-flop elements that act on the cells of order 3n − 2: {SqrtThreeStepsOneOrderLower} √3 steps " +
                         $"(ladder squares 12) and {CentralFlipFlopsOneOrderLower} central ones (16); on order 3n − 3: {CentralFlipFlopsTwoOrdersLower} central " +
                         $"({Verdict(OrdersBelowAsStated, "as the page states", "NOT as the page states")}).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "rings and the dipolar band",
                summary: string.Join("; ", Rings.Select(r =>
                             $"ring of {r.N}: χ(K) = Π(x − κ_k) {Verdict(r.CharpolyMatches, "exactly", "NOT")} (without the hop {Verdict(r.ControlWithoutTheHopDiffers, "not", "STILL")}), " +
                             $"the uniform vector at κ₀ {Verdict(r.UniformIsKappaZero, "yes", "NO")}")) +
                         "; the dipolar coupling (a = 2d, b = −d/2, d > 0): " +
                         string.Join("; ", Bands.Select(b =>
                             $"n = {b.N}: χ(K) = Π(x − κ_k) {Verdict(b.CharpolyMatches, "exactly", "NOT")}, top 2q + 9d {Verdict(b.TopIs9d, "yes", "NO")}, " +
                             $"bottom {Verdict(b.BottomAsStated, b.N % 2 == 0 ? "2q + 3d" : "above 2q + 3d", "NOT as stated")}")) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "two nuclei at the page's point",
                summary: $"the coupling {SodiumChainWitness.PagePoint.D}·(3I_zI_z − I·I), q = 0, (J₀, J₁, J₂) = ({SodiumChainWitness.PagePoint.J0}, {SodiumChainWitness.PagePoint.J1}, {SodiumChainWitness.PagePoint.J2}): " +
                         $"K = [[{PagePointK[0, 0]}, {PagePointK[0, 1]}], [{PagePointK[1, 0]}, {PagePointK[1, 1]}]], χ(K) = x² − 24x + 108 " +
                         $"{Verdict(PagePointKCharpoly.SequenceEqual(new BigRational[] { 108, -24, 1 }), "(κ = 6 and 18)", "NOT as stated")}, the centre {PagePointCentre}; " +
                         $"the computed block {Verdict(PagePointBlockIsTheForm, "is the form with (B − c)² = (144 − K²) ⊗ 1", "is NOT the form")}: κ = 6 below 3J₁ = 12, 144 − 36 = 108 = 3·6², " +
                         "the real parts −54 ± 6√3; κ = 18 above it, on the centre.",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the exceptional point",
                summary: $"a pair with χ(K) = x² − 18x + 72 {Verdict(EpKCharpoly.SequenceEqual(new BigRational[] { 72, -18, 1 }), "(κ = 6 and 12 = 3J₁)", "NOT as stated")}, " +
                         $"its block {Verdict(EpBlockIsTheForm, "the form", "NOT the form")}; A = B − c has ranks {EpRankA}, {EpRankASquared}, {EpRankACubed} for A, A², A³ " +
                         $"(off the point, J₁ = 5: {OffEpRankA}); the eigenvectors (1, −1) and (1, 1) of K {Verdict(EpPairsAreClosed, "carry closed 2 × 2s", "do NOT carry closed 2 × 2s")}, " +
                         $"by TwoByTwoExceptionalPointClaim.IsJordanBlock {Verdict(EpJordanAtThreeJ1, "a Jordan block at κ = 12", "NOT a Jordan block at κ = 12")} and " +
                         $"{Verdict(EpRegularAtTheOtherKappa, "none at κ = 6", "ONE at κ = 6")}.",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "unequal up and down rates",
                summary: "one offset, J₀ and both J₁ rates the same on every nucleus, the J₂ pair per nucleus and per direction: " + string.Join("; ", UnequalRates.Select(u =>
                             $"{u.Name} (n = {u.Nuclei}): leak {u.Leak}, entries that differ from the form with R = −3[[r₋₁, r₊₁], [r₋₁, r₊₁]] {u.EntriesThatDiffer}, " +
                             $"K ⊗ 1 commutes {Verdict(u.CommutesWithKTimesOne, "yes", "NO")}, top cell {Verdict(u.TopCellEigenoperator, "an eigenoperator at −(3/2)ΣΣ(r₊ + r₋) − 3iΣω", "NOT an eigenoperator")}, " +
                             $"controls on the last nucleus r₊₁ {u.RaisingControl}, r₋₁ {u.LoweringControl}, J₀ {u.J0Control} entries off")) +
                         $". Gate 8's point with J₁'s rates 5 and 3 (mean 4, where the exceptional point was): the block {Verdict(UnequalEpBlockIsTheForm, "is the form", "is NOT the form")}, the pair on (1, −1) " +
                         $"{Verdict(UnequalEpPairClosed, "closed", "NOT closed")}, d = {UnequalEpD} " +
                         $"({Verdict(UnequalEpIsNoJordanBlock && UnequalEpD == new GaussianRational(0, -72), "−72i: no Jordan block, the exceptional point gone", "NOT as stated")}).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "spins ½",
                summary: "X and Y jumps at one rate γ and Z jumps at γ_z: " + string.Join("; ", Qubits.Select(q =>
                             $"{q.Name} (N = {q.N}): leak {q.Leak}, entries that differ {q.EntriesThatDiffer}, (B − c)² = (4γ² − K²) ⊗ 1 {Verdict(q.SquareIdentity, "yes", "NO")}, " +
                             $"the corner cell {Verdict(q.CornerEigenoperator, "an eigenoperator at −2(γ + γ_z)N − 2ihN", "NOT an eigenoperator")}")) +
                         $"; control, X and Y at unequal rates: {UnequalXYLeak} entries leave the blocks.",
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
