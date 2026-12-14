using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;
using Mat = RCPsiSquared.Core.Numerics.GaussianRational[,];

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The sodium chain's sharp subspaces at unequal up and down rates, live (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>,
/// the paragraph "The sharp subspaces" of the section on unequal rates), a child of <see cref="SodiumUnequalRatesWitness"/>.
/// Two spin-3/2 nuclei, every jump T₂ₘ at a rate of its own, H = 4·(3I_zI_z − I·I) (the full secular dipolar coupling,
/// 8·I_z⊗I_z − 2·(I₊⊗I₋ + I₋⊗I₊)) at zero splitting, with an offset 4w·I_z per nucleus where named. H₃, the √3 strings,
/// is the flip-flop's part with one satellite and one central step; V = {x : H₃x = 0 = xH₃}.
///
/// <para>What is read, exactly over ℚ(i), in the product gauge of <see cref="CoupledSpinCells"/> (rational; the gauge
/// scales the cell |u⟩⟨v| by σ_u/σ_v, so L† in the gauge is the conjugate transpose with every entry (a, b) multiplied by
/// g²(a)/g²(b), g² = <see cref="CoupledSpinCells.GaugeFactorSquared"/>, and the vectors read are carried into the gauge
/// cell by cell): H₃ even under the flip F and anticommuting with Q, the rest of the flip-flop even under F and commuting with Q; the seven
/// F_M (the flip restricted to one total magnetic number M) eigenoperators of L and of L† at −s₀ with every rate per
/// nucleus and direction, five of them in V, and at an offset of L at −s₀ − 2iMω and of L† at the conjugate; every piece of
/// L keeping the order +4 differences TQ⊗sat − sat⊗TQ and their order −4 adjoints for identical nuclei, each jump on both
/// nuclei at once, the traces per unit rate −6 and the coupling's and a splitting's 0; then at equal rates and at two points
/// with every pair's two rates apart, identical nuclei, the dimensions of U_m (the largest subspace of V and the m-bright
/// cells that L keeps), Û_m (the same for L†), K_m and K̂_m (without V) exactly, spec L|U_m = −spec L†|Û_m − 2s_m as
/// characteristic polynomials, the eight cells of order ±5 closed and in V, the ±4 differences invariant and in V with trace
/// −2s₁, the identity in K̂₀ and (at equal rates only) in K₀, and at the points apart L + s₀ = 0 on K₀; the control with
/// offsets on, where the relation fails on U₁ at unequal rates and holds at equal ones; and at two temperatures,
/// r₊₂/r₋₂ = (r₊₁/r₋₁)², the thermal state in the kernel of L and K₀ the seven F_M and it, eight, not palindromic about −s₀.
/// The page's verifier (<c>simulations/sodium_chain_unequal_rates.py</c>, Part 8) reads the dimensions over two primes
/// from the physical matrices with √3 as a residue; this reads them over ℚ(i) in the gauge, a second route.</para>
///
/// <para>Typed home <see cref="RCPsiSquared.Core.Symmetry.SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumSharpSubspacesWitness : IInspectable
{
    private const int Nuclei = 2;
    private const int HDim = 16;
    private const int Dim = HDim * HDim;
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);
    private static readonly int[] ZZ = { 1, -1, -1, 1 };
    private static readonly int[] TwoM = { 3, 1, -1, -3 };
    private static readonly BigRational[] GaugeRational = { 1, 1, 2, 6 };   // σ_l = (1, √3, 2√3, 6): rational part

    /// <summary>The dimensions of U_m, Û_m, K_m, K̂_m for m = 0, 1, 2 bright nuclei, and the readings at one rate point.</summary>
    public sealed record PointReading(string Name, bool EqualRates, int[] U, int[] UHat, int[] K, int[] KHat, bool[] Cross,
        bool HullsInvariant, bool FiveClosedInV, bool DifferencesInvariantInV, GaussianRational DifferenceTrace, BigRational TwoS1,
        bool IdentityInK0, bool IdentityInKHat0, bool K0Scalar, bool FmEigen)
    {
        public bool CrossOnEveryU => Enumerable.Range(0, 3).All(m => U[m] == 0 || Cross[m]);
    }

    /// <summary>A temperature t: r₊q/r₋q = t^q; the thermal state in the kernel, the F_M at −s₀, dim K₀ and its palindrome.</summary>
    public sealed record ThermalReading(int T, bool ThermalInKernel, bool FmEigen, int K0, bool K0Palindromic, bool ThermalInK0);

    public SodiumSharpSubspacesWitness()
    {
        var root = Root;
        var rest = Coupling(root: false);
        var h3 = HamiltonianOf(LeftH3);
        var hRestFlip = HamiltonianOf(SplitSides(Coupling(root: false, isingOn: false)).Left);
        RootEvenAntiQ = EvenUnderFlip(h3) && QSign(h3) == -1 && Nonzero(h3);
        RestEvenCommQ = EvenUnderFlip(hRestFlip) && QSign(hRestFlip) == 1 && Nonzero(hRestFlip);
        GaugeTableMatches = Enumerable.Range(0, HDim).All(u =>
        {
            var g = Fac(u);
            return g * g == CellsOf(null, Zero, Zero).GaugeFactorSquared(new Cell(u, Flip(u)));
        });

        // the far edge with every rate per nucleus and direction, and at an offset
        var rr = new[] { Directed(6, 6, 2, 4, 2), Directed(2, 2, 8, 10, 4) };
        var s0 = new BigRational(3, 2) * rr.Aggregate(BigRational.Zero, (s, r) => s + SumLadders(r));
        var lr = Add(Generator(rr, Zero, Zero), rest);
        var full = Add(lr, root);
        var fullAdj = Adjoint(full);
        FmUnderL = Fm.Select(f => IsEigen(full, f.V, -(GaussianRational)s0)).ToArray();
        FmRootAnnihilates = Fm.Select(f => IsZeroVec(Apply(root, f.V))).ToArray();
        FmUnderAdjoint = Fm.Select(f => IsEigen(fullAdj, f.V, -(GaussianRational)s0)).ToArray();
        FmPerNucleus = FmUnderL.All(x => x) && FmRootAnnihilates.All(x => x) && FmUnderAdjoint.All(x => x);
        FmInV = Fm.Where(f => InV(f.V)).Select(f => f.TwoM / 2).ToArray();
        var withOffset = Add(Add(Generator(rr, 5, Zero), rest), root);           // 4·5 = 20 on I_z
        var offsetAdj = Adjoint(withOffset);
        FmAtOffset = Fm.All(f =>
        {
            var lam = new GaussianRational(-s0, -(BigRational)f.TwoM * 20);    // −s₀ − 2i·M·20, 2M = TwoM
            return IsEigen(withOffset, f.V, lam) && IsEigen(offsetAdj, f.V, lam.Conjugate);
        });

        // every piece keeps the ±4 differences; their traces
        var pieces = new List<(string Name, Mat L, BigRational? Trace)>();
        foreach (var q in new[] { 0, 1, -1, 2, -2 })
        {
            var unit = UnitRate(q);
            pieces.Add((q == 0 ? "J₀" : $"r{(q > 0 ? "₊" : "₋")}{Math.Abs(q)}", Generator(new[] { unit, unit }, Zero, Zero), -6));
        }
        pieces.Add(("the coupling's rational part", rest, 0));
        pieces.Add(("its √3 part", root, 0));
        pieces.Add(("one common offset", Generator(new[] { UnitRate(null), UnitRate(null) }, 1, Zero), null));
        pieces.Add(("an equal splitting", Generator(new[] { UnitRate(null), UnitRate(null) }, Zero, 1), 0));
        PieceTraces = pieces.Select(p => (p.Name, Keeps(p.L, Plus4).Trace)).ToArray();
        PiecesKeepDifferences = pieces.All(p => Keeps(p.L, Plus4).Kept && Keeps(p.L, Minus4).Kept);
        OneNucleusPieceKeeps = new[] { 0, 1, -1, 2, -2 }.Select(q =>
        {
            var piece = Generator(new[] { UnitRate(q), UnitRate(null) }, Zero, Zero);
            return Keeps(piece, Plus4).Kept && Keeps(piece, Minus4).Kept;
        }).ToArray();
        PieceTracesAsStated = pieces.All(p => p.Trace is not BigRational t || Keeps(p.L, Plus4).Trace == (GaussianRational)t);

        // the points
        Points = new[]
        {
            ReadPoint("equal rates (J₀; J₁, J₂) = (6; 4, 2)", Directed(6, 4, 4, 2, 2), Zero, rest, root),
            ReadPoint("(J₀; r₊₁, r₋₁, r₊₂, r₋₂) = (6; 6, 2, 4, 2)", Directed(6, 6, 2, 4, 2), Zero, rest, root),
            ReadPoint("(J₀; r₊₁, r₋₁, r₊₂, r₋₂) = (4; 2, 8, 10, 4)", Directed(4, 2, 8, 10, 4), Zero, rest, root),
        };
        OffsetControl = ReadPoint("offsets 20 on I_z at (6; 6, 2, 4, 2)", Directed(6, 6, 2, 4, 2), 5, rest, root);
        OffsetTwin = ReadPoint("offsets 20 on I_z at equal rates (6; 4, 2)", Directed(6, 4, 4, 2, 2), 5, rest, root);
        Thermals = new[] { 2, 3 }.Select(t => ReadThermal(t, rest, root)).ToArray();
        var plain = GM.Adjoint(full);
        FmUnderPlainTranspose = Fm.Select(f => IsEigen(plain, f.V, -(GaussianRational)s0)).ToArray();
    }

    // ===== readings =====

    /// <summary>H₃ even under the flip F and anticommuting with Q = ⊗ZZ_k.</summary>
    public bool RootEvenAntiQ { get; }
    /// <summary>The coupling's flip-flop without the √3 steps even under F and commuting with Q (the Ising part, diagonal, is not read here).</summary>
    public bool RestEvenCommQ { get; }
    /// <summary>The gauge factor of every F_M cell, read off the rational parts of σ, squares to Core's gauge factor.</summary>
    public bool GaugeTableMatches { get; }
    public bool FmPerNucleus { get; }
    public bool[] FmUnderL { get; }
    public bool[] FmRootAnnihilates { get; }
    public bool[] FmUnderAdjoint { get; }
    /// <summary>The M (total magnetic number) whose F_M lies in V.</summary>
    public int[] FmInV { get; }
    public bool FmAtOffset { get; }
    public IReadOnlyList<(string Name, GaussianRational Trace)> PieceTraces { get; }
    public bool PiecesKeepDifferences { get; }
    public bool PieceTracesAsStated { get; }
    /// <summary>Each unit rate (J₀, r₊₁, r₋₁, r₊₂, r₋₂) on the first nucleus alone: whether it keeps the differences at order +4
    /// and their adjoints at order −4. J₀ and
    /// the J₂ pair do not (J₀ charges the bright satellite cell and not TQ; the J₂ ladders read the first bit, a population
    /// letter in the satellites and a coherence letter in TQ); the J₁ pair does, its ladders reading only the second bit, a
    /// coherence letter in all three cells. So J₀ and the J₂ pair must sit on both nuclei alike, the J₁ pair need not.</summary>
    public bool[] OneNucleusPieceKeeps { get; }
    public IReadOnlyList<PointReading> Points { get; }
    public PointReading OffsetControl { get; }
    public PointReading OffsetTwin { get; }
    public IReadOnlyList<ThermalReading> Thermals { get; }

    /// <summary>Control: the plain conjugate transpose of the gauged L, without g²(a)/g²(b), taken as L† on the seven F_M at
    /// the rates per nucleus (one entry per M, ascending). It is similar to the true L† by a diagonal matrix, so it shares its
    /// spectrum; an F_M whose cells carry unequal gauge factors tells the two apart, and only M = ±1 does (its cells carry 1/3
    /// and 1/4, and their reciprocals; every other F_M one factor).</summary>
    public bool[] FmUnderPlainTranspose { get; }

    public bool PlainTransposeMisses => FmUnderPlainTranspose.SequenceEqual(new[] { true, true, false, true, false, true, true });

    public bool FarEdgeHolds => GaugeTableMatches && FmPerNucleus && FmAtOffset && FmInV.OrderBy(x => x).SequenceEqual(new[] { -3, -2, 0, 2, 3 });
    public bool DifferencesHold => PiecesKeepDifferences && PieceTracesAsStated
                                   && OneNucleusPieceKeeps.SequenceEqual(new[] { false, true, true, false, false });

    public bool PointsHold => Points.Count == 3 && Points.All(p =>
    {
        int[] wantU = p.EqualRates ? new[] { 5, 12, 1 } : new[] { 5, 12, 0 };
        int[] wantK = p.EqualRates ? new[] { 10, 12, 1 } : new[] { 7, 12, 0 };
        int[] wantKHat = p.EqualRates ? new[] { 10, 12, 1 } : new[] { 8, 12, 0 };
        return p.HullsInvariant && p.U.SequenceEqual(wantU) && p.UHat.SequenceEqual(wantU) && p.K.SequenceEqual(wantK)
               && p.KHat.SequenceEqual(wantKHat) && p.CrossOnEveryU && p.FiveClosedInV && p.DifferencesInvariantInV
               && p.DifferenceTrace == (GaussianRational)(-p.TwoS1) && p.IdentityInKHat0 && p.IdentityInK0 == p.EqualRates
               && (p.EqualRates || (p.K0Scalar && p.FmEigen));
    });

    /// <summary>Offsets on, odd under the flip: the relation fails on U₁ at unequal rates and holds on every m at equal ones.</summary>
    public bool OffsetControlFires => OffsetControl.HullsInvariant && OffsetControl.U[1] > 0 && OffsetControl.U[1] == OffsetControl.UHat[1]
                                      && !OffsetControl.Cross[1]
                                      && OffsetTwin.HullsInvariant && OffsetTwin.CrossOnEveryU;

    public bool ThermalsHold => Thermals.Count == 2 && Thermals.All(t => t.ThermalInKernel && t.FmEigen && t.K0 == 8 && !t.K0Palindromic && t.ThermalInK0);

    public bool Holds => RootEvenAntiQ && RestEvenCommQ && FarEdgeHolds && DifferencesHold && PointsHold && OffsetControlFires && ThermalsHold
                         && PlainTransposeMisses;

    // ===== the generator =====

    private static readonly BigRational Zero = BigRational.Zero;

    private static QuadrupolarRates Directed(BigRational j0, BigRational up1, BigRational down1, BigRational up2, BigRational down2) =>
        new(j0, up1, up2) { J1Lowering = down1, J2Lowering = down2 };

    private static QuadrupolarRates UnitRate(int? q) => q switch
    {
        0 => Directed(1, 0, 0, 0, 0),
        1 => Directed(0, 1, 0, 0, 0),
        -1 => Directed(0, 0, 1, 0, 0),
        2 => Directed(0, 0, 0, 1, 0),
        -2 => Directed(0, 0, 0, 0, 1),
        _ => Directed(0, 0, 0, 0, 0),
    };

    private static BigRational SumLadders(QuadrupolarRates r) => r.ByOrder(1) + r.ByOrder(-1) + r.ByOrder(2) + r.ByOrder(-2);

    private static CoupledSpinCells CellsOf(QuadrupolarRates[]? rates, BigRational offset, BigRational splitting,
        IReadOnlyList<CoupledSpinCells.DiagonalBond>? bonds = null, IReadOnlyList<CoupledSpinCells.FlipFlop>? flips = null)
    {
        var none = new QuadrupolarRates(0, 0, 0);
        var gens = Enumerable.Range(0, Nuclei).Select(k =>
            new QuadrupolarGenerator(Spin32, rates?[k] ?? none, SecularHamiltonian.None).Gauged()).ToArray();
        var terms = Enumerable.Range(0, Nuclei).Select(k => new CoupledSpinCells.SiteTerm(k,
            Enumerable.Range(0, 4).Select(l => offset * 2 * TwoM[l] + splitting * 4 * ZZ[l]).ToArray())).ToArray();
        return new CoupledSpinCells(Spin32, gens, siteTerms: terms, diagonalBonds: bonds, flipFlops: flips);
    }

    /// <summary>The dissipator at the rates (both nuclei) with an offset 4w·I_z and a splitting 4q·ZZ on each nucleus.</summary>
    private static Mat Generator(QuadrupolarRates[] rates, BigRational offset, BigRational splitting) =>
        Dense(CellsOf(rates, offset, splitting));

    /// <summary>The coupling's commutator, −i[H, ·]: the √3 part (one satellite and one central step) or the rest (the Ising
    /// part 8·I_z⊗I_z, with <paramref name="isingOn"/>, and the flip-flop's two-satellite and two-central steps).</summary>
    private static Mat Coupling(bool root, bool isingOn = true)
    {
        var b = new BigRational(-2);
        Mat FlipFlop(IReadOnlyList<int>? transitions) =>
            Dense(CellsOf(null, Zero, Zero, flips: new[] { new CoupledSpinCells.FlipFlop(0, 1, b, transitions) }));
        var satellites = FlipFlop(new[] { 1, 3 });
        var central = FlipFlop(new[] { 2 });
        if (root) return Sub(Sub(FlipFlop(null), satellites), central);
        var r = Add(satellites, central);
        return isingOn ? Add(r, Dense(CellsOf(null, Zero, Zero, bonds: new[] { CoupledSpinCells.DiagonalBond.Ising(Spin32, 0, 1, 8) }))) : r;
    }

    private static Mat Dense(CoupledSpinCells cs)
    {
        var l = GM.Zero(Dim);
        for (int u = 0; u < HDim; u++)
            for (int v = 0; v < HDim; v++)
                foreach (var (img, val) in cs.Apply(new Cell(u, v)))
                    l[Index(img.Ket, img.Bra), Index(u, v)] = val;
        return l;
    }

    private static int Index(int ket, int bra) => HDim * ket + bra;
    private static int Ket(int cell) => cell / HDim;
    private static int Bra(int cell) => cell % HDim;
    private static int Flip(int state) => HDim - 1 - state;                  // every level l to 3 − l: m to −m
    private static int LevelOf(int state, int k) => k == 0 ? state / 4 : state % 4;
    private static int TwoMOf(int state) => TwoM[LevelOf(state, 0)] + TwoM[LevelOf(state, 1)];
    private static int Q(int state) => ZZ[LevelOf(state, 0)] * ZZ[LevelOf(state, 1)];
    private static int Bright(int cell) =>
        Enumerable.Range(0, Nuclei).Count(k => ZZ[LevelOf(Ket(cell), k)] != ZZ[LevelOf(Bra(cell), k)]);
    private static int Order(int cell) => (TwoMOf(Ket(cell)) - TwoMOf(Bra(cell))) / 2;

    private static readonly BigRational[] GaugeSquared = Enumerable.Range(0, Dim)
        .Select(c => CellsOf(null, Zero, Zero).GaugeFactorSquared(new Cell(Ket(c), Bra(c)))).ToArray();

    /// <summary>L† in the gauge: (G·L·G⁻¹)† carried back, entry (a, b) = conj L(b, a)·g²(a)/g²(b).</summary>
    private static Mat Adjoint(Mat l)
    {
        var r = GM.Zero(Dim);
        for (int a = 0; a < Dim; a++)
            for (int b = 0; b < Dim; b++)
                if (!l[b, a].IsZero) r[a, b] = l[b, a].Conjugate * (GaussianRational)(GaugeSquared[a] / GaugeSquared[b]);
        return r;
    }

    /// <summary>H₃·x and x·H₃ as superoperators in the gauge, read off H₃'s commutator: an entry that moves the ket is
    /// −i·H₃·ρ, one that moves the bra is +i·ρ·H₃ (H₃ has no diagonal).</summary>
    private static (Mat Left, Mat Right) SplitSides(Mat commutator)
    {
        var left = GM.Zero(Dim);
        var right = GM.Zero(Dim);
        for (int a = 0; a < Dim; a++)
            for (int b = 0; b < Dim; b++)
            {
                var v = commutator[a, b];
                if (v.IsZero) continue;
                if (Bra(a) == Bra(b) && Ket(a) != Ket(b)) left[a, b] = GaussianRational.I * v;
                else if (Ket(a) == Ket(b) && Bra(a) != Bra(b)) right[a, b] = -GaussianRational.I * v;
                else throw new InvalidOperationException("an entry of H₃'s commutator moves both sides or none");
            }
        return (left, right);
    }

    /// <summary>The gauged H read off its left action at the bra 0: H_g[w, u].</summary>
    private static Mat HamiltonianOf(Mat left)
    {
        var h = GM.Zero(HDim);
        for (int w = 0; w < HDim; w++)
            for (int u = 0; u < HDim; u++) h[w, u] = left[Index(w, 0), Index(u, 0)];
        return h;
    }

    private static BigRational StateGauge(int state) => GaugeRational[LevelOf(state, 0)] * GaugeRational[LevelOf(state, 1)];

    /// <summary>F·H·F = H for the physical H, read in the gauge: H[w, u] = H_g[w, u]·σ_u/σ_w, and the √3 powers of
    /// (w, u) and (w̄, ū) are the same (the flip keeps the inner levels), so the rational parts compare.</summary>
    private static bool EvenUnderFlip(Mat hg)
    {
        for (int w = 0; w < HDim; w++)
            for (int u = 0; u < HDim; u++)
            {
                var a = hg[w, u] * (GaussianRational)(StateGauge(u) / StateGauge(w));
                var b = hg[Flip(w), Flip(u)] * (GaussianRational)(StateGauge(Flip(u)) / StateGauge(Flip(w)));
                if (a != b) return false;
            }
        return true;
    }

    /// <summary>+1 when every entry joins states of equal Q, −1 when every entry joins opposite Q, 0 otherwise.</summary>
    private static int QSign(Mat h)
    {
        bool plus = false, minus = false;
        for (int w = 0; w < HDim; w++)
            for (int u = 0; u < HDim; u++)
                if (!h[w, u].IsZero) { if (Q(w) == Q(u)) plus = true; else minus = true; }
        return plus && minus ? 0 : plus ? 1 : minus ? -1 : 0;
    }

    private static bool Nonzero(Mat m) { foreach (var z in m) if (!z.IsZero) return true; return false; }

    // ===== vectors =====

    /// <summary>The gauge factor σ_u/σ_ū of the cell |u⟩⟨ū|, rational (the flip keeps the inner levels).</summary>
    private static BigRational Fac(int u) => StateGauge(u) / StateGauge(Flip(u));

    private static readonly Mat Root = Coupling(root: true);
    private static readonly Mat LeftH3 = SplitSides(Root).Left;
    private static readonly Mat RightH3 = SplitSides(Root).Right;

    private sealed record FarMode(int TwoM, GaussianRational[] V);

    /// <summary>F_M = Π_M·F, Σ_{u: 2M(u) = 2M} |u⟩⟨ū|, in the gauge.</summary>
    private static readonly FarMode[] Fm = TwoMValues().Select(m =>
    {
        var v = ExactBlocks.ZeroRow(Dim);
        for (int u = 0; u < HDim; u++) if (TwoMOf(u) == m) v[Index(u, Flip(u))] = Fac(u);
        return new FarMode(m, v);
    }).ToArray();

    private static IEnumerable<int> TwoMValues() => Enumerable.Range(0, HDim).Select(TwoMOf).Distinct().OrderBy(x => x);

    /// <summary>The order +4 differences TQ⊗sat − sat⊗TQ, TQ = |3/2⟩⟨−3/2|, sat = |3/2⟩⟨1/2| or |−1/2⟩⟨−3/2|; the two
    /// cells of each share one gauge factor, so each is its own multiple in the gauge.</summary>
    private static readonly GaussianRational[][] Plus4 =
    {
        Difference((0, 13), (0, 7)),     // TQ⊗su: |00⟩⟨31| (states 0, 13); su⊗TQ: |00⟩⟨13| (0, 7)
        Difference((2, 15), (8, 15)),    // TQ⊗sl: |02⟩⟨33|; sl⊗TQ: |20⟩⟨33|
    };
    private static readonly GaussianRational[][] Minus4 =
    {
        Difference((13, 0), (7, 0)),
        Difference((15, 2), (15, 8)),
    };

    private static GaussianRational[] Difference((int Ket, int Bra) a, (int Ket, int Bra) b)
    {
        var v = ExactBlocks.ZeroRow(Dim);
        v[Index(a.Ket, a.Bra)] = GaussianRational.One;
        v[Index(b.Ket, b.Bra)] = -GaussianRational.One;
        return v;
    }

    private static GaussianRational[] Apply(Mat l, GaussianRational[] v)
    {
        var r = ExactBlocks.ZeroRow(Dim);
        for (int b = 0; b < Dim; b++)
        {
            if (v[b].IsZero) continue;
            for (int a = 0; a < Dim; a++)
                if (!l[a, b].IsZero) r[a] += l[a, b] * v[b];
        }
        return r;
    }

    private static bool IsZeroVec(GaussianRational[] v) => v.All(z => z.IsZero);

    private static bool IsEigen(Mat l, GaussianRational[] v, GaussianRational lambda)
    {
        var lv = Apply(l, v);
        for (int a = 0; a < Dim; a++) if (lv[a] != lambda * v[a]) return false;
        return true;
    }

    private static bool InV(GaussianRational[] v) => IsZeroVec(Apply(LeftH3, v)) && IsZeroVec(Apply(RightH3, v));

    /// <summary>Whether L keeps the span of the two vectors (each with a cell where it alone is nonzero, the first of its
    /// cells), and the trace of L on it.</summary>
    private static (bool Kept, GaussianRational Trace) Keeps(Mat l, GaussianRational[][] basis)
    {
        var pivot = basis.Select(v => Array.FindIndex(v, z => !z.IsZero)).ToArray();
        bool kept = true;
        var trace = GaussianRational.Zero;
        for (int j = 0; j < basis.Length; j++)
        {
            var lv = Apply(l, basis[j]);
            var coef = pivot.Select((p, i) => lv[p] / basis[i][p]).ToArray();
            trace += coef[j];
            for (int a = 0; a < Dim; a++)
            {
                var want = GaussianRational.Zero;
                for (int i = 0; i < basis.Length; i++) want += coef[i] * basis[i][a];
                if (lv[a] != want) kept = false;
            }
        }
        return (kept, trace);
    }

    // ===== hulls =====

    private sealed record Hulls(int Dim, List<Mat> Restrictions, List<(int[] Comp, Mat Basis)> Bases, bool Invariant);

    private static Hulls HullsOf(Mat l, List<int[]> comps, int m, bool inV)
    {
        var annihilators = inV ? new[] { LeftH3, RightH3 } : Array.Empty<Mat>();
        int dim = 0;
        bool inv = true;
        var restrictions = new List<Mat>();
        var bases = new List<(int[], Mat)>();
        foreach (var comp in comps)
        {
            var (k, restriction, ok, basis) = ExactBlocks.HullWithBasis(l, comp, c => Bright(c) == m, annihilators);
            inv &= ok;
            dim += k;
            if (k > 0) { restrictions.Add(restriction!); bases.Add((comp, basis!)); }
        }
        return new Hulls(dim, restrictions, bases, inv);
    }

    /// <summary>Whether v (supported on the components the hull's bases cover, zero elsewhere) lies in the hull.</summary>
    private static bool Contains(Hulls h, List<int[]> comps, GaussianRational[] v)
    {
        var covered = new HashSet<int>(h.Bases.SelectMany(b => b.Comp));
        if (Enumerable.Range(0, Dim).Any(a => !v[a].IsZero && !covered.Contains(a))) return false;
        foreach (var (comp, basis) in h.Bases)
        {
            int s = comp.Length, k = basis.GetLength(1);
            var aug = GM.Zero(s, k + 1);
            for (int i = 0; i < s; i++)
            {
                for (int j = 0; j < k; j++) aug[i, j] = basis[i, j];
                aug[i, k] = v[comp[i]];
            }
            if (GM.Rank(aug) != GM.Rank(basis)) return false;
        }
        return true;
    }

    private static PointReading ReadPoint(string name, QuadrupolarRates r, BigRational offset, Mat rest, Mat root)
    {
        var rates = new[] { r, r };
        var l = Add(Add(Generator(rates, offset, Zero), rest), root);
        var la = Adjoint(l);
        var comps = ExactBlocks.Components(l, la, LeftH3, RightH3);
        var sigma = new BigRational(3, 2) * Nuclei * SumLadders(r);
        BigRational TwoS(int m) => 2 * (sigma + 3 * m * r.J0);
        int[] u = new int[3], uh = new int[3], k = new int[3], kh = new int[3];
        var cross = new bool[3];
        bool inv = true, idK0 = false, idKh0 = false, k0Scalar = false;
        var identity = ExactBlocks.ZeroRow(Dim);
        for (int s = 0; s < HDim; s++) identity[Index(s, s)] = GaussianRational.One;
        for (int m = 0; m <= Nuclei; m++)
        {
            var hu = HullsOf(l, comps, m, true);
            var hua = HullsOf(la, comps, m, true);
            var hk = HullsOf(l, comps, m, false);
            var hka = HullsOf(la, comps, m, false);
            inv &= hu.Invariant && hua.Invariant && hk.Invariant && hka.Invariant;
            (u[m], uh[m], k[m], kh[m]) = (hu.Dim, hua.Dim, hk.Dim, hka.Dim);
            if (hu.Dim > 0)
            {
                var scale = ExactBlocks.CommonScale(hu.Restrictions.Concat(hua.Restrictions));
                var twoS = TwoS(m) * scale;
                cross[m] = twoS.IsInteger && hu.Dim == hua.Dim
                           && ExactBlocks.Reflects(ExactBlocks.Chi(hu.Restrictions, scale), ExactBlocks.Chi(hua.Restrictions, scale), twoS.Numerator);
            }
            if (m == 0)
            {
                idK0 = Contains(hk, comps, identity);
                idKh0 = Contains(hka, comps, identity);
                k0Scalar = hk.Restrictions.All(mk =>
                {
                    for (int a = 0; a < mk.GetLength(0); a++)
                        for (int b = 0; b < mk.GetLength(1); b++)
                            if (mk[a, b] != (a == b ? -(GaussianRational)sigma : GaussianRational.Zero)) return false;
                    return true;
                });
            }
        }

        // the cells of order ±5: closed under L (and under the √3 part alone) and in V
        var five = Enumerable.Range(0, Dim).Where(c => Math.Abs(Order(c)) == 5).ToArray();
        var fiveSet = new HashSet<int>(five);
        bool fiveOk = five.Length == 8 && five.All(c =>
            Enumerable.Range(0, Dim).All(a => fiveSet.Contains(a) || (l[a, c].IsZero && root[a, c].IsZero))
            && Enumerable.Range(0, Dim).All(a => LeftH3[a, c].IsZero && RightH3[a, c].IsZero));

        var (keptPlus, tracePlus) = Keeps(l, Plus4);
        var (keptMinus, traceMinus) = Keeps(l, Minus4);
        bool diffs = keptPlus && keptMinus && traceMinus == tracePlus.Conjugate
                     && Plus4.Concat(Minus4).All(v => InV(v) && IsZeroVec(Apply(root, v)));

        // read at zero offset only (the offset's own F_M reading is FmAtOffset); true unread otherwise
        bool fm = offset != Zero || Fm.All(f => IsEigen(l, f.V, -(GaussianRational)sigma) && IsZeroVec(Apply(root, f.V)));
        return new PointReading(name, r.ByOrder(1) == r.ByOrder(-1) && r.ByOrder(2) == r.ByOrder(-2), u, uh, k, kh, cross, inv,
            fiveOk, diffs, tracePlus, TwoS(1), idK0, idKh0, k0Scalar, fm);
    }

    private static ThermalReading ReadThermal(int t, Mat rest, Mat root)
    {
        var r = Directed(6, 2 * t, 2, 2 * t * t, 2);
        var rates = new[] { r, r };
        var l = Add(Add(Generator(rates, Zero, Zero), rest), root);
        var sigma = new BigRational(3, 2) * Nuclei * SumLadders(r);
        var w1 = new BigRational[] { t * t * t, t * t, t, 1 };                 // π at m = 3/2, 1/2, −1/2, −3/2, up to a factor
        var pi = ExactBlocks.ZeroRow(Dim);
        for (int s = 0; s < HDim; s++) pi[Index(s, s)] = w1[LevelOf(s, 0)] * w1[LevelOf(s, 1)];
        bool kernel = IsZeroVec(Apply(l, pi)) && IsZeroVec(Apply(root, pi));
        bool fm = Fm.All(f => IsEigen(l, f.V, -(GaussianRational)sigma) && IsZeroVec(Apply(root, f.V)));
        var comps = ExactBlocks.Components(l);
        var hk = HullsOf(l, comps, 0, false);
        var scale = ExactBlocks.CommonScale(hk.Restrictions);
        var shift = 2 * sigma * scale;
        bool pal = hk.Invariant && shift.IsInteger && ExactBlocks.IsPalindromic(ExactBlocks.Chi(hk.Restrictions, scale), shift.Numerator);
        return new ThermalReading(t, kernel, fm, hk.Invariant ? hk.Dim : -1, pal, Contains(hk, comps, pi));
    }

    private static Mat Add(Mat a, Mat b) => GM.Add(a, b);
    private static Mat Sub(Mat a, Mat b) => GM.Subtract(a, b);

    // ===== IInspectable =====

    public string DisplayName => "SodiumSharpSubspacesWitness (the sharp subspaces at unequal rates)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;
    private static string Dims(int[] d) => $"({string.Join(", ", d)})";

    public string Summary =>
        $"two spin-3/2 nuclei under the full coupling at zero splitting, every jump at a rate of its own, exact over ℚ(i) in the product gauge: " +
        $"H₃ {Verdict(RootEvenAntiQ, "even under F and anticommuting with Q", "NOT as stated")}; the seven F_M {Verdict(FarEdgeHolds, "eigenoperators of L and L† at −s₀ at rates per nucleus and direction, five in V, and at an offset of L at −s₀ − 2iMω and of L† at the conjugate", "NOT as stated")}; " +
        $"the order ±4 differences {Verdict(DifferencesHold, "kept by every piece for identical nuclei (traces per unit rate −6, the coupling's and a splitting's 0)", "NOT kept as stated")}; " +
        $"dim U_m, Û_m, K_m, K̂_m and spec L|U_m = −spec L†|Û_m − 2s_m {Verdict(PointsHold, "as on the page at equal rates and at two points apart", "NOT as on the page")}; " +
        $"offsets on {Verdict(OffsetControlFires, "break the relation on U₁ at unequal rates only", "do NOT break it as stated")}; " +
        $"at two temperatures {Verdict(ThermalsHold, "K₀ is the seven F_M and the thermal state, eight, not palindromic about −s₀", "K₀ is NOT as stated")}.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode(
                displayName: "the far edge",
                summary: $"F_M = Π_M·F with the first nucleus at (J₀; r₊₁, r₋₁, r₊₂, r₋₂) = (6; 6, 2, 4, 2) and the second at (2; 2, 8, 10, 4): L(F_M) = L†(F_M) = −s₀·F_M on all seven, the √3 part annihilating each " +
                         $"({Verdict(FmPerNucleus, "exact", "NOT exact")}); in V for M = {string.Join(", ", FmInV)}; with 20 on I_z, L(F_M) = (−s₀ − 2iM·20)·F_M and L†(F_M) at the conjugate " +
                         $"({Verdict(FmAtOffset, "exact", "NOT exact")}); H₃ {Verdict(RootEvenAntiQ, "even under F and anticommuting with Q", "NOT")}, the rest of the flip-flop {Verdict(RestEvenCommQ, "even and commuting with Q", "NOT")}.",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the order ±4 differences",
                summary: "every piece of L, each jump on both nuclei at once, keeps TQ⊗sat − sat⊗TQ and the adjoints at order −4 " +
                         $"({Verdict(PiecesKeepDifferences, "exact", "NOT kept")}); on the first nucleus alone J₀, r₊₁, r₋₁, r₊₂, r₋₂ keep them: {string.Join(", ", OneNucleusPieceKeeps)} " +
                         "(the J₁ ladders read only the second bit, a coherence letter in all three cells); the traces on the order +4 pair: " +
                         string.Join(", ", PieceTraces.Select(p => $"{p.Name} {p.Trace}")) + ".",
                provenance: NodeProvenance.Live);

            foreach (var p in Points.Append(OffsetControl).Append(OffsetTwin))
                yield return new InspectableNode(
                    displayName: p.Name,
                    summary: $"dim U_m = {Dims(p.U)}, Û_m = {Dims(p.UHat)}, K_m = {Dims(p.K)}, K̂_m = {Dims(p.KHat)} for m = 0, 1, 2 (exact); " +
                             $"spec L|U_m = −spec L†|Û_m − 2s_m on m = {string.Join(", ", Enumerable.Range(0, 3).Where(m => p.U[m] > 0 && p.Cross[m]))} of the m with U_m not empty; " +
                             $"the cells of order ±5 {Verdict(p.FiveClosedInV, "closed and in V", "NOT closed or not in V")}; the ±4 differences {Verdict(p.DifferencesInvariantInV, "invariant and in V", "NOT")}, trace {p.DifferenceTrace} against −2s₁ = {-p.TwoS1}; " +
                             $"the identity in K₀ {p.IdentityInK0}, in K̂₀ {p.IdentityInKHat0}; L + s₀ = 0 on K₀ {p.K0Scalar}.",
                    provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "at a temperature",
                summary: string.Join("; ", Thermals.Select(t => $"t = {t.T}, (J₀; r₊₁, r₋₁, r₊₂, r₋₂) = (6; {2 * t.T}, 2, {2 * t.T * t.T}, 2): the thermal state in the kernel {t.ThermalInKernel}, " +
                                                              $"the F_M at −s₀ {t.FmEigen}, dim K₀ = {t.K0}, the thermal state in K₀ {t.ThermalInK0}, K₀ palindromic about −s₀ {t.K0Palindromic}")) + ".",
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
