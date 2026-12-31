using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Probes;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Resonance;

/// <summary>Per-bond K_CC_pr = max_t |∂S/∂J_b|(Q) scanner.
///
/// For uniform J at each Q: build L(Q) = D + J·M_H_total, diagonalize, evaluate ρ(t)
/// and ∂ρ/∂J_b via Duhamel, observable K_b(Q, t) = 2·Re(⟨ρ(t)| S_kernel | ∂ρ/∂J_b⟩).
/// Peak over t per (bond, Q): the t-grid seeds the maximum and <see cref="EnvelopeRefinement"/>
/// refines it in continuous t, so the curve is the envelope max_t, not a grid reading.
///
/// Performance: Q-grid parallelised via Parallel.For; the heavy O(dim³) operations
/// (L assembly, eigendecomposition, inverse, X_b = R⁻¹ · M_H_b · R, R†·S·R) go through MathNet
/// matrix ops which dispatch to native MKL once <see cref="MathNetSetup"/> is initialised.
/// They run once per Q; what is read at each t is in <see cref="DuhamelReading"/>, one per thread.
/// </summary>
public sealed class ResonanceScan
{
    public CoherenceBlock Block { get; }
    public ComplexVector Probe { get; }
    public ComplexMatrix SKernel { get; }

    public ResonanceScan(CoherenceBlock block)
    {
        MathNetSetup.EnsureInitialized();
        Block = block;
        Probe = DickeBlockProbe.Build(block);
        SKernel = SpatialSumKernel.Build(block);
    }

    /// <summary>Default Q grid: dQ = 0.025, range [0.20, 4.00] (153 points).</summary>
    public static double[] DefaultQGrid() => LinearQGrid(0.20, 4.00, 153);

    /// <summary>Reduced-resolution Q grid for fast inspection: <paramref name="points"/>
    /// linearly spaced between <paramref name="lo"/> and <paramref name="hi"/>.</summary>
    public static double[] LinearQGrid(double lo, double hi, int points)
    {
        if (points < 2) throw new ArgumentOutOfRangeException(nameof(points), $"need ≥2 points; got {points}");
        var g = new double[points];
        for (int i = 0; i < points; i++) g[i] = lo + (hi - lo) * i / (points - 1);
        return g;
    }

    /// <summary>Number of points of the default seed t grid (step 0.05·t_peak).</summary>
    public const int DefaultTPoints = 45;

    /// <summary>Default seed t grid: <see cref="DefaultTPoints"/> points spanning [0.2, 2.4]·t_peak
    /// with t_peak = 1/(4γ₀). It seeds the maximum and bounds the window; the value is refined in
    /// continuous t (<see cref="EnvelopeRefinement"/>).</summary>
    public double[] DefaultTGrid(int points = DefaultTPoints) => DefaultTGrid(Block.GammaZero, points);

    /// <summary>Default seed t grid for any γ₀, shared between full-block and effective-mode scanners.
    ///
    /// <para>The window has to contain the envelope's maximiser t*(Q) wherever a curve is read,
    /// the half-maximum flanks included, or the read is a window edge rather than the envelope.
    /// Measured at c = 2, N = 6, γ₀ = 0.05 (t_peak = 5): t*(Q) approaches 2·t_peak = 1/(2γ₀) as Q → 0
    /// (9.88 at Q = 0.2, 9.99 at Q = 0.05) and falls to about 0.36·t_peak at large Q (1.81 at Q = 5), with branch
    /// jumps where K(t) is multimodal. [0.2, 2.4]·t_peak holds all of these at N = 6. It does not hold
    /// every branch at larger N: the third bond from each end carries a late branch on the far right
    /// flank (bond 2): t* = 11.94 at Q = 3.85 for N = 10, just inside the window's end at 12, and
    /// 12.68 at Q = 3.65 for N = 11 and 12.93 for N = 12, past it. Those cells lie far above that
    /// bond's Q_peak (1.53) and do not reach its
    /// Q_peak or its left half-maximum; a cell whose grid winner sits on a window end is flagged in
    /// <see cref="KCurve.TStarAtWindowEdge"/>.</para></summary>
    public static double[] DefaultTGrid(double gammaZero, int points = DefaultTPoints)
    {
        double tPeak = EpAlgebra.TPeak(gammaZero);
        return LinearQGrid(0.2 * tPeak, 2.4 * tPeak, points);
    }

    /// <summary>The K-curve over the Q grid, one Q point per parallel work item.
    /// <paramref name="maxDegreeOfParallelism"/> caps the workers (−1, the default, lets the
    /// runtime choose); each worker holds its own dim × dim workspace, so at large blocks
    /// (c = 4, N = 8, dim 3920) the cap is what keeps the scan inside memory.</summary>
    public KCurve ComputeKCurve(IReadOnlyList<double>? qGrid = null, IReadOnlyList<double>? tGrid = null,
        int maxDegreeOfParallelism = -1)
    {
        var qArr = (qGrid ?? DefaultQGrid()).ToArray();
        var tArr = (tGrid ?? DefaultTGrid()).ToArray();

        var ctx = new ScanContext(Block, Probe, SKernel, tArr);
        int numBonds = ctx.Decomp.NumBonds;
        var kByBond = new double[numBonds, qArr.Length];
        var tAtPeak = new double[numBonds, qArr.Length];
        var atWindowEdge = new bool[numBonds, qArr.Length];

        using var workPool = new ThreadLocal<DuhamelReading>(() => new DuhamelReading(ctx.Dim), trackAllValues: false);
        var options = new ParallelOptions { MaxDegreeOfParallelism = maxDegreeOfParallelism };
        Parallel.For(0, qArr.Length, options, iQ =>
        {
            ScanAtQ(in ctx, qArr[iQ], iQ, workPool.Value!, kByBond, tAtPeak, atWindowEdge);
        });

        return new KCurve(Block, qArr, tArr, kByBond, tAtPeak, atWindowEdge);
    }

    private static void ScanAtQ(in ScanContext ctx, double q, int iQ, DuhamelReading work,
        double[,] kByBond, double[,] tAtPeak, bool[,] atWindowEdge)
    {
        int numBonds = ctx.Decomp.NumBonds;
        double j = q * ctx.GammaZero;

        // L(Q) = D + j · MhTotal (MKL via MathNet matrix ops)
        var L = ctx.Decomp.D + (Complex)j * ctx.Decomp.MhTotal;
        var evd = L.Evd();
        var R = evd.EigenVectors;
        var Rinv = R.Inverse();

        // Everything that carries no t is loaded once; the reading then costs two table passes per t.
        var G = R.ConjugateTranspose() * ctx.SKernel * R;
        work.LoadPoint(evd.EigenValues.ToArray(), (Rinv * ctx.Probe).ToArray(), G.AsColumnMajorArray() ?? G.ToColumnMajorArray(),
            ctx.TGrid);

        for (int b = 0; b < numBonds; b++)
        {
            var xB = Rinv * ctx.Decomp.MhPerBond[b] * R;
            work.LoadBond(xB.AsColumnMajorArray() ?? xB.ToColumnMajorArray());

            // Seed: the grid maximum. Envelope: refined in continuous t around it.
            var (iWin, kWin) = work.GridMaximum();
            (kByBond[b, iQ], tAtPeak[b, iQ], atWindowEdge[b, iQ]) = EnvelopeRefinement.Refine(ctx.TGrid, iWin, kWin, work.KAbs);
        }
    }

    private readonly struct ScanContext
    {
        public readonly CoherenceBlock Block;
        public readonly BlockLDecomposition Decomp;
        public readonly ComplexVector Probe;
        public readonly ComplexMatrix SKernel;
        public readonly double[] TGrid;
        public readonly double GammaZero;
        public readonly int Dim;

        public ScanContext(CoherenceBlock block, ComplexVector probe, ComplexMatrix sKernel, double[] tGrid)
        {
            Block = block;
            Decomp = block.Decomposition;
            Probe = probe;
            SKernel = sKernel;
            TGrid = tGrid;
            GammaZero = block.GammaZero;
            Dim = block.Basis.MTotal;
        }
    }
}
