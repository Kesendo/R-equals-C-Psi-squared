using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using Xunit;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Tests.Numerics;

/// <summary>The complex spacing ratio (Sá, Ribeiro, Prosen, PRX 2020), the non-Hermitian RMT
/// diagnostic: z_k = (NN−λ_k)/(NNN−λ_k) in C. The two reference classes are CALCULATED here (not
/// hardcoded) via the same diagnostic and must separate: a 2D-Poisson cloud → ⟨|z|⟩≈0.658,
/// ⟨cos θ⟩≈0 (no repulsion); a GinUE spectrum → ⟨|z|⟩≈0.738, ⟨cos θ⟩≈−0.241 (level repulsion +
/// angular avoidance). The references live in the production helper so the witness reuses them.</summary>
public class ComplexSpacingRatioTests
{
    [Fact]
    public void Poisson2D_Reference_Reads_AbsZ_Near0p658_AndCos_Near0()
    {
        var (meanAbs, meanCos) = ComplexSpacingRatio.PoissonDiskReference(count: 4000, seed: 1);
        Assert.InRange(meanAbs, 0.63, 0.69);
        Assert.InRange(meanCos, -0.04, 0.04);
    }

    [Fact]
    public void Ginue_Reference_Reads_AbsZ_Near0p738_AndCos_Negative()
    {
        var (meanAbs, meanCos) = ComplexSpacingRatio.GinueReference(n: 500, seed: 2);
        Assert.InRange(meanAbs, 0.71, 0.77);
        Assert.InRange(meanCos, -0.30, -0.16);
    }

    [Fact]
    public void TheTwoClasses_Separate_GinueRepelsPoissonDoesNot()
    {
        var pois = ComplexSpacingRatio.PoissonDiskReference(count: 4000, seed: 3);
        var gin = ComplexSpacingRatio.GinueReference(n: 500, seed: 4);
        Assert.True(gin.meanAbs > pois.meanAbs, "GinUE repels ⟹ larger ⟨|z|⟩ than Poisson");
        Assert.True(gin.meanCos < pois.meanCos - 0.1, "GinUE has angular avoidance (⟨cos θ⟩ < 0)");
    }

    // ---- per-point z values (Reviewer B: pool the dimensionless z's across spectra, NEVER raw
    //      eigenvalues; needed for the Door-C CSR sweep's bootstrap + finite-size-matched references) ----

    /// <summary>A deterministic, distinct, low-discrepancy point cloud (golden-ratio Halton-like), so
    /// the per-point/aggregate consistency check does not depend on any RNG.</summary>
    private static List<Complex> DeterministicCloud(int n)
    {
        var pts = new List<Complex>(n);
        for (int k = 1; k <= n; k++)
            pts.Add(new Complex((k * 0.6180339887498949) % 1.0, (k * 0.7548776662466927) % 1.0));
        return pts;
    }

    /// <summary>The new per-point ZValues must reproduce the trusted aggregate Of() exactly: ⟨|z|⟩ and
    /// ⟨cos arg z⟩ pooled over the returned z's equal Of()'s meanAbs / meanCos to machine precision.</summary>
    [Fact]
    public void ZValues_PooledMean_MatchesOfAggregate_Exactly()
    {
        var pts = DeterministicCloud(300);
        var (ofAbs, ofCos, _) = ComplexSpacingRatio.Of(pts);
        var zs = ComplexSpacingRatio.ZValues(pts);

        Assert.True(zs.Count > 100, $"expected many z's, got {zs.Count}");
        Assert.Equal(ofAbs, zs.Average(z => z.Magnitude), precision: 12);
        Assert.Equal(ofCos, zs.Average(z => Math.Cos(z.Phase)), precision: 12);
    }

    /// <summary>Below the cluster-representative gate (10) ZValues returns an empty list, mirroring Of()'s NaN
    /// gate, so a too-small spectrum contributes nothing to a pool.</summary>
    [Fact]
    public void ZValues_BelowGate_IsEmpty()
    {
        var pts = DeterministicCloud(7);
        Assert.Empty(ComplexSpacingRatio.ZValues(pts));
    }

    [Fact]
    public void FinitePrecisionClustering_DeclaresItsTolerance_AndIsNotExactDegeneracyRemoval()
    {
        Assert.Equal(9, ComplexSpacingRatio.ClusterDecimals);
        Assert.Contains("finite-precision", ComplexSpacingRatio.ClusteringScope,
            StringComparison.OrdinalIgnoreCase);
        Assert.Contains("tolerance-dependent", ComplexSpacingRatio.ClusteringScope,
            StringComparison.OrdinalIgnoreCase);
        Assert.Contains("not an exact degeneracy", ComplexSpacingRatio.ClusteringScope,
            StringComparison.OrdinalIgnoreCase);

        var baseline = Enumerable.Range(0, 10).Select(k => new Complex(10 * k, 0)).ToArray();
        var near = baseline.Append(new Complex(0.4e-9, 0)).ToArray();
        var resolved = baseline.Append(new Complex(0.6e-9, 0)).ToArray();

        Assert.Equal(10, ComplexSpacingRatio.Of(near).count);
        Assert.Equal(11, ComplexSpacingRatio.Of(resolved).count);
    }

    [Fact]
    public void FinitePrecisionClusterRepresentatives_AreCanonicalAndPermutationInvariant()
    {
        var cloud = DeterministicCloud(20);
        // Both points occupy the same 1e-9 bin.  The representative must not
        // depend on which eigensolver ordering reaches that bin first.
        cloud.Add(new Complex(0.4000000001, 0.3000000001));
        cloud.Add(new Complex(0.4000000004, 0.3000000004));

        var forward = ComplexSpacingRatio.ZValues(cloud).ToArray();
        cloud.Reverse();
        var reverse = ComplexSpacingRatio.ZValues(cloud).ToArray();

        Assert.Equal(forward, reverse);
        var a = ComplexSpacingRatio.Of(cloud);
        cloud.Sort((x, y) => x.Imaginary.CompareTo(y.Imaginary));
        var b = ComplexSpacingRatio.Of(cloud);
        Assert.Equal(a, b);
    }

    [Fact]
    public void PoissonReference_IsAnUncorrelatedBenchmark_NotAnIntegrabilityVerdict()
    {
        Assert.Contains("uncorrelated 2D-Poisson reference", ComplexSpacingRatio.ReferenceScope,
            StringComparison.OrdinalIgnoreCase);
        Assert.Contains("does not prove integrability", ComplexSpacingRatio.ReferenceScope,
            StringComparison.OrdinalIgnoreCase);
        Assert.Contains("does not classify", ComplexSpacingRatio.ReferenceScope,
            StringComparison.OrdinalIgnoreCase);
    }

    /// <summary>The finite-size reference z-value draws must agree with the existing aggregate
    /// references when pooled over the SAME seed (same cloud), so a pool of small finite-size draws is
    /// a faithful, bias-matched reference rather than the asymptotic 0.658/0.738.</summary>
    [Fact]
    public void PoissonAndGinueZValues_PooledMean_MatchTheirAggregateReferences()
    {
        var poisZ = ComplexSpacingRatio.PoissonDiskZValues(count: 4000, seed: 5);
        var poisAgg = ComplexSpacingRatio.PoissonDiskReference(count: 4000, seed: 5);
        Assert.Equal(poisAgg.meanAbs, poisZ.Average(z => z.Magnitude), precision: 12);

        var ginZ = ComplexSpacingRatio.GinueZValues(n: 300, seed: 6);
        var ginAgg = ComplexSpacingRatio.GinueReference(n: 300, seed: 6);
        Assert.Equal(ginAgg.meanAbs, ginZ.Average(z => z.Magnitude), precision: 12);

        var tsZ = ComplexSpacingRatio.TransposeSymmetricZValues(n: 150, seed: 7);
        var tsAgg = ComplexSpacingRatio.TransposeSymmetricReference(n: 150, seed: 7);
        Assert.Equal(tsAgg.meanAbs, tsZ.Average(z => z.Magnitude), precision: 12);
        Assert.Equal(tsAgg.meanCos, tsZ.Average(z => Math.Cos(z.Phase)), precision: 12);
    }

    // ---- the transposition-symmetric class (AI†) ----

    private static (double meanAbs, double meanCos) Pool(Func<int, IReadOnlyList<Complex>> draw, int draws, int seedBase)
    {
        var zs = new List<Complex>();
        for (int s = 0; s < draws; s++) zs.AddRange(draw(seedBase + s));
        return (zs.Average(z => z.Magnitude), zs.Average(z => Math.Cos(z.Phase)));
    }

    /// <summary>An AI† pool reads apart from a GinUE pool of the same size and number of draws: ⟨|z|⟩ lower and
    /// ⟨cos⟩ less negative. An independent numpy re-implementation over 200 seed blocks of 30 draws at n = 200
    /// put AI† minus GinUE at −0.0153 (sd 0.0045) in ⟨|z|⟩ and +0.0509 (sd 0.0132) in ⟨cos⟩, and GinUE minus
    /// GinUE at 0 with sd 0.0041 and 0.0135. At 120 draws the sd halve, and the margins sit at the midpoints,
    /// 0.0075 and 0.025, about 3.5 sd from both the signal and the control. The control asks the same question
    /// of two GinUE pools with other seeds. Run as a mutation, a plain Ginibre draw in place of the
    /// transposition-symmetric one fails the separation.</summary>
    [Fact]
    public void TransposeSymmetric_Reference_ReadsApartFromGinue()
    {
        const int n = 200, draws = 120;
        var ai = Pool(s => ComplexSpacingRatio.TransposeSymmetricZValues(n, s), draws, 10);
        var gin = Pool(s => ComplexSpacingRatio.GinueZValues(n, s), draws, 50000);
        var gin2 = Pool(s => ComplexSpacingRatio.GinueZValues(n, s), draws, 90000);

        Assert.True(ai.meanAbs < gin.meanAbs - 0.0075, $"AI† ⟨|z|⟩ {ai.meanAbs:F4} vs GinUE {gin.meanAbs:F4}");
        Assert.True(ai.meanCos > gin.meanCos + 0.025, $"AI† ⟨cos⟩ {ai.meanCos:F4} vs GinUE {gin.meanCos:F4}");
        // the control: the same comparison between two Ginibre pools stays inside both margins
        Assert.True(Math.Abs(gin.meanAbs - gin2.meanAbs) < 0.0075, $"GinUE vs GinUE ⟨|z|⟩ {gin.meanAbs:F4} / {gin2.meanAbs:F4}");
        Assert.True(Math.Abs(gin.meanCos - gin2.meanCos) < 0.025, $"GinUE vs GinUE ⟨cos⟩ {gin.meanCos:F4} / {gin2.meanCos:F4}");
        // and the AI† pool still reads angular repulsion, well away from the uncorrelated cloud
        Assert.True(ai.meanCos < -0.08, $"AI† ⟨cos⟩ {ai.meanCos:F4}");
    }

    /// <summary>Why the reference is needed: under the builder's vec convention L is complex symmetric,
    /// Lᵀ = L, when H is symmetric and every jump is real and symmetric, since each Kronecker term is then its
    /// own transpose. Read on the XY chain and on XXZ with a Z field, both under Z dephasing at unequal
    /// couplings, and with an off-diagonal real symmetric jump (X on every site). The zeros are exact because
    /// these H and jumps are bitwise symmetric: their Pauli entries are 0, ±1 and ±i, scaled alike. Two
    /// controls, one per condition, enter through the same builder: a Dzyaloshinskii-Moriya term XY − YX makes
    /// H complex Hermitian (Hᵀ ≠ H), and a loss jump |0⟩⟨1| is real but not symmetric; each breaks it.</summary>
    [Fact]
    public void Liouvillian_OfASymmetricH_UnderRealSymmetricJumps_IsComplexSymmetric()
    {
        const int n = 3;
        double[] hops = { 0.83, 1.37 };
        double[] gamma = { 0.31, 0.77, 0.52 };
        List<ComplexMatrix> Jumps(Func<int, ComplexMatrix> op) => Enumerable.Range(0, n)
            .Select(s => (Complex)Math.Sqrt(gamma[s]) * op(s)).ToList();
        var zJumps = Jumps(s => PauliString.SiteOp(n, s, PauliLetter.Z));
        var xJumps = Jumps(s => PauliString.SiteOp(n, s, PauliLetter.X));
        var lossJumps = Jumps(s => (PauliString.SiteOp(n, s, PauliLetter.X) + Complex.ImaginaryOne * PauliString.SiteOp(n, s, PauliLetter.Y)) / 2);

        ComplexMatrix Bond(int b, PauliLetter p, PauliLetter q) => PauliString.SiteOp(n, b, p) * PauliString.SiteOp(n, b + 1, q);
        var xy = Matrix<Complex>.Build.Dense(1 << n, 1 << n);
        for (int b = 0; b < n - 1; b++)
            xy += (Complex)(hops[b] / 2) * (Bond(b, PauliLetter.X, PauliLetter.X) + Bond(b, PauliLetter.Y, PauliLetter.Y));
        var xxz = xy.Clone();
        for (int b = 0; b < n - 1; b++) xxz += (Complex)0.61 * Bond(b, PauliLetter.Z, PauliLetter.Z);
        for (int s = 0; s < n; s++) xxz += (Complex)(0.2 + 0.3 * s) * PauliString.SiteOp(n, s, PauliLetter.Z);
        var dm = xy + (Complex)0.37 * (Bond(0, PauliLetter.X, PauliLetter.Y) - Bond(0, PauliLetter.Y, PauliLetter.X));

        double Asym(ComplexMatrix h, List<ComplexMatrix> jumps)
        {
            var l = LindbladianBuilder.Build(h, jumps);
            return (l - l.Transpose()).Enumerate().Max(z => z.Magnitude);
        }

        Assert.Equal(0.0, Asym(xy, zJumps));
        Assert.Equal(0.0, Asym(xxz, zJumps));
        Assert.Equal(0.0, Asym(xy, xJumps));
        Assert.True(Asym(dm, zJumps) > 0.1, $"the DM term must break Lᵀ = L, got {Asym(dm, zJumps):E3}");
        Assert.True(Asym(xy, lossJumps) > 0.1, $"the loss jump must break Lᵀ = L, got {Asym(xy, lossJumps):E3}");
    }
}
