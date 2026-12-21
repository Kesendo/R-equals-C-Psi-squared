using System;
using System.Collections.Generic;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;

namespace RCPsiSquared.Core.Numerics;

/// <summary>The complex spacing ratio (Sá, Ribeiro, Prosen, PRX 2020), the non-Hermitian RMT
/// diagnostic for a spectrum in the complex plane: for each eigenvalue λ_k, z_k = (NN−λ_k)/(NNN−λ_k)
/// where NN/NNN are its nearest and next-nearest neighbours. ⟨|z|⟩ and ⟨cos arg z⟩ classify the
/// spectrum: an uncorrelated 2D-Poisson cloud reads ⟨|z|⟩≈0.658, ⟨cos⟩≈0; a
/// GinUE spectrum (dissipative quantum chaos) reads ⟨|z|⟩≈0.738, ⟨cos⟩≈−0.241 (level repulsion).
/// In the bulk, a generator with transposition symmetry, Lᵀ = L, has its own chaotic class (AI†), read
/// against <see cref="TransposeSymmetricReference"/> rather than GinUE.
/// The reference ensembles are produced by the same diagnostic (no hardcoded comparison values).
/// Agreement with the Poisson reference does not prove integrability or classify the measured Liouvillian.
///
/// <para><see cref="ZValues"/> exposes the per-point z's so they can be POOLED across many spectra
/// (the methodologically correct way to build a CSR statistic over a q-sweep or a disorder ensemble:
/// compute z within each fixed-parameter spectrum, then pool the dimensionless z's — never concatenate
/// raw eigenvalues across spectra, which superimposes independent point processes and fakes Poisson).
/// <see cref="PoissonDiskZValues"/> / <see cref="GinueZValues"/> give the per-point z's of one
/// finite-size reference draw, so a pool of small draws is a finite-size-matched reference rather than
/// the asymptotic 0.658 / 0.738.</para></summary>
public static class ComplexSpacingRatio
{
    public const int ClusterDecimals = 9;

    public const string ClusteringScope =
        "Rounding to 9 decimal places selects finite-precision cluster representatives. " +
        "The resulting CSR and cluster count are tolerance-dependent and not an exact degeneracy census.";

    public const string ReferenceScope =
        "The uncorrelated 2D-Poisson reference is a numerical benchmark. Agreement does not prove integrability " +
        "and does not classify the measured Liouvillian.";

    /// <summary>Represent each finite-precision cluster once by its canonically ordered rounded
    /// coordinate at <see cref="ClusterDecimals"/> decimal places, then compute the per-representative z's:
    /// z = (NN−λ)/(NNN−λ). The clustering is tolerance-dependent, not an exact degeneracy
    /// test. It avoids zero NN denominators in the chosen numerical resolution but can also merge
    /// a sufficiently close nondegenerate pair.</summary>
    private static (List<Complex> zs, int distinct) Compute(IReadOnlyList<Complex> points)
    {
        var seen = new HashSet<(long, long)>();
        double scale = Math.Pow(10, ClusterDecimals);
        foreach (var p in points)
            seen.Add(((long)Math.Round(p.Real * scale),
                      (long)Math.Round(p.Imaginary * scale)));

        // Use the rounded coordinate itself, in a canonical order, rather than
        // whichever raw eigensolver point happened to reach a bin first.
        // Thus both the representative population and equidistance tie order
        // are independent of the incoming EVD order.
        var pts = seen.OrderBy(key => key.Item1).ThenBy(key => key.Item2)
            .Select(key => new Complex(key.Item1 / scale, key.Item2 / scale)).ToList();

        int n = pts.Count;
        var zs = new List<Complex>(n);
        if (n < 10) return (zs, n);

        for (int k = 0; k < n; k++)
        {
            double d1 = double.PositiveInfinity, d2 = double.PositiveInfinity;
            int i1 = -1, i2 = -1;
            for (int j = 0; j < n; j++)
            {
                if (j == k) continue;
                double d = (pts[j] - pts[k]).Magnitude;
                if (d < d1) { d2 = d1; i2 = i1; d1 = d; i1 = j; }
                else if (d < d2) { d2 = d; i2 = j; }
            }
            if (i2 < 0) continue;
            var denom = pts[i2] - pts[k];
            if (denom.Magnitude > 1e-12)
                zs.Add((pts[i1] - pts[k]) / denom);
        }
        return (zs, n);
    }

    /// <summary>⟨|z|⟩, ⟨cos arg z⟩, and the finite-precision cluster-representative count over a
    /// complex spectrum. Returns NaN if fewer than 10 representatives remain (or none has a valid
    /// neighbour ratio). The count and CSR are tolerance-dependent.</summary>
    public static (double meanAbs, double meanCos, int count) Of(IReadOnlyList<Complex> points)
    {
        var (zs, distinct) = Compute(points);
        if (distinct < 10 || zs.Count == 0) return (double.NaN, double.NaN, distinct);

        double sumAbs = 0, sumCos = 0;
        foreach (var z in zs) { sumAbs += z.Magnitude; sumCos += Math.Cos(z.Phase); }
        return (sumAbs / zs.Count, sumCos / zs.Count, distinct);
    }

    /// <summary>The per-cluster-representative complex spacing ratios z_k over one spectrum, using
    /// the declared finite-precision rounding. Empty if fewer than 10 representatives remain. Pool
    /// these across spectra to build a CSR statistic over a q-sweep or a disorder ensemble, then
    /// bootstrap the pooled list. This is not an exact degeneracy census.</summary>
    public static IReadOnlyList<Complex> ZValues(IReadOnlyList<Complex> points) => Compute(points).zs;

    /// <summary>A 2D-Poisson cloud: uniform points in the unit disk, seeded RNG (reproducible).</summary>
    private static List<Complex> PoissonDiskCloud(int count, int seed)
    {
        var r = new Random(seed);
        var pts = new List<Complex>(count);
        while (pts.Count < count)
        {
            double x = 2 * r.NextDouble() - 1, y = 2 * r.NextDouble() - 1;
            if (x * x + y * y <= 1.0) pts.Add(new Complex(x, y));
        }
        return pts;
    }

    /// <summary>A GinUE spectrum: eigenvalues of an n×n complex Gaussian matrix (managed MathNet EVD,
    /// no native dependency). CSR is scale-invariant, so the entries need no 1/√n normalisation.</summary>
    private static List<Complex> GinueCloud(int n, int seed)
    {
        var r = new Random(seed);
        var m = Matrix<Complex>.Build.Dense(n, n, (_, _) => new Complex(Gauss(r), Gauss(r)));
        var vals = m.Evd().EigenValues;
        var pts = new List<Complex>(n);
        for (int i = 0; i < n; i++) pts.Add(vals[i]);
        return pts;
    }

    /// <summary>A transposition-symmetric spectrum: eigenvalues of M = A + Aᵀ, A an n×n complex Gaussian
    /// matrix, so M = Mᵀ (class AI†, Hamazaki, Kawabata, Kura and Ueda, Phys. Rev. Research 2, 023286 (2020),
    /// whose transposition-symmetric classes have their own level statistics, apart from GinUE).</summary>
    private static List<Complex> TransposeSymmetricCloud(int n, int seed)
    {
        var r = new Random(seed);
        var a = Matrix<Complex>.Build.Dense(n, n, (_, _) => new Complex(Gauss(r), Gauss(r)));
        var vals = (a + a.Transpose()).Evd().EigenValues;
        var pts = new List<Complex>(n);
        for (int i = 0; i < n; i++) pts.Add(vals[i]);
        return pts;
    }

    /// <summary>The uncorrelated 2D-Poisson reference: ⟨|z|⟩, ⟨cos⟩ of a random point cloud, computed
    /// live (never hardcoded). This benchmark does not prove integrability.</summary>
    public static (double meanAbs, double meanCos) PoissonDiskReference(int count, int seed)
    {
        var (a, c, _) = Of(PoissonDiskCloud(count, seed));
        return (a, c);
    }

    /// <summary>The dissipative-chaos reference: ⟨|z|⟩, ⟨cos⟩ of a GinUE spectrum, computed live.</summary>
    public static (double meanAbs, double meanCos) GinueReference(int n, int seed)
    {
        var (a, c, _) = Of(GinueCloud(n, seed));
        return (a, c);
    }

    /// <summary>The transposition-symmetric chaos reference (class AI†): ⟨|z|⟩, ⟨cos⟩ of the spectrum of a
    /// complex symmetric Gaussian matrix, computed live. It is the bulk comparison for a generator that is
    /// complex symmetric: the Liouvillian of a real symmetric H under real symmetric jumps (Z dephasing)
    /// satisfies Lᵀ = L in the computational basis, and every block cut out of it by a real orthogonal
    /// change of basis (popcount sectors, ladder components, reflection halves) keeps the symmetry; a gauge
    /// that is not orthogonal, such as F151's real form, keeps the spectrum but not the matrix's symmetry.
    /// The reference carries the transposition symmetry alone. A Lindblad block often carries more, a
    /// spectrum closed under λ ↦ λ̄ (ρ ↦ ρ†, F119, on the blocks it keeps; on the XY chain F151's gauge, on
    /// every block) and on self-folded pieces under λ ↦ −2σ − λ̄, and these act
    /// near the real axis and the centre line: read such a spectrum on one copy away from them (Im λ > 0,
    /// one side of the line) before setting it beside this reference.
    /// Hamazaki, Nakagawa, Haga and Ueda (arXiv:2206.02984) compare a dephasing chain with this class.</summary>
    public static (double meanAbs, double meanCos) TransposeSymmetricReference(int n, int seed)
    {
        var (a, c, _) = Of(TransposeSymmetricCloud(n, seed));
        return (a, c);
    }

    /// <summary>The per-point z's of one finite-size transposition-symmetric (AI†) draw, for pooling a
    /// finite-size-matched reference at the measurement's per-spectrum size.</summary>
    public static IReadOnlyList<Complex> TransposeSymmetricZValues(int n, int seed) => ZValues(TransposeSymmetricCloud(n, seed));

    /// <summary>The per-point z's of one finite-size 2D-Poisson draw, for pooling a finite-size-matched
    /// reference at the measurement's per-spectrum size.</summary>
    public static IReadOnlyList<Complex> PoissonDiskZValues(int count, int seed) => ZValues(PoissonDiskCloud(count, seed));

    /// <summary>The per-point z's of one finite-size GinUE draw, for pooling a finite-size-matched
    /// reference at the measurement's per-spectrum size.</summary>
    public static IReadOnlyList<Complex> GinueZValues(int n, int seed) => ZValues(GinueCloud(n, seed));

    private static double Gauss(Random r)
    {
        double u1 = 1.0 - r.NextDouble(), u2 = 1.0 - r.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }
}
