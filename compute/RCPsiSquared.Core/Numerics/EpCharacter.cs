using System;
using System.Linq;
using System.Numerics;
using System.Runtime.ExceptionServices;
using System.Threading.Tasks;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Numerics;

/// <summary>The artifact-free EP-character diagnostic: tells a genuine DEFECTIVE exceptional point
/// (a Jordan block, two eigenvectors coalesced) from a DIABOLIC degeneracy (a normal repeated
/// eigenvalue, eigenvectors independent) from a NEAR-EP (a simple isolated eigenvalue with a
/// non-orthogonal neighbour). It is the non-<c>eig</c>-eigenvector SIBLING of
/// <see cref="PhaseRigidity"/>.
///
/// <para><b>Why it exists.</b> <see cref="PhaseRigidity"/> reads r = 1/√K, K the Petermann factor, off a
/// single <c>Evd(L)</c>. K is large beside an exceptional point as well as at it, and can be large with none near, so a
/// small r at one Q decides nothing; and at the point itself <c>eig</c> returns an ill-conditioned eigenvector
/// basis. None of the three measures here reads an <c>eig</c> eigenvector:</para>
///
/// <list type="number">
/// <item><b>Riesz spectral-projector</b> P = (1/2πi)∮(zI−L)⁻¹ dz on a small circle enclosing only the
/// target cluster, by M-point midpoint quadrature of the resolvent. ‖P‖₂ ≫ 1 ⟺ the enclosed eigenspace
/// is non-orthogonal to the rest (non-normality leaking in from OUTSIDE the contour). NOTE: on a CLOSED
/// small block (the contour encloses the WHOLE matrix, e.g. a bare 2×2) ‖P‖₂ ≈ 1 trivially and CANNOT
/// gate — so it is supplementary, never load-bearing. The discriminators are 2 and 3.</item>
/// <item><b>Departure-from-normality</b> of the compression A = VᴴLV (V = an orthonormal basis of
/// range(P), from the leading left singular vectors of P): dep = √(max(0, ‖A‖_F² − Σ|λ(A)|²)). For a
/// normal A, ‖A‖_F² = Σ|λ|² exactly, so dep = 0; a Jordan block leaves the coupling in the off-diagonal,
/// so dep > 0. Basis-independent (a unitary change of V leaves both terms invariant).</item>
/// <item><b>Geometric vs algebraic multiplicity.</b> alg = #eigenvalues enclosed = round(Re tr P);
/// geo = nullity of (A − λ̄·I) at the compression's mean eigenvalue λ̄, by SVD with an ABSOLUTE floor
/// (the F86a/reference lesson: a near-zero (A − λ̄I) must not be read full-rank because a relative
/// tolerance scales to 0). Where the eigenvalues have met, geo &lt; alg ⟹ DEFECTIVE (a Jordan block) and
/// geo = alg ⟹ DIABOLIC. At a pair split so far that λ̄ is no eigenvalue within that floor the nullity is 0, and
/// geo reads its lower bound 1 whatever the pair, a normal one included. For two levels beside a Jordan block the
/// smallest singular value is split²/(4·dep), so that takes a split of some 2·10⁻³·dep.</item>
/// </list>
///
/// <para><b>Verdict.</b> alg ≥ 2 with geo &lt; alg and dep above tolerance ⟹ <see cref="EpKind.Defective"/>;
/// alg ≥ 2 with geo = alg and dep ≈ 0 ⟹ <see cref="EpKind.Diabolic"/>; exactly one eigenvalue enclosed
/// with a large ‖P‖ ⟹ <see cref="EpKind.NearEp"/> (an off-axis EP felt as non-orthogonality);
/// otherwise <see cref="EpKind.Normal"/>.</para>
///
/// <para><b>One reading beside a meeting point is no certificate.</b> At a split pair Defective says only that the
/// compression is not normal, and beside a diabolic crossing whose two eigenvectors are oblique that holds too. What
/// decides is the limit. While nothing else enters the circle the compression's invariants run continuously into their
/// values at the meeting point, so the split goes to 0 with the departure staying at a Jordan block, and both go to 0
/// at a crossing. The eigenvector cosine of a pair adds nothing to these two numbers: |cos| = dep/√(dep² + split²).</para>
///
/// <para><b>What the departure tolerance does not see.</b> "dep above tolerance" is dep/max(1, ‖A‖_F) &gt; 1e-2,
/// and ‖A‖_F carries the eigenvalue itself (≈ √alg·|λ̄| for a compression near λ̄·I), so the Defective/Normal
/// boundary moves with where the eigenvalue sits rather than with the Jordan coupling alone: a genuine Jordan pair
/// (geo &lt; alg) with dep &lt; 1e-2·max(1, ‖A‖_F) reads <see cref="EpKind.Normal"/>. The XXZ Δ = 0.02 EP2s of the
/// N=4 and N=7 (SE,DE) blocks include such pairs (departures 0.0015 to 0.022 at |λ| ≈ 4.2 to 4.9). A caller that must
/// certify a Jordan block reads <see cref="Reading.Geometric"/> against <see cref="Reading.Algebraic"/>
/// instead, as the XXZ Δ certifier in Diagnostics does (XxzCoherenceBlock.CertifiedCharacterVerdict). A Diabolic
/// verdict is affected only below the nullity threshold: a Jordan coupling under
/// max(1e-6·σ_max, 1e-7·max(‖A‖₂, 1)) reads geo = alg and so Diabolic (the XXZ certifier's resolution paragraph
/// gives the N=7 case, Δ below about 1.5e-7).</para>
///
/// <para>Port of the artifact-free machinery in <c>simulations/spectral/review_f86a_diabolic_vs_defective.py</c>
/// and <c>simulations/review_coherence_horizon_ep.py</c>; the live lab is
/// <c>EpCharacterWitness</c> (<c>inspect --root epcharacter</c>).</para></summary>
public static class EpCharacter
{
    /// <summary>The four character verdicts.</summary>
    public enum EpKind
    {
        /// <summary>At a meeting point a genuine 2nd-order (or higher) exceptional point: a Jordan block, geo &lt; alg,
        /// departure-from-normality above tolerance, the eigenvectors coalesced. At a pair still split: a compression
        /// that is not normal.</summary>
        Defective,

        /// <summary>A diabolic point: a normal repeated eigenvalue, geo = alg, departure ≈ 0. The
        /// eigenvectors stay independent (the eigenvalues merely touch).</summary>
        Diabolic,

        /// <summary>A simple isolated eigenvalue (alg = 1) whose enclosing projector norm is large:
        /// an off-axis EP felt as non-orthogonality with neighbours, but not coalesced on this
        /// contour.</summary>
        NearEp,

        /// <summary>No coalescence and no non-normality: a normal, well-separated eigenvalue.</summary>
        Normal,
    }

    /// <summary>The three artifact-free measures plus the verdict. <paramref name="ProjectorNorm"/> is the
    /// supplementary ‖P‖₂; <paramref name="Algebraic"/> = round(Re tr P); <paramref name="Geometric"/> =
    /// SVD nullity of (A − λ̄I), never below 1; <paramref name="Departure"/> = departure-from-normality of A;
    /// <paramref name="CompressionEigenvalues"/> are the eigenvalues of the compression A (its dimension
    /// is <paramref name="Algebraic"/>); <paramref name="EigenvectorMergeCos"/> is |cos∠| of the two
    /// compression eigenvectors when alg = 2 (→ 1 as a Jordan pair coalesces), else NaN.</summary>
    public readonly record struct Reading(
        EpKind Kind,
        double ProjectorNorm,
        double AlgebraicRaw,
        int Algebraic,
        int Geometric,
        double Departure,
        double CompressionNorm,
        Complex[] CompressionEigenvalues,
        double EigenvectorMergeCos);

    /// <summary>Quadrature points on the Riesz contour. 600 midpoints match the Python reference; the
    /// resolvent is smooth on a circle that cleanly separates the cluster, so this is plenty.</summary>
    public const int DefaultQuadraturePoints = 600;

    /// <summary>How many points the contour needs when the spectrum is known. The midpoint rule puts 1/(1 + w^M) in
    /// place of 1 inside and 0 outside, w = (λ − center)/radius, so it misses by |w|^M at an eigenvalue inside and by
    /// |w|^−M at one outside. The points returned bring both to 10⁻²⁴, far enough below the rounding of a resolvent
    /// that neither a Jordan coupling nor oblique eigenvectors lift them back to it; never more than
    /// <see cref="DefaultQuadraturePoints"/>.</summary>
    public static int QuadraturePoints(IEnumerable<Complex> spectrum, Complex center, double radius)
    {
        double worst = spectrum.Select(z => (z - center).Magnitude / radius).Max(w => Math.Min(w, 1.0 / w));
        double points = worst < 1.0 ? Math.Ceiling(-24.0 / Math.Log10(worst)) : DefaultQuadraturePoints;
        return (int)Math.Clamp(points, 24, DefaultQuadraturePoints);
    }

    private const double DepartureRelTolerance = 1e-2;   // dep/‖A‖ below this ⟹ "normal" compression
    private const double NearEpProjectorNorm = 10.0;     // ‖P‖₂ above this on a simple eigenvalue ⟹ near-EP

    /// <summary>The Riesz spectral projector P = (1/2πi)∮(zI − L)⁻¹ dz on the circle of radius
    /// <paramref name="radius"/> about <paramref name="center"/>, by <paramref name="quadPoints"/>-point
    /// midpoint quadrature. A pure resolvent contour integral — never an <c>eig</c> eigenvector. P is the
    /// spectral projector onto the eigenvalues strictly inside the contour; tr P = Σ (algebraic
    /// multiplicities enclosed), and ‖P‖₂ ≥ 1 with equality iff the enclosed eigenspace is orthogonal to
    /// its complement.</summary>
    public static ComplexMatrix RieszProjector(ComplexMatrix l, Complex center, double radius,
        int quadPoints = DefaultQuadraturePoints)
    {
        int d = l.RowCount;
        var minusL = (-l).ToColumnMajorArray();
        const double twoPi = 2.0 * Math.PI;

        // The resolvents are independent of each other: arcs of the contour, summed side by side. The number of arcs
        // is fixed and their sums are added in order, so the result does not depend on which arc ends first.
        const int arcs = 24;
        var sums = new Complex[arcs][];
        int atOnce = d < 1000 ? Environment.ProcessorCount : BlockSolveParallelism.Outer;
        void Sum(int arc)
        {
            var sum = sums[arc] = new Complex[minusL.Length];
            for (int k = quadPoints * arc / arcs; k < quadPoints * (arc + 1) / arcs; k++)
            {
                double th = twoPi * (k + 0.5) / quadPoints;
                Complex z = center + radius * Complex.FromPolarCoordinates(1.0, th);
                // dz = i·r·e^{iθ}·(2π/M); the integrand is (zI − L)⁻¹.
                Complex dz = Complex.ImaginaryOne * radius * Complex.FromPolarCoordinates(1.0, th) * (twoPi / quadPoints);
                var shifted = (Complex[])minusL.Clone();
                for (int i = 0; i < d; i++) shifted[i * d + i] += z;
                var resolvent = MklDirect.InverseRaw(shifted, d);
                for (int i = 0; i < sum.Length; i++) sum[i] += resolvent[i] * dz;
            }
        }
        try
        {
            using (BlockSolveParallelism.LeaseSolveThreads(atOnce))
                Parallel.For(0, arcs, new ParallelOptions { MaxDegreeOfParallelism = atOnce }, Sum);
        }
        catch (AggregateException e) when (e.InnerException is not null)
        {
            ExceptionDispatchInfo.Capture(e.InnerException).Throw();   // a contour point on an eigenvalue, as itself
        }
        var p = sums[0];
        for (int arc = 1; arc < arcs; arc++)
            for (int i = 0; i < p.Length; i++) p[i] += sums[arc][i];
        return Matrix<Complex>.Build.Dense(d, d, p).Divide(new Complex(0, twoPi));   // /(2πi)
    }

    /// <summary>‖P‖₂ and an orthonormal basis of range(P): the first <paramref name="rank"/> left singular vectors
    /// of P (its dominant <paramref name="rank"/>-dimensional column space), a d×rank matrix V with VᴴV = I.</summary>
    private static (double Norm, ComplexMatrix Basis) NormAndRange(ComplexMatrix p, int rank)
    {
        var svd = p.Svd();
        return (svd.S.Select(sv => sv.Real).Max(), svd.U.SubMatrix(0, p.RowCount, 0, rank));
    }

    /// <summary>Departure-from-normality of A: √(max(0, ‖A‖_F² − Σ|λ(A)|²)). Zero for a normal matrix,
    /// positive for a defective one (the Frobenius norm counts the Jordan off-diagonal that the
    /// eigenvalues miss). Schur-free: uses only the Frobenius norm and the eigenvalue magnitudes, both
    /// unitarily invariant.</summary>
    public static double DepartureFromNormality(ComplexMatrix a)
    {
        double froSq = a.FrobeniusNorm();
        froSq *= froSq;
        double eigSumSq = a.Evd().EigenValues.Sum(e => e.Magnitude * e.Magnitude);
        return Math.Sqrt(Math.Max(0.0, froSq - eigSumSq));
    }

    /// <summary>The SVD nullity of M = A − shift·I with an absolute-and-relative threshold: #singular
    /// values below max(relTol·σ_max, absTol·max(‖A‖₂, 1)). The absolute floor is the F86a lesson — a
    /// matrix that is exactly or nearly the zero matrix (a diabolic A − λ̄I where every eigenvalue equals
    /// λ̄) must read as fully null, but a purely relative tolerance scales the threshold to 0 and reads it
    /// full-rank. Returned nullity is clamped to ≥ 1, right for a shift at an eigenvalue; at the mean of a pair split
    /// so far that no singular value falls below the threshold, the 1 is this clamp and no reading.</summary>
    public static int Nullity(ComplexMatrix a, Complex shift, double relTol = 1e-6, double absTol = 1e-7)
    {
        var m = a - shift * Matrix<Complex>.Build.DenseIdentity(a.RowCount);
        // For a complex matrix MathNet returns the singular values as a Vector<Complex> (non-negative
        // reals stored in the real part); take their real magnitudes.
        var s = m.Svd().S.Select(sv => sv.Real).ToArray();
        double aNorm = Math.Max(SpectralNorm(a), 1.0);
        double sMax = s.Length > 0 ? s.Max() : 0.0;
        double thr = Math.Max(relTol * sMax, absTol * aNorm);
        int nullity = s.Count(sv => sv < thr);
        return Math.Max(nullity, 1);
    }

    /// <summary>The spectral norm ‖A‖₂ = the largest singular value of A.</summary>
    public static double SpectralNorm(ComplexMatrix a) => a.Svd().S.Select(sv => sv.Real).Max();

    /// <summary>|cos∠| between the two eigenvectors of a 2×2 (normalised): dep/√(dep² + split²) in the departure
    /// from normality and the split of the two eigenvalues, so no measure of its own. → 1 as a Jordan pair
    /// coalesces; bounded away from 1 for a diabolic pair.
    /// Returns NaN if A is not 2×2.</summary>
    public static double EigenvectorMergeCosine(ComplexMatrix a)
    {
        if (a.RowCount != 2) return double.NaN;
        var evd = a.Evd();
        var v0 = evd.EigenVectors.Column(0);
        var v1 = evd.EigenVectors.Column(1);
        v0 = v0.Divide(v0.L2Norm());
        v1 = v1.Divide(v1.L2Norm());
        // |⟨v0, v1⟩| with the Hermitian inner product.
        Complex ip = v0.ConjugateDotProduct(v1);
        return ip.Magnitude;
    }

    /// <summary>Characterise the eigenvalue cluster of L enclosed by a circle of radius
    /// <paramref name="radius"/> about <paramref name="center"/>, via the three artifact-free measures.
    /// <paramref name="center"/> should be the cluster midpoint and <paramref name="radius"/> chosen to
    /// enclose ONLY that cluster (outside any split, inside the next eigenvalue).
    ///
    /// <para>geo is read from the compression A at its OWN mean eigenvalue λ̄ = mean λ(A), not from
    /// (L − center·I): when a Jordan pair is split to ~√(machine-ε), the contour midpoint is not an exact
    /// eigenvalue of L, so the full-matrix nullity at <paramref name="center"/> would read 0. The
    /// compression localises the question to the enclosed 2×2/3×3, where λ̄ is the genuine repeated
    /// value.</para></summary>
    public static Reading Characterize(ComplexMatrix l, Complex center, double radius,
        int quadPoints = DefaultQuadraturePoints)
    {
        return Characterize(l, center, RieszProjector(l, center, radius, quadPoints)).Reading;
    }

    /// <summary>The reading off a Riesz projector P of L, with the basis V of range(P) it was taken in.</summary>
    private static (Reading Reading, ComplexMatrix V) Characterize(ComplexMatrix l, Complex center, ComplexMatrix p)
    {
        double algRaw = p.Trace().Real;
        int alg = Math.Max((int)Math.Round(algRaw), 1);

        var (projNorm, v) = NormAndRange(p, alg);
        var a = v.ConjugateTranspose() * l * v;           // the compression onto range(P)
        var eigA = a.Evd().EigenValues.ToArray();
        double dep = DepartureFromNormality(a);
        double aNorm = a.FrobeniusNorm();

        Complex lamBar = eigA.Length > 0
            ? new Complex(eigA.Average(e => e.Real), eigA.Average(e => e.Imaginary))
            : center;
        int geo = Nullity(a, lamBar);
        double mergeCos = EigenvectorMergeCosine(a);

        double relDep = dep / Math.Max(1.0, aNorm);
        EpKind kind = Classify(alg, geo, relDep, projNorm);

        return (new Reading(kind, projNorm, algRaw, alg, geo, dep, aNorm, eigA, mergeCos), v);
    }

    /// <summary>The verdict from the three measures. Mirrors the Python <c>classify</c>: the primary
    /// discriminators are geo-vs-alg and the RELATIVE departure (both basis-independent, neither an
    /// <c>eig</c> pairing); ‖P‖ is supplementary (informative only when eigenvalues OUTSIDE the contour
    /// have non-orthogonal eigenspaces — trivially 1 on a closed block — so it gates only the alg = 1
    /// near-EP case, never the defective/diabolic split).</summary>
    private static EpKind Classify(int alg, int geo, double relDep, double projNorm)
    {
        if (alg >= 2 && geo < alg && relDep > DepartureRelTolerance) return EpKind.Defective;
        if (alg >= 2 && geo == alg && relDep < DepartureRelTolerance) return EpKind.Diabolic;
        if (alg < 2 && projNorm > NearEpProjectorNorm) return EpKind.NearEp;
        // alg >= 2 but the two signals disagree (e.g. dep large yet geo = alg): non-normal but not a
        // clean Jordan on this contour — report NearEp (a felt non-orthogonality) rather than Normal.
        if (alg >= 2 && relDep > DepartureRelTolerance) return EpKind.NearEp;
        return EpKind.Normal;
    }

    /// <summary>The Theorem-A twin-scalar reading: the <see cref="Reading"/> verdict on the pencil
    /// L = <paramref name="dephase"/> + <paramref name="hop"/> at <paramref name="center"/>, PLUS the two
    /// separate restrictions of the pencil parts onto the coalescing generalized eigenspace V (the
    /// orthonormal range of the Riesz projector). A₂ = VᴴAV is the DEPHASE (D-half) restriction, (qC)₂ =
    /// Vᴴ(qC)V the HOP (H-half) restriction; a coalescence is "twin-scalar" iff BOTH are scalar multiples
    /// of I. Given the H-half (qC₂ scalar) and a coalescence (M₂ = A₂ + qC₂ has a double eigenvalue), the
    /// D-half follows since A₂ = M₂ − qC₂ is Hermitian with a repeated eigenvalue; so at real q a diabolic
    /// is automatically twin-scalar, and a nonzero <paramref name="DephaseScalarDeparture"/> at a diabolic
    /// can only occur at complex q (a coincidence not from free-fermion additivity).</summary>
    public readonly record struct PencilReading(
        Reading Character,
        Complex[] DephaseEigenvalues,
        Complex[] HopEigenvalues,
        double DephaseScalarDeparture,
        double HopScalarDeparture,
        double DephaseAntiHermiticity);

    /// <summary>Characterise the pencil L = dephase + hop at a coalescence and return the D-half / H-half
    /// scalar-departures on the coalescing 2-plane V = range(Riesz projector). See <see cref="PencilReading"/>.
    /// <paramref name="hop"/> is the FULL coherent part at the working q (i.e. already q·C).</summary>
    public static PencilReading CharacterizePencil(ComplexMatrix dephase, ComplexMatrix hop,
        Complex center, double radius, int quadPoints = DefaultQuadraturePoints)
    {
        var l = dephase + hop;
        var (reading, v) = Characterize(l, center, RieszProjector(l, center, radius, quadPoints));
        var vh = v.ConjugateTranspose();
        var aRes = vh * dephase * v;                       // A₂ = VᴴAV, the D-half restriction
        var hRes = vh * hop * v;                           // (qC)₂ = Vᴴ(qC)V, the H-half restriction
        double aFro = aRes.FrobeniusNorm();
        double antiH = aFro > 1e-300
            ? (aRes - aRes.ConjugateTranspose()).FrobeniusNorm() / aFro
            : 0.0;
        return new PencilReading(reading,
            aRes.Evd().EigenValues.ToArray(),
            hRes.Evd().EigenValues.ToArray(),
            ScalarDeparture(aRes),
            ScalarDeparture(hRes),
            antiH);
    }

    /// <summary>Relative departure of a square matrix from a scalar multiple of the identity:
    /// ‖M − (tr M / n)·I‖_F / ‖M‖_F (exactly 0 iff M = c·I). The twin-scalar diagnostic.</summary>
    public static double ScalarDeparture(ComplexMatrix m)
    {
        int n = m.RowCount;
        Complex mean = m.Trace() / n;
        var dev = m - Matrix<Complex>.Build.DenseIdentity(n).Multiply(mean);
        double fro = m.FrobeniusNorm();
        return fro < 1e-300 ? 0.0 : dev.FrobeniusNorm() / fro;
    }
}
