using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Diagnostics.Ptf;

/// <summary>Count the stationary modes of a Liouvillian: how many independent states the whole chain
/// can come to rest in.
///
/// <para>The uniform XY chain under Z-dephasing has N+1 of them, one even table for each
/// excitation number (F4). A start keeps its weight in each, and every site's purity ends at
/// ½(1 + (1 − 2⟨n⟩/N)²). A perturbation that conserves the excitation number (a bond changed but not cut, a
/// Z field) leaves all N+1, so the ends stay where they are. An X field leaves one and the XY+YX
/// perturbation two (the even and the odd numbers); every site's purity then ends at ½ from any
/// start, and where the start ended elsewhere no rescaling of time P_B(i, t) ≈ P_A(i, α_i·t) can
/// follow.</para>
///
/// <para><b>Frame independence</b>: a unitary frame change ρ → UρU† conjugates the Liouvillian
/// by the unitary U ⊗ U* on operator space, which preserves the spectrum; hence the stationary
/// count is the same in every frame. The pure XY+YX chain has a sublattice-X-flip frame that
/// restores U(1) while commuting with the Z-dephasers, and its bare count is the full N+1 with no
/// frame search. A count below N+1 rules out a hidden full manifold in any frame.</para>
///
/// <para><b>What the count does not say</b>: how large Σ_i ln α_i is. At N = 7, from ψ_1 and at
/// strength +0.1, the end bond and a Z field on the centre site both keep all eight, and the sums
/// are 0.05 and 0.24.</para>
///
/// <para><b>Sources</b>: <c>experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md</c>;
/// <c>simulations/ptf_final_canvas.py</c> (the ends and the sums) and
/// <c>simulations/ptf_carrier_seam_retrodiction.py</c> (the counts). A compute primitive of the
/// same standing as <see cref="SlowModeMixing"/>.</para></summary>
public static class StationaryManifold
{
    /// <summary>The baseline stationary tolerance. At N = 4, γ = 0.05 the gap is wide:
    /// stationary modes sit at |λ| ≲ 2·10⁻¹⁵, the next ones at |λ| ≳ 3·10⁻³.</summary>
    public const double DefaultTolerance = 1e-10;

    /// <summary>The measured stationary count beside N+1, the count of a connected chain that
    /// conserves the excitation number.</summary>
    public readonly record struct ManifoldReading(int StationaryCount, int FullManifold)
    {
        /// <summary>True iff all N+1 stationary modes are there, in whatever frame.</summary>
        public bool IsFull => StationaryCount == FullManifold;
    }

    /// <summary>Count the stationary modes of <paramref name="liouvillian"/>: the number of
    /// eigenvalues with |λ| &lt; <paramref name="tolerance"/>. Frame-independent (the spectrum
    /// is invariant under unitary frame changes).</summary>
    public static int Count(ComplexMatrix liouvillian, double tolerance = DefaultTolerance)
    {
        var evd = liouvillian.Evd();
        int count = 0;
        foreach (var lambda in evd.EigenValues)
            if (lambda.Magnitude < tolerance) count++;
        return count;
    }

    /// <summary>Read an N-site system: the stationary count of <paramref name="liouvillian"/>
    /// beside N+1 (F4).</summary>
    public static ManifoldReading Read(int n, ComplexMatrix liouvillian, double tolerance = DefaultTolerance) =>
        new(Count(liouvillian, tolerance), FullManifold: n + 1);
}
