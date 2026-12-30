using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;

namespace RCPsiSquared.Core.Numerics;

/// <summary>Eigenvectors at length 1.
///
/// <para>MathNet's <c>Evd()</c> of a complex matrix that is not Hermitian leaves the eigenvectors at
/// whatever length its solver ends with: on the c = 2 coherence blocks the columns are 1.7 to 4.9 long.
/// A reading in which every vector stands beside its dual does not notice (R·f(Λ)·R⁻¹,
/// (R⁻¹·M·R)_ii). A reading in which it does not, |(R⁻¹·v)_i|², |⟨v|r_i⟩|² or ‖R⁻¹·M·R‖_F, is a number
/// only once the length is fixed, and takes the vectors from here. Among levels that coincide the solver
/// still chooses the basis, and such a reading depends on that choice.</para></summary>
public static class EvdExtensions
{
    /// <summary>The right eigenvectors as columns, each divided by its length. Order and phases stay
    /// the solver's.</summary>
    public static Matrix<Complex> UnitEigenVectors(this Evd<Complex> evd) =>
        evd.EigenVectors.NormalizeColumns(2.0);
}
