using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Decomposition.Views;

/// <summary>F86 4-mode L_eff(Q) snapshot at one Q. Computes the matrix L_eff = D_eff +
/// (Q·γ₀)·M_h_total_eff and its 4×4 eigendecomposition lazily, exposing eigenvalues +
/// eigenvectors as inspectable children.
///
/// <para>This is one slice of a Q-sweep — the "rod" axis whose union over Q forms the
/// 3D / 4D structure that the Object Manager exports.</para>
///
/// <para>F86 Statement 1 is about the 2×2 of the top pair, whose two levels coalesce at
/// <c>Q_EP = 2/g_eff</c>. With the probe's two modes beside them the meeting point leaves the real
/// axis, narrowly: Q = 0.7373 + 0.0014i, 0.7195 − 0.0003i, 0.7087 − 0.0006i, 0.7062 + 0.0002i at
/// N = 5..8. On the axis no two of the four levels meet at any Q &gt; 0; the two near −4γ₀ come within
/// 0.26, 0.12, 0.16 and 0.08 γ₀ of each other there and part again
/// (<c>simulations/f86_two_rates_are_not_two_levels_gate.py</c>).</para>
/// </summary>
public sealed class LEffSpectralAtQ : IInspectable
{
    public double Q { get; }
    public double J { get; }
    public BlockMatrixIn4Mode LEffView { get; }

    private readonly Lazy<Evd<Complex>> _evd;
    private readonly Lazy<double> _maxImaginaryPart;

    public ComplexVector Eigenvalues => _evd.Value.EigenValues;
    /// <summary>The right eigenvectors as columns of length 1.</summary>
    public ComplexMatrix Eigenvectors => _evd.Value.UnitEigenVectors();

    /// <summary>Largest |Im(λ)| among the four eigenvalues. Over Q it grows from the start (the
    /// Hamiltonian part oscillates on its own), its slope changing where a pair leaves the real axis; it
    /// does not spike at an exceptional point and locates none (see <see cref="LEffSweepView"/>).</summary>
    public double MaxImaginaryPart => _maxImaginaryPart.Value;

    public LEffSpectralAtQ(double q, double gammaZero, ComplexMatrix lEff)
    {
        if (lEff.RowCount != 4 || lEff.ColumnCount != 4)
            throw new ArgumentException($"LEffSpectralAtQ expects 4×4 L_eff; got {lEff.RowCount}×{lEff.ColumnCount}.");
        Q = q;
        J = q * gammaZero;
        LEffView = new BlockMatrixIn4Mode($"L_eff(Q={q:F4})", lEff);

        _evd = new Lazy<Evd<Complex>>(() => lEff.Evd());
        _maxImaginaryPart = new Lazy<double>(() =>
        {
            double m = 0;
            foreach (var z in Eigenvalues)
                if (Math.Abs(z.Imaginary) > m) m = Math.Abs(z.Imaginary);
            return m;
        });
    }

    public string DisplayName => $"L_eff @ Q={Q:F4} (J={J:F4})";
    public string Summary => $"‖L‖_F = {LEffView.Frobenius:F4}, max |Im(λ)| = {MaxImaginaryPart:E2}";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return LEffView;
            yield return new InspectableNode("eigenvalues",
                summary: $"max |Im| = {MaxImaginaryPart:E2}",
                payload: new InspectablePayload.Vector("eigenvalues", Eigenvalues, FourModeNames.All));
            yield return new InspectableNode("eigenvectors (columns = right eigvecs, length 1)",
                summary: $"4×4 in {string.Join(",", FourModeNames.All)} basis",
                payload: new InspectablePayload.MatrixView("eigenvectors", Eigenvectors,
                    FourModeNames.All, FourModeNames.All));
            yield return InspectableNode.RealScalar("max |Im(λ)|", MaxImaginaryPart, "E3");
            yield return InspectableNode.RealScalar("Q", Q, "F4");
            yield return InspectableNode.RealScalar("J = Q·γ₀", J, "F4");
        }
    }

    public InspectablePayload Payload => LEffView.Payload;
}
