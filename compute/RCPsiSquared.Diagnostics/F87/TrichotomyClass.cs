using RCPsiSquared.Core.Pauli;

namespace RCPsiSquared.Diagnostics.F87;

/// <summary>The spectral 3-way classification produced by <see cref="PauliPairTrichotomy.Classify"/>:
/// truly (‖M‖ = 0), soft (M ≠ 0 but spectrum still pairs), hard (no pairing).
///
/// <para>The 3-way spectral cut and the algebraic 4-way <see cref="Pi2Class"/> are different cuts
/// of the same Hamiltonian. <see cref="Pi2ClassExtensions.PredictedTrichotomy"/> guesses the first
/// from the second without an L-build and is often wrong.</para>
/// </summary>
public enum TrichotomyClass
{
    Truly,
    Soft,
    /// <summary>No pairing. Hard at one γ is hard at every γ &gt; 0, for every Hamiltonian: the spectrum pairs
    /// iff dim ker L = dim ker(L + 2σ) (F158), and neither kernel carries γ. For a windowed diagonal-cell pair
    /// the moments show it too (<see cref="WindowedConverseAllGammaClaim"/>, Pascal-Gram positivity F117).</summary>
    Hard,
}

public static class Pi2ClassExtensions
{
    /// <summary>A guess of the spectral 3-way <see cref="TrichotomyClass"/> from the algebraic 4-way
    /// <see cref="Pi2Class"/>. Truly is always right, and so are the canonical witnesses (XX+YY → Truly,
    /// XY+YX → Soft, YZ+ZY → Soft, XX+XY → Hard). Of the 36 pairs of two-letter words at N = 3 under
    /// Z-dephasing it is wrong for 14: ten soft ones it calls hard (XX+XZ among them), four hard ones it
    /// calls soft (XY+XZ among them). For the class itself invoke
    /// <see cref="PauliPairTrichotomy.Classify"/> against the actual L spectrum.</summary>
    public static TrichotomyClass PredictedTrichotomy(this Pi2Class pi2) => pi2 switch
    {
        Pi2Class.Truly => TrichotomyClass.Truly,
        Pi2Class.Pi2OddPure => TrichotomyClass.Soft,
        Pi2Class.Pi2EvenNonTruly => TrichotomyClass.Soft,
        Pi2Class.Mixed => TrichotomyClass.Hard,
        _ => throw new ArgumentOutOfRangeException(nameof(pi2)),
    };
}
