using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.F87;

/// <summary>F87 trichotomy: every Pauli-pair (or k-body) Hamiltonian on a chain
/// under single-letter dephasing is exactly one of {truly, soft, hard}.
///
/// <list type="bullet">
///   <item><b>truly</b>: ‖M‖ = 0 (palindrome residual vanishes; F1 holds bit-exactly)</item>
///   <item><b>soft</b>: ‖M‖ &gt; 0 BUT the L spectrum still pairs each λ with −λ−2σ within tolerance</item>
///   <item><b>hard</b>: spectrum pairing also fails, full Π-symmetry-broken</item>
/// </list>
///
/// One Hamiltonian per class flown on Marrakesh 2026-04-26 (Δ(soft − truly) = −0.722 measured vs
/// −0.723 Trotter-n3 prediction); its soft XY+YX is the truly XX+YY with the middle qubit turned,
/// so the run tests the predictions, not the soft class. See
/// <see cref="Core.Confirmations.ConfirmationsRegistry"/> entry "palindrome_trichotomy".
///
/// Dissipator-resonance law (verified 2026-05-01): the F87-hardness of Klein-homogeneous pairs
/// lives in the Klein cell matching the dephase letter's Klein index: Z = (0, 1), X = (1, 0), Y = (1, 1).
/// SU(2)-rotation-equivalent.
///
/// The class and γ: M carries no γ, and the spectrum pairs iff dim ker L = dim ker(L + 2σ) (F158), two
/// kernels fixed by H and the dephasing letter alone, so the class of a Hamiltonian is one at every γ &gt; 0.
/// The methods here read it off computed eigenvalues at the chain's single operating γ
/// (<see cref="ChainSystem.GammaZero"/>, uniform across sites), and that reading can miss it, its tolerances
/// being absolute numbers. The break of a hard pair shrinks with γ and with H and falls under them (XY + YZ at
/// N = 3 reads Soft at J = 1, γ = 10⁻⁷ and at J = 10⁻⁴, γ = 0.05). The computed eigenvalues of a soft one
/// scatter past them where L is not diagonalizable (YYZ + ZXX at N = 4, γ = J) and where H is large (XY + YX at
/// N = 3, J = 10⁹). <see cref="PalindromeSoftCertifier.ComplementConnectionAtN"/> reads the two kernels exactly.
///
/// See docs/ANALYTICAL_FORMULAS.md F87 entry for the structural derivation.
/// </summary>
public static class PauliPairTrichotomy
{
    public static TrichotomyClass Classify(ChainSystem chain, IReadOnlyList<PauliPairBondTerm> terms,
        double opTolerance = 1e-10, double spectrumTolerance = 1e-6,
        PauliLetter dephaseLetter = PauliLetter.Z)
    {
        if (terms.Count == 0) return TrichotomyClass.Truly;

        var H = PauliHamiltonian.Bilinear(chain.N, chain.Bonds, terms.ToBilinearSpec(chain.J)).ToMatrix();
        var gammaList = Enumerable.Repeat(chain.GammaZero, chain.N).ToArray();
        var L = PauliDephasingDissipator.Build(H, gammaList, dephaseLetter);
        double sigma = chain.SigmaGamma;

        var M = PalindromeResidual.Build(L, chain.N, sigma, dephaseLetter);
        double opNorm = M.FrobeniusNorm();
        if (opNorm < opTolerance) return TrichotomyClass.Truly;

        var evd = L.Evd();
        var evals = evd.EigenValues.ToArray();
        if (SpectrumPairs(evals, sigma, spectrumTolerance))
            return TrichotomyClass.Soft;
        return TrichotomyClass.Hard;
    }

    /// <summary>k-body template overload: accepts a list
    /// of <see cref="PauliTerm"/> templates (each with Letters of length k ≤ N and a
    /// coefficient) and classifies the resulting chain Hamiltonian using the
    /// sliding-window k-body builder (<see cref="PauliKBodyChainExtensions.ChainKBody"/>).
    /// Parallels Python framework's <c>classify_pauli_pair</c> k-body dispatch path.
    ///
    /// <para>Templates of different lengths may stand in one call; each slides over every
    /// window of its own length. The coefficients are the templates' own and
    /// <see cref="ChainSystem.J"/> is not read, so with k=2 templates of coefficient 1 it is the
    /// <see cref="PauliPairBondTerm"/> overload on the chain at J = 1.</para>
    ///
    /// <para>Pipeline identical to the k=2 overload: build H via ChainKBody,
    /// build L via dephasing dissipator, build M via palindrome residual, then
    /// truly-test (‖M‖_F &lt; opTolerance) followed by soft/hard test
    /// (greedy multiset eigenvalue pairing; see <see cref="SpectrumPairs"/> for how this
    /// differs from the Python twin's exact bottleneck, and why the verdict is safe).</para>
    ///
    /// <para>Evaluated at the chain's single operating γ, with absolute tolerances, as the class summary
    /// says.</para></summary>
    public static TrichotomyClass Classify(ChainSystem chain, IReadOnlyList<PauliTerm> termTemplates,
        double opTolerance = 1e-10, double spectrumTolerance = 1e-6,
        PauliLetter dephaseLetter = PauliLetter.Z)
    {
        if (termTemplates.Count == 0) return TrichotomyClass.Truly;

        var H = termTemplates.ChainKBody(chain.N);
        var gammaList = Enumerable.Repeat(chain.GammaZero, chain.N).ToArray();
        var L = PauliDephasingDissipator.Build(H, gammaList, dephaseLetter);
        double sigma = chain.SigmaGamma;

        var M = PalindromeResidual.Build(L, chain.N, sigma, dephaseLetter);
        double opNorm = M.FrobeniusNorm();
        if (opNorm < opTolerance) return TrichotomyClass.Truly;

        var evd = L.Evd();
        var evals = evd.EigenValues.ToArray();
        if (SpectrumPairs(evals, sigma, spectrumTolerance))
            return TrichotomyClass.Soft;
        return TrichotomyClass.Hard;
    }

    /// <summary>Greedy pairing: for each unused λ, find the closest unused λ' to the target
    /// −λ−2σ. A self-pair (λ ≈ −σ, fixed point of the involution) consumes only λ.
    /// Returns true if every pairing distance is within <paramref name="tolerance"/>.
    ///
    /// <para>This answers a strictly harder question than the palindrome asks. Multiset
    /// invariance under λ ↦ −λ−2σ needs only a permutation, while this pass forces an
    /// involution (it pairs i and j off together), and greedy is not optimal for a
    /// bottleneck objective anyway. Both effects can only INFLATE the reported error, so
    /// on given eigenvalues the pass is conservative: what it pairs, the exact bottleneck pairs too.
    /// The Python twin computes the exact bottleneck (binary search + bipartite matching,
    /// <c>spectrum_pairing_error</c>); the two therefore compare against different
    /// internal errors (0.3 exact against 0.4 greedy for IIZ+IZI at N=4, though only
    /// the verdict leaves this method) but no divergent verdict has been observed over
    /// the full two-letter enumeration at N=2,3 or the 3-letter sweeps at N=3,4, because
    /// the gap opens only where the exact error already sits far above the tolerance.</para></summary>
    private static bool SpectrumPairs(Complex[] evals, double sigma, double tolerance)
    {
        var used = new bool[evals.Length];
        double maxErr = 0;
        for (int i = 0; i < evals.Length; i++)
        {
            if (used[i]) continue;
            Complex target = -evals[i] - 2 * sigma;
            int bestJ = -1;
            double bestDist = double.PositiveInfinity;
            for (int j = 0; j < evals.Length; j++)
            {
                if (used[j]) continue;
                double dist = (evals[j] - target).Magnitude;
                if (dist < bestDist) { bestDist = dist; bestJ = j; }
            }
            if (bestJ < 0) return false;
            used[i] = true;
            if (bestJ != i) used[bestJ] = true;
            if (bestDist > maxErr) maxErr = bestDist;
        }
        return maxErr < tolerance;
    }
}
