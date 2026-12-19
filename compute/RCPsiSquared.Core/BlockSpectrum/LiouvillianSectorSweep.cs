using System.Collections.Concurrent;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.SymmetryFamily;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.BlockSpectrum;

/// <summary>Per-(p_c, p_r) sector dense Evd of the chain XY + Z-dephasing Liouvillian,
/// capped at a user-supplied <c>sectorDimCap</c>. Composes
/// <see cref="JointPopcountSectorBuilder"/> (sector enumeration) +
/// <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/> (per-sector L construction in the
/// computational basis) + <see cref="XGlobalChargeConjugationPairing"/> (X⊗N pairing to
/// halve eigendecomposition work, exact for the XY chain this sweep builds, which commutes
/// with X⊗N) + dense eigenvalues-only zgeev (<see cref="LiouvillianBlockSpectrum.EigenvaluesOnly"/>), as
/// <see cref="LiouvillianBlockSpectrum.ComputeSpectrumPerBlock"/> does with
/// <see cref="LiouvillianBlockSpectrum.SectorPairing.XNCopy"/>, but skips any sector
/// whose dimension exceeds <see cref="SectorDimCap"/>.
///
/// <para>Use case: at N where the largest joint-popcount sector no longer fits dense
/// LAPACK on commodity hardware (N≥9 max sector at half-filling), this primitive yields
/// the union of all sector spectra that DO fit. Combined with the F1 palindrome witness
/// (every λ should pair with −λ − 2Σγ inside the collected set), this gives an honest
/// partial-but-substantial spectrum plus an analytical-symmetry verification on the
/// portion we can compute.</para>
///
/// <para>At small N where the cap covers every sector (<c>sectorDimCap ≥ C(N, ⌊N/2⌋)²</c>),
/// the collected eigenvalue set is the full 4^N spectrum (checked at N=3, 4 against
/// <see cref="Lindblad.PauliDephasingDissipator.BuildZ"/> + direct Evd, nearest neighbour
/// within 1e-9).</para>
///
/// <para><b>F1 witness expectation — what the Brecher mechanism implies.</b> The witness
/// is expected to land at machine precision (~1e-13 at N=10, γ=0.05) for this primitive's
/// chain XY + Z-dephasing setup: the F-trichotomy classifies XY as "truly", and Z-dephasing
/// is the F1-preserving dephasing axis, so there is no Brecher in play. Conditions that
/// DO break F1 ("Brecher" mechanisms; the first two are enumerated in
/// <see cref="F1.F1OpenQuestions"/> and the first is witnessed at small N by
/// <c>PalindromeResidualTests.F1_Palindrome_BreaksFor_T1Dissipator</c>):</para>
/// <list type="bullet">
///   <item><b>T1 amplitude damping</b> (Lindblad operator σ⁻ = (X + iY)/2 carries a Y
///         component, bit_b = 1) — F1 residual jumps from FP-noise to <c>O(γ_T1)</c>.</item>
///   <item><b>Depolarising noise</b>: F1 breaks; the far-end rate shortfall is at least
///         (2/3)Σγ for every H and equals it exactly when ad_H has an eigenvector among the
///         operators traceless on every site (F5 in docs/ANALYTICAL_FORMULAS.md).</item>
///   <item><b>A Hamiltonian no unitary X⊗N·D, D diagonal, commutes with</b>, such as one carrying any
///         nonzero Z field: with every site dephased at a positive rate its spectrum is not
///         palindromic (Theorem 2 of <c>docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md</c>).
///         An X field alone stays truly, and a Y field alone keeps the palindrome, carried by
///         Y⊗N.</item>
/// </list>
/// <para>A residual visibly above ~<c>10⁻¹⁰ · N · max(γ_l)</c> in this primitive's witness
/// therefore indicates either an arithmetic bug in the per-block eig path or an unintended
/// Brecher-introducing change to the L source (e.g. swapping in T1 instead of Z-dephasing).</para>
///
/// <para><b>Tier outcome: <see cref="Tier.Tier1Derived"/>.</b> Pure composition of Tier1
/// primitives (<see cref="JointPopcountSectorBuilder"/>, <see cref="PerBlockLiouvillianBuilder"/>,
/// <see cref="XGlobalChargeConjugationPairing"/>, dense LAPACK Evd) plus an arithmetic F1
/// palindrome residual witness.</para>
///
/// <para>Anchor: <see cref="LiouvillianBlockSpectrum"/> (parent full-coverage Claim);
/// <see cref="F1.F1PalindromeIdentity"/> (the palindrome whose residual is witnessed);
/// <see cref="F1.F1OpenQuestions"/> (enumerated F1-break mechanisms);
/// <c>docs/proofs/MIRROR_SYMMETRY_PROOF.md</c>.</para>
/// </summary>
public sealed class LiouvillianSectorSweep : Claim
{
    public int N { get; }

    /// <summary>Per-bond coupling profile (length N − 1) used for the chain XY Hamiltonian
    /// <c>H = Σ_b (J_b/2)·(X_b X_{b+1} + Y_b Y_{b+1})</c>. For uniform J = c, this is just
    /// <c>[c, c, ..., c]</c>; access via the scalar property <see cref="J"/> when the profile
    /// is uniform (else throws; non-uniform profiles must inspect <see cref="BondJ"/>).</summary>
    public IReadOnlyList<double> BondJ { get; }

    /// <summary>Uniform-J convenience accessor: returns <c>BondJ[0]</c> after asserting the
    /// profile is constant (within tolerance <c>1e-12 · max(|BondJ[0]|, 1.0)</c>). For
    /// non-uniform J profiles inspect <see cref="BondJ"/> directly; this property throws an
    /// <see cref="InvalidOperationException"/> to surface the assumption violation. Also
    /// throws when <see cref="BondJ"/> is empty (N=1: there is no bond from which to read a
    /// scalar coupling).</summary>
    public double J
    {
        get
        {
            if (BondJ.Count == 0)
                throw new InvalidOperationException(
                    "J accessor is undefined for N=1 (no bonds; BondJ is empty). " +
                    "The scalar overload's J argument is irrelevant in this case; inspect " +
                    "BondJ directly to confirm length 0.");
            const double UniformityTol = 1e-12;
            double j0 = BondJ[0];
            double absScale = Math.Max(Math.Abs(j0), 1.0);
            for (int b = 1; b < BondJ.Count; b++)
                if (Math.Abs(BondJ[b] - j0) > UniformityTol * absScale)
                    throw new InvalidOperationException(
                        $"J accessor is undefined for non-uniform bondJ profile " +
                        $"(J[0]={j0}, J[{b}]={BondJ[b]}, |Δ|={Math.Abs(BondJ[b] - j0):G3} > " +
                        $"{UniformityTol:G3} · max(|J[0]|, 1) = {UniformityTol * absScale:G3}); " +
                        "use BondJ property to inspect the per-bond profile.");
            return j0;
        }
    }

    public IReadOnlyList<double> GammaPerSite { get; }
    public int SectorDimCap { get; }

    /// <summary>Theoretical full Liouville-space dimension <c>4^N</c>; the long type
    /// guards against the int32 overflow at N=16.</summary>
    public long FullDim { get; }

    public IReadOnlyList<SweepSector> Included { get; }
    public IReadOnlyList<SweepSector> Skipped { get; }
    public Complex[] CollectedEigenvalues { get; }
    public double CoverageFraction => (double)CollectedEigenvalues.LongLength / FullDim;

    /// <summary>Max over collected λ of min distance to its F1 mirror −λ − 2Σγ in the
    /// collected set. At full coverage under uniform γ this is at FP-noise level
    /// (1e-10..1e-13 typically); a substantially larger value either signals F1 violation
    /// (impossible — F1 is Tier1Derived) or that the collected set is not closed under
    /// the F1 involution (some partner sectors were skipped).</summary>
    public double F1PalindromeResidualMax { get; }

    /// <summary>Sector sweep with uniform J. Convenience wrapper that forwards to the
    /// per-bond overload with <c>bondJ = [J, J, ..., J]</c> of length N − 1. Existing callers
    /// continue to compile unchanged; pass an explicit <c>bondJ</c> list to access non-uniform
    /// per-bond couplings (e.g., F100 palindromic-J profiles).</summary>
    public static LiouvillianSectorSweep Build(int N, IReadOnlyList<double> gammaPerSite,
        int sectorDimCap, double J = 1.0)
    {
        if (N < 1) throw new ArgumentOutOfRangeException(nameof(N), N, "N must be ≥ 1.");
        var bondJ = new double[N - 1];
        for (int b = 0; b < bondJ.Length; b++) bondJ[b] = J;
        return Build(N, gammaPerSite, sectorDimCap, bondJ);
    }

    /// <summary>Sector sweep with per-bond J profile. The underlying chain-XY Hamiltonian is
    /// <c>H = Σ_b (J_b/2)·(X_b X_{b+1} + Y_b Y_{b+1})</c>; <paramref name="bondJ"/> must have
    /// length N − 1. Use this overload for F100-territory experiments (palindromic J profiles,
    /// etc.); uniform-J callers can use the scalar overload
    /// <see cref="Build(int, IReadOnlyList{double}, int, double)"/>.</summary>
    public static LiouvillianSectorSweep Build(int N, IReadOnlyList<double> gammaPerSite,
        int sectorDimCap, IReadOnlyList<double> bondJ)
    {
        if (N < 1) throw new ArgumentOutOfRangeException(nameof(N), N, "N must be ≥ 1.");
        if (gammaPerSite is null) throw new ArgumentNullException(nameof(gammaPerSite));
        if (gammaPerSite.Count != N)
            throw new ArgumentException(
                $"gammaPerSite length {gammaPerSite.Count} != N {N}", nameof(gammaPerSite));
        if (sectorDimCap < 1)
            throw new ArgumentOutOfRangeException(nameof(sectorDimCap), sectorDimCap, "sectorDimCap must be ≥ 1.");
        if (bondJ is null) throw new ArgumentNullException(nameof(bondJ));
        if (bondJ.Count != N - 1)
            throw new ArgumentException(
                $"bondJ length {bondJ.Count} != N - 1 = {N - 1}", nameof(bondJ));

        var H = PauliHamiltonian.XYChain(N, bondJ).ToMatrix();
        var decomp = JointPopcountSectorBuilder.Build(N);
        int sectorCount = decomp.SectorRanges.Count;

        var included = new List<SweepSector>();
        var skipped = new List<SweepSector>();
        for (int i = 0; i < sectorCount; i++)
        {
            var sec = decomp.SectorRanges[i];
            var sweepSec = new SweepSector(sec.PCol, sec.PRow, sec.Size);
            if (sec.Size <= sectorDimCap) included.Add(sweepSec);
            else skipped.Add(sweepSec);
        }

        Complex[] collectedArr;
        if (skipped.Count == 0)
        {
            // Full-coverage path: delegate to the parent primitive with the X⊗N copy alone, so
            // that every sector and its Π-image are solved separately and the F1 witness below
            // compares two eigensolves (the Π-orbit pairing would make it hold by construction in
            // every sector but the Π-fixed (N/2, N/2)).
            collectedArr = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(
                H, gammaPerSite, N, LiouvillianBlockSpectrum.SectorPairing.XNCopy);
        }
        else
        {
            // Capped path: enumerate primaries that fit, solve each, collect via X⊗N follower
            // copies for sectors that also fit. Sectors above the cap are dropped entirely.
            var perm = decomp.Permutation;
            var (primarySectorIndices, followerToPrimary) =
                XGlobalChargeConjugationPairing.PartitionByXNPairing(
                    N, decomp.SectorRanges, s => (s.PCol, s.PRow), s => s.Size);

            var includedPrimaries = new List<int>();
            foreach (var pIdx in primarySectorIndices)
                if (decomp.SectorRanges[pIdx].Size <= sectorDimCap)
                    includedPrimaries.Add(pIdx);

            var primaryEigs = new ConcurrentDictionary<int, Complex[]>();
            int outerDop = BlockSolveParallelism.Outer;
            var po = new ParallelOptions { MaxDegreeOfParallelism = outerDop };
            using var solveThreads = BlockSolveParallelism.LeaseSolveThreads(outerDop);
            Parallel.ForEach(includedPrimaries, po, sIdx =>
            {
                var sector = decomp.SectorRanges[sIdx];
                int size = sector.Size;
                if (size == 0) { primaryEigs[sIdx] = Array.Empty<Complex>(); return; }
                var flatIndices = new int[size];
                for (int k = 0; k < size; k++) flatIndices[k] = perm[sector.Offset + k];
                var block = PerBlockLiouvillianBuilder.BuildBlockZ(H, gammaPerSite, flatIndices);
                var blockEigs = LiouvillianBlockSpectrum.EigenvaluesOnly(block);
                var arr = new Complex[size];
                for (int i = 0; i < size; i++) arr[i] = blockEigs[i];
                primaryEigs[sIdx] = arr;
            });

            var collected = new List<Complex>(capacity: included.Sum(s => s.Dim));
            for (int sIdx = 0; sIdx < sectorCount; sIdx++)
            {
                var sec = decomp.SectorRanges[sIdx];
                if (sec.Size > sectorDimCap) continue;
                int sourceIdx = primaryEigs.ContainsKey(sIdx) ? sIdx : followerToPrimary[sIdx];
                if (!primaryEigs.TryGetValue(sourceIdx, out var eigs)) continue;
                collected.AddRange(eigs);
            }
            collectedArr = collected.ToArray();
        }

        double sumGamma = gammaPerSite.Sum();
        double palindromeRes = ComputeF1PalindromeResidual(collectedArr, sumGamma);

        return new LiouvillianSectorSweep(N, bondJ.ToArray(), gammaPerSite.ToArray(), sectorDimCap,
            FullDimOf(N), included, skipped, collectedArr, palindromeRes);
    }

    private static long FullDimOf(int N) => 1L << (2 * N);

    /// <summary>F1 palindrome residual via greedy nearest-neighbour matching: for each λ in
    /// the collected set, find its F1 mirror <c>−λ − 2Σγ</c>'s closest match in the set (not
    /// yet taken by an earlier match). Returns the max distance across all matches. Highly
    /// degenerate Liouvillian spectra can fool a sort-and-zip scan; greedy matching with a
    /// taken-mask is bit-robust at the cost of O(K²) — acceptable for K ≤ a few thousand,
    /// slow at K = 70 k (N=10 with partial coverage). For larger K, this routine remains
    /// correct but becomes the wall-time bottleneck.</summary>
    private static double ComputeF1PalindromeResidual(Complex[] eigs, double sumGamma)
    {
        int K = eigs.Length;
        if (K == 0) return 0.0;
        var taken = new bool[K];
        double maxResidual = 0.0;
        for (int i = 0; i < K; i++)
        {
            var mirror = new Complex(-eigs[i].Real - 2 * sumGamma, -eigs[i].Imaginary);
            int bestJ = -1;
            double bestDist = double.MaxValue;
            for (int j = 0; j < K; j++)
            {
                if (taken[j]) continue;
                double d = (eigs[j] - mirror).Magnitude;
                if (d < bestDist) { bestDist = d; bestJ = j; }
            }
            if (bestJ >= 0) taken[bestJ] = true;
            if (bestDist > maxResidual) maxResidual = bestDist;
        }
        return maxResidual;
    }

    private LiouvillianSectorSweep(int n, double[] bondJ, double[] gammaPerSite, int sectorDimCap,
        long fullDim,
        IReadOnlyList<SweepSector> included, IReadOnlyList<SweepSector> skipped,
        Complex[] collectedEigenvalues, double f1PalindromeResidualMax)
        : base($"Sector sweep at N={n}, dimCap={sectorDimCap}: {included.Count} sectors included " +
               $"({collectedEigenvalues.LongLength}/{fullDim} eigenvalues, " +
               $"coverage {(double)collectedEigenvalues.LongLength / fullDim:P2}); " +
               $"F1 palindrome residual = {f1PalindromeResidualMax:G3}.",
               Tier.Tier1Derived,
               "compute/RCPsiSquared.Core/BlockSpectrum/LiouvillianBlockSpectrum.cs (parent full-coverage Claim) + " +
               "compute/RCPsiSquared.Core/BlockSpectrum/JointPopcountSectorBuilder.cs (sector enumeration) + " +
               "compute/RCPsiSquared.Core/BlockSpectrum/PerBlockLiouvillianBuilder.cs (computational-basis L block) + " +
               "compute/RCPsiSquared.Core/SymmetryFamily/XGlobalChargeConjugationPairing.cs (X⊗N halving) + " +
               "compute/RCPsiSquared.Core/F1/F1PalindromeIdentity.cs (witnessed palindrome).")
    {
        N = n;
        BondJ = bondJ;
        GammaPerSite = gammaPerSite;
        SectorDimCap = sectorDimCap;
        FullDim = fullDim;
        Included = included;
        Skipped = skipped;
        CollectedEigenvalues = collectedEigenvalues;
        F1PalindromeResidualMax = f1PalindromeResidualMax;
    }

    public override string DisplayName =>
        $"Sector sweep (N={N}, dimCap={SectorDimCap}): {Included.Count} sectors, " +
        $"{CollectedEigenvalues.LongLength:N0}/{FullDim:N0} eigenvalues";

    public override string Summary =>
        $"coverage={CoverageFraction:P2}, F1 residual={F1PalindromeResidualMax:G3} ({Tier.Label()})";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return InspectableNode.RealScalar("N", N);
            // For uniform J profiles surface the scalar value; for non-uniform list the bonds.
            // Tolerance matches the J accessor (1e-12 · max(|J[0]|, 1.0)) so display and getter
            // agree on what "uniform" means.
            bool jUniform = BondJ.Count > 0;
            if (jUniform)
            {
                const double UniformityTol = 1e-12;
                double j0 = BondJ[0];
                double absScale = Math.Max(Math.Abs(j0), 1.0);
                for (int b = 1; b < BondJ.Count; b++)
                    if (Math.Abs(BondJ[b] - j0) > UniformityTol * absScale) { jUniform = false; break; }
            }
            if (jUniform)
                yield return InspectableNode.RealScalar("J (uniform)", BondJ[0], "G4");
            else
                yield return new InspectableNode("bondJ (non-uniform)",
                    summary: string.Join(", ", BondJ.Select(j => j.ToString("G4"))));
            yield return InspectableNode.RealScalar("sectorDimCap", SectorDimCap);
            yield return InspectableNode.RealScalar("included sectors", Included.Count);
            yield return InspectableNode.RealScalar("skipped sectors", Skipped.Count);
            yield return InspectableNode.RealScalar("collected eigenvalues", CollectedEigenvalues.LongLength);
            yield return InspectableNode.RealScalar("full dimension 4^N", FullDim);
            yield return InspectableNode.RealScalar("coverage fraction", CoverageFraction, "P3");
            yield return InspectableNode.RealScalar("F1 palindrome residual max", F1PalindromeResidualMax, "G3");
        }
    }
}

/// <summary>One (p_c, p_r) sector descriptor for <see cref="LiouvillianSectorSweep"/>:
/// the joint-popcount labels plus the sector's eigendecomposition dimension
/// <c>C(N, p_c) · C(N, p_r)</c>.</summary>
public sealed record SweepSector(int PCol, int PRow, int Dim);
