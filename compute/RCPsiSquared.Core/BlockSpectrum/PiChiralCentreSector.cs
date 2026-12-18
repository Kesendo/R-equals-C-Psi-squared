using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.Numerics;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.BlockSpectrum;

/// <summary>The Π-fixed sector (N/2, N/2) at even N, solved through the chiral split that Π
/// itself gives inside it.
///
/// <para><see cref="LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(ComplexMatrix, IReadOnlyList{double}, int)"/>
/// solves one joint-popcount sector per orbit of Π, (p_c, p_r) ↦ (N − p_r, p_c), and derives the
/// other three. At even N the centre (N/2, N/2) is Π's fixed sector, so the orbit pairing has
/// nothing to derive it from and it is solved on its own: C(N, N/2)² rows, the largest block of
/// the whole spectrum (4 900 at N = 8, 63 504 at N = 10). This class uses Π inside that sector.</para>
///
/// <para><b>Π on the centre.</b> Π_Z(ρ) = ρᵀ·X^⊗N (<see cref="Symmetry.PiOperator"/>,
/// docs/proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md), so on the matrix units Π|r⟩⟨c| = |c⟩⟨r̄| with
/// r̄ the bitwise complement: a permutation, no phases. It maps the centre to itself, it has no
/// fixed point there (c = r and r = r̄ cannot both hold) and Π² |r⟩⟨c| = |r̄⟩⟨c̄| fixes nothing
/// either, so every orbit has exactly four members and the eigenspaces E_ω of Π, ω ∈ {1, i, −1, −i},
/// each have dimension m = C(N, N/2)²/4. When H is real and commutes with X^⊗N, Π anticommutes
/// with L_c = L + Σγ·I: transposing turns the commutator with a real symmetric H into minus
/// itself, X^⊗N commutes with H, and X^⊗N anticommutes with every Z jump, which carries the
/// dissipator D to −D − 2Σγ. So L_c maps E_ω into E_{−ω}, and on E_ω ⊕ E_{−ω}
/// L_c = [[0, A], [B, 0]] with det(λ − L_c) = det(λ² − A·B), the two blocks having equal
/// dimension. The spectrum of L on the centre is therefore {−Σγ ± √μ : μ ∈ spec(A·B)} over the two
/// pairs ω = 1 and ω = i: two m × m eigenproblems in place of one 4m × 4m.</para>
///
/// <para><b>Building A and B without the block.</b> With v_ω(O) = ½·Σ_t ω^(−t)·e_{Π^t k} for
/// the orbit O of its representative k, and using Π^(−t)·L_c·Π^t = (−1)^t·L_c, the entries are
/// A[O, O′] = Σ_s (−ω)^(−s)·L_c[k, Π^s k′] and B[O, O′] = Σ_s ω^(−s)·L_c[k, Π^s k′]: only the rows
/// of the representatives are read, each from H and the rates directly, and the 4m × 4m block is
/// never formed.</para>
///
/// <para><b>Cost.</b> Two dense m × m eigensolves and two m × m products instead of one dense
/// eigensolve of size 4m: eigensolve flops about a thirty-second, and each matrix a sixteenth of the
/// direct block; A, B and A·B are alive together, so the peak is about three sixteenths (some 12 GB
/// against 64 GB at N = 10). At N = 8 (m = 1 225) one run of
/// <c>PiChiralCentreSectorTests.SLOW_N8_ChiralRouteAgainstDirectCentre_TimedAndEqual</c> was about
/// thirty times faster than the direct centre eigensolve, the ratio the flop count gives. At N = 10,
/// m = 15 876 is past MathNet's marshalling ceiling, so the product goes through
/// <see cref="MklDirect.MultiplySquareRaw"/> (OpenBLAS zgemm) and its eigensolve through
/// <see cref="MklDirect.EigenvaluesOnlyRaw"/> (MklDirect's zgeev chain), both on managed arrays. That
/// branch is tested only at small N, forced; at m = 15 876 it has not been run.</para>
///
/// <para><b>Precision near the centre.</b> The route squares. An eigenvalue at distance δ from the
/// centre −Σγ comes from μ = δ²; an absolute error η in μ becomes about η/(2δ) in the eigenvalue
/// when δ ≫ √η, and an eigenvalue exactly at −Σγ returns as a pair ±O(√η). Here η is of order
/// ε·‖A‖·‖B‖ times the condition number of μ in the non-normal product A·B. On the uniform XY chain
/// at N = 4, whose centre sector holds two eigenvalues exactly at −Σγ, the deviation of that pair
/// divided by √(ε·‖A‖_F·‖B‖_F) stays below 1 and within one decade of itself over three decades of
/// J, the spread of the eigensolver's rounding prefactor under the square root (gated in the
/// tests). Do not read the centre kernel, dim ker(L + Σγ), from this path.</para>
///
/// <para><b>Beside the Klein split.</b> <see cref="KleinFourGroupSelfPairedRefinement"/> splits the
/// same sector by the chain reflection F71 and by X^⊗N, which is Π² here: its χ_X⊗N = + half is the
/// ω = ±1 pair, its − half the ω = ±i pair. F71 commutes with Π (Π acts alike on every site), so
/// for reflection-symmetric couplings and rates the two splits compose, to four products of about
/// an eighth of the sector each (the F71 halves are not equal; inside each, E_ω and E_{−ω} are);
/// that composition is not built here.</para>
///
/// <para><b>Scope.</b> Z-dephasing on every site, H popcount-conserving, real symmetric and
/// commuting with X^⊗N (<see cref="Applies"/>), N even. For Hermitian H, real and X^⊗N-commuting on
/// the popcount-N/2 block of H is also necessary for the linear Π to anticommute with L_c there;
/// <see cref="Applies"/> asks it of all of H, which is stricter. A complex H (flux, XY − YX bonds)
/// can still pair sectors through the antilinear map ρ ↦ ρ†·W of <see cref="LiouvillianBlockSpectrum"/>,
/// and <see cref="ComputeSpectrum"/> refuses it.</para></summary>
public static class PiChiralCentreSector
{
    /// <summary>True when the route is exact for this H: N even and ≥ 2, H real symmetric entry by
    /// entry (imaginary parts exactly 0.0, H[i, j] == H[j, i]), and H commuting with X^⊗N entry by
    /// entry (<see cref="LiouvillianBlockSpectrum.CommutesWithXN"/>). Popcount conservation is
    /// checked separately by <see cref="ComputeSpectrum"/>.</summary>
    public static bool Applies(ComplexMatrix H, int N)
    {
        if (H is null) throw new ArgumentNullException(nameof(H));
        if (N < 2 || (N & 1) != 0) return false;
        int d = 1 << N;
        if (H.RowCount != d || H.ColumnCount != d) return false;
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
            {
                var h = H[i, j];
                if (h.Imaginary != 0.0 || h.Real != H[j, i].Real) return false;
            }
        return LiouvillianBlockSpectrum.CommutesWithXN(H, N);
    }

    /// <summary>Eigenvalues of L on the sector (N/2, N/2), C(N, N/2)² of them, through the chiral
    /// split of Π (class summary). Same conventions as
    /// <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>: flat = row·d + col, site l on bit
    /// N − 1 − l. The eigenvalues come in pairs −Σγ ± √μ, so a palindrome check on them passes by
    /// construction.</summary>
    public static Complex[] ComputeSpectrum(ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N) =>
        ComputeSpectrum(H, gammaPerSite, N, forceRawProduct: false);

    /// <summary>Number of centre solves since the process started: a test hook, read only by the
    /// tests of this route to see whether the wired pairing takes it.</summary>
    internal static long CentreSolveCount => Interlocked.Read(ref _centreSolveCount);
    private static long _centreSolveCount;

    /// <summary><paramref name="forceRawProduct"/> sends the product and its eigensolve through the
    /// managed-array route (MklDirect's zgemm and zgeev chain) at every size, so the tests reach the
    /// branch that N = 10 needs.</summary>
    internal static Complex[] ComputeSpectrum(
        ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N, bool forceRawProduct)
    {
        Validate(H, gammaPerSite, N);
        Interlocked.Increment(ref _centreSolveCount);
        MathNetSetup.EnsureInitialized();

        var layout = CentreLayout.Build(N);
        int m = layout.OrbitCount;
        double sumGamma = gammaPerSite.Sum();
        var rows = BuildRepresentativeRows(H, gammaPerSite, N, layout, sumGamma);

        var spectrum = new Complex[4 * m];
        int write = 0;
        foreach (var omega in new[] { Complex.One, Complex.ImaginaryOne })
        {
            var (a, b) = BuildChiralBlocksColumnMajor(rows, layout, omega);
            var mu = EigenvaluesOfProduct(a, b, m, forceRawProduct);
            foreach (var value in mu)
            {
                var root = Complex.Sqrt(value);
                spectrum[write++] = new Complex(root.Real - sumGamma, root.Imaginary);
                spectrum[write++] = new Complex(-root.Real - sumGamma, -root.Imaginary);
            }
        }
        return spectrum;
    }

    /// <summary>The blocks A (E_{−ω} → E_ω) and B (E_ω → E_{−ω}) of L_c = L + Σγ on the centre, as
    /// dense matrices; for tests and inspection. ω must be 1 or i.</summary>
    public static (ComplexMatrix A, ComplexMatrix B) BuildChiralBlocks(
        ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N, Complex omega)
    {
        if (omega != Complex.One && omega != Complex.ImaginaryOne)
            throw new ArgumentException("ω must be 1 or i (the pairs are ω ↔ −ω).", nameof(omega));
        Validate(H, gammaPerSite, N);
        var layout = CentreLayout.Build(N);
        var rows = BuildRepresentativeRows(H, gammaPerSite, N, layout, gammaPerSite.Sum());
        var (a, b) = BuildChiralBlocksColumnMajor(rows, layout, omega);
        int m = layout.OrbitCount;
        return (Matrix<Complex>.Build.Dense(m, m, a), Matrix<Complex>.Build.Dense(m, m, b));
    }

    private static void Validate(ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N)
    {
        if (H is null) throw new ArgumentNullException(nameof(H));
        if (gammaPerSite is null) throw new ArgumentNullException(nameof(gammaPerSite));
        if (N < 2 || (N & 1) != 0)
            throw new ArgumentException($"N must be even and ≥ 2 (the Π-fixed sector needs N/2 ∈ ℤ); got N={N}.", nameof(N));
        int d = 1 << N;
        if (H.RowCount != d || H.ColumnCount != d)
            throw new ArgumentException($"H must be {d}×{d} for N={N}; got {H.RowCount}×{H.ColumnCount}.", nameof(H));
        if (gammaPerSite.Count != N)
            throw new ArgumentException($"gamma list length {gammaPerSite.Count} != N={N}", nameof(gammaPerSite));
        LiouvillianBlockSpectrum.RequirePopcountConservingH(H, N);
        if (!Applies(H, N))
            throw new ArgumentException(
                "The chiral split of the centre needs H real symmetric and commuting with X^⊗N exactly: only " +
                "then does the linear Π_Z(ρ) = ρᵀ·X^⊗N anticommute with L + Σγ. Solve the sector directly instead.",
                nameof(H));
    }

    /// <summary>The centre basis and the orbits of Π on it.</summary>
    internal sealed class CentreLayout
    {
        /// <summary>Hilbert indices of popcount N/2, ascending; centre index k = pos(r)·M0 + pos(c).</summary>
        public int[] States { get; }
        /// <summary>Position of a Hilbert index in <see cref="States"/>, −1 when its popcount is not N/2.</summary>
        public int[] Position { get; }
        public int M0 => States.Length;
        /// <summary>Orbit number of each centre index.</summary>
        public int[] OrbitOf { get; }
        /// <summary>s with k = Π^s(representative of its orbit).</summary>
        public int[] PowerOf { get; }
        /// <summary>Representative centre index of each orbit.</summary>
        public int[] Representative { get; }
        public int OrbitCount => Representative.Length;

        private CentreLayout(int[] states, int[] position, int[] orbitOf, int[] powerOf, int[] representative)
        {
            States = states; Position = position; OrbitOf = orbitOf; PowerOf = powerOf; Representative = representative;
        }

        public static CentreLayout Build(int N)
        {
            int d = 1 << N;
            int mask = d - 1;
            int half = N / 2;
            var states = Enumerable.Range(0, d).Where(x => BitOperations.PopCount((uint)x) == half).ToArray();
            var position = Enumerable.Repeat(-1, d).ToArray();
            for (int i = 0; i < states.Length; i++) position[states[i]] = i;
            int m0 = states.Length;
            int n = m0 * m0;

            int Pi(int k)
            {
                int r = states[k / m0], c = states[k % m0];
                return position[c] * m0 + position[r ^ mask];      // |r⟩⟨c| ↦ |c⟩⟨r̄|
            }

            var orbitOf = Enumerable.Repeat(-1, n).ToArray();
            var powerOf = new int[n];
            var reps = new List<int>(n / 4);
            for (int k = 0; k < n; k++)
            {
                if (orbitOf[k] >= 0) continue;
                int o = reps.Count;
                reps.Add(k);
                int cur = k;
                for (int t = 0; t < 4; t++)
                {
                    if (orbitOf[cur] >= 0)
                        throw new InvalidOperationException(
                            $"Π orbit of centre index {k} closed after {t} steps; every orbit on the centre has four members.");
                    orbitOf[cur] = o;
                    powerOf[cur] = t;
                    cur = Pi(cur);
                }
                if (cur != k)
                    throw new InvalidOperationException($"Π⁴ does not fix centre index {k}.");
            }
            return new CentreLayout(states, position, orbitOf, powerOf, reps.ToArray());
        }
    }

    /// <summary>Row of L_c = L + Σγ at each orbit representative, as (centre index, value) pairs.</summary>
    private static List<(int J, Complex Value)>[] BuildRepresentativeRows(
        ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N, CentreLayout layout, double sumGamma)
    {
        // Same bit order as PerBlockLiouvillianBuilder.BuildBlockZ: site l is bit N − 1 − l.
        var gammaByBit = new double[N];
        for (int l = 0; l < N; l++) gammaByBit[l] = gammaPerSite[N - 1 - l];

        int m0 = layout.M0;
        var states = layout.States;
        // Nonzero entries of H between popcount-N/2 states, per row (H real symmetric here).
        var neighbours = new List<(int Pos, double Value)>[m0];
        for (int a = 0; a < m0; a++)
        {
            neighbours[a] = new List<(int, double)>();
            for (int b = 0; b < m0; b++)
            {
                double h = H[states[a], states[b]].Real;
                if (h != 0.0) neighbours[a].Add((b, h));
            }
        }

        var minusI = new Complex(0, -1);
        var plusI = new Complex(0, 1);
        var rows = new List<(int, Complex)>[layout.OrbitCount];
        for (int o = 0; o < layout.OrbitCount; o++)
        {
            int k = layout.Representative[o];
            int ra = k / m0, ca = k % m0;
            int diff = states[ra] ^ states[ca];
            double diag = 0;
            for (int bit = 0; bit < N; bit++)
                if (((diff >> bit) & 1) != 0) diag += -2.0 * gammaByBit[bit];

            var row = new List<(int, Complex)>();
            Complex diagonal = new Complex(diag + sumGamma, 0);
            // −i·H[r, r2]·δ(c, c2): the ket side hops.
            foreach (var (rb, h) in neighbours[ra])
            {
                if (rb == ra) diagonal += minusI * h;
                else row.Add((rb * m0 + ca, minusI * h));
            }
            // +i·H[c2, c]·δ(r, r2): the bra side hops; H[c2, c] = H[c, c2] exactly, Applies checks it.
            foreach (var (cb, h) in neighbours[ca])
            {
                if (cb == ca) diagonal += plusI * h;
                else row.Add((ra * m0 + cb, plusI * h));
            }
            row.Add((k, diagonal));
            rows[o] = row;
        }
        return rows;
    }

    /// <summary>A and B as column-major m × m arrays (MathNet's dense storage, LAPACK's order).</summary>
    private static (Complex[] A, Complex[] B) BuildChiralBlocksColumnMajor(
        List<(int J, Complex Value)>[] rows, CentreLayout layout, Complex omega)
    {
        int m = layout.OrbitCount;
        var a = new Complex[(long)m * m];
        var b = new Complex[(long)m * m];
        // A uses (−ω)^(−s), B uses ω^(−s); for ω ∈ {1, i} these are exact.
        var phaseA = new Complex[4];
        var phaseB = new Complex[4];
        for (int s = 0; s < 4; s++)
        {
            phaseA[s] = ExactPower(-omega, -s);
            phaseB[s] = ExactPower(omega, -s);
        }
        for (int o = 0; o < m; o++)
        {
            foreach (var (j, value) in rows[o])
            {
                int oj = layout.OrbitOf[j];
                int s = layout.PowerOf[j];
                long at = (long)oj * m + o;                       // column oj, row o
                a[at] += phaseA[s] * value;
                b[at] += phaseB[s] * value;
            }
        }
        return (a, b);
    }

    /// <summary>u^e for u ∈ {1, i, −1, −i} and integer e, exactly (no pow rounding).</summary>
    private static Complex ExactPower(Complex u, int e)
    {
        int q;
        if (u == Complex.One) q = 0;
        else if (u == Complex.ImaginaryOne) q = 1;
        else if (u == -Complex.One) q = 2;
        else if (u == -Complex.ImaginaryOne) q = 3;
        else throw new ArgumentException("u must be a fourth root of unity.", nameof(u));
        int r = ((q * e) % 4 + 4) % 4;
        return r switch
        {
            0 => Complex.One,
            1 => Complex.ImaginaryOne,
            2 => -Complex.One,
            _ => -Complex.ImaginaryOne,
        };
    }

    /// <summary>Eigenvalues of A·B: MathNet up to the LP64 marshalling ceiling, MklDirect's zgemm and zgeev chain on the
    /// managed arrays above it.</summary>
    private static Complex[] EigenvaluesOfProduct(Complex[] a, Complex[] b, int m, bool forceRaw)
    {
        if (!forceRaw && m <= LiouvillianBlockSpectrum.Lp64ComplexCeiling)
        {
            var A = Matrix<Complex>.Build.Dense(m, m, a);
            var B = Matrix<Complex>.Build.Dense(m, m, b);
            return (A * B).Evd().EigenValues.ToArray();
        }
        var product = MklDirect.MultiplySquareRaw(a, b, m);
        return MklDirect.EigenvaluesOnlyRaw(product, m);
    }
}
