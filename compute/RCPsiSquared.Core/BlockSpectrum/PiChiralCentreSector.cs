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
/// against 64 GB at N = 10). Every product goes through <see cref="MklDirect.MultiplySquareRaw"/>
/// (OpenBLAS zgemm) and its eigensolve through <see cref="MklDirect.EigenvaluesOnlyRaw"/> (zgeev
/// without eigenvectors), on managed arrays at every size: MathNet's <c>Evd()</c> would also compute
/// the eigenvectors, and its marshalling stops at m = 11 585. The timed runs are the SLOW_N8 and
/// SLOW_N10 tests of <c>PiChiralCentreSectorTests</c>.</para>
///
/// <para><b>Precision near the centre.</b> The route squares. An eigenvalue at distance δ from the
/// centre −Σγ comes from μ = δ²; an absolute error η in μ becomes about η/(2δ) in the eigenvalue
/// when δ ≫ √η, and an eigenvalue exactly at −Σγ returns as a pair ±O(√η). Here η is of order
/// ε·‖A‖·‖B‖ times the condition number of μ in the non-normal product A·B. On the uniform XY chain
/// at N = 4, whose centre sector holds two eigenvalues exactly at −Σγ, the deviation of that pair
/// divided by √(ε·‖A‖_F·‖B‖_F) (the norm of the blocks without the reflection, on both routes) stays
/// below 1 and within a factor 30 of itself over three decades of J, with and without the chain
/// reflection, where the denominator moves by a factor 170 (gated in the tests). The factor is the
/// spread of the eigensolver's rounding prefactor under the square root: 17 measured over thirteen
/// values of J, 26 in a numpy copy with J moved by a few ulps, so the gate has little margin. Do not read the centre kernel, dim ker(L + Σγ), from this path.</para>
///
/// <para><b>With the chain reflection.</b> <see cref="KleinFourGroupSelfPairedRefinement"/> splits the
/// same sector by the chain reflection F71 and by X^⊗N, which is Π² here: its χ_X⊗N = + half is the
/// ω = ±1 pair, its − half the ω = ±i pair. F71 permutes the sites and Π acts alike on every site,
/// so they commute, and when F71 also commutes with L (<see cref="ReflectionApplies"/>: rates a
/// palindrome, H unchanged by the bit reversal) the route uses the group ⟨Π, F71⟩ of order eight:
/// characters (ω, s), s = ±1 the F71 parity, L_c joining (ω, s) to (−ω, s) only. Its orbits on the
/// centre have eight members or four, the four-member ones fixed by F71 or by F71·Π² (F71·Π and
/// F71·Π³ would force r = r̄), and on those two elements the partner characters agree, so the paired
/// spaces stay equal in dimension. The centre then takes four products of about an eighth of the
/// sector each instead of two of a quarter: about a quarter of the eigensolve flops again.</para>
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
        ComputeSpectrum(H, gammaPerSite, N, allowReflection: true);

    /// <summary>Number of centre solves since the process started: a test hook, read only by the
    /// tests of this route to see whether the wired pairing takes it.</summary>
    internal static long CentreSolveCount => Interlocked.Read(ref _centreSolveCount);
    private static long _centreSolveCount;

    /// <summary><paramref name="allowReflection"/> false keeps the route to Π alone even where the
    /// chain reflection applies, so the tests can set the two routes side by side.</summary>
    internal static Complex[] ComputeSpectrum(
        ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N, bool allowReflection)
    {
        Validate(H, gammaPerSite, N);
        Interlocked.Increment(ref _centreSolveCount);
        MathNetSetup.EnsureInitialized();

        bool reflect = allowReflection && ReflectionApplies(H, gammaPerSite, N);
        if (reflect) Interlocked.Increment(ref _reflectionSolveCount);
        var layout = CentreLayout.Build(N, reflect);
        double sumGamma = gammaPerSite.Sum();
        var rows = BuildRepresentativeRows(H, gammaPerSite, N, layout, sumGamma);

        var spectrum = new Complex[layout.M0 * layout.M0];
        int write = 0;
        foreach (int s in reflect ? new[] { 1, -1 } : new[] { 1 })
            foreach (var omega in new[] { Complex.One, Complex.ImaginaryOne })
            {
                var (a, b, m) = BuildChiralBlocksColumnMajor(rows, layout, omega, s);
                if (m == 0) continue;
                var mu = EigenvaluesOfProduct(a, b, m);
                foreach (var value in mu)
                {
                    var root = Complex.Sqrt(value);
                    spectrum[write++] = new Complex(root.Real - sumGamma, root.Imaginary);
                    spectrum[write++] = new Complex(-root.Real - sumGamma, -root.Imaginary);
                }
            }
        if (write != spectrum.Length)
            throw new InvalidOperationException($"The character spaces covered {write} of {spectrum.Length} centre eigenvalues.");
        return spectrum;
    }

    /// <summary>Number of centre solves that also used the chain reflection: a test hook.</summary>
    internal static long ReflectionSolveCount => Interlocked.Read(ref _reflectionSolveCount);
    private static long _reflectionSolveCount;

    /// <summary>True when the chain reflection F71, l ↦ N − 1 − l on both sides of |r⟩⟨c|, commutes
    /// with L exactly: the rates are a palindrome, γ_l == γ_{N−1−l}, and H is unchanged by the bit
    /// reversal, H[R i, R j] == H[i, j] entry by entry. The check is exact, and a mirrored chain
    /// assembled by summing its bond terms in list order can miss it by the last bit, the same numbers
    /// summed in another order at (R i, R j) (seen at N = 10); averaging H with its bit reversal makes
    /// the symmetry exact at a change of one rounding, and otherwise the route runs without F71.</summary>
    public static bool ReflectionApplies(ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N)
    {
        if (H is null) throw new ArgumentNullException(nameof(H));
        if (gammaPerSite is null) throw new ArgumentNullException(nameof(gammaPerSite));
        if (gammaPerSite.Count != N) return false;
        for (int l = 0; l < N; l++)
            if (gammaPerSite[l] != gammaPerSite[N - 1 - l]) return false;
        int d = 1 << N;
        if (H.RowCount != d || H.ColumnCount != d) return false;
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                if (H[Reverse(i, N), Reverse(j, N)] != H[i, j]) return false;
        return true;
    }

    private static int Reverse(int x, int N)
    {
        int y = 0;
        for (int l = 0; l < N; l++) y |= ((x >> l) & 1) << (N - 1 - l);
        return y;
    }

    /// <summary>The blocks A (E_{−ω} → E_ω) and B (E_ω → E_{−ω}) of L_c = L + Σγ on the centre, as
    /// dense matrices; for tests and inspection. ω must be 1 or i.</summary>
    public static (ComplexMatrix A, ComplexMatrix B) BuildChiralBlocks(
        ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N, Complex omega)
    {
        if (omega != Complex.One && omega != Complex.ImaginaryOne)
            throw new ArgumentException("ω must be 1 or i (the pairs are ω ↔ −ω).", nameof(omega));
        Validate(H, gammaPerSite, N);
        var layout = CentreLayout.Build(N, withReflection: false);
        var rows = BuildRepresentativeRows(H, gammaPerSite, N, layout, gammaPerSite.Sum());
        var (a, b, m) = BuildChiralBlocksColumnMajor(rows, layout, omega, 1);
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

    /// <summary>The centre basis and the orbits on it of Π, or of the group ⟨Π, F71⟩ when the chain
    /// reflection is used. Each centre index k is g·k_O for the representative k_O of its orbit O and
    /// g = Π^a·F71^b, recorded as (<see cref="PowerOf"/>, <see cref="ReflectOf"/>).</summary>
    internal sealed class CentreLayout
    {
        /// <summary>Hilbert indices of popcount N/2, ascending; centre index k = pos(r)·M0 + pos(c).</summary>
        public int[] States { get; }
        /// <summary>Position of a Hilbert index in <see cref="States"/>, −1 when its popcount is not N/2.</summary>
        public int[] Position { get; }
        public int M0 => States.Length;
        /// <summary>Orbit number of each centre index.</summary>
        public int[] OrbitOf { get; }
        /// <summary>a with k = Π^a·F71^b(representative of its orbit).</summary>
        public int[] PowerOf { get; }
        /// <summary>b with k = Π^a·F71^b(representative of its orbit); always 0 without the reflection.</summary>
        public int[] ReflectOf { get; }
        /// <summary>Representative centre index of each orbit.</summary>
        public int[] Representative { get; }
        /// <summary>Per orbit, the Π-power t of the element F71·Π^t that fixes its representative, or −1.
        /// Only t = 0 and t = 2 occur: F71·Π and F71·Π³ fixing |r⟩⟨c| would force r = r̄.</summary>
        public int[] StabiliserPower { get; }
        public int OrbitCount => Representative.Length;

        private CentreLayout(int[] states, int[] position, int[] orbitOf, int[] powerOf, int[] reflectOf,
            int[] representative, int[] stabiliserPower)
        {
            States = states; Position = position; OrbitOf = orbitOf; PowerOf = powerOf; ReflectOf = reflectOf;
            Representative = representative; StabiliserPower = stabiliserPower;
        }

        public static CentreLayout Build(int N) => Build(N, withReflection: false);

        public static CentreLayout Build(int N, bool withReflection)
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
            int F71(int k)
            {
                int r = states[k / m0], c = states[k % m0];
                return position[Reverse(r, N)] * m0 + position[Reverse(c, N)];   // |r⟩⟨c| ↦ |Rr⟩⟨Rc|
            }
            int Apply(int k, int a, int b)
            {
                if (b == 1) k = F71(k);
                for (int t = 0; t < a; t++) k = Pi(k);
                return k;
            }

            var orbitOf = Enumerable.Repeat(-1, n).ToArray();
            var powerOf = new int[n];
            var reflectOf = new int[n];
            var reps = new List<int>(n / 4);
            var stab = new List<int>(n / 4);
            int bMax = withReflection ? 1 : 0;
            for (int k = 0; k < n; k++)
            {
                if (orbitOf[k] >= 0) continue;
                int o = reps.Count;
                reps.Add(k);
                int stabiliser = -1;
                for (int b = 0; b <= bMax; b++)
                    for (int a = 0; a < 4; a++)
                    {
                        int j = Apply(k, a, b);
                        if (orbitOf[j] < 0) { orbitOf[j] = o; powerOf[j] = a; reflectOf[j] = b; }
                        else if (orbitOf[j] != o)
                            throw new InvalidOperationException($"Orbit of centre index {k} meets orbit {orbitOf[j]}.");
                        else if (j == k && (a, b) != (0, 0))
                        {
                            if (b == 0)
                                throw new InvalidOperationException($"Π^{a} fixes centre index {k}; Π has no fixed point on the centre.");
                            if (a % 2 == 1)
                                throw new InvalidOperationException($"F71·Π^{a} fixes centre index {k}, which would force r = r̄.");
                            stabiliser = a;
                        }
                    }
                stab.Add(stabiliser);
            }
            return new CentreLayout(states, position, orbitOf, powerOf, reflectOf, reps.ToArray(), stab.ToArray());
        }

        /// <summary>Whether orbit <paramref name="o"/> carries a vector of the character
        /// χ(Π^a·F71^b) = ω^a·s^b: χ must be 1 on the orbit's stabiliser.</summary>
        public bool Supports(int o, Complex omega, int s) =>
            StabiliserPower[o] < 0 || s * ExactPower(omega, StabiliserPower[o]) == Complex.One;

        /// <summary>Stabiliser order of orbit <paramref name="o"/>: 2 when F71·Π^t fixes its representative, else 1.</summary>
        public int StabiliserOrder(int o) => StabiliserPower[o] < 0 ? 1 : 2;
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

    /// <summary>A (E_{(−ω, s)} → E_{(ω, s)}) and B (E_{(ω, s)} → E_{(−ω, s)}) as column-major m × m
    /// arrays (MathNet's dense storage, LAPACK's order), m the dimension of E_{(ω, s)}.
    ///
    /// <para>With v_χ(O) = Σ_g χ(g)*·g·e_k normalised (g over the group, k the representative) and
    /// L_c·g = ψ(g)·g·L_c, ψ(Π) = −1, ψ(F71) = 1, the entry between orbits O and O′ is
    /// √(|S_O′|/|S_O|)·Σ_u χ′(u)*·L_c[k, u·k′] over the row of k, χ′ the column character and S the
    /// stabilisers. The factor in front is left out below, so the blocks returned are these
    /// projections rescaled by a diagonal D on each side, which A·B does not see. Without the
    /// reflection every |S| is 1 and A[O, O′] = Σ_u (−ω)^(−u)·L_c[k, Π^u k′]. On a stabiliser F71·Π^t (t even) χ = (ω, s) and χψ = (−ω, s) agree, so an orbit carries both
    /// partner characters or neither, and the two spaces have equal dimension.</para></summary>
    private static (Complex[] A, Complex[] B, int M) BuildChiralBlocksColumnMajor(
        List<(int J, Complex Value)>[] rows, CentreLayout layout, Complex omega, int s)
    {
        int orbits = layout.OrbitCount;
        var plus = new int[orbits];
        var minus = new int[orbits];
        int mPlus = 0, mMinus = 0;
        for (int o = 0; o < orbits; o++)
        {
            plus[o] = layout.Supports(o, omega, s) ? mPlus++ : -1;
            minus[o] = layout.Supports(o, -omega, s) ? mMinus++ : -1;
            if ((plus[o] >= 0) != (minus[o] >= 0))
                throw new InvalidOperationException($"Orbit {o} carries only one of the partner characters (ω, s), (−ω, s).");
        }
        if (mPlus != mMinus)
            throw new InvalidOperationException($"E_(ω,s) and E_(−ω,s) have dimensions {mPlus} and {mMinus}; they must agree.");
        int m = mPlus;
        var a = new Complex[(long)m * m];
        var b = new Complex[(long)m * m];

        // χ′(u)* for u = Π^a·F71^b: A's columns carry (−ω, s), B's columns (ω, s). Exact for ω ∈ {1, i}.
        Complex Conj(Complex w, int power, int reflect) =>
            ExactPower(w, -power) * (reflect == 1 && s == -1 ? -1 : 1);

        // The stabiliser factor √(|S_O′|/|S_O|) of the orthonormal projection is left out: it is
        // d(O′)/d(O) with d = √|S|, so leaving it out turns A into D·A·D⁻¹ and B into D·B·D⁻¹ (D
        // diagonal on each side) and A·B into a similar matrix, the same eigenvalues in exact
        // arithmetic. The spectrum cannot tell the two apart (a projection test on the blocks could),
        // so the code does not carry the factor.
        for (int o = 0; o < orbits; o++)
        {
            if (plus[o] < 0 && minus[o] < 0) continue;
            foreach (var (j, value) in rows[o])
            {
                int oj = layout.OrbitOf[j];
                int pa = layout.PowerOf[j], pb = layout.ReflectOf[j];
                if (plus[o] >= 0 && minus[oj] >= 0)
                    a[(long)minus[oj] * m + plus[o]] += Conj(-omega, pa, pb) * value;   // row o, column oj
                if (minus[o] >= 0 && plus[oj] >= 0)
                    b[(long)plus[oj] * m + minus[o]] += Conj(omega, pa, pb) * value;
            }
        }
        return (a, b, m);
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

    /// <summary>Eigenvalues of A·B, eigenvalues only: OpenBLAS zgemm and MklDirect's zgeev chain on the
    /// managed column-major arrays, at every size (LP64 holds for m ≤ 46 340, past any centre a
    /// managed array can hold).</summary>
    private static Complex[] EigenvaluesOfProduct(Complex[] a, Complex[] b, int m)
    {
        var product = MklDirect.MultiplySquareRaw(a, b, m);
        return MklDirect.EigenvaluesOnlyRaw(product, m);
    }
}
