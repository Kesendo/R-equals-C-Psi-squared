using System.Collections.Concurrent;
using System.Numerics;
using System.Runtime.InteropServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;
using RCPsiSquared.Core.Numerics;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.BlockSpectrum;

/// <summary>The whole Liouvillian spectrum of the open XY chain under Z dephasing, one eigensolve
/// per component of its two commuting SU(2)s instead of one per joint-popcount sector.
///
/// <para><b>The two ladders.</b> With d_l the chain's Jordan-Wigner fermions (d†_l raises site l
/// from 0 to 1 and carries the string of Z on the sites below it, sites counted from 0), the η
/// ladder Φ(ρ) = Σ_l d†_l·ρ·d_l and the spin ladder S⁺(ρ) = Σ_l (−1)^l·d†_l·ρ·d†_l commute with L,
/// and so do their Hilbert-Schmidt adjoints (F142; docs/proofs/PROOF_FROZEN_BAND_SO4.md, Lemmas
/// 2.1 to 2.3): Φ for any hopping matrix, S⁺ when the hopping is real symmetric, connects only sites
/// of opposite parity and has no diagonal, both at any rate profile. L therefore keeps every isotypic component
/// (j_η, j_spin) of the two SU(2)s, and a component has one spectrum in every block that meets it
/// (experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md, the section on the XY chain's two
/// ladders). Its multiplicity in the whole spectrum is (2j_η + 1)(2j_spin + 1).</para>
///
/// <para><b>The basis, without the block.</b> Neither ladder changes which sites are lit, the sites
/// where ket and bra disagree (Lemma 2.1). On a lit site the pair |0⟩⟨1|, |1⟩⟨0| is a spin one half
/// of the spin ladder, on a dark site the pair |0⟩⟨0|, |1⟩⟨1| one of the η ladder, and the strings
/// and the stagger are signs fixed by the lit set S, one per site: (−1)^(lit sites below l), times
/// (−1)^l for S⁺ (docs/THE_ONE_SQUARE.md §10). A diagonal ±1 gauge per lit set turns both ladders
/// into plain sums of raising operators. Each component is read in its highest-weight block, ket
/// popcount (N + 2j_η + 2j_spin)/2 and bra popcount (N + 2j_η − 2j_spin)/2, where its piece is
/// the span, over the lit sets S, of (highest-weight vectors of spin j_spin on the |S| lit sites) ⊗
/// (highest-weight vectors of spin j_η on the N − |S| dark ones), each gauged by S. The factors are
/// eigenvectors of S⁻S⁺ on at most C(N, ⌊N/2⌋) configurations (462 at N = 11), so the orthonormal
/// basis of a component is built from small matrices, and the block itself is never formed.
/// Its dimension is Σ_k C(N, k)·m_k(j_spin)·m_(N−k)(j_η), m_n(j) the multiplicity of the spin j
/// among n spins one half.</para>
///
/// <para><b>The matrix.</b> In that basis L = D − i·A: D diagonal, −2·Σ_{l∈S} γ_l on every vector
/// of the lit set S, and A real, the restriction of H⊗1 − 1⊗Hᵀ. Every hop moves the light: it
/// carries a lit site to a dark neighbour or creates or removes two adjacent lit sites, so A joins
/// lit sets differing at one bond, and its entries are accumulated set by set from the hops of the
/// basis vectors' configurations. The dense component matrix goes to zgeev without eigenvectors
/// (<see cref="MklDirect.EigenvaluesOnlyNative"/>, ILP64 above 46 340 rows).</para>
///
/// <para><b>The fold.</b> Complementing the bra, followed by complex conjugation, carries the
/// component (j_η, j_spin) onto (j_spin, j_η) and L + σ onto −(L + σ), σ = Σγ (F142; the centre-line
/// page), so the spectrum of (j_spin, j_η) is −2σ minus the complex conjugate of that of (j_η, j_spin).
/// The conjugate can be dropped: ρ ↦ ρ† commutes with L and keeps both labels (Φ(ρ)† = Φ(ρ†) and
/// S⁺(ρ)† = S⁻(ρ†), so it reverses the spin weight and keeps both Casimirs), so every component's
/// spectrum is closed under conjugation. Only the components with j_η ≤ j_spin are solved; those with j_η = j_spin fold
/// onto themselves and are solved in full (at N = 10 they include the two largest and together hold
/// about a third of all eigenvalues; at odd N there are none, 2j_η + 2j_spin having the parity of
/// N).</para>
///
/// <para><b>Cost.</b> The largest component has 1 344 rows at N = 8, 13 860 at N = 10, 47 190 at
/// N = 11 and 169 884 at N = 12, against the largest joint-popcount sectors 4 900, 63 504, 213 444 and
/// 853 776. Components are solved largest first, Outer of them at a time with the cores shared out as
/// on the block path (<see cref="BlockSolveParallelism"/>), and no more at once than their dense
/// matrices fit a memory budget: by default seven tenths of the physical memory the runtime reports,
/// which does not see what other processes hold. A component larger than the whole budget is refused
/// before anything is solved, so N = 12 (462 GB for its largest component) does not start on a
/// 128 GB machine.</para>
///
/// <para><b>Scope.</b> H = Σ_b t_b·(|x′⟩⟨x| for every x whose sites b, b + 1 differ, x′ with them
/// swapped): an open chain with real nearest-neighbour hopping of any profile, zeros included, no
/// field and no ZZ (<see cref="TryReadHops"/>, exact on every entry); Z dephasing at any rates. The
/// Heisenberg and XXZ chains are outside it: ZZ breaks both ladders. Same conventions as
/// <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>: ρ = |a⟩⟨b| at flat a·2^N + b, site l on bit
/// N − 1 − l, L(ρ) = −i[H, ρ] + Σ_l γ_l (Z_l ρ Z_l − ρ).</para></summary>
public static class XyChainSpin4Spectrum
{
    /// <summary>One component of the two SU(2)s: twice its two spins, its dimension (rows of the
    /// matrix solved), its multiplicity in the whole spectrum, its eigenvalues, and whether they were
    /// read off its fold partner rather than solved.</summary>
    public sealed record Component(int TwoJEta, int TwoJSpin, int Dimension, int Multiplicity,
        Complex[] Eigenvalues, bool FromFold);

    /// <summary>Reads the hop amplitudes t_b of an open XY chain from H, exactly: every entry
    /// between x and x with the differing sites b, b + 1 swapped equals t_b (real, the same for every
    /// such x), and every other entry, the diagonal included, is 0.0. False otherwise.</summary>
    public static bool TryReadHops(ComplexMatrix H, int N, out double[] hops)
    {
        if (H is null) throw new ArgumentNullException(nameof(H));
        hops = Array.Empty<double>();
        if (N < 2 || N > 30) return false;
        int d = 1 << N;
        if (H.RowCount != d || H.ColumnCount != d) return false;
        var t = new double[N - 1];
        var seen = new bool[N - 1];
        for (int x = 0; x < d; x++)
            for (int y = 0; y < d; y++)
            {
                var h = H[y, x];
                int bond = HopBond(x, y, N);
                if (bond < 0)
                {
                    if (h != Complex.Zero) return false;
                    continue;
                }
                if (h.Imaginary != 0.0) return false;
                if (!seen[bond]) { t[bond] = h.Real; seen[bond] = true; }
                else if (h.Real != t[bond]) return false;
            }
        hops = t;
        return true;
    }

    /// <summary>The whole spectrum, 4^N eigenvalues with their multiplicities, for an H that
    /// <see cref="TryReadHops"/> accepts; throws <see cref="ArgumentException"/> otherwise, and
    /// <see cref="InvalidOperationException"/> when the largest component exceeds the default memory
    /// budget.</summary>
    public static Complex[] ComputeSpectrum(ComplexMatrix H, IReadOnlyList<double> gammaPerSite, int N)
    {
        if (!TryReadHops(H, N, out var hops))
            throw new ArgumentException(
                "H is not an open XY chain with real nearest-neighbour hopping (no field, no ZZ); " +
                "the two ladders need it (class summary).", nameof(H));
        return Expand(ComputeComponents(hops, gammaPerSite));
    }

    /// <summary>Every component's eigenvalues, the ones with j_η ≤ j_spin solved and the rest read
    /// off the fold; N = gammaPerSite.Count, hops.Count = N − 1.</summary>
    public static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, Action<string>? log = null) =>
        ComputeComponents(hops, gammaPerSite, useFold: true, DefaultMemoryBudgetBytes(), log);

    /// <summary>As above with an explicit budget for the dense component matrices held at once
    /// (16·n² bytes each); throws <see cref="InvalidOperationException"/> before solving anything
    /// when one component alone exceeds it.</summary>
    public static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, long memoryBudgetBytes, Action<string>? log = null) =>
        ComputeComponents(hops, gammaPerSite, useFold: true, memoryBudgetBytes, log);

    /// <summary><paramref name="useFold"/> false solves every component, so the tests can set the
    /// fold beside the solve.</summary>
    internal static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, bool useFold, long memoryBudgetBytes, Action<string>? log)
    {
        int N = Validate(hops, gammaPerSite);
        MathNetSetup.EnsureInitialized();
        double sigma = gammaPerSite.Sum();
        var labels = Components(N);
        var toSolve = labels.Where(c => !useFold || c.TwoJEta <= c.TwoJSpin)
            .OrderByDescending(c => c.Dimension).ToList();
        long largestBytes = (long)toSolve[0].Dimension * toSolve[0].Dimension * 16L;
        if (largestBytes > memoryBudgetBytes)
            throw new InvalidOperationException(
                $"the largest component at N = {N} has {toSolve[0].Dimension} rows, {largestBytes:N0} bytes dense, " +
                $"more than the memory budget of {memoryBudgetBytes:N0} bytes.");

        var solved = new ConcurrentDictionary<(int, int), Complex[]>();
        var budget = new ByteBudget(memoryBudgetBytes);
        _lastBudget = budget;
        int outer = BlockSolveParallelism.Outer;
        var po = new ParallelOptions { MaxDegreeOfParallelism = outer };
        using (BlockSolveParallelism.LeaseSolveThreads(outer))
        {
            Parallel.ForEach(
                System.Collections.Concurrent.Partitioner.Create(toSolve, EnumerablePartitionerOptions.NoBuffering),
                po,
                c =>
                {
                    long bytes = (long)c.Dimension * c.Dimension * 16L;
                    budget.Acquire(bytes);
                    try
                    {
                        var sw = System.Diagnostics.Stopwatch.StartNew();
                        var layout = ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin);
                        double basisSeconds = sw.Elapsed.TotalSeconds;
                        solved[(c.TwoJEta, c.TwoJSpin)] = Solve(layout, hops, gammaPerSite, out double fillSeconds);
                        log?.Invoke($"component ({c.TwoJEta}/2, {c.TwoJSpin}/2): {c.Dimension} rows in {sw.Elapsed.TotalSeconds:F1} s " +
                                    $"(basis {basisSeconds:F1} s, matrix {fillSeconds:F1} s, the rest the eigensolve)");
                    }
                    finally { budget.Release(bytes); }
                });
        }

        var result = new List<Component>(labels.Count);
        foreach (var c in labels)
        {
            if (solved.TryGetValue((c.TwoJEta, c.TwoJSpin), out var ev))
                result.Add(new Component(c.TwoJEta, c.TwoJSpin, c.Dimension, c.Multiplicity, ev, FromFold: false));
            else
            {
                var partner = solved[(c.TwoJSpin, c.TwoJEta)];
                var folded = new Complex[partner.Length];
                for (int i = 0; i < partner.Length; i++) folded[i] = -2.0 * sigma - partner[i];
                result.Add(new Component(c.TwoJEta, c.TwoJSpin, c.Dimension, c.Multiplicity, folded, FromFold: true));
            }
        }
        return result;
    }

    /// <summary>The whole spectrum: every component's eigenvalues, each repeated its multiplicity.</summary>
    public static Complex[] Expand(IReadOnlyList<Component> components)
    {
        if (components is null) throw new ArgumentNullException(nameof(components));
        long total = components.Sum(c => (long)c.Eigenvalues.Length * c.Multiplicity);
        var spectrum = new Complex[total];
        long write = 0;
        foreach (var c in components)
            for (int m = 0; m < c.Multiplicity; m++)
            {
                Array.Copy(c.Eigenvalues, 0, spectrum, write, c.Eigenvalues.Length);
                write += c.Eigenvalues.Length;
            }
        return spectrum;
    }

    /// <summary>The components at N, without solving: twice the two spins, the dimension from the
    /// closed form Σ_k C(N, k)·m_k(j_spin)·m_(N−k)(j_η), and the multiplicity (2j_η + 1)(2j_spin + 1).
    /// A component exists when 2j_η + 2j_spin ≤ N with the parity of N.</summary>
    public static IReadOnlyList<(int TwoJEta, int TwoJSpin, int Dimension, int Multiplicity)> Components(int N)
    {
        if (N < 1) throw new ArgumentOutOfRangeException(nameof(N), N, "N must be at least 1.");
        var list = new List<(int, int, int, int)>();
        for (int je2 = 0; je2 <= N; je2++)
            for (int js2 = 0; js2 + je2 <= N; js2++)
            {
                if (((je2 + js2 - N) & 1) != 0) continue;
                long dim = 0;
                for (int k = 0; k <= N; k++)
                    dim += Binomial(N, k) * SpinMultiplicity(k, js2) * SpinMultiplicity(N - k, je2);
                if (dim == 0) continue;
                list.Add((je2, js2, checked((int)dim), (je2 + 1) * (js2 + 1)));
            }
        return list;
    }

    /// <summary>m_n(j): how often the spin j = twoJ/2 occurs among n spins one half,
    /// C(n, (n − 2j)/2) − C(n, (n − 2j)/2 − 1), zero unless 2j ≤ n with the parity of n.</summary>
    internal static long SpinMultiplicity(int n, int twoJ)
    {
        if (twoJ > n || ((n - twoJ) & 1) != 0) return 0;
        int k = (n - twoJ) / 2;
        return Binomial(n, k) - Binomial(n, k - 1);
    }

    /// <summary>The budget of the last <see cref="ComputeComponents(IReadOnlyList{double}, IReadOnlyList{double}, bool, long, Action{string})"/>
    /// call, for the tests: the most bytes its solves held at once and how often a solve had to wait.</summary>
    internal static (long PeakBytes, int Waits) LastBudgetUse => _lastBudget is { } b ? (b.PeakBytes, b.Waits) : (0, 0);
    private static ByteBudget? _lastBudget;

    internal static long DefaultMemoryBudgetBytes() =>
        (long)(0.7 * GC.GetGCMemoryInfo().TotalAvailableMemoryBytes);

    // ------------------------------------------------------------------ the solve

    private static unsafe Complex[] Solve(ComponentLayout layout, IReadOnlyList<double> hops, IReadOnlyList<double> gammas,
        out double buildSeconds)
    {
        buildSeconds = 0;
        int n = layout.Dimension;
        if (n == 0) return Array.Empty<Complex>();
        nuint bytes = (nuint)((long)n * n * 16L);
        var ptr = (Complex*)NativeMemory.AllocZeroed(bytes);
        try
        {
            var sw = System.Diagnostics.Stopwatch.StartNew();
            Fill(layout, hops, gammas, ptr);
            buildSeconds = sw.Elapsed.TotalSeconds;
            return MklDirect.EigenvaluesOnlyNative((IntPtr)ptr, n);
        }
        finally { NativeMemory.Free(ptr); }
    }

    /// <summary>The component matrix D − i·A, column-major, on a managed array: for the tests.</summary>
    internal static unsafe Complex[] ComponentMatrixColumnMajor(int N, int twoJEta, int twoJSpin,
        IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        Validate(hops, gammas);
        var layout = ComponentLayout.Build(N, twoJEta, twoJSpin);
        var m = new Complex[(long)layout.Dimension * layout.Dimension];
        fixed (Complex* p = m) Fill(layout, hops, gammas, p);
        return m;
    }

    /// <summary>The component's orthonormal basis as vectors over the flat indices a·2^N + b of its
    /// highest-weight block: column j is the list of (flat, value). For the tests.</summary>
    internal static (int KetPopcount, int BraPopcount, List<(int Flat, double Value)>[] Columns) BasisColumns(
        int N, int twoJEta, int twoJSpin)
    {
        var layout = ComponentLayout.Build(N, twoJEta, twoJSpin);
        var columns = new List<(int, double)>[layout.Dimension];
        for (int j = 0; j < columns.Length; j++) columns[j] = new List<(int, double)>();
        int d = 1 << N;
        for (int s = 0; s < layout.Sets.Length; s++)
        {
            var set = layout.Sets[s];
            int ns = set.Spin.Count, ne = set.Eta.Count;
            for (int i1 = 0; i1 < set.Spin.Configs.Length; i1++)
                for (int i2 = 0; i2 < set.Eta.Configs.Length; i2++)
                {
                    var (a, b) = set.State(i1, i2);
                    for (int u = 0; u < ns; u++)
                        for (int v = 0; v < ne; v++)
                        {
                            double value = set.Gs[i1 * ns + u] * set.Ge[i2 * ne + v];
                            if (value != 0.0) columns[set.Offset + u * ne + v].Add((a * d + b, value));
                        }
                }
        }
        return (layout.KetPopcount, layout.BraPopcount, columns);
    }

    private static unsafe void Fill(ComponentLayout layout, IReadOnlyList<double> hops, IReadOnlyList<double> gammas, Complex* target)
    {
        int N = layout.N;
        long n = layout.Dimension;
        var t = hops.ToArray();
        var g = gammas.ToArray();
        Parallel.For(0, layout.Sets.Length, s =>
        {
            var set = layout.Sets[s];
            int ns = set.Spin.Count, ne = set.Eta.Count, cols = ns * ne;
            double rate = 0;
            for (int l = 0; l < N; l++) if (((set.Mask >> (N - 1 - l)) & 1) != 0) rate += g[l];
            for (int y = 0; y < cols; y++)
            {
                long col = set.Offset + y;
                target[col * n + col] = new Complex(-2.0 * rate, 0.0);
            }
            var source = new double[cols];
            var dest = new double[layout.MaxColumnsPerSet];
            for (int i1 = 0; i1 < set.Spin.Configs.Length; i1++)
                for (int i2 = 0; i2 < set.Eta.Configs.Length; i2++)
                {
                    for (int u = 0; u < ns; u++)
                    {
                        double gsu = set.Gs[i1 * ns + u];
                        for (int v = 0; v < ne; v++) source[u * ne + v] = gsu * set.Ge[i2 * ne + v];
                    }
                    var (a, b) = set.State(i1, i2);
                    for (int bond = 0; bond < N - 1; bond++)
                    {
                        if (t[bond] == 0.0) continue;
                        int pair = (1 << (N - 1 - bond)) | (1 << (N - 2 - bond));
                        // ket hop: + t (from H ρ); bra hop: − t (from − ρ H)
                        if (HopAllowed(a, pair)) Accumulate(layout, a ^ pair, b, t[bond], source, cols, set.Offset, dest, target, n);
                        if (HopAllowed(b, pair)) Accumulate(layout, a, b ^ pair, -t[bond], source, cols, set.Offset, dest, target, n);
                    }
                }
        });
    }

    /// <summary>Adds −i·amp·(target row)ᵀ(source row) into the columns of the source set.</summary>
    private static unsafe void Accumulate(ComponentLayout layout, int a, int b, double amp, double[] source,
        int sourceCols, int sourceOffset, double[] dest, Complex* target, long n)
    {
        int s2 = layout.SetOfMask[a ^ b];
        if (s2 < 0) return; // lit set outside the component: its projection is zero
        var set2 = layout.Sets[s2];
        int i1 = set2.Spin.RankOf[set2.PackLit(a)], i2 = set2.Eta.RankOf[set2.PackDark(a)];
        int ns = set2.Spin.Count, ne = set2.Eta.Count, cols2 = ns * ne;
        for (int u = 0; u < ns; u++)
        {
            double gsu = set2.Gs[i1 * ns + u];
            for (int v = 0; v < ne; v++) dest[u * ne + v] = gsu * set2.Ge[i2 * ne + v];
        }
        for (int y = 0; y < sourceCols; y++)
        {
            double coef = amp * source[y];
            if (coef == 0.0) continue;
            var column = (double*)(target + (sourceOffset + y) * n + set2.Offset);
            for (int x = 0; x < cols2; x++) column[2 * x + 1] -= coef * dest[x];
        }
    }

    private static bool HopAllowed(int x, int pair)
    {
        int bits = x & pair;
        return bits != 0 && bits != pair;
    }

    private static int HopBond(int x, int y, int N)
    {
        int diff = x ^ y;
        for (int bond = 0; bond < N - 1; bond++)
        {
            int pair = (1 << (N - 1 - bond)) | (1 << (N - 2 - bond));
            if (diff == pair) return HopAllowed(x, pair) ? bond : -1;
        }
        return -1;
    }

    private static int Validate(IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        if (hops is null) throw new ArgumentNullException(nameof(hops));
        if (gammas is null) throw new ArgumentNullException(nameof(gammas));
        int N = gammas.Count;
        if (N < 2 || N > 16) throw new ArgumentOutOfRangeException(nameof(gammas), N, "N must be in 2..16.");
        if (hops.Count != N - 1) throw new ArgumentException($"hops has {hops.Count} entries, expected N − 1 = {N - 1}.", nameof(hops));
        if (hops.Any(h => !double.IsFinite(h)) || gammas.Any(x => !double.IsFinite(x)))
            throw new ArgumentException("hops and rates must be finite.");
        return N;
    }

    private static long Binomial(int n, int k)
    {
        if (k < 0 || k > n) return 0;
        long r = 1;
        for (int i = 1; i <= k; i++) r = r * (n - k + i) / i;
        return r;
    }

    // ------------------------------------------------------------------ the basis

    /// <summary>The highest-weight vectors of spin twoJ/2 among n spins one half (weight m = j):
    /// the kernel of the plain raising sum Σσ⁺ on the configurations with (n + 2j)/2 spins up, read
    /// as the eigenvectors of R ᵀR with eigenvalue 0 (the others are at least 1). Configuration bit i
    /// is spin i up. Real and orthonormal; Count = m_n(j).</summary>
    internal sealed class HighestWeight
    {
        public int[] Configs = Array.Empty<int>();
        public int[] RankOf = Array.Empty<int>();
        public double[] Vectors = Array.Empty<double>(); // Configs.Length × Count, row-major
        public int Count;

        private static readonly ConcurrentDictionary<(int, int), HighestWeight> Cache = new();

        public static HighestWeight Get(int n, int twoJ) => Cache.GetOrAdd((n, twoJ), key => Build(key.Item1, key.Item2));

        private static HighestWeight Build(int n, int twoJ)
        {
            var hw = new HighestWeight { RankOf = Enumerable.Repeat(-1, 1 << n).ToArray() };
            long expected = SpinMultiplicity(n, twoJ);
            if (expected == 0) return hw;
            int up = (n + twoJ) / 2;
            hw.Configs = Enumerable.Range(0, 1 << n).Where(c => BitOperations.PopCount((uint)c) == up).ToArray();
            for (int i = 0; i < hw.Configs.Length; i++) hw.RankOf[hw.Configs[i]] = i;
            int rows = hw.Configs.Length;
            var gram = new double[rows, rows];
            // (RᵀR)[c, c′] = number of k, k′ with c + e_k = c′ + e_k′
            var above = new Dictionary<int, List<int>>();
            for (int i = 0; i < rows; i++)
                for (int k = 0; k < n; k++)
                    if (((hw.Configs[i] >> k) & 1) == 0)
                    {
                        int raised = hw.Configs[i] | (1 << k);
                        if (!above.TryGetValue(raised, out var list)) above[raised] = list = new List<int>();
                        list.Add(i);
                    }
            foreach (var list in above.Values)
                foreach (int i in list)
                    foreach (int j in list)
                        gram[i, j] += 1.0;
            var evd = Matrix<double>.Build.DenseOfArray(gram).Evd(Symmetricity.Symmetric);
            var keep = Enumerable.Range(0, rows).Where(i => evd.EigenValues[i].Real < 0.5).ToArray();
            if (keep.Length != expected)
                throw new InvalidOperationException(
                    $"highest-weight count {keep.Length} at n = {n}, 2j = {twoJ}, expected m_n(j) = {expected}.");
            hw.Count = keep.Length;
            hw.Vectors = new double[rows * hw.Count];
            for (int r = 0; r < rows; r++)
                for (int c = 0; c < hw.Count; c++)
                    hw.Vectors[r * hw.Count + c] = evd.EigenVectors[r, keep[c]];
            return hw;
        }
    }

    /// <summary>One lit set S of a component: its spin factor (on the lit sites, in increasing site
    /// order) and η factor (on the dark sites), each gauged by S, and the first column it owns.</summary>
    internal sealed class LitSet
    {
        public int Mask;          // site l on bit N − 1 − l
        public int[] LitBits = Array.Empty<int>();   // bit positions of the lit sites, increasing site order
        public int[] DarkBits = Array.Empty<int>();
        public HighestWeight Spin = null!, Eta = null!;
        public double[] Gs = Array.Empty<double>(), Ge = Array.Empty<double>();
        public int Offset;

        public int PackLit(int a) => Pack(a, LitBits);
        public int PackDark(int a) => Pack(a, DarkBits);

        private static int Pack(int a, int[] bits)
        {
            int c = 0;
            for (int i = 0; i < bits.Length; i++) c |= ((a >> bits[i]) & 1) << i;
            return c;
        }

        /// <summary>ρ = |a⟩⟨b| of the local configurations: a lit site up is ket 1, bra 0; a dark
        /// site up is ket and bra 1.</summary>
        public (int A, int B) State(int i1, int i2)
        {
            int c1 = Spin.Configs[i1], c2 = Eta.Configs[i2], a = 0, b = 0;
            for (int i = 0; i < LitBits.Length; i++)
            {
                if (((c1 >> i) & 1) != 0) a |= 1 << LitBits[i];
                else b |= 1 << LitBits[i];
            }
            for (int i = 0; i < DarkBits.Length; i++)
                if (((c2 >> i) & 1) != 0) { a |= 1 << DarkBits[i]; b |= 1 << DarkBits[i]; }
            return (a, b);
        }
    }

    internal sealed class ComponentLayout
    {
        public int N, TwoJEta, TwoJSpin, KetPopcount, BraPopcount, Dimension, MaxColumnsPerSet;
        public LitSet[] Sets = Array.Empty<LitSet>();
        public int[] SetOfMask = Array.Empty<int>();

        public static ComponentLayout Build(int N, int twoJEta, int twoJSpin)
        {
            if (((twoJEta + twoJSpin - N) & 1) != 0 || twoJEta + twoJSpin > N || twoJEta < 0 || twoJSpin < 0)
                throw new ArgumentException($"no component (2j_η, 2j_spin) = ({twoJEta}, {twoJSpin}) at N = {N}.");
            var layout = new ComponentLayout
            {
                N = N, TwoJEta = twoJEta, TwoJSpin = twoJSpin,
                KetPopcount = (N + twoJEta + twoJSpin) / 2, BraPopcount = (N + twoJEta - twoJSpin) / 2,
                SetOfMask = Enumerable.Repeat(-1, 1 << N).ToArray(),
            };
            var sets = new List<LitSet>();
            int offset = 0;
            for (int k = 0; k <= N; k++)
            {
                var spin = HighestWeight.Get(k, twoJSpin);
                var eta = HighestWeight.Get(N - k, twoJEta);
                if (spin.Count == 0 || eta.Count == 0) continue;
                for (int mask = 0; mask < 1 << N; mask++)
                {
                    if (BitOperations.PopCount((uint)mask) != k) continue;
                    var set = new LitSet { Mask = mask, Spin = spin, Eta = eta, Offset = offset };
                    var lit = new List<int>(); var dark = new List<int>();
                    for (int l = 0; l < N; l++)
                        (((mask >> (N - 1 - l)) & 1) != 0 ? lit : dark).Add(N - 1 - l);
                    set.LitBits = lit.ToArray();
                    set.DarkBits = dark.ToArray();
                    // gauges: lit site S[i] (site l = N − 1 − bit) up gets (−1)^(l + i); dark site up gets
                    // (−1)^(lit sites below it)
                    set.Gs = new double[spin.Vectors.Length];
                    for (int r = 0; r < spin.Configs.Length; r++)
                    {
                        int sign = 1;
                        for (int i = 0; i < k; i++)
                            if (((spin.Configs[r] >> i) & 1) != 0 && (((N - 1 - set.LitBits[i]) + i) & 1) != 0) sign = -sign;
                        for (int c = 0; c < spin.Count; c++) set.Gs[r * spin.Count + c] = sign * spin.Vectors[r * spin.Count + c];
                    }
                    set.Ge = new double[eta.Vectors.Length];
                    for (int r = 0; r < eta.Configs.Length; r++)
                    {
                        int sign = 1;
                        for (int i = 0; i < set.DarkBits.Length; i++)
                        {
                            if (((eta.Configs[r] >> i) & 1) == 0) continue;
                            int site = N - 1 - set.DarkBits[i], below = 0;
                            foreach (int lb in set.LitBits) if (N - 1 - lb < site) below++;
                            if ((below & 1) != 0) sign = -sign;
                        }
                        for (int c = 0; c < eta.Count; c++) set.Ge[r * eta.Count + c] = sign * eta.Vectors[r * eta.Count + c];
                    }
                    layout.SetOfMask[mask] = sets.Count;
                    sets.Add(set);
                    offset += spin.Count * eta.Count;
                    layout.MaxColumnsPerSet = Math.Max(layout.MaxColumnsPerSet, spin.Count * eta.Count);
                }
            }
            layout.Sets = sets.ToArray();
            layout.Dimension = offset;
            return layout;
        }
    }

    /// <summary>Bytes the solves may hold at once: a solve waits until its matrix fits. The caller
    /// refuses a matrix larger than the whole budget, so a solve that finds nothing else running
    /// always fits.</summary>
    private sealed class ByteBudget
    {
        private readonly object _gate = new();
        private readonly long _total;
        private long _free;
        private int _active;
        public long PeakBytes { get; private set; }
        public int Waits { get; private set; }
        public ByteBudget(long total) => _free = _total = total;

        public void Acquire(long bytes)
        {
            lock (_gate)
            {
                if (_active > 0 && bytes > _free) Waits++;
                while (_active > 0 && bytes > _free) Monitor.Wait(_gate);
                _free -= bytes;
                _active++;
                PeakBytes = Math.Max(PeakBytes, _total - _free);
            }
        }

        public void Release(long bytes)
        {
            lock (_gate)
            {
                _free += bytes;
                _active--;
                Monitor.PulseAll(_gate);
            }
        }
    }
}
