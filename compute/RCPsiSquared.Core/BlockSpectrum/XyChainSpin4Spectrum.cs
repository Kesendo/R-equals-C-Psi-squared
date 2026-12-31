using System.Collections.Concurrent;
using System.Diagnostics;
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
/// basis vectors' configurations. On the complex route the dense component matrix goes to zgeev
/// without eigenvectors (<see cref="MklDirect.EigenvaluesOnlyNative"/>, ILP64 above 46 340 rows); the
/// real routes below use dgeev, and the complex half zgeev again.</para>
///
/// <para><b>The real form (F151).</b> On a coherence block the staggered sign 𝒟 = (−1)^(σ(a) + σ(b)),
/// σ the sum of the occupied site indices, gives 𝒟·L·𝒟 = conj L for real nearest-neighbour hopping
/// (docs/ANALYTICAL_FORMULAS.md F151, stated and live at uniform hopping and γ = 1). Its argument
/// carries to every hop and rate profile: a hop moves σ on one side by ±1 whatever its amplitude, and
/// a sign diagonal leaves the real diagonal of rates alone; the profile runs measure that wider scope.
/// On a component's basis 𝒟 is one sign per lit set, (−1) to the sum of its lit site indices, since a
/// dark site is occupied on both sides or on neither. Every hop flips the parity of that sum (a moved
/// light changes it by ±1, a pair created or removed at bond b by ±(2b + 1)), so A joins only sets of
/// opposite parity, and with G the diagonal of i on the odd sets and 1 on the even ones, G·(D − i·A)·G⁻¹
/// is real: the odd sets' rows are multiplied by i and their columns by −i, so an entry −i·A becomes +A
/// where the row's set is odd and −A where the column's is. The real matrix goes to dgeev
/// (<see cref="MklDirect.RealEigenvaluesOnlyNative"/>), with half the memory of the complex one.</para>
///
/// <para><b>The reflection inside a component.</b> Where hops and rates read the same from both ends
/// (compared with ==), the site reflection R commutes with L and with both ladders up to a sign fixed
/// by the block, so it keeps every component. Its lit sets fall into mirror pairs and palindromic sets.
/// The basis of a pair's second set is taken as the reflection's image of its first's: the first
/// set's gauged coefficients carried over to the configurations of both factors read in reverse site
/// order, so that R, which also carries the Jordan-Wigner gauge's signs, swaps the pair's columns; on
/// a palindromic set R acts on each factor separately (M = Cᵀ·P·C with C a factor's gauged
/// coefficients and P the reversal of its configurations) and is diagonalized there. The two halves are
/// assembled straight from the raw hop blocks of the sets that own adapted columns, the full component
/// never formed. F151's gauge commutes with R exactly when (p + q)(N − 1) is even, p + q = N + 2j_η in
/// the highest-weight block: always at odd N, and at even N for 2j_η even. There the two halves are
/// real and are solved apart, one after the other. Where it anticommutes, F151 closes the pair, the
/// spectrum of one R-sector being the conjugate of the other's. Inside a component: the sum of a lit
/// set's site indices and that of its mirror have opposite parities, so no lit set is palindromic and
/// the halves have n/2 rows each; 𝒟, (−1) to that sum on every set (G², G the real form's gauge),
/// gives 𝒟·L·𝒟 = conj L and anticommutes with R, so it carries the R = +1 half onto the R = −1 half
/// with the conjugate: L₋ = s·conj(L₊)·s, s the sign of each pair's first set. The R = +1 half is then
/// solved complex and without the gauge, and the other half's spectrum is its conjugate.</para>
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
/// 853 776; on mirror-symmetric inputs every component is solved as two real halves at odd N, and at
/// even N those with 2j_η odd as one complex half and the others as two real halves. A solve
/// holds 16·n² bytes on the complex route, 8·n² on the real one, 8·max(n₊², n₋²) on the reflected one and
/// 16·(n/2)² on the complex half.
/// Solves run largest first, Outer of them at a time with the cores shared out as on the block path
/// (<see cref="BlockSolveParallelism"/>), and no more at once than fit a memory budget: by default seven
/// tenths of the physical memory the runtime reports, which does not see what other processes hold. A
/// solve larger than the whole budget is refused before anything is solved. A callback
/// (<see cref="Options.OnComponent"/>) receives each component as soon as its solve ends, so a long run
/// cut short keeps what it has.</para>
///
/// <para><b>Scope.</b> H = Σ_b t_b·(|x′⟩⟨x| for every x whose sites b, b + 1 differ, x′ with them
/// swapped): an open chain with real nearest-neighbour hopping of any profile, zeros included, no
/// field and no ZZ (<see cref="TryReadHops"/>, exact on every entry); Z dephasing at any rates. The
/// Heisenberg and XXZ chains are outside it: ZZ breaks both ladders. Same conventions as
/// <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>: ρ = |a⟩⟨b| at flat a·2^N + b, site l on bit
/// N − 1 − l, L(ρ) = −i[H, ρ] + Σ_l γ_l (Z_l ρ Z_l − ρ).</para></summary>
public static class XyChainSpin4Spectrum
{
    /// <summary>How a component is solved: on its complex matrix D − i·A; on the real matrix F151's
    /// gauge makes of it (class summary, half the memory, the real eigensolver); on the two real
    /// halves the site reflection splits it into, where hops and rates are mirror-symmetric and the
    /// gauge commutes with the reflection; or, where they are mirror-symmetric and the gauge
    /// anticommutes with it, on one complex half, the other half's spectrum being its conjugate.</summary>
    public enum Route { Complex, Real, RealReflected, ComplexHalf }

    /// <summary>One component of the two SU(2)s: twice its two spins, its dimension (rows of the
    /// matrix solved), its multiplicity in the whole spectrum, its eigenvalues, whether they were
    /// read off its fold partner rather than solved, and the route that solved them.</summary>
    public sealed record Component(int TwoJEta, int TwoJSpin, int Dimension, int Multiplicity,
        Complex[] Eigenvalues, bool FromFold, Route Route);

    /// <summary>Options of <see cref="ComputeComponents(IReadOnlyList{double}, IReadOnlyList{double}, Options)"/>:
    /// the memory budget (default seven tenths of physical memory), a route forced on every component
    /// (default: on mirror-symmetric inputs the reflection's routes, else the real form; a forced
    /// reflected route, RealReflected or ComplexHalf, takes the real halves where F151's gauge commutes
    /// with the reflection and the complex half where it anticommutes, and is refused with an
    /// <see cref="ArgumentException"/> on inputs that are not mirror-symmetric), a log line per solve, and a
    /// callback on every finished component and on its fold partner, called on the solving thread as
    /// soon as the solve ends, so a long run can keep what it has.</summary>
    public sealed record Options(long? MemoryBudgetBytes = null, Route? ForceRoute = null,
        Action<string>? Log = null, Action<Component>? OnComponent = null);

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
        ComputeComponents(hops, gammaPerSite, useFold: true, new Options(Log: log));

    /// <summary>As above with an explicit budget for the dense matrices held at once; throws
    /// <see cref="InvalidOperationException"/> before solving anything when one solve alone exceeds it.</summary>
    public static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, long memoryBudgetBytes, Action<string>? log = null) =>
        ComputeComponents(hops, gammaPerSite, useFold: true, new Options(MemoryBudgetBytes: memoryBudgetBytes, Log: log));

    /// <summary>As above with every option (<see cref="Options"/>).</summary>
    public static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, Options options) =>
        ComputeComponents(hops, gammaPerSite, useFold: true, options);

    /// <summary><paramref name="useFold"/> false solves every component, so the tests can set the
    /// fold beside the solve.</summary>
    internal static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, bool useFold, long memoryBudgetBytes, Action<string>? log) =>
        ComputeComponents(hops, gammaPerSite, useFold, new Options(MemoryBudgetBytes: memoryBudgetBytes, Log: log));

    internal static IReadOnlyList<Component> ComputeComponents(IReadOnlyList<double> hops,
        IReadOnlyList<double> gammaPerSite, bool useFold, Options options)
    {
        if (options is null) throw new ArgumentNullException(nameof(options));
        int N = Validate(hops, gammaPerSite);
        MathNetSetup.EnsureInitialized();
        double sigma = gammaPerSite.Sum();
        bool mirror = IsMirrorSymmetric(hops, gammaPerSite);
        if ((options.ForceRoute is Route.RealReflected or Route.ComplexHalf) && !mirror)
            throw new ArgumentException("the reflected routes need mirror-symmetric hops and rates, compared with ==.", nameof(options));
        var labels = Components(N);
        var byLabel = labels.ToDictionary(c => (c.TwoJEta, c.TwoJSpin));
        var toSolve = labels.Where(c => !useFold || c.TwoJEta <= c.TwoJSpin).ToList();

        // A plan per solve: the route, the basis, and the bytes its dense matrices hold.
        var plans = new ConcurrentDictionary<(int, int), (Route Route, ComponentLayout Layout, long Bytes)>();
        Parallel.ForEach(toSolve, c =>
        {
            var route = options.ForceRoute ?? (mirror ? Route.RealReflected : Route.Real);
            // the reflection's two routes: the real halves where F151's gauge commutes with it, and
            // where it anticommutes one complex half, the halves' spectra being each other's conjugates
            if (route is Route.RealReflected or Route.ComplexHalf)
                route = GaugeCommutesWithReflection(N, c.TwoJEta) ? Route.RealReflected : Route.ComplexHalf;
            var layout = ComponentLayout.Build(N, c.TwoJEta, c.TwoJSpin, reflected: route is Route.RealReflected or Route.ComplexHalf);
            long n = layout.Dimension;
            long bytes = route switch
            {
                Route.Complex => 16L * n * n,
                Route.Real => 8L * n * n,
                Route.RealReflected => 8L * Math.Max((long)layout.NPlus * layout.NPlus, (long)layout.NMinus * layout.NMinus),
                _ => 16L * layout.NPlus * layout.NPlus,
            };
            plans[(c.TwoJEta, c.TwoJSpin)] = (route, layout, bytes);
        });
        long budgetBytes = options.MemoryBudgetBytes ?? DefaultMemoryBudgetBytes();
        var order = toSolve.OrderByDescending(c => plans[(c.TwoJEta, c.TwoJSpin)].Bytes).ToList();
        var first = order[0];
        long largestBytes = plans[(first.TwoJEta, first.TwoJSpin)].Bytes;
        if (largestBytes > budgetBytes)
            throw new InvalidOperationException(
                $"the largest solve at N = {N}, the component ({first.TwoJEta}/2, {first.TwoJSpin}/2) of {first.Dimension} rows " +
                $"on the route {plans[(first.TwoJEta, first.TwoJSpin)].Route}, holds {largestBytes:N0} bytes, more than the memory budget of {budgetBytes:N0} bytes.");

        var solved = new ConcurrentDictionary<(int, int), (Complex[] Values, Route Route)>();
        var budget = new ByteBudget(budgetBytes);
        _lastBudget = budget;
        int outer = BlockSolveParallelism.Outer;
        var po = new ParallelOptions { MaxDegreeOfParallelism = outer };
        using (BlockSolveParallelism.LeaseSolveThreads(outer))
        {
            Parallel.ForEach(
                Partitioner.Create(order, EnumerablePartitionerOptions.NoBuffering),
                po,
                c =>
                {
                    var plan = plans[(c.TwoJEta, c.TwoJSpin)];
                    budget.Acquire(plan.Bytes);
                    Complex[] values;
                    double fillSeconds;
                    var sw = Stopwatch.StartNew();
                    try { values = Solve(plan.Route, plan.Layout, hops, gammaPerSite, out fillSeconds); }
                    finally { budget.Release(plan.Bytes); }
                    solved[(c.TwoJEta, c.TwoJSpin)] = (values, plan.Route);
                    string halves = plan.Route switch
                    {
                        Route.RealReflected => $" ({plan.Layout.NPlus} + {plan.Layout.NMinus})",
                        Route.ComplexHalf => $" ({plan.Layout.NPlus}, the other half its conjugate)",
                        _ => "",
                    };
                    options.Log?.Invoke($"component ({c.TwoJEta}/2, {c.TwoJSpin}/2): {c.Dimension} rows, {plan.Route}{halves}, " +
                                        $"in {sw.Elapsed.TotalSeconds:F1} s (matrix {fillSeconds:F1} s, the rest the eigensolve)");
                    if (options.OnComponent is { } emit)
                    {
                        emit(new Component(c.TwoJEta, c.TwoJSpin, c.Dimension, c.Multiplicity, values, FromFold: false, plan.Route));
                        if (useFold && c.TwoJEta < c.TwoJSpin)
                        {
                            var partner = byLabel[(c.TwoJSpin, c.TwoJEta)];
                            emit(new Component(partner.TwoJEta, partner.TwoJSpin, partner.Dimension, partner.Multiplicity,
                                Fold(values, sigma), FromFold: true, plan.Route));
                        }
                    }
                });
        }

        var result = new List<Component>(labels.Count);
        foreach (var c in labels)
        {
            if (solved.TryGetValue((c.TwoJEta, c.TwoJSpin), out var own))
                result.Add(new Component(c.TwoJEta, c.TwoJSpin, c.Dimension, c.Multiplicity, own.Values, FromFold: false, own.Route));
            else
            {
                var partner = solved[(c.TwoJSpin, c.TwoJEta)];
                result.Add(new Component(c.TwoJEta, c.TwoJSpin, c.Dimension, c.Multiplicity, Fold(partner.Values, sigma), FromFold: true, partner.Route));
            }
        }
        return result;
    }

    private static Complex[] Fold(Complex[] values, double sigma)
    {
        var folded = new Complex[values.Length];
        for (int i = 0; i < values.Length; i++) folded[i] = -2.0 * sigma - values[i];
        return folded;
    }

    /// <summary>True when hops and rates read the same from both ends, entry by entry with ==: the site
    /// reflection l ↦ N − 1 − l then commutes with L.</summary>
    internal static bool IsMirrorSymmetric(IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        int N = gammas.Count;
        for (int b = 0; b < N - 1; b++) if (hops[b] != hops[N - 2 - b]) return false;
        for (int l = 0; l < N; l++) if (gammas[l] != gammas[N - 1 - l]) return false;
        return true;
    }

    /// <summary>F151's criterion read on a component's highest-weight block, ket and bra popcounts
    /// summing to N + 2j_η: the gauge commutes with the site reflection iff (N + 2j_η)(N − 1) is even
    /// (always at odd N).</summary>
    internal static bool GaugeCommutesWithReflection(int N, int twoJEta) => ((N + twoJEta) * (N - 1)) % 2 == 0;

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

    private static unsafe Complex[] Solve(Route route, ComponentLayout layout, IReadOnlyList<double> hops,
        IReadOnlyList<double> gammas, out double fillSeconds)
    {
        fillSeconds = 0;
        int n = layout.Dimension;
        if (n == 0) return Array.Empty<Complex>();
        var sw = Stopwatch.StartNew();
        switch (route)
        {
            case Route.Complex:
            {
                var ptr = (Complex*)NativeMemory.AllocZeroed((nuint)((long)n * n * 16L));
                try
                {
                    Fill(layout, hops, gammas, ptr);
                    fillSeconds = sw.Elapsed.TotalSeconds;
                    return MklDirect.EigenvaluesOnlyNative((IntPtr)ptr, n);
                }
                finally { NativeMemory.Free(ptr); }
            }
            case Route.Real:
            {
                var ptr = (double*)NativeMemory.AllocZeroed((nuint)((long)n * n * 8L));
                try
                {
                    FillReal(layout, hops, gammas, ptr);
                    fillSeconds = sw.Elapsed.TotalSeconds;
                    return MklDirect.RealEigenvaluesOnlyNative((IntPtr)ptr, n);
                }
                finally { NativeMemory.Free(ptr); }
            }
            case Route.RealReflected:
            {
                // the halves one after the other, so the solve holds the larger alone
                int np = layout.NPlus, nm = layout.NMinus;
                var all = new Complex[np + nm];
                for (int half = 0; half < 2; half++)
                {
                    int nh = half == 0 ? np : nm;
                    var m = (double*)NativeMemory.AllocZeroed((nuint)Math.Max(8L, (long)nh * nh * 8L));
                    try
                    {
                        var fill = Stopwatch.StartNew();
                        FillReflected(layout, hops, gammas, half == 0 ? m : null, half == 0 ? null : m);
                        fillSeconds += fill.Elapsed.TotalSeconds;
                        MklDirect.RealEigenvaluesOnlyNative((IntPtr)m, nh).CopyTo(all, half == 0 ? 0 : np);
                    }
                    finally { NativeMemory.Free(m); }
                }
                return all;
            }
            default:
            {
                int nh = layout.NPlus;
                var plus = (Complex*)NativeMemory.AllocZeroed((nuint)Math.Max(16L, (long)nh * nh * 16L));
                try
                {
                    FillComplexHalves(layout, hops, gammas, plus, null);
                    fillSeconds = sw.Elapsed.TotalSeconds;
                    var half = MklDirect.EigenvaluesOnlyNative((IntPtr)plus, nh);
                    var all = new Complex[2 * half.Length];
                    for (int i = 0; i < half.Length; i++)
                    {
                        all[i] = half[i];
                        all[half.Length + i] = Complex.Conjugate(half[i]);
                    }
                    return all;
                }
                finally { NativeMemory.Free(plus); }
            }
        }
    }

    /// <summary>The real matrix F151's gauge makes of the component, column-major, on a managed array:
    /// for the tests.</summary>
    internal static unsafe double[] RealComponentMatrixColumnMajor(int N, int twoJEta, int twoJSpin,
        IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        Validate(hops, gammas);
        var layout = ComponentLayout.Build(N, twoJEta, twoJSpin);
        var m = new double[(long)layout.Dimension * layout.Dimension];
        fixed (double* p = m) FillReal(layout, hops, gammas, p);
        return m;
    }

    /// <summary>The two real halves the site reflection splits the component into, column-major, on
    /// managed arrays: for the tests. Needs mirror-symmetric hops and rates and F151's commuting case.</summary>
    internal static unsafe (double[] Plus, int NPlus, double[] Minus, int NMinus) ReflectedHalvesColumnMajor(
        int N, int twoJEta, int twoJSpin, IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        Validate(hops, gammas);
        if (!IsMirrorSymmetric(hops, gammas) || !GaugeCommutesWithReflection(N, twoJEta))
            throw new ArgumentException("the reflected halves need mirror-symmetric hops and rates and F151's commuting case.");
        var layout = ComponentLayout.Build(N, twoJEta, twoJSpin, reflected: true);
        var plus = new double[(long)layout.NPlus * layout.NPlus];
        var minus = new double[(long)layout.NMinus * layout.NMinus];
        fixed (double* pp = plus, pm = minus) FillReflected(layout, hops, gammas, pp, pm);
        return (plus, layout.NPlus, minus, layout.NMinus);
    }

    /// <summary>Both complex halves of the component under the site reflection, column-major, on managed
    /// arrays: for the tests. Needs mirror-symmetric hops and rates and F151's anticommuting case.</summary>
    internal static unsafe (Complex[] Plus, Complex[] Minus, int Rows) ComplexHalvesColumnMajor(
        int N, int twoJEta, int twoJSpin, IReadOnlyList<double> hops, IReadOnlyList<double> gammas)
    {
        Validate(hops, gammas);
        if (!IsMirrorSymmetric(hops, gammas) || GaugeCommutesWithReflection(N, twoJEta))
            throw new ArgumentException("the complex halves need mirror-symmetric hops and rates and F151's anticommuting case.");
        var layout = ComponentLayout.Build(N, twoJEta, twoJSpin, reflected: true);
        var plus = new Complex[(long)layout.NPlus * layout.NPlus];
        var minus = new Complex[(long)layout.NMinus * layout.NMinus];
        fixed (Complex* pp = plus, pm = minus) FillComplexHalves(layout, hops, gammas, pp, pm);
        return (plus, minus, layout.NPlus);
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

    private static double Rate(LitSet set, double[] g, int N)
    {
        double rate = 0;
        for (int l = 0; l < N; l++) if (((set.Mask >> (N - 1 - l)) & 1) != 0) rate += g[l];
        return rate;
    }

    /// <summary>The component matrix in F151's gauge, G·(D − i·A)·G⁻¹ with G = i on the lit sets whose
    /// lit site indices sum to an odd number (class summary). Every hop flips the parity of that sum, so
    /// an entry −i·A becomes +A when its row belongs to an odd set and −A when its column does, and the
    /// matrix is real. The same accumulation as <see cref="Fill"/>, sign for sign, so
    /// each entry is ± the imaginary part Fill writes, bit for bit.</summary>
    private static unsafe void FillReal(ComponentLayout layout, IReadOnlyList<double> hops, IReadOnlyList<double> gammas, double* target)
    {
        int N = layout.N;
        long n = layout.Dimension;
        var t = hops.ToArray();
        var g = gammas.ToArray();
        Parallel.For(0, layout.Sets.Length, s =>
        {
            var set = layout.Sets[s];
            int ns = set.Spin.Count, ne = set.Eta.Count, cols = ns * ne;
            double rate = Rate(set, g, N);
            for (int y = 0; y < cols; y++)
            {
                long col = set.Offset + y;
                target[col * n + col] = -2.0 * rate;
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
                        if (HopAllowed(a, pair)) AccumulateReal(layout, a ^ pair, b, t[bond], source, cols, set.Offset, dest, target, n);
                        if (HopAllowed(b, pair)) AccumulateReal(layout, a, b ^ pair, -t[bond], source, cols, set.Offset, dest, target, n);
                    }
                }
        });
    }

    private static unsafe void AccumulateReal(ComponentLayout layout, int a, int b, double amp, double[] source,
        int sourceCols, int sourceOffset, double[] dest, double* target, long n)
    {
        int s2 = layout.SetOfMask[a ^ b];
        if (s2 < 0) return;
        var set2 = layout.Sets[s2];
        int i1 = set2.Spin.RankOf[set2.PackLit(a)], i2 = set2.Eta.RankOf[set2.PackDark(a)];
        int ns = set2.Spin.Count, ne = set2.Eta.Count, cols2 = ns * ne;
        for (int u = 0; u < ns; u++)
        {
            double gsu = set2.Gs[i1 * ns + u];
            for (int v = 0; v < ne; v++) dest[u * ne + v] = gsu * set2.Ge[i2 * ne + v];
        }
        double sign = set2.Parity != 0 ? 1.0 : -1.0;
        for (int y = 0; y < sourceCols; y++)
        {
            double coef = amp * source[y];
            if (coef == 0.0) continue;
            double* column = target + (sourceOffset + y) * n + set2.Offset;
            if (sign > 0) for (int x = 0; x < cols2; x++) column[x] += coef * dest[x];
            else for (int x = 0; x < cols2; x++) column[x] -= coef * dest[x];
        }
    }

    /// <summary>The raw block A[(T, x), (S, y)] of H⊗1 − 1⊗Hᵀ between the columns of the source set
    /// and each lit set T one hop away, row-major [x·cols(S) + y], in the bases the layout carries.</summary>
    private static Dictionary<int, double[]> RawBlocks(ComponentLayout layout, LitSet set, double[] t)
    {
        int N = layout.N, ns = set.Spin.Count, ne = set.Eta.Count, cols = ns * ne;
        var blocks = new Dictionary<int, double[]>();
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
                    if (HopAllowed(a, pair)) AccumulateRaw(layout, a ^ pair, b, t[bond], source, cols, dest, blocks);
                    if (HopAllowed(b, pair)) AccumulateRaw(layout, a, b ^ pair, -t[bond], source, cols, dest, blocks);
                }
            }
        return blocks;
    }

    private static void AccumulateRaw(ComponentLayout layout, int a, int b, double amp, double[] source, int sourceCols,
        double[] dest, Dictionary<int, double[]> blocks)
    {
        int s2 = layout.SetOfMask[a ^ b];
        if (s2 < 0) return;
        var set2 = layout.Sets[s2];
        int i1 = set2.Spin.RankOf[set2.PackLit(a)], i2 = set2.Eta.RankOf[set2.PackDark(a)];
        int ns = set2.Spin.Count, ne = set2.Eta.Count, cols2 = ns * ne;
        for (int u = 0; u < ns; u++)
        {
            double gsu = set2.Gs[i1 * ns + u];
            for (int v = 0; v < ne; v++) dest[u * ne + v] = gsu * set2.Ge[i2 * ne + v];
        }
        if (!blocks.TryGetValue(s2, out var block)) blocks[s2] = block = new double[cols2 * sourceCols];
        for (int x = 0; x < cols2; x++)
        {
            double dx = amp * dest[x];
            if (dx == 0.0) continue;
            int row = x * sourceCols;
            for (int y = 0; y < sourceCols; y++) block[row + y] += dx * source[y];
        }
    }

    /// <summary>The coordinates of a vector over a palindromic set's raw columns on that set's
    /// reflection-adapted columns of one sign: Σ_{u,v} Us[u, i]·Ue[v, j]·a[u·ne + v] for each (i, j) of
    /// the sign, returned against its index within the half.</summary>
    private static void ProjectOntoFixed(LitSet T, Func<int, double> a, int sign, Action<int, double> add)
    {
        int ns = T.Spin.Count, ne = T.Eta.Count;
        var tmp = new double[ns * ne]; // tmp[i·ne + v] = Σ_u Us[u, i]·a[u·ne + v]
        for (int u = 0; u < ns; u++)
            for (int v = 0; v < ne; v++)
            {
                double av = a(u * ne + v);
                if (av == 0.0) continue;
                for (int i = 0; i < ns; i++) tmp[i * ne + v] += T.Us[u * ns + i] * av;
            }
        for (int i = 0; i < ns; i++)
            for (int j = 0; j < ne; j++)
            {
                if (T.SigmaS[i] * T.SigmaE[j] != sign) continue;
                double value = 0;
                for (int v = 0; v < ne; v++) value += tmp[i * ne + v] * T.Ue[v * ne + j];
                add(T.AdaptedIndex[i * ne + j], value);
            }
    }

    /// <summary>The two halves of the component under the site reflection, in F151's gauge, written
    /// straight from the raw blocks of the sets that own adapted columns (a pair's first set and every
    /// palindromic set); the full component matrix is never formed. With e_±(S, y) = (c(S, y) ± c(RS, y))/√2
    /// for a pair, its second set's basis being the image of its first's, and the eigenvectors of the
    /// reflection on each factor for a palindromic set, L commuting with the reflection gives
    /// L_±[(T, x), (S, y)] = A[(T, x), (S, y)] ± A[(RT, x), (S, y)] between pairs, a factor √2 or 1/√2
    /// where one side is palindromic, and the gauge sign of the row's set on every hop term. Either
    /// target may be null, and its half is then not written.</summary>
    private static unsafe void FillReflected(ComponentLayout layout, IReadOnlyList<double> hops, IReadOnlyList<double> gammas,
        double* plus, double* minus)
    {
        int N = layout.N;
        long np = layout.NPlus, nm = layout.NMinus;
        var t = hops.ToArray();
        var g = gammas.ToArray();
        double sqrt2 = Math.Sqrt(2.0), invSqrt2 = 1.0 / Math.Sqrt(2.0);
        Parallel.For(0, layout.Sets.Length, s =>
        {
            var set = layout.Sets[s];
            if (set.Kind == SetKind.Partner) return;
            int ns = set.Spin.Count, ne = set.Eta.Count, cols = ns * ne;
            double diagonal = -2.0 * Rate(set, g, N);
            var blocks = RawBlocks(layout, set, t);
            for (int half = 0; half < 2; half++)
            {
                int sign = half == 0 ? 1 : -1;
                double* m = half == 0 ? plus : minus;
                if (m == null) continue;
                long nh = half == 0 ? np : nm;
                if (set.Kind == SetKind.Rep)
                {
                    int off = half == 0 ? set.OffPlus : set.OffMinus;
                    for (int y = 0; y < cols; y++) m[(off + y) * nh + off + y] += diagonal;
                    foreach (var (ti, block) in blocks)
                    {
                        var T = layout.Sets[ti];
                        double gauge = T.Parity != 0 ? 1.0 : -1.0;
                        int colsT = T.Spin.Count * T.Eta.Count;
                        if (T.Kind != SetKind.Fixed)
                        {
                            var T0 = T.Kind == SetKind.Rep ? T : layout.Sets[T.Mirror];
                            double f = (T.Kind == SetKind.Rep ? 1.0 : sign) * gauge;
                            int offT = half == 0 ? T0.OffPlus : T0.OffMinus;
                            for (int y = 0; y < cols; y++)
                            {
                                double* column = m + (off + y) * nh + offT;
                                for (int x = 0; x < colsT; x++) column[x] += f * block[x * cols + y];
                            }
                        }
                        else
                        {
                            int offT = half == 0 ? T.OffPlus : T.OffMinus;
                            for (int y = 0; y < cols; y++)
                            {
                                double* column = m + (off + y) * nh + offT;
                                int yy = y;
                                ProjectOntoFixed(T, x => block[x * cols + yy], sign, (row, value) => column[row] += sqrt2 * gauge * value);
                            }
                        }
                    }
                }
                else
                {
                    int offS = half == 0 ? set.OffPlus : set.OffMinus;
                    for (int i = 0; i < ns; i++)
                        for (int j = 0; j < ne; j++)
                        {
                            if (set.SigmaS[i] * set.SigmaE[j] != sign) continue;
                            long col = offS + set.AdaptedIndex[i * ne + j];
                            m[col * nh + col] += diagonal;
                            foreach (var (ti, block) in blocks)
                            {
                                var T = layout.Sets[ti];
                                double gauge = T.Parity != 0 ? 1.0 : -1.0;
                                int colsT = T.Spin.Count * T.Eta.Count;
                                // b[x] = Σ_{u,v} block[x, (u, v)]·Us[u, i]·Ue[v, j], the source's adapted column
                                var bvec = new double[colsT];
                                for (int x = 0; x < colsT; x++)
                                {
                                    double acc = 0;
                                    int row = x * cols;
                                    for (int u = 0; u < ns; u++)
                                    {
                                        double us = set.Us[u * ns + i];
                                        if (us == 0.0) continue;
                                        for (int v = 0; v < ne; v++) acc += block[row + u * ne + v] * us * set.Ue[v * ne + j];
                                    }
                                    bvec[x] = acc;
                                }
                                double* column = m + col * nh;
                                if (T.Kind != SetKind.Fixed)
                                {
                                    var T0 = T.Kind == SetKind.Rep ? T : layout.Sets[T.Mirror];
                                    double f = (T.Kind == SetKind.Rep ? 1.0 : sign) * gauge * invSqrt2;
                                    int offT = half == 0 ? T0.OffPlus : T0.OffMinus;
                                    for (int x = 0; x < colsT; x++) column[offT + x] += f * bvec[x];
                                }
                                else
                                {
                                    int offT = half == 0 ? T.OffPlus : T.OffMinus;
                                    ProjectOntoFixed(T, x => bvec[x], sign, (row, value) => column[offT + row] += gauge * value);
                                }
                            }
                        }
                }
            }
        });
    }

    /// <summary>The two halves of the component under the site reflection where F151's gauge
    /// anticommutes with it, complex and without the gauge: L_± = D − i·A_± in the pair basis
    /// e_±(S, y) = (c(S, y) ± c(RS, y))/√2, A_±[(T, x), (S, y)] = A[(T, x), (S, y)] ± A[(RT, x), (S, y)]
    /// (as in <see cref="FillReflected"/>, whose summary derives it). No lit set is palindromic there; one meeting the layout is a construction error.
    /// Either target may be null, and its half is then not written.</summary>
    private static unsafe void FillComplexHalves(ComponentLayout layout, IReadOnlyList<double> hops, IReadOnlyList<double> gammas,
        Complex* plus, Complex* minus)
    {
        int N = layout.N;
        long nh = layout.NPlus;
        if (layout.NMinus != nh) throw new InvalidOperationException("the complex halves need halves of one size.");
        var t = hops.ToArray();
        var g = gammas.ToArray();
        Parallel.For(0, layout.Sets.Length, s =>
        {
            var set = layout.Sets[s];
            if (set.Kind == SetKind.Partner) return;
            if (set.Kind == SetKind.Fixed)
                throw new InvalidOperationException("a palindromic lit set where F151's gauge anticommutes with the reflection.");
            int cols = set.Spin.Count * set.Eta.Count;
            double diagonal = -2.0 * Rate(set, g, N);
            var blocks = RawBlocks(layout, set, t);
            for (int half = 0; half < 2; half++)
            {
                var m = half == 0 ? plus : minus;
                if (m == null) continue;
                int sign = half == 0 ? 1 : -1;
                int off = half == 0 ? set.OffPlus : set.OffMinus;
                for (int y = 0; y < cols; y++) ((double*)(m + (off + y) * nh + off + y))[0] += diagonal;
                foreach (var (ti, block) in blocks)
                {
                    var T = layout.Sets[ti];
                    if (T.Kind == SetKind.Fixed)
                        throw new InvalidOperationException("a palindromic lit set where F151's gauge anticommutes with the reflection.");
                    var T0 = T.Kind == SetKind.Rep ? T : layout.Sets[T.Mirror];
                    double f = T.Kind == SetKind.Rep ? 1.0 : sign;
                    int offT = half == 0 ? T0.OffPlus : T0.OffMinus;
                    int colsT = T.Spin.Count * T.Eta.Count;
                    for (int y = 0; y < cols; y++)
                    {
                        var column = (double*)(m + (off + y) * nh + offT);
                        for (int x = 0; x < colsT; x++) column[2 * x + 1] -= f * block[x * cols + y];
                    }
                }
            }
        });
    }

    private static int ReverseBits(int x, int n)
    {
        int r = 0;
        for (int i = 0; i < n; i++) if (((x >> i) & 1) != 0) r |= 1 << (n - 1 - i);
        return r;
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

    internal enum SetKind { Rep, Partner, Fixed }

    /// <summary>One lit set S of a component: its spin factor (on the lit sites, in increasing site
    /// order) and η factor (on the dark sites), each gauged by S, and the first column it owns. On the
    /// reflected route also its place under the site reflection: the first set of a mirror pair (Rep),
    /// the second, whose basis is the image of its mirror's (Partner), or a palindromic set (Fixed),
    /// which carries the reflection's eigenvectors on each factor and its columns' places in the two
    /// halves.</summary>
    internal sealed class LitSet
    {
        public int Mask;          // site l on bit N − 1 − l
        public int[] LitBits = Array.Empty<int>();   // bit positions of the lit sites, increasing site order
        public int[] DarkBits = Array.Empty<int>();
        public HighestWeight Spin = null!, Eta = null!;
        public double[] Gs = Array.Empty<double>(), Ge = Array.Empty<double>();
        public int Offset;
        public int Parity;        // the sum of the lit site indices mod 2: F151's gauge on this set
        public SetKind Kind;
        public int Mirror = -1;   // the mirror set's index, on the reflected route
        public int OffPlus, OffMinus;
        public double[] Us = Array.Empty<double>(), Ue = Array.Empty<double>(); // Fixed: row-major eigenvectors
        public int[] SigmaS = Array.Empty<int>(), SigmaE = Array.Empty<int>();
        public int[] AdaptedIndex = Array.Empty<int>(); // Fixed: (i, j) ↦ its index within its half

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
        public int N, TwoJEta, TwoJSpin, KetPopcount, BraPopcount, Dimension, MaxColumnsPerSet, NPlus, NMinus;
        public bool Reflected;
        public LitSet[] Sets = Array.Empty<LitSet>();
        public int[] SetOfMask = Array.Empty<int>();

        public static ComponentLayout Build(int N, int twoJEta, int twoJSpin, bool reflected = false)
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
                    foreach (int lb in set.LitBits) set.Parity ^= (N - 1 - lb) & 1;
                    layout.SetOfMask[mask] = sets.Count;
                    sets.Add(set);
                    offset += spin.Count * eta.Count;
                    layout.MaxColumnsPerSet = Math.Max(layout.MaxColumnsPerSet, spin.Count * eta.Count);
                }
            }
            layout.Sets = sets.ToArray();
            layout.Dimension = offset;
            if (reflected) layout.Reflect();
            return layout;
        }

        /// <summary>The reflected route's layout: each lit set's mirror, a pair's second basis made the
        /// image of its first (the configurations read in reverse site order on both factors), the
        /// reflection diagonalized on each factor of a palindromic set, and every owning set's place in
        /// the two halves.</summary>
        private void Reflect()
        {
            Reflected = true;
            foreach (var set in Sets)
            {
                int mirrorMask = ReverseBits(set.Mask, N);
                int mi = SetOfMask[mirrorMask];
                if (mi < 0) throw new InvalidOperationException("the mirror of a lit set lies outside the component.");
                set.Mirror = mi;
                set.Kind = mirrorMask == set.Mask ? SetKind.Fixed : mirrorMask > set.Mask ? SetKind.Rep : SetKind.Partner;
            }
            foreach (var set in Sets.Where(x => x.Kind == SetKind.Partner))
            {
                var first = Sets[set.Mirror];
                int k = set.LitBits.Length, ns = set.Spin.Count, ne = set.Eta.Count;
                var gs = new double[set.Gs.Length];
                for (int r = 0; r < set.Spin.Configs.Length; r++)
                {
                    int pre = set.Spin.RankOf[ReverseBits(set.Spin.Configs[r], k)];
                    for (int u = 0; u < ns; u++) gs[r * ns + u] = first.Gs[pre * ns + u];
                }
                var ge = new double[set.Ge.Length];
                for (int r = 0; r < set.Eta.Configs.Length; r++)
                {
                    int pre = set.Eta.RankOf[ReverseBits(set.Eta.Configs[r], N - k)];
                    for (int v = 0; v < ne; v++) ge[r * ne + v] = first.Ge[pre * ne + v];
                }
                set.Gs = gs;
                set.Ge = ge;
            }
            int plus = 0, minus = 0;
            foreach (var set in Sets)
            {
                int ns = set.Spin.Count, ne = set.Eta.Count;
                if (set.Kind == SetKind.Partner) continue;
                set.OffPlus = plus;
                set.OffMinus = minus;
                if (set.Kind == SetKind.Rep) { plus += ns * ne; minus += ns * ne; continue; }
                (set.Us, set.SigmaS) = ReflectionEigenbasis(set.Gs, set.Spin, ns, set.LitBits.Length);
                (set.Ue, set.SigmaE) = ReflectionEigenbasis(set.Ge, set.Eta, ne, set.DarkBits.Length);
                set.AdaptedIndex = new int[ns * ne];
                int p0 = 0, m0 = 0;
                for (int i = 0; i < ns; i++)
                    for (int j = 0; j < ne; j++)
                        set.AdaptedIndex[i * ne + j] = set.SigmaS[i] * set.SigmaE[j] > 0 ? p0++ : m0++;
                plus += p0;
                minus += m0;
            }
            NPlus = plus;
            NMinus = minus;
        }

        /// <summary>The reflection on one factor of a palindromic set, M = Gᵀ·P·G with P reading the
        /// configurations in reverse order, and its orthonormal eigenvectors with their signs ±1.</summary>
        private static (double[] Vectors, int[] Signs) ReflectionEigenbasis(double[] g, HighestWeight hw, int count, int bits)
        {
            int rows = hw.Configs.Length;
            var m = new double[count, count];
            for (int r = 0; r < rows; r++)
            {
                int rr = hw.RankOf[ReverseBits(hw.Configs[r], bits)];
                for (int a = 0; a < count; a++)
                {
                    double ga = g[rr * count + a];
                    if (ga == 0.0) continue;
                    for (int b = 0; b < count; b++) m[a, b] += ga * g[r * count + b];
                }
            }
            for (int a = 0; a < count; a++)
                for (int b = a + 1; b < count; b++)
                {
                    double avg = 0.5 * (m[a, b] + m[b, a]);
                    m[a, b] = m[b, a] = avg;
                }
            var evd = Matrix<double>.Build.DenseOfArray(m).Evd(Symmetricity.Symmetric);
            var vectors = new double[count * count];
            var signs = new int[count];
            for (int c = 0; c < count; c++)
            {
                double lambda = evd.EigenValues[c].Real;
                // an orthogonal involution: ±1 to the eigensolver's rounding (about 1e-15 here); the
                // threshold only tells a wrong construction from that rounding
                if (Math.Abs(Math.Abs(lambda) - 1.0) > 1e-8)
                    throw new InvalidOperationException($"the reflection on a factor has the eigenvalue {lambda}, not ±1.");
                signs[c] = lambda > 0 ? 1 : -1;
                for (int r = 0; r < count; r++) vectors[r * count + c] = evd.EigenVectors[r, c];
            }
            return (vectors, signs);
        }
    }

    /// <summary>Bytes the solves may hold at once: a solve waits until its matrix fits. The caller
    /// refuses a matrix larger than the whole budget, so a solve that finds nothing else running
    /// always fits.</summary>
    internal sealed class ByteBudget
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
