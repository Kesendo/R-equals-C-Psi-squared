using System.Globalization;
using System.Numerics;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live lab for <see cref="OneLitSeatKrylovChainClaim"/> (<c>inspect --root litseat</c>): the open XY
/// chain with Z light at one seat, recomputed at inspect time in exact arithmetic, no eigensolver anywhere.
///
/// <para><b>What is recomputed.</b> (1) The seat's Krylov chain: Lanczos from e_B on the integer hopping matrix over
/// ℚ (<see cref="BigRational"/>), its squared couplings, its diagonal (zero on the chain, the sublattice sign) and
/// its length m against F157's gcd law (<see cref="SeatCutBlindnessClaim.BlindXy"/>). (2) The half-sum's premise: the
/// one-body pure-loss polynomial det(y − (i·h + 2γP_B)) over ℤ[i], its realness, and the number of Krylov modes that
/// are their own partner, its positive real roots counted with multiplicity by Sturm sequences
/// (<see cref="CentreLineExactCount"/>'s routines), against the parity of m; the derived count
/// <see cref="OneLitSeatKrylovChainClaim.DerivedLineCount"/> where that number is 0. (3) The two ladders at one lit
/// seat: the committed <see cref="SpectatorIntertwiner.BuildW"/> (Φ) and <see cref="SpectatorIntertwiner.BuildSPlus"/>
/// (S⁺) against the blocks of L cut by <see cref="PerBlockLiouvillianBuilder.BuildBlockZ"/>, the commutator entry by
/// entry; integer couplings and rate, so every entry is an integer and the residual is compared with 0.0 exactly;
/// a ZZ term through the same builder must break both, the red control. (4) The reduction, exactly on both sides at
/// the chain of three sites with couplings 3 and 4 against four times its Krylov chain, one coupling 5 (the exact
/// counter takes connected blocks up to 36 cells); and the Krylov side alone, the chain (5, 4, 5), of the five-site
/// chain (3, 4, 5, 4) at seat 1, whose whole chain is beyond the counter (blocks of 100 cells) and is read in double
/// precision by the Python gate.</para>
///
/// <para><b>What is not recomputed.</b> The floating-point reads of the page (the counts of the uniform chains to
/// N = 7, the split by components) live in <c>simulations/seats/one_lit_seat_krylov_chain.py</c>; this witness keeps
/// to what has an exact route.</para></summary>
public sealed class OneLitSeatKrylovChainWitness : IInspectable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>The largest chain the per-seat tables accept; the ladder check stops at
    /// <see cref="MaxLadderN"/> (dense blocks).</summary>
    public const int MaxN = 9;

    /// <summary>The largest chain on which the ladders are checked block by block.</summary>
    public const int MaxLadderN = 6;

    /// <summary>The rates of the half-sum table, as fractions: 1/10, 3/10, 7/10.</summary>
    public static readonly (int Num, int Den)[] Rates = { (1, 10), (3, 10), (7, 10) };

    public int N { get; }

    public OneLitSeatKrylovChainWitness(int n = 5)
    {
        if (n < 3 || n > MaxN) throw new ArgumentOutOfRangeException(nameof(n), n, $"3 ≤ N ≤ {MaxN}");
        N = n;
    }

    // ------------------------------------------------------------------ the one-body routes

    /// <summary>Lanczos from e_seat on the hopping matrix of the chain with these integer couplings, exactly, without
    /// normalising: q_(k+1) = h q_k − a_k q_k − (|q_k|²/|q_(k−1)|²) q_(k−1). Returns the squared couplings
    /// β_k² = |q_(k+1)|²/|q_k|² and the diagonal a_k; m = β².Count + 1.</summary>
    public static (IReadOnlyList<BigRational> Beta2, IReadOnlyList<BigRational> Alpha) Lanczos(IReadOnlyList<long> couplings, int seat)
    {
        if (couplings is null) throw new ArgumentNullException(nameof(couplings));
        int n = couplings.Count + 1;
        if (seat < 0 || seat >= n) throw new ArgumentOutOfRangeException(nameof(seat));
        BigRational[] Apply(BigRational[] v)
        {
            var r = new BigRational[n];
            for (int l = 0; l < n; l++) r[l] = BigRational.Zero;
            for (int b = 0; b < n - 1; b++)
            {
                r[b] += couplings[b] * v[b + 1];
                r[b + 1] += couplings[b] * v[b];
            }
            return r;
        }
        BigRational Dot(BigRational[] a, BigRational[] c)
        {
            var s = BigRational.Zero;
            for (int l = 0; l < n; l++) s += a[l] * c[l];
            return s;
        }
        var q = new BigRational[n];
        for (int l = 0; l < n; l++) q[l] = l == seat ? BigRational.One : BigRational.Zero;
        BigRational[]? prev = null;
        BigRational prevNorm = BigRational.Zero;
        var beta2 = new List<BigRational>();
        var alpha = new List<BigRational>();
        for (int k = 0; k < n; k++)
        {
            var norm = Dot(q, q);
            var hq = Apply(q);
            var a = Dot(q, hq) / norm;
            alpha.Add(a);
            var next = new BigRational[n];
            for (int l = 0; l < n; l++)
            {
                next[l] = hq[l] - a * q[l];
                if (prev is not null) next[l] -= norm / prevNorm * prev[l];
            }
            var nn = Dot(next, next);
            if (nn.IsZero) break;
            beta2.Add(nn / norm);
            prev = q;
            prevNorm = norm;
            q = next;
        }
        return (beta2, alpha);
    }

    /// <summary>The number of Krylov modes that are their own partner under the sublattice sign: the positive real
    /// roots, with multiplicity, of det(y − (i·h + 2γP_B)), γ = num/den (scaled by den, which moves no root's sign).
    /// The eigenvalues of h − 2iγP_B are E = −iy at those roots; a root y = 0 is a blind mode at zero energy and is not
    /// counted. Returns −1 when the polynomial is not real (the symmetry broken).</summary>
    public static int SelfPartners(IReadOnlyList<long> couplings, int seat, int gammaNum, int gammaDen)
    {
        int n = couplings.Count + 1;
        var m = new GaussianInteger[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) m[i, j] = GaussianInteger.Zero;
        for (int b = 0; b < n - 1; b++)
        {
            var hop = new GaussianInteger(BigInteger.Zero, new BigInteger(couplings[b]) * gammaDen);
            m[b, b + 1] = hop;
            m[b + 1, b] = hop;
        }
        m[seat, seat] = new GaussianInteger(new BigInteger(2 * gammaNum), BigInteger.Zero);
        var p = GaussianMatrixCharpoly.Characteristic(m);
        if (p.Any(c => !c.Im.IsZero)) return -1;
        var re = p.Select(c => c.Re).ToArray();
        int atZero = CentreLineExactCount.OrderAtZero(p);
        return CentreLineExactCount.RealRootsWithMultiplicity(re) - atZero;
    }

    // ------------------------------------------------------------------ the many-body routes

    private static ComplexMatrix ChainHamiltonian(int n, IReadOnlyList<double> couplings, bool zz)
    {
        var terms = new List<PauliTerm>();
        for (int b = 0; b < n - 1; b++)
        {
            Complex c = couplings[b] / 2.0;
            terms.Add(PauliTerm.TwoSite(n, b, PauliLetter.X, b + 1, PauliLetter.X, c));
            terms.Add(PauliTerm.TwoSite(n, b, PauliLetter.Y, b + 1, PauliLetter.Y, c));
            if (zz) terms.Add(PauliTerm.TwoSite(n, b, PauliLetter.Z, b + 1, PauliLetter.Z, c));
        }
        return new PauliHamiltonian(n, terms).ToMatrix();
    }

    private static double[] OneSeat(int n, int seat, double gamma)
    {
        var g = new double[n];
        g[seat] = gamma;
        return g;
    }

    private static ComplexMatrix Block(ComplexMatrix h, double[] gammas, int n, int p, int q)
    {
        var kets = BlockBasis.PopcountStates(n, p);
        var bras = BlockBasis.PopcountStates(n, q);
        int d = 1 << n;
        var flat = new int[kets.Count * bras.Count];
        int idx = 0;
        foreach (long ket in kets)
            foreach (long bra in bras)
                flat[idx++] = (int)(ket * d + bra);
        return PerBlockLiouvillianBuilder.BuildBlockZ(h, gammas, flat);
    }

    /// <summary>The largest entry of L·Φ − Φ·L and of L·S⁺ − S⁺·L over every block of the chain with light γ at the
    /// one seat. With integer couplings and an integer rate every entry is an integer and the exact answer is 0.0.</summary>
    public static (double Phi, double SPlus) LadderResiduals(int n, IReadOnlyList<double> couplings, int seat, double gamma, bool zz = false)
    {
        if (n > MaxLadderN) throw new ArgumentOutOfRangeException(nameof(n), n, $"N ≤ {MaxLadderN}");
        var h = ChainHamiltonian(n, couplings, zz);
        var g = OneSeat(n, seat, gamma);
        double phi = 0, sPlus = 0;
        for (int p = 0; p <= n; p++)
            for (int q = 0; q <= n; q++)
            {
                var lin = Block(h, g, n, p, q);
                if (p + 1 <= n && q + 1 <= n)
                {
                    var w = SpectatorIntertwiner.BuildW(n, p, q);
                    var r = Block(h, g, n, p + 1, q + 1) * w - w * lin;
                    phi = Math.Max(phi, MaxAbs(r));
                }
                if (p + 1 <= n && q >= 1)
                {
                    var s = SpectatorIntertwiner.BuildSPlus(n, p, q);
                    var r = Block(h, g, n, p + 1, q - 1) * s - s * lin;
                    sPlus = Math.Max(sPlus, MaxAbs(r));
                }
            }
        return (phi, sPlus);
    }

    private static double MaxAbs(ComplexMatrix m)
    {
        double best = 0;
        for (int i = 0; i < m.RowCount; i++)
            for (int j = 0; j < m.ColumnCount; j++)
                best = Math.Max(best, Math.Max(Math.Abs(m[i, j].Real), Math.Abs(m[i, j].Imaginary)));
        return best;
    }

    /// <summary>The exact count of modes on Re λ = −γ for the chain with these couplings and light γ at the one seat
    /// (<see cref="CentreLineExactCount"/>), or null when a block is beyond the exact counter.</summary>
    public static int? ExactLineCount(IReadOnlyList<double> couplings, int seat, double gamma)
    {
        int n = couplings.Count + 1;
        var h = ChainHamiltonian(n, couplings, zz: false);
        return CentreLineExactCount.TryCount(n, h, OneSeat(n, seat, gamma))?.LineCount;
    }

    // ------------------------------------------------------------------ the inspection tree

    private IReadOnlyList<long> Uniform => Enumerable.Repeat(1L, N - 1).ToList();

    private (int M, int Blind, bool ZeroDiagonal, IReadOnlyList<BigRational> Beta2) Seat(int seat)
    {
        var (beta2, alpha) = Lanczos(Uniform, seat);
        int m = beta2.Count + 1;
        return (m, N - m, alpha.All(a => a.IsZero), beta2);
    }

    /// <summary>Every exact check of this node: zero Lanczos diagonals and F157's gcd law at every seat of the uniform
    /// chain of length N, the self-partner count real and of the parity of m at the three rates (given realness a
    /// theorem, so it fails only on a fault of the counter), both ladders commuting with L at every seat of the chain
    /// of length min(N, 6), uniform and with the first N − 1 of the couplings 3, 4, 5, 4, 3, while the ZZ red control
    /// breaks both, and the reduction at N = 3 (chain 3, 4 at seat 1 against four times its Krylov chain 5, at γ = 1
    /// and 2).</summary>
    public bool Holds
    {
        get
        {
            for (int s = 0; s < N; s++)
            {
                var (m, blind, zero, _) = Seat(s);
                if (!zero || blind != SeatCutBlindnessClaim.BlindXy(N, s)) return false;
                foreach (var r in Rates)
                {
                    int x = SelfPartners(Uniform, s, r.Num, r.Den);
                    if (x < 0 || x % 2 != m % 2) return false;
                }
            }
            int n = Math.Min(N, MaxLadderN);
            var uniform = Enumerable.Repeat(1.0, n - 1).ToArray();
            var profile = new double[] { 3, 4, 5, 4, 3 }.Take(n - 1).ToArray();
            for (int s = 0; s < n; s++)
                foreach (var bonds in new[] { uniform, profile })
                {
                    var (phi, sp) = LadderResiduals(n, bonds, s, 1.0);
                    if (phi != 0.0 || sp != 0.0) return false;
                }
            var (rp, rs) = LadderResiduals(n, uniform, 1, 1.0, zz: true);
            if (rp == 0.0 || rs == 0.0) return false;
            foreach (int g in new[] { 1, 2 })
            {
                var chain = ExactLineCount(new double[] { 3, 4 }, 1, g);
                var krylov = ExactLineCount(new double[] { 5 }, 0, g);
                if (chain is null || krylov is null || chain != 4 * krylov) return false;
            }
            return true;
        }
    }

    public string DisplayName => "The centre line at one lit seat: the seat's Krylov chain (exact)";

    public string Summary
    {
        get
        {
            var ms = Enumerable.Range(0, N).Select(s => Seat(s).M).ToArray();
            var n3 = ExactLineCount(new double[] { 3, 4 }, 1, 1);
            var k3 = ExactLineCount(new double[] { 5 }, 0, 1);
            string relation = n3 is null || k3 is null ? "not counted" : n3 == 4 * k3 ? $"{n3} = 4 × {k3}" : $"{n3} ≠ 4 × {k3}, MISMATCH";
            return $"N = {N}: m by seat [{string.Join(", ", ms)}]; the reduction exact at N = 3 (3, 4), seat 1, γ = 1: {relation}";
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return KrylovTable();
            yield return HalfSumTable();
            yield return LadderTable();
            yield return ReductionTable();
            yield return new InspectableNode("not recomputed here",
                summary: "the floating-point reads (uniform chains to N = 7 at three rates, the split by components, the " +
                         "absence at odd m) are simulations/seats/one_lit_seat_krylov_chain.py's; this node keeps to exact routes",
                provenance: NodeProvenance.Live);
        }
    }

    private IInspectable KrylovTable()
    {
        var rows = new List<IInspectable>();
        for (int s = 0; s < N; s++)
        {
            var (m, blind, zero, beta2) = Seat(s);
            int law = SeatCutBlindnessClaim.BlindXy(N, s);
            rows.Add(new InspectableNode($"seat {s}",
                summary: $"m = {m}, blind = {blind} (F157's gcd law: {law}{(law == blind ? ", match" : ", MISMATCH")}); " +
                         $"β² = [{string.Join(", ", beta2.Select(x => x.ToString()))}]; diagonal zero: {(zero ? "yes" : "NO")}",
                provenance: NodeProvenance.Live));
        }
        return new InspectableNode("the Krylov chain at each seat (exact Lanczos over ℚ, uniform chain)",
            summary: $"N = {N}", children: rows, provenance: NodeProvenance.Live);
    }

    private IInspectable HalfSumTable()
    {
        var rows = new List<IInspectable>();
        for (int s = 0; s < N; s++)
        {
            var (m, blind, _, _) = Seat(s);
            var selfs = Rates.Select(r => SelfPartners(Uniform, s, r.Num, r.Den)).ToArray();
            bool parity = selfs.All(x => x >= 0 && x % 2 == m % 2);
            var derived = selfs.Select(x => OneLitSeatKrylovChainClaim.DerivedLineCount(m, blind, x)).ToArray();
            rows.Add(new InspectableNode($"seat {s}",
                summary: $"m = {m}; Krylov modes that are their own partner at γ = 1/10, 3/10, 7/10: " +
                         $"[{string.Join(", ", selfs)}] (parity of m: {(parity ? "yes" : "NO")}); derived modes on the line " +
                         $"[{string.Join(", ", derived)}]",
                provenance: NodeProvenance.Live));
        }
        return new InspectableNode("the half-sum and its ladder images (exact real-root count over ℤ[i])",
            summary: "derived = 4^blind·2^(m/2)·(m/2+1)² where m is even and no Krylov mode is its own partner",
            children: rows, provenance: NodeProvenance.Live);
    }

    private IInspectable LadderTable()
    {
        int n = Math.Min(N, MaxLadderN);
        var uniform = Enumerable.Repeat(1.0, n - 1).ToArray();
        var profile = new double[] { 3, 4, 5, 4, 3 }.Take(n - 1).ToArray();
        var rows = new List<IInspectable>();
        foreach (var (label, bonds) in new[] { ("uniform", uniform), ($"couplings {string.Join(", ", profile)}", profile) })
        {
            double worstPhi = 0, worstS = 0;
            for (int s = 0; s < n; s++)
            {
                var (phi, sp) = LadderResiduals(n, bonds, s, 1.0);
                worstPhi = Math.Max(worstPhi, phi);
                worstS = Math.Max(worstS, sp);
            }
            rows.Add(new InspectableNode(label,
                summary: $"N = {n}, rate 1 at each seat in turn: max |[L, Φ]| = {worstPhi.ToString(Inv)}, " +
                         $"max |[L, S⁺]| = {worstS.ToString(Inv)} (exact: 0)",
                provenance: NodeProvenance.Live));
        }
        var (rp, rs) = LadderResiduals(n, uniform, 1, 1.0, zz: true);
        rows.Add(new InspectableNode("red control: a ZZ term (J/2)·ZZ per bond",
            summary: $"seat 1: max |[L, Φ]| = {rp.ToString(Inv)}, max |[L, S⁺]| = {rs.ToString(Inv)} (must be nonzero)",
            provenance: NodeProvenance.Live));
        return new InspectableNode("the two ladders at one lit seat (committed BuildW, BuildSPlus; integer entries)",
            summary: $"N = {n}", children: rows, provenance: NodeProvenance.Live);
    }

    private IInspectable ReductionTable()
    {
        var rows = new List<IInspectable>();
        foreach (int g in new[] { 1, 2 })
        {
            var chain = ExactLineCount(new double[] { 3, 4 }, 1, g);
            var krylov = ExactLineCount(new double[] { 5 }, 0, g);
            long derived = OneLitSeatKrylovChainClaim.DerivedLineCount(2, 1, SelfPartners(new long[] { 3, 4 }, 1, g, 1));
            rows.Add(new InspectableNode($"N = 3, couplings 3, 4, seat 1, γ = {g}",
                summary: $"chain {chain} against 4 × Krylov chain (coupling 5) {krylov} = {4 * krylov}; derived {derived}",
                provenance: NodeProvenance.Live));
        }
        var (beta2, _) = Lanczos(new long[] { 3, 4, 5, 4 }, 1);
        foreach (int g in new[] { 1, 2, 3 })
        {
            var krylov = ExactLineCount(new double[] { 5, 4, 5 }, 0, g);
            long derived = OneLitSeatKrylovChainClaim.DerivedLineCount(4, 1, SelfPartners(new long[] { 3, 4, 5, 4 }, 1, g, 1));
            rows.Add(new InspectableNode($"N = 5, couplings 3, 4, 5, 4, seat 1, γ = {g}",
                summary: $"Krylov chain β² = [{string.Join(", ", beta2.Select(x => x.ToString()))}], counted exactly: {krylov} " +
                         $"on the line, the chain's predicted 4 × {krylov} = {4 * krylov} (the chain itself is beyond the exact " +
                         "counter, blocks of 100 cells, and is read in double precision by one_lit_seat_krylov_chain.py); " +
                         $"derived {derived / 4} there, {derived} on the chain",
                provenance: NodeProvenance.Live));
        }
        return new InspectableNode("the reduction, exact (CentreLineExactCount; both sides at N = 3, the Krylov side at N = 5)",
            summary: "line count of the chain = 4^blind × that of its Krylov chain", children: rows,
            provenance: NodeProvenance.Live);
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
