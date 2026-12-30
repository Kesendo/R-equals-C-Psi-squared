using System;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.Propagation;
using Xunit;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Tests.F86;

/// <summary>F86 (popcount-n, popcount-(n+1)) block CΨ trajectory tests for Question B
/// from <c>project_rcpsi_to_f86_open_questions</c>: does the c-stratum coherence block
/// of an N-qubit chain inherit the 1/4 R=CΨ² boundary? Generalised to chromaticity
/// c ≥ 2 on 2026-05-07 (lifted from c=2-only to verify chromaticity-universality).</summary>
public class BlockCpsiTrajectoryTests
{
    private const double Gamma = 0.05;

    /// <summary>Unequal bond strengths, one negative, whole numbers so that their sums round
    /// nowhere.</summary>
    private static double[] Unequal(int N) => new double[] { 26, -8, 18, 14, 22, 12 }[..(N - 1)];

    /// <summary>The bonds' part of the block's generator for H = Σ_b (J_b/2)·(XX + YY + zz·ZZ):
    /// zz = 0 is the bond of <see cref="BlockLDecomposition"/>, zz = 1 the exchange (Heisenberg)
    /// bond.</summary>
    private static ComplexMatrix Bonds(CoherenceBlock block, double[] strengths, double zz)
    {
        int N = block.N;
        var basis = block.Basis;
        var sum = block.Decomposition.AssembleAt(strengths) - block.Decomposition.D;
        foreach (long p in basis.StatesP)
            foreach (long q in basis.StatesQ)
            {
                double turn = 0.0;
                for (int b = 0; b < N - 1; b++)
                    turn += strengths[b] / 2.0 * zz * (ZzSign(p, b, N) - ZzSign(q, b, N));
                int i = basis.FlatIndex(p, q);
                sum[i, i] += new Complex(0.0, -turn);
            }
        return sum;
    }

    /// <summary>The value ±1 of Z_b·Z_(b+1) on a basis state (site 0 = most significant bit).</summary>
    private static double ZzSign(long state, int b, int N) =>
        ((state >> (N - 1 - b)) & 1) == ((state >> (N - 2 - b)) & 1) ? 1.0 : -1.0;

    /// <summary>Σ|ρ_ab(t)|² from the start with all block entries equal, under the light and the
    /// given bonds.</summary>
    private static double[] CBlock(CoherenceBlock block, double[] strengths, double zz, double[] times)
    {
        int M = block.Basis.MTotal;
        var start = ComplexVector.Build.Dense(M, _ => new Complex(1.0 / (2.0 * Math.Sqrt(M)), 0.0));
        var L = block.Decomposition.D + Bonds(block, strengths, zz);
        return SpectralPropagator.EvolveStateVectors(L, start, times)
            .Select(rho => rho.Sum(x => x.Real * x.Real + x.Imaginary * x.Imaginary))
            .ToArray();
    }

    /// <summary>The algebraic anchor: CΨ_block(t=0) = 1/4 exactly for the maximally-coherent
    /// pure-state initial |ψ⟩ = (|D_1⟩ + |D_2⟩)/√2 at any N. This is a pencil-paper
    /// identity (M·|ρ_ab|² = M·(1/(2√M))² = 1/4 with Cauchy-Schwarz saturating ℓ₁ giving
    /// Ψ=1), pinned here as Tier 1 derived structural anchor.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(8)]
    [InlineData(9)]
    [InlineData(10)]
    public void InitialCPsiBlock_EqualsOneQuarter_ExactlyAcrossN(int N)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        // Single time point at t=0 to measure the initial value alone.
        var trajectory = BlockCpsiTrajectory.Build(
            block, q: 1.0, timeGrid: new[] { 0.0 });
        double cpsi0 = trajectory.CPsiInitial;
        Assert.True(Math.Abs(cpsi0 - 0.25) < 1e-10,
            $"N={N}: CΨ_block(0) = {cpsi0:F12}, expected 0.25 within 1e-10. " +
            $"Algebraic identity should hold exactly.");
    }

    /// <summary>The structural anchor: C_block(0) = 1/4 alone, before factoring in Ψ.
    /// Σ |ρ_ab|² over the (popcount-1, popcount-2) block of |ψ⟩⟨ψ| with
    /// ψ = (|D_1⟩+|D_2⟩)/√2 equals M · (1/(2·√M))² = 1/4 by direct count.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(8)]
    public void InitialCBlock_EqualsOneQuarter_Independent(int N)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        var trajectory = BlockCpsiTrajectory.Build(
            block, q: 1.0, timeGrid: new[] { 0.0 });
        double c0 = trajectory.CBlockTrajectory[0];
        Assert.True(Math.Abs(c0 - 0.25) < 1e-10,
            $"N={N}: C_block(0) = {c0:F12}, expected 0.25 (sum |ρ_ab|² over block).");
    }

    /// <summary>Ψ_block(0) = ℓ₁/ℓ₁_max = 1. All entries of the initial block are equal, so
    /// Cauchy-Schwarz over its cells, ℓ₁² ≤ M·C_block ≤ M/4, is an equality and
    /// ℓ₁ = ℓ₁_max = √M/2.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(8)]
    public void InitialPsiBlock_Saturates_AtUnity(int N)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        var trajectory = BlockCpsiTrajectory.Build(
            block, q: 1.0, timeGrid: new[] { 0.0 });
        double psi0 = trajectory.PsiBlockTrajectory[0];
        Assert.True(Math.Abs(psi0 - 1.0) < 1e-10,
            $"N={N}: Ψ_block(0) = {psi0:F12}, expected 1.0 (Cauchy-Schwarz saturating).");
    }

    /// <summary>C_block falls at every step whatever the bonds do: they act unitarily on the
    /// block, so only the light changes Σ|ρ_ab|², and it takes from every cell. At these
    /// couplings the product CΨ_block falls at every step too; at strong coupling it need not
    /// (<see cref="CPsiBlock_CanRise_WhileCBlockFalls_AtStrongCoupling"/>).</summary>
    [Theory]
    [InlineData(5, 1.0)]
    [InlineData(5, 2.0)]
    [InlineData(7, 1.5)]
    public void Trajectory_DecreasesMonotonically_FromQuarter(int N, double Q)
    {
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        var times = Enumerable.Range(0, 20).Select(i => i * 0.5).ToArray();  // t = 0..9.5 in 0.5 steps
        var trajectory = BlockCpsiTrajectory.Build(block, Q, times);

        Assert.True(Math.Abs(trajectory.CPsiInitial - 0.25) < 1e-10);
        for (int i = 1; i < trajectory.CPsiBlockTrajectory.Count; i++)
        {
            double prev = trajectory.CPsiBlockTrajectory[i - 1];
            double curr = trajectory.CPsiBlockTrajectory[i];
            Assert.True(curr < prev,
                $"N={N}, Q={Q}: CΨ_block does not fall at i={i}: prev={prev:F6}, curr={curr:F6}");
            Assert.True(trajectory.CBlockTrajectory[i] < trajectory.CBlockTrajectory[i - 1],
                $"N={N}, Q={Q}: C_block does not fall at i={i}");
        }
    }

    /// <summary>Ψ_block is an ℓ₁ norm, and the bonds can raise it: at J = 60γ₀ the product
    /// CΨ_block rises for a while on its way down, by more than 1e-3 in one step of the grid,
    /// while C_block falls at every step.</summary>
    [Fact]
    public void CPsiBlock_CanRise_WhileCBlockFalls_AtStrongCoupling()
    {
        var block = new CoherenceBlock(5, n: 1, Gamma);
        var times = Enumerable.Range(0, 40).Select(i => i * 0.1).ToArray();
        var run = BlockCpsiTrajectory.Build(block, q: 60.0, times);

        double[] stepsOfC = Steps(run.CBlockTrajectory), stepsOfCPsi = Steps(run.CPsiBlockTrajectory);
        Assert.True(stepsOfC.Max() < 0.0, $"C_block rises by {stepsOfC.Max():E2}");
        Assert.True(stepsOfCPsi.Max() > 1e-3, $"largest step of CΨ_block: {stepsOfCPsi.Max():E2}");

        static double[] Steps(IReadOnlyList<double> values) =>
            Enumerable.Range(1, values.Count - 1).Select(i => values[i] - values[i - 1]).ToArray();
    }

    /// <summary>Without bonds the curve is the closed form of
    /// <c>docs/proofs/PROOF_BLOCK_CPSI_QUARTER.md</c> Theorem 3 at every time, at c = 2, 3 and 4.</summary>
    [Theory]
    [InlineData(5, 1)]   // c=2
    [InlineData(8, 1)]   // c=2
    [InlineData(5, 2)]   // c=3
    [InlineData(6, 2)]   // c=3
    [InlineData(7, 3)]   // c=4
    public void CBlock_FollowsClosedForm_UnderTheLightAlone(int N, int n)
    {
        var block = new CoherenceBlock(N, n, Gamma);
        double[] times = { 0.5, 2.0, 20.0, 160.0 };
        var curve = BlockCpsiTrajectory.Build(block, q: 0.0, times).CBlockTrajectory;
        for (int i = 0; i < times.Length; i++)
        {
            double ratio = curve[i] / BlockCpsiClosedForm.At(N, n, Gamma, times[i]);
            Assert.True(Math.Abs(ratio - 1.0) < 1e-12, $"N={N}, n={n}, t={times[i]}: ratio − 1 = {ratio - 1.0:E2}");
        }
    }

    /// <summary>Exchange bonds do nothing to the start: applied to the sum of all cells at one Hamming
    /// distance they give zero, cell by cell, whatever their strengths. The strengths are whole
    /// numbers, so nothing rounds and the comparison is exact. Without its ZZ the same bond gives
    /// zero only at distance N, where the two sides are complements and every ZZ reads them
    /// alike.</summary>
    [Theory]
    [InlineData(5, 1)]
    [InlineData(5, 2)]
    [InlineData(6, 2)]
    [InlineData(7, 3)]
    public void ExchangeBonds_GiveZeroOnEveryHammingClass_Exactly(int N, int n)
    {
        var block = new CoherenceBlock(N, n, Gamma);
        var exchange = Bonds(block, Unequal(N), zz: 1.0);
        var withoutZz = Bonds(block, Unequal(N), zz: 0.0);
        for (int distance = 1; distance <= 2 * block.C - 1; distance += 2)
        {
            var cells = ComplexVector.Build.Dense(block.Basis.MTotal);
            foreach (long p in block.Basis.StatesP)
                foreach (long q in block.Basis.StatesQ)
                    if (BitOperations.PopCount((ulong)(p ^ q)) == distance)
                        cells[block.Basis.FlatIndex(p, q)] = Complex.One;

            Assert.True((exchange * cells).All(x => x == Complex.Zero), $"N={N}, n={n}, HD={distance}: exchange bonds act");
            Assert.Equal(distance < N, (withoutZz * cells).Any(x => x != Complex.Zero));
        }
    }

    /// <summary>XX+YY bonds take the curve off the closed form exactly where two of them share a
    /// site; every pattern of live bonds on the chain of five is tried. The cells at distance 1 are
    /// followed for two steps of the bonds, in whole numbers: the first step stays at distance 1, the
    /// second leaves it only across a shared site. The curve at γt = 1 says the same.</summary>
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    public void XyBonds_LeaveTheClosedForm_ExactlyWhereTwoShareASite(int n)
    {
        const int N = 5;
        const double t = 20.0;
        var block = new CoherenceBlock(N, n, Gamma);
        int[] distance = new int[block.Basis.MTotal];
        foreach (long p in block.Basis.StatesP)
            foreach (long q in block.Basis.StatesQ)
                distance[block.Basis.FlatIndex(p, q)] = BitOperations.PopCount((ulong)(p ^ q));
        var cells = ComplexVector.Build.Dense(distance.Length, i => distance[i] == 1 ? Complex.One : Complex.Zero);
        bool Leaves(ComplexVector v) => Enumerable.Range(0, v.Count).Any(i => distance[i] != 1 && v[i] != Complex.Zero);

        for (int live = 0; live < 1 << (N - 1); live++)
        {
            double[] strengths = Unequal(N).Select((j, b) => ((live >> b) & 1) == 1 ? j : 0.0).ToArray();
            bool twoShareASite = (live & (live >> 1)) != 0;
            string where = $"n={n}, J=[{string.Join(", ", strengths)}]";

            var bonds = Bonds(block, strengths, zz: 0.0);
            var first = bonds * cells;
            Assert.Equal(live != 0, first.Any(x => x != Complex.Zero));
            Assert.False(Leaves(first), $"{where}: the first step leaves distance 1");
            Assert.True(Leaves(bonds * first) == twoShareASite, $"{where}: the second step");

            double ratio = CBlock(block, strengths.Select(j => j * Gamma).ToArray(), zz: 0.0, new[] { t })[0]
                / BlockCpsiClosedForm.At(N, n, Gamma, t);
            if (twoShareASite) Assert.True(ratio < 0.95, $"{where}: ratio {ratio:F6}");
            else Assert.True(Math.Abs(ratio - 1.0) < 1e-9, $"{where}: ratio − 1 = {ratio - 1.0:E2}");
        }
    }

    /// <summary>XX+YY bonds on any network keep the curve on the closed form exactly where every
    /// connected piece is a complete graph with one strength on all its bonds. Two steps of the bonds in
    /// whole numbers: all 1024 networks of equal bonds on five sites, and all 729 with the strengths 0, 1
    /// and 2 on four.</summary>
    [Theory]
    [InlineData(5, 1, 2, 1024)]
    [InlineData(5, 2, 2, 1024)]
    [InlineData(4, 1, 3, 729)]
    public void XyBonds_OnANetwork_KeepTheClosedForm_ExactlyOnEquallyJoinedCompletePieces(
        int N, int n, int strengths, int networks)
    {
        var pairs = Pairs(N);
        var cells = Cells(new CoherenceBlock(N, n, Gamma)).ToArray();
        var start = cells.Where(x => Distance(x) == 1).ToDictionary(x => x, _ => 1);
        int kept = 0;
        for (int code = 0; code < networks; code++)
        {
            var bonds = new int[pairs.Length];
            for (int i = 0, rest = code; i < bonds.Length; i++, rest /= strengths) bonds[i] = rest % strengths;

            var first = Step(start, pairs, bonds);
            Assert.All(first, x => Assert.True(x.Value == 0 || Distance(x.Key) == 1));
            bool stays = Step(first, pairs, bonds).All(x => x.Value == 0 || Distance(x.Key) == 1);
            bool complete = PiecesAreCompleteWithOneStrength(N, pairs, bonds);
            Assert.True(stays == complete, $"N={N}, n={n}, bonds [{string.Join(", ", bonds)}]: stays {stays}, complete {complete}");
            if (stays) kept++;
        }
        Assert.InRange(kept, 2, networks - 1);
    }

    /// <summary>The same on the curve at γt = 1: a complete graph of five and two complete pieces keep
    /// it, a ring of five and a triangle with one bond of another strength do not.</summary>
    [Theory]
    [InlineData("1111111111", true)]    // all ten pairs of five sites
    [InlineData("1100200001", false)]   // 01 02 | 12 with strength 2 | 34: a triangle with one unequal bond
    [InlineData("1100100002", true)]    // 01 02 12 | 34: two complete pieces, each with its own strength
    [InlineData("1001100101", false)]   // 01 12 23 34 04: a ring
    public void XyBonds_OnANetwork_TheCurveSaysTheSame(string bonds, bool keeps)
    {
        const int N = 5;
        const double t = 20.0;
        var pairs = Pairs(N);
        int[] strengths = bonds.Select(x => x - '0').ToArray();
        foreach (int n in new[] { 1, 2 })
        {
            var block = new CoherenceBlock(N, n, Gamma);
            var cells = Cells(block).ToArray();
            var L = block.Decomposition.D.Clone();
            foreach (var cell in cells)
                foreach (var (to, amount) in Step(new() { [cell] = 1 }, pairs, strengths))
                    L[block.Basis.FlatIndex(to.P, to.Q), block.Basis.FlatIndex(cell.P, cell.Q)]
                        += new Complex(0.0, -2.0 * Gamma * amount);
            var start = ComplexVector.Build.Dense(cells.Length, _ => new Complex(0.5 / Math.Sqrt(cells.Length), 0.0));
            double content = SpectralPropagator.EvolveStateVectors(L, start, new[] { t })[0]
                .Sum(x => x.Real * x.Real + x.Imaginary * x.Imaginary);
            double ratio = content / BlockCpsiClosedForm.At(N, n, Gamma, t);
            if (keeps) Assert.True(Math.Abs(ratio - 1.0) < 1e-9, $"n={n}, {bonds}: ratio − 1 = {ratio - 1.0:E2}");
            else Assert.True(ratio < 0.99, $"n={n}, {bonds}: ratio {ratio:F6}");
        }
    }

    private static (int I, int J)[] Pairs(int N) =>
        (from i in Enumerable.Range(0, N) from j in Enumerable.Range(i + 1, N - i - 1) select (i, j)).ToArray();

    private static IEnumerable<(long P, long Q)> Cells(CoherenceBlock block) =>
        from p in block.Basis.StatesP from q in block.Basis.StatesQ select (p, q);

    private static int Distance((long P, long Q) cell) => BitOperations.PopCount((ulong)(cell.P ^ cell.Q));

    /// <summary>[H, ·] for H = Σ J_ij·(X_iX_j + Y_iY_j)/2 on a matrix given by its cells: the bond hops
    /// in the ket with J and in the bra with −J, each where its two sites are unequal.</summary>
    private static Dictionary<(long P, long Q), int> Step(
        Dictionary<(long P, long Q), int> matrix, (int I, int J)[] pairs, int[] bonds)
    {
        var result = new Dictionary<(long P, long Q), int>();
        void Add(long p, long q, int amount) => result[(p, q)] = result.GetValueOrDefault((p, q)) + amount;
        foreach (var ((p, q), amount) in matrix)
            for (int b = 0; b < pairs.Length; b++)
            {
                if (bonds[b] == 0) continue;
                long both = 1L << pairs[b].I | 1L << pairs[b].J;
                if (BitOperations.PopCount((ulong)(p & both)) == 1) Add(p ^ both, q, bonds[b] * amount);
                if (BitOperations.PopCount((ulong)(q & both)) == 1) Add(p, q ^ both, -bonds[b] * amount);
            }
        return result;
    }

    private static bool PiecesAreCompleteWithOneStrength(int N, (int I, int J)[] pairs, int[] bonds)
    {
        int[] piece = Enumerable.Range(0, N).ToArray();
        for (int b = 0; b < pairs.Length; b++)
            if (bonds[b] != 0)
            {
                int from = piece[pairs[b].J], into = piece[pairs[b].I];
                for (int s = 0; s < N; s++) if (piece[s] == from) piece[s] = into;
            }
        return Enumerable.Range(0, N).All(name => Enumerable.Range(0, pairs.Length)
            .Where(b => piece[pairs[b].I] == name && piece[pairs[b].J] == name)
            .Select(b => bonds[b]).Distinct().Count() <= 1);
    }

    /// <summary>Which states reach CΨ_block = 1/4: a phase on every basis state changes nothing, neither
    /// factor sees one. Uneven amplitudes inside a sector (here 1, 2, 3, … over the kets) keep
    /// C_block = 1/4 and cost Ψ_block, by Σw/√(m·Σw²) with m kets.</summary>
    [Theory]
    [InlineData(5, 1)]
    [InlineData(5, 2)]
    public void TheQuarter_IsReachedUpToOnePhasePerState_AndNotWithUnevenAmplitudes(int N, int n)
    {
        var block = new CoherenceBlock(N, n, Gamma);
        var kets = block.Basis.StatesP.ToArray();
        var bras = block.Basis.StatesQ.ToArray();

        (double C, double CPsi) Start(Func<int, double> weight, Func<long, double> phase)
        {
            double norm = Math.Sqrt(Enumerable.Range(0, kets.Length).Sum(i => weight(i) * weight(i)));
            var rho = new Complex[block.Basis.MTotal];
            for (int i = 0; i < kets.Length; i++)
                foreach (long q in bras)
                    rho[block.Basis.FlatIndex(kets[i], q)] = Complex.FromPolarCoordinates(
                        weight(i) / norm / (2.0 * Math.Sqrt(bras.Length)), phase(kets[i]) - phase(q));
            var run = BlockCpsiTrajectory.BuildFromInitial(block, q: 1.0, ComplexVector.Build.DenseOfArray(rho), new[] { 0.0 });
            return (run.CBlockTrajectory[0], run.CPsiBlockTrajectory[0]);
        }

        var turned = Start(_ => 1.0, s => 1.7 * s * s);
        Assert.Equal(0.25, turned.C, 1e-12);
        Assert.Equal(0.25, turned.CPsi, 1e-12);

        var uneven = Start(i => i + 1.0, _ => 0.0);
        int m = kets.Length;
        double sum = m * (m + 1) / 2.0, squares = m * (m + 1) * (2 * m + 1) / 6.0;
        Assert.Equal(0.25, uneven.C, 1e-12);
        Assert.Equal(0.25 * sum / Math.Sqrt(m * squares), uneven.CPsi, 1e-12);
    }

    /// <summary>Where the curve ends, both kinds of bond read through one door, with equal strengths
    /// and with unequal ones. Exchange bonds keep it on the closed form at every time. XX+YY bonds
    /// take it to the fraction of the closed form given here: at γt = 1 it still stands above that
    /// fraction by more than 5e-3, at γt = 8 the rest has died out. The fractions are written as
    /// literals; <see cref="LateShare_IsTheSumOfTheStringsSigns_Exactly"/> counts them.</summary>
    [Theory]
    [InlineData(5, 1, 1.0, 1, 1)]
    [InlineData(5, 2, 1.0, 1, 1)]
    [InlineData(6, 2, 1.0, 1, 1)]
    [InlineData(7, 1, 1.0, 1, 1)]
    [InlineData(5, 1, 0.0, 1, 2)]
    [InlineData(5, 2, 0.0, 19, 45)]
    [InlineData(6, 2, 0.0, 9, 25)]
    [InlineData(7, 1, 0.0, 4, 9)]
    public void CBlock_AtLateTimes_IsAFixedFractionOfTheClosedForm(
        int N, int n, double zz, int numerator, int denominator)
    {
        var block = new CoherenceBlock(N, n, Gamma);
        double[] times = { 20.0, 160.0 };
        double share = (double)numerator / denominator;
        double[] equal = Enumerable.Repeat(1.0, N - 1).ToArray();
        double[] unequal = Unequal(N).Select(j => j * Gamma).ToArray();
        foreach (double[] strengths in new[] { equal, unequal })
        {
            double[] ratio = CBlock(block, strengths, zz, times)
                .Select((c, i) => c / BlockCpsiClosedForm.At(N, n, Gamma, times[i])).ToArray();
            string where = $"N={N}, n={n}, zz={zz}, J=[{string.Join(", ", strengths)}]: ratio {ratio[0]:F9}, {ratio[1]:F9}";

            Assert.True(Math.Abs(ratio[1] - share) < 1e-9, where);
            if (zz == 1.0) Assert.True(Math.Abs(ratio[0] - share) < 1e-9, where);
            else Assert.True(ratio[0] - share > 5e-3, where);

            if (zz != 0.0) continue;
            var ofTheClass = BlockCpsiTrajectory.BuildPerBond(block, 1.0 / Gamma, strengths, times).CBlockTrajectory;
            for (int i = 0; i < times.Length; i++)
                Assert.True(Math.Abs(ofTheClass[i] / BlockCpsiClosedForm.At(N, n, Gamma, times[i]) - ratio[i]) < 1e-9, where);
        }
    }

    /// <summary><see cref="BlockCpsiClosedForm.LateShareUnderXyBonds"/> counted a second way, over the
    /// block's own cells: a string at a site has one cell for every set of n excitations on the
    /// other sites, with the sign (−1)^(excitations to its left). The share is the mean over the
    /// sites of (sum of signs / number of cells)².</summary>
    [Theory]
    [InlineData(3, 1, 2, 3)]
    [InlineData(4, 1, 5, 9)]
    [InlineData(5, 1, 1, 2)]
    [InlineData(5, 2, 19, 45)]
    [InlineData(6, 2, 9, 25)]
    [InlineData(7, 1, 4, 9)]
    [InlineData(7, 2, 73, 225)]
    [InlineData(7, 3, 52, 175)]
    public void LateShare_IsTheSumOfTheStringsSigns_Exactly(int N, int n, long numerator, long denominator)
    {
        long squares = 0, cellsPerSite = 0;
        for (int site = 0; site < N; site++)
        {
            long signs = 0, cells = 0;
            foreach (long p in new BlockBasis(N, n).StatesP)
            {
                if (((p >> (N - 1 - site)) & 1) != 0) continue;
                int toTheLeft = BitOperations.PopCount((ulong)p >> (N - site));
                signs += toTheLeft % 2 == 0 ? 1 : -1;
                cells++;
            }
            squares += signs * signs;
            cellsPerSite = cells;
        }
        Assert.Equal(numerator * N * cellsPerSite * cellsPerSite, denominator * squares);

        var share = BlockCpsiClosedForm.LateShareUnderXyBonds(N, n);
        Assert.Equal(numerator * share.Denominator, denominator * share.Numerator);
    }

    /// <summary>At n = 1 the share is (N+1)/(3(N−1)).</summary>
    [Fact]
    public void LateShare_AtOneExcitation_IsNPlusOneOverThreeNMinusOne()
    {
        for (int N = 2; N <= 60; N++)
        {
            var share = BlockCpsiClosedForm.LateShareUnderXyBonds(N, n: 1);
            Assert.Equal(share.Numerator * 3 * (N - 1), share.Denominator * (N + 1));
        }
    }

    /// <summary>XX+YY bonds leave the closed form at fourth order in J, which is why short runs hardly
    /// show it: halving J divides the difference by 16, and what is missing to 16 falls fourfold
    /// itself (0.75, 0.19, 0.05 at N = 5, t = 2).</summary>
    [Fact]
    public void XyBonds_LeaveTheClosedForm_AtFourthOrder()
    {
        const double t = 2.0;
        var block = new CoherenceBlock(5, n: 1, Gamma);
        double Difference(double q) =>
            BlockCpsiTrajectory.Build(block, q, new[] { t }).CBlockTrajectory[0]
            - BlockCpsiClosedForm.At(5, 1, Gamma, t);

        double[] missing = new[] { 2.0, 1.0, 0.5 }
            .Select(q => 16.0 - Difference(q) / Difference(q / 2.0)).ToArray();
        Assert.InRange(missing[2], 0.0, 0.1);
        Assert.InRange(missing[0] / missing[1], 3.5, 4.5);
        Assert.InRange(missing[1] / missing[2], 3.5, 4.5);
    }

    /// <summary>**Chromaticity-universal anchor** (Tier 1 derived 2026-05-07):
    /// CΨ_block(0) = 1/4 EXACTLY for any (N, n), here at c = 3 and 4.
    /// M_block equal cells of 1/(2√M_block) give
    /// M_block · (1/(2√M_block))² = 1/4 regardless of how the entries split across
    /// HD channels. The 1/4 Mandelbrot boundary instances at every coherence block.</summary>
    [Theory]
    [InlineData(5, 2)]   // c=3, popcount-2 ↔ popcount-3, M=100
    [InlineData(6, 2)]   // c=3, M=300
    [InlineData(7, 2)]   // c=3, M=735
    [InlineData(7, 3)]   // c=4 (mid-chain), M=1225
    [InlineData(8, 3)]   // c=4, M=3136 — heavy but tractable
    public void InitialCPsiBlock_EqualsOneQuarter_ChromaticityUniversal(int N, int n)
    {
        var block = new CoherenceBlock(N, n, gammaZero: 0.05);
        var trajectory = BlockCpsiTrajectory.Build(block, q: 1.0, timeGrid: new[] { 0.0 });
        double cpsi0 = trajectory.CPsiInitial;
        Assert.True(Math.Abs(cpsi0 - 0.25) < 1e-10,
            $"N={N}, n={n}, c={block.C}: CΨ_block(0) = {cpsi0:F12}, expected 0.25 within 1e-10. " +
            $"Chromaticity-universal algebraic identity should hold exactly.");
    }

    /// <summary>The closed-form prediction at t=0 equals 1/4 exactly across c=2..6
    /// — pure combinatorial identity, no numerical EVD involved (the closed form is
    /// just a sum of binomials weighted by exponentials at t=0).</summary>
    [Theory]
    [InlineData(5, 1)]   // c=2
    [InlineData(5, 2)]   // c=3
    [InlineData(7, 3)]   // c=4
    [InlineData(9, 4)]   // c=5
    [InlineData(11, 5)]  // c=6
    public void ClosedForm_PinsQuarter_AtZero(int N, int n)
    {
        double predicted = BlockCpsiClosedForm.At(N, n, gammaZero: 0.05, t: 0.0);
        Assert.True(Math.Abs(predicted - 0.25) < 1e-12,
            $"N={N}, n={n}: closed-form C_block(0) = {predicted:F14}, expected 0.25.");
    }

    /// <summary>Theorem 2 of PROOF_BLOCK_CPSI_QUARTER: for any pure state
    /// |ψ⟩ = α|D_n⟩ + β|D_{n+1}⟩ with |α|²+|β|²=1, C_block(0) = |α|²|β|² ≤ 1/4
    /// with equality iff |α|=|β|=1/√2. Construct asymmetric Dicke superpositions
    /// directly as Liouville-space vectors and verify the formula.</summary>
    [Theory]
    [InlineData(5, 0.5, 0.5, 0.25)]      // symmetric — equals the upper bound
    [InlineData(5, 0.6, 0.4, 0.24)]      // |α|² = 0.6, |β|² = 0.4 → 0.24
    [InlineData(5, 0.8, 0.2, 0.16)]      // |α|² = 0.8, |β|² = 0.2 → 0.16
    [InlineData(5, 0.9, 0.1, 0.09)]      // strongly asymmetric
    [InlineData(7, 0.5, 0.5, 0.25)]      // c=2 N=7 symmetric
    [InlineData(5, 0.7, 0.3, 0.21)]      // c=2 N=5
    public void Theorem2_AsymmetricDicke_CBlockEqualsAlphaSquaredBetaSquared(
        int N, double alphaSquared, double betaSquared, double expectedC)
    {
        // |ψ⟩ = α|D_1⟩ + β|D_2⟩ at the c=2 (popcount-1, popcount-2) block.
        // Block element ρ_ab = α·β*·⟨a|D_1⟩·⟨D_2|b⟩ = α·β/√M (real for real α, β).
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        int M = block.Basis.MTotal;
        double alpha = Math.Sqrt(alphaSquared);
        double beta = Math.Sqrt(betaSquared);
        double rhoEntry = alpha * beta / Math.Sqrt(M);
        var rho0 = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>.Build.Dense(
            M, _ => new System.Numerics.Complex(rhoEntry, 0.0));

        var trajectory = BlockCpsiTrajectory.BuildFromInitial(
            block, q: 1.0, rho0, timeGrid: new[] { 0.0 });

        double measured = trajectory.CBlockTrajectory[0];
        Assert.True(Math.Abs(measured - expectedC) < 1e-10,
            $"N={N}, |α|²={alphaSquared}, |β|²={betaSquared}: " +
            $"measured C_block={measured:F8}, expected={expectedC:F8} = α²·β².");

        // Also verify the bound: C_block ≤ 1/4 always.
        Assert.True(measured <= 0.25 + 1e-10,
            $"Theorem 2 upper bound violated: C_block = {measured:F8} > 1/4");
    }

    /// <summary>Theorem 2 beyond two sectors: for a pure state C_block(popcount-n, popcount-(n+1))
    /// is p_n · p_{n+1}, so mass at other popcounts leaves it below 1/4.
    /// For (|vac⟩ + |D_1⟩ + |D_2⟩)/√3 (equal mass on
    /// popcount-0, 1, 2), p_1 = p_2 = 1/3, so C_block(popcount-1, popcount-2) = 1/9.
    /// Verifies the bound structure beyond the 2-sector pure-state case.</summary>
    [Theory]
    [InlineData(5)]
    [InlineData(7)]
    public void Theorem2_ThreeSectorState_ReducesCBlockToOneNinth(int N)
    {
        // |ψ⟩ = (|vac⟩ + |D_1⟩ + |D_2⟩)/√3 has p_0 = p_1 = p_2 = 1/3.
        // The (popcount-1, popcount-2) block element ρ_ab = (1/3) · ⟨a|D_1⟩⟨D_2|b⟩
        // = (1/3) / √(M_block). Block content C_block = M·(1/(9M)) = 1/9.
        var block = new CoherenceBlock(N, n: 1, gammaZero: 0.05);
        int M = block.Basis.MTotal;
        double rhoEntry = (1.0 / 3.0) / Math.Sqrt(M);
        var rho0 = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>.Build.Dense(
            M, _ => new System.Numerics.Complex(rhoEntry, 0.0));

        var trajectory = BlockCpsiTrajectory.BuildFromInitial(
            block, q: 1.0, rho0, timeGrid: new[] { 0.0 });

        double measured = trajectory.CBlockTrajectory[0];
        const double expected = 1.0 / 9.0;
        Assert.True(Math.Abs(measured - expected) < 1e-10,
            $"N={N}: 3-sector state gave C_block = {measured:F8}, expected 1/9 = {expected:F8}");

        // Theorem 2 universal bound check
        Assert.True(measured <= 0.25 + 1e-10,
            $"Theorem 2 universal bound violated at 3-sector state: C_block = {measured:F8}");

        // Stronger: this state achieves the p_n·p_{n+1} = 1/9 sub-bound.
        // p_n + p_{n+1} = 2/3 < 1, so AM-GM ceiling is (1/3)² = 1/9.
        Assert.True(Math.Abs(measured - (1.0/3.0) * (1.0/3.0)) < 1e-10);
    }
}
