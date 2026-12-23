using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Symmetry;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;

namespace RCPsiSquared.Core.Tests.Symmetry;

/// <summary>Native C# verification of F50's claim that the Liouvillian of a
/// Heisenberg chain + uniform Z-dephasing has exactly <c>2N</c> purely-real
/// eigenvalues at Re = −2γ (the weight-1 pure-sector line, not necessarily the
/// full spectrum's first nonzero decay rate; the SWAP-
/// invariant conserved operators T_c^{(a)} for a ∈ {X, Y}, c = 0..N−1).
///
/// <para>Builds L via <c>ChainSystem.BuildLiouvillian()</c>, eigendecomposes,
/// counts eigenvalues whose real part is within tolerance of −2γ AND whose
/// imaginary part is within tolerance of 0, and verifies the count matches
/// <c>F50.TotalDegeneracy(N) = 2N</c>. Tested at J = γ = 1 for N = 2..5.</para>
///
/// <para>The WeightOneCommutant tests count the operators themselves, by a rank modulo a prime, on every
/// connected graph with two to five sites and equal bonds: 2N, and 8 on the triangle
/// (docs/proofs/PROOF_WEIGHT1_UPPER_BOUND.md).</para>
///
/// <para>The count 2N holds at every γ/J outside a finite exceptional set,
/// where a diagonal joint-popcount block (p, p) puts real modes that are not
/// SWAP-invariants exactly on −2γ. In this C# spin convention J_s = 4J (Pauli),
/// so J_s = 2γ is γ = 2J, the N = 2 exceptional point, where the count is 6. Two tests
/// (ExceptionalCoupling_*) pin that point and the N = 3 chain's γ/J = √3. J = γ = 1 here is γ/J = 4 (Pauli), outside every
/// exceptional set computed for N ≤ 4 and the N = 5 chain (PROOF_WEIGHT1_DEGENERACY § The count at
/// exceptional couplings).</para>
/// </summary>
public class F50NativeEigenvalueCountTests
{
    private const double Gamma = 1.0;
    private const double J = 1.0;
    private const double Tol = 1e-6;

    private static int CountPureRealEigenvaluesAt(int N, double targetRealPart, double j = J)
    {
        var L = new ChainSystem(N: N, J: j, GammaZero: Gamma,
                                HType: HamiltonianType.Heisenberg,
                                Topology: TopologyKind.Chain).BuildLiouvillian();
        var eigs = L.Evd().EigenValues.ToArray();
        return eigs.Count(lam =>
            Math.Abs(lam.Real - targetRealPart) < Tol &&
            Math.Abs(lam.Imaginary) < Tol);
    }

    private static F50WeightOneDegeneracyPi2Inheritance BuildClaim() =>
        new F50WeightOneDegeneracyPi2Inheritance(new Pi2DyadicLadderClaim());

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void NativeSpectrum_HasExactly2N_PureRealEigenvaluesAtMinusTwoGamma(int N)
    {
        // F50.TotalDegeneracy(N) = 2N must equal the count of pure-real
        // eigenvalues at Re = −2γ in the actual Liouvillian spectrum.
        var f50 = BuildClaim();
        int expected = f50.TotalDegeneracy(N);
        double target = f50.EigenvaluePosition(Gamma);  // −2γ
        int actual = CountPureRealEigenvaluesAt(N, target);
        Assert.Equal(expected, actual);
    }

    [Theory]
    [InlineData(2, 4)]
    [InlineData(3, 6)]
    [InlineData(4, 8)]
    [InlineData(5, 10)]
    public void NativeSpectrum_Matches_F50_TotalDegeneracy(int N, int expected2N)
    {
        // Direct check against the integer constant 2N for N = 2..5 at J = γ = 1.
        int actual = CountPureRealEigenvaluesAt(N, -2.0 * Gamma);
        Assert.Equal(expected2N, actual);
    }

    [Fact]
    public void ExceptionalCoupling_N2_AtJsEqualTwoGamma_CountIsSix()
    {
        // N = 2 at J_s = 2γ (γ = 2J Pauli): the (1,1) pair λ² + 4γλ + 16J² has its double root on
        // −2γ (a defective pair; in floating point it splits by ~1e-8, inside the window), so the
        // line holds 2N + 2 = 6 real eigenvalues.
        Assert.Equal(6, CountPureRealEigenvaluesAt(2, -2.0 * Gamma, j: 2.0 * Gamma));
    }

    [Fact]
    public void ExceptionalCoupling_N3Chain_AtGammaOverJEqualSqrt3_CountIsEight()
    {
        // N = 3 chain at γ/J = √3 (Pauli), J_s = 4γ/√3: one real mode from the (1,1) block and one
        // from (2,2) join the line, semisimple, so the count is 2N + 2 = 8.
        Assert.Equal(8, CountPureRealEigenvaluesAt(3, -2.0 * Gamma, j: 4.0 * Gamma / Math.Sqrt(3.0)));
    }

    [Fact]
    public void NativeSpectrum_NoExtraPureRealAtThreeGamma()
    {
        // Adjacent grid positions (Re = -γ, Re = -3γ) should NOT have 2N
        // pure-real eigenvalues; F50 is specific to Re = -2γ. At N = 3
        // these positions are not on the F50 grid; expect zero or far-from-2N
        // count.
        const int N = 3;
        int countAtMinusGamma = CountPureRealEigenvaluesAt(N, -Gamma);
        int countAtMinusThreeGamma = CountPureRealEigenvaluesAt(N, -3.0 * Gamma);
        Assert.NotEqual(2 * N, countAtMinusGamma);
        Assert.NotEqual(2 * N, countAtMinusThreeGamma);
    }

    // ────────────────────────────────────────────────────────────────────
    // The triangle
    // ────────────────────────────────────────────────────────────────────
    //
    // On a connected graph with equal bonds the count is 2N but on the triangle
    // (N = 3, all three bonds), where it is 8. The two extra operators have
    // weight 1 and commute with the sum of the three bonds and with none of the
    // three: the antisymmetrised words of X, Z, I and of Y, Z, I, two copies of
    // the sign representation of S_3 (PROOF_WEIGHT1_DEGENERACY, "The triangle's
    // two extra operators").

    [Fact]
    public void NativeSpectrum_K3N3_Anomaly_Has8PureRealAtMinusTwoGamma()
    {
        // The ring at N = 3 is the triangle: 8 pure-real Liouvillian
        // eigenvalues at Re = -2γ, two more than 2N = 6.
        var L = new ChainSystem(N: 3, J: J, GammaZero: Gamma,
                                HType: HamiltonianType.Heisenberg,
                                Topology: TopologyKind.Ring).BuildLiouvillian();
        int count = L.Evd().EigenValues.Count(lam =>
            Math.Abs(lam.Real - (-2.0 * Gamma)) < Tol &&
            Math.Abs(lam.Imaginary) < Tol);
        Assert.Equal(8, count);
    }

    [Fact]
    public void NativeSpectrum_K3N3_AllExtrasAreInKerOfHCommutator()
    {
        // All 8 modes commute with H (||[H, A]|| < 1e-10), so the two beyond
        // 2N are operators that commute with H, not modes that mix weights.
        var H = BuildHeisenbergRingN3();
        var L = BuildLiouvillianN3FromH(H);
        var evd = L.Evd();
        var eigs = evd.EigenValues.ToArray();
        var vecs = evd.EigenVectors;

        // Build commutator superop [H, ·] in vec form.
        var I = Matrix<Complex>.Build.DenseIdentity(8);
        var C = I.KroneckerProduct(H) - H.Transpose().KroneckerProduct(I);

        int countInKer = 0;
        for (int k = 0; k < eigs.Length; k++)
        {
            var lam = eigs[k];
            if (Math.Abs(lam.Real - (-2.0 * Gamma)) > Tol ||
                Math.Abs(lam.Imaginary) > Tol) continue;
            var v = vecs.Column(k);
            var Hv = C * v;
            double norm = Hv.L2Norm();
            if (norm < 1e-10) countInKer++;
        }
        Assert.Equal(8, countInKer);
    }

    [Fact]
    public void NativeSpectrum_LowerBoundAt2N_HoldsForAllTestedTopologies()
    {
        // The 2N sums commute with H on every graph, so the count is at least
        // 2N; read at N = 3 on chain, ring (the triangle) and star (the chain
        // relabelled).
        var topologies = new[]
        {
            (Label: "Chain N=3", Topo: TopologyKind.Chain, ExpectedAtLeast: 6),
            (Label: "Ring/K_3 N=3", Topo: TopologyKind.Ring, ExpectedAtLeast: 6),
            (Label: "Star N=3", Topo: TopologyKind.Star, ExpectedAtLeast: 6),
        };
        foreach (var t in topologies)
        {
            var L = new ChainSystem(N: 3, J: J, GammaZero: Gamma,
                                    HType: HamiltonianType.Heisenberg,
                                    Topology: t.Topo).BuildLiouvillian();
            int count = L.Evd().EigenValues.Count(lam =>
                Math.Abs(lam.Real - (-2.0 * Gamma)) < Tol &&
                Math.Abs(lam.Imaginary) < Tol);
            Assert.True(count >= t.ExpectedAtLeast,
                $"{t.Label}: F50 lower bound 2N = {t.ExpectedAtLeast} violated; got {count}");
        }
    }

    // ────────────────────────────────────────────────────────────────────
    // Nothing else commutes: the operators of XY-weight 1, counted by a rank modulo a prime
    // ────────────────────────────────────────────────────────────────────

    [Theory]
    [InlineData(2, 1)]
    [InlineData(3, 4)]
    [InlineData(4, 38)]
    [InlineData(5, 728)]
    public void WeightOneCommutant_EqualBonds_IsTwoN_OnEveryConnectedGraph_ButTheTriangle(int N, int connectedGraphs)
    {
        var f50 = BuildClaim();
        int graphs = 0;
        int pairs = N * (N - 1) / 2;
        for (int mask = 0; mask < 1 << pairs; mask++)
        {
            var strength = Enumerable.Range(0, pairs).Select(b => (long)((mask >> b) & 1)).ToArray();
            if (!IsConnected(N, strength)) continue;
            graphs++;
            bool triangle = N == 3 && mask == 0b111;
            int expected = triangle
                ? F50WeightOneDegeneracyPi2Inheritance.K3TripleN3ActualCount
                : f50.TotalDegeneracy(N);
            int found = WeightOneCommutant(N, strength);
            Assert.True(found == expected, $"N={N}, bonds [{string.Join(",", strength)}]: {found}, expected {expected}");
        }
        Assert.Equal(connectedGraphs, graphs);
    }

    [Theory]
    // pairs (0,1) (0,2) (0,3) (1,2) (1,3) (2,3); the square is 0-1-3-2
    [InlineData(new long[] { 2, 2, 1, 1, 2, 2 }, 12)]   // the diagonals weaker than the sides
    [InlineData(new long[] { 2, 2, 2, 2, 2, 2 }, 8)]
    [InlineData(new long[] { 3, 2, 1, 1, 2, 2 }, 8)]
    [InlineData(new long[] { 1, 2, 0, 0, 3, 5 }, 8)]    // the ring, one sign
    [InlineData(new long[] { 3, 3, 0, 0, 3, -2 }, 8)]   // both signs
    [InlineData(new long[] { 3, 3, 0, 0, 3, -1 }, 12)]  // both signs, and the inverse strengths add up to 0
    [InlineData(new long[] { 3, 0, 0, -1, 0, 2 }, 8)]   // the chain, both signs
    [InlineData(new long[] { 3, -2, 5, 0, 0, 0 }, 8)]   // the star, both signs
    public void WeightOneCommutant_UnequalBonds(long[] strength, int expected)
    {
        // Where every two sites are joined, strengths of one sign can hold more; on the ring only strengths of both signs, on a tree none.
        Assert.Equal(expected, WeightOneCommutant(4, strength));
    }

    private const long Prime = 1_000_000_007;

    private static IEnumerable<(int A, int B)> Pairs(int N) =>
        from a in Enumerable.Range(0, N) from b in Enumerable.Range(a + 1, N - a - 1) select (a, b);

    private static bool IsConnected(int N, long[] strength)
    {
        int reached = 1;
        for (int step = 0; step < N; step++)
            foreach (var ((a, b), s) in Pairs(N).Zip(strength))
                if (s != 0 && ((reached >> a) & 1) != ((reached >> b) & 1)) reached |= 1 << a | 1 << b;
        return reached == (1 << N) - 1;
    }

    /// <summary>Dimension of the operators of XY-weight 1 that commute with Σ_b J_b·SWAP_b. The part W that
    /// turns one 0 into a 1 splits by the number of ones and is a number per cell |x + j⟩⟨x|; the part that
    /// turns a 1 into a 0 is its adjoint and counts once more. The rank is taken modulo a prime, which can only
    /// overcount the operators, and the 2N sums T_c are there on every graph, so a count of 2N is exact.</summary>
    private static int WeightOneCommutant(int N, long[] strength)
    {
        var bonds = Pairs(N).Zip(strength).Where(b => b.Second != 0).ToArray();
        int total = 0;
        for (int p = 0; p < N; p++)
        {
            var cells = (from x in Enumerable.Range(0, 1 << N)
                         where BitOperations.PopCount((uint)x) == p
                         from j in Enumerable.Range(0, N)
                         where ((x >> j) & 1) == 0
                         select (To: x | 1 << j, From: x)).ToArray();
            var rows = new Dictionary<(int To, int From), long[]>();
            void Add(int to, int from, int cell, long value)
            {
                if (!rows.TryGetValue((to, from), out var row)) rows[(to, from)] = row = new long[cells.Length];
                row[cell] = ((row[cell] + value) % Prime + Prime) % Prime;
            }
            for (int cell = 0; cell < cells.Length; cell++)
                foreach (var ((a, b), s) in bonds)
                {
                    Add(Swap(cells[cell].To, a, b), cells[cell].From, cell, s);
                    Add(cells[cell].To, Swap(cells[cell].From, a, b), cell, -s);
                }
            total += cells.Length - RankModPrime(rows.Values.ToList(), cells.Length);
        }
        return 2 * total;
    }

    private static int Swap(int x, int a, int b) =>
        ((x >> a) & 1) == ((x >> b) & 1) ? x : x ^ (1 << a) ^ (1 << b);

    private static int RankModPrime(List<long[]> rows, int columns)
    {
        int rank = 0;
        for (int col = 0; col < columns && rank < rows.Count; col++)
        {
            int pivot = rows.FindIndex(rank, r => r[col] != 0);
            if (pivot < 0) continue;
            (rows[rank], rows[pivot]) = (rows[pivot], rows[rank]);
            long inverse = (long)BigInteger.ModPow(rows[rank][col], Prime - 2, Prime);
            for (int r = rank + 1; r < rows.Count; r++)
            {
                if (rows[r][col] == 0) continue;
                long factor = rows[r][col] * inverse % Prime;
                for (int k = col; k < columns; k++)
                    rows[r][k] = ((rows[r][k] - factor * rows[rank][k]) % Prime + Prime) % Prime;
            }
            rank++;
        }
        return rank;
    }

    private static ComplexMatrix BuildHeisenbergRingN3() =>
        new ChainSystem(N: 3, J: J, GammaZero: 0.0,
                        HType: HamiltonianType.Heisenberg,
                        Topology: TopologyKind.Ring).BuildHamiltonian();

    private static ComplexMatrix BuildLiouvillianN3FromH(ComplexMatrix H) =>
        new ChainSystem(N: 3, J: J, GammaZero: Gamma,
                        HType: HamiltonianType.Heisenberg,
                        Topology: TopologyKind.Ring).BuildLiouvillian();
}
