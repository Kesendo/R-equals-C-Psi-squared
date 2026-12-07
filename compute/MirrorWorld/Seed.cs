using System.Numerics;

namespace MirrorWorld;

// The Conway-Jones family of a vanishing mode triple (Acta Arith. 30 (1976), Thm 6: every
// conjugation-symmetric vanishing sum of six 2n-th roots of unity is one of exactly three kinds).
// Triv: the self-mirror shape {k, n/2, n-k} (lam_{n/2} = 0 and lam_k + lam_{n-k} = 0), even n only.
// Rot3: a rotation triple (angles spaced 2pi/3), needs 3 | n; sum lam^2 = 6 exactly.
// Pent: the pentagonal family, needs 15 | n; sum lam^2 = 4 exactly.
public enum TripleFamily { Triv, Rot3, Pent }

// The within-block self-dual seed (adopted 2026-07-07 from the F89 seed-existence reduction,
// experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md + docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md).
//
// Mirror.cs holds the BETWEEN-block folds (t / f_P / f_Q map one block onto another, exactly). This
// holds the WITHIN-block self-duality the folds leave untouched: the point where a state meets the
// mirror's null -- self-orthogonal under the transpose bilinear form, v^T v = 0 -- a DEFECTIVE seed.
// That finite-q locus, its shadow and its eigenvector holonomy are EIGEN-stories and PATHS, so they stay
// outside. What stays inside is the associated endpoint-nullity surplus, held as a COUNT with no
// eigensolver; it is not itself an existence or Jordan-character certificate.
//
// The (1,2) block is the affine pencil L(q) = A + q*C: A = diag(-2*gamma*n_diff) (the Pair rate, two
// rungs n_diff in {1,3}); C = the hop part (ket hop -i, bra hop +i per bond, so C/i is a 0/+-1 integer
// matrix). Count the endpoint-nullity surplus associated with the real-strand problem (F89):
//
//   r(inf) = nullity(C)                            (asymptotically-real endpoint surrogate)
//   r(0+)  = sum over rungs of nullity(P_r C P_r)  (zero-first-order-shift endpoint surrogate)
//   surplus = r(0+) - r(inf).
//
// Proven surplus = N-1 for every ODD N: the chain's unmirrorable middle site supplies an exact rank
// imbalance. The surplus counts lost real strands, not seeds: turning it into a literal finite-q drop
// and then a defective EP needs further spectral and character premises, which the main repo holds at
// its own grades (the drop probed exactly at N=5,7,9 and measured at N=11; the character certified at
// N=5,7,9 and classified at N=11; at every resonant N, IsResonant below, the twinning degeneracy proved
// over Q(i) and the twins' departure from the real axis measured at N=11 and 17; the drop as a count
// and the character both open beyond N=11). This object holds the endpoint count, never the locus or
// Jordan character. For EVEN N the surplus is 0; whether accidental seeds exist is a separate question
// this count does not settle. Ranks over GF(p) by exact integer Gaussian elimination (the genre of Hardness's GF(2)[x]); a rank mod p can only DROP at a bad prime, so
// the max over two primes pins the true rank (exact for the N run here, verified against F89's table).
//
// SCOPE (do not naively extend; verified from below 2026-07-08). This surplus theorem is for the OPEN
// CHAIN (1,2) block ONLY. The same nullity construction on other blocks or topologies is not a seed
// count: on the RING it is an artifact (surplus -4 at N=4 where the actual
// real-eigenvalue count-change is 0 -- the cyclic structure breaks the rung-nullity = real-count
// correspondence the chain proof rests on); on the STAR the real strands do drain (12 -> 0 at N=4, even N,
// the hub being its own kind of unmirrorable seat), but whether those transitions are DEFECTIVE needs the
// Riesz EP-character instrument, not this count. A topology/block map of seeds is a separate careful arc.
public sealed class Seed : GameObject
{
    public int N { get; }
    public double Gamma { get; }
    readonly (int a, int b)[] bonds;

    public Seed(World world, int n, double gamma) : base(world)
    {
        N = n;
        Gamma = gamma;
        bonds = Topology.Chain(n);
    }

    // left: what the seed object produces itself.
    public override IReadOnlyList<string> Own => new[] { "count", "rungs" };

    // the endpoint-nullity surplus and its two halves, plus the per-rung breakdown.
    public (int RInf, int R0, int Surplus, (int NDiff, int Dim, int Nullity)[] Parts) Count()
    {
        var (rung, M, dim) = BuildPencil();
        var all = Enumerable.Range(0, dim).ToArray();
        int rInf = dim - Rank(M, all);

        var byRung = new SortedDictionary<int, List<int>>();
        for (int i = 0; i < dim; i++)
        {
            if (!byRung.TryGetValue(rung[i], out var list)) { list = new List<int>(); byRung[rung[i]] = list; }
            list.Add(i);
        }
        int r0 = 0;
        var parts = new List<(int, int, int)>();
        foreach (var (nd, idx) in byRung)
        {
            int nl = idx.Count - Rank(M, idx.ToArray());
            parts.Add((nd, idx.Count, nl));
            r0 += nl;
        }
        return (rInf, r0, r0 - rInf, parts.ToArray());
    }

    // ---- the fusion-resonance count, closed (adopted 2026-07-12; same doc, Piece 3 + the 2026-07-10c
    // resonance criterion). PROVED for every N, even N included: nullity(C) = 3*Z3, where Z3 counts the
    // unordered mode triples a < b < c with lam_a + lam_b + lam_c = 0 (Step 4's cyclotomic integrality
    // kills every degenerate relation, so r(inf) is exactly divisible by 3). For ODD N the Conway-Jones
    // closed form: Z3 = (N-1)/2 + [3|n]*(n/3 - 2) + 2*[15|n], n = N+1 (criterion and TRIV/PENT counts
    // proved; the ROT3 multiplicity n/3 - 2 verified, not derived). RESONANT -- the kernel exceeding the
    // always-present TRIV floor -- iff 3 | N+1 and N >= 11; the next resonant N after 17 is 23, not 29.
    // The even rows carry no closed form here (n odd, no TRIV family); their Z3 is still forced by the
    // divisibility (N = 8: r(inf) = 6, Z3 = 2, the 2cos(pi/9) family -- the smallest even laboratory of
    // the twinning arc, run 2026-07-12).
    public static int Z3FromRInf(int rInf) =>
        rInf % 3 == 0 ? rInf / 3
                      : throw new InvalidOperationException($"r(inf) = {rInf} not divisible by 3: the 3*Z3 theorem broke");

    public static int Z3ClosedFormOdd(int nSites)
    {
        if (nSites % 2 == 0) throw new ArgumentException("the closed form is the odd-N Conway-Jones count", nameof(nSites));
        int n = nSites + 1;
        return (nSites - 1) / 2 + (n % 3 == 0 ? n / 3 - 2 : 0) + (n % 15 == 0 ? 2 : 0);
    }

    // the criterion is the ODD-N statement (the twinning arc's "kernel exceeds the TRIV floor"); at
    // even N there is no TRIV floor and the notion does not apply, so the predicate is false there.
    public static bool IsResonant(int nSites) => nSites % 2 == 1 && nSites >= 11 && (nSites + 1) % 3 == 0;

    // ---- the coupled-level law (adopted 2026-07-12; same doc, the 2026-07-10d section "The twinning
    // is a selection rule, and the level law is one line"). DERIVED, uniform in N: the pair block of a
    // vanishing triple is X = a*[[1,1,0],[1,2,1],[0,1,1]] with spec (3,1,0) structural (the exact 0 is
    // the totally antisymmetric lift, an eigenvector of the full hop), so spec(X) = (3a, a, 0), and
    // a*n = 12 - sum_{k in triple} lam_k^2 -- an INTEGER for the paired families: 6 (Rot3) and 8 (Pent),
    // giving pair levels (18/n, 6/n) and (24/n, 8/n). What comes home is the closed arithmetic: the
    // triple inventory (exact, cyclotomic over GF(p)) and the integer levels. The Gram construction of
    // X itself (K_26, the Slater lifts) and the Y = 0 / cross-triple certificates are eigen-stories and
    // stay in the main repo (simulations/y_zero_and_level_law.py is the from-below verifier there).

    // every unordered mode triple k1 < k2 < k3 with lam_{k1} + lam_{k2} + lam_{k3} = 0, lam_k =
    // 2cos(k pi/n), n = N+1 -- found EXACTLY, no floating point: lam_k = zeta^k + zeta^{-k} with zeta a
    // primitive 2n-th root of unity in GF(p), p = 1 (mod 2n), tested over two primes. A true zero is
    // zero mod every p, so this can only OVERcount (a false zero mod both primes); the tie
    // #triples = Z3 = r(inf)/3 against the independent rank computation (a PROVED equality) pins it.
    public (int K1, int K2, int K3, TripleFamily Family)[] VanishingTriples()
    {
        int n = N + 1;
        var (p1, l1) = CyclotomicLambdas(n, 0);
        var (p2, l2) = CyclotomicLambdas(n, p1);
        var found = new List<(int, int, int, TripleFamily)>();
        for (int a = 1; a <= N; a++)
            for (int b = a + 1; b <= N; b++)
                for (int c = b + 1; c <= N; c++)
                {
                    if ((l1[a] + l1[b] + l1[c]) % p1 != 0) continue;
                    if ((l2[a] + l2[b] + l2[c]) % p2 != 0) continue;
                    found.Add((a, b, c, Classify(n, a, b, c, l1, p1, l2, p2)));
                }
        return found.ToArray();
    }

    // the family, exactly: Triv by its integer index shape; else by sum lam^2 = 6 (Rot3) or 4 (Pent)
    // mod both primes, each guarded by its divisibility precondition. Anything else means the
    // Conway-Jones classification broke -- throw, never mislabel.
    static TripleFamily Classify(int n, int a, int b, int c, long[] l1, long p1, long[] l2, long p2)
    {
        if (n % 2 == 0 && 2 * b == n && a + c == n) return TripleFamily.Triv;
        long s1 = (l1[a] * l1[a] + l1[b] * l1[b] + l1[c] * l1[c]) % p1;
        long s2 = (l2[a] * l2[a] + l2[b] * l2[b] + l2[c] * l2[c]) % p2;
        if (s1 == 6 && s2 == 6)
            return n % 3 == 0 ? TripleFamily.Rot3
                              : throw new InvalidOperationException($"sum lam^2 = 6 at ({a},{b},{c}) but 3 does not divide n = {n}: Conway-Jones broke");
        if (s1 == 4 && s2 == 4)
            return n % 15 == 0 ? TripleFamily.Pent
                               : throw new InvalidOperationException($"sum lam^2 = 4 at ({a},{b},{c}) but 15 does not divide n = {n}: Conway-Jones broke");
        throw new InvalidOperationException($"unclassified vanishing triple ({a},{b},{c}) at n = {n}: Conway-Jones broke");
    }

    // the paired levels, times n (exact integers): spec(X) = (3a, a, 0) with a*n = 12 - sum lam^2 = 6
    // (Rot3) or 8 (Pent), so the twinned E-level pair is (18/n, 6/n) or (24/n, 8/n). Triv is
    // self-mirror -- no partner to twin with -- and its a*n = 12 - 2*lam_k^2 is k-dependent, not an
    // integer datum; asking for its pair levels is a category error, so it throws.
    public static (int HighTimesN, int LowTimesN, int Zero) PairLevelsTimesN(TripleFamily family) => family switch
    {
        TripleFamily.Rot3 => (18, 6, 0),
        TripleFamily.Pent => (24, 8, 0),
        _ => throw new InvalidOperationException("Triv is self-mirror: no mirror pair, no paired levels (spec(X) = (3a,a,0) still holds, with a*n = 12 - 2*lam_k^2, k-dependent)"),
    };

    // the structural factor: spec [[1,1,0],[1,2,1],[0,1,1]] = (3,1,0), verified here by the exact
    // integer characteristic polynomial x^3 - 4x^2 + 3x = x(x-1)(x-3) -- trace 4, principal-minor sum 3,
    // determinant 0, and p(0) = p(1) = p(3) = 0. The 3:1 ratio and the exact uncoupled 0 are this
    // matrix's, not any particular N's. No eigensolver: three integer coefficients, three integer roots.
    public static (int High, int Low, int Zero) CouplingShapeSpectrum()
    {
        int[,] B = { { 1, 1, 0 }, { 1, 2, 1 }, { 0, 1, 1 } };
        int trace = B[0, 0] + B[1, 1] + B[2, 2];
        int minors = (B[0, 0] * B[1, 1] - B[0, 1] * B[1, 0])
                   + (B[0, 0] * B[2, 2] - B[0, 2] * B[2, 0])
                   + (B[1, 1] * B[2, 2] - B[1, 2] * B[2, 1]);
        int det = B[0, 0] * (B[1, 1] * B[2, 2] - B[1, 2] * B[2, 1])
                - B[0, 1] * (B[1, 0] * B[2, 2] - B[1, 2] * B[2, 0])
                + B[0, 2] * (B[1, 0] * B[2, 1] - B[1, 1] * B[2, 0]);
        if (trace != 4 || minors != 3 || det != 0)
            throw new InvalidOperationException($"char poly of the coupling shape is not x^3 - 4x^2 + 3x (trace {trace}, minors {minors}, det {det})");
        foreach (int r in new[] { 0, 1, 3 })
            if (r * r * r - trace * r * r + minors * r - det != 0)
                throw new InvalidOperationException($"{r} is not a root of the coupling-shape char poly");
        return (3, 1, 0);
    }

    // lam_k mod p for k = 1..N (index 0 unused): lam_k = zeta^k + zeta^{-k}, zeta a primitive 2n-th
    // root of unity in GF(p). The prime is the first p = 1 (mod 2n) above max(previous, 10^6).
    static (long P, long[] Lam) CyclotomicLambdas(int n, long above)
    {
        int order = 2 * n;
        for (long k = (Math.Max(above, 1_000_000L)) / order + 1; ; k++)
        {
            long p = order * k + 1;
            if (!ModP.IsPrime(p)) continue;
            long zeta = ModP.RootOfOrder(order, p);
            if (zeta == 0) continue;
            var lam = new long[n];
            for (int m = 1; m < n; m++)
                lam[m] = (ModP.ModPow(zeta, m, p) + ModP.ModPow(zeta, order - m, p)) % p;
            return (p, lam);
        }
    }

    // ---- the (1,2) pencil, from the atoms: rung n_diff per basis index, and the integer hop M = C/i ----
    (int[] rung, int[,] M, int dim) BuildPencil()
    {
        var kets = Configs(N, 1);
        var bras = Configs(N, 2);
        var ki = new Dictionary<int, int>();
        for (int i = 0; i < kets.Count; i++) ki[kets[i]] = i;
        var bi = new Dictionary<int, int>();
        for (int i = 0; i < bras.Count; i++) bi[bras[i]] = i;
        int nb = bras.Count, dim = kets.Count * nb;

        var rung = new int[dim];
        var M = new int[dim, dim];
        for (int ka = 0; ka < kets.Count; ka++)
            for (int bb = 0; bb < nb; bb++)
            {
                int col = ka * nb + bb;
                rung[col] = BitOperations.PopCount((uint)(kets[ka] ^ bras[bb]));   // n_diff, the Pair's read
                foreach (int a2 in Hops(kets[ka]))
                    M[ki[a2] * nb + bb, col] += -1;                                // ket hop: C/i = -1
                foreach (int b2 in Hops(bras[bb]))
                    M[ka * nb + bi[b2], col] += +1;                                // bra hop: C/i = +1
            }
        return (rung, M, dim);
    }

    // rank of the submatrix M[idx, idx] over the integers: ModP takes it as the max of the GF(p)
    // ranks at its two primes, exact, no eigensolver (the world's shared exact arithmetic).
    static int Rank(int[,] M, int[] idx)
    {
        int d = idx.Length;
        var rows = new long[d][];
        for (int i = 0; i < d; i++)
        {
            rows[i] = new long[d];
            for (int j = 0; j < d; j++) rows[i][j] = M[idx[i], idx[j]];
        }
        return ModP.Rank(rows);
    }

    // ---- shared atoms (the chain hop and the popcount basis, as everywhere in this world) ----
    int[] Hops(int c)
    {
        var moves = new List<int>();
        foreach (var (a, b) in bonds)
            if (((c >> a) & 1) != ((c >> b) & 1)) moves.Add(c ^ (1 << a) ^ (1 << b));
        return moves.ToArray();
    }

    static List<int> Configs(int n, int w)
    {
        var res = new List<int>();
        for (int m = 0; m < (1 << n); m++)
            if (BitOperations.PopCount((uint)m) == w) res.Add(m);
        return res;
    }
}
