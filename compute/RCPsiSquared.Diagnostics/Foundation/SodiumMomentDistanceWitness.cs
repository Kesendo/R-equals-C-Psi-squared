using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using RCPsiSquared.Core.Inspection;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The first odd centred moment of the sodium chain at three nuclei, set by the distance between a J₂ nucleus and
/// a J₁ nucleus (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>, the section on the odd moments, the paragraph "More nuclei").
/// At J₀ = 0, each nucleus with the J₁ jumps alone, the J₂ jumps alone or none, under a·I_zI_z + b·(I₊I₋ + I₋I₊) per bond,
/// the shortest walks with an odd number of jumps and a non-zero trace hold 3 + 4d terms, d the smallest length of a path
/// from a J₂ nucleus to a J₁ nucleus in the graph of the bonds with b ≠ 0.
///
/// <para>Two routes. The generator: L at three nuclei on the 4096 operators, built from the spin-3/2 matrices modulo one
/// prime p ≡ 1 (mod 12) below 2³¹ (√3 and i as ζ + ζ⁻¹ and ζ³ of a twelfth root of unity ζ), at one drawn point with every
/// splitting, offset and Ising term on, and p_k = Tr(L − μ)^k read as Σ_ij (A^m)_ij·(A^(m+1))_ji: on the chain of nuclei 0, 1, 2 with
/// J₂ on nucleus 0, J₁ on nucleus 2 and no rate on nucleus 1, p₃ = p₅ = p₇ = p₉ = 0 and p₁₁ = C₃·b₀₁⁴·b₁₂⁴·J₂·J₁²; on the
/// triangle p₃ = p₅ = 0 and p₇ = 16·C·b₀₂⁴·J₂·J₁², C = 7838208, the third nucleus untouched by the shortest walks; J₂ on the middle nucleus and
/// J₁ on both ends: p₇ = 16·C·J₂·(b₀₁⁴·J₁,₀² + b₁₂⁴·J₁,₂²), no cross term; J₂ on nucleus 0 and J₁ on nuclei 1 and 2: the
/// nearer pair alone; and as a control, J₂ on nuclei 0 and 1 and no rate on nucleus 2, where a turn about I_z pairs the
/// spectrum, p₃ to p₁₁ all zero.</para>
///
/// <para>The count, exact: C₃ = 11·4·(3/2)³·(48√3)²·S, the 11 rotations of a walk of eleven terms, the 4 choices of letters
/// with an even number of Y letters, the rates, the pair's side trace 48√3 on each side, and S the sum over the glued walks
/// with the J₂ jump first, those whose ket and bra words each hold one flip-flop of the bond between nuclei 1 and 2 between the two J₁ jumps, of
/// the product of nucleus 1's weights on the two sides, Tr(I₊I₋I₊I₋) = 34 where its four steps alternate and
/// Tr(I₊²I₋²) = 24 where they bunch (read from the spin matrices in the gauge σ = (1, √3, 2√3, 6)). S = 11894720 over 15120
/// walks, split 5360, 3640, 3640, 2480 by the weights (24, 24), (24, 34), (34, 24), (34, 34); C₃ = 12209121239040, against
/// the generator's p₁₁.</para>
///
/// <para>The side words, exact through four primes p ≡ 1 (mod 12) below 2³¹ (three for the Chinese remainder theorem, the
/// fourth agreeing), a route that presupposes the class of walks and so reads coefficients, not zeros: the sum over pairs of
/// side words on the 4ⁿ states, H the flip-flop part alone, the ket and bra steps within each gap interleaved in C(a + b, a)
/// ways. It gives C and C₃ again, the chain of four's C₄ = 75274023749802393600 (d = 3, p₁₅ at unit values) and, on the ring
/// of four with J₂ on nucleus 0 and J₁ on nucleus 2, p₁₁ = A(s⁴ + t⁴) + D(s³t + st³) + B·s²t² in the two paths s = b₀₁b₁₂,
/// t = b₀₃b₃₂, read at (1, 0), (±1, 1) and checked at (2, 1): A = 16·C₃, (A, D, B) = 5255331840·(37171, 265050, 546842),
/// and the discriminant of A·z² + D·z + (B − 2A) in z = s/t + t/s, −1687500·5255331840², negative, a corollary of the
/// rows before it. C and C₃ stand against other routes (the generator, the count); C₄ and the ring's coefficients against
/// the numbers of the Python twin, the same route at other primes. The sign (−1) for each Y letter is carried, and the
/// readings do not test it: the side words with an odd number of Y letters sum to zero.</para>
///
/// <para>Typed home <see cref="RCPsiSquared.Core.Symmetry.SodiumChainMirrorLadderClaim"/>; a child of
/// <see cref="SodiumMomentWordsWitness"/>.</para></summary>
public sealed class SodiumMomentDistanceWitness : IInspectable
{
    /// <summary>A reading modulo <see cref="Prime"/>: the value read beside the value the count says (null: not zero).</summary>
    public sealed record ModReading(string Label, long Read, long? Expected)
    {
        public bool Holds => Expected is { } e ? Read == e : Read != 0;
    }

    /// <summary>An exact reading.</summary>
    public sealed record ExactReading(string Label, BigInteger Read, BigInteger Expected)
    {
        public bool Holds => Read == Expected;
    }

    public static readonly BigInteger C = 7838208;
    public static readonly BigInteger C3 = BigInteger.Parse("12209121239040");

    public long Prime { get; }

    public IReadOnlyList<ModReading> GeneratorReadings { get; }

    public IReadOnlyList<ExactReading> CountReadings { get; }

    /// <summary>The side words: the pair and the chain of three against C and C₃, the chain of four's C₄ and the ring of four's quartic.</summary>
    public IReadOnlyList<ExactReading> SideWordReadings { get; }

    public bool Holds => GeneratorReadings.All(r => r.Holds) && CountReadings.All(r => r.Holds) && SideWordReadings.All(r => r.Holds);

    private readonly long _i, _s3, _half;

    public SodiumMomentDistanceWitness()
    {
        Prime = FindPrime();
        long z = TwelfthRoot(Prime);
        _i = Pow(z, 3, Prime);
        _s3 = (z + Pow(z, 11, Prime)) % Prime;
        _half = Pow(2, Prime - 2, Prime);
        if (Mul(_s3, _s3) != 3 || Mul(_i, _i) != Prime - 1)
            throw new InvalidOperationException("the roots of unity modulo p are not √3 and i");
        CountReadings = ReadCount();
        GeneratorReadings = ReadGenerator();
        SideWordReadings = ReadSideWords();
    }

    // ===== arithmetic modulo p =====

    private long Mul(long a, long b) => (long)((ulong)a * (ulong)b % (ulong)Prime);

    private long Mod(BigInteger x) => (long)(((x % Prime) + Prime) % Prime);

    private static long Pow(long a, long e, long p)
    {
        ulong r = 1, b = (ulong)(a % p), m = (ulong)p;
        while (e > 0) { if ((e & 1) == 1) r = r * b % m; b = b * b % m; e >>= 1; }
        return (long)r;
    }

    private static long FindPrime()
    {
        for (long x = (1L << 31) - 1; ; x--)
        {
            if (x % 12 != 1) continue;
            bool prime = true;
            for (long d = 2; d * d <= x; d++) if (x % d == 0) { prime = false; break; }
            if (prime) return x;
        }
    }

    private static long TwelfthRoot(long p)
    {
        for (long g = 2; ; g++)
        {
            long z = Pow(g, (p - 1) / 12, p);
            if (Pow(z, 6, p) == p - 1 && Pow(z, 4, p) != 1) return z;
        }
    }

    // ===== the generator at three nuclei =====

    private const int Nuclei = 3, Dim = 64, Ops = Dim * Dim;

    private sealed record Setting(long[] J1, long[] J2, long[] Q, long[] Omega, (int J, int K, long A, long B)[] Bonds);

    private static int Level(int s, int k) => (s >> (2 * (Nuclei - 1 - k))) & 3;

    private static int WithLevel(int s, int k, int l) => (s & ~(3 << (2 * (Nuclei - 1 - k)))) | (l << (2 * (Nuclei - 1 - k)));

    /// <summary>H on the 64 states, modulo p: q_k·ZZ_k + ω_k·I_z,k + Σ_bonds a·I_zI_z + b·(I₊I₋ + I₋I₊).</summary>
    private long[,] Hamiltonian(Setting s)
    {
        var h = new long[Dim, Dim];
        long Iz(int l) => Mul((3 - 2 * l + Prime) % Prime, _half); // m = 3/2 − l
        long ZZ(int l) => l is 0 or 3 ? 1 : Prime - 1;
        long Up(int l) => l switch { 1 => _s3, 2 => 2, 3 => _s3, _ => 0 }; // ⟨l−1|I₊|l⟩
        for (int st = 0; st < Dim; st++)
        {
            long diag = 0;
            for (int k = 0; k < Nuclei; k++)
                diag = (diag + Mul(s.Q[k] % Prime, ZZ(Level(st, k))) + Mul(s.Omega[k] % Prime, Iz(Level(st, k)))) % Prime;
            foreach (var (j, k, a, _) in s.Bonds)
                diag = (diag + Mul(a % Prime, Mul(Iz(Level(st, j)), Iz(Level(st, k))))) % Prime;
            h[st, st] = diag;
            foreach (var (j, k, _, b) in s.Bonds)
            {
                int lj = Level(st, j), lk = Level(st, k);
                // I₊ on j, I₋ on k: j goes l → l−1, k goes l → l+1
                if (lj >= 1 && lk <= 2)
                {
                    int t = WithLevel(WithLevel(st, j, lj - 1), k, lk + 1);
                    h[t, st] = (h[t, st] + Mul(b % Prime, Mul(Up(lj), Up(lk + 1)))) % Prime;
                }
                if (lk >= 1 && lj <= 2)
                {
                    int t = WithLevel(WithLevel(st, k, lk - 1), j, lj + 1);
                    h[t, st] = (h[t, st] + Mul(b % Prime, Mul(Up(lk), Up(lj + 1)))) % Prime;
                }
            }
        }
        return h;
    }

    /// <summary>The four jump letters of one nucleus as (row, column, value) on its four levels, |b₁b₂⟩ = level 2b₁ + b₂.</summary>
    private (int R, int C, long V)[] Letter(string s)
    {
        var e = new List<(int, int, long)>();
        for (int l = 0; l < 4; l++)
        {
            int b1 = l >> 1, b2 = l & 1;
            switch (s)
            {
                case "XI": e.Add((l ^ 2, l, 1)); break;
                case "YI": e.Add((l ^ 2, l, b1 == 0 ? _i : Prime - _i)); break;
                case "ZX": e.Add((l ^ 1, l, b1 == 0 ? 1 : Prime - 1)); break;
                case "ZY":
                    long y = b2 == 0 ? _i : Prime - _i;
                    e.Add((l ^ 1, l, b1 == 0 ? y : (Prime - y) % Prime)); break;
            }
        }
        return e.ToArray();
    }

    /// <summary>The centred generator A = L − μ as sparse rows on vec(ρ), index r·64 + c.</summary>
    private (int Col, long V)[][] Generator(Setting s)
    {
        var h = Hamiltonian(s);
        var jumps = new List<(int K, (int R, int C, long V)[] E, long Rate)>();
        for (int k = 0; k < Nuclei; k++)
        {
            long r1 = Mul(3 * s.J1[k] % Prime, _half), r2 = Mul(3 * s.J2[k] % Prime, _half);
            if (r1 != 0) { jumps.Add((k, Letter("ZX"), r1)); jumps.Add((k, Letter("ZY"), r1)); }
            if (r2 != 0) { jumps.Add((k, Letter("XI"), r2)); jumps.Add((k, Letter("YI"), r2)); }
        }
        // on the 64 states: P_{r', r} for each jump, one entry per column
        var full = jumps.Select(j =>
        {
            var to = new int[Dim]; var val = new long[Dim];
            for (int st = 0; st < Dim; st++)
                foreach (var (r, c, v) in j.E)
                    if (Level(st, j.K) == c) { to[st] = WithLevel(st, j.K, r); val[st] = v; }
            return (To: to, Val: val, j.Rate);
        }).ToArray();
        long mi = Prime - _i;
        var rows = new (int, long)[Ops][];
        long trace = 0;
        var diagShift = new long[Ops];
        for (int r = 0; r < Dim; r++)
            for (int c = 0; c < Dim; c++)
            {
                var acc = new Dictionary<int, long>();
                void Add(int col, long v) { acc[col] = ((acc.TryGetValue(col, out var o) ? o : 0) + v) % Prime; }
                // −i·(Hρ)_{rc} = −i Σ_r' H_{r r'} ρ_{r' c};  +i·(ρH)_{rc} = i Σ_c' ρ_{r c'} H_{c' c}
                for (int k = 0; k < Dim; k++)
                {
                    if (h[r, k] != 0) Add(k * Dim + c, Mul(mi, h[r, k]));
                    if (h[k, c] != 0) Add(r * Dim + k, Mul(_i, h[k, c]));
                }
                // γ·(PρP)_{rc} = γ·P_{r r'}·ρ_{r' c'}·P_{c' c}; P Hermitian, one entry per row and column
                foreach (var (to, val, rate) in full)
                {
                    int rp = Array.IndexOf(to, r), cp = to[c];
                    // P_{r, rp} = val[rp]; P_{cp... } : (PρP)_{rc} = Σ P_{r a} ρ_{a b} P_{b c}, P_{b c} nonzero for b = to[c]
                    Add(rp * Dim + cp, Mul(rate, Mul(val[rp], val[c])));
                    Add(r * Dim + c, Prime - rate);
                }
                int idx = r * Dim + c;
                trace = (trace + (acc.TryGetValue(idx, out var d) ? d : 0)) % Prime;
                rows[idx] = acc.Where(kv => kv.Value != 0).Select(kv => (kv.Key, kv.Value)).ToArray();
            }
        long mu = Mul(trace, Pow(Ops, Prime - 2, Prime));
        for (int idx = 0; idx < Ops; idx++)
        {
            var list = rows[idx].ToList();
            int at = list.FindIndex(e => e.Item1 == idx);
            if (at >= 0) list[at] = (idx, (list[at].Item2 - mu + Prime) % Prime); else list.Add((idx, (Prime - mu) % Prime));
            rows[idx] = list.Where(e => e.Item2 != 0).ToArray();
        }
        return rows;
    }

    private long[] Times((int Col, long V)[][] a, long[] x)
    {
        var y = new long[Ops * (long)Ops];
        ulong p = (ulong)Prime;
        Parallel.For(0, Ops, i =>
        {
            var acc = new ulong[Ops];
            foreach (var (j, v) in a[i])
            {
                long off = (long)j * Ops;
                for (int c = 0; c < Ops; c++) acc[c] = (acc[c] + (ulong)v * (ulong)x[off + c] % p) % p;
            }
            long o = (long)i * Ops;
            for (int c = 0; c < Ops; c++) y[o + c] = (long)acc[c];
        });
        return y;
    }

    private long Pairing(long[] a, long[] b)
    {
        ulong p = (ulong)Prime;
        var parts = new ulong[Ops];
        Parallel.For(0, Ops, i =>
        {
            ulong s = 0;
            for (int j = 0; j < Ops; j++) s = (s + (ulong)a[(long)i * Ops + j] * (ulong)b[(long)j * Ops + i] % p) % p;
            parts[i] = s;
        });
        ulong t = 0; foreach (var s in parts) t = (t + s) % p;
        return (long)t;
    }

    /// <summary>The odd p_k for k = 3, 5, …, kMax, as Σ_ij (A^m)_ij·(A^(m+1))_ji with k = 2m + 1.</summary>
    private Dictionary<int, long> OddMoments(Setting s, int kMax)
    {
        var a = Generator(s);
        var x = new long[Ops * (long)Ops];
        for (int i = 0; i < Ops; i++) foreach (var (j, v) in a[i]) x[(long)i * Ops + j] = v;
        var powers = new List<long[]> { x };
        var res = new Dictionary<int, long>();
        for (int m = 1; 2 * m + 1 <= kMax; m++)
        {
            powers.Add(Times(a, powers[m - 1]));
            res[2 * m + 1] = Pairing(powers[m - 1], powers[m]);
            if (powers.Count > 2) powers[m - 2] = null!;
        }
        return res;
    }

    private List<ModReading> ReadGenerator()
    {
        var d = new DeterministicRationals(20261215);
        long R() => d.Next(1, 9);
        long[] Some() => new[] { R(), R(), R() };
        var r = new List<ModReading>();
        long P4(long b) => Pow(b, 4, Prime);
        long c = Mod(C), c3 = Mod(C3);

        {   // the chain, J₂ on 0, J₁ on 2, nucleus 1 without a rate
            long j2 = R(), j1 = R(), b01 = R(), b12 = R();
            var s = new Setting(new[] { 0L, 0, j1 }, new[] { j2, 0L, 0 }, Some(), Some(), new[] { (0, 1, R(), b01), (1, 2, R(), b12) });
            var p = OddMoments(s, 11);
            foreach (var k in new[] { 3, 5, 7, 9 }) r.Add(new ModReading($"chain of nuclei 0, 1, 2, J₂ on nucleus 0, J₁ on nucleus 2, no rate on nucleus 1, every diagonal term on: p{k}", p[k], 0));
            r.Add(new ModReading("the same: p₁₁ against C₃·b₀₁⁴·b₁₂⁴·J₂·J₁²", p[11], Mul(Mul(Mul(c3, P4(b01)), P4(b12)), Mul(j2, Mul(j1, j1)))));
        }
        {   // the triangle
            long j2 = R(), j1 = R(), b02 = R();
            var s = new Setting(new[] { 0L, 0, j1 }, new[] { j2, 0L, 0 }, Some(), Some(), new[] { (0, 1, R(), R()), (1, 2, R(), R()), (0, 2, R(), b02) });
            var p = OddMoments(s, 7);
            r.Add(new ModReading("triangle, J₂ on nucleus 0, J₁ on nucleus 2: p₃", p[3], 0));
            r.Add(new ModReading("the same: p₅", p[5], 0));
            r.Add(new ModReading("the same: p₇ against 16·C·b₀₂⁴·J₂·J₁²", p[7], Mul(Mul(16 * c % Prime, P4(b02)), Mul(j2, Mul(j1, j1)))));
        }
        {   // J₂ in the middle, J₁ on both ends
            long j2 = R(), j10 = R(), j12 = R(), b01 = R(), b12 = R();
            var s = new Setting(new[] { j10, 0L, j12 }, new[] { 0L, j2, 0 }, Some(), Some(), new[] { (0, 1, R(), b01), (1, 2, R(), b12) });
            var p = OddMoments(s, 7);
            long e = Mul(Mul(16 * c % Prime, j2), (Mul(P4(b01), Mul(j10, j10)) + Mul(P4(b12), Mul(j12, j12))) % Prime);
            r.Add(new ModReading("chain, J₂ on nucleus 1, J₁ on nuclei 0 and 2: p₃", p[3], 0));
            r.Add(new ModReading("the same: p₅", p[5], 0));
            r.Add(new ModReading("the same: p₇ against 16·C·J₂·(b₀₁⁴·J₁,₀² + b₁₂⁴·J₁,₂²), no cross term", p[7], e));
        }
        {   // J₂ on 0, J₁ on 1 and 2: the nearer pair alone
            long j2 = R(), j11 = R(), j12 = R(), b01 = R(), b12 = R();
            var s = new Setting(new[] { 0L, j11, j12 }, new[] { j2, 0L, 0 }, Some(), Some(), new[] { (0, 1, R(), b01), (1, 2, R(), b12) });
            var p = OddMoments(s, 7);
            r.Add(new ModReading("chain, J₂ on nucleus 0, J₁ on nuclei 1 and 2: p₇ against 16·C·b₀₁⁴·J₂·J₁,₁², the nearer pair alone",
                p[7], Mul(Mul(16 * c % Prime, P4(b01)), Mul(j2, Mul(j11, j11)))));
        }
        {   // control: J₂ on 0 and 1, no rate on 2, a turn about I_z pairs the spectrum
            var s = new Setting(new[] { 0L, 0, 0 }, new[] { R(), R(), 0L }, Some(), Some(), new[] { (0, 1, R(), R()), (1, 2, R(), R()) });
            var p = OddMoments(s, 11);
            foreach (var k in new[] { 3, 5, 7, 9, 11 }) r.Add(new ModReading($"control, J₂ on nuclei 0 and 1, no rate on nucleus 2 (paired by a turn): p{k}", p[k], 0));
        }
        return r;
    }

    // ===== the count =====

    private static List<ExactReading> ReadCount()
    {
        var r = new List<ExactReading>();
        // nucleus 1's weights in the gauge σ = (1, √3, 2√3, 6): I₊ → (1, 1, 1) above the diagonal, I₋ → (3, 4, 3) below
        var up = new BigInteger[4, 4]; var dn = new BigInteger[4, 4];
        up[0, 1] = 1; up[1, 2] = 1; up[2, 3] = 1; dn[1, 0] = 3; dn[2, 1] = 4; dn[3, 2] = 3;
        BigInteger Tr(params BigInteger[][,] ms)
        {
            var m = ms[0];
            foreach (var n in ms.Skip(1))
            {
                var t = new BigInteger[4, 4];
                for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) for (int k = 0; k < 4; k++) t[i, j] += m[i, k] * n[k, j];
                m = t;
            }
            return m[0, 0] + m[1, 1] + m[2, 2] + m[3, 3];
        }
        BigInteger alt = Tr(up, dn, up, dn), bunch = Tr(up, up, dn, dn);
        r.Add(new ExactReading("nucleus 1, its steps alternating: Tr(I₊I₋I₊I₋)", alt, 34));
        r.Add(new ExactReading("nucleus 1, its steps bunched: Tr(I₊²I₋²)", bunch, 24));

        // sequences after the J₂ jump of: the two J₁ jumps (J), ket and bra flip-flops of the bonds 0, 1 (A) and 1, 2 (B)
        var items = new[] { "J", "J", "kA", "kA", "kB", "kB", "bA", "bA", "bB", "bB" };
        BigInteger s = 0; var split = new Dictionary<(int, int), BigInteger>();
        foreach (var seq in Arrangements(items))
        {
            int? wk = Weight(seq, 'k', (int)alt, (int)bunch), wb = Weight(seq, 'b', (int)alt, (int)bunch);
            if (wk is null || wb is null) continue;
            s += wk.Value * wb.Value;
            split[(wk.Value, wb.Value)] = (split.TryGetValue((wk.Value, wb.Value), out var o) ? o : 0) + 1;
        }
        BigInteger Get(int a, int b) => split.TryGetValue((a, b), out var v) ? v : 0;
        r.Add(new ExactReading("glued walks with the J₂ jump first, nucleus 1 bunched on both sides", Get(24, 24), 5360));
        r.Add(new ExactReading("bunched on the ket side, alternating on the bra side", Get(24, 34), 3640));
        r.Add(new ExactReading("alternating on the ket side, bunched on the bra side", Get(34, 24), 3640));
        r.Add(new ExactReading("alternating on both sides", Get(34, 34), 2480));
        r.Add(new ExactReading("S, the sum of the products of nucleus 1's weights", s, 11894720));
        // C₃ = 11·4·(3/2)³·(48√3)²·S = 11·4·27·6912·S / 8
        r.Add(new ExactReading("C₃ = 11·4·(3/2)³·(48√3)²·S", 11 * 4 * 27 * 6912 * s / 8, C3));
        r.Add(new ExactReading("the remainder (11·4·27·6912·S) mod 8", 11 * 4 * 27 * 6912 * s % 8, 0));
        return r;
    }

    /// <summary>One side's weight: the B flip-flops must put exactly one between the two J₁ jumps; nucleus 1 weighs
    /// <paramref name="alt"/> where its A and B steps alternate cyclically, <paramref name="bunch"/> where they bunch.</summary>
    private static int? Weight(string[] seq, char side, int alt, int bunch)
    {
        var w = new List<char>();
        foreach (var x in seq)
            if (x == "J") w.Add('J');
            else if (x[0] == side) w.Add(x[1]);
        int j0 = w.IndexOf('J'), j1 = w.LastIndexOf('J');
        if (w.Skip(j0 + 1).Take(j1 - j0 - 1).Count(ch => ch == 'B') != 1) return null;
        var ab = w.Where(ch => ch is 'A' or 'B').ToArray();
        bool alternating = Enumerable.Range(0, 4).All(i => ab[i] != ab[(i + 1) % 4]);
        return alternating ? alt : bunch;
    }

    private static IEnumerable<string[]> Arrangements(string[] items)
    {
        var a = items.OrderBy(x => x, StringComparer.Ordinal).ToArray();
        while (true)
        {
            yield return (string[])a.Clone();
            int i = a.Length - 2;
            while (i >= 0 && string.CompareOrdinal(a[i], a[i + 1]) >= 0) i--;
            if (i < 0) yield break;
            int j = a.Length - 1;
            while (string.CompareOrdinal(a[j], a[i]) <= 0) j--;
            (a[i], a[j]) = (a[j], a[i]);
            Array.Reverse(a, i + 1, a.Length - i - 1);
        }
    }

    // ===== the side words: four nuclei =====

    /// <summary>The sum over pairs of side words modulo one prime, on the 4ⁿ states: one J₂ jump on nucleus u, two J₁ jumps on
    /// nucleus v, 2d flip-flop steps on each side, H the flip-flop part alone, unit rates; the ket word is the transpose of
    /// the bra word up to (−1) for each Y letter, and the ket and bra steps within one gap between jumps interleave in
    /// C(a + b, a) ways. The route presupposes the class of walks, so it reads coefficients, not zeros.</summary>
    private sealed class SideWords
    {
        private readonly ulong _p;
        private readonly long _i, _s3, _half;
        private readonly int _n, _dim;

        public SideWords(long p, int n)
        {
            _p = (ulong)p; _n = n; _dim = 1 << (2 * n);
            long z = TwelfthRoot(p);
            _i = Pow(z, 3, p); _s3 = (z + Pow(z, 11, p)) % p; _half = Pow(2, p - 2, p);
            if (M(_s3, _s3) != 3 || M(_i, _i) != p - 1) throw new InvalidOperationException("no √3 or i modulo p");
        }

        private long M(long a, long b) => (long)((ulong)a * (ulong)b % _p);
        private long P => (long)_p;

        private int Level(int s, int k) => (s >> (2 * (_n - 1 - k))) & 3;
        private int WithLevel(int s, int k, int l) => (s & ~(3 << (2 * (_n - 1 - k)))) | (l << (2 * (_n - 1 - k)));
        private long Up(int l) => l switch { 1 => _s3, 2 => 2, 3 => _s3, _ => 0 };

        /// <summary>The flip-flop part of H as sparse rows: row t, (column s, value).</summary>
        private List<(int C, long V)>[] FlipFlops((int J, int K, long B)[] bonds)
        {
            var rows = Enumerable.Range(0, _dim).Select(_ => new List<(int, long)>()).ToArray();
            for (int st = 0; st < _dim; st++)
                foreach (var (j, k, b) in bonds)
                {
                    long bb = ((b % P) + P) % P;
                    int lj = Level(st, j), lk = Level(st, k);
                    if (lj >= 1 && lk <= 2) rows[WithLevel(WithLevel(st, j, lj - 1), k, lk + 1)].Add((st, M(bb, M(Up(lj), Up(lk + 1)))));
                    if (lk >= 1 && lj <= 2) rows[WithLevel(WithLevel(st, k, lk - 1), j, lj + 1)].Add((st, M(bb, M(Up(lk), Up(lj + 1)))));
                }
            return rows;
        }

        /// <summary>A jump letter on nucleus k as a monomial matrix: row t has its one entry at column Src[t], value Val[t].</summary>
        private (int[] Src, long[] Val) Letter(string s, int k)
        {
            var src = new int[_dim]; var val = new long[_dim];
            for (int st = 0; st < _dim; st++)
            {
                int l = Level(st, k), b1 = l >> 1, b2 = l & 1;
                int to; long v;
                switch (s)
                {
                    case "XI": to = l ^ 2; v = 1; break;
                    case "YI": to = l ^ 2; v = b1 == 0 ? _i : P - _i; break;
                    case "ZX": to = l ^ 1; v = b1 == 0 ? 1 : P - 1; break;
                    default: { to = l ^ 1; long y = b2 == 0 ? _i : P - _i; v = b1 == 0 ? y : (P - y) % P; break; }
                }
                int t = WithLevel(st, k, to);
                src[t] = st; val[t] = v;
            }
            return (src, val);
        }

        private long[,] Times(List<(int C, long V)>[] h, long[,] x)
        {
            var y = new long[_dim, _dim];
            Parallel.For(0, _dim, r =>
            {
                foreach (var (c, v) in h[r])
                    for (int j = 0; j < _dim; j++) y[r, j] = (long)(((ulong)y[r, j] + (ulong)v * (ulong)x[c, j]) % _p);
            });
            return y;
        }

        private long[,] Apply((int[] Src, long[] Val) q, long[,] x)
        {
            var y = new long[_dim, _dim];
            for (int r = 0; r < _dim; r++) for (int j = 0; j < _dim; j++) y[r, j] = M(q.Val[r], x[q.Src[r], j]);
            return y;
        }

        /// <summary>Σ over the walks of 3 + 4d terms, J₂ on u, J₁ on v, at unit rates and the given bonds.</summary>
        public long Sum((int J, int K, long B)[] bonds, int u, int v, int d)
        {
            var h = FlipFlops(bonds);
            var pw = new List<long[,]> { Identity() };
            for (int e = 1; e <= 2 * d; e++) pw.Add(Times(h, pw[e - 1]));
            var j2 = new[] { ("XI", Letter("XI", u)), ("YI", Letter("YI", u)) };
            var j1 = new[] { ("ZX", Letter("ZX", v)), ("ZY", Letter("ZY", v)) };
            // T(P1, P2, P3; a1, a2, c) = Tr(P3·H^a2·P2·H^a1·P1·H^c), Y = H^a1·P1·H^c built once per (P1, a1, c)
            var comps = new List<int[]>();
            for (int a0 = 0; a0 <= 2 * d; a0++) for (int a1 = 0; a0 + a1 <= 2 * d; a1++) for (int a2 = 0; a0 + a1 + a2 <= 2 * d; a2++)
                comps.Add(new[] { a0, a1, a2, 2 * d - a0 - a1 - a2 });
            var w = new long[comps.Count, comps.Count];
            for (int x = 0; x < comps.Count; x++) for (int yy = 0; yy < comps.Count; yy++)
            {
                BigInteger c = 1;
                for (int g = 0; g < 4; g++) c *= Binomial(comps[x][g] + comps[yy][g], comps[x][g]);
                w[x, yy] = (long)(c % (BigInteger)_p);
            }
            var yCache = new Dictionary<(string, int, int), long[,]>();
            long[,] Y((string Name, (int[] Src, long[] Val) Q) p1, int a1, int c)
            {
                if (!yCache.TryGetValue((p1.Name, a1, c), out var y))
                {
                    y = Apply(p1.Q, pw[c]);
                    for (int e = 0; e < a1; e++) y = Times(h, y);
                    yCache[(p1.Name, a1, c)] = y;
                }
                return y;
            }
            long total = 0;
            for (int pos = 0; pos < 3; pos++)
                foreach (var l2 in j2) foreach (var la in j1) foreach (var lb in j1)
                {
                    var seq = new (string, (int[], long[]))[3];
                    var rest = new[] { la, lb }; int ri = 0;
                    for (int s = 0; s < 3; s++) seq[s] = s == pos ? l2 : rest[ri++];
                    int nY = seq.Count(q => q.Item1.Contains('Y'));
                    var ket = new long[comps.Count];
                    for (int x = 0; x < comps.Count; x++)
                    {
                        var cp = comps[x];
                        var y = Y(seq[0], cp[1], cp[0] + cp[3]);
                        var (s2, v2) = seq[1].Item2; var (s3, v3) = seq[2].Item2; var ha2 = pw[cp[2]];
                        // Tr(P3·H^a2·P2·Y) = Σ_i v3[i]·Σ_j H^a2[s3[i], j]·v2[j]·Y[s2[j], i]
                        ulong tr = 0;
                        for (int i = 0; i < _dim; i++)
                        {
                            ulong inner = 0;
                            for (int j = 0; j < _dim; j++)
                                inner = (inner + (ulong)M(ha2[s3[i], j], v2[j]) * (ulong)y[s2[j], i] % _p) % _p;
                            tr = (tr + (ulong)v3[i] * inner % _p) % _p;
                        }
                        ket[x] = (long)tr;
                    }
                    for (int x = 0; x < comps.Count; x++)
                    {
                        if (ket[x] == 0) continue;
                        for (int yy = 0; yy < comps.Count; yy++)
                        {
                            if (ket[yy] == 0) continue;
                            long t = M(M(w[x, yy], ket[x]), ket[yy]);
                            total = (total + (nY % 2 == 0 ? t : P - t)) % P;
                        }
                    }
                }
            // the flip-flop phases (−i)^(2d)·i^(2d) = 1; the rates (3/2)³
            long r = M(3, _half);
            return M(total, M(r, M(r, r)));
        }

        private long[,] Identity()
        {
            var e = new long[_dim, _dim];
            for (int i = 0; i < _dim; i++) e[i, i] = 1;
            return e;
        }

        private static BigInteger Binomial(int a, int b)
        {
            BigInteger c = 1;
            for (int k = 1; k <= b; k++) c = c * (a - b + k) / k;
            return c;
        }
    }

    /// <summary>An integer read through the Chinese remainder theorem over three primes, accepted where a fourth agrees
    /// (otherwise a value no reading can equal).</summary>
    private static BigInteger ByPrimes(Func<long, long> read)
    {
        var primes = new List<long>();
        for (long x = (1L << 31) - 1; primes.Count < 4; x--)
        {
            if (x % 12 != 1) continue;
            bool prime = true;
            for (long q = 2; q * q <= x; q++) if (x % q == 0) { prime = false; break; }
            if (prime) primes.Add(x);
        }
        var vals = primes.Select(read).ToArray();
        BigInteger value = 0, m = 1;
        for (int k = 0; k < 3; k++)
        {
            BigInteger t = ((vals[k] - value) % primes[k] + primes[k]) % primes[k] * BigInteger.ModPow(m % primes[k], primes[k] - 2, primes[k]) % primes[k];
            value += m * t; m *= primes[k];
        }
        if (value > m / 2) value -= m;
        return ((value % primes[3]) + primes[3]) % primes[3] == vals[3] ? value : BigInteger.MinusOne * BigInteger.Pow(10, 40);
    }

    private static List<ExactReading> ReadSideWords()
    {
        var r = new List<ExactReading>();
        BigInteger Read(int n, (int, int, long)[] bonds, int u, int v, int d) => ByPrimes(p => new SideWords(p, n).Sum(bonds, u, v, d));
        r.Add(new ExactReading("the side words, the pair: C", Read(2, new[] { (0, 1, 1L) }, 0, 1, 1), C));
        r.Add(new ExactReading("the side words, the chain of three: C₃, against the count", Read(3, new[] { (0, 1, 1L), (1, 2, 1L) }, 0, 2, 2), C3));
        r.Add(new ExactReading("the side words, the chain of four, d = 3: C₄",
            Read(4, new[] { (0, 1, 1L), (1, 2, 1L), (2, 3, 1L) }, 0, 3, 3), BigInteger.Parse("75274023749802393600")));
        // the ring of four, J₂ on nucleus 0, J₁ on nucleus 2: p₁₁ = A(s⁴ + t⁴) + D(s³t + st³) + B s²t², s = b₀₁b₁₂, t = b₀₃b₃₂
        BigInteger Ring(long s, long t) => Read(4, new[] { (0, 1, s), (1, 2, 1L), (2, 3, 1L), (3, 0, t) }, 0, 2, 2);
        BigInteger r11 = Ring(1, 1), rm11 = Ring(-1, 1), r10 = Ring(1, 0), r21 = Ring(2, 1);
        BigInteger a = r10, b2 = r11 + rm11 - 4 * a, d4 = r11 - rm11;
        BigInteger unit = 5255331840;
        r.Add(new ExactReading("the ring of four, one path cut (s = 1, t = 0): A against 16·C₃", a, 16 * C3));
        r.Add(new ExactReading("the ring of four: 2B from s = ±1, t = 1, against 2·5255331840·546842", b2, 2 * unit * 546842));
        r.Add(new ExactReading("the ring of four: 4D from s = ±1, t = 1, against 4·5255331840·265050", d4, 4 * unit * 265050));
        r.Add(new ExactReading("the ring of four: 2B mod 2 and 4D mod 4 (zero: the coefficients are integers)", b2 % 2 + d4 % 4, 0));
        r.Add(new ExactReading("the ring of four at s = 2, t = 1 against 17A + 10D + 4B", r21, 17 * a + 10 * (d4 / 4) + 4 * (b2 / 2)));
        // in z = s/t + t/s, p₁₁ = s²t²·(A·z² + D·z + B − 2A): no real root, so p₁₁ > 0 wherever st ≠ 0 (and A > 0 on the axes)
        BigInteger dd = d4 / 4, bb = b2 / 2;
        r.Add(new ExactReading("the read quadratic A·z² + D·z + (B − 2A) in z = s/t + t/s: its discriminant over 5255331840² (negative: no real root)",
            (dd * dd - 4 * a * (bb - 2 * a)) / (unit * unit), -1687500));
        return r;
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumMomentDistanceWitness (the first odd moment at three nuclei, set by the distance between a J₂ and a J₁ nucleus)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"the generator modulo p = {Prime} {Verdict(GeneratorReadings.All(g => g.Holds), "reads as the walks say", "does NOT read as stated")}; " +
        $"C₃ {Verdict(CountReadings.All(g => g.Holds), "is the count as stated", "is NOT the count as stated")}: " +
        string.Join("; ", GeneratorReadings.Select(g => $"{g.Label}: {g.Read}{(g.Expected is { } e ? $" (expected {e})" : " (expected not zero)")}{Verdict(g.Holds, "", " NOT AS STATED")}")
            .Concat(CountReadings.Concat(SideWordReadings).Select(g => $"{g.Label}: {g.Read} (expected {g.Expected}){Verdict(g.Holds, "", " NOT AS STATED")}"))) + ".";

    public IEnumerable<IInspectable> Children => Array.Empty<IInspectable>();

    public InspectablePayload Payload => InspectablePayload.Empty;
}
