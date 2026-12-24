namespace MirrorWorld;

using System.Numerics;

// The stitch (built 2026-11-10 to empty the sieve's first residue; the name is a working one: a phase stitched across
// every bond). Under Z dephasing on every site the far end of F158 is X^⊗N times the diagonal matrices, and Theorem 2
// of docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md reads it as the flat sections d of the complement
// connection, (★) H_x̄ȳ·d_y = d_x·H_xy on every edge. A colouring is a flat section that is a character, the phase of a
// LINEAR form (−1)^(s·x) ("colourings are characters"). The stitch reads the next order: a section that is a product
// of one-site phases and two-site phases on the pairs of sites a cell's windows reach,
//   d_x = ∏_l a(x_l) · ∏_(l, l+o) b_o(x_l, x_(l+o)),  o = 1 .. span − 1,
// the same factors on every site and every pair (the phase of a QUADRATIC form when the factors are ±1 and ±i). Every
// (★) is then binomial: d_y/d_x is a Laurent monomial in the factors (only those touching the flipped bits change) and
// H_xy/H_x̄ȳ a ratio of Gaussian integers, so the theodolite's Binomials decides it, with no number taken. (★) at (x, y)
// and at (y, x) together, H being Hermitian, force |H_xy| = |H_x̄ȳ| on every edge (Theorem 2's condition (i)), and then
// the two are one equation. Where it reads, W = X^⊗N·D is an invertible element of the far end (every factor nonzero),
// so W·(near end) lies in the far end and W⁻¹·(far end) in the near end: the two ends have one dimension and the
// spectrum pairs (F158).
//
// The no it gives on the way. An edge whose two entries differ in modulus (one of them zero among them) breaks
// Theorem 2's condition (i), a diagonal entry with H_xx ≠ H_x̄x̄ its condition (ii); the component holding it is then not
// good, the far end is smaller than the near end, and the spectrum does not pair. That is a no about the spectrum, not
// about the ansatz, exact, and it carries to every N past the window by the same locality as the yes (Breaks). Its
// condition (iii), the holonomy, is read on every cycle inside a local region (LocalHolonomy): a cycle whose ratios do
// not multiply to 1 breaks the component too, and a cycle in a local region recurs at every larger N, so that no holds
// for every N from the smallest chain or ring that holds it. A cycle round the whole ring is not local and is
// not read here. Where no condition fails on what is read and the binomial system has no solution, the stitch is
// silent: the section may exist and not be of this form.
//
// Every N. An equation at the edge (x, x ⊕ F), F the flip set of a window, changes only the factors that touch F and
// reads only the terms with flip set F, whose Z letters lie within span − 1 of F: it depends on the bits of at most
// 3·span − 2 sites around F and on nothing else. On a ring of N ≥ 3·span sites that region never meets itself, every
// configuration of it occurs, and no other: the set of distinct equations is the same at every such N, so one solve at
// N = 3·span reads every larger ring. On the chain a region within reach of an end carries the end, and from
// N = 2·(3·span − 2) on every end type (each offset from each end) and the bulk occur and no region meets both ends: one
// solve reads every longer chain. Both are
// checked where they are used: the equation set at the window and one site further must agree, or the reading throws.
// The diagonal check reads the diagonal strings, no window's equations, and is N-independent all the same: H_xx = H_x̄x̄ for
// every x says that the odd-weight diagonal part of H vanishes (the characters (−1)^(z·x) being independent), and past
// the window that is a statement about the cell's own coefficients.
// The N below the window are read one by one, exactly, and say nothing past themselves.
//
// The first reading, the sieve's first ring residue: XZ ± ZY (± ZZ) under Z dephasing, d_x = i^(±|x|)·(−1)^(Σ x_l x_(l+1))
// on the ring, W = X^⊗N·S^⊗N·∏ CZ (S† for −ZY), a Clifford that sends X_l Z_(l+1) to Z_(l−1) Y_l and Z_l Y_(l+1) to
// X_(l+1) Z_(l+2): the two halves of the bond swapped and moved on by one site, a permutation of the ring's terms that the
// chain's ends cut. Adjacent: EndCount.CliffordSymmetry searches, at one N, the Cliffords of the far end that permute
// H's terms; this W is one, read here for every N.
//
// Deliberately outside: jumps other than Z on every site (Theorem 2 turns any one Pauli letter per site to Z; the stitch
// reads Z only), factors that change from site to site (a turned or periodic section: the theodolite reads those for
// products), pairs beyond the cell's span, and a silence's meaning.
//
// Parent: the theodolite, whose cell and every-N reading it extends from products to pairs; the end count's Theorem 2
// is adopted, not inherited.
public sealed class Stitch : GameObject
{
    public Stitch(Theodolite theodolite) : base(theodolite) { }

    // left: what the stitch itself produces.
    public override IReadOnlyList<string> Own => new[] { "stitch", "window" };

    // One N: the stitch reads a section (the spectrum pairs), finds condition (i) or (ii) of Theorem 2 broken (it does not
    // pair), or is silent.
    public enum Answer { Reads, Breaks, Silent }

    // the every-N reading of one geometry: Bulk the system at the window (null when it does not read there; it holds at
    // every N from the window on), Small the N below the window, from the smallest, where a fixed-N solve reads;
    // BreaksFrom the N from which the stitch's no holds at every N (a condition of Theorem 2 failing at the window, or a
    // bad local cycle, LocalHolonomy), null when it gives none; SmallBreaks the N below it where a fixed-N equation set
    // breaks condition (i) or (ii)
    public sealed record Reach(bool Ring, int Window, Binomials.Reduced? Bulk, IReadOnlyList<int> Small, int? BreaksFrom,
        IReadOnlyList<int> SmallBreaks)
    {
        public bool Reads(int n) => n >= Window ? Bulk is not null : Small.Contains(n);
        public bool Breaks(int n) => BreaksFrom is int b && n >= b || SmallBreaks.Contains(n);
        public bool BulkBreaks => BreaksFrom is not null;
    }

    /// <summary>The most sites the every-N reading is taken at (its window and one site past it): the chain reads spans up
    /// to 3, the ring up to 5.</summary>
    public const int MaxSites = 16;

    /// <summary>The most sites of a local region the holonomy walks (2^MaxHolonomySites configurations per region).</summary>
    public const int MaxHolonomySites = 12;

    // ring: 3·span (a region of 3·span − 2 sites never meets itself); chain: 2·(3·span − 2) (every end type and the bulk)
    public static int WindowOf(Theodolite.Cell cell, bool ring)
    {
        int span = cell.Normalized().Span;
        return ring ? 3 * span : Math.Max(4, 2 * (3 * span - 2));
    }

    // The cell on every N at once; null when the cell's jumps are not Z on every site. When the window and one site more
    // pass MaxSites only the local no is read (no yes, no fixed-N answers).
    public static Reach? EveryN(Theodolite.Cell cell, bool ring) => EveryN(cell, ring, LocalHolonomy(cell));

    // The same with the cell's local no already read (LocalHolonomy): the sieve asks it first and for both geometries.
    internal static Reach? EveryN(Theodolite.Cell cell, bool ring, (int? Chain, int? Ring) holonomy)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return null;
        int window = WindowOf(norm, ring);
        int from = ring ? norm.SmallestRing : Math.Max(2, norm.Span);
        // the fast no first: a bad local cycle that holds from the window on decides every N from there, so the window's
        // solves are not needed and only the N below the no's threshold are read one by one
        int? local = ring ? holonomy.Ring : holonomy.Chain;
        if (window + 1 > MaxSites)
            return new Reach(ring, window, null, Array.Empty<int>(), local, Array.Empty<int>());
        if (local is int early && early <= window)
        {
            var below = Enumerable.Range(from, Math.Max(0, early - from)).Select(n => (n, Decide(norm, n, ring))).ToList();
            var reads = below.Where(a => a.Item2 == Answer.Reads).Select(a => a.n).ToList();
            return new Reach(ring, window, null, reads, early, below.Where(a => a.Item2 == Answer.Breaks).Select(a => a.n).ToList());
        }
        var at = Equations(norm, window, ring);
        var next = Equations(norm, window + 1, ring);
        if (at.Contradiction != next.Contradiction || !at.Contradiction && !at.Keys.SetEquals(next.Keys))
            throw new InvalidOperationException($"the equations at N = {window} and {window + 1} differ: the window is not reached");
        var bulk = at.Contradiction ? null : Binomials.Solve(at.Equations, Unknowns(norm.Span));
        var answers = Enumerable.Range(from, Math.Max(0, window - from)).Select(n => (n, Decide(norm, n, ring))).ToList();
        int? breaksFrom = at.Contradiction ? window : null;
        if (local is int h) breaksFrom = Math.Min(breaksFrom ?? int.MaxValue, h);
        var small = answers.Where(a => a.Item2 == Answer.Reads).Select(a => a.n).ToList();
        // a yes and a no at one N would be a contradiction in the construction, not a finding about the cell
        if (bulk is not null && breaksFrom is not null || small.Any(n => breaksFrom is int b && n >= b))
            throw new InvalidOperationException("the stitch reads a section where its own no holds");
        return new Reach(ring, window, bulk, small, breaksFrom,
            answers.Where(a => a.Item2 == Answer.Breaks).Select(a => a.n).ToList());
    }

    // The cell on one ring or chain of n sites, the three answers; Silent also when the jumps are not Z on every site.
    public static Answer Decide(Theodolite.Cell cell, int n, bool ring)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return Answer.Silent;
        var e = Equations(norm, n, ring);
        if (e.Contradiction) return Answer.Breaks;
        return Binomials.Solve(e.Equations, Unknowns(norm.Span)) is null ? Answer.Silent : Answer.Reads;
    }

    // The cell on one ring or chain of n sites: the reduced system of the factors, or null when silent or broken (Decide
    // tells the two apart).
    public static Binomials.Reduced? At(Theodolite.Cell cell, int n, bool ring)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return null;
        var e = Equations(norm, n, ring);
        return e.Contradiction ? null : Binomials.Solve(e.Equations, Unknowns(norm.Span));
    }

    static bool ZOnly(Theodolite.Cell cell)
    {
        var z = LetterCube.LetterMatrix('Z');
        return cell.Jumps.Count > 0 && cell.Jumps.All(j => j.Rate > 0 && Same(j.Jump, z));
    }

    static bool Same(LetterCube.Gauss[,] a, LetterCube.Gauss[,] b)
    {
        for (int i = 0; i < 2; i++)
            for (int k = 0; k < 2; k++)
                if (a[i, k] != b[i, k]) return false;
        return true;
    }

    static List<string> Unknowns(int span)
    {
        var u = new List<string> { "a0", "a1" };
        for (int o = 1; o < span; o++)
            foreach (var p in new[] { "00", "01", "10", "11" }) u.Add($"b{o}_{p}");
        return u;
    }

    sealed record EquationSet(bool Contradiction, List<Binomial> Equations, HashSet<string> Keys);

    // Every (★) of the cell on n sites, deduplicated by their content (exponents and constants), which carries no site
    // index, so two N with the same local equations give the same set.
    static EquationSet Equations(Theodolite.Cell cell, int n, bool ring)
    {
        if (n > 24) throw new ArgumentOutOfRangeException(nameof(n), n, "the stitch reads at most 24 sites");
        int span = cell.Span;
        if (ring && n < cell.SmallestRing) throw new ArgumentOutOfRangeException(nameof(n), n, $"a ring of this cell has at least {cell.SmallestRing} sites");
        var byMask = ByMask(cell, n, ring);
        var pairs = new List<(int A, int B, int O)>();
        for (int o = 1; o < span; o++)
            for (int l = 0; l < n; l++)
                if (ring || l + o < n) pairs.Add((l, (l + o) % n, o));
        ulong all = (1UL << n) - 1;
        GaussBig Element(ulong col, ulong mask) => ElementOf(byMask, col, mask);
        var names = Unknowns(span);
        int Pair(int o, ulong x, int a, int b) => 2 + 4 * (o - 1) + 2 * (int)((x >> a) & 1) + (int)((x >> b) & 1);
        // the pairs touching each site, so an edge visits only the factors its flip set changes
        var touching = Enumerable.Range(0, n).Select(l => pairs.Where(p => p.A == l || p.B == l).ToArray()).ToArray();

        var eqs = new Dictionary<string, Binomial>();
        var diff = new int[names.Count];
        // condition (ii) at every x at once: H_xx - H_x̄x̄ is twice the odd-weight part of the diagonal, and the characters
        // (−1)^(z·x) are independent, so it vanishes exactly when no diagonal string of odd weight keeps a coefficient
        if (byMask.TryGetValue(0, out var diagonal) && !EvenDiagonal(diagonal.Select(t => (t.Z, t.C)))) return new EquationSet(true, new(), new());
        foreach (var mask in byMask.Keys)
        {
            if (mask == 0) continue;
            var flipped = Enumerable.Range(0, n).Where(l => ((mask >> l) & 1) == 1).ToArray();
            var changed = flipped.SelectMany(l => touching[l]).Distinct().ToArray();
            // the bits an edge reads: its flip set's and those of the pairs it changes, which hold every site within span − 1
            // of a flipped one and so every letter of its terms, never past 3·span − 2 sites. The other bits enter no
            // equation and stay 0, and each equation is met first at the smallest x that carries it, so the list is, in its
            // order and in the edge each one names, that of a walk over all 2^n
            ulong read = mask;
            foreach (var (pa, pb, _) in changed) read |= 1UL << pa | 1UL << pb;
            foreach (ulong x in Configurations(read))
            {
                ulong y = x ^ mask;
                if (y < x) continue;                                     // each edge once: with equal moduli (★) at (y, x) is the same equation
                var hxy = Element(y, mask);                              // <x|H|y>
                var hbar = Element(all ^ y, mask);                       // <x̄|H|ȳ>
                if (hxy.IsZero && hbar.IsZero) continue;
                if (hxy.Norm != hbar.Norm) return new EquationSet(true, new(), new());   // condition (i), zero against nonzero included
                Array.Clear(diff);                                       // exponents of d_y / d_x
                foreach (int l in flipped) { diff[(int)((y >> l) & 1)]++; diff[(int)((x >> l) & 1)]--; }
                foreach (var (pa, pb, o) in changed) { diff[Pair(o, y, pa, pb)]++; diff[Pair(o, x, pa, pb)]--; }
                var key = new System.Text.StringBuilder();
                for (int i = 0; i < diff.Length; i++) if (diff[i] != 0) key.Append(names[i]).Append('^').Append(diff[i]).Append(',');
                key.Append($" = ({hxy})/({hbar})");
                string k = key.ToString();
                if (eqs.ContainsKey(k)) continue;
                var clean = new Dictionary<string, int>();
                for (int i = 0; i < diff.Length; i++) if (diff[i] != 0) clean[names[i]] = diff[i];
                eqs[k] = new Binomial(clean, hxy, hbar, $"edge {x}-{y} on {n} sites");   // d_y/d_x = H_xy/H_x̄ȳ
            }
        }
        return new EquationSet(false, eqs.Values.ToList(), eqs.Keys.ToHashSet());
    }

    // the configurations of these bits, every other bit 0, ascending
    static IEnumerable<ulong> Configurations(ulong bits)
    {
        ulong v = 0;
        do
        {
            yield return v;
            v = unchecked(v - bits) & bits;                              // from 0 below zero: meant to wrap
        } while (v != 0);
    }

    // no diagonal string (its Z letters, its coefficient) of odd weight keeps a coefficient, equal strings collected
    static bool EvenDiagonal(IEnumerable<(ulong Z, long C)> strings)
        => !strings.Where(t => (BitOperations.PopCount(t.Z) & 1) == 1).GroupBy(t => t.Z).Any(g => g.Sum(t => t.C) != 0);

    // the cell's terms on n sites (ring or chain), grouped by flip set
    static Dictionary<ulong, List<(ulong X, ulong Z, long C)>> ByMask(Theodolite.Cell cell, int n, bool ring)
    {
        var terms = new List<(ulong X, ulong Z, long C)>();
        void Add(int[] sites, string letters, long c)
        {
            ulong x = 0, z = 0;
            for (int i = 0; i < sites.Length; i++)
            {
                ulong bit = 1UL << sites[i];
                if (letters[i] is 'X' or 'Y') x |= bit;
                if (letters[i] is 'Z' or 'Y') z |= bit;
            }
            terms.Add((x, z, c));
        }
        for (int l = 0; l < n; l++)
            foreach (var (letter, c) in cell.Fields) Add(new[] { l }, letter.ToString(), c);
        foreach (var (letters, off, c) in cell.Windows)
            for (int s = 0; s < n; s++)
            {
                if (!ring && s + off.Max() >= n) continue;
                Add(off.Select(o => (s + o) % n).ToArray(), letters, c);
            }
        return terms.GroupBy(t => t.X).ToDictionary(g => g.Key, g => g.ToList());
    }

    // <row|P_mask|col> summed over the terms with that flip set: P|col> = i^|x∧z|·(−1)^|col∧z|·|col ⊕ x> (Y = iXZ)
    static GaussBig ElementOf(Dictionary<ulong, List<(ulong X, ulong Z, long C)>> byMask, ulong col, ulong mask)
    {
        BigInteger re = 0, im = 0;
        if (!byMask.TryGetValue(mask, out var list)) return new GaussBig(0, 0);
        foreach (var t in list)
            switch ((BitOperations.PopCount(t.X & t.Z) + 2 * BitOperations.PopCount(col & t.Z)) % 4)
            {
                case 0: re += t.C; break;
                case 1: im += t.C; break;
                case 2: re -= t.C; break;
                default: im -= t.C; break;
            }
        return new GaussBig(re, im);
    }

    // The local holonomy (Theorem 2's conditions (i) and (iii) on a local region). A region R is a run of r sites of a
    // long chain; its vertices are the configurations of R with every other bit 0, its edges the flip sets F inside R
    // all of whose terms (each window carrying a term with flip set F) lie inside R, with the ratio
    // r(v, F) = H_(v, v⊕F) / H_(v̄, v̄⊕F). Such an edge reads only bits of R, the bits outside it entering the far
    // configuration v̄ as 1 and nothing else. Walking R breadth first sets a potential along a spanning tree of each
    // component, d(v ⊕ F) = d(v)·r(v, F); an edge whose two entries differ in modulus, or a non-tree edge where the
    // potential does not close, is a broken condition (i) or a cycle of Γ with holonomy ≠ 1: the component holding it
    // is not good, and the spectrum does not pair. Every cycle of the region's graph is read, whatever its length (a
    // cycle through a flip set whose terms stick out of R is not, nor a cycle round the whole ring). The potential is
    // carried modulo a prime p ≡ 1 (mod 4), i a square root of −1 there: every entry on an edge is a nonzero Gaussian
    // integer of norm below p (the coefficients' absolute sum s bounds each entry, and 2s² < p is required, else the
    // reading is silent), so reduction is a ring map on the ratios, and a potential that does not close modulo p does
    // not close exactly (the converse may fail; a cycle missed that way is a silence, not a yes).
    // Where it recurs. A region at the left end of the chain is the chain of r sites, with the same terms on every edge
    // read; at the right end the same; a region in the bulk recurs on every chain of at least r sites, and on every
    // ring of N ≥ max(r, span + e − 1) sites, e the largest extent of a flip set read (a window covering F the long way
    // round the ring needs at least N − e + 2 sites). A region is a subgraph of every larger one of its kind, so the
    // first r at which a region breaks is that kind's threshold: the no holds on every chain of N ≥ r and on every ring
    // past the bulk's. Returns the two thresholds; null where no region up to MaxHolonomySites sites breaks, and for a
    // span past 9 or coefficients too large for the prime, which decides nothing.
    public static (int? Chain, int? Ring) LocalHolonomy(Theodolite.Cell cell)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return (null, null);
        int span = norm.Span, cap = MaxHolonomySites, len = 2 * cap + 4 * span;
        if (len > 63) return (null, null);
        if (!SmallEntries(norm)) return (null, null);
        ulong all = (1UL << len) - 1;
        const long p = ModP.WordPrime;
        long iota = ModP.SqrtMinusOne(p);
        ulong Reduce(long re, long im) => (ulong)ModP.Mod(re + ModP.Mod(im, p) * iota, p);
        var inverses = new Dictionary<long, ulong>();

        // r(v, F) = a / b at every configuration of the bits from the lowest to the highest its terms read, one word each,
        // a·b̄ over the common norm: 0 where both entries vanish (no edge), Broken where their moduli differ (condition (i),
        // zero against nonzero included)
        const ulong Broken = ulong.MaxValue;
        (int Low, ulong[] Ratios) Read(ulong f, List<(ulong X, ulong Z, long C, ulong Window)> terms)
        {
            ulong read = terms.Aggregate(0UL, (bits, t) => bits | t.Z);
            int low = read == 0 ? 0 : BitOperations.TrailingZeroCount(read);
            var ratios = new ulong[1 << (64 - BitOperations.LeadingZeroCount(read >> low))];
            for (int y = 0; y < ratios.Length; y++)
            {
                ulong v = (ulong)y << low;
                var a = Entry(terms, v ^ f);                             // <v|H|v⊕F>
                var b = Entry(terms, all ^ v ^ f);                       // <v̄|H|v̄⊕F>
                long na = a.Re * a.Re + a.Im * a.Im, nb = b.Re * b.Re + b.Im * b.Im;
                if (na != nb) { ratios[y] = Broken; continue; }
                if (na == 0) continue;
                if (!inverses.TryGetValue(na, out ulong inverse)) inverses[na] = inverse = (ulong)ModP.ModInverse(na, p);
                ratios[y] = ModP.Word(ModP.Word(Reduce(a.Re, a.Im), Reduce(b.Re, -b.Im)), inverse);
            }
            return (low, ratios);
        }
        var flips = Placed(norm, len).Where(t => t.X != 0).GroupBy(t => t.X)
            .Select(g => (F: g.Key, Window: g.Aggregate(0UL, (bits, t) => bits | t.Window), Table: new Lazy<(int Low, ulong[] Ratios)>(() => Read(g.Key, g.ToList()))))
            .ToList();

        // the flip sets read on the region of r sites from lo
        List<(ulong F, ulong Window, Lazy<(int Low, ulong[] Ratios)> Table)> Inside(int lo, int r)
        {
            ulong outside = ~(((1UL << r) - 1) << lo);
            return flips.Where(e => (e.Window & outside) == 0).ToList();
        }

        // whether that region breaks; every configuration of it is a vertex, so a Broken ratio of a flip set inside is met
        var potential = new ulong[1 << cap];                             // d(v), 0 where v is not reached yet
        var queue = new int[1 << cap];
        bool Bad(int lo, int r)
        {
            var edges = Inside(lo, r).Select(e => (Flip: (int)(e.F >> lo), Shift: Math.Max(e.Table.Value.Low - lo, 0), e.Table.Value.Ratios)).ToArray();
            if (edges.Any(e => Array.IndexOf(e.Ratios, Broken) >= 0)) return true;
            int size = 1 << r;
            Array.Clear(potential, 0, size);
            for (int root = 0; root < size; root++)
            {
                if (potential[root] != 0) continue;
                potential[root] = 1;
                int head = 0, tail = 0;
                queue[tail++] = root;
                while (head < tail)
                {
                    int v = queue[head++];
                    foreach (var (flip, shift, ratios) in edges)
                    {
                        ulong ratio = ratios[(v >> shift) & (ratios.Length - 1)];
                        if (ratio == 0) continue;
                        ulong d = ModP.Word(potential[v], ratio);
                        int w = v ^ flip;
                        if (potential[w] == 0) { potential[w] = d; queue[tail++] = w; }
                        else if (potential[w] != d) return true;
                    }
                }
            }
            return false;
        }

        // the first r, from the given one on, at which a kind of region breaks. A region is a subgraph of every larger one of
        // its kind, so where the largest does not break none does, and that is asked before the walks grow long.
        int? First(int from, Func<int, bool> bad)
        {
            for (int r = from; r <= cap; r++)
            {
                if (r == Math.Max(from, cap / 2) && !bad(cap)) return null;
                if (bad(r)) return r;
            }
            return null;
        }

        // a flip set all of whose terms lie in a region of the bulk carries the same terms at an end, so the ends' region of
        // r sites holds the bulk's as a subgraph: the bulk breaks no earlier than the ends, and the chain's threshold is theirs
        if (First(1, r => Bad(0, r) || Bad(len - r, r)) is not int end) return (null, null);
        if (First(end, r => Bad((len - r) / 2, r)) is not int bulk) return (end, null);
        int extent = Inside((len - bulk) / 2, bulk).Max(e => 64 - BitOperations.LeadingZeroCount(e.F) - BitOperations.TrailingZeroCount(e.F));
        return (end, Math.Max(norm.SmallestRing, Math.Max(bulk, span + extent - 1)));
    }

    // each entry sums at most one placement of each template and field, so |Re|, |Im| ≤ s and its norm ≤ 2s² < p
    static bool SmallEntries(Theodolite.Cell norm)
        => norm.Windows.Sum(w => Math.Abs(w.Coefficient)) + norm.Fields.Sum(f => Math.Abs(f.Coefficient)) <= 20000;

    // every term of the cell on a chain of len sites, with its window (the run from its first to its last offset)
    static List<(ulong X, ulong Z, long C, ulong Window)> Placed(Theodolite.Cell norm, int len)
    {
        var placed = new List<(ulong X, ulong Z, long C, ulong Window)>();
        void Add(int first, string letters, int[] offsets, long c)
        {
            ulong x = 0, z = 0, w = 0;
            for (int o = offsets.Min(); o <= offsets.Max(); o++) w |= 1UL << (first + o);
            for (int i = 0; i < offsets.Length; i++)
            {
                ulong bit = 1UL << (first + offsets[i]);
                if (letters[i] is 'X' or 'Y') x |= bit;
                if (letters[i] is 'Z' or 'Y') z |= bit;
            }
            placed.Add((x, z, c, w));
        }
        for (int l = 0; l < len; l++)
            foreach (var (letter, c) in norm.Fields) Add(l, letter.ToString(), new[] { 0 }, c);
        foreach (var (letters, off, c) in norm.Windows)
            for (int s = 0; s + off.Max() < len; s++) Add(s, letters, off, c);
        return placed;
    }

    // <row|H|row ⊕ F> summed over the terms with flip set F (row ⊕ F = col), a Gaussian integer of longs
    static (long Re, long Im) Entry(List<(ulong X, ulong Z, long C, ulong Window)> terms, ulong col)
    {
        long re = 0, im = 0;
        foreach (var t in terms)
            switch ((BitOperations.PopCount(t.X & t.Z) + 2 * BitOperations.PopCount(col & t.Z)) % 4)
            {
                case 0: re += t.C; break;
                case 1: im += t.C; break;
                case 2: re -= t.C; break;
                default: im -= t.C; break;
            }
        return (re, im);
    }

    // The free chain (built 2026-11-11, the window family's chain residue X·(X ± Y)·X read on the letter cube and turned
    // into a reader). Where the local check is complete its silence is a yes. Four conditions, each read on a long chain:
    //   one flip shape: every term that flips anything flips a translate of one set f (XXX and XYX share {0, 1, 2});
    //   no edge vanishes: on every flip set, at every configuration of the bits its terms read, both entries of (★) are
    //     nonzero, with equal moduli (condition (i));
    //   condition (ii): no diagonal string of odd weight keeps a coefficient;
    //   every square closes: for two flip sets F, G whose terms read a bit the other flips (as a Z or Y letter), at every
    //     configuration of the bits their terms cover, r(v, F)·r(v ⊕ F, G) = r(v, G)·r(v ⊕ G, F), exactly, in Gaussian
    //     integers (no prime: a closure modulo p is not a closure).
    // Then on the chain the translates of f are independent (each begins at its own site), so every component of Γ is
    // a whole cube of them, every edge present, and its cycles are generated by squares (a step there and back closes,
    // H being Hermitian and the moduli equal). A square of two flip sets that do not interact closes by itself; an
    // interacting pair's terms lie in a run of at most 3·span − 2 − e sites (e = max f − min f), and a pair an end cuts
    // within the first or last 3·span − 3 − e. From N ≥ max(2·span, 3·span − 3) no flip set is cut at both ends and no
    // interacting pair at opposite ends, so every square of the chain of N sites is one read on the long chain, with the
    // same entries: every component flat, the spectrum pairs on every chain of N ≥ From. Where every template has the
    // span's width and a flipping letter at each end, no field beside them, no end cuts anything, and From is the span
    // (the argument of F173's Corollary E1, here at any ratio, the squares checked exactly). On the ring the translates span
    // the ideal (f) of GF(2)[x]/(x^N + 1), of dimension N − deg gcd(f, x^N + 1): they are independent exactly when no
    // order of a root of f divides N (the Moduli, the minimal such N). There, from N ≥ 3·span − 1 (no interacting pair
    // wraps onto itself, no window covers a flip set the long way round), every square is one of the long chain's bulk,
    // and the same reading holds; where a modulus divides N a relation runs round the whole ring and its holonomy is not
    // read (silent). The section it proves is no product and no local quadratic form: in the coordinates of the cube
    // (v = v₀ ⊕ Σ c_l·F_l) it is quadratic in c, and c is not local in v (for X·(X ± Y)·X, 1/(1 + x + x²) =
    // (1 + x)/(1 + x³) over GF(2), sums of every third bit from the end).
    public sealed record Free(bool Ring, int From, IReadOnlyList<int> Moduli)
    {
        public bool Reads(int n) => n >= From && !Moduli.Any(d => n % d == 0);
    }

    /// <summary>The most bits a square of the free chain enumerates (2^MaxSquareBits configurations per pair).</summary>
    public const int MaxSquareBits = 16;

    public static Free? FreeEveryN(Theodolite.Cell cell, bool ring)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return null;
        int span = norm.Span, len = 8 * span;
        if (len > 63) return null;
        var placed = Placed(norm, len);
        var byFlip = placed.Where(t => t.X != 0).GroupBy(t => t.X).ToDictionary(g => g.Key, g => g.ToList());
        if (byFlip.Count == 0) return null;
        static ulong Shape(ulong m) => m >> BitOperations.TrailingZeroCount(m);
        ulong f = Shape(byFlip.Keys.First());
        if (byFlip.Keys.Any(m => Shape(m) != f)) return null;
        // condition (ii): H_xx = H_x̄x̄ for every x, the odd-weight diagonal strings cancelling
        if (!EvenDiagonal(placed.Where(t => t.X == 0).Select(t => (t.Z, t.C)))) return null;
        ulong all = (1UL << len) - 1;
        int Lo(ulong m) => BitOperations.TrailingZeroCount(m);
        int Hi(ulong m) => 63 - BitOperations.LeadingZeroCount(m);
        // a placement in the bulk: every window that could carry its flip sets fits on the long chain
        bool Bulk(ulong m) => Lo(m) >= span - 1 && Hi(m) <= len - span;
        GaussBig Big((long Re, long Im) g) => new(g.Re, g.Im);
        var reach = byFlip.ToDictionary(kv => kv.Key, kv => kv.Value.Aggregate(0UL, (acc, t) => acc | t.Window));
        var reads = byFlip.ToDictionary(kv => kv.Key, kv => kv.Value.Aggregate(0UL, (acc, t) => acc | t.Z));
        bool chainOk = true, ringOk = true;
        void Fail(ulong m) { chainOk = false; if (Bulk(m)) ringOk = false; }
        foreach (var (mask, terms) in byFlip)
            foreach (var col in Configurations(reach[mask]))
            {
                var a = Entry(terms, col);
                var b = Entry(terms, all ^ col);
                if (a == (0, 0) || b == (0, 0) || Big(a).Norm != Big(b).Norm) { Fail(mask); break; }    // moduli compared exactly
            }
        if (!chainOk && !ringOk) return null;
        // r(v, F) = <v|H|v⊕F> / <v̄|H|v̄⊕F>, as the pair (numerator, denominator)
        (GaussBig A, GaussBig B) R(ulong v, ulong m) => (Big(Entry(byFlip[m], v ^ m)), Big(Entry(byFlip[m], all ^ v ^ m)));
        var masks = byFlip.Keys.OrderBy(m => m).ToList();
        foreach (var fm in masks)
            foreach (var gm in masks)
            {
                if (gm <= fm || ((gm & reads[fm]) == 0 && (fm & reads[gm]) == 0)) continue;
                ulong both = fm | gm;
                if (!(chainOk || ringOk && Bulk(both))) continue;
                ulong bits = reach[fm] | reach[gm];
                if (BitOperations.PopCount(bits) > MaxSquareBits) return null;
                foreach (var v in Configurations(bits))
                {
                    var (a1, b1) = R(v, fm);
                    var (a2, b2) = R(v ^ fm, gm);
                    var (a3, b3) = R(v, gm);
                    var (a4, b4) = R(v ^ gm, fm);
                    if (a1 * a2 * b3 * b4 != a3 * a4 * b1 * b2) { Fail(both); break; }
                }
            }
        // Corollary E1's chain (F173), at any ratio: where every template has the same width, a flipping letter at both
        // ends and no field beside it, every placed flip set carries the translated strings at the ends as in the bulk, so
        // every square of a chain of N ≥ span sites is one the long chain read, and the chain pairs from its smallest
        // length on (XXXXX + XXYXX, whose span of five otherwise leaves N = 11 between the end count and 3·span − 3)
        // read off the placed strings, so that the order of a template's offsets does not matter
        bool aligned = norm.Fields.Count == 0 && placed.All(t => t.X != 0 && Lo(t.X) == Lo(t.Window) && Hi(t.X) == Hi(t.Window)
            && Hi(t.Window) - Lo(t.Window) + 1 == span);
        if (!ring) return chainOk ? new Free(false, aligned ? span : Math.Max(2 * span, 3 * span - 3), Array.Empty<int>()) : null;
        if (!ringOk) return null;
        // the minimal N with gcd(f, x^N + 1) ≠ 1: every root of f lies in GF(2^m), m ≤ deg f, of order dividing 2^m − 1
        int deg = Hi(f);
        var moduli = new List<int>();
        for (int d = 1; d < 1 << Math.Max(deg, 1); d++)
            if (!moduli.Any(m => d % m == 0) && Hardness.Gcd2(f, (1UL << d) | 1) != 1) moduli.Add(d);
        if (moduli.Contains(1)) return null;                             // f(1) = 0: the translates sum to 0 on every ring
        return new Free(true, Math.Max(norm.SmallestRing, 3 * span - 1), moduli);
    }

    // ---------------------------------------------------------------- the ring laws (F173 and the complement connection, adopted)
    //
    // Adopted from docs/proofs/PROOF_SIGNED_MASK_BALANCE.md, not re-derived: laws in N for a cell on the ring under
    // Z dephasing on every site, from the guard N ≥ 2·span − 1 on (and the smallest ring; Corollary A′'s second case from
    // N ≥ a + δ as well), where the placements are
    // distinct flip sets. Theorem D: every flip-carrying template of its own shape (one string per flip set), read through
    // the (1 + x)-valuations v_i of the masks and the signs s_i = (#Y + #Z) mod 2 alone; with v₀ the least and T = 2^(v₂(N))
    // the ring breaks exactly when T ≤ v₀ and some sign is odd, or T > v₀ and two templates of valuation v₀ differ in sign
    // or one of greater valuation has an odd sign. Corollary E2: every flip-carrying template of one shape f, each flip set
    // a constant times a character of x, ω·(−1)^⟨R, x⟩; the ring pairs exactly when the read sets are read symmetrically
    // and h = gcd(f, x^N + 1) is 1, or h divides R and either 1 + x does not divide h or the relation (x^N + 1)/h walks
    // to 1. Both are laws for every N, and so is Corollary A′ below; the code evaluates Corollary E2 at N up to 63 and Theorem D at any N. A cell with an odd-weight diagonal, a flip
    // set whose entries differ in modulus or vanish somewhere, a ratio that is no character, or several shapes one of
    // which carries several strings has no law of F173 here (the stitch's no reads the first two), except where the
    // strings on every flip set share one sign and either every flip set has two sites with a lone excitation's hop across
    // it nonzero or some flip shape is solid (its entry vanishing nowhere), which F173's Corollary A′ reads
    // (OneSignPerShape below); three more theorems,
    // from PROOF_PALINDROME_COMPLEMENT_CONNECTION, read their own classes: Theorem 8 on a uniform cell (HoppingRing below,
    // hopping bonds whose entries vanish where the two bits agree) and Theorem 9 (PairingBond below, the bonds of XX, YY,
    // XY and YX terms on two sites d apart with a pairing amplitude, whatever their ratio, and with the same Z letters
    // beside or between the two sites on every term) and Theorem 10 (ControlledPairingBond below, the bond with a pairing
    // amplitude and no Z letters of its own on two adjacent sites under the control 1 + κ·Z_(l−1)Z_(l+2) of its outer
    // neighbours, and OppositeControlsBond below, its hop and its pairing under opposite controls).
    public sealed record RingLawReading(int Guard, string Text, Func<int, bool> Pairs);

    public static RingLawReading? RingLaw(Theodolite.Cell cell)
    {
        var norm = cell.Normalized();
        if (!ZOnly(norm)) return null;
        var templates = new List<(ulong X, ulong Z, long C)>();
        foreach (var (letters, off, c) in norm.Windows)
        {
            ulong x = 0, z = 0;
            for (int i = 0; i < letters.Length; i++)
            {
                if (letters[i] is 'X' or 'Y') x |= 1UL << off[i];
                if (letters[i] is 'Y' or 'Z') z |= 1UL << off[i];
            }
            templates.Add((x, z, c));
        }
        foreach (var (letter, c) in norm.Fields)
            templates.Add((letter is 'X' or 'Y' ? 1UL : 0, letter is 'Y' or 'Z' ? 1UL : 0, c));
        // equal strings collected and zero coefficients dropped, so that the laws read the Hamiltonian, not its spelling
        templates = templates.GroupBy(t => (t.X, t.Z)).Select(g => (g.Key.X, g.Key.Z, C: g.Sum(t => t.C))).Where(t => t.C != 0).ToList();
        if (templates.Any(t => t.X == 0 && (BitOperations.PopCount(t.Z) & 1) == 1)) return null;
        var flipping = templates.Where(t => t.X != 0).ToList();
        if (flipping.Count == 0) return null;
        int guard = Math.Max(norm.SmallestRing, 2 * norm.Span - 1);
        // Theorem 8 of the complement connection on a uniform cell first: its bonds have vanishing entries, where F173's
        // laws do not read, and its class meets theirs nowhere
        if (HoppingRing(flipping, guard) is { } hopping) return hopping;
        static ulong ShapeOf(ulong m) => m >> BitOperations.TrailingZeroCount(m);
        int shapes = flipping.Select(t => ShapeOf(t.X)).Distinct().Count();
        if (shapes == flipping.Count)
        {
            // Theorem D
            var read = flipping.Select(t => (V: Valuation(t.X), S: BitOperations.PopCount(t.Z) & 1)).ToList();
            int v0 = read.Min(r => r.V);
            bool low = read.Any(r => r.S == 1);
            bool high = read.Where(r => r.V == v0).Select(r => r.S).Distinct().Count() > 1 || read.Any(r => r.V > v0 && r.S == 1);
            // with v₀ = 0 every T exceeds v₀, and the verdict is high's alone at every N
            string text = low == high || v0 == 0
                ? $"F173 Theorem D: {(high ? "breaks" : "pairs")} on every ring of N ≥ {guard}"
                : $"F173 Theorem D: {(high ? "breaks" : "pairs")} exactly where 2^v₂(N) > {v0}, from N = {guard}";
            return new RingLawReading(guard, text, n =>
            {
                if (n < guard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {guard}");
                return (n & -n) > v0 ? !high : !low;
            });
        }
        if (shapes != 1) return OneSignPerShape(flipping, norm, guard);
        // Corollary E2: the ratio's kind and read set are the same on every ring past the guard; read them once
        ulong f = ShapeOf(flipping[0].X);
        int probe = Math.Max(guard, 3 * norm.Span);
        var first = FlipRatios(norm, probe);
        if (first is null)
            return PairingBond(flipping, guard) ?? ControlledPairingBond(flipping, guard) ?? OneSignPerShape(flipping, norm, guard)
                ?? OppositeControlsBond(flipping, guard);
        return new RingLawReading(guard, $"F173 Corollary E2: one flip shape, read through gcd(f, x^N + 1), f = {Poly(f)}, from N = {guard}", n =>
        {
            if (n < guard || n > 63) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law is evaluated from N = {guard} to 63");
            var ratios = FlipRatios(norm, n) ?? throw new InvalidOperationException($"N = {n}: a ratio left the character form past the guard");
            static int Parity(ulong v) => BitOperations.PopCount(v) & 1;
            foreach (var (pm, (_, pr)) in ratios)
                foreach (var (qm, (_, qr)) in ratios)
                    if (Parity(pr & qm) != Parity(qr & pm)) return false;
            ulong ringPoly = (1UL << n) | 1UL, h = Hardness.Gcd2(f, ringPoly);
            if (h == 1) return true;
            var (omega0, read0) = ratios[f];
            if (Mod2(read0, h) != 0) return false;
            if ((BitOperations.PopCount(h) & 1) == 1) return true;
            ulong g = Div2(ringPoly, h), at = 0;
            int quarter = 0;
            for (int p = 0; p < n; p++)
            {
                if (((g >> p) & 1) == 0) continue;
                ulong m = Rot(f, p, n);
                var (om, rd) = ratios[m];
                quarter += om + 2 * Parity(rd & at);
                at ^= m;
            }
            return quarter % 4 == 0;
        });
    }

    // F173's Corollary A′ (adopted): every string on a flip set of one sign s = (#Y + #Z) mod 2, entries allowed to cancel
    // somewhere. A string's ratio on every edge it reaches is (−1)^s, so the ratio of a flip set is (−1)^s wherever its
    // entry is nonzero, and every cycle of Γ has the holonomy (−1) raised to the signs of the relation it walks: the
    // balance of the signed masks is sufficient. It is necessary, first, where every flip set has two sites and a lone
    // excitation hops along every flip shape (its entry from e_i to e_j on an empty background nonzero), since every
    // relation among two-site masks is a sum of cycles of the graph on the sites, each walked by that excitation; second,
    // where some flip shape is solid (its entry vanishes at no configuration of the bits its strings read) and the ring
    // has N ≥ a + δ sites, a the widest run of sites the strings on one of the other flip sets touch and δ the degree of
    // the gcd of the solid shapes: then the solid flip sets join every bitstring of a coset of the subspace they generate, the sites off
    // a window of a sites set any coset (x is invertible modulo gcd(solid shapes, x^N + 1), whose degree is at most δ),
    // so every other flip set is crossed from some bitstring of every coset, and a relation is walked with detours along
    // solid edges whose difference from it is a relation among the solid masks. Theorem D's reading of the balance on the
    // ring (valuations and signs, one per flip shape) then decides every N from the guard.
    static RingLawReading? OneSignPerShape(List<(ulong X, ulong Z, long C)> flipping, Theodolite.Cell norm, int guard)
    {
        static ulong ShapeOf(ulong m) => m >> BitOperations.TrailingZeroCount(m);
        var groups = flipping.GroupBy(t => ShapeOf(t.X)).ToList();
        if (groups.Any(g => g.Select(t => BitOperations.PopCount(t.Z) & 1).Distinct().Count() > 1)) return null;
        int span = norm.Span, len = 4 * span + 2, at = 2 * span;
        if (len > 63) return null;
        var placed = Placed(norm, len);
        // the strings on each shape's flip set placed at `at`, whatever their own offsets
        var onFlip = groups.ToDictionary(g => g.Key, g => placed.Where(t => t.X == g.Key << at).ToList());
        // the lone excitation's hop on an empty background, for every flip shape of two sites
        bool lone = groups.All(g => BitOperations.PopCount(g.Key) == 2 && Entry(onFlip[g.Key], 1UL << at) != (0, 0));
        int lawGuard = guard;
        string kind = "one sign per two-site flip set";
        if (!lone)
        {
            // solid: the entry vanishes at no configuration of the bits the strings read (their Z and Y letters)
            bool Solid(List<(ulong X, ulong Z, long C, ulong Window)> terms)
            {
                ulong readBits = terms.Aggregate(0UL, (u, t) => u | t.Z);
                var bits = Enumerable.Range(0, 64).Where(j => ((readBits >> j) & 1) == 1).ToArray();
                if (bits.Length > 20) return false;
                for (int y = 0; y < 1 << bits.Length; y++)
                {
                    ulong col = 0;
                    for (int k = 0; k < bits.Length; k++) if (((y >> k) & 1) == 1) col |= 1UL << bits[k];
                    if (Entry(terms, col) == (0, 0)) return false;
                }
                return true;
            }
            var solid = groups.Where(g => Solid(onFlip[g.Key])).Select(g => g.Key).ToList();
            if (solid.Count == 0) return null;
            ulong common = solid.Aggregate(Hardness.Gcd2);
            int delta = 63 - BitOperations.LeadingZeroCount(common);
            int width = groups.Where(g => !solid.Contains(g.Key)).Select(g =>
            {
                ulong touched = onFlip[g.Key].Aggregate(0UL, (u, t) => u | t.X | t.Z);
                return 64 - BitOperations.LeadingZeroCount(touched) - BitOperations.TrailingZeroCount(touched);
            }).DefaultIfEmpty(0).Max();
            lawGuard = Math.Max(guard, width + delta);
            kind = "one sign per flip set, a solid flip shape";
        }
        var read = groups.Select(g => (V: Valuation(g.Key), S: BitOperations.PopCount(g.First().Z) & 1)).ToList();
        int v0 = read.Min(r => r.V);
        bool low = read.Any(r => r.S == 1);
        bool high = read.Where(r => r.V == v0).Select(r => r.S).Distinct().Count() > 1 || read.Any(r => r.V > v0 && r.S == 1);
        string text = low == high || v0 == 0
            ? $"F173 Corollary A′ ({kind}): {(high ? "breaks" : "pairs")} on every ring of N ≥ {lawGuard}"
            : $"F173 Corollary A′ ({kind}): {(high ? "breaks" : "pairs")} exactly where 2^v₂(N) > {v0}, from N = {lawGuard}";
        return new RingLawReading(lawGuard, text, n =>
        {
            if (n < lawGuard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {lawGuard}");
            return (n & -n) > v0 ? !high : !low;
        });
    }

    // Theorem 8 of PROOF_PALINDROME_COMPLEMENT_CONNECTION (adopted), read on a uniform cell: every bond J·(XX + YY) +
    // D·(XY − YX) between two sites d apart (I between them), the same d for every bond, (J, D) ≠ (0, 0), a diagonal of
    // even weight beside them, and fields a·X + b·Y on every site (a Z field is an odd diagonal, refused above). K's hop
    // is t = 2(J − iD) from site l to l + d. With a field the triangle ∅ → e_l → e_(l+d) → ∅ has product |f|²·t, real
    // exactly when D = 0, and then every cycle of K is real (the entries become real after one common turn about Z): the
    // ring pairs at every N where D = 0 and at none otherwise. Without
    // a field the bonds two sites d apart split the ring of N sites into gcd(N, d) cycles of length m = N/gcd(N, d), each of
    // product t^m, real exactly when (t/t̄)^m = 1; t/t̄ is a root of unity only when it is ±1 or ±i (the only roots of unity
    // among the Gaussian rationals), so the ring pairs at every N (D = 0), where m is even (J = 0), where 4 divides m
    // (J = ±D), or at no N. Both readings need N > 2d, which the guard N ≥ 2·span − 1 = 2d + 1 gives: every m is then at
    // least 3 and no two bonds join the same two sites (at N = 2d the two placements on a pair cancel the DM part).
    static RingLawReading? HoppingRing(List<(ulong X, ulong Z, long C)> flipping, int guard)
    {
        var bonds = flipping.Where(t => BitOperations.PopCount(t.X) == 2).ToList();
        var fields = flipping.Where(t => BitOperations.PopCount(t.X) == 1).ToList();
        if (bonds.Count == 0 || bonds.Count + fields.Count != flipping.Count) return null;
        if (flipping.Any(t => (t.Z & ~t.X) != 0)) return null;                              // a Z letter beside the flipped bits
        if (fields.Any(t => t.X != 1)) return null;
        var distances = bonds.Select(t => 63 - BitOperations.LeadingZeroCount(t.X)).Distinct().ToList();
        if (distances.Count != 1 || bonds.Any(t => (t.X & 1) == 0)) return null;
        int d = distances[0];
        ulong far = 1UL << d;
        long Coefficient(bool firstY, bool secondY) => bonds
            .Where(t => ((t.Z & 1) == 1) == firstY && ((t.Z & far) != 0) == secondY).Sum(t => t.C);
        long jxx = Coefficient(false, false), jxy = Coefficient(false, true), jyx = Coefficient(true, false), jyy = Coefficient(true, true);
        if (jxx != jyy || jxy != -jyx) return null;                                         // a pairing: Theorem 9's or 10's, or no law
        long j = jxx, dm = jxy;
        if (j == 0 && dm == 0) return null;
        bool field = fields.Any(t => t.C != 0);
        // the order of t/t̄ for t = 2(J − iD): 1 where D = 0, 2 where J = 0, 4 where |J| = |D|, none otherwise
        int order = dm == 0 ? 1 : j == 0 ? 2 : Math.Abs(j) == Math.Abs(dm) ? 4 : 0;
        string reach = d == 1 ? "N" : $"N/gcd(N, {d})";
        string verdict = field ? (dm == 0 ? "pairs on every ring" : "breaks on every ring (a field beside a twisted hop)")
            : order switch
            {
                1 => "pairs on every ring",
                2 => $"pairs exactly where {reach} is even",
                4 => $"pairs exactly where 4 divides {reach}",
                _ => "breaks on every ring",
            };
        return new RingLawReading(guard, $"complement connection Theorem 8 (hopping): {verdict}, from N = {guard}", n =>
        {
            if (n < guard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {guard}");
            if (field) return dm == 0;
            int m = n / (int)System.Numerics.BigInteger.GreatestCommonDivisor(n, d);
            return order != 0 && m % order == 0;
        });
    }

    // Theorem 9 of PROOF_PALINDROME_COMPLEMENT_CONNECTION (adopted, the pairing bond): every flipping term an XX, YY, XY
    // or YX on the two sites l and l + d (I between them in the plain bond, the same d for every term; a diagonal of even weight beside
    // them, no field), so that the bond moves an excitation with g = (J_XX + J_YY) + i·(J_YX − J_XY) and makes or
    // removes a pair with h = (J_XX − J_YY) + i·(J_XY + J_YX). Where h ≠ 0 the bonds split the ring of N > 2d sites into
    // gcd(N, d) rings of m = N/gcd(N, d) ≥ 3 sites, and the ring pairs exactly when g is real (every N), or g is imaginary
    // and m is even; where g is neither real nor imaginary it breaks at every N > 2d. The guard N ≥ 2·span − 1 ≥ 2d + 1
    // gives N > 2d (at N = 2d the flip sets are disjoint pairs and the ring pairs at every g, where the rule read at m = 2
    // would not). Asked only where Corollary
    // E2 reads no ratio (an entry vanishing, or no character); h = 0 is Theorem 8's (HoppingRing) in the plain bond; beside Z letters it is Corollary A′'s where the strings share one sign (XXZ + YYZ), and no law here otherwise (XXZ + YYZ + XYZ − YXZ). The bond is the same on
    // every pair, oriented the same way round the ring. With Z letters on other sites, the same letters at the same
    // offsets on every term (a Z beside the bond, or between its sites), every entry is ± the same amplitude and every
    // ratio is ε = (−1)^(number of those Z letters) times the bond's own: the squares read ρ = g/ḡ = ±1 as before, and
    // each of the gcd(N, d) relations, m flips, has the holonomy (ερ)^m. With g ≠ 0 the ring pairs exactly when g is
    // real or imaginary and ερ = 1 (every N) or ερ = −1 and m is even. With g = 0 it pairs at every N, as without the
    // letters: one common turn about Z makes h real, the bond a·(XX − YY) times the Z letters, and ((X + Y)/√2)^⊗N,
    // which swaps X and Y and sends Z to −Z, commutes with it at an odd count of letters (X^⊗N at an even one) and
    // anticommutes with every Z jump, a unitary far element (XXZ − YYZ); g = 0 reads as real and imaginary at once below.
    static RingLawReading? PairingBond(List<(ulong X, ulong Z, long C)> flipping, int guard)
    {
        ulong mask = flipping[0].X;
        if (BitOperations.PopCount(mask) != 2) return null;
        ulong beside = flipping[0].Z & ~mask;
        if (flipping.Any(t => t.X != mask || (t.Z & ~mask) != beside)) return null;
        int lo = BitOperations.TrailingZeroCount(mask), d = 63 - BitOperations.LeadingZeroCount(mask) - lo;
        ulong near = 1UL << lo, far = 1UL << (lo + d);
        long Coefficient(bool firstY, bool secondY) => flipping
            .Where(t => ((t.Z & near) != 0) == firstY && ((t.Z & far) != 0) == secondY).Sum(t => t.C);
        long jxx = Coefficient(false, false), jxy = Coefficient(false, true), jyx = Coefficient(true, false), jyy = Coefficient(true, true);
        if (jxx == jyy && jxy == -jyx) return null;                                    // h = 0: Theorem 8's, or A′'s where one sign
        bool real = jxy == jyx, imaginary = jxx == -jyy;
        bool odd = (BitOperations.PopCount(beside) & 1) == 1;
        // ερ = 1 at every N, ερ = −1 where m is even; ρ = 1 for g real, −1 for g imaginary, ε = −1 for an odd count of Z letters
        bool every = odd ? imaginary : real, evenOnly = odd ? real && !imaginary : imaginary;
        string reach = d == 1 ? "N" : $"N/gcd(N, {d})";
        string verdict = every ? "pairs on every ring" : evenOnly ? $"pairs exactly where {reach} is even" : "breaks on every ring";
        string what = beside == 0 ? "pairing bond" : $"pairing bond, {BitOperations.PopCount(beside)} Z letter{(BitOperations.PopCount(beside) == 1 ? "" : "s")} beside or between";
        return new RingLawReading(guard, $"complement connection Theorem 9 ({what}): {verdict}, from N = {guard}", n =>
        {
            if (n < guard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {guard}");
            int m = n / (int)System.Numerics.BigInteger.GreatestCommonDivisor(n, d);
            return every || evenOnly && m % 2 == 0;
        });
    }

    // Theorem 10 of PROOF_PALINDROME_COMPLEMENT_CONNECTION (adopted, a pairing bond under a control of its outer
    // neighbours): the terms are a bond of XX, YY, XY and YX on two adjacent sites and the same bond with a Z on each of
    // its two outer neighbours, times κ = ±1, so that the flipping part of H is Σ_l (1 + κ·Z_(l−1)Z_(l+2))·b_l, b_l the
    // bond on l and l + 1; a diagonal part B, each string with an even number of Z letters, enters only through the guard.
    // With h ≠ 0 and ρ = g/ḡ (ρ = 1 where g = 0) the ring of N ≥ 6 sites pairs exactly when ρ⁴ = 1 and ρ^(wN) = 1, w = 1
    // under κ = +1 (a lone excitation winds) and w = 2 under κ = −1 (a pair of adjacent excitations winds, two hops a
    // site); the sieve asks it from its guard 2·span − 1, which is 7 where B fits in four sites. For real integer
    // coefficients ρ has order 1 (g real or 0), 2 (g imaginary), 4 (|Re g| = |Im g|) or none.
    static RingLawReading? ControlledPairingBond(List<(ulong X, ulong Z, long C)> flipping, int guard)
    {
        if (ControlledBonds(flipping) is not { } bonds) return null;
        var (p, q) = bonds;
        int kappa = p.SequenceEqual(q) ? 1 : p.SequenceEqual(q.Select(v => -v)) ? -1 : 0;
        if (kappa == 0) return null;
        long jxx = p[0], jyy = p[1], jxy = p[2], jyx = p[3];
        if (jxx == jyy && jxy == -jyx) return null;                                    // h = 0: not this law
        long re = jxx + jyy, im = jyx - jxy;
        int order = im == 0 ? 1 : re == 0 ? 2 : Math.Abs(re) == Math.Abs(im) ? 4 : 0;
        int w = kappa > 0 ? 1 : 2;
        string verdict = order == 0 ? "breaks on every ring"
            : w % order == 0 ? "pairs on every ring"
            : (2 * w) % order == 0 ? "pairs exactly where N is even"
            : "pairs exactly where 4 divides N";
        return new RingLawReading(guard, $"complement connection Theorem 10 (a pairing bond under the control 1 {(kappa > 0 ? "+" : "−")} Z·Z of its outer neighbours): {verdict}, from N = {guard}", n =>
        {
            if (n < guard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {guard}");
            return order != 0 && (w * n) % order == 0;
        });
    }

    // Theorem 10's hop and pairing under opposite controls (PROOF_PALINDROME_COMPLEMENT_CONNECTION, adopted): the plain
    // bond (J_XX, J_YY, J_XY, J_YX) on two adjacent sites splits into its hop, amplitude g, and its pairing, amplitude h,
    // and the strings with a Z on each outer neighbour carry κ·(hop − pairing), the bond κ·(J_YY, J_XX, −J_YX, −J_XY), so
    // that the hop acts under 1 + κ·Z_(l−1)Z_(l+2) and the pairing under 1 − κ·Z_(l−1)Z_(l+2). With g ≠ 0, h ≠ 0 and
    // ρ = g/ḡ the ring of N ≥ 5 sites pairs exactly when ρ² = 1, and under κ = +1 also ρ^N = 1: under κ = +1 at every N
    // where g is real and at even N where g is imaginary (Theorem 9's rule), under κ = −1 at every N where g is real or
    // imaginary; where g is neither it breaks at every N ≥ 5. Asked last, after Corollary A′, which reads some of these
    // cells as well; the sieve asks it from its guard 2·span − 1.
    static RingLawReading? OppositeControlsBond(List<(ulong X, ulong Z, long C)> flipping, int guard)
    {
        if (ControlledBonds(flipping) is not { } bonds) return null;
        var (p, q) = bonds;
        long jxx = p[0], jyy = p[1], jxy = p[2], jyx = p[3];
        long[] turned = { jyy, jxx, -jyx, -jxy };
        int kappa = q.SequenceEqual(turned) ? 1 : q.SequenceEqual(turned.Select(v => -v)) ? -1 : 0;
        if (kappa == 0) return null;
        long re = jxx + jyy, im = jyx - jxy;
        if (re == 0 && im == 0) return null;                                           // g = 0: Theorem 10's own class
        if (jxx == jyy && jxy == -jyx) return null;                                    // h = 0: a hop alone, not read
        bool real = im == 0, imaginary = re == 0;
        string verdict = real || (imaginary && kappa < 0) ? "pairs on every ring"
            : imaginary ? "pairs exactly where N is even"
            : "breaks on every ring";
        return new RingLawReading(guard, $"complement connection Theorem 10, the hop under 1 {(kappa > 0 ? "+" : "−")} Z·Z and the pairing under 1 {(kappa > 0 ? "−" : "+")} Z·Z of the outer neighbours: {verdict}, from N = {guard}", n =>
        {
            if (n < guard) throw new ArgumentOutOfRangeException(nameof(n), n, $"the law holds from N = {guard}");
            return real || (imaginary && (kappa < 0 || n % 2 == 0));
        });
    }

    // the plain bond (J_XX, J_YY, J_XY, J_YX) on two adjacent sites and the bond the strings with a Z on each of their
    // outer neighbours carry on the same two sites, read off the flipping terms in the cell's frame (plain at offsets 0, 1,
    // controlled at 1, 2 with Z at 0 and 3); null when some flipping term is of neither form
    static (long[] Plain, long[] Controlled)? ControlledBonds(List<(ulong X, ulong Z, long C)> flipping)
    {
        var plain = flipping.Where(t => t.X == 0b11UL && (t.Z & ~0b11UL) == 0).ToList();
        var controlled = flipping.Where(t => t.X == 0b110UL && (t.Z & ~0b110UL) == 0b1001UL).ToList();
        if (plain.Count == 0 || controlled.Count == 0 || plain.Count + controlled.Count != flipping.Count) return null;
        static long Coefficient(List<(ulong X, ulong Z, long C)> terms, ulong near, ulong far, bool firstY, bool secondY) => terms
            .Where(t => ((t.Z & near) != 0) == firstY && ((t.Z & far) != 0) == secondY).Sum(t => t.C);
        static long[] Bond(List<(ulong X, ulong Z, long C)> terms, ulong near, ulong far) => new[]
        {
            Coefficient(terms, near, far, false, false), Coefficient(terms, near, far, true, true),
            Coefficient(terms, near, far, false, true), Coefficient(terms, near, far, true, false),
        };
        return (Bond(plain, 1, 2), Bond(controlled, 2, 4));
    }

    // every flip set's ratio on the ring of n sites as (quarter, read set): r(x) = H_(x̄⊕m, x̄)/H_(x⊕m, x) = i^quarter·(−1)^⟨R, x⟩,
    // the proof's ratio conjugated (ElementOf reads H_(x⊕m, x)), the same read set, and every verdict the same,
    // read on the bits its strings' Z letters touch; null when some flip set is not of that form (entries of different
    // modulus, a vanishing entry, no character)
    static Dictionary<ulong, (int Quarter, ulong Read)>? FlipRatios(Theodolite.Cell norm, int n)
    {
        var byMask = ByMask(norm, n, ring: true);
        var result = new Dictionary<ulong, (int, ulong)>();
        foreach (var (mask, list) in byMask)
        {
            if (mask == 0) continue;
            ulong u = 0;
            foreach (var t in list) u |= t.Z;
            var bits = Enumerable.Range(0, n).Where(j => ((u >> j) & 1) == 1).ToArray();
            if (bits.Length > 20) return null;
            ulong Spread(int y) { ulong x = 0; for (int k = 0; k < bits.Length; k++) if (((y >> k) & 1) == 1) x |= 1UL << bits[k]; return x; }
            static GaussBig Turn(GaussBig a, int q) { for (int k = 0; k < q; k++) a = a * new GaussBig(0, 1); return a; }
            int count = 1 << bits.Length;
            var a = new GaussBig[count];
            var b = new GaussBig[count];
            for (int y = 0; y < count; y++)
            {
                a[y] = ElementOf(byMask, Spread(y), mask);
                b[y] = ElementOf(byMask, u ^ Spread(y), mask);
                if (a[y].IsZero || b[y].IsZero || a[y].Norm != b[y].Norm) return null;
            }
            int quarter = Enumerable.Range(0, 4).FirstOrDefault(q => b[0] == Turn(a[0], q), -1);
            if (quarter < 0) return null;
            ulong read = 0;
            for (int k = 0; k < bits.Length; k++)
            {
                var want = Turn(a[1 << k], quarter);
                if (b[1 << k] == want) continue;
                if (b[1 << k] == -want) { read |= 1UL << bits[k]; continue; }
                return null;
            }
            for (int y = 0; y < count; y++)
            {
                var want = Turn(a[y], quarter);
                if ((BitOperations.PopCount(Spread(y) & read) & 1) == 1) want = -want;
                if (b[y] != want) return null;
            }
            result[mask] = (quarter, read);
        }
        return result;
    }

    // v_(1+x)(m): how often 1 + x divides the mask read as a polynomial over GF(2)
    static int Valuation(ulong m)
    {
        int v = 0;
        while (m != 0 && (BitOperations.PopCount(m) & 1) == 0) { m = Div2(m, 0b11); v++; }
        return v;
    }

    static ulong Mod2(ulong a, ulong b)
    {
        int db = 63 - BitOperations.LeadingZeroCount(b);
        while (a != 0 && 63 - BitOperations.LeadingZeroCount(a) >= db) a ^= b << (63 - BitOperations.LeadingZeroCount(a) - db);
        return a;
    }

    static ulong Div2(ulong a, ulong b)
    {
        ulong q = 0;
        int db = 63 - BitOperations.LeadingZeroCount(b);
        while (a != 0 && 63 - BitOperations.LeadingZeroCount(a) >= db)
        {
            int s = 63 - BitOperations.LeadingZeroCount(a) - db;
            q |= 1UL << s;
            a ^= b << s;
        }
        if (a != 0) throw new InvalidOperationException("not divisible");
        return q;
    }

    static ulong Rot(ulong m, int p, int n)
    {
        ulong r = 0;
        for (int j = 0; j < n; j++) if (((m >> j) & 1) == 1) r |= 1UL << ((j + p) % n);
        return r;
    }

    static string Poly(ulong f) => string.Join(" + ", Enumerable.Range(0, 64).Where(j => ((f >> j) & 1) == 1)
        .Select(j => j == 0 ? "1" : j == 1 ? "x" : $"x^{j}"));
}
