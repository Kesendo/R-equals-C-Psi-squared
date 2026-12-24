using System.Numerics;
using System.Runtime.InteropServices;

namespace MirrorWorld;

// The end count (adopted 2026-09-30 from F158, docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md, whose
// typed carriers are PalindromeTwoEndCountClaim and the live witness `inspect --root twoend`). For
// L(rho) = -i[H, rho] + sum_l gamma_l (A_l rho A_l - rho) with H Hermitian, every jump A_l Hermitian
// and squaring to the identity and every rate strictly positive, the spectrum pairs about -sigma
// exactly when the two ENDS of the spectrum hold the same number of modes,
//
//     dim ker L = dim ker(L + 2 sigma),     ker L = N_,   ker(L + 2 sigma) = W_,
//
//     N_ = {M : [H, M] = 0, A_l M A_l = +M for every l},   W_ = {M : [H, M] = 0, A_l M A_l = -M for every l}
//
// (Lemma 1 of the proof). The world adopts the COUNT and reads it through Pauli strings. When every
// jump is a Pauli string, conjugation by a jump sends each string to plus or minus itself, so the
// fixed space of all the conjugations is spanned by the DARK strings (those commuting with every
// jump) and the negated space by the LIT ones (those anticommuting with every jump), and each end is
// the kernel of the commutator with H on its own span:
//
//     near = dim N_ = |dark| - rank ad_H|dark,     far = dim W_ = |lit| - rank ad_H|lit.
//
// The spans are solution sets of linear equations over GF(2), one per jump (the dark strings a
// subspace, the lit ones a coset of it, empty exactly when no string anticommutes with every jump),
// so under one dephasing axis per site each span has 2^N strings where the Liouvillian has 4^N
// columns. And the commutator is integer: for a term T of H and a string P that anticommute,
// [T, P]/2i is plus or minus the single string T·P, and for a fixed P distinct terms give distinct
// strings, so every entry of the matrix is plus or minus ONE coefficient of H, never a sum. The
// rank is taken over GF(p), sparse (SparseTable), at the primes of LiftPrimes, up to ten.
//
// That answers the premise the arc mirrorworld_what_is_missing set before any adoption: read through
// Block (Grading B), the count could only run where F1 already forces the two ends equal, since Block
// needs a number-conserving H with diagonal jumps. The string route has no such premise. It takes any
// H written as Pauli strings with integer coefficients (a rational H scaled by its common
// denominator, which moves neither kernel) and any Pauli-string jumps: off-axis, multi-site, two axes
// on one site, fields along any letter, the families where the criterion has content.
//
// What is exact and what is a bound. A rank mod p can only DROP, so each nullity read here is an
// UPPER bound on the rational one (the convention of Seed, Divisor and BlindSeat), the smallest over the primes
// kept. PalindromeByCount holds the far end's lifted lower bound against the near end's upper bound, since Lemma 3
// puts dim W_ under dim N_; a lifted far vector that certifies is an invertible element whatever the bounds read; the
// bounds printed and compared by the ranks are the nullities read. Two exact LOWER
// bounds come from single strings: a dark string that commutes with every term of H lies in N_ (and
// commuting with H is commuting term by term, since the products T·P cannot cancel), and a lit
// string that does lies in W_ (and once one such lit string F exists, multiplying by F matches the
// two sets string for string, so the two bounds are equal). The single lit strings commuting
// with H are the COLOURINGS of experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md, and each is invertible,
// so by Lemma 3 a colouring CERTIFIES the palindrome. The palindrome's absence is certified in two
// ways: by the counts, when the far end's upper bound falls below the near end's lower bound (an
// empty lit coset is the extreme case: far is exactly 0 while the identity keeps near >= 1), and by
// an ODD WORD, F158 section (f5): an invertible element of W_ commutes with H and flips every jump,
// so every word in {H, A_1 .. A_m} with an odd number of jump letters is traceless when the
// palindrome holds, and one nonzero trace rules it out at every positive rate. The words are those
// of fw.odd_word_obstruction (simulations/framework/diagnostics/f158_odd_word.py), in the same order,
// exact over the Gaussian integers; the budget is the caller's, and the default reads one jump letter
// (the Python default also reads three, whose count grows as the cube of the jump count). Over EVERY word the condition is also
// sufficient, the traces of all words fixing a finite-dimensional *-representation up to unitary
// equivalence; a finite budget decides only when it fires. The lifted kernels (LiftedKernel) add exact lower
// bounds, at the near end also through a far vector's square that is not a multiple of the identity (NearWithSquares),
// and the elements that certify (CertifyingFarElement); after them the grammar of anticommuting sums builds an element
// of the far end and checks it exactly (GrammarElement; in the verdict with the lift on and on up to ten sites), which
// reaches rows whose spans the lift does not; only where none of these exact readings applies do the ranks decide, as
// evidence, or decide nothing where they read the far end's upper bound above the near end's, and the verdict says which.
//
// An element found elsewhere can certify as well: CheckElement asks whether a real combination of
// strings is lit, commutes with H and squares to a nonzero multiple of the identity, all in exact
// integer arithmetic. The anticommuting sums of the colouring page (stage E's a·YYZ + b·ZXX, the
// defect cascade) square that way. The golden router's identity column G of F116 has its coefficients
// in Z[r] and does not fit CheckElement's integers; the tests split it as G0 + r·G1 and ask
// CommutesWithH of each part, r being irrational, with lit strings only and a square that is
// (1 + r^2)^N times the identity site by site.
//
// The rates never enter. F158 section (f3): inside the open orthant of positive rates both ends are
// rate-blind, so the object takes the jumps and no rates, and every jump it is handed is assumed to
// carry a positive rate (a zero rate removes its jump: hand over fewer jumps). A jump's sign is
// irrelevant, and the identity string is accepted as a jump (it is Hermitian and squares to one; its
// lit coset is empty and the object reports the break).
//
// Parent: the frame. F158's class is every Hermitian involution, and its proof needs neither the
// mirror group D4 nor the fold, so no mechanism of another object is consumed. The two it meets are
// DOCKED in the tests rather than inherited: MirrorGroup's R, the map rho -> rho·X^N, is the
// one-sided multiplication by the canonical element X^N of W_, and Router's identity column is an
// element of W_ that is no single string (MirrorGroup keeps the golden router deliberately outside,
// and most of W_ is not monomial, which is why MirrorGroup is not the parent). Hardness reads a
// break on the same H = Z_0 through the odd power sums of M (F117), a trace on another matrix; how
// the two traces relate is not worked out here.
//
// Deliberately outside: the frame theorem of the colouring page (which frame a given H needs), the census of the
// anticommuting-sum grammar (the grammar itself is in, as GrammarElement), the similarity L ~ -L - 2 sigma of F158
// section (f8), and the router's two-sided local W. The count decides the multiset; it does not build a palindromizer.
//
// Words, fenced at the door. An END here is an end of the SPECTRUM, the eigenvalues 0 and
// -2 sigma, not the two ends of Crack's road (the combs) nor the two ends of SpookyAction's chain.
// FAR is the left edge -2 sigma; the glossary's dark "far end" is the long-lived end of a mode's
// lifetime, the opposite end of another line, and F158 section (f1) warns that W_ holds the
// non-oscillating modes at the left edge, not "the fastest modes". DARK and LIT keep the world's
// idiom, unwatched and watched: a dark string is watched by no jump, a lit one by every jump (the
// strings, not states; BlindSeat's dark states are states). A COLOUR is the colouring page's (a
// letter per site, lit there, that every term of H accepts); F87's LinearSiteColoring is its
// sibling, a string that ANTIcommutes with H, and Mirror's "two colors" of a chain are its
// bipartite parity, unrelated.
public sealed class EndCount : GameObject
{
    /// <summary>The largest span, as a power of two: a span is enumerated string by string, so
    /// 2^MaxSpanBits strings is the most either end is asked to rank.</summary>
    public const int MaxSpanBits = 16;

    /// <summary>The largest coefficient magnitude. It bounds H's terms once those on one string are summed and an
    /// element handed to CheckElement or CommutesWithH, refusing either past it; every matrix entry is plus or minus one
    /// coefficient of H, so on H it keeps a negated coefficient inside long. It also bounds the integers of what the
    /// count builds: a lifted kernel vector at either end, taken coprime, past it is not kept, which can leave a row
    /// whose H lies far below the bound to the ranks, and an element of the grammar or a symmetry's U past it is not
    /// kept either: a symmetry's U past it changes what Explanation reads and not the reading, while a grammar element
    /// past it can leave to the ranks a row the verdict would read by the grammar.</summary>
    public const long MaxCoefficient = 1L << 62;

    public int N { get; }

    /// <summary>H's terms as the object holds them (merged, zeros dropped), in the order CliffordMap indexes.</summary>
    public IReadOnlyList<(string Letters, long Coefficient)> Terms => terms.Select(t => (t.S.ToString(N), t.C)).ToList();

    /// <summary>The jumps as the object holds them, one Pauli string each.</summary>
    public IReadOnlyList<string> Jumps => jumpStrings.Select(j => j.ToString(N)).ToList();
    readonly (PauliString S, long C)[] terms;
    readonly PauliString[] jumpStrings;
    readonly World world;

    List<PauliString>? dark, lit;
    (int Near, int Far)? lower;
    readonly Dictionary<(bool Far, int Prime), int> nullity = new();   // an end's nullity at the i-th prime of LiftPrimes

    public EndCount(World world, int n, IReadOnlyList<(string Letters, long Coefficient)> hamiltonian,
        IReadOnlyList<string> jumps) : base(world)
    {
        if (n < 1 || n > PauliString.MaxSites)
            throw new ArgumentOutOfRangeException(nameof(n), n, $"1 to {PauliString.MaxSites} sites");
        if (jumps.Count == 0)
            throw new ArgumentException("F158 needs at least one jump", nameof(jumps));
        N = n;
        this.world = world;
        terms = Combine(hamiltonian, n).ToArray();
        jumpStrings = jumps.Select(j => ParseSized(j, n)).ToArray();
    }

    // left: what the count itself produces.
    public override IReadOnlyList<string> Own => new[] { "near", "far", "colour", "word" };

    static PauliString ParseSized(string letters, int n)
    {
        if (letters.Length != n)
            throw new ArgumentException($"'{letters}' has {letters.Length} letters on {n} sites");
        return PauliString.Parse(letters);
    }

    static IEnumerable<(PauliString S, long C)> Combine(IReadOnlyList<(string Letters, long Coefficient)> terms, int n)
    {
        // summed exactly and bounded AFTER summing: two in-range coefficients on one string can
        // reach long.MinValue, whose negation in Columns would wrap
        var sum = new Dictionary<PauliString, BigInteger>();
        foreach (var (letters, c) in terms)
        {
            var s = ParseSized(letters, n);
            sum[s] = (sum.TryGetValue(s, out var old) ? old : BigInteger.Zero) + c;
        }
        foreach (var v in sum.Values)
            if (BigInteger.Abs(v) > MaxCoefficient)
                throw new ArgumentOutOfRangeException(nameof(terms), v, $"|coefficient| exceeds {MaxCoefficient}");
        return sum.Where(kv => !kv.Value.IsZero).Select(kv => (kv.Key, (long)kv.Value)).ToList();
    }

    // ---- the two spans, as solution sets over GF(2) ----

    /// <summary>The strings commuting with every jump.</summary>
    public IReadOnlyList<PauliString> DarkStrings() => dark ??= Span(lit: false);

    /// <summary>The strings anticommuting with every jump (possibly none).</summary>
    public IReadOnlyList<PauliString> LitStrings() => lit ??= Span(lit: true);

    // A string is the 2N-bit vector v = x | z << N; the symplectic form with a jump a is the GF(2)
    // functional whose x part is a.Z and whose z part is a.X. Dark: every functional 0; lit: every 1.
    List<PauliString> Span(bool lit)
    {
        int width = 2 * N;
        var rows = jumpStrings.Select(a => (F: a.Z | (a.X << N), T: lit ? 1 : 0)).ToList();
        var pivotCols = new List<int>();
        int r = 0;
        for (int c = 0; c < width && r < rows.Count; c++)
        {
            int piv = -1;
            for (int i = r; i < rows.Count; i++)
                if (((rows[i].F >> c) & 1) == 1) { piv = i; break; }
            if (piv < 0) continue;
            (rows[r], rows[piv]) = (rows[piv], rows[r]);
            for (int i = 0; i < rows.Count; i++)
                if (i != r && ((rows[i].F >> c) & 1) == 1)
                    rows[i] = (rows[i].F ^ rows[r].F, rows[i].T ^ rows[r].T);
            pivotCols.Add(c);
            r++;
        }
        for (int i = r; i < rows.Count; i++)
            if (rows[i].T == 1) return new List<PauliString>();     // 0 = 1: no string anticommutes with every jump

        ulong particular = 0;
        for (int i = 0; i < r; i++)
            if (rows[i].T == 1) particular |= 1UL << pivotCols[i];
        var basis = new List<ulong>();
        for (int c = 0; c < width; c++)
        {
            if (pivotCols.Contains(c)) continue;
            ulong v = 1UL << c;
            for (int i = 0; i < r; i++)
                if (((rows[i].F >> c) & 1) == 1) v |= 1UL << pivotCols[i];
            basis.Add(v);
        }
        if (basis.Count > MaxSpanBits)
            throw new InvalidOperationException(
                $"a span of 2^{basis.Count} strings exceeds 2^{MaxSpanBits}: too few jumps for this many sites");

        ulong mask = N == 64 ? ulong.MaxValue : (1UL << N) - 1;
        var result = new List<PauliString>(1 << basis.Count);
        ulong cur = particular;
        for (int k = 0; k < (1 << basis.Count); k++)
        {
            if (k > 0) cur ^= basis[BitOperations.TrailingZeroCount(k)];   // Gray code: one basis vector per step
            result.Add(new PauliString(cur & mask, cur >> N));
        }
        return result;
    }

    // ---- the two counts ----

    // The commutator on a span, column by column: the column of P holds (ad_H P)/2i, one entry
    // +h_T or -h_T per term T anticommuting with P, at the row of the string T·P. Laid out as a table whose
    // rows are those columns, one per string of the span, in the span's order. An array holds Array.MaxLength
    // places, some 2·10^9, and a commutator that fills more is refused.
    SparseTable Columns(IReadOnlyList<PauliString> span)
    {
        var start = new int[span.Count + 1];
        for (int j = 0; j < span.Count; j++)
        {
            int held = 0;
            foreach (var (t, _) in terms)
                if (!PauliString.Commute(t, span[j])) held++;
            if (held > Array.MaxLength - start[j])
                throw new InvalidOperationException($"the commutator fills more than {Array.MaxLength} places on a span of {span.Count} strings");
            start[j + 1] = start[j] + held;
        }
        var row = new int[start[^1]];
        var entry = new long[start[^1]];
        // the strings T·P numbered as they come, looked up in a list of all 4^N strings where that is short beside the work
        int rows = 0;
        int[]? listed = 2 * N <= 24 && 1L << 2 * N <= 16L * row.Length ? new int[1 << 2 * N] : null;
        var found = new Dictionary<ulong, int>();
        for (int j = 0, k = 0; j < span.Count; j++)
            foreach (var (t, h) in terms)
            {
                if (PauliString.Commute(t, span[j])) continue;
                var (prod, phase) = PauliString.Multiply(t, span[j]);
                ulong key = prod.X | prod.Z << N;
                ref int number = ref listed is not null ? ref listed[key] : ref CollectionsMarshal.GetValueRefOrAddDefault(found, key, out _);
                if (number == 0) number = ++rows;
                row[k] = number - 1;
                entry[k++] = phase == 1 ? h : -h;      // [T,P] = 2 i^phase T·P, phase odd; divided by 2i: i^(phase-1) = +1 or -1
            }
        return new SparseTable(rows, start, row, entry);
    }

    /// <summary>The nullity of the commutator on the dark (near) and lit (far) spans at one prime:
    /// each an upper bound on the rational count.</summary>
    public (int Near, int Far) NullitiesAt(long p)
    {
        var d = DarkStrings();
        var l = LitStrings();
        return (d.Count - ModP.SparseRank(Columns(d), p), l.Count - ModP.SparseRank(Columns(l), p));
    }

    /// <summary>The counts as upper bounds: at each end the smallest nullity over the first primes of LiftPrimes
    /// (all of them by default, the bounds the run modes print). A nullity modulo p exceeds the rational one exactly
    /// where p divides every minor of the rational rank's size; a further prime can only lower the minimum, and the
    /// code takes a bound as exact only where an exact lower bound meets it. The primes are read in order until a
    /// bound meets that end's exact lower bound from single strings, below which no prime reads; each prime's
    /// nullity is read once and kept.</summary>
    public (int Near, int Far) UpperCounts(int primes = 0)
    {
        if (primes < 0 || primes > LiftPrimes.Length) throw new ArgumentOutOfRangeException(nameof(primes));
        int budget = primes == 0 ? LiftPrimes.Length : primes;
        var (loNear, loFar) = LowerCounts();
        return (Smallest(far: false, loNear), Smallest(far: true, loFar));

        int Smallest(bool far, int floor)
        {
            var span = far ? LitStrings() : DarkStrings();
            SparseTable? table = null;
            int best = span.Count;
            for (int i = 0; i < budget && best > floor; i++)
            {
                if (!nullity.TryGetValue((far, i), out int k))
                    nullity[(far, i)] = k = span.Count - (table ??= Columns(span)).Rank(LiftPrimes[i]);
                best = Math.Min(best, k);
            }
            return best;
        }
    }

    bool CommutesTermwise(PauliString p) => terms.All(t => PauliString.Commute(t.S, p));

    /// <summary>The colourings: the lit strings commuting with H. Each lies in W_ and is invertible.</summary>
    public IReadOnlyList<PauliString> Colourings() => LitStrings().Where(CommutesTermwise).ToList();

    /// <summary>The counts as exact lower bounds, from single strings. Once one colouring F exists,
    /// multiplication by F carries the dark strings commuting with H one to one onto the lit ones
    /// that do, so the two bounds are then equal and Lemma 3's near >= far adds nothing to them.</summary>
    public (int Near, int Far) LowerCounts()
        => lower ??= (DarkStrings().Count(CommutesTermwise), Colourings().Count);

    // ---- the odd word, F158 section (f5) ----

    public sealed record OddWord(string Word, BigInteger TraceRe, BigInteger TraceIm);

    // An operator as {string: Gaussian integer}.
    static Dictionary<PauliString, (BigInteger Re, BigInteger Im)> Mul(
        Dictionary<PauliString, (BigInteger Re, BigInteger Im)> a, Dictionary<PauliString, (BigInteger Re, BigInteger Im)> b)
    {
        var o = new Dictionary<PauliString, (BigInteger Re, BigInteger Im)>();
        foreach (var (s, (ar, ai)) in a)
            foreach (var (t, (br, bi)) in b)
            {
                var (u, k) = PauliString.Multiply(s, t);
                var (re, im) = TimesIPower(ar * br - ai * bi, ar * bi + ai * br, k);
                var (r0, i0) = o.TryGetValue(u, out var old) ? old : (BigInteger.Zero, BigInteger.Zero);
                o[u] = (r0 + re, i0 + im);
            }
        foreach (var key in o.Where(kv => kv.Value.Re.IsZero && kv.Value.Im.IsZero).Select(kv => kv.Key).ToList())
            o.Remove(key);
        return o;
    }

    static (BigInteger Re, BigInteger Im) TimesIPower(BigInteger re, BigInteger im, int k)
    {
        for (int j = 0; j < k; j++) (re, im) = (-im, re);
        return (re, im);
    }

    // the coefficient of the string s in the product a·b, the product not written out: each string of a meets the one
    // string of b that completes it to s
    static (BigInteger Re, BigInteger Im) Coefficient(Dictionary<PauliString, (BigInteger Re, BigInteger Im)> a,
        Dictionary<PauliString, (BigInteger Re, BigInteger Im)> b, PauliString s)
    {
        BigInteger re = 0, im = 0;
        foreach (var (u, (ar, ai)) in a)
        {
            var v = new PauliString(u.X ^ s.X, u.Z ^ s.Z);
            if (!b.TryGetValue(v, out var y)) continue;
            var (r, i) = TimesIPower(ar * y.Re - ai * y.Im, ar * y.Im + ai * y.Re, PauliString.Multiply(u, v).PhasePower);
            re += r;
            im += i;
        }
        return (re, im);
    }

    /// <summary>The shortest word with an odd number of jump letters whose trace is nonzero, or null
    /// (no conclusion). The words and their order are fw.odd_word_obstruction's: Tr(H^k A_i) for
    /// k &lt;= maxPower, then with maxJumps = 3 the words H^a A_i H^b A_j H^c A_k with a + b + c &lt;=
    /// maxPower over every ordered jump triple, sorted by total power and then by jump count. The
    /// default reads one jump letter; the triple words grow as m^3 and are asked for explicitly.</summary>
    public OddWord? Word(int maxPower = 4, int maxJumps = 1)
    {
        if (maxPower < 0) throw new ArgumentOutOfRangeException(nameof(maxPower));
        if (maxJumps != 1 && maxJumps != 3) throw new ArgumentOutOfRangeException(nameof(maxJumps), "1 or 3");
        var one = new Dictionary<PauliString, (BigInteger, BigInteger)> { [PauliString.Identity] = (1, 0) };
        var h = terms.ToDictionary(t => t.S, t => ((BigInteger)t.C, BigInteger.Zero));
        var powers = new List<Dictionary<PauliString, (BigInteger Re, BigInteger Im)>> { one };
        // H^k, written out when a word first asks for it
        Dictionary<PauliString, (BigInteger Re, BigInteger Im)> Power(int k)
        {
            while (powers.Count <= k) powers.Add(Mul(powers[^1], h));
            return powers[k];
        }

        int m = jumpStrings.Length;
        var words = new List<(int Total, int Jumps, string Name, int[] Hp, int[] Js)>();
        for (int k = 0; k <= maxPower; k++)
            for (int i = 0; i < m; i++)
                words.Add((k, 1, k > 0 ? $"H^{k}·A{i}" : $"A{i}", new[] { k }, new[] { i }));
        if (maxJumps >= 3)
            for (int total = 0; total <= maxPower; total++)
                for (int a = 0; a <= total; a++)
                    for (int b = 0; b <= total; b++)
                    {
                        int c = total - a - b;
                        if (c < 0) continue;
                        for (int t0 = 0; t0 < m; t0++)
                            for (int t1 = 0; t1 < m; t1++)
                                for (int t2 = 0; t2 < m; t2++)
                                    words.Add((total, 3, $"H^{a}·A{t0}·H^{b}·A{t1}·H^{c}·A{t2}",
                                        new[] { a, b, c }, new[] { t0, t1, t2 }));
                    }

        BigInteger dim = BigInteger.One << N;
        // the partial products H^a A_t0 H^b and H^a A_t0 H^b A_t1 H^c recur across words, so each is built once
        var memo = new Dictionary<string, Dictionary<PauliString, (BigInteger Re, BigInteger Im)>>();
        Dictionary<PauliString, (BigInteger Re, BigInteger Im)> TimesJump(Dictionary<PauliString, (BigInteger Re, BigInteger Im)> x, int t)
            => Mul(x, new Dictionary<PauliString, (BigInteger, BigInteger)> { [jumpStrings[t]] = (1, 0) });
        foreach (var w in words.OrderBy(w => w.Total).ThenBy(w => w.Jumps))
        {
            // prefix = everything before the last jump letter; Tr(prefix · A) = 2^N · prefix[A],
            // since A·A = I with phase +1 and no other string times A is the identity. With one jump letter
            // the prefix is H^k, and its one coefficient is read off two halves, H^k not multiplied out for it.
            (BigInteger Re, BigInteger Im) coef;
            if (w.Js.Length == 1) coef = Coefficient(Power(w.Total / 2), Power((w.Total + 1) / 2), jumpStrings[w.Js[0]]);
            else
            {
                var prefix = Power(w.Hp[0]);
                string key = $"{w.Hp[0]}";
                for (int j = 0; j < w.Js.Length - 1; j++)
                {
                    key += $"|{w.Js[j]}|{w.Hp[j + 1]}";
                    if (!memo.TryGetValue(key, out var next))
                        memo[key] = next = Mul(TimesJump(prefix, w.Js[j]), Power(w.Hp[j + 1]));
                    prefix = next;
                }
                prefix.TryGetValue(jumpStrings[w.Js[^1]], out coef);      // (0, 0) where the string is absent
            }
            if (!(coef.Re.IsZero && coef.Im.IsZero))
                return new OddWord(w.Name, coef.Re * dim, coef.Im * dim);
        }
        return null;
    }

    // ---- the symmetries of (H, jumps) ----

    /// <summary>A symmetry: a permutation of the sites composed with one proper rotation of the
    /// letter frame, applied to every site. Perm[l] is the site letter l moves to; Rotation[a] and
    /// Sign[a] give the image of X (a = 0), Y (1), Z (2) as sign·letter.</summary>
    public sealed record Symmetry(int[] Perm, int[] Rotation, int[] Sign)
    {
        public bool MovesSites => Perm.Select((t, l) => t != l).Any(x => x);
        public bool IsIdentity => !MovesSites && Rotation.SequenceEqual(new[] { 0, 1, 2 }) && Sign.All(s => s == 1);
        public override string ToString() =>
            $"sites [{string.Join(",", Perm)}], X->{(Sign[0] < 0 ? "-" : "")}{"XYZ"[Rotation[0]]} " +
            $"Y->{(Sign[1] < 0 ? "-" : "")}{"XYZ"[Rotation[1]]} Z->{(Sign[2] < 0 ? "-" : "")}{"XYZ"[Rotation[2]]}";
    }

    /// <summary>The 24 proper rotations that permute the three axes up to sign: signed permutation
    /// matrices of determinant +1.</summary>
    public static IReadOnlyList<(int[] Rotation, int[] Sign)> CubeRotations()
    {
        var list = new List<(int[], int[])>();
        foreach (var perm in new[] { new[] { 0, 1, 2 }, new[] { 0, 2, 1 }, new[] { 1, 0, 2 }, new[] { 1, 2, 0 }, new[] { 2, 0, 1 }, new[] { 2, 1, 0 } })
        {
            // the cyclic orders are the even permutations
            int parity = perm[1] == (perm[0] + 1) % 3 ? 1 : -1;
            for (int s = 0; s < 8; s++)
            {
                var sign = new[] { (s & 1) == 0 ? 1 : -1, (s & 2) == 0 ? 1 : -1, (s & 4) == 0 ? 1 : -1 };
                if (parity * sign[0] * sign[1] * sign[2] == 1) list.Add((perm, sign));
            }
        }
        return list;
    }

    /// <summary>The image of a string under a symmetry, with the product of the letter signs.</summary>
    static (PauliString S, int Sign) Apply(Symmetry g, PauliString p)
    {
        // letter index a: X = 0, Y = 1, Z = 2, read from the (x, z) bits of each site
        ulong x = 0, z = 0;
        int sign = 1;
        for (int l = 0; l < g.Perm.Length; l++)
        {
            int xb = (int)((p.X >> l) & 1), zb = (int)((p.Z >> l) & 1);
            if (xb == 0 && zb == 0) continue;
            int a = xb == 1 ? (zb == 1 ? 1 : 0) : 2;
            int b = g.Rotation[a];
            sign *= g.Sign[a];
            int t = g.Perm[l];
            if (b != 2) x |= 1UL << t;
            if (b != 0) z |= 1UL << t;
        }
        return (new PauliString(x, z), sign);
    }

    /// <summary>Every symmetry of (H, jumps) in the group of site permutations times the 24 cube
    /// rotations: H mapped onto itself coefficient by coefficient, the jump set onto itself up to the
    /// sign of each jump (a jump's sign never enters L). Exact, string by string; N ≤ 8.</summary>
    public IReadOnlyList<Symmetry> Symmetries()
    {
        if (N > 8) throw new InvalidOperationException("the site permutations are enumerated; N <= 8");
        var h = terms.ToDictionary(t => t.S, t => t.C);
        var jumpSet = jumpStrings.ToHashSet();
        var found = new List<Symmetry>();
        var rotations = CubeRotations();
        foreach (var perm in Permutations(N))
            foreach (var (rot, sgn) in rotations)
            {
                var g = new Symmetry(perm, rot, sgn);
                bool ok = true;
                foreach (var (t, c) in terms)
                {
                    var (img, s) = Apply(g, t);
                    if (!h.TryGetValue(img, out long c2) || c2 != s * c) { ok = false; break; }
                }
                if (ok)
                    foreach (var a in jumpStrings)
                        if (!jumpSet.Contains(Apply(g, a).S)) { ok = false; break; }
                if (ok) found.Add(g);
            }
        return found;
    }

    static IEnumerable<int[]> Permutations(int n)
    {
        var a = Enumerable.Range(0, n).ToArray();
        IEnumerable<int[]> Rec(int k)
        {
            if (k == n) { yield return (int[])a.Clone(); yield break; }
            for (int i = k; i < n; i++)
            {
                (a[k], a[i]) = (a[i], a[k]);
                foreach (var r in Rec(k + 1)) yield return r;
                (a[k], a[i]) = (a[i], a[k]);
            }
        }
        return Rec(0);
    }

    // ---- the far element a symmetry builds ----

    /// <summary>The axis of a π rotation among the cube rotations, as integer components, or null when
    /// the rotation is not a π rotation. The nine π rotations are the three about the letter axes and
    /// the six about the bisectors of two letters.</summary>
    public static (long X, long Y, long Z)? HalfTurnAxis(int[] rotation, int[] sign)
    {
        var m = new long[3, 3];
        for (int a = 0; a < 3; a++) m[rotation[a], a] = sign[a];
        long trace = m[0, 0] + m[1, 1] + m[2, 2];
        if (trace != -1) return null;                          // a π rotation has trace 1 + 2 cos π = -1
        // its axis spans the kernel of M - 1; for a signed permutation of this kind it is a letter or a bisector
        var axis = new long[3];
        for (int a = 0; a < 3; a++)
            if (rotation[a] == a && sign[a] == 1) { axis[a] = 1; return (axis[0], axis[1], axis[2]); }
        for (int a = 0; a < 3; a++)
        {
            int b = rotation[a];
            if (b != a && rotation[b] == a && sign[a] == sign[b]) { axis[a] = 1; axis[b] = sign[a]; return (axis[0], axis[1], axis[2]); }
        }
        return null;
    }

    /// <summary>The far element a symmetry builds, when one does: a symmetry g = (σ, R) of (H, jumps)
    /// whose rotation R is the π rotation about an axis n, whose permutation σ is an involution fixing
    /// every site a jump acts on, and under which every jump goes to minus itself, gives
    ///
    ///     U_g = P_σ · (n·σ)^⊗N,
    ///
    /// with P_σ the permutation of tensor factors. U_g implements g, so Ad_U fixes H and negates every
    /// jump: U_g lies in W_, and it is invertible (a multiple of a unitary), so by F158 it carries the
    /// palindrome. Built exactly as a combination of strings with integer coefficients (2·SWAP_ij =
    /// 1 + X_iX_j + Y_iY_j + Z_iZ_j) and handed to CheckElement, so the construction is checked rather
    /// than trusted. Null when no symmetry of this kind exists.</summary>
    public (Symmetry G, IReadOnlyList<(string Letters, long Coefficient)> Element)? SymmetryElement()
    {
        foreach (var g in Symmetries())
        {
            var axis = HalfTurnAxis(g.Rotation, g.Sign);
            if (axis is null) continue;
            if (Enumerable.Range(0, N).Any(l => g.Perm[g.Perm[l]] != l)) continue;          // σ an involution
            bool negates = jumpStrings.All(a =>
            {
                for (int l = 0; l < N; l++)
                    if (((a.X >> l) & 1 | (a.Z >> l) & 1) != 0 && g.Perm[l] != l) return false;
                var (img, s) = Apply(g, a);
                return img == a && s == -1;
            });
            if (!negates) continue;

            var one = new Dictionary<PauliString, (BigInteger Re, BigInteger Im)> { [PauliString.Identity] = (1, 0) };
            var u = one;
            for (int i = 0; i < N; i++)
            {
                int j = g.Perm[i];
                if (j <= i) continue;
                var swap = new Dictionary<PauliString, (BigInteger Re, BigInteger Im)> { [PauliString.Identity] = (1, 0) };
                foreach (char c in "XYZ")
                {
                    var letters = Enumerable.Repeat('I', N).ToArray();
                    letters[i] = letters[j] = c;
                    swap[PauliString.Parse(new string(letters))] = (1, 0);
                }
                u = Mul(u, swap);
            }
            var (nx, ny, nz) = axis.Value;
            for (int l = 0; l < N; l++)
            {
                var site = new Dictionary<PauliString, (BigInteger Re, BigInteger Im)>();
                foreach (var (c, v) in new[] { ('X', nx), ('Y', ny), ('Z', nz) })
                {
                    if (v == 0) continue;
                    var letters = Enumerable.Repeat('I', N).ToArray();
                    letters[l] = c;
                    site[PauliString.Parse(new string(letters))] = (v, 0);
                }
                u = Mul(u, site);
            }
            // P_σ (σ an involution) is Hermitian and commutes with (n·σ)^⊗N, so no imaginary part survives
            if (u.Values.Any(c => !c.Im.IsZero) || u.Values.Any(c => BigInteger.Abs(c.Re) > MaxCoefficient)) continue;
            var element = u.Select(kv => (kv.Key.ToString(N), (long)kv.Value.Re)).ToList();
            if (CheckElement(element).Certifies) return (g, element);
        }
        return null;
    }

    // ---- every site dephased: the complement connection ----

    /// <summary>The image of a letter under the proper rotation that turns a site's jump letter into Z,
    /// with its sign: Z fixed; for X the Hadamard, X ↔ Z and Y → −Y; for Y the cyclic X → Y → Z → X.
    /// A proper rotation, so conjugation by a single-site unitary: the product table XY = iZ (and its
    /// cycles) is kept.</summary>
    public static (char Letter, int Sign) TurnToZ(char letter, char jump) => (jump, letter) switch
    {
        ('Z', _) => (letter, 1),
        ('X', 'X') => ('Z', 1), ('X', 'Z') => ('X', 1), ('X', 'Y') => ('Y', -1),
        ('Y', 'Y') => ('Z', 1), ('Y', 'Z') => ('X', 1), ('Y', 'X') => ('Y', 1),
        _ => throw new ArgumentException($"letters and jumps are X, Y or Z; got {letter} under {jump}"),
    };

    /// <summary>The reading of docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md when every site carries
    /// exactly one single-site jump: HoppingComponents = dim of the near end (the components of H's
    /// hopping graph on bitstrings in the jumps' eigenbasis), UnionComponents the components of that
    /// graph joined with its image under the complement x -> x̄, Good the union components on which the
    /// complement connection d_y / d_x = H_xy / H_{x̄ȳ} has a flat section (|H_xy| = |H_{x̄ȳ}| on every
    /// edge, H_xx = H_{x̄x̄} on every vertex, trivial holonomy), which is the dimension of the far end;
    /// AllGood, every union component good, is the palindrome. Null when some site is undephased or a
    /// jump acts on more than one site. Exact: the entries are Gaussian integers, the sections Gaussian
    /// rationals. N ≤ 10.</summary>
    public (int HoppingComponents, int UnionComponents, int Good, bool AllGood)? ComplementConnection()
    {
        if (N > 10) throw new InvalidOperationException("the hopping graph has 2^N vertices; N <= 10");
        var axis = new char[N];
        foreach (var a in jumpStrings)
        {
            var sites = Enumerable.Range(0, N).Where(l => Touches(a, l)).ToList();
            if (sites.Count != 1) return null;
            if (axis[sites[0]] != '\0') return null;
            axis[sites[0]] = a.Letter(sites[0]);
        }
        if (axis.Any(c => c == '\0')) return null;

        int d = 1 << N;
        var re = new Dictionary<(int, int), BigInteger>();
        var im = new Dictionary<(int, int), BigInteger>();
        foreach (var (t, c) in terms)
        {
            var letters = new char[N];
            int sign = 1;
            for (int l = 0; l < N; l++)
            {
                char ch = t.Letter(l);
                if (ch == 'I') { letters[l] = 'I'; continue; }
                var (nl, sg) = TurnToZ(ch, axis[l]);
                letters[l] = nl; sign *= sg;
            }
            var q = PauliString.Parse(new string(letters));
            int ny = System.Numerics.BitOperations.PopCount(q.X & q.Z);
            for (int col = 0; col < d; col++)
            {
                int row = col ^ (int)q.X;
                int k = (ny + 2 * System.Numerics.BitOperations.PopCount((ulong)col & q.Z)) & 3;
                BigInteger v = sign * (BigInteger)c;
                var key = (row, col);
                if (k == 0 || k == 2) re[key] = (re.TryGetValue(key, out var o) ? o : 0) + (k == 0 ? v : -v);
                else im[key] = (im.TryGetValue(key, out var o) ? o : 0) + (k == 1 ? v : -v);
            }
        }
        (BigInteger Re, BigInteger Im) H(int r, int c) =>
            (re.TryGetValue((r, c), out var a) ? a : 0, im.TryGetValue((r, c), out var b) ? b : 0);
        bool Zero((BigInteger Re, BigInteger Im) z) => z.Re.IsZero && z.Im.IsZero;
        int Comp(int x) => x ^ (d - 1);

        var nbr = new List<int>[d];
        for (int x = 0; x < d; x++) nbr[x] = new List<int>();
        foreach (var key in re.Keys.Concat(im.Keys).Distinct())
        {
            var (r, c) = key;
            if (r == c || Zero(H(r, c))) continue;
            nbr[r].Add(c); nbr[c].Add(r);                                  // H's hopping edge
            nbr[Comp(r)].Add(Comp(c)); nbr[Comp(c)].Add(Comp(r));          // and its complement image
        }
        int Components(bool union)
        {
            var seen = new bool[d];
            int count = 0;
            for (int s0 = 0; s0 < d; s0++)
            {
                if (seen[s0]) continue;
                count++;
                var stack = new Stack<int>(); stack.Push(s0); seen[s0] = true;
                while (stack.Count > 0)
                {
                    int x = stack.Pop();
                    foreach (int y in nbr[x])
                        if (!seen[y] && (union || !Zero(H(x, y)))) { seen[y] = true; stack.Push(y); }
                }
            }
            return count;
        }
        int hopping = Components(union: false);

        // the flat sections, component by component of the union graph, as Gaussian rationals (re, im) / den
        var sec = new (BigInteger Re, BigInteger Im, BigInteger Den)?[d];
        int unionCount = 0, good = 0;
        for (int s0 = 0; s0 < d; s0++)
        {
            if (sec[s0] is not null) continue;
            unionCount++;
            bool ok = true;
            sec[s0] = (1, 0, 1);
            var stack = new Stack<int>(); stack.Push(s0);
            while (stack.Count > 0)
            {
                int x = stack.Pop();
                var hxx = H(x, x); var hcc = H(Comp(x), Comp(x));
                if (hxx != hcc) ok = false;
                foreach (int y in nbr[x])
                {
                    var a = H(x, y); var b = H(Comp(x), Comp(y));
                    // equal moduli; also implied by the holonomy, since the edge is walked in both
                    // directions and the reverse ratio is the conjugate one
                    if (a.Re * a.Re + a.Im * a.Im != b.Re * b.Re + b.Im * b.Im || Zero(a)) { ok = false; }
                    // d_y = d_x · a / b = d_x · a · conj(b) / |b|^2
                    var (dr, di, dd) = sec[x]!.Value;
                    BigInteger nr = a.Re * b.Re + a.Im * b.Im, ni = a.Im * b.Re - a.Re * b.Im, n2 = b.Re * b.Re + b.Im * b.Im;
                    (BigInteger, BigInteger, BigInteger) v = n2.IsZero ? (0, 0, 1) : (dr * nr - di * ni, dr * ni + di * nr, dd * n2);
                    var gv = BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(v.Item1, v.Item2), v.Item3);
                    if (!gv.IsZero && !gv.IsOne) v = (v.Item1 / gv, v.Item2 / gv, v.Item3 / gv);
                    if (sec[y] is null) { sec[y] = v; stack.Push(y); }
                    else
                    {
                        var (yr, yi, yd) = sec[y]!.Value;
                        if (yr * v.Item3 != v.Item1 * yd || yi * v.Item3 != v.Item2 * yd) ok = false;
                    }
                }
            }
            if (ok) good++;
        }
        return (hopping, unionCount, good, good == unionCount);
    }

    // ---- undephased sites with a conserved letter: the sector connection ----

    /// <summary>The reading of Theorem 4 of docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md: every
    /// dephased site carries exactly one single-site jump, and every undephased site u a letter P_u that H
    /// conserves (every term of H has I or P_u at u; a site H does not touch conserves Z). Turn each jump and
    /// each conserved letter to Z; H is then block diagonal in the undephased bits, H = ⊕_σ H_σ with each
    /// H_σ a matrix on the dephased bits, and with H̄_σ(x, y) = H_σ(x̄, ȳ) (the complement on the dephased
    /// bits only)
    ///
    ///     near = Σ_{σ,τ} hom(H_τ, H_σ),   far = Σ_{σ,τ} hom(H_τ, H̄_σ),
    ///
    /// hom(A, B) = dim{g : B_xy·g_y = g_x·A_xy}, the good components of the graph whose edges are the
    /// nonzero off-diagonal entries of A or B (|A_xy| = |B_xy| on every edge, A_xx = B_xx, trivial holonomy
    /// of g_y/g_x = A_xy/B_xy). Null when a jump is not a single letter on one site, a site carries two
    /// jumps, or an undephased site has no conserved letter. With no undephased site it is Theorem 2.
    /// Cross is the part of the two counts that pairs two different sectors (σ ≠ τ).
    /// Exact over the Gaussian rationals; N ≤ 10.</summary>
    public (int Near, int Far, int Sectors, int Cross)? SectorConnection()
    {
        if (N > 10) throw new InvalidOperationException("the graphs have 2^N vertices; N <= 10");
        var axis = new char[N];
        foreach (var a in jumpStrings)
        {
            var sites = Enumerable.Range(0, N).Where(l => Touches(a, l)).ToList();
            if (sites.Count != 1 || axis[sites[0]] != '\0') return null;
            axis[sites[0]] = a.Letter(sites[0]);
        }
        var free = Enumerable.Range(0, N).Where(l => axis[l] == '\0').ToList();
        foreach (int u in free)
        {
            var used = terms.Select(t => t.S.Letter(u)).Where(c => c != 'I').Distinct().ToList();
            if (used.Count > 1) return null;
            axis[u] = used.Count == 1 ? used[0] : 'Z';
        }
        var dephased = Enumerable.Range(0, N).Where(l => !free.Contains(l)).ToList();

        // H turned, as (row, col) -> Gaussian integer over all N bits
        int d = 1 << N;
        var h = new Dictionary<(int, int), (BigInteger Re, BigInteger Im)>();
        foreach (var (t, c) in terms)
        {
            var letters = new char[N];
            int sign = 1;
            for (int l = 0; l < N; l++)
            {
                char ch = t.Letter(l);
                if (ch == 'I') { letters[l] = 'I'; continue; }
                var (nl, sg) = TurnToZ(ch, axis[l]);
                letters[l] = nl; sign *= sg;
            }
            var q = PauliString.Parse(new string(letters));
            int ny = System.Numerics.BitOperations.PopCount(q.X & q.Z);
            for (int col = 0; col < d; col++)
            {
                int row = col ^ (int)q.X;
                int k = (ny + 2 * System.Numerics.BitOperations.PopCount((ulong)col & q.Z)) & 3;
                BigInteger v = sign * (BigInteger)c;
                var add = k switch { 0 => (v, BigInteger.Zero), 1 => (BigInteger.Zero, v), 2 => (-v, BigInteger.Zero), _ => (BigInteger.Zero, -v) };
                var old = h.TryGetValue((row, col), out var o) ? o : (BigInteger.Zero, BigInteger.Zero);
                h[(row, col)] = (old.Item1 + add.Item1, old.Item2 + add.Item2);
            }
        }

        // split into sectors of the undephased bits; the dephased bits are re-indexed 0 .. 2^|S| - 1
        int m = dephased.Count, fs = free.Count, dim = 1 << m;
        static int Sub(int v, List<int> sites)
        {
            int r = 0;
            for (int j = 0; j < sites.Count; j++) r |= ((v >> sites[j]) & 1) << j;
            return r;
        }
        var blocks = Enumerable.Range(0, 1 << fs).Select(_ => new Dictionary<(int, int), (BigInteger Re, BigInteger Im)>()).ToArray();
        foreach (var ((r, c), e) in h)
        {
            if (e.Re.IsZero && e.Im.IsZero) continue;
            int sr = Sub(r, free), sc = Sub(c, free);
            if (sr != sc) throw new InvalidOperationException("H does not conserve the turned letters of the undephased sites");
            blocks[sr][(Sub(r, dephased), Sub(c, dephased))] = e;
        }
        var bars = blocks.Select(b => b.ToDictionary(kv => (kv.Key.Item1 ^ (dim - 1), kv.Key.Item2 ^ (dim - 1)), kv => kv.Value)).ToArray();

        int near = 0, far = 0, cross = 0;
        for (int s = 0; s < blocks.Length; s++)
            for (int t = 0; t < blocks.Length; t++)
            {
                int hn = Hom(blocks[t], blocks[s], dim), hf = Hom(blocks[t], bars[s], dim);
                near += hn;
                far += hf;
                if (s != t) cross += hn + hf;
            }
        return (near, far, blocks.Length, cross);
    }

    /// <summary>dim{g on 0 .. dim − 1 : B_xy·g_y = g_x·A_xy for all x, y}, for A and B Hermitian: the good
    /// components of the graph whose edges are the nonzero off-diagonal entries of A or B.</summary>
    static int Hom(Dictionary<(int, int), (BigInteger Re, BigInteger Im)> a,
                   Dictionary<(int, int), (BigInteger Re, BigInteger Im)> b, int dim)
    {
        static (BigInteger Re, BigInteger Im) Get(Dictionary<(int, int), (BigInteger Re, BigInteger Im)> m, int r, int c) =>
            m.TryGetValue((r, c), out var v) ? v : (BigInteger.Zero, BigInteger.Zero);
        var nbr = Enumerable.Range(0, dim).Select(_ => new List<int>()).ToArray();
        foreach (var (r, c) in a.Keys.Concat(b.Keys).Distinct())
            if (r != c) { nbr[r].Add(c); nbr[c].Add(r); }
        var sec = new (BigInteger Re, BigInteger Im, BigInteger Den)?[dim];
        int good = 0;
        for (int s0 = 0; s0 < dim; s0++)
        {
            if (sec[s0] is not null) continue;
            bool ok = true;
            sec[s0] = (1, 0, 1);
            var stack = new Stack<int>(); stack.Push(s0);
            while (stack.Count > 0)
            {
                int x = stack.Pop();
                if (Get(a, x, x) != Get(b, x, x)) ok = false;
                foreach (int y in nbr[x])
                {
                    var p = Get(a, x, y); var q = Get(b, x, y);
                    BigInteger n2 = q.Re * q.Re + q.Im * q.Im;
                    if (p.Re * p.Re + p.Im * p.Im != n2 || n2.IsZero) ok = false;
                    // g_y = g_x · p / q = g_x · p · conj(q) / |q|^2
                    var (dr, di, dd) = sec[x]!.Value;
                    BigInteger nr = p.Re * q.Re + p.Im * q.Im, ni = p.Im * q.Re - p.Re * q.Im;
                    (BigInteger, BigInteger, BigInteger) v = n2.IsZero ? (0, 0, 1) : (dr * nr - di * ni, dr * ni + di * nr, dd * n2);
                    var gv = BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(v.Item1, v.Item2), v.Item3);
                    if (!gv.IsZero && !gv.IsOne) v = (v.Item1 / gv, v.Item2 / gv, v.Item3 / gv);
                    if (sec[y] is null) { sec[y] = v; stack.Push(y); }
                    else
                    {
                        var (yr, yi, yd) = sec[y]!.Value;
                        if (yr * v.Item3 != v.Item1 * yd || yi * v.Item3 != v.Item2 * yd) ok = false;
                    }
                }
            }
            if (ok) good++;
        }
        return good;
    }

    // ---- undephased sites with invertible edge blocks: the local system ----

    /// <summary>The reading of Theorem 6 of docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md. Every
    /// dephased site carries exactly one single-site jump, the undephased sites F are free (any letters).
    /// Turned to Z on the dephased sites, H = Σ |x⟩⟨y| ⊗ H_xy with blocks on (C²)^⊗F, and H̄_xy = H_{x̄ȳ}
    /// (the complement on the dephased bits). When the off-diagonal blocks of H and of H̄ are nonzero on the
    /// same pairs and each component has a spanning tree whose blocks of H and of H̄ are invertible (a singular
    /// chord does no harm), both ends are read at one base point x₀ per component: transport along a spanning tree, T_a = H_ab·T_b from the vertex b it was reached from
    /// (T̄ likewise from H̄), and the generators g_ab = T_a⁻¹·H_ab·T_b over every ordered pair with
    /// H_ab ≠ 0 and every vertex (ḡ likewise), the tree pairs left out since there g_ab = 1 exactly; near = Σ dim{m : g·m = m·g for every g},
    /// far = Σ dim{d : ḡ·d = d·g for every g}. Null when a jump is not one letter on one site, a site
    /// carries two jumps, there is no undephased site, the two supports differ, or at both primes some
    /// component has no spanning tree of invertible blocks. The counts are nullities over GF(p) with i a square root of −1, each end the
    /// smaller over the primes at which every block is invertible: upper bounds, as the end count's are. At
    /// most 3 undephased sites and N ≤ 8.</summary>
    public (int Near, int Far, int Components)? LocalSystem() => LocalSystemAt(null)?.Counts;

    /// <summary>For each component, do the generator tuples g and ḡ give equal traces on every word of
    /// length 1 .. maxLength? Theorem 6: over every word, exactly the palindrome; with one undephased site,
    /// words up to length 3 suffice. Null where <see cref="LocalSystem"/> is. Read at every usable prime
    /// and true only if equal at all of them.</summary>
    public bool? LocalSystemTracesAgree(int maxLength)
    {
        if (maxLength < 1) throw new ArgumentOutOfRangeException(nameof(maxLength), maxLength, "words have length 1 or more");
        if (N > 6) throw new InvalidOperationException("the words number K^L in K generators; N <= 6");
        bool any = false;
        foreach (long p in ModP.Primes)
        {
            var r = LocalSystemAt(p);
            if (r is null) continue;
            any = true;
            int n = r.Value.Dim;
            foreach (var (g, gb) in r.Value.Gens)
            {
                var stack = new Stack<(long[,] A, long[,] B, int Len)>();
                stack.Push((Identity(n), Identity(n), 0));
                while (stack.Count > 0)
                {
                    var (a, b, len) = stack.Pop();
                    if (len >= maxLength) continue;
                    for (int k = 0; k < g.Count; k++)
                    {
                        var a2 = MatMul(a, g[k], p); var b2 = MatMul(b, gb[k], p);
                        long ta = 0, tb = 0;
                        for (int i = 0; i < n; i++) { ta = ModP.AddMod(ta, a2[i, i], p); tb = ModP.AddMod(tb, b2[i, i], p); }
                        if (ta != tb) return false;
                        stack.Push((a2, b2, len + 1));
                    }
                }
            }
        }
        return any ? true : null;
    }

    ((int Near, int Far, int Components) Counts, int Dim, List<(List<long[,]> G, List<long[,]> GBar)> Gens)? LocalSystemAt(long? only)
    {
        if (N > 8) throw new InvalidOperationException("the blocks are read on 2^N amplitudes; N <= 8");
        var axis = new char[N];
        foreach (var a in jumpStrings)
        {
            var sites = Enumerable.Range(0, N).Where(l => Touches(a, l)).ToList();
            if (sites.Count != 1 || axis[sites[0]] != '\0') return null;
            axis[sites[0]] = a.Letter(sites[0]);
        }
        var free = Enumerable.Range(0, N).Where(l => axis[l] == '\0').ToList();
        var deph = Enumerable.Range(0, N).Where(l => axis[l] != '\0').ToList();
        if (free.Count == 0 || free.Count > 3) return null;
        int m = deph.Count, f = free.Count, n = 1 << f, verts = 1 << m, all = verts - 1;

        int? bestNear = null, bestFar = null;
        int compsOut = 0;
        List<(List<long[,]>, List<long[,]>)>? gensOut = null;
        foreach (long p in only is { } q ? new[] { q } : ModP.Primes)
        {
            long iu = ModP.SqrtMinusOne(p);
            var blocks = new Dictionary<(int, int), long[,]>();
            foreach (var (t, c) in terms)
            {
                // the dephased part, turned: flip mask, phase and sign on each column y
                int xs = 0, zs = 0, ny = 0, sign = 1;
                for (int j = 0; j < m; j++)
                {
                    char ch = t.Letter(deph[j]);
                    if (ch == 'I') continue;
                    var (nl, sg) = TurnToZ(ch, axis[deph[j]]);
                    sign *= sg;
                    if (nl is 'X' or 'Y') xs |= 1 << j;
                    if (nl is 'Y' or 'Z') zs |= 1 << j;
                    if (nl == 'Y') ny++;
                }
                var pf = Identity(1);
                foreach (int u in free) pf = Kron(pf, Letter(t.Letter(u), iu, p), p);
                for (int y = 0; y < verts; y++)
                {
                    int k = (ny + 2 * System.Numerics.BitOperations.PopCount((uint)(zs & y))) & 3;
                    long s = ModP.MulMod(ModP.Mod(sign * c, p), ModP.ModPow(iu, k, p), p);
                    int x = y ^ xs;
                    var blk = blocks.TryGetValue((x, y), out var o) ? o : new long[n, n];
                    for (int r = 0; r < n; r++)
                        for (int cc = 0; cc < n; cc++)
                            blk[r, cc] = ModP.AddMod(blk[r, cc], ModP.MulMod(s, pf[r, cc], p), p);
                    blocks[(x, y)] = blk;
                }
            }
            foreach (var key in blocks.Keys.Where(k => IsZero(blocks[k])).ToList()) blocks.Remove(key);
            var bar = blocks.ToDictionary(kv => (kv.Key.Item1 ^ all, kv.Key.Item2 ^ all), kv => kv.Value);
            var edges = blocks.Keys.Where(k => k.Item1 != k.Item2).ToHashSet();
            if (!edges.SetEquals(bar.Keys.Where(k => k.Item1 != k.Item2))) continue;   // a block may vanish mod p only
            // the tree runs only through pairs whose blocks of H and of H̄ are both invertible
            var inv = new Dictionary<(int, int), long[,]>();
            var invBar = new Dictionary<(int, int), long[,]>();
            foreach (var e in edges)
            {
                var a = Inverse(blocks[e], p); var b = Inverse(bar[e], p);
                if (a is not null && b is not null) { inv[e] = a; invBar[e] = b; }
            }
            bool singular = false;
            long[,] Get(Dictionary<(int, int), long[,]> d, int x, int y) => d.TryGetValue((x, y), out var v) ? v : new long[n, n];

            var seen = new bool[verts];
            int near = 0, far = 0, comps = 0;
            var gens = new List<(List<long[,]>, List<long[,]>)>();
            for (int x0 = 0; x0 < verts; x0++)
            {
                if (seen[x0]) continue;
                comps++;
                var T = new Dictionary<int, long[,]> { [x0] = Identity(n) };
                var Tb = new Dictionary<int, long[,]> { [x0] = Identity(n) };
                var Ti = new Dictionary<int, long[,]> { [x0] = Identity(n) };
                var Tbi = new Dictionary<int, long[,]> { [x0] = Identity(n) };
                var comp = new List<int> { x0 };
                var tree = new HashSet<(int, int)>();
                seen[x0] = true;
                var queue = new Queue<int>(); queue.Enqueue(x0);
                while (queue.Count > 0)
                {
                    int x = queue.Dequeue();
                    foreach (var (a, b) in edges)
                    {
                        if (b != x || seen[a] || !inv.ContainsKey((a, b))) continue;   // H_ab maps V_b = V_x to V_a
                        T[a] = MatMul(blocks[(a, b)], T[b], p); Tb[a] = MatMul(bar[(a, b)], Tb[b], p);
                        Ti[a] = MatMul(Ti[b], inv[(a, b)], p); Tbi[a] = MatMul(Tbi[b], invBar[(a, b)], p);
                        seen[a] = true; comp.Add(a); queue.Enqueue(a); tree.Add((a, b));
                    }
                }
                var cset = comp.ToHashSet();
                // the whole component, through every pair: the invertible tree must span it
                var whole = new HashSet<int> { x0 };
                var wq = new Stack<int>(); wq.Push(x0);
                while (wq.Count > 0)
                {
                    int x = wq.Pop();
                    foreach (var (a, b) in edges)
                        if (b == x && whole.Add(a)) wq.Push(a);
                }
                if (!whole.SetEquals(cset)) { singular = true; break; }
                var g = new List<long[,]>(); var gb = new List<long[,]>();
                foreach (int x in comp)
                {
                    g.Add(MatMul(Ti[x], MatMul(Get(blocks, x, x), T[x], p), p));
                    gb.Add(MatMul(Tbi[x], MatMul(Get(bar, x, x), Tb[x], p), p));
                }
                foreach (var (a, b) in edges.Where(e => cset.Contains(e.Item1) && !tree.Contains(e)))
                {
                    g.Add(MatMul(Ti[a], MatMul(blocks[(a, b)], T[b], p), p));
                    gb.Add(MatMul(Tbi[a], MatMul(bar[(a, b)], Tb[b], p), p));
                }
                near += n * n - IntertwinerRank(g, g, n, p);
                far += n * n - IntertwinerRank(g, gb, n, p);
                gens.Add((g, gb));
            }
            if (singular) continue;
            // each end is an upper bound on its own, so each takes its smaller value over the primes
            bestNear = bestNear is { } bn ? Math.Min(bn, near) : near;
            bestFar = bestFar is { } bf ? Math.Min(bf, far) : far;
            compsOut = comps; gensOut = gens;
        }
        return bestNear is { } nn && bestFar is { } ff ? ((nn, ff, compsOut), n, gensOut!) : null;
    }

    /// <summary>Rank of the linear map d ↦ (gb_k·d − d·g_k)_k on n×n matrices, over GF(p).</summary>
    static int IntertwinerRank(List<long[,]> g, List<long[,]> gb, int n, long p)
    {
        var rows = new List<long[]>();
        for (int k = 0; k < g.Count; k++)
            for (int r = 0; r < n; r++)
                for (int c = 0; c < n; c++)
                {
                    // entry (r, c) of gb·d − d·g as a linear form in the n² unknowns d[i, j] (index i*n + j)
                    var row = new long[n * n];
                    for (int j = 0; j < n; j++) row[j * n + c] = ModP.AddMod(row[j * n + c], gb[k][r, j], p);
                    for (int i = 0; i < n; i++) row[r * n + i] = ModP.Mod(row[r * n + i] - g[k][i, c], p);
                    rows.Add(row);
                }
        return ModP.Rank(rows, p);
    }

    static long[,] Identity(int n)
    {
        var a = new long[n, n];
        for (int i = 0; i < n; i++) a[i, i] = 1;
        return a;
    }

    static bool IsZero(long[,] a)
    {
        foreach (long v in a) if (v != 0) return false;
        return true;
    }

    static long[,] Letter(char ch, long iu, long p) => ch switch
    {
        'I' => new long[,] { { 1, 0 }, { 0, 1 } },
        'X' => new long[,] { { 0, 1 }, { 1, 0 } },
        'Y' => new long[,] { { 0, p - iu }, { iu, 0 } },
        'Z' => new long[,] { { 1, 0 }, { 0, p - 1 } },
        _ => throw new ArgumentException($"no letter {ch}"),
    };

    static long[,] Kron(long[,] a, long[,] b, long p)
    {
        int ra = a.GetLength(0), rb = b.GetLength(0);
        var o = new long[ra * rb, ra * rb];
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ra; j++)
                for (int k = 0; k < rb; k++)
                    for (int l = 0; l < rb; l++)
                        o[i * rb + k, j * rb + l] = ModP.MulMod(a[i, j], b[k, l], p);
        return o;
    }

    static long[,] MatMul(long[,] a, long[,] b, long p)
    {
        int n = a.GetLength(0);
        var o = new long[n, n];
        for (int i = 0; i < n; i++)
            for (int k = 0; k < n; k++)
            {
                if (a[i, k] == 0) continue;
                for (int j = 0; j < n; j++) o[i, j] = ModP.AddMod(o[i, j], ModP.MulMod(a[i, k], b[k, j], p), p);
            }
        return o;
    }

    static long[,]? Inverse(long[,] a, long p)
    {
        int n = a.GetLength(0);
        var mt = new long[n, 2 * n];
        for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) mt[i, j] = a[i, j]; mt[i, n + i] = 1; }
        for (int c = 0; c < n; c++)
        {
            int piv = -1;
            for (int r = c; r < n; r++) if (mt[r, c] != 0) { piv = r; break; }
            if (piv < 0) return null;
            for (int j = 0; j < 2 * n; j++) (mt[c, j], mt[piv, j]) = (mt[piv, j], mt[c, j]);
            long iv = ModP.ModInverse(mt[c, c], p);
            for (int j = 0; j < 2 * n; j++) mt[c, j] = ModP.MulMod(mt[c, j], iv, p);
            for (int r = 0; r < n; r++)
            {
                if (r == c || mt[r, c] == 0) continue;
                long fct = mt[r, c];
                for (int j = 0; j < 2 * n; j++) mt[r, j] = ModP.Mod(mt[r, j] - ModP.MulMod(fct, mt[c, j], p), p);
            }
        }
        var o = new long[n, n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) o[i, j] = mt[i, n + j];
        return o;
    }

    // ---- a conserved charge that mixes dephased and undephased bits: the charge sectors ----

    /// <summary>The reading of Theorem 7 of docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md. Every
    /// dephased site carries exactly one single-site jump, turned to Z; the undephased sites are left in their own
    /// Z basis. Given weights w_l, the charge is Q(b) = Σ_l w_l·(−1)^(b_l) on the computational basis of all N
    /// sites in that frame. When every nonzero entry of H joins two basis states of equal charge (checked exactly,
    /// over the Gaussian integers), H is a sum of charge sectors ρ_q: at the bitstring x of the dephased sites,
    /// ρ_q's space is spanned by the basis states with that x and charge q, and the complement image ρ̄_q's by those
    /// with x̄ and charge q, with blocks read off H. Then
    ///
    ///     near = Σ_{q,q'} dim Hom(ρ_q', ρ_q),   far = Σ_{q,q'} dim Hom(ρ_q', ρ̄_q),
    ///
    /// each Hom the intertwiners f_x with β_xy·f_y = f_x·α_xy on every pair, over GF(p) with i a square root of
    /// −1, each end the smaller over the primes (upper bounds, as the end count's are). Cross is the part of both
    /// ends from q ≠ q' and NearCross the near end's alone, each its own minimum over the primes. Null when there is no jump, a jump is not one letter on one site,
    /// a site carries two jumps, there is no undephased site, every weight is zero (the charge is constant and
    /// splits nothing), or H does not conserve the charge. N ≤ 8, and a sector pair with more than
    /// <see cref="MaxSectorUnknowns"/> unknowns is refused.</summary>
    public const int MaxSectorUnknowns = 4096;

    public (int Near, int Far, int Sectors, int Cross, int NearCross)? ChargeSectors(IReadOnlyList<long> weights)
    {
        if (N > 8) throw new InvalidOperationException("the sectors are read on 2^N basis states; N <= 8");
        if (weights.Count != N) throw new ArgumentException($"one weight per site; N = {N}", nameof(weights));
        if (weights.All(w => w == 0)) return null;
        var axis = new char[N];
        foreach (var a in jumpStrings)
        {
            var sites = Enumerable.Range(0, N).Where(l => Touches(a, l)).ToList();
            if (sites.Count != 1 || axis[sites[0]] != '\0') return null;
            axis[sites[0]] = a.Letter(sites[0]);
        }
        var deph = Enumerable.Range(0, N).Where(l => axis[l] != '\0').ToList();
        var free = Enumerable.Range(0, N).Where(l => axis[l] == '\0').ToList();
        if (free.Count == 0 || deph.Count == 0) return null;
        int d = 1 << N, dephMask = deph.Aggregate(0, (m, l) => m | (1 << l));

        // H in the frame, exactly: (row, col) -> Gaussian integer
        var h = new Dictionary<(int, int), (BigInteger Re, BigInteger Im)>();
        foreach (var (t, c) in terms)
        {
            var letters = new char[N];
            int sign = 1;
            for (int l = 0; l < N; l++)
            {
                char ch = t.Letter(l);
                if (ch == 'I' || axis[l] == '\0') { letters[l] = ch; continue; }
                var (nl, sg) = TurnToZ(ch, axis[l]);
                letters[l] = nl; sign *= sg;
            }
            var q = PauliString.Parse(new string(letters));
            int ny = System.Numerics.BitOperations.PopCount(q.X & q.Z);
            for (int col = 0; col < d; col++)
            {
                int row = col ^ (int)q.X;
                int k = (ny + 2 * System.Numerics.BitOperations.PopCount((ulong)col & q.Z)) & 3;
                BigInteger v = sign * (BigInteger)c;
                var add = k switch { 0 => (v, BigInteger.Zero), 1 => (BigInteger.Zero, v), 2 => (-v, BigInteger.Zero), _ => (BigInteger.Zero, -v) };
                var old = h.TryGetValue((row, col), out var o) ? o : (BigInteger.Zero, BigInteger.Zero);
                h[(row, col)] = (old.Item1 + add.Item1, old.Item2 + add.Item2);
            }
        }
        foreach (var key in h.Keys.Where(k => h[k].Re.IsZero && h[k].Im.IsZero).ToList()) h.Remove(key);
        long Charge(int b)
        {
            long s = 0;
            for (int l = 0; l < N; l++) s += ((b >> l) & 1) == 0 ? weights[l] : -weights[l];
            return s;
        }
        if (h.Keys.Any(k => Charge(k.Item1) != Charge(k.Item2))) return null;

        // the basis states of each sector at each dephased bitstring x (x read as the dephased bits of b)
        var charges = Enumerable.Range(0, d).Select(Charge).Distinct().OrderBy(v => v).ToList();
        var verts = Enumerable.Range(0, d).Select(b => b & dephMask).Distinct().OrderBy(v => v).ToList();
        var stateCache = new Dictionary<(int, long), List<int>>();
        List<int> States(int x, long q)
        {
            if (!stateCache.TryGetValue((x, q), out var s))
                stateCache[(x, q)] = s = Enumerable.Range(0, d).Where(b => (b & dephMask) == x && Charge(b) == q).ToList();
            return s;
        }
        // the pairs of dephased bitstrings that H joins (a block can be nonzero only there), the diagonal included
        var joined = h.Keys.Select(k => (k.Item1 & dephMask, k.Item2 & dephMask)).Concat(verts.Select(x => (x, x))).ToHashSet();

        int? bestNear = null, bestFar = null, bestCross = null, bestNearCross = null;
        foreach (long p in ModP.Primes)
        {
            long iu = ModP.SqrtMinusOne(p);
            long Entry(int r, int c) => h.TryGetValue((r, c), out var e)
                ? ModP.AddMod(ModP.Mod((long)(e.Re % p), p), ModP.MulMod(ModP.Mod((long)(e.Im % p), p), iu, p), p) : 0;
            // Hom(alpha, beta): alpha at x has basis aB[x], beta at x has basis bB[x]; unknown f_x maps alpha_x to beta_x
            int Hom(Func<int, List<int>> aB, Func<int, List<int>> bB)
            {
                var offset = new Dictionary<int, int>(); int unknowns = 0;
                foreach (int x in verts) { offset[x] = unknowns; unknowns += bB(x).Count * aB(x).Count; }
                if (unknowns == 0) return 0;
                if (unknowns > MaxSectorUnknowns)
                    throw new InvalidOperationException($"a sector pair has {unknowns} unknowns, past {MaxSectorUnknowns}");
                var rows = new List<long[]>();
                foreach (int x in verts)
                    foreach (int y in verts)
                    {
                        // beta_xy is a block of H at (x̄, ȳ), alpha_xy at (x, y); with neither pair joined both vanish
                        if (!joined.Contains((x, y)) && !joined.Contains((x ^ dephMask, y ^ dephMask))) continue;
                        var ax = aB(x); var ay = aB(y); var bx = bB(x); var by = bB(y);
                        // beta_xy f_y - f_x alpha_xy = 0, entry (i, j): i over bx, j over ay
                        for (int i = 0; i < bx.Count; i++)
                            for (int j = 0; j < ay.Count; j++)
                            {
                                var row = new long[unknowns];
                                bool any = false;
                                for (int k = 0; k < by.Count; k++)
                                {
                                    long v = Entry(bx[i], by[k]);
                                    if (v == 0) continue;
                                    int idx = offset[y] + k * ay.Count + j;
                                    row[idx] = ModP.AddMod(row[idx], v, p); any = true;
                                }
                                for (int k = 0; k < ax.Count; k++)
                                {
                                    long v = Entry(ax[k], ay[j]);
                                    if (v == 0) continue;
                                    int idx = offset[x] + i * ax.Count + k;
                                    row[idx] = ModP.Mod(row[idx] - v, p); any = true;
                                }
                                if (any) rows.Add(row);
                            }
                    }
                return unknowns - (rows.Count == 0 ? 0 : ModP.Rank(rows, p));
            }
            int near = 0, far = 0, cross = 0, nearCross = 0;
            foreach (long q in charges)
                foreach (long q2 in charges)
                {
                    int hn = Hom(x => States(x, q2), x => States(x, q));
                    int hf = Hom(x => States(x, q2), x => States(x ^ dephMask, q));
                    near += hn; far += hf;
                    if (q != q2) { cross += hn + hf; nearCross += hn; }
                }
            bestNear = bestNear is { } bn ? Math.Min(bn, near) : near;
            bestFar = bestFar is { } bf ? Math.Min(bf, far) : far;
            bestCross = bestCross is { } bc ? Math.Min(bc, cross) : cross;
            bestNearCross = bestNearCross is { } bx ? Math.Min(bx, nearCross) : nearCross;
        }
        return (bestNear!.Value, bestFar!.Value, charges.Count, bestCross!.Value, bestNearCross!.Value);
    }

    // ---- the far element a Clifford symmetry is ----

    /// <summary>A Clifford symmetry of (H, jumps), read as what it does to the terms: term i of H goes to
    /// Sign[i] times term Image[i] (the index into the row's terms, in the order they were given), and
    /// every jump to minus itself.</summary>
    public sealed record CliffordMap(int[] Image, int[] Sign)
    {
        /// <summary>Every term fixed: then the Clifford acts on the terms and jumps as a Pauli string
        /// does, and the row has a colouring.</summary>
        public bool FixesEveryTerm => Image.Select((j, i) => j == i).All(x => x) && Sign.All(t => t == 1);
    }

    /// <summary>The node budget of the Clifford search; past it the search reports itself unfinished.</summary>
    public const long MaxCliffordNodes = 2_000_000;

    /// <summary>A Clifford unitary U with U·H·U† = H and U·A·U† = −A for every jump A, found by what it does
    /// to the terms, or null when none exists (Exhausted true) or the budget ran out (Exhausted false).
    ///
    /// Such a U lies in F158's far space: [H, U] = 0 and A·U·A = −U, and it is invertible, so it carries
    /// the palindrome. Conversely every Clifford element of the far space is of this kind: conjugation by
    /// a Clifford sends each string to plus or minus a string, distinct strings to distinct ones, so it
    /// fixes H exactly when it permutes H's terms, each onto a term whose coefficient it matches with its
    /// sign. The search assigns every term an image among the terms of equal magnitude and every jump the
    /// image minus itself, and keeps an assignment only while it is a partial Clifford map: commutation
    /// between every two assigned sources equals commutation between their images, and every product
    /// relation among the sources, phase included, holds among the images (a GF(2) elimination on the
    /// sources carrying the images along, each step one exact string product with its power of i). A
    /// complete assignment that passes both is an isometry of the subspace the sources span (injective
    /// although only the source relations are checked: the images are the sources themselves in another
    /// order, terms permuted bijectively and jumps fixed, so they span the same space, and a surjection
    /// onto a space of the same finite dimension is a bijection), which extends to the whole symplectic
    /// space by Witt's theorem (valid for alternating forms in characteristic 2 and degenerate subspaces), and the signs, being consistent on the
    /// subgroup, extend with it; so it is realised by a Clifford. The colourings are the assignments
    /// fixing every term, and the symmetries of Symmetries() the ones a site permutation and a rotation
    /// induce. The unitary itself is not built here; where the far end is one-dimensional the lifted far
    /// element is it, up to scale.</summary>
    public (CliffordMap? Map, bool Exhausted) CliffordSymmetry()
    {
        int t = terms.Length;
        var image = new int[t];
        var sign = new int[t];
        var used = new bool[t];
        // the assigned sources and their images, each an operator i^phase · string
        var src = new List<(PauliString S, int Ph)>();
        var img = new List<(PauliString S, int Ph)>();
        // the elimination basis: reduced source, its image, pivot = highest bit of the source's key (-1 for a relation)
        var basis = new List<(PauliString S, int Ph, PauliString IS, int IPh, int Pivot)>();
        long nodes = 0;

        static ulong Key(PauliString p) => (p.X << 32) | p.Z;
        static int High(ulong k) => 63 - System.Numerics.BitOperations.LeadingZeroCount(k);
        static (PauliString S, int Ph) Times((PauliString S, int Ph) a, (PauliString S, int Ph) b)
        {
            var (prod, k) = PauliString.Multiply(a.S, b.S);
            return (prod, (a.Ph + b.Ph + k) & 3);
        }

        // add one assignment source -> target if it keeps the map a partial Clifford map
        bool Push((PauliString S, int Ph) a, (PauliString S, int Ph) b)
        {
            for (int k = 0; k < src.Count; k++)
                if (PauliString.Commute(a.S, src[k].S) != PauliString.Commute(b.S, img[k].S)) return false;
            var r = a;
            var ri = b;
            while (Key(r.S) != 0)
            {
                int hb = High(Key(r.S));
                int e = basis.FindIndex(x => x.Pivot == hb);
                if (e < 0) break;
                r = Times(r, (basis[e].S, basis[e].Ph));
                ri = Times(ri, (basis[e].IS, basis[e].IPh));
            }
            if (Key(r.S) == 0 && (!ri.S.IsIdentity || ri.Ph != r.Ph)) return false;   // a relation the images break
            src.Add(a); img.Add(b);
            basis.Add((r.S, r.Ph, ri.S, ri.Ph, Key(r.S) == 0 ? -1 : High(Key(r.S))));
            return true;
        }
        void Pop() { src.RemoveAt(src.Count - 1); img.RemoveAt(img.Count - 1); basis.RemoveAt(basis.Count - 1); }

        foreach (var a in jumpStrings)
            if (!Push((a, 0), (a, 2))) return (null, true);          // −A = i^2 · A

        bool exhausted = true;
        bool Assign(int i)
        {
            if (i == t) return true;
            for (int j = 0; j < t; j++)
            {
                if (used[j] || Math.Abs(terms[j].C) != Math.Abs(terms[i].C)) continue;
                if (++nodes > MaxCliffordNodes) { exhausted = false; return false; }
                int sg = terms[j].C == terms[i].C ? 1 : -1;
                if (!Push((terms[i].S, 0), (terms[j].S, sg == 1 ? 0 : 2))) continue;
                used[j] = true; image[i] = j; sign[i] = sg;
                if (Assign(i + 1)) return true;
                used[j] = false;
                Pop();
                if (!exhausted) return false;
            }
            return false;
        }
        return Assign(0) ? (new CliffordMap(image, sign), true) : (null, exhausted);
    }

    // ---- the anticommuting-sum grammar ----

    /// <summary>The largest lit span the grammar's clique search is run on.</summary>
    public const int MaxGrammarStrings = 256;

    /// <summary>An element of the far space built by the grammar of experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md
    /// ("What a sum is"), ported from simulations/anticommuting_sum_census.py, with its kind:
    ///   "sum"          the lifted kernel of the commutator with H on a maximal set of pairwise
    ///                  anticommuting lit strings (such a combination squares to the sum of its squared
    ///                  coefficients times 1);
    ///   "product"      H splits into components on disjoint sites, and the element is the tensor
    ///                  product of one element per component;
    ///   "conditioned"  an undephased site u where every term of H carries I or one letter P: P_u
    ///                  commutes with H, each sector P_u = s (s = ±1) is a row on the other sites with
    ///                  the letter replaced by s, and the element is the sum over s of (1 + s·P_u)/2
    ///                  times an element of that sector, recursively.
    /// The kinds are tried in that order (product, sum, conditioned), as the census tries them. The
    /// element is checked, not trusted: every string lit and [H, G] = 0, both exactly, and a failure of
    /// either throws, since it would be an error of the construction. G is invertible by construction
    /// (a sum squares to a positive multiple of 1, and products and sector sums of invertible elements
    /// are invertible), and that is checked as well, independently of the construction: by G·G where that is a nonzero multiple of 1 (CheckElement), and otherwise by its matrix of
    /// full rank modulo a prime p = 1 mod 4 with i sent to a square root of −1, which forces det G ≠ 0
    /// (Invertible, N ≤ 10). Where neither holds the element is not returned: a rank lost at both of
    /// ModP's primes says that they divide det G, not that the construction failed. Null when the grammar builds nothing, or the
    /// first element it builds is not certified, the later stages then not asked; on a broken row it can find nothing, since an invertible element of the far space is a
    /// palindrome. The sum stage is skipped on a lit span past MaxGrammarStrings, an element past
    /// MaxCoefficient is not kept, a sector whose merged coefficients pass it is not read, and the clique
    /// search stops at MaxGrammarNodes, summed over the components and sectors (GrammarUnfinished). The
    /// verdict reads the element (PalindromeByGrammar) with the lift on and at N ≤ 10, where every reading
    /// before it leaves the row to the ranks.</summary>
    public (string Kind, IReadOnlyList<(string Letters, long Coefficient)> Element)? GrammarElement()
        => GrammarElement(new GrammarBudget());

    /// <summary>The most nodes of the grammar's clique search, one Bron–Kerbosch call each, spent on one row, summed over
    /// its components and its sectors. A sum stage that finds no clique with a kernel walks every maximal clique of the
    /// lit span, seven and a half million nodes on the 256 lit strings of the tests' five-site Heisenberg row, and the
    /// sectors repeat that site by site, more with each sector level; past the budget the grammar
    /// stops and returns nothing (GrammarUnfinished), and the verdict goes on to the ranks. On a broken row no clique
    /// can have a kernel, an invertible far element being a palindrome, so there the walk runs to its end or to the
    /// budget before the ranks read the row. The size lets the conditioned rows the colouring page reads at five
    /// sites finish (ZZ bonds at weight 100, fields 30, 22, 41, 17, 13, two sites undephased: 128 lit strings, whose
    /// sum stage walks every maximal clique before the sectors are asked), and stops the walk over those 256. On a
    /// span whose walk passes the budget the sectors are never asked, so an element of
    /// the conditioned kind is not reached there. The budget counts the walk's nodes only: building the sectors'
    /// spans and Invertible's dense ranks come on top of it.</summary>
    public const long MaxGrammarNodes = 2_000_000;

    sealed class GrammarBudget { public long Left = MaxGrammarNodes; }

    /// <summary>True where GrammarElement returned nothing because its clique search spent MaxGrammarNodes before it
    /// found an element (a node runs only while the budget holds one for it): a silence of the budget, not of the
    /// grammar.</summary>
    public bool GrammarUnfinished { get { GrammarElement(); return grammarUnfinished; } }
    bool grammarUnfinished;

    (string Kind, IReadOnlyList<(string Letters, long Coefficient)> Element)? GrammarElement(GrammarBudget budget)
    {
        if (grammar.HasValue) return grammar.Value.Found;
        var found = Grammar(budget);
        if (budget.Left < 0)
        {
            grammarUnfinished = true;
            grammar = (null, true);
            return null;
        }
        if (found is { } f)
        {
            var check = CheckElement(f.Element);
            if (!(check.AllLit && check.CommutesWithH))
                throw new InvalidOperationException($"the grammar built a {f.Kind} that fails its check");
            // certified exactly where the square is a nonzero multiple of 1; otherwise by full rank at a prime, and
            // where the rank falls at both, or N passes Invertible's bound, nothing is certified and the grammar is
            // silent: a rank lost modulo p says that p divides the determinant, not that the construction failed
            if (check.SquareScalar.IsZero && (N > 10 || !Invertible(f.Element))) found = null;
        }
        grammar = (found, true);
        return found;
    }
    ((string Kind, IReadOnlyList<(string Letters, long Coefficient)> Element)? Found, bool Done)? grammar;

    (string Kind, IReadOnlyList<(string Letters, long Coefficient)> Element)? Grammar(GrammarBudget budget)
    {
        // components of H and the jumps on the sites (a site nothing touches is its own component; a jump
        // on several sites joins them, so that no jump is split between two components)
        var parent = Enumerable.Range(0, N).ToArray();
        int Find(int x) { while (parent[x] != x) x = parent[x]; return x; }
        foreach (var t in terms.Select(x => x.S).Concat(jumpStrings))
        {
            var sites = Enumerable.Range(0, N).Where(l => Touches(t, l)).ToList();
            foreach (int q in sites.Skip(1)) parent[Find(q)] = Find(sites[0]);
        }
        var comps = Enumerable.Range(0, N).GroupBy(Find).Select(g => g.ToArray()).ToList();
        if (comps.Count > 1)
        {
            var product = new Dictionary<PauliString, BigInteger> { [PauliString.Identity] = 1 };
            foreach (var c in comps)
            {
                // a component no jump touches contributes the identity (every string is lit there)
                var sub = SubRow(c);
                IReadOnlyList<(string Letters, long Coefficient)> partElement;
                if (sub is null) partElement = new[] { (new string('I', c.Length), 1L) };
                else if (sub.GrammarElement(budget) is { } part) partElement = part.Element;
                else return null;
                var next = new Dictionary<PauliString, BigInteger>();
                foreach (var (p0, c0) in product)
                    foreach (var (letters, c1) in partElement)
                    {
                        var q = Embed(PauliString.Parse(letters), c);
                        var key = new PauliString(p0.X | q.X, p0.Z | q.Z);
                        next[key] = (next.TryGetValue(key, out var o) ? o : 0) + c0 * c1;
                    }
                product = next;
            }
            return Integral("product", product);
        }

        // a maximal set of pairwise anticommuting lit strings whose kernel is not zero
        var litStrings = LitStrings();
        if (litStrings.Count <= MaxGrammarStrings && CliqueSum(litStrings, budget) is { } sum) return ("sum", sum);
        if (budget.Left < 0) return null;

        // a sector split over a letter an undephased site keeps
        for (int u = 0; u < N; u++)
        {
            if (jumpStrings.Any(a => Touches(a, u))) continue;
            foreach (char letter in "XYZ")
            {
                if (!terms.All(t => !Touches(t.S, u) || t.S.Letter(u) == letter)) continue;
                var parts = new List<IReadOnlyList<(string Letters, long Coefficient)>>();
                foreach (int s in new[] { 1, -1 })
                {
                    var sector = Sector(u, letter, s);
                    if (sector?.GrammarElement(budget) is not { } part) break;
                    parts.Add(part.Element);
                }
                if (budget.Left < 0) return null;
                if (parts.Count < 2) continue;
                // 2·G = sum_s (1 + s·P_u) ⊗ G_s
                var el = new Dictionary<PauliString, BigInteger>();
                var pu = PauliString.Parse(new string(Enumerable.Range(0, N).Select(l => l == u ? letter : 'I').ToArray()));
                for (int k = 0; k < 2; k++)
                {
                    int s = k == 0 ? 1 : -1;
                    foreach (var (letters, c) in parts[k])
                    {
                        var g = Insert(PauliString.Parse(letters), u);
                        el[g] = (el.TryGetValue(g, out var o1) ? o1 : 0) + c;
                        var gp = new PauliString(g.X | pu.X, g.Z | pu.Z);
                        el[gp] = (el.TryGetValue(gp, out var o2) ? o2 : 0) + s * c;
                    }
                }
                if (Integral("conditioned", el) is { } conditioned) return conditioned;
            }
        }
        return null;
    }

    static bool Touches(PauliString p, int site) => (((p.X | p.Z) >> site) & 1) != 0;

    // the kernel on the first maximal anticommuting clique (Bron–Kerbosch with pivot, in the span's
    // order) that has one, lifted and exactly checked
    IReadOnlyList<(string Letters, long Coefficient)>? CliqueSum(IReadOnlyList<PauliString> span, GrammarBudget budget)
    {
        int n = span.Count;
        var adj = new ulong[n][];
        int words = (n + 63) / 64;
        for (int i = 0; i < n; i++) adj[i] = new ulong[words];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i != j && !PauliString.Commute(span[i], span[j])) adj[i][j >> 6] |= 1UL << (j & 63);
        List<(string, long)>? result = null;
        var r = new List<int>();
        ulong[] Meet(ulong[] set, int v)
        {
            var o = new ulong[words];
            for (int w = 0; w < words; w++) o[w] = set[w] & adj[v][w];
            return o;
        }
        // one node, on its own copies of P and X
        void Bk(ulong[] p, ulong[] x)
        {
            // a node runs only while the budget holds one for it, so a spent budget never ran the node that would have
            // found the element
            if (result is not null || --budget.Left < 0) return;
            // pivot: the vertex of P ∪ X with the most neighbours in P, the first of them in the span's order
            int pivot = -1, best = -1;
            for (int w = 0; w < words; w++)
                for (ulong left = p[w] | x[w]; left != 0; left &= left - 1)
                {
                    int v = (w << 6) + BitOperations.TrailingZeroCount(left);
                    int deg = 0;
                    for (int k = 0; k < words; k++) deg += BitOperations.PopCount(adj[v][k] & p[k]);
                    if (deg > best) { best = deg; pivot = v; }
                }
            if (pivot < 0)          // P and X both empty: a maximal clique
            {
                var clique = r.Select(k => span[k]).ToList();
                var kernel = LiftKernelOf(clique, LiftPrimes.Length);
                if (kernel.Count > 0) result = kernel[0];
                return;
            }
            for (int w = 0; w < words; w++)
                for (ulong left = p[w] & ~adj[pivot][w]; left != 0; left &= left - 1)
                {
                    int v = (w << 6) + BitOperations.TrailingZeroCount(left);
                    r.Add(v);
                    Bk(Meet(p, v), Meet(x, v));
                    r.RemoveAt(r.Count - 1);
                    if (result is not null) return;
                    p[w] &= ~(1UL << v);
                    x[w] |= 1UL << v;
                }
        }
        var all = new ulong[words];
        for (int v = 0; v < n; v++) all[v >> 6] |= 1UL << (v & 63);
        Bk(all, new ulong[words]);
        return result;
    }

    // the row restricted to the sites of one component (sites renumbered in order), or null with no jump there
    EndCount? SubRow(int[] sites)
    {
        var index = new Dictionary<int, int>();
        for (int k = 0; k < sites.Length; k++) index[sites[k]] = k;
        string Restrict(PauliString p) => new(sites.Select(l => p.Letter(l)).ToArray());
        bool Inside(PauliString p) => Enumerable.Range(0, N).All(l => !Touches(p, l) || index.ContainsKey(l));
        var h = terms.Where(t => Inside(t.S)).Select(t => (Restrict(t.S), t.C)).ToList();
        var jumps = jumpStrings.Where(Inside).Select(Restrict).ToList();
        return jumps.Count == 0 ? null : new EndCount(world, sites.Length, h, jumps);
    }

    // the sector P_u = s: the site u removed, P_u replaced by s in every term, or null on a single site, or where a term
    // on u and one without it merge into a coefficient past MaxCoefficient (the sector is then not read, and the grammar
    // finds nothing there)
    EndCount? Sector(int u, char letter, int s)
    {
        if (N == 1) return null;
        var sites = Enumerable.Range(0, N).Where(l => l != u).ToArray();
        string Restrict(PauliString p) => new(sites.Select(l => p.Letter(l)).ToArray());
        var h = terms.Select(t => (Restrict(t.S), Touches(t.S, u) ? s * t.C : t.C))
                     .Where(t => t.Item1.Any(c => c != 'I')).ToList();
        var jumps = jumpStrings.Select(Restrict).ToList();
        var merged = new Dictionary<string, BigInteger>();
        foreach (var (letters, c) in h) merged[letters] = (merged.TryGetValue(letters, out var old) ? old : 0) + c;
        if (merged.Values.Any(c => BigInteger.Abs(c) > MaxCoefficient)) return null;
        return new EndCount(world, N - 1, h, jumps);
    }

    // a string on the component's sites placed back on the full row
    PauliString Embed(PauliString q, int[] sites)
    {
        ulong x = 0, z = 0;
        for (int k = 0; k < sites.Length; k++)
        {
            x |= ((q.X >> k) & 1) << sites[k];
            z |= ((q.Z >> k) & 1) << sites[k];
        }
        return new PauliString(x, z);
    }

    // a string on N - 1 sites with an identity inserted at site u
    static PauliString Insert(PauliString q, int u)
    {
        ulong low = (1UL << u) - 1;
        return new PauliString((q.X & low) | ((q.X & ~low) << 1), (q.Z & low) | ((q.Z & ~low) << 1));
    }

    // coprime integers, zeros dropped; null past MaxCoefficient or when nothing is left
    (string Kind, IReadOnlyList<(string Letters, long Coefficient)> Element)? Integral(string kind, Dictionary<PauliString, BigInteger> el)
    {
        var nz = el.Where(kv => !kv.Value.IsZero).ToList();
        if (nz.Count == 0) return null;
        BigInteger g = nz.Aggregate(BigInteger.Zero, (a, kv) => BigInteger.GreatestCommonDivisor(a, kv.Value));
        if (nz.Any(kv => BigInteger.Abs(kv.Value / g) > MaxCoefficient)) return null;
        return (kind, nz.Select(kv => (kv.Key.ToString(N), (long)(kv.Value / g))).ToList());
    }

    /// <summary>Is the combination sum c_P P invertible? Its 2^N × 2^N matrix over Z[i] is reduced modulo
    /// a prime p = 1 mod 4 with i sent to a square root of −1; full rank there means det ≠ 0 mod p, hence
    /// det ≠ 0. Exact, one-sided (a rank below full at one prime decides nothing, and the second prime is
    /// asked). N ≤ 10.</summary>
    public bool Invertible(IReadOnlyList<(string Letters, long Coefficient)> element)
    {
        if (N > 10) throw new InvalidOperationException("the matrix is dense; N <= 10");
        int d = 1 << N;
        foreach (long p in ModP.Primes)
        {
            long iu = ModP.SqrtMinusOne(p);
            var m = new long[d][];
            for (int r = 0; r < d; r++) m[r] = new long[d];
            foreach (var (letters, c) in element)
            {
                var q = PauliString.Parse(letters);
                // P|b> = i^(#Y) (-1)^(popcount(b & Z)) |b xor X>, Y = X·Z·i on each site
                int ny = System.Numerics.BitOperations.PopCount(q.X & q.Z);
                for (int col = 0; col < d; col++)
                {
                    int row = col ^ (int)q.X;
                    int k = ny + 2 * System.Numerics.BitOperations.PopCount((ulong)col & q.Z);
                    long ph = (k & 3) switch { 0 => 1, 1 => iu, 2 => p - 1, _ => p - iu };
                    m[row][col] = ModP.AddMod(m[row][col], ModP.MulMod(ModP.Mod(c, p), ph, p), p);
                }
            }
            if (ModP.Rank(m, p) == d) return true;
        }
        return false;
    }

    /// <summary>For a palindromic row, what explains it: "colouring" (a single lit string commuting with
    /// H), "symmetry" (the far element of a site symmetry, SymmetryElement), "clifford" (a Clifford
    /// element of the far space that neither of those is, CliffordSymmetry), the grammar's kind
    /// ("sum", "product" or "conditioned", GrammarElement) for an element outside the Clifford group,
    /// "unfinished" when the Clifford search ran out of its budget before either answer or when N > 10,
    /// and, where the grammar returns nothing, when it ran out of MaxGrammarNodes (GrammarUnfinished) or the
    /// lit span exceeds MaxGrammarStrings so the sum stage is skipped (so nothing past the site symmetry is
    /// claimed), or null when none of these holds: no element is then named, though a grammar element can exist
    /// that GrammarElement does not return (its summary says where). The
    /// kinds nest, each checked after the ones before it: a colouring is a Clifford element fixing
    /// every term, a site symmetry's element a Clifford one a site permutation and a rotation induce.
    /// N ≤ 8, the bound of Symmetries().</summary>
    public string? Explanation()
    {
        if (Colourings().Count > 0) return "colouring";
        if (SymmetryElement() is not null) return "symmetry";
        var (map, exhausted) = CliffordSymmetry();
        if (map is not null) return "clifford";
        if (!exhausted) return "unfinished";
        if (N > 10) return "unfinished";
        if (GrammarElement() is { } g) return g.Kind;
        return GrammarUnfinished || LitStrings().Count > MaxGrammarStrings ? "unfinished" : null;
    }

    static bool PairwiseAnticommuting(IReadOnlyList<(string Letters, long Coefficient)> element)
    {
        var p = element.Select(e => PauliString.Parse(e.Letters)).ToList();
        for (int i = 0; i < p.Count; i++)
            for (int j = 0; j < i; j++)
                if (PauliString.Commute(p[i], p[j])) return false;
        return true;
    }

    // ---- an element found elsewhere ----

    public sealed record ElementCheck(bool AllLit, bool CommutesWithH, BigInteger SquareScalar)
    {
        /// <summary>Lit, commuting with H and squaring to a nonzero multiple of the identity: an
        /// invertible element of W_, which by F158's Lemma 3 carries the palindrome.</summary>
        public bool Certifies => AllLit && CommutesWithH && !SquareScalar.IsZero;
    }

    /// <summary>Is the real combination sum c_P P lit, does it commute with H, and what multiple of
    /// the identity is its square (zero when the square is not a multiple of the identity)?</summary>
    public ElementCheck CheckElement(IReadOnlyList<(string Letters, long Coefficient)> element)
    {
        var e = Combine(element, N).ToList();
        if (e.Count == 0) throw new ArgumentException("the element is zero", nameof(element));
        bool allLit = e.All(x => jumpStrings.All(a => !PauliString.Commute(a, x.S)));
        bool commutes = CommutesWithH(e);
        var w = e.ToDictionary(x => x.S, x => ((BigInteger)x.C, BigInteger.Zero));
        var sq = Mul(w, w);
        BigInteger scalar = sq.Count == 1 && sq.TryGetValue(PauliString.Identity, out var s0) && s0.Im.IsZero ? s0.Re : 0;
        return new ElementCheck(allLit, commutes, scalar);
    }

    /// <summary>[H, sum c_P P] = 0, exactly.</summary>
    public bool CommutesWithH(IReadOnlyList<(string Letters, long Coefficient)> element)
        => CommutesWithH(Combine(element, N).ToList());

    bool CommutesWithH(List<(PauliString S, long C)> element)
    {
        var acc = new Dictionary<PauliString, BigInteger>();
        foreach (var (t, h) in terms)
            foreach (var (p, c) in element)
            {
                if (PauliString.Commute(t, p)) continue;
                var (prod, k) = PauliString.Multiply(t, p);
                BigInteger v = (BigInteger)h * c * (k == 1 ? 1 : -1);
                acc[prod] = (acc.TryGetValue(prod, out var old) ? old : 0) + v;
            }
        return acc.Values.All(v => v.IsZero);
    }

    // ---- the verdict ----

    public enum Reading
    {
        PalindromeByColour,   // exact: a colouring is an invertible element of W_
        BrokenByWord,         // exact: an odd word with a nonzero trace
        BrokenByCount,        // exact: the far end's upper bound is below the near end's lower bound
        PalindromeByRank,     // the two upper bounds agree (a rank reading, not a certificate)
        BrokenByRank,         // the far upper bound below the near one (a rank reading, not a certificate)
        PalindromeByElement,  // exact: a far kernel vector, lifted to the integers, certifies
        PalindromeByCount,    // exact: the far end's lower bound with the lifted kernel meets the near end's upper bound
        PalindromeByGrammar,  // exact: the grammar's element (GrammarElement), lit, commuting with H and invertible
        Undecided,            // the far upper bound above the near one, which Lemma 3 rules out for the true dimensions:
                              // every prime of the budget read the far end too large, and the ranks decide nothing
    }

    public static bool IsPalindrome(Reading r) =>
        r is Reading.PalindromeByColour or Reading.PalindromeByRank or Reading.PalindromeByElement or Reading.PalindromeByCount
            or Reading.PalindromeByGrammar;
    public static bool IsExact(Reading r) =>
        r is Reading.PalindromeByColour or Reading.BrokenByWord or Reading.BrokenByCount or Reading.PalindromeByElement
            or Reading.PalindromeByCount or Reading.PalindromeByGrammar;

    // ---- the kernels, lifted from GF(p) ----

    /// <summary>The largest span whose kernel is lifted.</summary>
    public const int MaxLiftColumns = 1024;

    readonly Dictionary<bool, List<List<(string Letters, long Coefficient)>>> lifted = new();

    /// <summary>The primes the upper bounds are read at (UpperCounts) and a lift may combine: ModP's two, then the
    /// primes just below the first, found by ModP.IsPrime. Each added prime widens the rational-reconstruction bound
    /// by about 2^15; a vector whose rationals exceed what all ten reach, or whose integers pass MaxCoefficient, stays
    /// unlifted and adds nothing to its end's lower bound.</summary>
    public static readonly long[] LiftPrimes = ModP.Primes.Concat(
        Enumerable.Range(0, 8).Aggregate((List: new List<long>(), Next: ModP.Primes[0] - 2), (acc, _) =>
        {
            long q = acc.Next;
            while (!ModP.IsPrime(q)) q -= 2;
            acc.List.Add(q);
            return (acc.List, q - 2);
        }).List).ToArray();

    /// <summary>Kernel vectors of the commutator on the dark (far = false) or lit (far = true) span,
    /// lifted from GF(p): the reduced-echelon basis at the first prime, one vector per free column; the
    /// same basis at further primes of LiftPrimes, combined by the Chinese remainder theorem, entry by
    /// entry lifted to the rationals by rational reconstruction and scaled to coprime integers, and KEPT
    /// only if those stay within MaxCoefficient and it commutes with H exactly. A prime of larger rank, or of
    /// equal rank and earlier pivot columns, becomes the anchor, the vectors kept so far dropped; any other prime whose pivot columns
    /// differ, of smaller rank or of equal rank and later pivots, is skipped (the prime skipped, or the
    /// anchor replaced, reduced badly). Primes are added only until every vector passes, since the bound the
    /// reconstruction needs grows with the vector's coefficients, not with the span. The kept vectors lie
    /// in the span and are independent (each carries its own free column), so their number is an exact
    /// LOWER bound on that end's count, whatever the primes did: a lift is a guess and the exact check
    /// decides it. Empty past MaxLiftColumns. primes limits how many of LiftPrimes the lift reads, in order
    /// (all by default, the reading the verdict takes; a smaller budget is read fresh, not cached).</summary>
    public IReadOnlyList<IReadOnlyList<(string Letters, long Coefficient)>> LiftedKernel(bool far, int primes = 0)
    {
        if (primes < 0 || primes > LiftPrimes.Length) throw new ArgumentOutOfRangeException(nameof(primes));
        int budget = primes == 0 ? LiftPrimes.Length : primes;
        bool full = budget == LiftPrimes.Length;
        if (full && lifted.TryGetValue(far, out var cached)) return cached;
        var span = far ? LitStrings() : DarkStrings();
        var kept = new List<List<(string, long)>>();
        if (full) lifted[far] = kept;
        kept.AddRange(LiftKernelOf(span, budget));
        return kept;
    }

    // the lifted kernel of the commutator with H on any span of strings, at a budget of LiftPrimes
    List<List<(string, long)>> LiftKernelOf(IReadOnlyList<PauliString> span, int budget)
    {
        var kept = new List<List<(string, long)>>();
        int s = span.Count;
        if (s == 0 || s > MaxLiftColumns) return kept;
        // per prime the reduced-echelon kernel basis: the pivot columns are the strings whose commutator with H is
        // independent of the ones before it, and each other string is a free column with its vector, the relation that
        // gives its commutator from those
        var table = Columns(span);

        // the anchor: the prime whose profile the others must share. A rank mod p never exceeds the
        // rational rank on any prefix of the columns, so a bad prime's pivots sit at or after the
        // rational ones, pivot by pivot, and the rational profile is the lexicographically smallest of
        // maximal rank: a later prime of larger rank, or of equal rank and a smaller profile, shows the
        // anchor's reduction was bad (it can keep the full rank and only move a pivot). The lift
        // then restarts on that prime, dropping what it kept (exact vectors, but on the bad profile's
        // free columns, whose independence from the new ones is not given)
        List<int> profile = null!;
        Dictionary<int, BigInteger[]> residues = null!;
        BigInteger modulus = 0;
        SortedSet<int> open = null!;
        void Anchor(long p, (List<int> Independent, Dictionary<int, long[]> Relations) e)
        {
            kept.Clear();
            profile = e.Independent;
            residues = e.Relations.ToDictionary(kv => kv.Key, kv => kv.Value.Select(x => (BigInteger)x).ToArray());
            modulus = p;
            open = new SortedSet<int>(e.Relations.Keys);
        }
        Anchor(LiftPrimes[0], table.Relations(LiftPrimes[0]));
        int next = 1;
        while (true)
        {
            foreach (int fc in open.ToList())
                if (TryLift(residues[fc], modulus) is { } vec) { kept.Add(vec); open.Remove(fc); }
            if (open.Count == 0 || next >= budget) break;
            long p = LiftPrimes[next++];
            var e = table.Relations(p);
            if (e.Independent.Count > profile.Count || (e.Independent.Count == profile.Count && Earlier(e.Independent, profile)))
            {
                Anchor(p, e);
                continue;
            }
            if (!e.Independent.SequenceEqual(profile)) continue;
            foreach (int fc in open)
                for (int j = 0; j < s; j++)
                    if (!residues[fc][j].IsZero || e.Relations[fc][j] != 0)      // zero at every prime so far stays zero
                        residues[fc][j] = ModP.Crt(residues[fc][j], modulus, e.Relations[fc][j], p);
            modulus *= p;
        }
        return kept;

        static bool Earlier(List<int> a, List<int> b)
        {
            for (int i = 0; i < a.Count; i++)
                if (a[i] != b[i]) return a[i] < b[i];
            return false;
        }

        List<(string, long)>? TryLift(BigInteger[] v, BigInteger mod)
        {
            // a residue zero is the fraction 0/1 and adds nothing below
            var at = Enumerable.Range(0, s).Where(j => !v[j].IsZero).ToArray();
            var fracs = new (BigInteger Num, BigInteger Den)[at.Length];
            var bound = ModP.ISqrt(mod / 2);
            for (int i = 0; i < at.Length; i++)
            {
                if (ModP.RationalReconstruct(v[at[i]], mod, bound) is not { } q) return null;
                fracs[i] = q;
            }
            BigInteger lcm = fracs.Aggregate(BigInteger.One, (a, f) => a / BigInteger.GreatestCommonDivisor(a, f.Den) * f.Den);
            var ints = fracs.Select(f => f.Num * (lcm / f.Den)).ToArray();
            BigInteger g = ints.Aggregate(BigInteger.Zero, (a, x) => BigInteger.GreatestCommonDivisor(a, x));
            if (ints.Any(x => BigInteger.Abs(x / g) > MaxCoefficient)) return null;
            var vec = new List<(string, long)>();
            for (int i = 0; i < at.Length; i++)
                if (!ints[i].IsZero) vec.Add((span[at[i]].ToString(N), (long)(ints[i] / g)));
            return CommutesWithH(vec) ? vec : null;
        }
    }

    /// <summary>The exact lower bounds with the lifted kernels counted in: at each end the larger of
    /// the single-string bound and the number of lifted vectors that passed the exact check, and at the near
    /// end at least 2 where a lifted far vector squares to an operator that is not a multiple of the identity
    /// (NearWithSquares).</summary>
    public (int Near, int Far) LiftedLowerCounts()
    {
        var (n0, f0) = LowerCounts();
        int near = NearWithSquares(Math.Max(n0, LiftedKernel(far: false).Count), LiftedFarChecks().Any(c => c.SquareScalar.IsZero));
        return (near, Math.Max(f0, LiftedKernel(far: true).Count));
    }

    /// <summary>The near end's lower bound with the lifted far vectors' squares counted in. The square of an element
    /// of W_ commutes with H and with every jump, so it lies in N_ (F158's proof: a product of two far elements lies at
    /// the near end); one that is not a multiple of the identity lies there beside 1, and the near end holds at least
    /// 2. A lifted far vector has integer coefficients on Pauli strings, so it is Hermitian and its square, W†W, is not
    /// zero: a SquareScalar of zero (CheckElement) says exactly that the square is not a multiple of the identity.</summary>
    public static int NearWithSquares(int near, bool squareOutside) => squareOutside ? Math.Max(near, 2) : near;

    // the exact checks of the lifted far vectors, in the order LiftedKernel keeps them
    IReadOnlyList<ElementCheck> LiftedFarChecks() => liftedFarChecks ??= LiftedKernel(far: true).Select(CheckElement).ToList();
    IReadOnlyList<ElementCheck>? liftedFarChecks;

    /// <summary>When the smaller of the two upper bounds UpperCounts(primes) is 1, the far end's one lifted vector
    /// together with its exact check (lit, commuting with H, square a multiple of 1). Lemma 3 puts dim W_ under
    /// dim N_, so the far end then holds at most one dimension, and a certifying check makes the vector an exact
    /// invertible element of W_, W_ its multiples. With near = 1 any element of W_ squares to a multiple of the
    /// identity, since its square lies in N_ = span{1}. Null when that bound is not 1 or no vector survived.</summary>
    public (IReadOnlyList<(string Letters, long Coefficient)> Element, ElementCheck Check)? FarElement(int primes = 0)
    {
        var (near, far) = UpperCounts(primes);
        if (Math.Min(near, far) != 1) return null;
        var k = LiftedKernel(far: true);
        if (k.Count != 1) return null;
        return (k[0], CheckElement(k[0]));
    }

    /// <summary>The first lifted far vector whose exact check certifies, with that check, or null where none does. It is
    /// an invertible element of W_ (its inverse is itself divided by its square), so left multiplication carries N_ into
    /// W_ one to one, and with Lemma 3 the two ends are equal: the palindrome holds whatever the bounds read. Where the
    /// smaller of the two upper bounds is 1 the far end holds at most this one vector, and FarElement returns it as the
    /// far end's only direction; elsewhere the far end can hold more. A vector whose square is not a multiple of the
    /// identity is not thereby singular (on the three-site Heisenberg chain under Z on every site, XYY + YXY + YYX is a
    /// far vector of determinant 9), so where none certifies nothing follows about an invertible element.</summary>
    public (IReadOnlyList<(string Letters, long Coefficient)> Element, ElementCheck Check)? CertifyingFarElement()
    {
        var k = LiftedKernel(far: true);
        var checks = LiftedFarChecks();
        for (int i = 0; i < k.Count; i++)
            if (checks[i].Certifies) return (k[i], checks[i]);
        return null;
    }

    /// <summary>The readings by count and by element from one budget's upper bounds and the exact lower bounds with the
    /// lifted kernels (LiftedLowerCounts), or null where they decide nothing, in this order: the far end's
    /// upper bound below the near end's lower bound (BrokenByCount); a certifying lifted far vector where the smaller of
    /// the two upper bounds is 1 (PalindromeByElement); the far end's lifted lower bound meeting the near end's upper
    /// bound (PalindromeByCount: far >= liftFar = upNear >= near, and Lemma 3 puts far under near); a certifying lifted
    /// far vector at any other bound (PalindromeByElement). Each reading is exact; the order only names which one
    /// decided: where the smaller bound is 1 the element, elsewhere the count before any element. certifies says that
    /// CertifyingFarElement found a vector.</summary>
    public static Reading? ReadLifted(int upNear, int upFar, int liftNear, int liftFar, bool certifies) =>
        upFar < liftNear ? Reading.BrokenByCount
        : certifies && Math.Min(upNear, upFar) == 1 ? Reading.PalindromeByElement
        : liftFar == upNear ? Reading.PalindromeByCount
        : certifies ? Reading.PalindromeByElement
        : null;

    /// <summary>The exact readings first (colouring, odd word, counts, the lifted kernels, the grammar's
    /// element), the ranks only where none applies. With a colouring no word is read: F158 makes every odd word traceless
    /// then, so the budget would be spent to learn nothing (the tests hold the two against each other
    /// instead). The readings with the lifted kernels are ReadLifted's: a lifted far vector that certifies is an
    /// invertible element whatever the bounds read, and the count holds the far end's lifted lower bound against the
    /// near end's upper bound, since
    /// Lemma 3 puts dim W_ under dim N_; the ranks compare the two bounds as read: equal, PalindromeByRank; the far
    /// bound below the near one, BrokenByRank; the far bound above it, an error of the primes that Lemma 3 rules out
    /// for the true dimensions, Undecided, the ranks deciding nothing. The grammar's element
    /// (GrammarElement, PalindromeByGrammar) is asked after the lifted readings at the verdict's budget, at N ≤ 10: it reads
    /// none of the verdict's bounds and what it returns is checked exactly, so its yes holds at every budget, and asking
    /// it after the lifted readings leaves every row they decide
    /// at that budget as they read it (with a smaller explicit budget it can name a row the full budget names by count
    /// or by element); where it returns nothing, its node budget spent included, the ranks read the row. lift = false skips the lifted kernels and the grammar, leaving the single-string bounds. primes
    /// is the budget of the upper bounds, as in UpperCounts, and
    /// leaves the lift's own primes alone. An explicit budget is read as given; by default ModP's two primes are
    /// read first and all of LiftPrimes only where the two decide nothing exactly or would read the element at a
    /// bound above 1, which gives the full budget's reading, since a larger budget can only lower the bounds: a break
    /// by count at two primes is one at the full budget; so is the element where the smaller bound is 1, which stays
    /// 1, both ends holding a vector; and so is the count, which met the near bound with the far end's lifted count,
    /// at least 2 there (at a near bound of 1 the element is read first), and keeps it. The element at a bound above
    /// 1 is not: where two primes read the bounds too large, the full budget's bounds can drop to the lifted far
    /// count, and the count meets them first (the tests hold the two against each other). Where the bounds are
    /// read, an upper bound below a lower one would contradict the one-sidedness, and throws.</summary>
    public Reading Verdict(int maxPower = 4, int maxJumps = 1, bool lift = true, int primes = 0)
    {
        if (primes < 0 || primes > LiftPrimes.Length) throw new ArgumentOutOfRangeException(nameof(primes));
        var (loNear, loFar) = LowerCounts();
        if (loFar > 0) return Reading.PalindromeByColour;
        if (Word(maxPower, maxJumps) is not null) return Reading.BrokenByWord;
        if (primes == 0 && Exact(ModP.Primes.Length, early: true) is { } early) return early;
        int budget = primes == 0 ? LiftPrimes.Length : primes;
        if (Exact(budget, early: false) is { } exact) return exact;
        // the grammar's element, built and checked exactly, where every reading above leaves the row to the ranks
        if (lift && N <= 10 && GrammarElement() is not null) return Reading.PalindromeByGrammar;
        var (upNear, upFar) = UpperCounts(budget);
        return upNear == upFar ? Reading.PalindromeByRank : upFar < upNear ? Reading.BrokenByRank : Reading.Undecided;

        // the readings by count and by element at a budget of primes, or null where they decide nothing;
        // at the early stage the element at a bound above 1 waits for the full budget
        Reading? Exact(int b, bool early)
        {
            var (upNear, upFar) = UpperCounts(b);
            if (upNear < loNear || upFar < loFar)
                throw new InvalidOperationException(
                    $"an upper bound fell below a lower one (near {upNear} < {loNear} or far {upFar} < {loFar})");
            if (upFar < loNear) return Reading.BrokenByCount;
            if (!lift) return null;
            // the lifted kernels give exact lower bounds, and the far one may give an element
            var (liftNear, liftFar) = LiftedLowerCounts();
            if (upNear < liftNear || upFar < liftFar)
                throw new InvalidOperationException(
                    $"an upper bound fell below a lifted lower one (near {upNear} < {liftNear} or far {upFar} < {liftFar})");
            var reading = ReadLifted(upNear, upFar, liftNear, liftFar, CertifyingFarElement() is not null);
            return early && reading == Reading.PalindromeByElement && Math.Min(upNear, upFar) != 1 ? null : reading;
        }
    }
}
