using System.Globalization;
using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live lab for F158's string route (claim <see cref="PalindromeTwoEndCountClaim"/>,
/// proof <c>docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md</c>, the second corollary to Lemma 1 and
/// section (f5)): the two ends of the spectrum counted as commutators on spans of Pauli strings,
/// without forming the Liouvillian.
///
/// <code>
///     dim ker L          = |dark| − rank ad_H|dark     (strings commuting with every jump)
///     dim ker(L + 2σ)    = |lit|  − rank ad_H|lit      (strings anticommuting with every jump)
/// </code>
///
/// <para><b>Why a second witness.</b> <see cref="PalindromeTwoEndCountWitness"/> ranks L itself on
/// 4^N columns and stops at N = 4. For Pauli-string jumps conjugation by a jump sends each string to
/// plus or minus itself, so each end is the commutator with H on a span of strings: 2^N strings under
/// one dephasing axis per site. Every entry of ad_H/2i there is plus or minus one coefficient of H,
/// since for a fixed string P distinct terms T give distinct products T·P. This witness takes the
/// arguments of <c>twoend</c> and, at its default bonds, the same H (bonds XX + YY + ZZ at J = 1, fields
/// of magnitude 3/10, here as the integers 10 and 3, which moves neither kernel), runs to
/// <see cref="MaxN"/>, and at N ≤ 4 with those bonds reads the dense witness beside itself, two routes
/// that share no construction.</para>
///
/// <para><b>What is exact and what is a bound.</b> A rank mod p can only drop, so each count read
/// here is an UPPER bound on the rational one, the smaller over two primes kept. Single strings give
/// exact LOWER bounds: a dark string commuting with every term lies in ker L, and a lit one, a
/// COLOURING in the sense of <c>experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md</c>, lies in
/// ker(L + 2σ). The exact readings come first: a colouring is an invertible element of the far space,
/// so by Lemma 3 it certifies the palindrome; a word in {H, A_1 .. A_m} with one jump letter and a
/// nonzero trace rules it out (section (f5)); and a far upper bound below the near lower bound rules
/// it out. Where none of these applies, each end's kernel basis is LIFTED, on spans of at most
/// <see cref="MaxLiftColumns"/> strings, to the integers by rational reconstruction, every vector kept only if
/// it commutes with H exactly; a vector not kept at one prime is read again over further primes of
/// <see cref="LiftPrimes"/>, combined by the Chinese remainder theorem (<see cref="LiftKernel"/>, written as
/// MirrorWorld's EndCount lifts its kernels, whose doc gives the rule for a prime that reduces badly). The
/// number kept is an exact lower bound too, so a far upper bound below the lifted near count rules the
/// palindrome out, and a lifted far vector whose square is not a multiple of 1 puts that square at the
/// near end beside 1 (a product of two far elements commutes with H and with every jump), so the near end
/// then holds at least two. A lifted far vector squaring to a nonzero multiple of 1 is an invertible far
/// element and certifies the palindrome at any bound: where the smaller of the two upper bounds is 1 it is
/// read before the count, Lemma 3 putting the far end under the near one so that the far end is then its
/// multiples, and elsewhere after it; and the far end's lower bound with the lifted kernel, meeting the
/// near end's upper bound, certifies it, the near end lying between the two (Lemma 3 below, the rank above). Only
/// where none of these readings applies do the two ranks decide, comparing the two upper bounds as
/// read: a rank reading is evidence at most, and where the far bound lies above the near one, which Lemma 3
/// rules out for the rational counts, the verdict is Undecided. The verdict says which reading decided
/// (<see cref="Decide"/>).
/// The word traces are taken in the Pauli algebra over the Gaussian integers, Tr(H^k A) for
/// k ≤ <see cref="MaxWordPower"/>; a traceless budget decides nothing.</para>
///
/// <para>Args: <c>--N</c> (2..<see cref="MaxN"/>, default 3), <c>--deph</c> (a letter per site from
/// I/X/Y/Z or '.', default all Z), <c>--field</c> (same alphabet, default none), <c>--topology</c>
/// (chain|ring|complete, default chain), the alphabet and defaults of <c>twoend</c>; <c>--bonds</c>
/// (XYZ|XY|ZZ, the letters every bond carries, default XYZ, twoend's Heisenberg bond; the dense witness is
/// read beside it only at XYZ, the one bond it builds).</para></summary>
public sealed class PalindromeStringSpanWitness : IInspectable
{
    /// <summary>A cost guard: the spans are enumerated string by string.</summary>
    public const int MaxN = 12;

    /// <summary>The largest span, as a power of two; undephased sites double a span per site.</summary>
    public const int MaxSpanBits = 16;

    /// <summary>The largest power of H in a word.</summary>
    public const int MaxWordPower = 4;

    private static readonly long[] Primes = { 998244353L, 1004535809L };

    /// <summary>The primes a lift reads, in order: the two primes of the upper bounds, then the eight primes just
    /// below the first, found here by trial division, the list of MirrorWorld's EndCount.LiftPrimes. Each prime
    /// the lift combines widens the rational-reconstruction bound by about 2^15.</summary>
    internal static readonly long[] LiftPrimes = Primes.Concat(PrimesBelow(Primes[0], 8)).ToArray();

    /// <summary>The largest coefficient a lifted vector may carry, EndCount's MaxCoefficient.</summary>
    internal const long MaxCoefficient = 1L << 62;

    private const long Bond = 10, Field = 3;

    private readonly int _n;
    private readonly string _deph, _field, _topology, _bonds;
    private readonly (PauliMask S, long C)[] _terms;
    private readonly PauliMask[] _jumps;

    private readonly bool _lift;
    private readonly int _liftPrimes;

    /// <param name="liftKernels">false leaves the lifted kernels out, so only the single-string bounds
    /// and the ranks decide past the colouring and the word, or decide nothing (Undecided); the default lifts.</param>
    /// <param name="bonds">the letters every bond carries: XYZ (Heisenberg, the default), XY or ZZ.</param>
    /// <param name="liftPrimes">how many of <see cref="LiftPrimes"/>, in order, a lift may read, 1 to 10; 0, the
    /// default, takes all ten. A smaller budget reads the lift as fewer primes would.</param>
    public PalindromeStringSpanWitness(int n, string? deph = null, string? field = null, string? topology = null,
                                       bool liftKernels = true, string? bonds = null, int liftPrimes = 0)
    {
        _lift = liftKernels;
        if (liftPrimes < 0 || liftPrimes > LiftPrimes.Length)
            throw new ArgumentOutOfRangeException(nameof(liftPrimes), liftPrimes,
                $"liftPrimes takes 0 (all {LiftPrimes.Length}) or 1..{LiftPrimes.Length}");
        _liftPrimes = liftPrimes == 0 ? LiftPrimes.Length : liftPrimes;
        if (n < 2 || n > MaxN)
            throw new ArgumentOutOfRangeException(nameof(n), n,
                $"--root twoendstrings enumerates spans of Pauli strings and is guarded at N in 2..{MaxN}; got {n}. " +
                "The theorem carries no N, only this witness does.");
        _n = n;
        _deph = ParseLetters(deph, n, 'Z', nameof(deph));
        _field = ParseLetters(field, n, '.', nameof(field));
        _topology = (topology ?? "chain").ToLowerInvariant();
        var edges = _topology switch
        {
            "chain" => Enumerable.Range(0, n - 1).Select(i => (i, i + 1)).ToArray(),
            "ring" => Enumerable.Range(0, n).Select(i => (i, (i + 1) % n)).ToArray(),
            "complete" => (from a in Enumerable.Range(0, n) from b in Enumerable.Range(a + 1, n - a - 1) select (a, b)).ToArray(),
            _ => throw new ArgumentException($"--topology takes chain, ring or complete; got \"{topology}\"."),
        };
        _bonds = ParseBonds(bonds);
        _terms = Terms(n, edges, _field, _bonds);
        _jumps = Enumerable.Range(0, n).Where(l => _deph[l] != '.').Select(l => Site(n, l, _deph[l])).ToArray();
        if (_jumps.Length == 0)
            throw new ArgumentException("--deph names no jump; F158 needs at least one.", nameof(deph));
    }

    private static string ParseLetters(string? spec, int n, char defaultLetter, string argName)
    {
        if (string.IsNullOrWhiteSpace(spec)) return new string(defaultLetter, n);
        string s = spec.Trim().ToUpperInvariant();
        if (s.Length != n)
            throw new ArgumentException(
                $"--{argName} takes exactly one letter per site (N = {n}); got \"{s}\" of length {s.Length}. " +
                "Use one of I X Y Z or '.' for none, e.g. \"Z.Z\".");
        return new string(s.Select(c => c switch
        {
            'I' or '.' or '0' => '.',
            'X' or 'Y' or 'Z' => c,
            _ => throw new ArgumentException($"--{argName} letter '{c}' is not one of I X Y Z or '.'."),
        }).ToArray());
    }

    /// <summary>The bond sets the witnesses build, as the letters every bond carries: XYZ (Heisenberg),
    /// XY (XX + YY) or Z (ZZ, also accepted as "ZZ").</summary>
    public static string ParseBonds(string? bonds)
    {
        string b = string.IsNullOrWhiteSpace(bonds) ? "XYZ" : bonds.Trim().ToUpperInvariant();
        return b switch
        {
            "XYZ" or "XY" => b,
            "ZZ" or "Z" => "Z",
            _ => throw new ArgumentException($"--bonds takes XYZ, XY or ZZ; got \"{bonds}\"."),
        };
    }

    /// <summary>The bond set as the terms it builds.</summary>
    public static string BondName(string bonds) => bonds switch
    {
        "XYZ" => "XX + YY + ZZ",
        "XY" => "XX + YY",
        _ => "ZZ",
    };

    private static PauliMask Site(int n, int site, char letter)
    {
        var l = new PauliLetter[n];
        l[site] = PauliLetterExtensions.FromSymbol(letter);
        return PauliMask.FromLetters(l);
    }

    private static (PauliMask, long)[] Terms(int n, (int A, int B)[] edges, string field, string bonds)
    {
        var sum = new Dictionary<PauliMask, long>();
        void Add(PauliMask s, long c) => sum[s] = (sum.TryGetValue(s, out long old) ? old : 0) + c;
        foreach (var (a, b) in edges)
            foreach (char p in bonds)
            {
                var l = new PauliLetter[n];
                l[a] = l[b] = PauliLetterExtensions.FromSymbol(p);
                Add(PauliMask.FromLetters(l), Bond);
            }
        for (int s = 0; s < n; s++)
            if (field[s] != '.') Add(Site(n, s, field[s]), Field);
        return sum.Where(kv => kv.Value != 0).Select(kv => (kv.Key, kv.Value)).ToArray();
    }

    public string Name => "twoendstrings";

    public string DisplayName =>
        $"F158 live on strings: the two ends as commutators on Pauli-string spans (N = {_n}, {_topology}, dephasing {_deph}" +
        (_bonds == "XYZ" ? ")" : $", bonds {BondName(_bonds)})");

    public string Summary
    {
        get
        {
            var r = Read();
            return string.Format(CultureInfo.InvariantCulture,
                "near {0}, far {1} (upper bounds; exact lower bounds {2}, {3}); {4}, {5}",
                r.NearUpper, r.FarUpper, r.NearLower, r.FarLower, r.Verdict,
                IsExact(r.Verdict) ? "an exact reading" : r.Verdict == Decision.Undecided ? "the ranks deciding nothing" : "a rank reading");
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;

    public enum Decision
    {
        PalindromeByColour,   // exact: a colouring is an invertible element of the far space
        BrokenByWord,         // exact: a word with one jump letter has a nonzero trace
        BrokenByCount,        // exact: the far upper bound is below a near lower bound
        PalindromeByRank,     // no exact reading applies, and the two upper bounds agree
        BrokenByRank,         // no exact reading applies, and the far upper bound is below the near one
        PalindromeByElement,  // exact: a lifted far kernel vector squares to a nonzero multiple of 1
        PalindromeByCount,    // exact: the far end's lower bound with the lifted kernel meets the near end's upper
                              // bound, and Lemma 3 puts the far end under the near one
        Undecided,            // no exact reading applies, and the far upper bound is above the near one, which Lemma 3
                              // rules out for the rational counts: the primes misread, and the ranks decide nothing
    }

    public static bool IsExact(Decision d) =>
        d is Decision.PalindromeByColour or Decision.BrokenByWord or Decision.BrokenByCount
            or Decision.PalindromeByElement or Decision.PalindromeByCount;

    public static bool IsPalindrome(Decision d) =>
        d is Decision.PalindromeByColour or Decision.PalindromeByRank or Decision.PalindromeByElement
            or Decision.PalindromeByCount;

    /// <summary>The largest span whose kernel is lifted; the elimination is dense.</summary>
    public const int MaxLiftColumns = 1024;

    /// <summary>What one inspect recomputes. Every field is a live number; FarCertifies says that some lifted far
    /// vector squares to a nonzero multiple of 1.</summary>
    public sealed record Reading(
        int DarkStrings, int LitStrings,
        int NearUpper, int FarUpper, int NearLower, int FarLower,
        IReadOnlyList<string> Colourings,
        string? Word, GaussianInteger WordTrace,
        int NearLifted, int FarLifted, string? FarElement,
        Decision Verdict, bool FarCertifies);

    private Reading? _reading;

    public Reading Read()
    {
        if (_reading is not null) return _reading;
        var dark = Span(lit: false);
        var lit = Span(lit: true);
        int nearUp = int.MaxValue, farUp = int.MaxValue;
        var dc = Columns(dark);
        var lc = Columns(lit);
        foreach (long p in Primes)
        {
            nearUp = Math.Min(nearUp, dark.Count - SparseRank(dc, p));
            farUp = Math.Min(farUp, lit.Count - SparseRank(lc, p));
        }
        var colourings = lit.Where(CommutesTermwise).ToList();
        int nearLo = dark.Count(CommutesTermwise), farLo = colourings.Count;
        if (nearUp < nearLo || farUp < farLo)
            throw new InvalidOperationException(
                $"an upper bound fell below a lower one (near {nearUp} < {nearLo} or far {farUp} < {farLo})");

        var (word, trace) = farLo > 0 ? (null, GaussianInteger.Zero) : OddWord();
        bool leftToTheLift = LeftToTheLift(farLo, word is not null, farUp, nearLo);
        var nearKernel = leftToTheLift && _lift ? LiftedKernel(dark, dc) : new List<Dictionary<PauliMask, long>>();
        var farKernel = leftToTheLift && _lift ? LiftedKernel(lit, lc) : new List<Dictionary<PauliMask, long>>();
        int nearLift = Math.Max(nearLo, nearKernel.Count), farLift = Math.Max(farLo, farKernel.Count);
        var farSquares = farKernel.Select(Square).ToList();
        nearLift = NearWithSquares(nearLift, farSquares.Any(LeavesTheIdentity));
        if (nearUp < nearLift || farUp < farLift)
            throw new InvalidOperationException(
                $"an upper bound fell below a lifted lower one (near {nearUp} < {nearLift} or far {farUp} < {farLift})");
        bool farCertifies = farSquares.Any(IsNonzeroScalar);
        Decision verdict = Decide(nearUp, farUp, farLo, word is not null, nearLift, farLift, farCertifies);
        // the far end's one lifted vector, printed where the smaller upper bound holds the far end to one
        // dimension (the near one through Lemma 3), and elsewhere the first certifying one where the verdict
        // reads it
        string? element = Math.Min(nearUp, farUp) == 1 && farKernel.Count == 1 ? Format(farKernel[0])
            : verdict == Decision.PalindromeByElement ? Format(farKernel[farSquares.FindIndex(IsNonzeroScalar)]) : null;
        return _reading = new Reading(dark.Count, lit.Count, nearUp, farUp, nearLo, farLo,
            colourings.Select(c => c.ToString(_n)).ToList(), word, trace, nearLift, farLift, element, verdict, farCertifies);
    }

    /// <summary>The verdict from what one reading computed, in the order of the head comment: a colouring,
    /// an odd word, a far upper bound below the near lower bound (single strings, lifted vectors and a far
    /// vector's square alike), the far element where the smaller of the two upper bounds is 1, the count,
    /// the far element at any other bound, and the two ranks only where none of these applies. Where the
    /// smaller bound is 1, Lemma 3, the far end under the near one, makes the far end the multiples of the
    /// one lifted vector; the count asks the far end's lower bound with the lifted kernel to meet the NEAR
    /// end's upper bound (far >= farLift = nearUp >= near >= far); the ranks compare the two bounds as read,
    /// Undecided where the far bound is the larger.
    /// nearLift and farLift are the exact lower bounds with the lifted kernels counted in (the single-string
    /// ones where nothing was lifted), nearLift at least 2 where a lifted far vector's square is not a
    /// multiple of 1, and farCertifies says that some lifted far vector squares to a nonzero multiple of 1,
    /// an invertible far element. No flag for the lift is needed: where no colouring was found the single
    /// strings put nothing at the far end, so farLift reaches the near upper bound, which the identity (dark
    /// and commuting with H) keeps at 1 or more, only through lifted vectors.</summary>
    internal static Decision Decide(int nearUp, int farUp, int farLo, bool word, int nearLift, int farLift,
                                    bool farCertifies) =>
        farLo > 0 ? Decision.PalindromeByColour
        : word ? Decision.BrokenByWord
        : farUp < nearLift ? Decision.BrokenByCount
        : farCertifies && Math.Min(nearUp, farUp) == 1 ? Decision.PalindromeByElement
        : farLift == nearUp ? Decision.PalindromeByCount   // far >= farLift = nearUp >= near >= far
        : farCertifies ? Decision.PalindromeByElement
        : nearUp == farUp ? Decision.PalindromeByRank
        : farUp < nearUp ? Decision.BrokenByRank
        : Decision.Undecided;

    /// <summary>The near end's lower bound with the lifted far vectors' squares counted in: a far vector's square
    /// that is not a multiple of 1 lies in the near space beside 1, so the near end holds at least 2.</summary>
    internal static int NearWithSquares(int near, bool squareOutside) => squareOutside ? Math.Max(near, 2) : near;

    // a row is left to the lifted kernels where no colouring, no word and no single-string count decided it
    private static bool LeftToTheLift(int farLo, bool word, int farUp, int nearLo) => farLo == 0 && !word && farUp >= nearLo;

    private bool CommutesTermwise(PauliMask p) => _terms.All(t => PauliMask.Commute(t.S, p));

    // ---- the kernels, lifted from GF(p) ----

    // The kernel of the commutator on a span, lifted by LiftKernel at this reading's budget of primes, each kept
    // vector as its strings and integer coefficients; the exact check is the commutator with H on those strings.
    // Kept vectors are independent and lie in the span, so their number is an exact lower bound on that end's
    // count, whatever the primes did.
    private List<Dictionary<PauliMask, long>> LiftedKernel(IReadOnlyList<PauliMask> span, List<Dictionary<int, long>> cols)
    {
        var kept = new List<Dictionary<PauliMask, long>>();
        if (span.Count == 0 || span.Count > MaxLiftColumns) return kept;
        Dictionary<PauliMask, long> AsOperator(long[] v)
        {
            var vec = new Dictionary<PauliMask, long>();
            for (int j = 0; j < v.Length; j++)
                if (v[j] != 0) vec[span[j]] = v[j];
            return vec;
        }
        foreach (var vector in LiftKernel(cols, _liftPrimes, candidate => CommutesWithH(AsOperator(candidate))))
            kept.Add(AsOperator(vector));
        return kept;
    }

    /// <summary>Kernel vectors of the integer matrix with the columns cols, lifted from GF(p) as MirrorWorld's
    /// EndCount lifts its kernels: the reduced-echelon basis at the first of <see cref="LiftPrimes"/>, one vector
    /// per free column; the same basis at further primes, up to budget primes read in all, combined by the Chinese
    /// remainder theorem; each vector lifted entry by entry to the rationals by rational reconstruction, scaled to
    /// coprime integers and KEPT only where <paramref name="exact"/> accepts it. The first prime is the anchor,
    /// whose pivot columns a prime must share to be combined with it: a prime of larger rank, or of equal rank and
    /// earlier pivot columns, becomes the anchor instead, the vectors kept so far dropped; any other prime whose
    /// pivot columns differ, of smaller rank or of equal rank and later pivots, is skipped (the prime skipped, or
    /// the anchor replaced, reduced badly). Primes are added only until every vector passes, since the bound the
    /// reconstruction needs grows with the vector's coefficients, not with the matrix; a vector whose rationals
    /// exceed what the budget reaches, or whose integers exceed <see cref="MaxCoefficient"/>, is not kept. The kept
    /// vectors are independent, each carrying its own free column of one anchor, and a basis of the kernel where
    /// every free column's vector passes. Since an anchor that moves drops what was kept, a larger budget can keep
    /// fewer vectors.</summary>
    internal static List<long[]> LiftKernel(IReadOnlyList<Dictionary<int, long>> cols, int budget, Func<long[], bool> exact)
    {
        if (budget < 1 || budget > LiftPrimes.Length) throw new ArgumentOutOfRangeException(nameof(budget));
        var kept = new List<long[]>();
        int s = cols.Count;
        if (s == 0) return kept;
        int rows = cols.Max(c => c.Count == 0 ? 0 : c.Keys.Max() + 1);

        // the reduced-echelon kernel basis at one prime: pivot columns and, per free column, its vector
        (List<int> Pivots, Dictionary<int, long[]> Basis) Echelon(long p)
        {
            var m = new long[rows][];
            for (int r = 0; r < rows; r++) m[r] = new long[s];
            for (int j = 0; j < s; j++)
                foreach (var (r, x) in cols[j]) m[r][j] = Mod(x, p);
            var pivots = new List<int>();
            int rank = 0;
            for (int c = 0; c < s && rank < rows; c++)
            {
                int piv = -1;
                for (int r = rank; r < rows; r++) if (m[r][c] != 0) { piv = r; break; }
                if (piv < 0) continue;
                (m[rank], m[piv]) = (m[piv], m[rank]);
                long inv = CrossFormCertificate.Inv(m[rank][c], p);
                for (int j = c; j < s; j++) m[rank][j] = MulMod(m[rank][j], inv, p);
                for (int r = 0; r < rows; r++)
                {
                    if (r == rank || m[r][c] == 0) continue;
                    long f = m[r][c];
                    for (int j = c; j < s; j++) m[r][j] = Mod(m[r][j] - MulMod(f, m[rank][j], p), p);
                }
                pivots.Add(c);
                rank++;
            }
            var basis = new Dictionary<int, long[]>();
            foreach (int fc in Enumerable.Range(0, s).Except(pivots))
            {
                var v = new long[s];
                v[fc] = 1;
                for (int i = 0; i < rank; i++) v[pivots[i]] = Mod(-m[i][fc], p);
                basis[fc] = v;
            }
            return (pivots, basis);
        }

        // the anchor: the prime whose profile the others must share. A rank mod p never exceeds the rational
        // rank on any prefix of the columns, so a bad prime's pivots sit at or after the rational ones, pivot by
        // pivot, and the rational profile is the lexicographically smallest of maximal rank: a later prime of
        // larger rank, or of equal rank and a smaller profile, shows the anchor's reduction was bad (it can keep
        // the full rank and only move a pivot). The lift then restarts on that prime, dropping what it kept
        // (exact vectors, but on the bad profile's free columns, whose independence from the new ones is not given)
        List<int> profile = null!;
        Dictionary<int, BigInteger[]> residues = null!;
        BigInteger modulus = 0;
        SortedSet<int> open = null!;
        void Anchor(long p, (List<int> Pivots, Dictionary<int, long[]> Basis) e)
        {
            kept.Clear();
            profile = e.Pivots;
            residues = e.Basis.ToDictionary(kv => kv.Key, kv => kv.Value.Select(x => (BigInteger)x).ToArray());
            modulus = p;
            open = new SortedSet<int>(e.Basis.Keys);
        }
        Anchor(LiftPrimes[0], Echelon(LiftPrimes[0]));
        int next = 1;
        while (true)
        {
            foreach (int fc in open.ToList())
                if (TryLift(residues[fc], modulus) is { } vec) { kept.Add(vec); open.Remove(fc); }
            if (open.Count == 0 || next >= budget) break;
            long p = LiftPrimes[next++];
            var e = Echelon(p);
            if (e.Pivots.Count > profile.Count || (e.Pivots.Count == profile.Count && Earlier(e.Pivots, profile)))
            {
                Anchor(p, e);
                continue;
            }
            if (!e.Pivots.SequenceEqual(profile)) continue;
            foreach (int fc in open)
                for (int j = 0; j < s; j++)
                    residues[fc][j] = Crt(residues[fc][j], modulus, e.Basis[fc][j], p);
            modulus *= p;
        }
        return kept;

        static bool Earlier(List<int> a, List<int> b)
        {
            for (int i = 0; i < a.Count; i++)
                if (a[i] != b[i]) return a[i] < b[i];
            return false;
        }

        long[]? TryLift(BigInteger[] v, BigInteger mod)
        {
            var fracs = new (BigInteger Num, BigInteger Den)[s];
            for (int j = 0; j < s; j++)
            {
                if (Reconstruct(v[j], mod) is not { } q) return null;
                fracs[j] = q;
            }
            BigInteger lcm = fracs.Aggregate(BigInteger.One, (a, f) => a / BigInteger.GreatestCommonDivisor(a, f.Den) * f.Den);
            var ints = fracs.Select(f => f.Num * (lcm / f.Den)).ToArray();
            BigInteger g = ints.Aggregate(BigInteger.Zero, (a, x) => BigInteger.GreatestCommonDivisor(a, x));
            if (ints.Any(x => BigInteger.Abs(x / g) > MaxCoefficient)) return null;
            var vec = ints.Select(x => (long)(x / g)).ToArray();
            return exact(vec) ? vec : null;
        }
    }

    // n/d with |n|, d ≤ ⌊√(m/2)⌋ and n ≡ d·x mod m (Wang's bound, under which such a fraction is unique),
    // by the extended Euclidean algorithm; null if none. d is positive.
    private static (BigInteger Num, BigInteger Den)? Reconstruct(BigInteger x, BigInteger m)
    {
        BigInteger bound = ISqrt(m / 2);
        BigInteger r0 = m, r1 = ((x % m) + m) % m, t0 = 0, t1 = 1;
        while (r1 > bound)
        {
            BigInteger q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        if (t1.IsZero || BigInteger.Abs(t1) > bound) return null;
        return t1.Sign < 0 ? (-r1, -t1) : (r1, t1);
    }

    // ⌊√n⌋ for n ≥ 0, by Newton's iteration from a start above the root
    private static BigInteger ISqrt(BigInteger n)
    {
        if (n < 2) return n;
        var x = BigInteger.One << (int)((n.GetBitLength() + 1) / 2);
        while (true)
        {
            var y = (x + n / x) >> 1;
            if (y >= x) return x;
            x = y;
        }
    }

    // the residue mod m·p that is a mod m and b mod p, for m coprime to the prime p and a in [0, m):
    // a + m·((b − a)·m⁻¹ mod p), the inverse by Fermat
    private static BigInteger Crt(BigInteger a, BigInteger m, long b, long p)
    {
        var mInv = BigInteger.ModPow(m % p, p - 2, p);
        var t = ((b - a) % p + p) % p * mInv % p;
        return a + m * t;
    }

    // the count primes just below p, descending, by trial division
    private static IEnumerable<long> PrimesBelow(long p, int count)
    {
        for (long q = p - 2; count > 0; q -= 2)
            if (IsPrime(q)) { count--; yield return q; }
    }

    private static bool IsPrime(long m)
    {
        if (m < 2) return false;
        if (m % 2 == 0) return m == 2;
        for (long d = 3; d * d <= m; d += 2)
            if (m % d == 0) return false;
        return true;
    }

    // [H, sum c_P P] = 0 exactly: [T, P] = 2 i^k T·P for anticommuting T, P, with k odd
    private bool CommutesWithH(Dictionary<PauliMask, long> vec)
    {
        var acc = new Dictionary<PauliMask, BigInteger>();
        foreach (var (t, h) in _terms)
            foreach (var (q, c) in vec)
            {
                if (PauliMask.Commute(t, q)) continue;
                var (prod, k) = PauliMask.Multiply(t, q);
                acc[prod] = (acc.TryGetValue(prod, out var old) ? old : 0) + (BigInteger)h * c * (k == 1 ? 1 : -1);
            }
        return acc.Values.All(x => x.IsZero);
    }

    // W^2 = c·1 with c != 0: W is then invertible, and (lit and commuting with H) an element of the far space
    private static bool IsNonzeroScalar(Dictionary<PauliMask, GaussianInteger> sq) =>
        sq.Count == 1 && sq.TryGetValue(PauliMask.Identity, out var c) && c != GaussianInteger.Zero;

    // W^2 holds a string other than 1: a product of two far elements commutes with H and with every jump, so
    // W^2 lies in the near space beside 1. A lifted vector has integer coefficients on Pauli strings, so it is
    // Hermitian and W^2 = W†W is not zero: a lifted far vector either certifies or does this.
    private static bool LeavesTheIdentity(Dictionary<PauliMask, GaussianInteger> sq) =>
        sq.Keys.Any(k => !k.Equals(PauliMask.Identity));

    private static Dictionary<PauliMask, GaussianInteger> Square(Dictionary<PauliMask, long> w)
    {
        var g = w.ToDictionary(kv => kv.Key, kv => (GaussianInteger)(BigInteger)kv.Value);
        return Mul(g, g);
    }

    private string Format(Dictionary<PauliMask, long> w) =>
        string.Join(" ", w.OrderBy(kv => kv.Key.ToString(_n), StringComparer.Ordinal)
            .Select(kv => $"{(kv.Value > 0 ? "+" : "")}{kv.Value} {kv.Key.ToString(_n)}"));

    // ---- the spans, as solution sets over GF(2) ----

    // A string is the 2N-bit vector x | z << N; the symplectic form with a jump a is the GF(2)
    // functional whose x part is a.Z and whose z part is a.X. Dark: every functional 0; lit: every 1.
    private List<PauliMask> Span(bool lit)
    {
        int width = 2 * _n;
        var rows = _jumps.Select(a => (F: a.Z | (a.X << _n), T: lit ? 1 : 0)).ToList();
        var pivots = new List<int>();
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
            pivots.Add(c);
            r++;
        }
        for (int i = r; i < rows.Count; i++)
            if (rows[i].T == 1) return new List<PauliMask>();   // no string anticommutes with every jump

        ulong particular = 0;
        for (int i = 0; i < r; i++)
            if (rows[i].T == 1) particular |= 1UL << pivots[i];
        var basis = new List<ulong>();
        for (int c = 0; c < width; c++)
        {
            if (pivots.Contains(c)) continue;
            ulong v = 1UL << c;
            for (int i = 0; i < r; i++)
                if (((rows[i].F >> c) & 1) == 1) v |= 1UL << pivots[i];
            basis.Add(v);
        }
        if (basis.Count > MaxSpanBits)
            throw new InvalidOperationException(
                $"a span of 2^{basis.Count} strings exceeds 2^{MaxSpanBits}: too many undephased sites for N = {_n}");

        ulong mask = (1UL << _n) - 1;
        var result = new List<PauliMask>(1 << basis.Count);
        ulong cur = particular;
        for (int k = 0; k < 1 << basis.Count; k++)
        {
            if (k > 0) cur ^= basis[BitOperations.TrailingZeroCount(k)];   // Gray code
            result.Add(new PauliMask(cur & mask, cur >> _n));
        }
        return result;
    }

    // ---- the commutator on a span, and its rank ----

    // The column of P holds (ad_H P)/2i: +h_T or -h_T at the row of T·P for each term T
    // anticommuting with P ([T,P] = 2 i^k T·P with k odd, and i^(k-1) = ±1).
    private List<Dictionary<int, long>> Columns(IReadOnlyList<PauliMask> span)
    {
        var rowOf = new Dictionary<PauliMask, int>();
        var cols = new List<Dictionary<int, long>>(span.Count);
        foreach (var p in span)
        {
            var col = new Dictionary<int, long>();
            foreach (var (t, h) in _terms)
            {
                if (PauliMask.Commute(t, p)) continue;
                var (prod, k) = PauliMask.Multiply(t, p);
                if (!rowOf.TryGetValue(prod, out int row)) { row = rowOf.Count; rowOf[prod] = row; }
                col[row] = k == 1 ? h : -h;
            }
            cols.Add(col);
        }
        return cols;
    }

    private static long Mod(long x, long p) { long m = x % p; return m < 0 ? m + p : m; }
    private static long MulMod(long a, long b, long p) => (long)((UInt128)(ulong)Mod(a, p) * (ulong)Mod(b, p) % (ulong)p);

    /// <summary>The rank over GF(p) of sparse vectors, each pivoted on its smallest surviving index
    /// against the pivot vectors found so far.</summary>
    internal static int SparseRank(IReadOnlyList<Dictionary<int, long>> vectors, long p)
    {
        var pivots = new Dictionary<int, (int[] Idx, long[] Val)>();
        var work = new SortedDictionary<int, long>();
        foreach (var v in vectors)
        {
            work.Clear();
            foreach (var (c, x) in v) { long m = Mod(x, p); if (m != 0) work[c] = m; }
            while (work.Count > 0)
            {
                int c = work.Keys.First();
                long lead = work[c];
                if (!pivots.TryGetValue(c, out var piv))
                {
                    long inv = CrossFormCertificate.Inv(lead, p);
                    pivots[c] = (work.Keys.ToArray(), work.Values.Select(x => MulMod(x, inv, p)).ToArray());
                    break;
                }
                for (int j = 0; j < piv.Idx.Length; j++)
                {
                    int cc = piv.Idx[j];
                    long nv = Mod((work.TryGetValue(cc, out long old) ? old : 0) - MulMod(lead, piv.Val[j], p), p);
                    if (nv == 0) work.Remove(cc); else work[cc] = nv;
                }
            }
        }
        return pivots.Count;
    }

    // ---- the odd word, section (f5) ----

    private static Dictionary<PauliMask, GaussianInteger> Mul(Dictionary<PauliMask, GaussianInteger> a, Dictionary<PauliMask, GaussianInteger> b)
    {
        var o = new Dictionary<PauliMask, GaussianInteger>();
        foreach (var (s, x) in a)
            foreach (var (t, y) in b)
            {
                var (u, k) = PauliMask.Multiply(s, t);
                var c = x * y;
                for (int j = 0; j < k; j++) c *= GaussianInteger.I;
                o[u] = (o.TryGetValue(u, out var old) ? old : GaussianInteger.Zero) + c;
            }
        foreach (var key in o.Where(kv => kv.Value == GaussianInteger.Zero).Select(kv => kv.Key).ToList()) o.Remove(key);
        return o;
    }

    /// <summary>The first of Tr(A_i), Tr(H A_i), ..., Tr(H^MaxWordPower A_i) that is nonzero, in the
    /// order of fw.odd_word_obstruction's one-jump words, the jump named by its string: Tr(H^k A) = 2^N times the coefficient of A in
    /// H^k, since A·A = 1 and no other string times A is the identity.</summary>
    private (string? Word, GaussianInteger Trace) OddWord()
    {
        var h = _terms.ToDictionary(t => t.S, t => (GaussianInteger)(BigInteger)t.C);
        var power = new Dictionary<PauliMask, GaussianInteger> { [PauliMask.Identity] = GaussianInteger.One };
        BigInteger dim = BigInteger.One << _n;
        for (int k = 0; k <= MaxWordPower; k++)
        {
            if (k > 0) power = Mul(power, h);
            for (int i = 0; i < _jumps.Length; i++)
                if (power.TryGetValue(_jumps[i], out var c) && c != GaussianInteger.Zero)
                    return (k > 0 ? $"H^{k}·{_jumps[i].ToString(_n)}" : _jumps[i].ToString(_n), c * (GaussianInteger)dim);
        }
        return (null, GaussianInteger.Zero);
    }

    // ---- the children ----

    public IEnumerable<IInspectable> Children
    {
        get
        {
            var r = Read();
            yield return new InspectableNode("the two ends, as ranks on string spans",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} dark strings (commuting with every jump) and {1} lit ones (anticommuting with every " +
                    "jump), where the Liouvillian has 4^N = {2} columns. The commutator with H on each span has " +
                    "nullity {3} (near end, ker L) and {4} (far end, ker(L + 2 sigma)), the smaller over two " +
                    "primes, each an upper bound on the rational count.",
                    r.DarkStrings, r.LitStrings, BigInteger.Pow(4, _n), r.NearUpper, r.FarUpper));

            yield return new InspectableNode("exact lower bounds, and the colourings",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} dark strings commute with H and {1} lit ones do; single strings commuting with H are " +
                    "exact elements, so these are lower bounds with no prime in them. The lit ones are the " +
                    "colourings: {2}. Multiplying by one colouring carries the first set onto the second, which " +
                    "is why the two bounds are equal whenever a colouring exists.",
                    r.NearLower, r.FarLower, r.Colourings.Count == 0 ? "none" : string.Join(", ", r.Colourings)));

            yield return new InspectableNode("the odd word (section (f5))",
                summary: r.FarLower > 0
                    ? "Not read: a colouring certifies the palindrome, and then every word with an odd number of jump " +
                      "letters is traceless."
                    : r.Word is null
                        ? $"Every Tr(H^k A_i) with k <= {MaxWordPower} vanishes. That decides nothing: a traceless " +
                          "budget is not a certificate of the palindrome."
                        : string.Format(CultureInfo.InvariantCulture,
                            "{0} has trace {1} + {2} i, exactly, over the Gaussian integers (H scaled to bonds {3}, " +
                            "fields {4}). An invertible element of the far space would commute with H and flip the " +
                            "jump, making this trace vanish, so no palindrome exists at any positive rates.",
                            r.Word, r.WordTrace.Re, r.WordTrace.Im, Bond, Field));

            yield return new InspectableNode("the verdict, and what decided it",
                summary: $"{r.Verdict}: " + (r.Verdict switch
                {
                    Decision.PalindromeByColour => "a colouring, an exact certificate.",
                    Decision.BrokenByWord => "an odd word with a nonzero trace, an exact certificate.",
                    Decision.BrokenByCount => "the far upper bound lies below a near lower bound, exact.",
                    Decision.PalindromeByElement => "a lifted far vector squares to a nonzero multiple of 1, an exact invertible element.",
                    Decision.PalindromeByCount => "the far end's lower bound with the lifted, exactly checked kernel vectors meets the near end's upper bound, and Lemma 3 puts the far end under the near one, exact.",
                    Decision.PalindromeByRank => "no exact reading applies, and the two upper bounds agree: modular evidence.",
                    Decision.BrokenByRank => "no exact reading applies, and the far upper bound is below the near one: modular evidence.",
                    Decision.Undecided => "no exact reading applies, and the far upper bound is above the near one, which Lemma 3 rules out for the rational counts: the primes misread, and the ranks decide nothing.",
                    _ => throw new InvalidOperationException($"unnamed decision {r.Verdict}"),
                }));

            yield return new InspectableNode("the kernels, lifted from GF(p)",
                summary: !_lift
                    ? "Not lifted in this reading (liftKernels: false)."
                    : !LeftToTheLift(r.FarLower, r.Word is not null, r.FarUpper, r.NearLower)
                    ? "Not lifted on this row: a colouring, an odd word or the single-string counts decided it first."
                    : r.DarkStrings > MaxLiftColumns || r.LitStrings > MaxLiftColumns
                    ? $"Not lifted on this row: its spans hold {r.DarkStrings} strings, past the {MaxLiftColumns} the lift takes."
                    : string.Format(CultureInfo.InvariantCulture,
                        "Where no colouring, no word and no single-string count decided, each end's kernel basis is " +
                        "lifted to the integers by rational reconstruction, on spans of at most {5} strings, {6}, and " +
                        "every vector kept only if it commutes with H exactly; with the kept vectors " +
                        "counted in, and at the near end a far vector's square that is not a multiple of 1, the exact " +
                        "lower bounds are {0} at the near end and {1} at the far end, against the upper bounds {2} " +
                        "and {3}.{4}",
                        r.NearLifted, r.FarLifted, r.NearUpper, r.FarUpper,
                        r.FarElement is null ? ""
                            : Math.Min(r.NearUpper, r.FarUpper) == 1 ? $" The far end's one vector is {r.FarElement}."
                            : $" A far vector that certifies is {r.FarElement}.", MaxLiftColumns,
                        _liftPrimes == 1 ? "at the first prime alone"
                            : "at one prime and, where a vector does not pass there, over further primes combined by " +
                              $"the Chinese remainder theorem, reading up to {_liftPrimes} primes in all"));

            yield return new InspectableNode("the dense witness, beside this one",
                summary: MeetTheDenseWitness(r));

            yield return new InspectableNode("the canonical row, and a break beside it",
                summary: BuildComparisonRow());

            yield return new InspectableNode("what this witness does NOT decide",
                summary: "Rows no exact reading decides: lifting can fall short (an entry past the reconstruction " +
                         "bound of the primes combined, a lifted vector that fails the exact check, a coefficient too large " +
                         $"to hold, a span past {MaxLiftColumns} strings), and both primes of the upper bounds can read a bound too " +
                         "large; there the verdict is a rank reading, or Undecided, and exhibiting an element is a separate " +
                         "construction, done for the census in simulations/anticommuting_sum_census.py and in " +
                         "compute/MirrorWorld/EndCount.cs, whose verdict reads the element its grammar builds " +
                         "(GrammarElement, PalindromeByGrammar) on some rows this witness leaves to the ranks, among them " +
                         "the ZZ chain of six with fields Y, X, Z on sites 0 to 2 and X light on site 0 that this witness's tests pin. A lifted far vector whose square is not a " +
                         "multiple of 1 is not thereby singular, and an invertible combination of lifted vectors is " +
                         "not looked for: the element read is a lifted vector squaring to a nonzero multiple of 1. " +
                         "Nor jumps that are not Pauli " +
                         "strings, where conjugation does not act diagonally on strings. The guards on N and on the " +
                         "span are the cost of enumeration and carry no physics.");
        }
    }

    /// <summary>Both verdicts at this N, side by side, so that a witness that had lost the ability to
    /// report a break would be visible rather than silently reassuring.</summary>
    private string BuildComparisonRow()
    {
        var canonical = new PalindromeStringSpanWitness(_n).Read();
        var broken = new PalindromeStringSpanWitness(_n, new string('Z', _n), "Z" + new string('.', _n - 1)).Read();
        return string.Format(CultureInfo.InvariantCulture,
            "Canonical Heisenberg chain, Z on every site, no field: near {0}, far {1} (N + 1 = {2}), {3}. Beside it " +
            "the SAME dephasing with one Z field on site 0: near {4}, far {5}, {6}{7}. The near end does not move " +
            "and the far one empties; both readings come from the same routine, so the second is the falsifier " +
            "the first would otherwise lack.",
            canonical.NearUpper, canonical.FarUpper, PalindromeTwoEndCountClaim.CanonicalChainCount(_n), canonical.Verdict,
            broken.NearUpper, broken.FarUpper, broken.Verdict,
            broken.Word is null ? "" : $" by the word {broken.Word}");
    }

    private string MeetTheDenseWitness(Reading r)
    {
        if (_bonds != "XYZ")
            return "Not run: twoend builds the Heisenberg bond only, and this row carries " + BondName(_bonds) + ".";
        if (_n > PalindromeTwoEndCountWitness.MaxN)
            return string.Format(CultureInfo.InvariantCulture,
                "Not run: N = {0} is past the dense witness's MaxN = {1}, which is the point of this route.",
                _n, PalindromeTwoEndCountWitness.MaxN);
        var dense = new PalindromeTwoEndCountWitness(_n, _deph, _field, _topology).Read();
        bool meet = dense.NearCount == r.NearUpper && dense.FarCount == r.FarUpper;
        return string.Format(CultureInfo.InvariantCulture,
            "twoend ranks L on 4^N columns and reads dim ker L = {0}, dim ker(L + 2 sigma) = {1}; the string route " +
            "reads {2} and {3}. {4} The two share no construction: one builds L and never a span, the other " +
            "builds spans and never L.",
            dense.NearCount, dense.FarCount, r.NearUpper, r.FarUpper,
            meet ? "They meet." : "THEY DO NOT MEET, READ IT.");
    }
}
