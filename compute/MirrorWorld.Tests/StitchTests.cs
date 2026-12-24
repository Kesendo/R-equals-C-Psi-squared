using System.Numerics;
using MirrorWorld;
using static MirrorWorld.LetterCube;

namespace MirrorWorldTests;

// From-below guard for the stitch (built 2026-11-10). A reading is judged by a route that never sees its equations:
// H built densely as Kronecker products of the Pauli matrices in Gaussian integers, and (★) H_x̄ȳ·d_y = d_x·H_xy checked
// entry by entry, cross-multiplied, at the reading's own rational point. Every yes it gives on the first census is asked
// of the end count; its every-N reading is held against the fixed-N solve past the window; the explicit Clifford of the
// first residue is checked as a matrix.
public class StitchTests
{
    static readonly Gauss[,] Zm = LetterMatrix('Z');

    static Theodolite.Cell Bond(params (string Letters, long C)[] terms)
        => new(new[] { (Zm, 1L) }, null, terms.Select(t => (t.Letters, new[] { 0, 1 }, t.C)));

    [Fact]
    public void The_Stitch_Owns_The_Stitch_And_The_Window_And_Inherits_The_Theodolite()
    {
        var stitch = new Stitch(new Theodolite(new LetterCube(new World())));
        Assert.Equal(new[] { "stitch", "window" }, stitch.Own);
        Assert.Equal(new[] { "letters", "reading", "every N", "coordinates", "height", "step", "arrow", "moves", "x", "y", "z" },
            stitch.Inherited);
    }

    // The sieve's first residue read for every N: the ring from three sites on, the chain at none of N = 2..5 and at no N
    // from the window on; and the reading's rational point satisfies (★) on the dense H of every ring N = 3..8.
    [Fact]
    public void The_Ring_Residue_Is_Read_For_Every_N_And_The_Chain_Is_Not()
    {
        foreach (var cell in new[] { Bond(("XZ", 1), ("ZY", 1)), Bond(("XZ", 1), ("ZY", -1), ("ZZ", 1)), Bond(("YZ", 1), ("ZX", 1)) })
        {
            var ring = Stitch.EveryN(cell, ring: true)!;
            Assert.NotNull(ring.Bulk);
            Assert.Equal(6, ring.Window);
            Assert.Equal(new[] { 3, 4, 5 }, ring.Small);
            var chain = Stitch.EveryN(cell, ring: false)!;
            Assert.Null(chain.Bulk);
            Assert.DoesNotContain(chain.Small, n => n >= 3);
            for (int n = 3; n <= 8; n++)
            {
                var red = Stitch.At(cell, n, ring: true);
                Assert.NotNull(red);
                var sol = Binomials.RationalSolution(red!);
                Assert.NotNull(sol);
                Assert.True(SatisfiesStar(cell.Normalized().Ring(n), sol!), $"N = {n}");
            }
        }
    }

    // The explicit carrier of the residue, W = X^⊗N·D with d_x = (s·i)^|x|·(−1)^(Σ x_l x_(l+1)) round the ring (S^⊗N·∏ CZ,
    // S† for s = −1), commutes with the dense H of XZ + s·ZY + u·ZZ on every ring N = 3..8, exactly; on the chain the same
    // D (the wrap pair left out) does not.
    [Fact]
    public void The_Residue_Is_Carried_By_X_Times_S_Times_CZ_On_Every_Ring_Bond()
    {
        foreach (long s in new[] { 1L, -1L })
            foreach (long u in new[] { 0L, 1L, -1L })
            {
                var cell = Bond(("XZ", 1), ("ZY", s), ("ZZ", u));
                for (int n = 3; n <= 8; n++)
                {
                    var unit = new Gauss(0, s);
                    Gauss D(ulong x, bool ring)
                    {
                        var d = Gauss.One;
                        for (int l = 0; l < n; l++) if (((x >> l) & 1) == 1) d = d * unit;
                        for (int l = 0; l < (ring ? n : n - 1); l++)
                            if (((x >> l) & 1) == 1 && ((x >> ((l + 1) % n)) & 1) == 1) d = -d;
                        return d;
                    }
                    Assert.True(CommutesWithXTimesDiagonal(cell.Normalized().Ring(n), x => D(x, true)), $"ring, s = {s}, u = {u}, N = {n}");
                    Assert.False(CommutesWithXTimesDiagonal(cell.Normalized().Chain(n), x => D(x, false)), $"chain, s = {s}, u = {u}, N = {n}");
                }
            }
    }

    // Every yes of the stitch on the first census, ring and chain, N = 3..5, is a yes of the end count, exactly.
    [Fact]
    public void Every_Yes_Of_The_Stitch_Is_A_Yes_Of_The_End_Count()
    {
        int yes = 0;
        foreach (var (name, cell) in Sieve.BondFamily(3, "Z"))
        {
            var norm = cell.Normalized();
            for (int n = 3; n <= 5; n++)
                foreach (bool ring in new[] { true, false })
                {
                    if (Stitch.At(norm, n, ring) is null) continue;
                    var v = Sieve.Count(ring ? norm.Ring(n) : norm.Chain(n)).Verdict();
                    Assert.True(EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"{name}, {(ring ? "ring" : "chain")} N = {n}: {v}");
                    yes++;
                }
        }
        Assert.Equal(881, yes);                                          // measured: ring and chain, N = 3..5
    }

    // Every no of the stitch on the first census, ring and chain, N = 3..5, is an exact no of the end count.
    [Fact]
    public void Every_No_Of_The_Stitch_Is_A_No_Of_The_End_Count()
    {
        int no = 0;
        foreach (var (name, cell) in Sieve.BondFamily(3, "Z"))
            foreach (bool ring in new[] { true, false })
            {
                var reach = Stitch.EveryN(cell, ring)!;
                for (int n = 3; n <= 5; n++)
                {
                    if (!reach.Breaks(n)) continue;
                    var v = Sieve.Count(ring ? cell.Normalized().Ring(n) : cell.Normalized().Chain(n)).Verdict();
                    Assert.True(!EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"{name}, {(ring ? "ring" : "chain")} N = {n}: {v}");
                    no++;
                }
            }
        Assert.Equal(1508, no);                                          // measured
    }

    // The local holonomy: the residue's chain breaks at its end, the square of the first two single flips carrying −1, from
    // three sites on, and its ring has no bad cycle in any region up to the cap (it pairs); Heisenberg has none on
    // either; XX + XY breaks on a region of three sites, two overlapping bond flips, on the chain and in the ring's bulk,
    // so from the smallest ring on, and the end count agrees at N = 3, 4.
    [Fact]
    public void The_Local_Holonomy_Finds_The_Chain_End_And_The_Bulk_Square()
    {
        Assert.Equal(((int?)3, (int?)null), Stitch.LocalHolonomy(Bond(("XZ", 1), ("ZY", 1))));
        Assert.Equal(((int?)null, (int?)null), Stitch.LocalHolonomy(Bond(("XX", 1), ("YY", 1), ("ZZ", 1))));
        var hard = Stitch.LocalHolonomy(Bond(("XX", 1), ("XY", 1)));
        Assert.Equal(3, hard.Chain);
        Assert.Equal(3, hard.Ring);
        for (int n = 3; n <= 4; n++)
            Assert.False(EndCount.IsPalindrome(Sieve.Count(Bond(("XX", 1), ("XY", 1)).Normalized().Ring(n)).Verdict()));
    }

    // A cycle no square or triangle carries: on +XIY+XXX (three-site windows) no square of two flip sets and no triangle
    // has holonomy ≠ 1 on any region (measured), and the 208 ring cells of the window family it stands for are broken at
    // every N read without one; a region of five sites in the bulk holds a longer cycle that does not close, so every
    // chain and every ring of N ≥ 5 breaks, and the end count agrees at N = 5, 6 on both.
    [Fact]
    public void A_Region_Of_Five_Sites_Breaks_A_Cell_No_Square_Or_Triangle_Breaks()
    {
        var cell = Sieve.WindowFamily(2, "Z").Single(c => c.Name == "+XIY+XXX").Cell;
        Assert.Equal(((int?)5, (int?)5), Stitch.LocalHolonomy(cell));
        var norm = cell.Normalized();
        for (int n = 5; n <= 6; n++)
            foreach (var setting in new[] { norm.Chain(n), norm.Ring(n) })
            {
                var v = Sieve.Count(setting).Verdict();
                Assert.True(!EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"N = {n}: {v}");
            }
    }

    // The local no against an exact walk of its own (RunBreaks): the terms laid out template by template, every entry a
    // product of letter-matrix entries, the potential an exact Gaussian fraction where the reader carries it modulo a
    // prime. On the bond cells, every sixtieth window cell and ten cells with their mirror images, over the runs of up to
    // six sites, or up to the reader's thresholds where those are longer (a run has at most twelve): the chain's threshold
    // is the first r at which the run at the left or at the right end breaks, and the bulk's run breaks no earlier. The ring
    // has a threshold exactly where the bulk's run breaks, and that run breaks on the ring itself too, the windows laid
    // round it, at the threshold and the next two lengths; one ring below the threshold it may close, a window reaching the
    // run the long way round. Among the cells are ones where one end alone breaks first. The ten cells' thresholds are
    // written down, since a reader that says nothing past six sites would pass the walk, and so would one that says it too
    // late on the ring; the last of them flips two sites at most in a window of three, which brings the ring's down to four.
    [Fact]
    public void The_Local_No_Is_An_Exact_Walk_Over_The_Runs()
    {
        static (string, long)[] Of(Theodolite.Cell cell) => cell.Fields.Select(f => (f.Letter.ToString(), f.Coefficient))
            .Concat(cell.Windows.Select(w => (w.Letters, w.Coefficient))).ToArray();
        var written = new ((string, long)[] Terms, (int?, int?) Breaks)[]
        {
            (new[] { ("YZX", -1L), ("XZX", -1), ("XXZ", 1) }, (3, 5)), (new[] { ("XIYZ", -1L), ("YIIX", -1), ("ZIXY", -1) }, (4, 7)),
            (new[] { ("ZIX", 1L), ("XZZ", 1), ("ZIX", 1) }, (5, 5)), (new[] { ("ZIZY", -1L), ("XXYX", 1), ("YIIY", 1) }, (6, 7)),
            (new[] { ("ZXIYY", 1L), ("XIIXX", -1), ("YYIZY", -1) }, (7, 9)), (new[] { ("ZZIYZ", 1L), ("XZZIZ", -1), ("YIIXY", -1) }, (8, 9)),
            (new[] { ("YIYYX", -1L), ("ZIIIX", 1) }, (9, 9)), (new[] { ("YYIIYZ", 1L), ("YXIXIX", 1) }, (11, 11)),
            (new[] { ("XXIYIIX", 1L), ("XIIZIXZ", 1) }, (12, 13)), (new[] { ("XIZ", 1L), ("XXZ", 1), ("XYZ", 1) }, (4, 4)),
        };
        static (string, long)[] Mirrored((string, long)[] terms) => terms.Select(t => (new string(t.Item1.Reverse().ToArray()), t.Item2)).ToArray();
        foreach (var (terms, breaks) in written)
        {
            Assert.Equal(breaks, Stitch.LocalHolonomy(Templates(terms)));
            Assert.Equal(breaks, Stitch.LocalHolonomy(Templates(Mirrored(terms))));
        }
        var cells = Sieve.BondFamily(3, "Z").Concat(Sieve.WindowFamily(3, "Z").Where((_, i) => i % 60 == 0)).Select(c => Of(c.Cell))
            .Concat(written.Select(c => c.Terms)).Concat(written.Select(c => Mirrored(c.Terms)));
        int left = 0, right = 0, broken = 0, closes = 0;
        foreach (var terms in cells)
        {
            string name = string.Join(" ", terms.Select(t => $"{t.Item2}·{t.Item1}"));
            var (chain, ring) = Stitch.LocalHolonomy(Templates(terms));
            int span = terms.Max(t => t.Item1.Length), upTo = Math.Max(6, Math.Min(Stitch.MaxHolonomySites, Math.Max(chain ?? 0, ring ?? 0)));
            int? First(Func<int, int> at) => Enumerable.Range(1, upTo).Cast<int?>()
                .FirstOrDefault(r => RunBreaks(terms, r!.Value + 2 * (span - 1), ring: false, at(r.Value), r.Value));
            int? l = First(r => 0), rr = First(r => 2 * (span - 1)), bulk = First(r => span - 1);
            int? end = l is int a && !(rr <= a) ? a : rr;
            Assert.True(chain == end, $"{name}: the reader's chain threshold {chain}, the walk's {end}");
            Assert.True(bulk is null || end <= bulk, $"{name}: the bulk breaks at {bulk}, the ends at {end}");
            if (l != rr) { if (l == end) left++; else right++; }
            Assert.True((bulk is null) == (ring is null), $"{name}: the bulk's run breaks at {bulk}, the reader's ring threshold is {ring}");
            if (bulk is not int b) continue;
            for (int n = ring!.Value; n <= ring + 2; n++)
                Assert.True(RunBreaks(terms, n, ring: true, 0, b), $"{name}: the bulk's run closes on the ring of {n} sites, the reader's threshold is {ring}");
            broken++;
            if (ring > Math.Max(Math.Max(3, span), b) && !RunBreaks(terms, ring.Value - 1, ring: true, 0, b)) closes++;
        }
        Assert.True(left > 0 && right > 0 && broken > 300 && closes > 0, $"left {left}, right {right}, broken {broken}, closes {closes}");
    }

    // Whether the run of r sites from lo breaks on a chain or a ring of n: its vertices the configurations v of the run, the
    // other bits 0, an edge v - v^F for every flip set F all of whose terms lie in the run, d_(v^F)/d_v = <v|H|v^F>/<v̄|H|v̄^F>
    static bool RunBreaks((string Letters, long C)[] terms, int n, bool ring, int lo, int r)
    {
        var placed = new List<(int Flip, int[] Sites, string Letters, long C)>();
        foreach (var (letters, c) in terms)
            for (int s = 0; s < (ring ? n : n - letters.Length + 1); s++)
            {
                var sites = Enumerable.Range(0, letters.Length).Select(i => (s + i) % n).ToArray();
                placed.Add((sites.Where((_, i) => letters[i] is 'X' or 'Y').Sum(site => 1 << site), sites, letters, c));
            }
        int all = (1 << n) - 1;
        var edges = placed.Where(p => p.Flip != 0).GroupBy(p => p.Flip).Where(g => g.All(p => p.Sites.All(site => site >= lo && site < lo + r))).ToList();
        static GaussBig Entry(IEnumerable<(int Flip, int[] Sites, string Letters, long C)> on, int row, int col)
        {
            var sum = GaussBig.Of(0);
            foreach (var t in on)
            {
                var amp = GaussBig.Of(t.C);
                for (int i = 0; i < t.Sites.Length; i++)
                    amp *= GaussBig.Of(LetterMatrix(t.Letters[i])[(row >> t.Sites[i]) & 1, (col >> t.Sites[i]) & 1]);
                sum += amp;
            }
            return sum;
        }
        var d = new Dictionary<int, (GaussBig Num, GaussBig Den)>();
        for (int k = 0; k < 1 << r; k++)
        {
            if (!d.TryAdd(k << lo, (GaussBig.One, GaussBig.One))) continue;
            var queue = new Queue<int>(new[] { k << lo });
            while (queue.TryDequeue(out int v))
                foreach (var g in edges)
                {
                    int w = v ^ g.Key;
                    var (a, b) = (Entry(g, v, w), Entry(g, all ^ v, all ^ w));
                    if (a.Norm != b.Norm) return true;
                    if (a.IsZero) continue;
                    var (num, den) = (d[v].Num * a, d[v].Den * b);
                    if (d.TryAdd(w, (num, den))) queue.Enqueue(w);
                    else if (num * d[w].Den != d[w].Num * den) return true;
                }
        }
        return false;
    }

    // The free chain on its first residue: X·(X ± Y)·X has one flip shape {0, 1, 2} and an edge that never vanishes, the
    // middle bit read at the middle of the flip set, so every square closes, and with both templates of width three and a
    // flipping letter at each end every flip set carries the translated strings at the ends as well: the chain pairs at
    // every N ≥ 3 (the end count agrees at 3 to 9). On the ring the translates of 1 + x + x² are dependent exactly when 3 | N: the reading is
    // silent there, and that is where the end count breaks (N = 6, 9), with the cell pairing at N = 8, 10 that the
    // reading holds from eight sites on. Its neighbours read the end of the flip set, a square does not close, and the free chain is silent:
    // XX·(X + Y) and X·I·(X + Y).
    [Fact]
    public void The_Free_Chain_Reads_The_Middle_Of_The_Flip_Set_And_The_Ring_Off_Three()
    {
        var family = Sieve.WindowFamily(2, "Z").ToDictionary(c => c.Name, c => c.Cell);
        foreach (var name in new[] { "+XXX+XYX", "+XXY-XYY", "+YXY+YYY" })
        {
            var norm = family[name].Normalized();
            var chain = Stitch.FreeEveryN(norm, ring: false)!;
            Assert.Equal((3, 0), (chain.From, chain.Moduli.Count));
            for (int n = 3; n <= 9; n++)
            {
                var v = Sieve.Count(norm.Chain(n)).Verdict();
                Assert.True(EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"{name}, chain N = {n}: {v}");
            }
            var ring = Stitch.FreeEveryN(norm, ring: true)!;
            Assert.Equal(8, ring.From);
            Assert.Equal(new[] { 3 }, ring.Moduli);
            Assert.True(ring.Reads(8) && ring.Reads(10) && !ring.Reads(9) && !ring.Reads(12));
            foreach (int n in new[] { 8, 10 })
                Assert.True(EndCount.IsPalindrome(Sieve.Count(norm.Ring(n)).Verdict()));
            foreach (int n in new[] { 6, 9 })
                Assert.False(EndCount.IsPalindrome(Sieve.Count(norm.Ring(n)).Verdict()));
        }
        foreach (var name in new[] { "+XXX+XXY", "+XIX+XIY" })
            Assert.Null(Stitch.FreeEveryN(family[name], ring: false));
    }

    // Every yes of the free chain on the window family (three-site templates, k = 2), chain N from its From to 8, is an
    // exact palindrome of the end count.
    [Fact]
    public void Every_Yes_Of_The_Free_Chain_Is_A_Yes_Of_The_End_Count()
    {
        int yes = 0;
        foreach (var (name, cell) in Sieve.WindowFamily(2, "Z"))
        {
            var norm = cell.Normalized();
            if (Stitch.FreeEveryN(norm, ring: false) is not { } free) continue;
            for (int n = free.From; n <= 8; n++)
            {
                var v = Sieve.Count(norm.Chain(n)).Verdict();
                Assert.True(EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"{name}, N = {n}: {v}");
                yes++;
            }
        }
        Assert.Equal(648, yes);                                          // measured
    }

    // Past the window the every-N reading and the fixed-N solve agree, on cells it reads and cells it does not; the window
    // itself and one site past it are what EveryN solved and checked, so window + 2 is the new evidence.
    [Fact]
    public void Past_The_Window_The_Every_N_Reading_Is_The_Fixed_N_Solve()
    {
        foreach (var cell in new[] { Bond(("XZ", 1), ("ZY", 1)), Bond(("XX", 1), ("YY", 1), ("ZZ", 1)), Bond(("XX", 1), ("XY", 1)),
                                     Bond(("XZ", 1), ("YZ", 1), ("ZX", 1)) })
            foreach (bool ring in new[] { true, false })
            {
                var reach = Stitch.EveryN(cell, ring)!;
                for (int n = reach.Window; n <= reach.Window + 2; n++)
                    Assert.Equal(reach.Reads(n), Stitch.At(cell, n, ring) is not null);
            }
    }

    // Unequal moduli are the stitch's no: an X field of 3 with XZ + ZX gives single-flip ratios H_xy/H_x̄ȳ of 5, 1 and
    // 1/5, an edge whose two entries differ in modulus, so condition (i) of Theorem 2 fails. The equation set of each
    // ring N = 4..6 answers Breaks, where the end count breaks the cell exactly too; the local no finds such an edge on a
    // run of three sites, so the every-N reading breaks every ring from three sites on.
    [Fact]
    public void Unequal_Moduli_On_An_Edge_Are_The_Stitchs_No()
    {
        var cell = new Theodolite.Cell(new[] { (Zm, 1L) }, new[] { ('X', 3L) },
            new[] { ("XZ", new[] { 0, 1 }, 1L), ("ZX", new[] { 0, 1 }, 1L) });
        for (int n = 4; n <= 6; n++)
        {
            Assert.Equal(Stitch.Answer.Breaks, Stitch.Decide(cell, n, ring: true));
            Assert.Null(Stitch.At(cell, n, ring: true));
            var v = Sieve.Count(cell.Normalized().Ring(n)).Verdict();
            Assert.True(!EndCount.IsPalindrome(v) && EndCount.IsExact(v), $"N = {n}: {v}");
        }
        Assert.Equal(3, Stitch.LocalHolonomy(cell).Ring);
        var reach = Stitch.EveryN(cell, ring: true)!;
        Assert.Equal((3, (object?)null), (reach.BreaksFrom, (object?)reach.Bulk));
    }

    // The free chain compares the moduli of an edge's two entries exactly: X·(X + Y)·X with both coefficients 2^40, whose
    // squared moduli pass the 64-bit integers, reads on the chain and the ring as at 1. In a build that checks integer
    // overflow (dotnet build with -p:CheckForOverflowUnderflow=true and --no-incremental, then dotnet test --no-build), a
    // comparison in 64-bit integers throws here; in an ordinary build equal moduli wrap alike, so this cell tells an
    // exact comparison from a wrapping one only there.
    [Fact]
    public void The_Free_Chain_Reads_At_Large_Coefficients_As_At_One()
    {
        static Theodolite.Cell Scaled(long k)
            => new(new[] { (Zm, 1L) }, null, new[] { ("XXX", new[] { 0, 1, 2 }, k), ("XYX", new[] { 0, 1, 2 }, k) });
        foreach (bool ring in new[] { false, true })
        {
            var one = Stitch.FreeEveryN(Scaled(1), ring)!;
            var big = Stitch.FreeEveryN(Scaled(1L << 40), ring)!;
            Assert.Equal((one.From, string.Join(",", one.Moduli)), (big.From, string.Join(",", big.Moduli)));
        }
    }

    [Fact]
    public void Jumps_Other_Than_Z_On_Every_Site_And_Windows_Past_The_Cap_Are_Not_Read()
    {
        var three = new Theodolite.Cell(new[] { (Zm, 1L) }, null, new[] { ("XZX", new[] { 0, 1, 2 }, 1L) });
        Assert.Equal(14, Stitch.EveryN(three, ring: false)!.Window);    // chain window 2·(3·3 − 2), under the cap
        var wide = new Theodolite.Cell(new[] { (Zm, 1L) }, null, new[] { ("XZZX", new[] { 0, 1, 2, 3 }, 1L) });
        var past = Stitch.EveryN(wide, ring: false)!;                   // chain window 20 > 16: the local no alone
        Assert.Null(past.Bulk);
        Assert.Empty(past.Small);
        Assert.Equal(12, Stitch.EveryN(wide, ring: true)!.Window);     // ring window 3·4, under the cap: read in full
        var lossy = new Theodolite.Cell(new[] { (Lowering, 1L) }, null, new[] { ("XX", new[] { 0, 1 }, 1L) });
        Assert.Null(Stitch.EveryN(lossy, ring: true));
        var xJump = new Theodolite.Cell(new[] { (LetterMatrix('X'), 1L) }, null, new[] { ("XZ", new[] { 0, 1 }, 1L), ("ZY", new[] { 0, 1 }, 1L) });
        Assert.Null(Stitch.At(xJump, 4, ring: true));
    }

    // ---- the dense route: H as Kronecker products of Pauli matrices, site 0 the lowest bit ----

    static Gauss[,] Dense(Theodolite.Setting s)
    {
        int dim = 1 << s.N;
        var h = new Gauss[dim, dim];
        foreach (var (term, c) in s.H)
            for (int col = 0; col < dim; col++)
            {
                // the column |col> through each site's letter matrix
                int row = 0;
                var amp = Gauss.One;
                for (int l = 0; l < s.N; l++)
                {
                    var m = LetterMatrix(term.Letter(l));
                    int b = (col >> l) & 1;
                    int r = m[0, b].IsZero ? 1 : 0;
                    amp = amp * m[r, b];
                    row |= r << l;
                }
                h[row, col] = h[row, col] + c * amp;
            }
        return h;
    }

    // (★) H_x̄ȳ·d_y = d_x·H_xy for all x, y, with d_x the product of the solution's factors, cross-multiplied; the pair
    // factors at offset 1 only, so for cells of span 2
    static bool SatisfiesStar(Theodolite.Setting s, IReadOnlyDictionary<string, (GaussBig Num, GaussBig Den)> sol)
    {
        int n = s.N, dim = 1 << n, all = dim - 1;
        var h = Dense(s);
        (GaussBig Num, GaussBig Den) D(int x)
        {
            var num = GaussBig.One; var den = GaussBig.One;
            void Times(string u) { var (a, b) = sol[u]; num *= a; den *= b; }
            for (int l = 0; l < n; l++) Times($"a{(x >> l) & 1}");
            for (int l = 0; l < n; l++) Times($"b1_{(x >> l) & 1}{(x >> ((l + 1) % n)) & 1}");
            return (num, den);
        }
        var d = Enumerable.Range(0, dim).Select(D).ToArray();
        for (int x = 0; x < dim; x++)
            for (int y = 0; y < dim; y++)
            {
                var left = GaussBig.Of(h[all ^ x, all ^ y]) * d[y].Num * d[x].Den;
                var right = GaussBig.Of(h[x, y]) * d[x].Num * d[y].Den;
                if (left != right) return false;
            }
        return true;
    }

    // W = X^⊗N·D against the dense H: W·H = H·W entry by entry
    static bool CommutesWithXTimesDiagonal(Theodolite.Setting s, Func<ulong, Gauss> d)
    {
        int dim = 1 << s.N, all = dim - 1;
        var h = Dense(s);
        // W = X^N·D sends |y> to d_y·|ȳ>, so (W·H)_(x̄, y) = d_x·H_xy and (H·W)_(x̄, y) = H_(x̄, ȳ)·d_y
        for (int x = 0; x < dim; x++)
            for (int y = 0; y < dim; y++)
                if (d((ulong)x) * h[x, y] != h[all ^ x, all ^ y] * d((ulong)y)) return false;
        return true;
    }

    static Theodolite.Cell Templates(params (string Letters, long C)[] terms)
        => new(new[] { (Zm, 1L) }, null, terms.Select(t => (t.Letters, Enumerable.Range(0, t.Letters.Length).ToArray(), t.C)));

    // The ring laws adopted from F173 (docs/proofs/PROOF_SIGNED_MASK_BALANCE.md, Theorem D and Corollary E2), each held
    // against its closed pattern from the guard to N = 63 and against the end count, exactly, on the rings of 5 to 8 sites;
    // a cell whose flip set vanishes somewhere (XX + YY) has none of F173's, and is Theorem 8's (hopping, pairing on every ring).
    [Fact]
    public void The_Ring_Laws_Of_F173_Read_Every_N_And_Agree_With_The_End_Count()
    {
        var cases = new (Theodolite.Cell Cell, string Kind, Func<int, bool> Pattern)[]
        {
            (Templates(("XXX", 1), ("XYX", 1)), "Corollary E2", n => n % 3 != 0),             // the middle site read, h = 1 + x + x² at 3 | N
            (Templates(("XXZ", 1), ("XZY", 1)), "Theorem D", n => n % 2 == 0),                // v = 1, 2; XXZ odd: pairs where 2^v₂(N) > 1
            (Templates(("XX", 1), ("XIY", 1)), "Theorem D", n => false),                       // the greater valuation's sign odd
            (Templates(("XX", 1), ("XY", 1), ("YX", -1), ("YY", -1)), "Corollary E2", n => n % 2 == 0),   // (X − Y)⊗(X + Y), the ordering term
            (Templates(("XIY", 1), ("XZX", 1)), "Corollary E2", n => n % 4 == 0),             // two strings of one sign, (1 + x)²
            (Templates(("XXX", 1), ("YYY", 1)), "Corollary E2", n => true),                    // relations at 3 | N, 1 + x not dividing h
        };
        foreach (var (cell, kind, pattern) in cases)
        {
            var law = Stitch.RingLaw(cell);
            Assert.NotNull(law);
            Assert.Contains(kind, law!.Text);
            for (int n = law.Guard; n <= 63; n++) Assert.Equal(pattern(n), law.Pairs(n));
            for (int n = law.Guard; n <= 8; n++)
            {
                var v = Sieve.Count(cell.Normalized().Ring(n)).Verdict();
                Assert.True(EndCount.IsExact(v), $"N = {n}: the end count read by ranks alone");
                Assert.Equal(law.Pairs(n), EndCount.IsPalindrome(v));
            }
        }
        var hop = Stitch.RingLaw(Templates(("XX", 1), ("YY", 1)));
        Assert.Contains("Theorem 8", hop!.Text);
        Assert.True(Enumerable.Range(hop.Guard, 30).All(hop.Pairs));
        // a zero coefficient is no term: XX + 0·XIY is XX, which pairs on every ring
        Assert.True(Enumerable.Range(5, 20).All(n => Stitch.RingLaw(Templates(("XX", 1), ("XIY", 0)))!.Pairs(n)));
        // E2 with the reading asymmetric: X·X·(X + Y) reads its end site, a square does not close, no ring pairs
        var endRead = Stitch.RingLaw(Templates(("XXX", 1), ("XXY", 1)))!;
        Assert.True(Enumerable.Range(endRead.Guard, 20).All(n => !endRead.Pairs(n)));
    }
}
