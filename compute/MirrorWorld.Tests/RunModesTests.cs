using System.Text.RegularExpressions;
using MirrorWorld;

namespace MirrorWorldTests;

// The help list against the dispatch. Program.cs answers a run mode by a chain of top-level ifs, so the modes it
// answers are read off its source: every one has a line in RunModes, and every line names one. A mode answered by two
// branches (carrier: the census, and a setting of one's own) has two lines, so the two are compared as lists, not sets.
// The reading of the source is held too: every line that compares args[0] must have the one form the pattern reads, so
// a branch written another way (an else-if, an alias, a third word, a pattern match) fails here instead of slipping by.
// And the four doors that read a setting line, the sieve's two doors and the letter cube's are run through the program's
// entry point.
public class RunModesTests
{
    static readonly Regex Dispatch = new(
        @"^if \(args\.Length > \d+ && args\[0\] == ""(?<a>[^""]+)""(?: && args\[1\] == ""(?<b>[^""]+)"")?\)$",
        RegexOptions.Multiline);

    static readonly Regex ComparesFirstArgument = new(@"args\[0\]\s*(==|!=|is\b)|args\s+is\s*\[");

    static string ProgramSource()
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir is not null; dir = dir.Parent)
        {
            var path = Path.Combine(dir.FullName, "compute", "MirrorWorld", "Program.cs");
            if (File.Exists(path)) return File.ReadAllText(path).Replace("\r\n", "\n");
        }
        throw new FileNotFoundException("compute/MirrorWorld/Program.cs, searched upward from the test's base directory");
    }

    static List<string> Dispatched(string source) => Dispatch.Matches(source)
        .Select(m => m.Groups["b"].Success ? $"{m.Groups["a"].Value} {m.Groups["b"].Value}" : m.Groups["a"].Value)
        .OrderBy(s => s, StringComparer.Ordinal).ToList();

    static List<string> OtherForms(string source) => source.Split('\n')
        .Where(l => ComparesFirstArgument.IsMatch(l) && !Dispatch.IsMatch(l)).ToList();

    static List<string> Listed() => RunModes.All.Select(m => m.Name).Where(n => n.Length > 0)
        .OrderBy(s => s, StringComparer.Ordinal).ToList();

    [Fact]
    public void Every_Dispatched_Mode_Has_A_Line_And_Every_Line_Names_One()
    {
        var source = ProgramSource();
        Assert.Empty(OtherForms(source));
        var dispatched = Dispatched(source);
        Assert.Contains("sextant decide", dispatched);
        Assert.Equal(2, dispatched.Count(d => d == "carrier"));
        Assert.Equal(dispatched, Listed());
    }

    [Theory]
    [InlineData("if (args.Length > 0 && args[0] == \"nosuchmode\")")]                       // read, but without a line
    [InlineData("else if (args.Length > 0 && args[0] == \"nosuchmode\")")]                  // another form
    [InlineData("if (args.Length > 0 && (args[0] == \"one\" || args[0] == \"two\"))")]      // an alias
    [InlineData("if (args.Length > 2 && args[0] == \"sieve\" && args[1] == \"cells\" && args[2] == \"x\")")]
    [InlineData("    if (args.Length > 0 && args[0] == \"indented\")")]
    [InlineData("if (args is [\"listed\", ..])")]
    public void A_Branch_The_List_Does_Not_Name_Fails_One_Of_The_Two_Checks(string branch)
    {
        // the gate above can fail: each branch, added to the source, breaks the equality or the form check
        var source = ProgramSource() + "\n" + branch + "\n{\n}\n";
        Assert.True(OtherForms(source).Count > 0 || !Dispatched(source).SequenceEqual(Listed()));
    }

    [Fact]
    public void The_Printed_List_Fits_A_Terminal()
    {
        var printed = RunModes.Lines().ToList();
        var wide = printed.Where(l => l.Length > 120).ToList();
        Assert.True(wide.Count == 0, $"lines wider than 120 characters: {string.Join(" | ", wide)}");
        Assert.All(RunModes.All, m => Assert.False(string.IsNullOrWhiteSpace(m.Line)));
        Assert.Equal(RunModes.All.Count, RunModes.All.Select(m => m.Usage).Distinct().Count());
    }

    // The program itself, its entry point called in this process with a mode's arguments: its two streams and its exit
    // code are read back, and the console, the culture and the exit code are put back as they were, also when the call
    // throws. The console and the exit code are the process's, so the capture holds while nothing else writes to the
    // console or sets the exit code meanwhile; nothing in MirrorWorld outside Program.cs, and nothing in these tests, does.
    static readonly object ConsoleLock = new();

    static (string Out, string Err, int Exit) RunProgram(params string[] args)
    {
        lock (ConsoleLock)
        {
            var (stdout, stderr, culture, code) = (Console.Out, Console.Error, System.Globalization.CultureInfo.CurrentCulture, Environment.ExitCode);
            var o = new StringWriter();
            var e = new StringWriter();
            int exit;
            Console.SetOut(o);
            Console.SetError(e);
            Environment.ExitCode = 0;
            try { typeof(Sextant).Assembly.EntryPoint!.Invoke(null, new object[] { args }); }
            finally
            {
                exit = Environment.ExitCode;
                Console.SetOut(stdout);
                Console.SetError(stderr);
                System.Globalization.CultureInfo.CurrentCulture = culture;
                Environment.ExitCode = code;
            }
            return (o.ToString().Replace("\r\n", "\n"), e.ToString().Replace("\r\n", "\n"), exit);
        }
    }

    // The four doors that read a setting line (sextant decide, theodolite read, endcount read, carrier) take its jump
    // strings, the fifth field: each prints what its reader says of the setting with the strings, on a line where the
    // setting without them reads otherwise. The Heisenberg pair under Z light with the jump string XX is ruled out by
    // F158's odd word on XX, where without the string the closure's reflection witnesses it, and sextant decide prints
    // below it the sectors of XX as a second line (left multiplication by XX, about -2 and -4), and none without the
    // string; XX + 2XY + ZZ under loss at (1, 2) with the jump string ZX leaves the theodolite silent in every way,
    // where without it the reflection reads site-local; the splitting ZZ with X and Y light on site 0 and the jump
    // strings ZX and ZY has the carrier ZZ, where without them the far end holds two strings and there is none, and
    // endcount read the one colouring ZZ, where without them it reads two. A jump string that is the identity is
    // refused on the error stream, with the exit code 2.
    [Fact]
    public void Each_Door_That_Reads_A_Setting_Line_Takes_Its_Jump_Strings()
    {
        var withXX = new Sextant.Setting(2, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) }.Select(t => (PauliString.Parse(t.Item1), t.Item2)),
            new[] { (0, LetterCube.LetterMatrix('Z'), 1L), (1, LetterCube.LetterMatrix('Z'), 1L) },
            new[] { (PauliString.Parse("XX"), 1L) });
        var d = Sextant.Decide(withXX);
        Assert.StartsWith("F158, the end count: Tr(H·XX) is not zero, XX a jump on sites 0 and 1;", d.Detail);
        var sectors = Sextant.Sectors(withXX);
        Assert.Equal("rho -> XX·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings "
            + "commuting with XX pairs about -2, on the 8 anticommuting with XX about -4", sectors!.Detail);
        Assert.Equal($"2 XX:1,YY:1,ZZ:1 1,1 Z XX:1  ->  {d.Kind}: {d.Detail}\n    within sectors: {sectors.Detail}\n",
            RunProgram("sextant", "decide", "2", "XX:1,YY:1,ZZ:1", "1,1", "Z", "XX:1").Out);
        var plain = RunProgram("sextant", "decide", "2", "XX:1,YY:1,ZZ:1", "1,1", "Z").Out;
        Assert.StartsWith("2 XX:1,YY:1,ZZ:1 1,1 Z  ->  Witnessed: Reflection:", plain);
        Assert.Single(plain.TrimEnd('\n').Split('\n'));

        Assert.Equal("2 XX:1,XY:2,ZZ:1 1,2 loss ZX:1\n  the Pi-reflection -L - c: silent in every way\n" +
                     "  the reflection -L^dagger - c: silent in every way\n  the copy L: silent in every way\n",
            RunProgram("theodolite", "read", "2", "XX:1,XY:2,ZZ:1", "1,2", "loss", "ZX:1").Out);
        Assert.Contains("  the reflection -L^dagger - c, site-local:\n", RunProgram("theodolite", "read", "2", "XX:1,XY:2,ZZ:1", "1,2", "loss").Out);

        var carrier = RunProgram("carrier", "2", "ZZ:1", "7/11,0/0", "X+Y", "ZX:3,ZY:5").Out;
        Assert.Contains("  the end count's upper bounds: near 1, far 1\n  carrier: 1 strings,", carrier);
        Assert.Contains(" ZZ   (k_Z, k_X, k_Y)", carrier);
        Assert.Contains("  the end count's upper bounds: near 2, far 2\n  no carrier:", RunProgram("carrier", "2", "ZZ:1", "7/11,0/0", "X+Y").Out);
        Assert.Equal("2 ZZ:1 7/11,0/0 X+Y ZX:3,ZY:5\n  jumps XI, YI, ZX, ZY (c = 52): 1 dark string, 1 lit string\n"
            + "  near 1, far 1 (upper bounds; exact lower bounds 1, 1 from single strings, 1, 1 with the lifted kernels); "
            + "PalindromeByColour (exact)\n  colourings: ZZ\n", RunProgram("endcount", "read", "2", "ZZ:1", "7/11,0/0", "X+Y", "ZX:3,ZY:5").Out);
        Assert.EndsWith("  colourings: ZI, ZZ\n", RunProgram("endcount", "read", "2", "ZZ:1", "7/11,0/0", "X+Y").Out);

        var refused = RunProgram("sextant", "decide", "2", "ZZ:1", "1/1,0/0", "X+Y", "II:1");
        Assert.Equal("", refused.Out);
        Assert.StartsWith("2 ZZ:1 1/1,0/0 X+Y II:1: jump string II: the identity is no jump (sextant decide N BONDS RATES [JUMP [STRINGS]]", refused.Err);
        Assert.Equal(2, refused.Exit);
    }

    // endcount read, the end count's door. Per line the jumps as strings with c, the sizes of the two spans, the two
    // ends' bounds and the reading, then for three readings their certificate: the Heisenberg chain of three under Z
    // light, near = far = 4 (F158 (f2): N + 1) with the colourings XXX and YYY; a field along Z, broken by the odd word
    // on ZI, and on site 1 alone, by the word on IZ; the pair under X, Y and Z light, no lit string at all; the path of
    // three sites with Z light in the middle, equal bonds and the fields X on site 0 and Y on site 2 at one magnitude,
    // its lifted far element W. A word on the eleventh of twelve jumps names that jump, not the second followed by a
    // digit; a jump string at rate zero is no jump (with it the pair would read the word on XX); no Hamiltonian under Z
    // light on four sites has sixteen colourings, eight printed. Where the sextant answers through the end count it
    // names the same reading, here the colouring IZ with site 0 unwatched. A jump kind other than a Pauli letter, at
    // any rate and at both doors, a negative rate, a span past the cap (one jump on nine sites, 2^17 strings) at both
    // doors, a line past the carrier's ten sites, and an @FILE that does not exist (here and at sieve cells) are
    // refused on the error stream with the exit code 2, and nothing is printed on the output stream.
    [Fact]
    public void The_End_Counts_Door_Prints_The_Two_Ends_And_The_Reading()
    {
        Assert.Equal("3 XX:1,YY:1,ZZ:1 1,1,1 Z\n  jumps ZII, IZI, IIZ (c = 6): 8 dark strings, 8 lit strings\n"
            + "  near 4, far 4 (upper bounds; exact lower bounds 2, 2 from single strings, 4, 4 with the lifted kernels); PalindromeByColour (exact)\n"
            + "  colourings: XXX, YYY\n", RunProgram("endcount", "read", "3", "XX:1,YY:1,ZZ:1", "1,1,1", "Z").Out);
        Assert.Equal("2 XX:1,YY:1,ZZ:1,Z:-5 1,1 Z\n  jumps ZI, IZ (c = 4): 4 dark strings, 4 lit strings\n"
            + "  near 3, far 1 (upper bounds; exact lower bounds 2, 0 from single strings, 3, 1 with the lifted kernels); BrokenByWord (exact)\n"
            + "  odd word: Tr(H·ZI) = -20\n", RunProgram("endcount", "read", "2", "XX:1,YY:1,ZZ:1,Z:-5", "1,1", "Z").Out);
        Assert.Contains("(c = 12): 1 dark string, 0 lit strings\n  near 1, far 0 (upper bounds;",
            RunProgram("endcount", "read", "2", "XX:1,YY:1,ZZ:1", "1/1/1,1/1/1", "X+Y+Z").Out);
        Assert.EndsWith("PalindromeByElement (exact)\n  far element: W = IXI + YXX + YYX + IYI + XYY - ZYZ - ZXZ + XXY, W·W = 8·I\n",
            RunProgram("endcount", "read", "3", "XX:1,YY:1,ZZ:1,XII:1,IIY:1", "0,1,0", "Z").Out);
        Assert.EndsWith("  odd word: Tr(H·IZ) = -20\n", RunProgram("endcount", "read", "2", "XX:1,YY:1,ZZ:1,IZ:-5", "1,1", "Z").Out);
        Assert.EndsWith("  odd word: Tr(H·IIIIIX) = -320\n",
            RunProgram("endcount", "read", "6", "XX:1,YY:1,ZZ:1,IIIIIX:-5", "1/1,1/1,1/1,1/1,1/1,1/1", "X+Z").Out);
        Assert.EndsWith("PalindromeByColour (exact)\n  colourings: XX, YY\n", RunProgram("endcount", "read", "2", "XX:1,YY:1,ZZ:1", "1,1", "Z", "XX:0").Out);
        Assert.EndsWith("  colourings: XXXX, YXXX, YYXX, XYXX, XYYX, YYYX, YXYX, XXYX, and 8 more\n",
            RunProgram("endcount", "read", "4", "Z:0", "1,1,1,1", "Z").Out);

        var line = new[] { "2", "ZZ:1,XI:1", "0,5", "X" };
        Assert.Contains("PalindromeByColour (exact)\n  colourings: IZ, XY\n", RunProgram(new[] { "endcount", "read" }.Concat(line).ToArray()).Out);
        Assert.Contains("rho -> IZ·rho carries L to -L^dagger - c (PalindromeByColour; c = 10;",
            RunProgram(new[] { "sextant", "decide" }.Concat(line).ToArray()).Out);

        foreach (var (args, message) in new (string[], string)[]
        {
            (new[] { "endcount", "read", "2", "XX:1", "1,1", "loss" }, "jump loss: the end count reads Pauli jumps, X, Y or Z"),
            (new[] { "endcount", "read", "2", "XX:1", "1/0,1/0", "Z+loss" }, "jump loss: the end count reads Pauli jumps, X, Y or Z"),
            (new[] { "carrier", "2", "XX:1", "1,1", "loss" }, "jump loss: the end count reads Pauli jumps, X, Y or Z"),
            (new[] { "endcount", "read", "2", "XX:1", "1,-1", "Z" }, "rates are nonnegative"),
            (new[] { "carrier", "11", "XX:1", "1,1,1,1,1,1,1,1,1,1,1", "Z" }, "the carrier reads up to 10 sites"),
            (new[] { "endcount", "read", "9", "XX:1", "1,0,0,0,0,0,0,0,0", "Z" }, "a span of 2^17 strings exceeds 2^16"),
            (new[] { "carrier", "9", "XX:1", "1,0,0,0,0,0,0,0,0", "Z" }, "a span of 2^17 strings exceeds 2^16"),
            (new[] { "endcount", "read", "@no-such-file.txt" }, "@no-such-file.txt: "),
            (new[] { "sieve", "cells", "4", "@no-such-file.txt" }, "@no-such-file.txt: "),
        })
        {
            var refused = RunProgram(args);
            Assert.Equal((2, ""), (refused.Exit, refused.Out));
            Assert.Contains(message, refused.Err);
        }
    }

    // The theodolite's ceilings at its doors. theodolite read on the Heisenberg chain of three under Z light, every
    // coefficient and rate K, input sum 12K: just below the ceiling it prints the lines it prints at one, the echoed
    // input aside; at K = 2^58 it refuses the setting on the error stream with the exit code 2. sieve cells refuses a
    // cell past the cell's ceiling and a coefficient past the 64-bit integers the same way.
    [Fact]
    public void The_Doors_Refuse_What_Passes_The_Theodolites_Ceilings()
    {
        (string Out, string Err, int Exit) Read(long k) => RunProgram("theodolite", "read", "3", $"XX:{k},YY:{k},ZZ:{k}", $"{k},{k},{k}", "Z");
        static IEnumerable<string> Body(string o) => o.Split('\n').Skip(1);
        var one = Read(1);
        var near = Read(Theodolite.Setting.MaxInputSum / 12);
        Assert.Equal((0, ""), (near.Exit, near.Err));
        Assert.Contains("the Pi-reflection -L - c, site-local:", one.Out);
        Assert.Equal(Body(one.Out), Body(near.Out));
        var past = Read(1L << 58);
        Assert.Equal((2, ""), (past.Exit, past.Out));
        Assert.Contains("passes 4503599627370496", past.Err);
        var cell = RunProgram("sieve", "cells", "4", $"XX:{Theodolite.Cell.MaxInputSum}");
        Assert.Equal(2, cell.Exit);
        Assert.Contains("passes 281474976710656", cell.Err);
        var wide = RunProgram("sieve", "cells", "4", "XX:99999999999999999999");
        Assert.Equal(2, wide.Exit);
        Assert.Contains("lies past the 64-bit integers", wide.Err);
    }

    // sieve cells, the sieve's door for cells of one's own: X·(X + Y)·X under Z light up to N = 9 prints its name with
    // the jumps, then the chain and the ring, each with its verdict, its first N, a letter per N and the readers that
    // reach past the N read (the free chain, and on the ring F173's Corollary E2). From a file, a cell wider than MAXN, which no N reads, is refused
    // on the error stream with the exit code 2 and the line after it is still read. The family mode refuses a TERMS or a
    // MAXN that is no integer, or one past the 32-bit integers, with its usage line and the exit code 2, and prints nothing.
    [Fact]
    public void The_Sieves_Doors_Print_The_Letters_And_Refuse_What_They_Cannot_Read()
    {
        var run = RunProgram("sieve", "cells", "9", "XXX:1,XYX:1", "Z");
        Assert.Equal((0, ""), (run.Exit, run.Err));
        Assert.EndsWith("  XXX:1,XYX:1 (Z)\n    chain Read     N from 3: sFFFFFF, free from 3\n"
            + "    ring  Law      N from 3: PssBPFB, free from 8 off 3 | N, F173 Corollary E2: one flip shape, read through "
            + "gcd(f, x^N + 1), f = 1 + x + x^2, from N = 5, every N decided\n", run.Out);

        string file = Path.Combine(Path.GetTempPath(), $"sieve-cells-{Guid.NewGuid():N}.txt");
        try
        {
            File.WriteAllLines(file, new[] { "XIIIX:1 Z", "XX:1,YY:1,ZZ:1 Z" });
            var listed = RunProgram("sieve", "cells", "4", "@" + file);
            Assert.Equal(2, listed.Exit);
            Assert.Contains("XIIIX:1 Z: the cell's smallest chain and ring have 5 sites (it spans 5), past the largest N asked (4)",
                listed.Err);
            Assert.DoesNotContain("XIIIX:1 (Z)", listed.Out);
            Assert.EndsWith("  XX:1,YY:1,ZZ:1 (Z)\n    chain Read     N from 3: EE, theodolite\n    ring  Read     N from 3: EE, theodolite, "
                + "complement connection Theorem 8 (hopping): pairs on every ring, from N = 3, every N decided\n", listed.Out);
        }
        finally { File.Delete(file); }

        foreach (var args in new[] { new[] { "sieve", "x" }, new[] { "sieve", "3", "six" }, new[] { "sieve", "99999999999" }, new[] { "sieve", "3", "99999999999" } })
        {
            var refused = RunProgram(args);
            Assert.Equal((2, ""), (refused.Exit, refused.Out));
            Assert.Contains("sieve [maxTerms 1..9] [maxN 3..10]", refused.Err);
        }
    }

    // The letter cube's door reads N from 1 to 8, and 4 without one. Its step lines list every step the placed terms of
    // four families make on a chain of min(N, 4) sites, the line naming that length (pinned at N = 1, 3 and 8): on one
    // site no two-site term fits, and the three bond families say so where they would list nothing, while the field
    // family lists the field's two steps on a face diagonal and says the bonds do not fit. A number outside 1 to 8, or a
    // word, is refused on the error stream with the exit code 2, and nothing goes to the output stream.
    [Fact]
    public void The_Letter_Cubes_Door_Lists_The_Steps_And_Says_Where_No_Term_Fits()
    {
        var one = RunProgram("lettercube", "1");
        Assert.Equal((0, ""), (one.Exit, one.Err));
        Assert.Contains("  the Hamiltonian's steps (§8) on the chain, every step (dk_Z, dk_X, dk_Y) the placed terms make:\n"
            + "    Heisenberg XX + YY + ZZ (N = 1): none, no term fits on one site\n"
            + "    XY XX + YY (N = 1): none, no term fits on one site\n"
            + "    Ising ZZ (N = 1): none, no term fits on one site\n"
            + "    Heisenberg + an X field (N = 1): (-1, 0, 1) (1, 0, -1), from the field alone: no bond fits on one site\n", one.Out);

        var three = RunProgram("lettercube", "3");
        Assert.Equal((0, ""), (three.Exit, three.Err));
        Assert.Contains("    Ising ZZ (N = 3): (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0)\n"
            + "    Heisenberg + an X field (N = 3): (-2, 0, 0) (-1, 0, 1) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (1, 0, -1) (2, 0, 0)\n",
            three.Out);

        var eight = RunProgram("lettercube", "8");
        Assert.Equal((0, ""), (eight.Exit, eight.Err));
        Assert.StartsWith("=== the letter cube, N = 8 ", eight.Out);
        Assert.Contains("    Heisenberg XX + YY + ZZ (N = 4): (-2, 0, 0) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (2, 0, 0)\n"
            + "    XY XX + YY (N = 4): (-2, 0, 0) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (2, 0, 0)\n"
            + "    Ising ZZ (N = 4): (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0)\n"
            + "    Heisenberg + an X field (N = 4): (-2, 0, 0) (-1, 0, 1) (0, -2, 0) (0, 0, -2) (0, 0, 2) (0, 2, 0) (1, 0, -1) (2, 0, 0)\n",
            eight.Out);

        var bare = RunProgram("lettercube");
        Assert.Equal((0, ""), (bare.Exit, bare.Err));
        Assert.StartsWith("=== the letter cube, N = 4 ", bare.Out);

        foreach (var arg in new[] { "0", "9", "x" })
        {
            var refused = RunProgram("lettercube", arg);
            Assert.Equal((2, ""), (refused.Exit, refused.Out));
            Assert.Equal("lettercube N: N from 1 to 8\n", refused.Err);
        }
    }
}
