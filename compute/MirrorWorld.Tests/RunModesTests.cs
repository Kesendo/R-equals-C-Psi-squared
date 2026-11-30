using System.Text.RegularExpressions;
using MirrorWorld;

namespace MirrorWorldTests;

// The help list against the dispatch. Program.cs answers a run mode by a chain of top-level ifs, so the modes it
// answers are read off its source: every one has a line in RunModes, and every line names one. A mode answered by two
// branches (carrier: the census, and a setting of one's own) has two lines, so the two are compared as lists, not sets.
// The reading of the source is held too: every line that compares args[0] must have the one form the pattern reads, so
// a branch written another way (an else-if, an alias, a third word, a pattern match) fails here instead of slipping by.
// And the three doors that read a setting line, and sieve cells, are run through the program's entry point.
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

    // The three doors that read a setting line (sextant decide, theodolite read, carrier) take its jump strings, the
    // fifth field: each prints what its reader says of the setting with the strings, on a line where the setting without
    // them reads otherwise. The Heisenberg pair under Z light with the jump string XX is ruled out by F158's odd word on
    // XX, where without the string the closure's reflection witnesses it, and sextant decide prints below it the sectors
    // of XX as a second line (left multiplication by XX, about -2 and -4), and none without the string; XX + 2XY + ZZ
    // under loss at (1, 2) with the jump string ZX leaves the theodolite silent in every way, where without it the
    // reflection reads site-local; the splitting ZZ with X and Y light on site 0 and the jump strings ZX and ZY has the
    // carrier ZZ, where without them the far end holds two strings and there is none. A jump string that is the identity
    // is refused on the error stream, with the exit code 2.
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

        var refused = RunProgram("sextant", "decide", "2", "ZZ:1", "1/1,0/0", "X+Y", "II:1");
        Assert.Equal("", refused.Out);
        Assert.StartsWith("2 ZZ:1 1/1,0/0 X+Y II:1: jump string II: the identity is no jump (sextant decide N BONDS RATES [JUMP [STRINGS]]", refused.Err);
        Assert.Equal(2, refused.Exit);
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
}
