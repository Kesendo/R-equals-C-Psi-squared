using System.Text.RegularExpressions;
using MirrorWorld;

namespace MirrorWorldTests;

// The help list against the dispatch. Program.cs answers a run mode by a chain of top-level ifs, so the modes it
// answers are read off its source: every one has a line in RunModes, and every line names one. A mode answered by two
// branches (carrier: the census, and a setting of one's own) has two lines, so the two are compared as lists, not sets.
// The reading of the source is held too: every line that compares args[0] must have the one form the pattern reads, so
// a branch written another way (an else-if, an alias, a third word, a pattern match) fails here instead of slipping by.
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
}
