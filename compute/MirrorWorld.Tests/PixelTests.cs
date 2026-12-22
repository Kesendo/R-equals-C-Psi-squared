using System.Reflection;
using MirrorWorld;
using Gauss = MirrorWorld.LetterCube.Gauss;

namespace MirrorWorldTests;

// The pixel, judged from outside: what the three lights find against the letters written by hand, against every page
// with entries 0, ±1, ±i, ±2, ±2i, and against the three objects it stands between (Pair, PauliMode, LetterCube).
public class PixelTests
{
    static readonly World W = new();
    static readonly string[] Axes = { "x", "y", "z" };

    static Pixel.Page LetterPage(char letter)
    {
        var m = LetterCube.LetterMatrix(letter);
        return new Pixel.Page(m[0, 0], m[0, 1], m[1, 0], m[1, 1]);
    }

    static Pixel ByLetter(char letter) => Pixel.All(W).Single(p => p.Shows == LetterPage(letter));

    [Fact]
    public void The_Lights_Find_Four_Pages_With_These_Answers()
    {
        var found = Pixel.All(W).Select(p => (p.ReachedByX, p.ReachedByY, p.ReachedByZ, p.Shows.ToString()));
        Assert.Equal(new[]
        {
            (false, false, false, "1 0 / 0 1"),
            (false, true, true, "0 1 / 1 0"),
            (true, false, true, "0 -1i / 1i 0"),
            (true, true, false, "1 0 / 0 -1"),
        }, found);
    }

    [Fact]
    public void An_Odd_Number_Of_Yes_Is_Given_By_No_Page()
    {
        Assert.Null(Pixel.Ask(W, true, false, false));
        Assert.Null(Pixel.Ask(W, false, true, false));
        Assert.Null(Pixel.Ask(W, false, false, true));
        Assert.Null(Pixel.Ask(W, true, true, true));
    }

    // The search never enters: the four letters and their answers are written by hand, and every page with entries 0, ±1,
    // ±i, ±2, ±2i is asked itself. Of the 6,560, 32 answer all three lights clearly, the four letters times the eight
    // factors, and each answers like its letter. The rest hold pages like I + 2X, of which a light takes four fifths.
    [Fact]
    public void Of_All_Small_Pages_Only_The_Four_And_Their_Multiples_Answer_Clearly()
    {
        Gauss[] units = { Gauss.One, -Gauss.One, Gauss.I, -Gauss.I };
        Gauss[] entries = units.Concat(units.Select(u => 2 * u)).Prepend(Gauss.Zero).ToArray();
        var multiples = new Dictionary<Pixel.Page, bool?[]>();
        foreach (var (letter, byHand) in new[] { ('I', new bool?[] { false, false, false }), ('X', new bool?[] { false, true, true }),
                     ('Y', new bool?[] { true, false, true }), ('Z', new bool?[] { true, true, false }) })
            foreach (var u in entries.Skip(1))
            {
                var m = LetterPage(letter);
                multiples.Add(new Pixel.Page(u * m.A, u * m.B, u * m.C, u * m.D), byHand);
            }

        int asked = 0, clear = 0;
        foreach (var a in entries)
            foreach (var b in entries)
                foreach (var c in entries)
                    foreach (var d in entries)
                    {
                        var page = new Pixel.Page(a, b, c, d);
                        if (page.IsZero) continue;
                        asked++;
                        var answers = Axes.Select(axis => Pixel.Reaches(axis, page)).ToArray();
                        if (answers.Any(r => r is null)) { Assert.False(multiples.ContainsKey(page)); continue; }
                        clear++;
                        Assert.Equal(multiples[page], answers);
                    }
        Assert.Equal(6560, asked);
        Assert.Equal(32, clear);
    }

    // The axes themselves put under the lamps, no search: each lamp passes the page of its own axis and the other two
    // reach it; so the four colours there are, are white and the lamps' own, and the four nobody has are their negatives.
    [Fact]
    public void Each_Lamp_Passes_Its_Own_Page_And_The_Four_Colours_Are_White_And_The_Lamps()
    {
        foreach (var own in Axes)
            foreach (var axis in Axes)
                Assert.Equal(axis != own, Pixel.Reaches(axis, LetterPage(char.ToUpperInvariant(own[0]))));
        Assert.Equal(new[] { "white", "red", "green", "blue" }, Pixel.All(W).Select(p => p.Colour));

        bool[] noYes = { false, true };
        var nobody = from x in noYes from y in noYes from z in noYes
                     where Pixel.Ask(W, x, y, z) is null
                     select Pixel.Glass(x, y, z);
        Assert.Equal(new[] { "yellow", "magenta", "cyan", "black" }, nobody);
    }

    [Fact]
    public void A_Cell_Is_No_Pixel_Two_Lights_Take_Half_Of_It()
    {
        Assert.Equal(new[] { "1 0 / 0 0", "0 1 / 0 0", "0 0 / 1 0", "0 0 / 0 1" }, Pixel.Cells.Select(c => c.ToString()));
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
            {
                var cell = Pixel.Cells[2 * i + j];
                Assert.Equal((2L, 4L), Pixel.Share("x", cell));
                Assert.Equal((2L, 4L), Pixel.Share("y", cell));
                Assert.Null(Pixel.Reaches("x", cell));
                Assert.Null(Pixel.Reaches("y", cell));
                Assert.Equal(new Pair(W, i, j, 0.5).Disagreement == 1, Pixel.Reaches("z", cell));
            }
    }

    // Every Pauli string on three seats: the k in its rate counts the pixels the light along z reaches.
    [Fact]
    public void A_String_Pays_For_Each_Of_Its_Pixels_The_Light_Reaches()
    {
        var pixels = "IXYZ".ToDictionary(c => c, ByLetter);
        int strings = 0;
        foreach (var s in PauliMode.Enumerate(W, 3, 0.5))
        {
            Assert.Equal(s.K, s.Letters.Count(c => pixels[c].ReachedByZ));
            strings++;
        }
        Assert.Equal(64, strings);
    }

    [Fact]
    public void The_Answers_Are_The_Letter_Cubes_Corners()
    {
        foreach (char c in "IXYZ")
        {
            var p = ByLetter(c);
            Assert.Equal(LetterCube.Coordinates(c.ToString()),
                new LetterCube.Point(p.ReachedByZ ? 1 : 0, p.ReachedByX ? 1 : 0, p.ReachedByY ? 1 : 0));
        }
    }

    [Fact]
    public void Nobody_Declares_A_Pixel_And_The_Lights_Are_Inherited()
    {
        Assert.True(typeof(Pixel).GetConstructors(BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic).Single().IsPrivate);
        var p = Pixel.All(W)[0];
        Assert.Equal(new[] { "answers", "colour", "page" }, p.Own);
        Assert.Equal(Axes, p.Inherited);
    }

    [Fact]
    public void An_Empty_Page_A_Fourth_Axis_And_A_Page_Too_Large_Are_Refused()
    {
        var empty = Pixel.Cells[0] - Pixel.Cells[0];
        Assert.Throws<ArgumentException>(() => Pixel.Share("x", empty));
        Assert.Throws<ArgumentException>(() => Pixel.Reaches("w", Pixel.Cells[0]));

        // A page whose sums leave 64 bits is refused, never answered from a sum that wrapped: each of the three sums behind
        // Share has here one page that only its own check refuses.
        Gauss zero = Gauss.Zero, a = new(1L << 30, 1L << 30), b = new(1L << 31, 0), c = new(1L << 32, 0), fits = new(1L << 29, 0);
        Assert.True(Pixel.Reaches("z", new Pixel.Page(zero, fits, fits, zero)));
        Assert.Throws<OverflowException>(() => Pixel.Reaches("z", new Pixel.Page(a, Gauss.One, zero, a)));
        Assert.Throws<OverflowException>(() => Pixel.Reaches("x", new Pixel.Page(b, b, b, b)));
        Assert.Throws<OverflowException>(() => Pixel.Reaches("x", new Pixel.Page(c, zero, zero, zero)));
    }
}
