using Gauss = MirrorWorld.LetterCube.Gauss;

namespace MirrorWorld;

// Pixel: which pages at one seat give each of three lights a clear answer? Nobody declares one, it is asked for.
//
// A page M is a 2 x 2 matrix. Light along one of the frame's axes takes from it, in time, the part that changes sign
// under the turn M -> P·M·P, which is (M - P·M·P)/2, where P is that axis written as a matrix, X, Y or Z. The answer is
// yes when that part is all of M (the light reaches the page), no when it is nothing, and not clear in between. A page
// that answers all three lights clearly is kept here, up to a factor, as a Pixel.
//
// So the constructor is private. Ask takes one of the eight possible answers and returns the page that gives it, or null
// when none does. Four answers are given: no to every light, or yes to exactly two. An odd number of yes is given by no
// page: every yes changes the sign once, and the three turns, one after the other, change nothing, because X·Y·Z is only
// a number, i; so the sign changes an even number of times. Pages with different clear answers are linearly independent
// and a page has four entries, so each of the four answers has one page, up to a factor, and no second one.
//
// The four are the Pauli letters I, X, Y and Z. X, Y and Z were put in, they are the axes: a light takes nothing from the
// page of its own axis, and the other two take all of it. What the asking adds is I, from which no light takes anything,
// and that there is no fifth. LetterCube has the same four on the corners of its cube with an even number of ones, the
// other corners empty; its coordinates come in the order z, x, y (docs/THE_ONE_SQUARE.md §7).
//
// Its seat is not the pixel's own: a Pauli string (PauliMode) is a row of pixels and gives each its seat. And a cell
// |i><j| (Pair), a page with a single entry, is no pixel: the light along z gets a clear answer from it, and each of the
// other two takes half of it.
//
// Parent: the World. The three lights come along the frame's x, y and z, and the frame is what a pixel inherits.
public sealed class Pixel : GameObject
{
    // left: the three answers, the colour they give, and what the pixel looks like in cells.
    public bool ReachedByX { get; }
    public bool ReachedByY { get; }
    public bool ReachedByZ { get; }
    public Page Shows { get; }

    public override IReadOnlyList<string> Own => new[] { "answers", "colour", "page" };

    // The colour, read as glass: a red lamp stands along x, a green one along y, a blue one along z. A light that takes
    // nothing passes, and the colour is what passes, all three together being white. Which lamp is red is free; that a
    // lamp passes the page of its own axis is not. (Not the colourings of
    // experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md.)
    public string Colour => Glass(ReachedByX, ReachedByY, ReachedByZ);

    public static string Glass(bool reachedByX, bool reachedByY, bool reachedByZ) =>
        (reachedByX, reachedByY, reachedByZ) switch
    {
        (false, false, false) => "white",
        (false, false, true) => "yellow",
        (false, true, false) => "magenta",
        (false, true, true) => "red",
        (true, false, false) => "cyan",
        (true, false, true) => "green",
        (true, true, false) => "blue",
        (true, true, true) => "black",
    };

    Pixel(World world, bool x, bool y, bool z, Page shows) : base(world)
    {
        ReachedByX = x;
        ReachedByY = y;
        ReachedByZ = z;
        Shows = shows;
    }

    // The page that gives this answer to the lights along x, y and z, or null when no page does.
    public static Pixel? Ask(World world, bool x, bool y, bool z)
    {
        foreach (var cell in Cells)
        {
            var m = cell;                                   // of this cell keep, light by light, the part that answers so
            foreach (var (axis, reached) in new[] { ("x", x), ("y", y), ("z", z) })
                m = reached ? m - Turned(axis, m) : m + Turned(axis, m);
            if (!m.IsZero) return new Pixel(world, x, y, z, Plain(m));
        }
        return null;                                        // every page is made of the four cells, so none answers so
    }

    // Every pixel there is: all eight answers asked for, the ones that are given.
    public static IReadOnlyList<Pixel> All(World world)
    {
        bool[] noYes = { false, true };
        return (from x in noYes from y in noYes from z in noYes select Ask(world, x, y, z)).OfType<Pixel>().ToList();
    }

    // How much of a page the light along an axis takes: Taken of Whole, sums over the squares of the entries, both times
    // four to stay in whole numbers. A page whose sums leave 64 bits is refused with an OverflowException.
    public static (long Taken, long Whole) Share(string axis, Page m)
    {
        if (m.IsZero) throw new ArgumentException("an empty page has nothing to take", nameof(m));
        return ((m - Turned(axis, m)).Size, checked(4 * m.Size));
    }

    // Does the light along an axis reach the page? true: it takes all of it; false: nothing; null: no clear answer.
    public static bool? Reaches(string axis, Page m)
    {
        var (taken, whole) = Share(axis, m);
        return taken == 0 ? false : taken == whole ? true : null;
    }

    // The one thing put in: the frame's three axes as matrices, X, Y and Z.
    static Page Axis(string axis) => axis switch
    {
        "x" => new(Gauss.Zero, Gauss.One, Gauss.One, Gauss.Zero),
        "y" => new(Gauss.Zero, -Gauss.I, Gauss.I, Gauss.Zero),
        "z" => new(Gauss.One, Gauss.Zero, Gauss.Zero, -Gauss.One),
        _ => throw new ArgumentException($"'{axis}' is not an axis of the frame", nameof(axis)),
    };

    static Page Turned(string axis, Page m) => Axis(axis) * m * Axis(axis);

    // The four cells of a one-seat page, |0><0|, |0><1|, |1><0|, |1><1|.
    public static IReadOnlyList<Page> Cells { get; } = new Page[]
    {
        new(Gauss.One, Gauss.Zero, Gauss.Zero, Gauss.Zero),
        new(Gauss.Zero, Gauss.One, Gauss.Zero, Gauss.Zero),
        new(Gauss.Zero, Gauss.Zero, Gauss.One, Gauss.Zero),
        new(Gauss.Zero, Gauss.Zero, Gauss.Zero, Gauss.One),
    };

    // The factor is free. It is chosen so that the entries have no common divisor and the page equals its own conjugate
    // transpose, which leaves only the sign.
    static Page Plain(Page m)
    {
        long g = 0;
        foreach (var e in new[] { m.A, m.B, m.C, m.D }) g = Gcd(Gcd(g, Math.Abs(e.Re)), Math.Abs(e.Im));
        Gauss Cut(Gauss e) => new(e.Re / g, e.Im / g);
        var p = new Page(Cut(m.A), Cut(m.B), Cut(m.C), Cut(m.D));
        return p == p.Mirrored ? p : new Page(-Gauss.I * p.A, -Gauss.I * p.B, -Gauss.I * p.C, -Gauss.I * p.D);
    }

    static long Gcd(long a, long b) => b == 0 ? a : Gcd(b, a % b);

    // A one-seat page in Gaussian integers, the rows (A, B) and (C, D).
    public readonly record struct Page(Gauss A, Gauss B, Gauss C, Gauss D)
    {
        public bool IsZero => A.IsZero && B.IsZero && C.IsZero && D.IsZero;
        public long Size => checked(Square(A) + Square(B) + Square(C) + Square(D));
        public Page Mirrored => new(A.Conj, C.Conj, B.Conj, D.Conj);

        public static Page operator +(Page m, Page n) => new(m.A + n.A, m.B + n.B, m.C + n.C, m.D + n.D);
        public static Page operator -(Page m, Page n) => new(m.A - n.A, m.B - n.B, m.C - n.C, m.D - n.D);
        public static Page operator *(Page m, Page n) => new(
            m.A * n.A + m.B * n.C, m.A * n.B + m.B * n.D,
            m.C * n.A + m.D * n.C, m.C * n.B + m.D * n.D);

        static long Square(Gauss e) => checked(e.Re * e.Re + e.Im * e.Im);

        public override string ToString() => $"{A} {B} / {C} {D}";
    }
}
