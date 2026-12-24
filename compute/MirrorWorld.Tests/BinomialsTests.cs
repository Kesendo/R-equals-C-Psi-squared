using System.Numerics;
using MirrorWorld;

namespace MirrorWorldTests;

// From-below guard for the binomial machinery the theodolite reads with: the exact Gaussian square root against
// squaring, the Gaussian common divisor against both of its multiples, a long elimination whose constants must stay
// small, a rational point that needs a rational square root, and the solver's two passes on equations laid from a
// solution and on the constants its prime cannot tell apart.
public class BinomialsTests
{
    static Binomial B(string monomial, GaussBig num, GaussBig den)
    {
        var e = new Dictionary<string, int>();
        foreach (var part in monomial.Split('·'))
        {
            var bits = part.Split('^');
            e[bits[0]] = bits.Length > 1 ? int.Parse(bits[1]) : 1;
        }
        return new Binomial(e, num, den, "test");
    }

    [Fact]
    public void The_Square_Root_Is_Exact_Or_Absent()
    {
        foreach (var (re, im) in new (long, long)[] { (-1, 0), (3, 4), (-3, 4), (0, 2), (5, -12), (9, 0), (-7, 24) })
        {
            var g = GaussBig.Of(re, im);
            var root = Binomials.SquareRoot(g);
            Assert.NotNull(root);
            Assert.Equal(g, root!.Value * root.Value);
        }
        foreach (var (re, im) in new (long, long)[] { (2, 0), (3, 0), (1, 1), (5, 0), (-3, 0) })
            Assert.Null(Binomials.SquareRoot(GaussBig.Of(re, im)));
    }

    [Fact]
    public void The_Common_Divisor_Divides_Both()
    {
        var two = GaussBig.Of(1, 1) * GaussBig.Of(1, -1);                     // 2 = (1 + i)(1 - i)
        var a = GaussBig.Of(2, 1) * GaussBig.Of(2, 1) * two;                 // (2 + i)^2 · 2
        var b = GaussBig.Of(2, 1) * GaussBig.Of(3, 0) * GaussBig.Of(1, 1);   // (2 + i) · 3 · (1 + i)
        var g = GaussBig.Gcd(a, b);
        Assert.Equal(new BigInteger(10), g.Norm);                           // (2 + i)(1 + i), norm 5·2, up to a unit
        Assert.Equal(a, GaussBig.ExactQuotient(a, g) * g);
        Assert.Equal(b, GaussBig.ExactQuotient(b, g) * g);
    }

    [Fact]
    public void A_Long_Elimination_Keeps_Its_Constants_Small()
    {
        // a chain of forty ratios u_k / u_(k+1) = (3 + 4i)/5 and its closure u_40 / u_0 = ((3 + 4i)/5)^-40: consistent,
        // and every reduced constant stays small because each step cancels the common divisor
        int n = 41;
        var unknowns = Enumerable.Range(0, n).Select(k => $"u{k}").ToList();
        var step = (GaussBig.Of(3, 4), GaussBig.Of(5));
        var eqs = Enumerable.Range(0, n - 1).Select(k => B($"u{k}·u{k + 1}^-1", step.Item1, step.Item2)).ToList();
        var closure = B($"u{n - 1}·u0^-1", GaussBig.Of(5).Pow(n - 1), GaussBig.Of(3, 4).Pow(n - 1));
        var red = Binomials.Solve(eqs.Append(closure), unknowns);
        Assert.NotNull(red);
        Assert.All(red!.Constants, c => Assert.True(c.Num.Norm < BigInteger.Pow(10, 4) && c.Den.Norm < BigInteger.Pow(10, 4)));
        var wrong = B($"u{n - 1}·u0^-1", GaussBig.Of(1), GaussBig.Of(1));
        Assert.Null(Binomials.Solve(eqs.Append(wrong), unknowns));
    }

    // The solver asks modulo p = ModP.WordPrime first, and what the prime lets pass is decided exactly: x = 1 and x = 1 + p
    // agree modulo p and contradict each other, a constant p divides is no contradiction, and of the two Gaussian factors
    // of p = π·π̄ one reads 0 modulo p and the other does not.
    [Fact]
    public void What_The_Prime_Lets_Pass_Is_Decided_Exactly()
    {
        const long p = ModP.WordPrime;
        var one = GaussBig.One;
        var xy = new[] { "x", "y" };
        Assert.Null(Binomials.Solve(new[] { B("x", one, one), B("x", GaussBig.Of(1 + p), one) }, xy));
        Assert.Null(Binomials.Solve(new[] { B("x", GaussBig.Of(p), one), B("x", GaussBig.Of(2 * p), one) }, xy));
        Assert.NotNull(Binomials.Solve(new[] { B("x", GaussBig.Of(p), one), B("y", GaussBig.Of(p), one), B("x·y^-1", one, one) }, xy));
        var (pi, bar) = (GaussBig.Of(3943, 31348), GaussBig.Of(3943, -31348));
        Assert.Equal(new BigInteger(p), pi.Norm);
        Assert.NotNull(Binomials.Solve(new[] { B("x", pi, one), B("y", bar, one), B("x·y", GaussBig.Of(p), one) }, xy));
        Assert.Null(Binomials.Solve(new[] { B("x", pi, one), B("x", bar, one) }, xy));
    }

    // Past an int an exponent throws and never wraps. x^65537 = 1, x² = 1 and x·y^65535 = 1 say x = 1 and y^65535 = 1; on
    // the way the first row less 65537 times the last holds y^(−(2³² − 1)), which an int would keep as y and so read y = 1.
    // With x^65536 = 2 and x·y^65536 = 1 the same step leaves y^(−2³²) = 2, solvable, which an int would keep as 1 = 2: the
    // fast no gives up there and the elimination throws. x^65537 = 2 and x² = 2^(−131070) contradict each other (together
    // they give x = 2^(1 + 32768·131070), whose square is another), so there the answer is no, with x·y^65535 = 1 beside
    // them too, where wrapped exponents read y = 2. Where only the product passes an int and the difference does not,
    // nothing throws: x·y^32768 = 1 and x^65536·y^(2³¹ − 1) = 1 say y = 1.
    [Fact]
    public void An_Exponent_Past_An_Int_Throws_And_Never_Wraps()
    {
        var one = GaussBig.One;
        var two = GaussBig.Of(2);
        var xy = new[] { "x", "y" };
        Assert.Throws<OverflowException>(() => Binomials.Solve(new[] { B("x^65537", one, one), B("x^2", one, one), B("x·y^65535", one, one) }, xy));
        Assert.Throws<OverflowException>(() => Binomials.Solve(new[] { B("x·y^65536", one, one), B("x^65536", two, one) }, xy));
        Assert.Null(Binomials.Solve(new[] { B("x^65537", two, one), B("x^2", one, two.Pow(131070)), B("x·y^65535", one, one) }, xy));
        var red = Binomials.Solve(new[] { B("x·y^32768", one, one), B($"x^65536·y^{int.MaxValue}", one, one) }, xy);
        Assert.Equal(new[] { "x·y^32768 = 1", "y = 1" }, red!.Lines());
    }

    // A system of many unknowns, past the sixteen the fast no keeps on the stack: forty on a path, u_(j+1) = 2·u_j from
    // u_0 = 1, solved with u_39 = 2^39 and refused with 2^39 + p, which the prime takes for 2^39, or with 2^38, which it
    // does not.
    [Fact]
    public void A_System_Of_Many_Unknowns_Is_Read_Alike()
    {
        var names = Enumerable.Range(0, 40).Select(j => $"u{j}").ToArray();
        var path = Enumerable.Range(0, 39).Select(j => B($"u{j + 1}·u{j}^-1", GaussBig.Of(2), GaussBig.One)).Append(B("u0", GaussBig.One, GaussBig.One)).ToList();
        Assert.NotNull(Binomials.Solve(path.Append(B("u39", GaussBig.Of(1L << 39), GaussBig.One)), names));
        Assert.Null(Binomials.Solve(path.Append(B("u39", GaussBig.Of((1L << 39) + ModP.WordPrime), GaussBig.One)), names));
        Assert.Null(Binomials.Solve(path.Append(B("u39", GaussBig.Of(1L << 38), GaussBig.One)), names));
    }

    // Equations laid from a solution are solved, whatever their rows and constants, and the answer holds at that solution;
    // with one more row, a product of theirs whose constant is off by a factor other than 1, they are refused. One of the
    // factors is 1 + p, which the prime of the fast no reads as 1.
    [Fact]
    public void Equations_Laid_From_A_Solution_Are_Solved_And_A_Spoilt_Product_Of_Them_Is_Refused()
    {
        const long p = ModP.WordPrime;
        var rng = new Random(20261223);
        var parts = new[] { (1, 0), (-1, 0), (0, 1), (2, 1), (1, 1), (3, 0), (p, 0), (1 + p, 0), (3943, 31348) }.Select(c => GaussBig.Of(c.Item1, c.Item2)).ToArray();
        var off = new[] { GaussBig.Of(-1), GaussBig.Of(0, 1), GaussBig.Of(2), GaussBig.Of(1 + p) };
        for (int round = 0; round < 400; round++)
        {
            int n = rng.Next(1, 5);
            var names = Enumerable.Range(0, n).Select(j => $"u{j}").ToList();
            var at = names.Select(_ => (Num: parts[rng.Next(parts.Length)], Den: parts[rng.Next(parts.Length)])).ToArray();
            (GaussBig Num, GaussBig Den) Value(int[] e)
            {
                var (num, den) = (GaussBig.One, GaussBig.One);
                for (int j = 0; j < n; j++)
                {
                    var (up, down) = e[j] > 0 ? at[j] : (at[j].Den, at[j].Num);
                    (num, den) = (num * up.Pow(Math.Abs(e[j])), den * down.Pow(Math.Abs(e[j])));
                }
                return (num, den);
            }
            Binomial Laid(int[] e, GaussBig factor)
                => new(names.Select((u, j) => (u, e[j])).ToDictionary(t => t.u, t => t.Item2), Value(e).Num * factor, Value(e).Den, "laid");
            var rows = Enumerable.Range(0, rng.Next(1, 9)).Select(_ => names.Select(_ => rng.Next(-3, 4)).ToArray()).ToList();
            var eqs = rows.Select(e => Laid(e, GaussBig.One)).ToList();
            var red = Binomials.Solve(eqs, names);
            Assert.True(red is not null, $"round {round}: refused");
            for (int r = 0; r < red!.Exponents.Count; r++)
            {
                var (num, den) = Value(red.Exponents[r]);
                Assert.Equal(num * red.Constants[r].Den, den * red.Constants[r].Num);
            }
            var times = rows.Select(_ => rng.Next(-2, 3)).ToArray();
            var product = names.Select((_, j) => rows.Select((e, i) => times[i] * e[j]).Sum()).ToArray();
            Assert.True(Binomials.Solve(eqs.Append(Laid(product, off[round % off.Length])), names) is null, $"round {round}: solved");
        }
    }

    [Fact]
    public void A_Rational_Point_Takes_A_Rational_Square_Root()
    {
        // x/y = -4 and x·y = -1: y^2 = 1/4, so y = ±1/2 and x = -4y, no irrational root needed
        var red = Binomials.Solve(new[] { B("x·y^-1", GaussBig.Of(-4), GaussBig.One), B("x·y", GaussBig.Of(-1), GaussBig.One) },
            new[] { "x", "y" });
        var sol = Binomials.RationalSolution(red!);
        Assert.NotNull(sol);
        var (xn, xd) = sol!["x"];
        var (yn, yd) = sol["y"];
        Assert.Equal(GaussBig.Of(-4) * yn * xd, xn * yd);                    // x = -4y
        Assert.Equal(-(xd * yd), xn * yn);                                   // x·y = -1
    }

    // An equation is implied when it holds on every solution: consistency alone is not enough (x free), and neither is
    // an unchanged rank (x^2 = 1/4 has x = 1/2 and x = -1/2); the lattice's index decides.
    [Fact]
    public void An_Equation_Is_Implied_Only_When_It_Holds_On_Every_Solution()
    {
        var one = GaussBig.One;
        var xy = new[] { "x", "y" };
        var square = Binomials.Solve(new[] { B("x^2", one, GaussBig.Of(4)) }, xy)!;
        Assert.False(Binomials.Implies(square, B("x", one, GaussBig.Of(2))));
        Assert.False(Binomials.Implies(square, B("x", GaussBig.Of(-1), GaussBig.Of(2))));
        Assert.True(Binomials.Implies(square, B("x^4", one, GaussBig.Of(16))));
        Assert.False(Binomials.Implies(square, B("x^4", one, GaussBig.Of(4))));               // contradicts it
        Assert.False(Binomials.Implies(square, B("y", one, one)));                            // y is free
        var pinned = Binomials.Solve(new[] { B("x·y", one, one), B("y", GaussBig.Of(-1), one) }, xy)!;
        Assert.True(Binomials.Implies(pinned, B("x", GaussBig.Of(-1), one)));
        Assert.False(Binomials.Implies(pinned, B("x", one, one)));
        var both = Binomials.Solve(new[] { B("x^2·y^2", one, one) }, xy)!;
        Assert.True(Binomials.Implies(both, B("x^-2·y^-2", one, one)));
        Assert.False(Binomials.Implies(both, B("x·y", one, one)));
    }
}
