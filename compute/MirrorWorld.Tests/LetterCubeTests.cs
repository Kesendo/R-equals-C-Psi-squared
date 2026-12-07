using System.Numerics;
using MirrorWorld;

namespace MirrorWorldTests;

// From-below guard for the letter cube (adopted 2026-10-14 from docs/THE_ONE_SQUARE.md §7; the Python gates
// simulations/mirror/diagonal_square_gate.py S8, S9(e)). The numbers are judged by second routes: letters counted one by
// one, the tetrahedron's inequalities, PauliString.Multiply's phases, dense 2^N matrices built letter by letter here,
// the letter map of R and MirrorGroup's R; where a check chains two of LetterCube's own readings it says so.
public class LetterCubeTests
{
    static readonly World W = new();

    [Fact]
    public void The_Cube_Owns_Coordinates_Height_Step_Arrow_And_Moves_And_Inherits_The_Frame()
    {
        var cube = new LetterCube(W);
        Assert.Equal(new[] { "coordinates", "height", "step", "arrow", "moves" }, cube.Own);
        Assert.Equal(new[] { "x", "y", "z" }, cube.Inherited);
    }

    // §7: the four letters are four corners of the unit cube, the even tetrahedron: k_Y = k_Z XOR k_X.
    [Fact]
    public void The_Four_Letters_Are_The_Even_Tetrahedron()
    {
        Assert.Equal(new LetterCube.Point(0, 0, 0), LetterCube.Coordinates("I"));
        Assert.Equal(new LetterCube.Point(1, 0, 1), LetterCube.Coordinates("X"));
        Assert.Equal(new LetterCube.Point(1, 1, 0), LetterCube.Coordinates("Y"));
        Assert.Equal(new LetterCube.Point(0, 1, 1), LetterCube.Coordinates("Z"));
        foreach (char a in "IXYZ")
        {
            var p = LetterCube.Coordinates(a.ToString());
            Assert.Equal(p.KZ ^ p.KX, p.KY);
        }
    }

    // The coordinates read off the masks equal the letter counts (n_X + n_Y, n_Y + n_Z, n_X + n_Z), and w is the
    // number of non-identity letters, for every string on three sites.
    [Fact]
    public void The_Masks_Give_The_Letter_Counts()
    {
        foreach (var s in LetterCube.Strings(3))
        {
            string t = s.ToString(3);
            int nx = t.Count(c => c == 'X'), ny = t.Count(c => c == 'Y'), nz = t.Count(c => c == 'Z');
            Assert.Equal(new LetterCube.Point(nx + ny, ny + nz, nx + nz), LetterCube.Coordinates(s));
            Assert.Equal(nx + ny + nz, LetterCube.Weight(s));
            Assert.Equal(nx + ny + nz, LetterCube.Coordinates(s).Weight);
        }
    }

    // §7, gate S8(c): the strings reach exactly the C(N+3, 3) even lattice points of the scaled tetrahedron,
    // and each point (n_X, n_Y, n_Z) holds the multinomial N!/(n_X! n_Y! n_Z! n_I!) strings.
    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)] [InlineData(6)]
    public void The_Strings_Fill_The_Even_Lattice_Points_Of_The_Tetrahedron(int n)
    {
        var reached = LetterCube.Points(n);
        // the tetrahedron itself, from its four faces: a + b + c even, a + b + c <= 2N, each coordinate at most the
        // sum of the other two (the gate's definition, independent of the letter counts)
        var faces = new HashSet<LetterCube.Point>();
        for (int a = 0; a <= n; a++)
            for (int b = 0; b <= n; b++)
                for (int c = 0; c <= n; c++)
                    if ((a + b + c) % 2 == 0 && a + b + c <= 2 * n && a <= b + c && b <= a + c && c <= a + b)
                        faces.Add(new LetterCube.Point(a, b, c));
        Assert.True(faces.SetEquals(reached.Keys));
        Assert.True(faces.SetEquals(LetterCube.TetrahedronPoints(n)));
        Assert.Equal(LetterCube.TetrahedronCount(n), faces.Count);
        Assert.Equal(1L << (2 * n), reached.Values.Sum());
        foreach (var (p, count) in reached)
        {
            Assert.Equal(0, (p.KZ + p.KX + p.KY) % 2);
            int nx = (p.KZ + p.KY - p.KX) / 2, ny = (p.KZ + p.KX - p.KY) / 2, nz = (p.KX + p.KY - p.KZ) / 2;
            Assert.Equal(Multinomial(n, nx, ny, nz), count);
        }
    }

    // §7, gate S8(f): the centre (N/2, N/2, N/2) holds N!/((N/4)!)^4 strings when 4 | N and none otherwise.
    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)] [InlineData(6)] [InlineData(7)] [InlineData(8)]
    public void The_Centre_Holds_Strings_Only_When_Four_Divides_N(int n)
    {
        long counted = 0;
        if (n % 2 == 0)
            LetterCube.Points(n).TryGetValue(new LetterCube.Point(n / 2, n / 2, n / 2), out counted);
        Assert.Equal(LetterCube.CentreCount(n), (BigInteger)counted);
        if (n == 4) Assert.Equal(24, counted);
        if (n == 8) Assert.Equal(2520, counted);
    }

    // §7: the three dephasing diagonals are the three heights, Q_P(sigma) = sum_l P_l sigma P_l = (N - 2 k_P) sigma.
    // Second route: PauliString.Multiply's phases, site by site.
    [Fact]
    public void The_Three_Diagonals_Are_The_Three_Heights()
    {
        const int n = 3;
        foreach (var s in LetterCube.Strings(n))
        {
            var pt = LetterCube.Coordinates(s);
            foreach (var (letter, k) in new[] { ('Z', pt.KZ), ('X', pt.KX), ('Y', pt.KY) })
            {
                int sum = 0;
                for (int l = 0; l < n; l++)
                {
                    var site = PauliString.Parse(new string('I', l) + letter + new string('I', n - 1 - l));
                    var (left, p1) = PauliString.Multiply(site, s);
                    var (back, p2) = PauliString.Multiply(left, site);
                    Assert.Equal(s, back);
                    int phase = (p1 + p2) % 4;                 // P s P = i^phase s, phase 0 or 2
                    Assert.True(phase == 0 || phase == 2);
                    sum += phase == 0 ? 1 : -1;
                }
                Assert.Equal(n - 2 * k, sum);
            }
        }
    }

    // §7: the dissipator is a height. Dephasing with integer rates per site and letter sends every Pauli string to
    // minus its height times itself. Second route: the Lindblad dissipator built densely here,
    // sum_{l,P} gamma_{l,P} (P_l sigma P_l - sigma), on 2^N x 2^N matrices, compared to 0.0.
    [Fact]
    public void Pauli_Dephasing_Charges_Each_String_Its_Height()
    {
        const int n = 3;
        var rates = new (long Z, long X, long Y)[] { (1, 0, 2), (3, 1, 0), (0, 2, 5) };
        foreach (var s in LetterCube.Strings(n))
        {
            var sigma = DenseString(s.ToString(n));
            var lhs = new Complex[1 << n, 1 << n];
            for (int l = 0; l < n; l++)
                foreach (var (letter, g) in new[] { ('Z', rates[l].Z), ('X', rates[l].X), ('Y', rates[l].Y) })
                {
                    if (g == 0) continue;
                    var P = DenseString(new string('I', l) + letter + new string('I', n - 1 - l));
                    var sandwich = Mul(P, Mul(sigma, P));
                    for (int i = 0; i < 1 << n; i++)
                        for (int j = 0; j < 1 << n; j++)
                            lhs[i, j] += g * (sandwich[i, j] - sigma[i, j]);
                }
            long h = LetterCube.Height(s, rates);
            for (int i = 0; i < 1 << n; i++)
                for (int j = 0; j < 1 << n; j++)
                    Assert.True(lhs[i, j] + h * sigma[i, j] == Complex.Zero);
        }
        // the same rates on every site: the height is linear on the cube (chained: the per-site reading, checked
        // densely above, against the point reading)
        var uniform = new (long Z, long X, long Y)[] { (2, 1, 3), (2, 1, 3), (2, 1, 3) };
        foreach (var s in LetterCube.Strings(n))
            Assert.Equal(LetterCube.Height(s, uniform), LetterCube.Height(LetterCube.Coordinates(s), 2, 1, 3));
    }

    // §7, gate S8(e): the half-turn about P's axis pairs the four one-site rates exactly when gamma_P = 0, every
    // rate triple in {0..3}^3; isotropic rates (depolarizing) pair under none.
    [Fact]
    public void A_HalfTurn_Pairs_The_Rates_Exactly_When_Its_Letter_Is_Free()
    {
        for (long gz = 0; gz <= 3; gz++)
            for (long gx = 0; gx <= 3; gx++)
                for (long gy = 0; gy <= 3; gy++)
                {
                    var axes = LetterCube.PairingHalfTurns(gz, gx, gy);
                    Assert.Equal(gz == 0, axes.Contains('Z'));
                    Assert.Equal(gx == 0, axes.Contains('X'));
                    Assert.Equal(gy == 0, axes.Contains('Y'));
                }
        Assert.Empty(LetterCube.PairingHalfTurns(1, 1, 1));       // a sub-case of the sweep: depolarizing
    }

    // The half-turn about P's axis, built geometrically (flip the two other coordinates), sends I to P and the other
    // two letters to each other, and is an involution.
    [Fact]
    public void The_HalfTurn_About_P_Pairs_I_With_P()
    {
        foreach (char p in "ZXY")
        {
            Assert.Equal(p, LetterCube.HalfTurn('I', p));
            Assert.Equal('I', LetterCube.HalfTurn(p, p));
            var others = "XYZ".Where(c => c != p).ToArray();
            Assert.Equal(others[1], LetterCube.HalfTurn(others[0], p));
            foreach (char c in "IXYZ") Assert.Equal(c, LetterCube.HalfTurn(LetterCube.HalfTurn(c, p), p));
        }
    }

    // §8, gate S9(e): R (I <-> X, Y <-> Z) carries (k_Z, k_X, k_Y) to (N - k_Z, k_X, N - k_Y), the populations'
    // edge k_Z = 0 onto the far edge k_Z = N, N = 1..5. Second route: R's letter map applied letter by letter.
    [Fact]
    public void R_Carries_The_Quiet_Edge_Onto_The_Far_Edge()
    {
        var rLetter = new Dictionary<char, char> { ['I'] = 'X', ['X'] = 'I', ['Y'] = 'Z', ['Z'] = 'Y' };
        for (int n = 1; n <= 5; n++)
            foreach (var s in LetterCube.Strings(n))
            {
                var image = LetterCube.RightByXN(s, n);
                var byLetters = new string(s.ToString(n).Select(c => rLetter[c]).ToArray());
                Assert.Equal(byLetters, image.ToString(n));
                Assert.Equal(LetterCube.RAsPoint(LetterCube.Coordinates(s), n), LetterCube.Coordinates(image));
                // the two edges: k_Z = 0 exactly for the populations {I, Z}^N, k_Z = N exactly for {X, Y}^N
                string t = s.ToString(n);
                Assert.Equal(t.All(c => c == 'I' || c == 'Z'), LetterCube.Coordinates(s).KZ == 0);
                Assert.Equal(t.All(c => c == 'X' || c == 'Y'), LetterCube.Coordinates(s).KZ == n);
            }
        // docked: the letter map is MirrorGroup's R, rho -> rho * X^N, site by site up to phase
        foreach (char c in "IXYZ")
            Assert.Equal(rLetter[c], MirrorGroup.R.ApplySite(c).Letter);
    }

    // The guards: R and the per-site height refuse strings with letters beyond the sites they are given.
    [Fact]
    public void The_Guards_Refuse_Letters_Beyond_The_Sites()
    {
        Assert.Throws<ArgumentException>(() => LetterCube.RightByXN(PauliString.Parse("IIX"), 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => LetterCube.RightByXN(PauliString.Parse("X"), 33));
        Assert.Throws<ArgumentException>(() => LetterCube.Height(PauliString.Parse("IIZ"), new (long, long, long)[] { (1, 1, 1), (1, 1, 1) }));
    }

    // §7, gate S8(h), docked on the hardness bloc: the parity cube (bit_a, bit_b, y_par) is this cube's first two
    // coordinates mod 2 and half a sum, y_par = (k_Z + k_X - k_Y)/2 mod 2 = n_Y mod 2.
    [Fact]
    public void The_Parity_Cube_Is_Two_Coordinates_Mod_Two_And_Half_A_Sum()
    {
        foreach (var s in LetterCube.Strings(3))
            Assert.Equal(Hardness.Cube(s.ToString(3).ToCharArray()), LetterCube.Parities(LetterCube.Coordinates(s)));
    }

    // §7 "The height as a sign": the conjugation by P^N puts (-1)^{k_P} on a string, the P-dephasing flow at an
    // imaginary time. Second route: the sign counted letter by letter (a letter other than I and P anticommutes with
    // P). The three signs multiply to +1 on every string, k_Z + k_X + k_Y = 2w being even: the conjugations see only
    // a square. Control: each single sign is -1 on some string, so the product is not +1 by vacuity.
    [Fact]
    public void The_Three_Height_Signs_Multiply_To_One()
    {
        for (int n = 1; n <= 4; n++)
        {
            var seenMinus = new HashSet<char>();
            foreach (var s in LetterCube.Strings(n))
            {
                var p = LetterCube.Coordinates(s);
                string letters = s.ToString(n);
                int product = 1;
                foreach (var (axis, k) in new[] { ('Z', p.KZ), ('X', p.KX), ('Y', p.KY) })
                {
                    int anticommuting = letters.Count(c => c != 'I' && c != axis);
                    int sign = anticommuting % 2 == 0 ? 1 : -1;
                    Assert.Equal(k % 2 == 0 ? 1 : -1, sign);
                    if (sign == -1) seenMinus.Add(axis);
                    product *= sign;
                }
                Assert.Equal(1, product);
            }
            Assert.Equal(new HashSet<char> { 'Z', 'X', 'Y' }, seenMinus);
        }
    }

    // ---- the steps (§8, gate S9) ----

    static readonly LetterCube.Point O = new(0, 0, 0);

    // [T, sigma] is 0 when they commute and 2 i^k Target when they anticommute (T sigma = i^k Target, Target the
    // phase-free product): every placed term against every
    // string on two sites, judged by the dense commutator built letter by letter, compared exactly.
    [Fact]
    public void The_Commutator_Coefficient_Is_The_Dense_Commutator()
    {
        foreach (var t in LetterCube.Strings(2))
            foreach (var s in LetterCube.Strings(2))
            {
                var T = DenseString(t.ToString(2));
                var S = DenseString(s.ToString(2));
                var ts = Mul(T, S);
                var st = Mul(S, T);
                var c = LetterCube.CommutatorCoefficient(t, s);
                var expected = new Complex[4, 4];
                if (c is { } r)
                {
                    var target = DenseString(r.Target.ToString(2));
                    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) expected[i, j] = 2 * Phase(r.PhasePower) * target[i, j];
                }
                for (int i = 0; i < 4; i++)
                    for (int j = 0; j < 4; j++)
                        Assert.True(ts[i, j] - st[i, j] == expected[i, j]);
            }
    }

    // §8, gate S9(a): every nonzero move of a two-site term P (x) Q changes w by exactly one; a bond P (x) P steps
    // +-2 along exactly one axis, never P's own, and ZZ moves only k_X and k_Y, XX only k_Z and k_Y, YY only k_Z and
    // k_X; a mixed term is not an axis step (X (x) Y sends Y (x) I to Z (x) Y, a step (0, 1, 1)).
    [Fact]
    public void A_Bond_Steps_To_The_Adjacent_Plane_And_P_P_Along_One_Axis()
    {
        foreach (char p in "XYZ")
            foreach (char q in "XYZ")
            {
                var term = PauliString.Parse($"{p}{q}");
                var axesSeen = new HashSet<char>();
                foreach (var s in LetterCube.Strings(2))
                {
                    if (LetterCube.Step(term, s) is not { } r) continue;
                    Assert.Equal(1, Math.Abs(LetterCube.Weight(r.Target) - LetterCube.Weight(s)));
                    if (p != q) continue;
                    var d = r.Step;
                    var nonzero = new[] { ('Z', d.KZ), ('X', d.KX), ('Y', d.KY) }.Where(a => a.Item2 != 0).ToList();
                    Assert.Single(nonzero);
                    Assert.Equal(2, Math.Abs(nonzero[0].Item2));
                    Assert.NotEqual(p, nonzero[0].Item1);
                    axesSeen.Add(nonzero[0].Item1);
                }
                if (p == q) Assert.Equal("XYZ".Where(c => c != p).ToHashSet(), axesSeen);
            }
        var mixed = LetterCube.Step(PauliString.Parse("XY"), PauliString.Parse("YI"));
        Assert.NotNull(mixed);
        Assert.Equal("ZY", mixed!.Value.Target.ToString(2));
        Assert.Equal(new LetterCube.Point(0, 1, 1), mixed.Value.Step);
    }

    // §8, gate S9(a): a one-site field P keeps w and steps (+-1, -+1) on the face diagonal of the plane k_P = const.
    [Fact]
    public void A_Field_Steps_On_A_Face_Diagonal()
    {
        foreach (char p in "XYZ")
        {
            int moved = 0;
            foreach (var s in LetterCube.Strings(1))
            {
                if (LetterCube.Step(PauliString.Parse(p.ToString()), s) is not { } r) continue;
                moved++;
                Assert.Equal(LetterCube.Weight(s), LetterCube.Weight(r.Target));
                var d = r.Step;
                int own = p switch { 'Z' => d.KZ, 'X' => d.KX, _ => d.KY };
                Assert.Equal(0, own);
                Assert.Equal(0, d.KZ + d.KX + d.KY);
                Assert.Equal(2, Math.Abs(d.KZ) + Math.Abs(d.KX) + Math.Abs(d.KY));
            }
            Assert.Equal(2, moved);                                  // the two letters other than I and P
        }
    }

    // §8, gate S9(b): on the chain at N = 3 every move of bonds of the XYZ family with no field is an axis step. The
    // moves are read term by term, so the coefficients never enter: the term sets {XX, YY, ZZ} (Heisenberg, XXZ, any
    // triple of bond weights), {XX, YY}, {ZZ} and {XX} cover every such chain. An X field adds face diagonals in the
    // plane k_X = const.
    [Fact]
    public void An_XYZ_Chain_Moves_Only_Along_The_Axes_And_A_Field_Adds_Face_Diagonals()
    {
        static bool Axis(LetterCube.Point d)
            => new[] { d.KZ, d.KX, d.KY }.Count(v => v != 0) == 1 && Math.Abs(d.KZ + d.KX + d.KY) == 2;
        foreach (var bonds in new[] { new[] { "XX", "YY", "ZZ" }, new[] { "XX", "YY" }, new[] { "ZZ" }, new[] { "XX" } })
        {
            var moves = LetterCube.Moves(LetterCube.ChainTerms(bonds, 3), 3);
            Assert.NotEmpty(moves);
            Assert.All(moves, d => Assert.True(Axis(d)));
        }
        var withField = LetterCube.Moves(LetterCube.ChainTerms(new[] { "XX", "YY", "ZZ", "X" }, 3), 3);
        Assert.Contains(withField, d => !Axis(d));
        Assert.All(withField.Where(d => !Axis(d)), d => Assert.True(d.KX == 0 && d.KZ == -d.KY && Math.Abs(d.KZ) == 1));
    }

    // §8: the parity rule's 0. The moves of XX + YY that keep k_Z are exactly its steps along k_X and k_Y; every
    // other move changes k_Z by +-2.
    [Fact]
    public void The_Parity_Rules_Zero_Is_A_Step_Along_Another_Axis()
    {
        var moves = LetterCube.Moves(LetterCube.ChainTerms(new[] { "XX", "YY" }, 3), 3);
        Assert.Equal(
            new HashSet<LetterCube.Point> { new(0, 2, 0), new(0, -2, 0), new(0, 0, 2), new(0, 0, -2) },
            moves.Where(d => d.KZ == 0).ToHashSet());
        Assert.Equal(new HashSet<LetterCube.Point> { new(2, 0, 0), new(-2, 0, 0) }, moves.Where(d => d.KZ != 0).ToHashSet());
    }

    // The edges at N = 3, pinned against the Python primitive's cube_edges (12, 12, 8 and 22 for Heisenberg, XY,
    // Ising and Heisenberg with an X field); the identity, which commutes with everything, lies on no edge; and a
    // three-site term XYZ at N = 4 makes the zero step, which Moves keeps and Edges drops (42 edges in Python).
    [Fact]
    public void The_Edges_Are_Axis_Steps_Between_Reached_Points()
    {
        foreach (var (templates, count) in new[] { (new[] { "XX", "YY", "ZZ" }, 12), (new[] { "XX", "YY" }, 12),
                                                   (new[] { "ZZ" }, 8), (new[] { "XX", "YY", "ZZ", "X" }, 22) })
            Assert.Equal(count, LetterCube.Edges(LetterCube.ChainTerms(templates, 3), 3).Count);
        var xyz = LetterCube.ChainTerms(new[] { "XYZ" }, 4);
        Assert.Contains(O, LetterCube.Moves(xyz, 4));
        var xyzEdges = LetterCube.Edges(xyz, 4);
        Assert.Equal(42, xyzEdges.Count);
        Assert.DoesNotContain(xyzEdges, e => e.Item1 == e.Item2);
        var terms = LetterCube.ChainTerms(new[] { "XX", "YY", "ZZ" }, 3);
        var moves = LetterCube.Moves(terms, 3);
        var points = LetterCube.Points(3);
        foreach (var (a, b) in LetterCube.Edges(terms, 3))
        {
            Assert.True(points.ContainsKey(a) && points.ContainsKey(b));
            var d = new LetterCube.Point(b.KZ - a.KZ, b.KX - a.KX, b.KY - a.KY);
            Assert.True(moves.Contains(d) || moves.Contains(new LetterCube.Point(-d.KZ, -d.KX, -d.KY)));
        }
        Assert.DoesNotContain(LetterCube.Edges(terms, 3), e => e.Item1 == O || e.Item2 == O);
    }

    // ---- the arrows (§9, gates M8, M9) ----

    internal static LetterCube.Gauss G(long re, long im = 0) => new(re, im);

    internal static Complex[,] ToComplex(LetterCube.Gauss[,] g)
    {
        var c = new Complex[2, 2];
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) c[i, j] = new Complex(g[i, j].Re, g[i, j].Im);
        return c;
    }

    internal static Complex[,] Dag(Complex[,] a)
    {
        var d = new Complex[2, 2];
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) d[i, j] = Complex.Conjugate(a[j, i]);
        return d;
    }

    // The transfer matrix, 4 T[a, b] = 2 Tr(P_a D(P_b)), judged by the dissipator built densely in complex numbers
    // here, for loss, gain, the three Pauli jumps, the unital non-Pauli jump X + Z and an arbitrary Gaussian jump.
    [Fact]
    public void The_Transfer_Matrix_Is_The_Dense_Dissipator_Read_On_The_Letters()
    {
        var jumps = new[]
        {
            LetterCube.Lowering, LetterCube.Raising, LetterCube.LetterMatrix('X'), LetterCube.LetterMatrix('Y'),
            LetterCube.LetterMatrix('Z'), new[,] { { G(1), G(1) }, { G(1), G(-1) } },
            new[,] { { G(1, 1), G(2) }, { G(-1), G(0, 3) } },
        };
        foreach (var jg in jumps)
            foreach (long rate in new long[] { 1, 3 })
            {
                var t4 = LetterCube.TransferTimesFour(jg, rate);
                var J = ToComplex(jg);
                var Jd = Dag(J);
                var JdJ = Mul(Jd, J);
                for (int b = 0; b < 4; b++)
                {
                    var Pb = Letter("IXYZ"[b]);
                    var sandwich = Mul(J, Mul(Pb, Jd));
                    var left = Mul(JdJ, Pb);
                    var right = Mul(Pb, JdJ);
                    var D = new Complex[2, 2];
                    for (int i = 0; i < 2; i++)
                        for (int j = 0; j < 2; j++)
                            D[i, j] = rate * (sandwich[i, j] - 0.5 * (left[i, j] + right[i, j]));
                    for (int a = 0; a < 4; a++)
                    {
                        var prod = Mul(Letter("IXYZ"[a]), D);
                        var fourT = 2 * (prod[0, 0] + prod[1, 1]);
                        Assert.True(fourT == new Complex(t4[a, b].Re, t4[a, b].Im));
                    }
                }
                // what leaves I is the commutator: 4 T[a, I] = 2 r Tr(P_a [J, J^dagger]) for a != I, so an arrow leaves
                // I exactly when J is not normal
                var comm = Mul(J, Jd);
                var comm2 = Mul(Jd, J);
                bool normal = true;
                for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) if (comm[i, j] != comm2[i, j]) normal = false;
                for (int a = 1; a < 4; a++)
                {
                    var pc = Mul(Letter("IXYZ"[a]), comm);
                    var pc2 = Mul(Letter("IXYZ"[a]), comm2);
                    var expected = 2 * rate * (pc[0, 0] + pc[1, 1] - pc2[0, 0] - pc2[1, 1]);
                    Assert.True(expected == new Complex(t4[a, 0].Re, t4[a, 0].Im));
                }
                Assert.Equal(!normal, LetterCube.Arrows(t4).Any(x => x.From == 'I'));
            }
    }

    // §9, gate M8: sigma^- at rate r is the lights r/4 along X and along Y (heights r/2, r/2, r on X, Y, Z, the cube's
    // height 2(r/4)(k_X + k_Y)) plus exactly one arrow, I -> Z with coefficient +r.
    [Fact]
    public void Damping_Is_A_Height_And_One_Arrow()
    {
        foreach (long r in new long[] { 1, 4 })
        {
            var t4 = LetterCube.TransferTimesFour(LetterCube.Lowering, r);
            var h4 = LetterCube.HeightsTimesFour(t4);
            Assert.Equal(new[] { G(0), G(2 * r), G(2 * r), G(4 * r) }, h4);
            foreach (char c in "IXYZ")
                Assert.Equal(G(LetterCube.Height(LetterCube.Coordinates(c.ToString()), 0, r, r)), h4["IXYZ".IndexOf(c)]);
            var arrows = LetterCube.Arrows(t4);
            Assert.Single(arrows);
            Assert.Equal(('I', 'Z', G(4 * r)), arrows[0]);
        }
    }

    // A Pauli jump is a height and no arrow: P at rate r charges the two letters anticommuting with P the rate 2r,
    // the cube's height with gamma_P = r.
    [Fact]
    public void A_Pauli_Jump_Is_A_Height_Alone()
    {
        foreach (char p in "XYZ")
        {
            var t4 = LetterCube.TransferTimesFour(LetterCube.LetterMatrix(p), 2);
            Assert.Empty(LetterCube.Arrows(t4));
            var h4 = LetterCube.HeightsTimesFour(t4);
            foreach (char c in "IXYZ")
            {
                var pt = LetterCube.Coordinates(c.ToString());
                long height = p switch { 'Z' => LetterCube.Height(pt, 2, 0, 0), 'X' => LetterCube.Height(pt, 0, 2, 0), _ => LetterCube.Height(pt, 0, 0, 2) };
                Assert.Equal(G(4 * height), h4["IXYZ".IndexOf(c)]);
            }
        }
    }

    // §9: gain carries the arrow with the other sign; a thermal bath (loss g_down, gain g_up) has the heights of the
    // total rate r = g_down + g_up, [0, r/2, r/2, r], and its one arrow carries the net rate g_down - g_up (F84's);
    // at equal rates the arrows cancel and the lights remain (gate M8's infinite temperature).
    [Fact]
    public void Gain_Turns_The_Arrow_And_Equal_Rates_Cancel_It()
    {
        var up = LetterCube.Arrows(LetterCube.TransferTimesFour(LetterCube.Raising, 1));
        Assert.Equal(new[] { ('I', 'Z', G(-4)) }, up);
        foreach (var (down, gain) in new[] { (3L, 1L), (2L, 5L), (4L, 4L) })
        {
            var t4 = LetterCube.TransferTimesFour(new[] { (LetterCube.Lowering, down), (LetterCube.Raising, gain) });
            long r = down + gain;
            Assert.Equal(new[] { G(0), G(2 * r), G(2 * r), G(4 * r) }, LetterCube.HeightsTimesFour(t4));
            var arrows = LetterCube.Arrows(t4);
            if (down == gain) Assert.Empty(arrows);
            else Assert.Equal(new[] { ('I', 'Z', G(4 * (down - gain))) }, arrows);
        }
    }

    // An arrow out of I is the non-unital part: a normal jump (J J^dagger = J^dagger J, Hermitian ones among them)
    // sends nothing out of I, and X + Z, unital but not a Pauli string, has arrows between X and Z instead.
    [Fact]
    public void Only_A_NonNormal_Jump_Has_An_Arrow_Out_Of_I()
    {
        var xz = LetterCube.Arrows(LetterCube.TransferTimesFour(new[,] { { G(1), G(1) }, { G(1), G(-1) } }, 1));
        Assert.NotEmpty(xz);
        Assert.DoesNotContain(xz, a => a.From == 'I');
        Assert.All(xz, a => Assert.True((a.From, a.To) is ('X', 'Z') or ('Z', 'X')));
        var phase = LetterCube.Arrows(LetterCube.TransferTimesFour(new[,] { { G(0, 1), G(0) }, { G(0), G(1) } }, 1));
        Assert.DoesNotContain(phase, a => a.From == 'I');                       // diag(i, 1), normal, not Hermitian
        Assert.Contains(LetterCube.Arrows(LetterCube.TransferTimesFour(LetterCube.Lowering, 1)), a => a.From == 'I');
    }

    // ---- the moves (§9) ----

    // The one-site closure of the generators (one-sided X and Z on either side, the letter swap X <-> Z, the
    // quarter-turn about Z, the transpose) holds each of the fourteen named uniform moves, once modulo a global phase;
    // its size is pinned at 192.
    [Fact]
    public void The_Closure_Holds_Every_Named_Move()
    {
        var closure = LetterCube.Closure();
        Assert.Equal(192, closure.Count);
        var keys = closure.Select(m => m.Key).ToHashSet();
        var named = LetterCube.TableMoves(1).Select(m => m.Sites[0].Key).ToList();
        Assert.Equal(14, named.Count);
        Assert.Equal(14, named.Distinct().Count());        // distinct modulo a global phase: Key divides it out
        foreach (var k in named) Assert.Contains(k, keys);
        Assert.All(closure, m => Assert.Equal(4, m.Image.Distinct().Count()));
    }

    static Complex Phase(int k) => (k % 4) switch { 0 => 1, 1 => Complex.ImaginaryOne, 2 => -1, _ => -Complex.ImaginaryOne };

    // ---- a state read as words ----

    // Small Gaussian-integer states, pure and mixed: every entry, product and trace below is an integer exactly
    // representable in a double, so the dense route is exact.
    static IEnumerable<Complex[,]> IntegerStates(int n, int seed)
    {
        var rng = new Random(seed);
        int d = 1 << n;
        Complex[] Vector() => Enumerable.Range(0, d).Select(_ => new Complex(rng.Next(-2, 3), rng.Next(-2, 3))).ToArray();
        for (int t = 0; t < 6; t++)
        {
            var rho = Outer(Vector());
            if (t % 2 == 1) rho = Add(rho, Outer(Vector()));
            yield return rho;
        }
    }

    static Complex[,] Outer(Complex[] psi)
    {
        int d = psi.Length;
        var m = new Complex[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) m[i, j] = psi[i] * Complex.Conjugate(psi[j]);
        return m;
    }

    static Complex[,] Add(Complex[,] a, Complex[,] b)
    {
        int d = a.GetLength(0);
        var c = new Complex[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) c[i, j] = a[i, j] + b[i, j];
        return c;
    }

    static Complex[,] Transposed(Complex[,] a)
    {
        int d = a.GetLength(0);
        var t = new Complex[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) t[i, j] = a[j, i];
        return t;
    }

    static LetterCube.Gauss Exact(Complex c)
    {
        Assert.True(c.Real == Math.Round(c.Real) && c.Imaginary == Math.Round(c.Imaginary), $"{c} is not a Gaussian integer");
        return G((long)c.Real, (long)c.Imaginary);
    }

    // a[sigma] = Tr(rho sigma), densely
    static Dictionary<PauliString, LetterCube.Gauss> Amounts(Complex[,] rho, int n)
    {
        var a = new Dictionary<PauliString, LetterCube.Gauss>();
        foreach (var s in LetterCube.Strings(n))
        {
            var m = Mul(rho, DenseString(s.ToString(n)));
            Complex tr = 0;
            for (int i = 0; i < m.GetLength(0); i++) tr += m[i, i];
            var g = Exact(tr);
            if (!g.IsZero) a[s] = g;
        }
        return a;
    }

    static void SameAmounts(IReadOnlyDictionary<PauliString, LetterCube.Gauss> a, IReadOnlyDictionary<PauliString, LetterCube.Gauss> b, int n)
    {
        Assert.Equal(a.Count, b.Count);
        foreach (var (s, v) in a)
        {
            Assert.True(b.TryGetValue(s, out var w), $"{s.ToString(n)} missing");
            Assert.Equal(v, w);
        }
    }

    // The height counts the sites where ket and bra disagree: the weight on height k is 2^N times the sum of |rho_ij|^2
    // over the entries whose indices differ in k bits, a route that never sees a word. Exact for pure and mixed states,
    // N = 1..4, and for the operators rho X^N, whose amounts are complex; for the states the weights add to
    // 2^N Tr(rho^2). Pinned: the cat pair and the cat on three bits sit half on the quiet edge and half on the far edge,
    // the W state of three bits a third at height 0 and two thirds at height 2.
    [Fact]
    public void The_Height_Weights_Count_Where_Ket_And_Bra_Disagree()
    {
        for (int n = 1; n <= 4; n++)
            foreach (var rho in IntegerStates(n, 17 + n))
            {
                int d = 1 << n;
                foreach (var m in new[] { rho, Mul(rho, DenseString(new string('X', n))) })
                {
                    var w = LetterCube.HeightWeights(Amounts(m, n), n);
                    var byBits = new long[n + 1];
                    for (int i = 0; i < d; i++)
                        for (int j = 0; j < d; j++)
                        {
                            var e = Exact(m[i, j]);
                            byBits[BitOperations.PopCount((uint)(i ^ j))] += d * (e.Re * e.Re + e.Im * e.Im);
                        }
                    Assert.Equal(byBits, w);
                }
                Complex purity = 0;
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) purity += rho[i, j] * rho[j, i];
                Assert.Equal(d * Exact(purity).Re, LetterCube.HeightWeights(Amounts(rho, n), n).Sum());
            }
        var cat2 = new Dictionary<PauliString, LetterCube.Gauss>
        {
            [PauliString.Parse("II")] = G(1), [PauliString.Parse("XX")] = G(1),
            [PauliString.Parse("YY")] = G(-1), [PauliString.Parse("ZZ")] = G(1),
        };
        Assert.Equal(new long[] { 2, 0, 2 }, LetterCube.HeightWeights(cat2, 2));
        var e8 = new Complex[8];
        e8[0] = e8[7] = 1;
        Assert.Equal(new long[] { 16, 0, 0, 16 }, LetterCube.HeightWeights(Amounts(Outer(e8), 3), 3));
        var w3 = new Complex[8];
        w3[1] = w3[2] = w3[4] = 1;
        Assert.Equal(new long[] { 24, 0, 48, 0 }, LetterCube.HeightWeights(Amounts(Outer(w3), 3), 3));
    }

    // The one-sided shift sigma P^N = phase image, judged against the dense product for every word, N = 1..3, and on
    // the amounts of rho P^N for the integer states; for P = X the image is RightByXN's and its point RAsPoint's.
    [Fact]
    public void The_Shift_Carries_Each_Word_To_One_Word_With_A_Unit()
    {
        for (int n = 1; n <= 3; n++)
            foreach (char p in "XYZ")
            {
                var pn = DenseString(new string(p, n));
                foreach (var s in LetterCube.Strings(n))
                {
                    var (image, phase) = LetterCube.RightShift(s, p, n);
                    var lhs = Mul(DenseString(s.ToString(n)), pn);
                    var rhs = DenseString(image.ToString(n));
                    var u = new Complex(phase.Re, phase.Im);
                    for (int i = 0; i < 1 << n; i++)
                        for (int j = 0; j < 1 << n; j++)
                            Assert.Equal(lhs[i, j], u * rhs[i, j]);
                    if (p == 'X')
                    {
                        Assert.Equal(LetterCube.RightByXN(s, n), image);
                        Assert.Equal(LetterCube.RAsPoint(LetterCube.Coordinates(s), n), LetterCube.Coordinates(image));
                    }
                }
                foreach (var rho in IntegerStates(n, 31 + n))
                    SameAmounts(Amounts(Mul(rho, pn), n), LetterCube.RightShift(Amounts(rho, n), p, n), n);
            }
    }

    // sigma^T = (-1)^{n_Y} sigma against the dense transpose, and the amounts of rho^T, which for these Hermitian
    // states are the amounts of rho* (Y the only letter with imaginary entries).
    [Fact]
    public void The_Transpose_Turns_The_Sign_Of_The_Odd_Y_Words()
    {
        for (int n = 1; n <= 3; n++)
        {
            foreach (var s in LetterCube.Strings(n))
            {
                var m = DenseString(s.ToString(n));
                var t = Transposed(m);
                int sign = LetterCube.TransposeSign(s);
                for (int i = 0; i < 1 << n; i++)
                    for (int j = 0; j < 1 << n; j++)
                        Assert.Equal(t[i, j], sign * m[i, j]);
            }
            foreach (var rho in IntegerStates(n, 43 + n))
            {
                var transposed = LetterCube.Transpose(Amounts(rho, n));
                SameAmounts(Amounts(Transposed(rho), n), transposed, n);
                var conj = new Complex[1 << n, 1 << n];
                for (int i = 0; i < 1 << n; i++) for (int j = 0; j < 1 << n; j++) conj[i, j] = Complex.Conjugate(rho[i, j]);
                SameAmounts(Amounts(conj, n), transposed, n);
            }
        }
    }

    [Fact]
    public void The_State_Readings_Refuse_Words_Beyond_The_Sites()
    {
        Assert.Throws<ArgumentException>(() => LetterCube.RightShift(PauliString.Parse("IIX"), 'X', 2));
        Assert.Throws<ArgumentException>(() => LetterCube.RightShift(PauliString.Parse("X"), 'I', 1));
        Assert.Throws<ArgumentException>(() => LetterCube.HeightWeights(new Dictionary<PauliString, LetterCube.Gauss> { [PauliString.Parse("IZ")] = G(1) }, 1));
    }

    // ---- dense helpers, built letter by letter (the second route) ----

    internal static Complex[,] Letter(char c) => c switch
    {
        'I' => new Complex[,] { { 1, 0 }, { 0, 1 } },
        'X' => new Complex[,] { { 0, 1 }, { 1, 0 } },
        'Y' => new Complex[,] { { 0, -Complex.ImaginaryOne }, { Complex.ImaginaryOne, 0 } },
        'Z' => new Complex[,] { { 1, 0 }, { 0, -1 } },
        _ => throw new ArgumentException(c.ToString()),
    };

    internal static Complex[,] Kron(Complex[,] a, Complex[,] b)
    {
        int ra = a.GetLength(0), rb = b.GetLength(0);
        var k = new Complex[ra * rb, ra * rb];
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ra; j++)
                for (int p = 0; p < rb; p++)
                    for (int q = 0; q < rb; q++)
                        k[i * rb + p, j * rb + q] = a[i, j] * b[p, q];
        return k;
    }

    internal static Complex[,] DenseString(string letters)
    {
        var m = Letter(letters[0]);
        for (int l = 1; l < letters.Length; l++) m = Kron(m, Letter(letters[l]));
        return m;
    }

    internal static Complex[,] Mul(Complex[,] a, Complex[,] b)
    {
        int d = a.GetLength(0);
        var c = new Complex[d, d];
        for (int i = 0; i < d; i++)
            for (int k = 0; k < d; k++)
            {
                if (a[i, k] == Complex.Zero) continue;
                for (int j = 0; j < d; j++) c[i, j] += a[i, k] * b[k, j];
            }
        return c;
    }

    static long Multinomial(int n, int nx, int ny, int nz)
    {
        BigInteger f(int m) { BigInteger r = 1; for (int i = 2; i <= m; i++) r *= i; return r; }
        return (long)(f(n) / (f(nx) * f(ny) * f(nz) * f(n - nx - ny - nz)));
    }
}
