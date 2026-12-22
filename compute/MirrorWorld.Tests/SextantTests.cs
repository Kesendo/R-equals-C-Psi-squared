using System.Numerics;
using MirrorWorld;
using static MirrorWorldTests.LetterCubeTests;

namespace MirrorWorldTests;

// From-below guard for the sextant (built 2026-10-14 beside docs/THE_ONE_SQUARE.md §9): a setting read against the
// letter cube, every move asked the relation form of §9's two questions on the full generator, exactly. Judged by the
// verdicts §9 and its gates already hold (Z dephasing, loss, a thermal bath, F1's Pi_Z), a jump with a trace, the
// sign of L_H against a dense commutator, and every verdict against the generator built densely in the matrix-unit
// basis at N = 2.
public class SextantTests
{
    static readonly World W = new();

    [Fact]
    public void The_Sextant_Owns_The_Verdict_And_The_Search_And_Inherits_The_Cube()
    {
        var sextant = new Sextant(new LetterCube(W));
        Assert.Equal(new[] { "verdict", "search", "decision", "sectors", "intertwining", "every value" }, sextant.Own);
        Assert.Equal(new[] { "coordinates", "height", "step", "arrow", "moves", "x", "y", "z" }, sextant.Inherited);
    }

    // ---- the two questions (§9, gates M1, M2, M5, M8, M9) ----

    static Sextant.Setting Heisenberg(int n, IEnumerable<(int, LetterCube.Gauss[,], long)> jumps)
        => Sextant.Setting.Chain(n, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) }, jumps);

    static IEnumerable<(int, LetterCube.Gauss[,], long)> Every(int n, LetterCube.Gauss[,] jump, long rate)
        => Sextant.Setting.OnEverySite(n, jump, rate);

    static Dictionary<string, Sextant.Reading> Table(Sextant.Setting s)
        => LetterCube.TableMoves(s.N).Select(m => Sextant.Ask(s, m)).ToDictionary(r => r.Move.Split(' ')[0] == "R," ? "R" : r.Move, r => r);

    // §9 under Z dephasing on the Heisenberg chain (gates M1, M2, M5): R and the shift by Y^N reflect with c = 2 sigma,
    // the shift by Z^N, the three turns, the quarter-turn about Z and the swap X <-> Y are copies, the transpose flips
    // L_H and keeps the dissipator, the quarter-turns about X and Y and the swaps that move Z are neither, and S_XY (the
    // turn by X^N then the shift by Z^N) is a copy. The transpose followed by R is F1's Pi_Z: S L S^-1 = -L - 2 sigma.
    [Fact]
    public void Under_Z_Dephasing_The_Table_Reads_As_Section_Nine()
    {
        const int n = 3;
        var t = Table(Heisenberg(n, Every(n, LetterCube.LetterMatrix('Z'), 1)));
        Assert.Equal(Sextant.Verdict.Reflection, t["R"].Verdict);
        Assert.Equal($"{2 * n}", t["R"].C);
        Assert.Equal(Sextant.Verdict.Reflection, t["the shift by Y^N (rho.Y^N)"].Verdict);
        foreach (var copy in new[] { "the shift by Z^N (rho.Z^N)", "the turn by X^N", "the turn by Y^N", "the turn by Z^N",
                                     "the quarter-turn about Z", "the letter swap X <-> Y", "S_XY: rho -> X^N rho Y^N" })
            Assert.Equal(Sextant.Verdict.Copy, t[copy].Verdict);
        Assert.Equal(Sextant.OnHamiltonian.Flips, t["the transpose"].OnH);
        Assert.Equal(Sextant.OnDissipator.Keeps, t["the transpose"].OnD);
        foreach (var broken in new[] { "the quarter-turn about X", "the quarter-turn about Y", "the letter swap X <-> Z", "the letter swap Y <-> Z" })
            Assert.Equal(Sextant.Verdict.Neither, t[broken].Verdict);
        var moves1 = LetterCube.TableMoves(1);
        var piZ = moves1.Single(m => m.Name == "the transpose").Sites[0].Then(moves1.Single(m => m.Name.StartsWith("R,")).Sites[0], "Pi_Z");
        var pi = Sextant.Ask(Heisenberg(n, Every(n, LetterCube.LetterMatrix('Z'), 1)), LetterCube.Move.Uniform(piZ, n));
        Assert.Equal(Sextant.Verdict.PiReflection, pi.Verdict);
        Assert.Equal((Sextant.OnHamiltonian.Flips, Sextant.OnDissipator.Reflects), (pi.OnH, pi.OnD));
        Assert.Equal($"{2 * n}", pi.C);
    }

    // One bit watched along Z with a field along X, Y or Z (§9's corner-shift row; the one bit with a field of
    // reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md). Read on the cube by hand first: the watching puts I
    // and Z on the quiet edge and X and Y on the far edge, and a field along P leaves I and P at rest and moves the
    // other two into each other. The X field moves Y and Z, one on each edge, and R (I <-> X, Y <-> Z) flips the height
    // and carries each pair onto itself: a reflection. The Y field moves X and Z, and the shift by Y (I <-> Y, X <-> Z)
    // does the same. The Z field moves X and Y, both on the far edge, and leaves I and Z at rest, both on the quiet
    // edge: a map that flips the height would carry the moving pair onto the resting one, so nothing reflects, and the
    // shift by Z is a copy. Pi_Z (the transpose, then R) needs a real field: it reflects under X, not under Y.
    [Fact]
    public void One_Watched_Bit_With_A_Field_Reads_As_The_Cube_By_Hand()
    {
        var moves1 = LetterCube.TableMoves(1);
        var piZ = LetterCube.Move.Uniform(moves1.Single(m => m.Name == "the transpose").Sites[0].Then(moves1.Single(m => m.Name.StartsWith("R,")).Sites[0], "Pi_Z"), 1);
        Sextant.Setting Bit(char? field) => new(1, field is { } f ? new[] { (PauliString.Parse(f.ToString()), 1L) } : Array.Empty<(PauliString, long)>(),
                                               Every(1, LetterCube.LetterMatrix('Z'), 1));
        const string shiftY = "the shift by Y^N (rho.Y^N)", shiftZ = "the shift by Z^N (rho.Z^N)";

        var none = Table(Bit(null));
        Assert.Equal(Sextant.Verdict.Reflection, none["R"].Verdict);
        Assert.Equal(Sextant.Verdict.Reflection, none[shiftY].Verdict);

        var x = Table(Bit('X'));
        Assert.Equal((Sextant.OnHamiltonian.Keeps, Sextant.OnDissipator.Reflects, Sextant.Verdict.Reflection), (x["R"].OnH, x["R"].OnD, x["R"].Verdict));
        Assert.Equal("2", x["R"].C);
        Assert.Equal((Sextant.OnHamiltonian.Breaks, Sextant.Verdict.Neither), (x[shiftY].OnH, x[shiftY].Verdict));
        Assert.Equal(Sextant.Verdict.PiReflection, Sextant.Ask(Bit('X'), piZ).Verdict);

        var y = Table(Bit('Y'));
        Assert.Equal((Sextant.OnHamiltonian.Keeps, Sextant.Verdict.Reflection), (y[shiftY].OnH, y[shiftY].Verdict));
        Assert.Equal("2", y[shiftY].C);
        Assert.Equal((Sextant.OnHamiltonian.Breaks, Sextant.Verdict.Neither), (y["R"].OnH, y["R"].Verdict));
        Assert.Equal(Sextant.Verdict.Neither, Sextant.Ask(Bit('Y'), piZ).Verdict);

        var z = Table(Bit('Z'));
        Assert.Equal(Sextant.Verdict.Copy, z[shiftZ].Verdict);
        Assert.Equal(Sextant.Verdict.Neither, z["R"].Verdict);
        Assert.Equal(Sextant.Verdict.Neither, z[shiftY].Verdict);

        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Bit('X')).Kind);
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Bit('Y')).Kind);
        Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(Bit('Z')).Kind);
        Assert.DoesNotContain(Sextant.Search(Bit('Z')), f => f.Reading.Verdict is Sextant.Verdict.Reflection or Sextant.Verdict.PiReflection);
    }

    // §9 under amplitude damping (gates M8, M9): a copy keeps the arrow (the turn by Z^N, the quarter-turn about Z),
    // the transpose keeps the damping and flips L_H, the turns by X^N and Y^N and every shift break, and S_XY turns
    // the arrow round: a reflection with c = sum of the rates, at loss alone and with gain beside it.
    [Fact]
    public void Under_Damping_A_Copy_Keeps_The_Arrow_And_S_XY_Turns_It_Round()
    {
        const int n = 3;
        var loss = Table(Heisenberg(n, Every(n, LetterCube.Lowering, 2)));
        Assert.Equal(Sextant.Verdict.Copy, loss["the turn by Z^N"].Verdict);
        Assert.Equal(Sextant.Verdict.Copy, loss["the quarter-turn about Z"].Verdict);
        Assert.Equal(Sextant.OnDissipator.Keeps, loss["the transpose"].OnD);
        Assert.Equal(Sextant.OnHamiltonian.Flips, loss["the transpose"].OnH);
        foreach (var broken in new[] { "the turn by X^N", "the turn by Y^N", "R", "the shift by Y^N (rho.Y^N)", "the shift by Z^N (rho.Z^N)" })
            Assert.Equal(Sextant.OnDissipator.Breaks, loss[broken].OnD);
        Assert.Equal(Sextant.Verdict.Reflection, loss["S_XY: rho -> X^N rho Y^N"].Verdict);
        Assert.Equal($"{n * 2}", loss["S_XY: rho -> X^N rho Y^N"].C);
        var jumps = Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1));
        var thermal = Table(Heisenberg(n, jumps));
        Assert.Equal(Sextant.Verdict.Reflection, thermal["S_XY: rho -> X^N rho Y^N"].Verdict);
        Assert.Equal($"{n * 4}", thermal["S_XY: rho -> X^N rho Y^N"].C);
        // at equal loss and gain the arrows cancel: the shift by Z^N reflects and the turns by X^N and Y^N are copies
        var hot = Table(Heisenberg(n, Every(n, LetterCube.Lowering, 2).Concat(Every(n, LetterCube.Raising, 2))));
        Assert.Equal(Sextant.Verdict.Reflection, hot["the shift by Z^N (rho.Z^N)"].Verdict);
        Assert.Equal(Sextant.Verdict.Copy, hot["the turn by X^N"].Verdict);
        Assert.Equal(Sextant.Verdict.Neither, hot["R"].Verdict);
    }

    // The search finds S_XY by itself: searching the whole closure on the thermal Heisenberg chain gives 4 copies and
    // 4 reflections, the reflections exactly S_XY composed with the copies, and nothing of Pi's shape; a longitudinal Z
    // field (odd under X^N) leaves no reflection at all.
    [Fact]
    public void The_Search_Finds_The_Thermal_Reflection_By_Itself()
    {
        const int n = 3;
        var jumps = Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)).ToList();
        var found = Sextant.Search(Heisenberg(n, jumps));
        var sxy = LetterCube.TableMoves(1).Single(m => m.Name.StartsWith("S_XY")).Sites[0].Key;
        Assert.Contains(found, f => f.Reading.Verdict == Sextant.Verdict.Reflection && f.Map.Key == sxy);
        Assert.All(found.Where(f => f.Reading.Verdict == Sextant.Verdict.Reflection), f => Assert.Equal($"{n * 4}", f.Reading.C));
        var copies = found.Where(f => f.Reading.Verdict == Sextant.Verdict.Copy).Select(f => f.Map).ToList();
        var reflections = found.Where(f => f.Reading.Verdict == Sextant.Verdict.Reflection).Select(f => f.Map.Key).ToHashSet();
        Assert.Equal(4, copies.Count);
        Assert.Equal(4, reflections.Count);
        Assert.DoesNotContain(found, f => f.Reading.Verdict == Sextant.Verdict.PiReflection);
        var sxyMap = LetterCube.TableMoves(1).Single(m => m.Name.StartsWith("S_XY")).Sites[0];
        Assert.True(reflections.SetEquals(copies.Select(c => c.Then(sxyMap).Key)));
        var loss = Sextant.Search(Heisenberg(n, Every(n, LetterCube.Lowering, 2)));
        Assert.Equal(4, loss.Count(f => f.Reading.Verdict == Sextant.Verdict.Copy));
        Assert.Equal(4, loss.Count(f => f.Reading.Verdict == Sextant.Verdict.Reflection));
        var withField = Sextant.Setting.Chain(n, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L), ("Z", 1L) }, jumps);
        Assert.DoesNotContain(Sextant.Search(withField), f => f.Reading.Verdict == Sextant.Verdict.Reflection);
    }

    // The verdicts judged densely on two sites, in the matrix-unit basis, compared exactly (every entry a small dyadic):
    // S L S^-1 against L, against -L^dagger - c and against -L - c, with L and its adjoint built from H and the jumps here (the adjoint Lindbladian
    // i[H, X] + sum r (J^dagger X J - {J^dagger J, X}/2)), for the 14 named moves and all 192 closure maps, on Heisenberg with loss and gain and on Heisenberg with Z
    // dephasing, where F1's Pi_Z is among the Pi-reflections.
    [Fact]
    public void The_Verdicts_Agree_With_The_Dense_Generator()
    {
        const int n = 2;
        int piSeen = 0;
        foreach (var jumps in new[] { Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)).ToList(),
                                      Every(n, LetterCube.LetterMatrix('Z'), 1).ToList() })
        {
        var setting = Heisenberg(n, jumps);
        var H = new Complex[4, 4];
        foreach (var (term, c) in setting.H) Acc(H, DenseString(term.ToString(n)), c);
        var Js = jumps.Select(j => (Site(n, j.Item1, ToComplex(j.Item2)), (double)j.Item3)).ToList();
        Complex[,] L(Complex[,] rho, bool adjoint)
        {
            var outm = new Complex[4, 4];
            var hr = Mul(H, rho); var rh = Mul(rho, H);
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++)
                    outm[i, j] = (adjoint ? Complex.ImaginaryOne : -Complex.ImaginaryOne) * (hr[i, j] - rh[i, j]);
            foreach (var (J, r) in Js)
            {
                var Jd = Dag4(J); var JdJ = Mul(Jd, J);
                var sand = adjoint ? Mul(Jd, Mul(rho, J)) : Mul(J, Mul(rho, Jd));
                var l = Mul(JdJ, rho); var rr = Mul(rho, JdJ);
                for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) outm[i, j] += r * (sand[i, j] - 0.5 * (l[i, j] + rr[i, j]));
            }
            return outm;
        }
        foreach (var move in LetterCube.TableMoves(n).Concat(LetterCube.Closure().Select(m => LetterCube.Move.Uniform(m, n, m.Describe()))))
        {
            // the move on a matrix: through the Pauli expansion, rho = sum_s c_s s / 4, each s sent to phase * image
            Complex[,] Apply(Complex[,] rho, bool inverse)
            {
                var outm = new Complex[4, 4];
                foreach (var s in LetterCube.Strings(n))
                {
                    var S = DenseString(s.ToString(n));
                    var coeff = Trace(Mul(S, rho)) / 4;
                    if (coeff == Complex.Zero) continue;
                    var (img, ph) = move.Apply(s);
                    var phase = new Complex(ph.Re, ph.Im);
                    if (inverse)
                    {
                        // the preimage of s: the string t with image s
                        var t = LetterCube.Strings(n).Single(u => move.Apply(u).Image == s);
                        var (_, pt) = move.Apply(t);
                        Acc(outm, DenseString(t.ToString(n)), coeff / new Complex(pt.Re, pt.Im));
                    }
                    else Acc(outm, DenseString(img.ToString(n)), coeff * phase);
                }
                return outm;
            }
            var reading = Sextant.Ask(setting, move);
            bool copy = true, refl = true, piRefl = true;
            double c = (double)reading.MinusTwoTraceTimesFour / (4 * reading.Dim);
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                {
                    var e = new Complex[4, 4]; e[i, j] = 1;
                    var sls = Apply(L(Apply(e, inverse: true), false), inverse: false);
                    var l = L(e, false);
                    var la = L(e, true);
                    for (int a = 0; a < 4; a++)
                        for (int b = 0; b < 4; b++)
                        {
                            if (sls[a, b] - l[a, b] != Complex.Zero) copy = false;
                            if (sls[a, b] + la[a, b] + c * e[a, b] != Complex.Zero) refl = false;
                            if (sls[a, b] + l[a, b] + c * e[a, b] != Complex.Zero) piRefl = false;
                        }
                }
            Assert.Equal(copy, reading.Verdict == Sextant.Verdict.Copy);
            Assert.Equal(refl && !copy, reading.Verdict == Sextant.Verdict.Reflection);
            Assert.Equal(piRefl && !copy && !refl, reading.Verdict == Sextant.Verdict.PiReflection);
            if (piRefl && !copy && !refl) piSeen++;
        }
        }
        Assert.True(piSeen > 0);                                         // the Pi branch is checked in the positive too
    }

    // The sign of L_H, which no verdict can see (every verdict is even under L_H -> -L_H): the stored Hamiltonian part
    // applied to every string on two sites equals 4(-i[H, sigma]) built densely here, compared exactly.
    [Fact]
    public void The_Hamiltonian_Part_Has_The_Right_Sign()
    {
        const int n = 2;
        var setting = Sextant.Setting.Chain(n, new[] { ("XX", 1L), ("YY", 2L), ("ZZ", 3L), ("X", 1L) }, Array.Empty<(int, LetterCube.Gauss[,], long)>());
        var H = new Complex[4, 4];
        foreach (var (term, c) in setting.H) Acc(H, DenseString(term.ToString(n)), c);
        foreach (var s in LetterCube.Strings(n))
        {
            var S = DenseString(s.ToString(n));
            var hs = Mul(H, S); var sh = Mul(S, H);
            var expected = new Complex[4, 4];
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) expected[i, j] = 4 * -Complex.ImaginaryOne * (hs[i, j] - sh[i, j]);
            var got = new Complex[4, 4];
            foreach (var ((row, col), v) in setting.HamiltonianTimesFour)
                if (col == s) Acc(got, DenseString(row.ToString(n)), new Complex(v.Re, v.Im));
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) Assert.True(expected[i, j] == got[i, j]);
        }
    }

    // A jump with a trace hides part of its dissipator in a commutator: 1 + iZ at rate 1 with a field Z on every site is
    // pure Z dephasing, so every map of the closure gets the same verdict as on pure Z dephasing, while the readings
    // part by part do not (the turn by X^N flips L_H, breaks the dissipator and is a copy of the whole).
    [Fact]
    public void A_Jump_With_A_Trace_Is_Read_On_The_Whole_Generator()
    {
        const int n = 2;
        var onePlusIZ = new[,] { { new LetterCube.Gauss(1, 1), LetterCube.Gauss.Zero }, { LetterCube.Gauss.Zero, new LetterCube.Gauss(1, -1) } };
        var hidden = Sextant.Setting.Chain(n, new[] { ("Z", 1L) }, Every(n, onePlusIZ, 1));
        var plain = Sextant.Setting.Chain(n, Array.Empty<(string, long)>(), Every(n, LetterCube.LetterMatrix('Z'), 1));
        foreach (var m in LetterCube.Closure())
        {
            var move = LetterCube.Move.Uniform(m, n);
            Assert.Equal(Sextant.Ask(plain, move).Verdict, Sextant.Ask(hidden, move).Verdict);
        }
        var turnX = Sextant.Ask(hidden, LetterCube.TableMoves(n).Single(m => m.Name == "the turn by X^N"));
        Assert.Equal(Sextant.Verdict.Copy, turnX.Verdict);
        Assert.Equal((Sextant.OnHamiltonian.Flips, Sextant.OnDissipator.Breaks), (turnX.OnH, turnX.OnD));
    }

    // F158 on a tilted axis: -3XX + 3YX under dephasing along X + Z at (2, 1). H uses one axis per site, (-1, 1, 0) on
    // site 0 and X on site 1, and a letter perpendicular to it and to the watched axis (1, 0, 1) anticommutes with
    // both, so the colour (X + Y - Z)⊗Y commutes with H and anticommutes with every jump. By a second route, dense
    // matrices built letter by letter that never see the masks: G·H = H·G and G·J = -J·G exactly, and the left
    // multiplication by G carries the generator (J² = 2, so σ = 6) to -L^dagger - 12 exactly, while a candidate the
    // search rejects, (X - Z)⊗Y, perpendicular to the watching but not to H's axis on site 0, does not. No theodolite
    // reading sees it (its factors are monomial, X + Y - Z is not). A Z field on site 0 asks of that site's colour to
    // commute with Z as well, a YY bond to be perpendicular to Y too; neither leaves a colour, and the odd traces then
    // say no, exactly. A Heisenberg bond asks one colour of a whole component: the normal of two sites' axes, or a
    // field's axis carried to a site without a field.
    [Fact]
    public void A_Colour_On_The_Circle_Witnesses_A_Tilted_Axis()
    {
        const int n = 2;
        var tilt = new[,] { { LetterCube.Gauss.One, LetterCube.Gauss.One }, { LetterCube.Gauss.One, -LetterCube.Gauss.One } };
        var jumps = new[] { (0, tilt, 2L), (1, tilt, 1L) };
        var s = Sextant.Setting.Chain(n, new[] { ("XX", -3L), ("YX", 3L) }, jumps);
        Assert.Equal(new[] { (1L, 1L, -1L), (0L, 1L, 0L) }, Sextant.CircleColour(s));
        var d = Sextant.Decide(s);
        Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
        Assert.Contains("G = (X + Y - Z)⊗Y", d.Detail);
        var t = new Theodolite.Setting(s.N, s.H, s.Jumps);
        foreach (var rel in new[] { Theodolite.Relation.Reflection, Theodolite.Relation.Pi })
        {
            Assert.Null(Theodolite.Read(t, rel));
            Assert.Null(Theodolite.ReadRelabelled(t, rel));
            Assert.Null(Theodolite.ReadRotated(t, rel));
            Assert.Null(Theodolite.ReadSectors(t, rel));
        }
        Assert.Contains("c = 12", d.Detail);

        int dd = 1 << n, dim = dd * dd;
        var H = new Complex[dd, dd];
        foreach (var (term, c) in s.H) Acc(H, DenseString(term.ToString(n)), c);
        var g0 = new Complex[2, 2]; Acc(g0, Letter('X'), 1); Acc(g0, Letter('Y'), 1); Acc(g0, Letter('Z'), -1);
        var G = Kron(g0, Letter('Y'));
        var j = new Complex[2, 2]; Acc(j, Letter('X'), 1); Acc(j, Letter('Z'), 1);
        Assert.True(Same(Mul(G, H), Mul(H, G)));
        foreach (var J in new[] { Site(n, 0, j), Site(n, 1, j) })
            Assert.True(Same(Mul(G, J), Neg(Mul(J, G))));

        // row-major vec: A·rho·B -> A ⊗ B^T
        var id = Site(n, 0, Letter('I'));
        var L = new Complex[dim, dim];
        Acc(L, Kron(H, id), -Complex.ImaginaryOne);
        Acc(L, Kron(id, Transpose(H)), Complex.ImaginaryOne);
        foreach (var (J, rate) in new[] { (Site(n, 0, j), 2), (Site(n, 1, j), 1) })
        {
            Acc(L, Kron(J, Conj(J)), rate);
            Acc(L, Kron(id, id), -2 * rate);                                // J² = 2: -½{J², ·} = -2·id
        }
        var S = Kron(G, id);
        var minus = Dag4(L);
        Acc(minus, Kron(id, id), 12);
        Assert.True(Same(Mul(S, L), Neg(Mul(minus, S))));
        var r0 = new Complex[2, 2]; Acc(r0, Letter('X'), 1); Acc(r0, Letter('Z'), -1);
        var rejected = Kron(Kron(r0, Letter('Y')), id);
        Assert.False(Same(Mul(rejected, L), Neg(Mul(minus, rejected))));            // the check can fail

        // a Heisenberg chain asks one colour of all its sites: under axes (2, 2, -1), (2, -1, -2), (2, 2, -1) it is
        // their normal (5, -2, 6), read from the axes of two sites; with one axis (1, 1, 0) everywhere and fields along
        // (1, -1, -2) on sites 0 and 1 only, it is that field's axis, carried to site 2
        LetterCube.Gauss[,] Axis(long x, long y, long z) => new[,] { { new LetterCube.Gauss(z, 0), new LetterCube.Gauss(x, -y) }, { new LetterCube.Gauss(x, y), new LetterCube.Gauss(-z, 0) } };
        var heis = new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) };
        var twoAxes = Sextant.Setting.Chain(3, heis, new[] { (0, Axis(2, 2, -1), 2L), (1, Axis(2, -1, -2), 2L), (2, Axis(2, 2, -1), 3L) });
        Assert.Equal(Enumerable.Repeat((5L, -2L, 6L), 3), Sextant.CircleColour(twoAxes));
        var ring = LetterCube.ChainTerms(new[] { "XX", "YY", "ZZ" }, 3).Select(t => (t, 1L))
            .Concat(new[] { "XIX", "YIY", "ZIZ" }.Select(t => (PauliString.Parse(t), 1L)))
            .Concat(new[] { ("XII", 1L), ("YII", -1L), ("ZII", -2L), ("IXI", 2L), ("IYI", -2L), ("IZI", -4L) }.Select(f => (PauliString.Parse(f.Item1), f.Item2)));
        var carried = new Sextant.Setting(3, ring, Enumerable.Range(0, 3).Select(l => (l, Axis(1, 1, 0), (long)(l + 1))));
        Assert.Equal(Enumerable.Repeat((1L, -1L, -2L), 3), Sextant.CircleColour(carried));

        var field = new Sextant.Setting(n, s.H.Append((PauliString.Parse("ZI"), 1L)), jumps);
        var yy = Sextant.Setting.Chain(n, new[] { ("XX", -3L), ("YX", 3L), ("YY", 1L) }, jumps);
        foreach (var broken in new[] { field, yy })
        {
            Assert.Null(Sextant.CircleColour(broken));
            Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(broken).Kind);
        }
    }

    // F138 off the letters (the open arc f138_clause_two_sweep, its tilted half; TiltedAxes holds the draws and the
    // rule). On F138's bond classes under dephasing along integer axes off the letters the cube's rule reads the
    // palindrome: a bond with coupling matrix W carries a colour a to W·a, so one colour per component, perpendicular
    // to every watched axis and along every field, for XXZ (Δ = 2) and XX + YY along Z or perpendicular to it; for ZZ
    // one colour per site, all along Z or all perpendicular to it.
    // Draws with a fixed seed on the three-site chain and ring and the four-site star are read against the sextant's
    // decision: every one is decided exactly, the rule agrees with every one, both answers occur, and F138's clauses
    // read with directions disagree with some. Two rows pin the two ways the clauses miss: three coplanar axes on a
    // Heisenberg chain pair (their normal (4, -3, -2) is the colour), which clause 1 forbids; two axes whose normal
    // (1, 0, 2) is neither along Z nor perpendicular to it do not pair on an XX + YY ring, which the clauses allow.
    [Fact]
    public void Off_The_Letters_The_Cube_Rule_Reads_F138s_Classes()
    {
        bool Read(TiltedAxes.Row row, string label)
        {
            var kind = Sextant.Decide(row.Setting(), colourLaw: false).Kind;   // without F169, the rule's own law, so the routes stay two
            Assert.True(kind is Sextant.Palindrome.Witnessed or Sextant.Palindrome.Obstructed, $"{label}: {kind}");
            Assert.True(row.Rule() == (kind == Sextant.Palindrome.Witnessed), $"{label}: rule {row.Rule()}, decision {kind}, {row}");
            return kind == Sextant.Palindrome.Witnessed;
        }
        var rnd = new Random(20261027);
        var three = TiltedAxes.Graphs(3);
        var star = TiltedAxes.Graphs(4).Single(g => g.Name == "star").Edges;
        int yes = 0, no = 0, clausesMiss = 0;
        for (int trial = 0; trial < 86; trial++)
        {
            var row = trial < 80 ? TiltedAxes.Draw(rnd, 3, three[trial % 2].Edges) : TiltedAxes.Draw(rnd, 4, star);   // the star costs more
            bool pairs = Read(row, $"trial {trial}");
            if (pairs) yes++; else no++;
            if (row.Clauses() != pairs) clausesMiss++;
        }
        Assert.True(yes > 0 && no > 0, $"yes {yes}, no {no}");
        Assert.True(clausesMiss > 0);

        var none = new (long X, long Y, long Z)[3];
        var coplanar = new TiltedAxes.Row(3, three[0].Edges, TiltedAxes.Classes[0], new (long, long, long)[] { (2, 2, 1), (1, 2, -1), (1, 0, 2) }, new[] { 2L, 1, 2 }, none);
        Assert.True(Read(coplanar, "coplanar"));
        Assert.False(coplanar.Clauses());
        Assert.Equal(Enumerable.Repeat((4L, -3L, -2L), 3), Sextant.CircleColour(coplanar.Setting()));
        var tiltedNormal = new TiltedAxes.Row(3, three[1].Edges, TiltedAxes.Classes[2], new (long, long, long)[] { (2, 0, -1), (2, 2, -1), (2, 2, -1) }, new[] { 3L, 2, 3 }, none);
        Assert.False(Read(tiltedNormal, "tilted normal"));
        Assert.True(tiltedNormal.Clauses());
        // ZZ takes one colour per site: axes perpendicular to Z with Z fields pair (every colour Z); a field on the
        // (1, 0, 1)-watched site 0 pairs along Y (perpendicular to Z and to the axis) and breaks along X + Y
        var zz = TiltedAxes.Classes[3];
        Assert.True(Read(new TiltedAxes.Row(3, three[0].Edges, zz, new (long, long, long)[] { (1, 1, 0), (1, -1, 0), (1, 2, 0) },
            new[] { 1L, 2, 3 }, new (long, long, long)[] { (0, 0, 1), (0, 0, -2), (0, 0, 0) }), "zz along"));
        var watched = new (long, long, long)[] { (1, 0, 1), (1, 0, 1), (1, 0, 1) };
        Assert.True(Read(new TiltedAxes.Row(3, three[0].Edges, zz, watched, new[] { 1L, 2, 1 },
            new (long, long, long)[] { (0, 1, 0), (0, 0, 0), (0, 0, 0) }), "zz across"));
        Assert.False(Read(new TiltedAxes.Row(3, three[0].Edges, zz, watched, new[] { 1L, 2, 1 },
            new (long, long, long)[] { (1, 1, 0), (0, 0, 0), (0, 0, 0) }), "zz across, field off"));

        // the colours are not necessary: the colouring page's stage E row (XX + YY chain, axes X, Z, Y, element
        // YYZ + ZXX) turned about Z, which the XX + YY bond does not see, puts two axes off the letters and keeps the
        // pairing. The rule finds no colour, and the sextant, which reads no sum of circle-letter strings, stays at
        // evidence (this pins that blind spot: when the sextant learns such sums, the expected kind becomes Witnessed);
        // the element, the turned sum (Y'Y'Z + ZX'X') with X' = X + 2Y and Y' = -2X + Y, commutes with H,
        // anticommutes with every jump and squares to 50, exactly, so F158 carries the palindrome at every rate
        var turned = new TiltedAxes.Row(3, three[0].Edges, TiltedAxes.Classes[2], new (long, long, long)[] { (1, 2, 0), (0, 0, 1), (-2, 1, 0) }, new[] { 1L, 2, 3 }, none);
        Assert.False(turned.Rule());
        Assert.Null(Sextant.CircleColour(turned.Setting()));
        Assert.Equal(Sextant.Palindrome.SymmetricModP, Sextant.Decide(turned.Setting()).Kind);
        Complex[,] Dir(long x, long y, long z) { var m = new Complex[2, 2]; Acc(m, Letter('X'), x); Acc(m, Letter('Y'), y); Acc(m, Letter('Z'), z); return m; }
        var H3 = new Complex[8, 8];
        foreach (var (term, c) in turned.Setting().H) Acc(H3, DenseString(term.ToString(3)), c);
        var U = new Complex[8, 8];
        Acc(U, Kron(Kron(Dir(-2, 1, 0), Dir(-2, 1, 0)), Letter('Z')), 1);
        Acc(U, Kron(Kron(Letter('Z'), Dir(1, 2, 0)), Dir(1, 2, 0)), 1);
        Assert.True(Same(Mul(U, H3), Mul(H3, U)));
        for (int l = 0; l < 3; l++)
        {
            var (x, y, z) = turned.Axes[l];
            var J = Site(3, l, Dir(x, y, z));
            Assert.True(Same(Mul(U, J), Neg(Mul(J, U))));
        }
        var fifty = new Complex[8, 8];
        Acc(fifty, Site(3, 0, Letter('I')), 50);
        Assert.True(Same(Mul(U, U), fifty));
        var single = Kron(Kron(Dir(-2, 1, 0), Dir(-2, 1, 0)), Letter('Z'));
        Assert.False(Same(Mul(single, H3), Mul(H3, single)));                        // one term alone does not commute
    }

    // F169, the colour law, as the sextant's answer. Heisenberg bonds on a connected graph with every site watched along
    // an integer axis: three coplanar axes off the letters on the four-site chain with every field along their normal
    // are WITNESSED, one field off the normal is OBSTRUCTED by the law (a no for every element); the five-site ring
    // with a right hinge at every site, its axes spanning space, is OBSTRUCTED by the law, and so is K4 at generic
    // axes, where every site has three neighbours. The noes meet a second route: an odd centred trace that is not
    // zero modulo a prime (the ninth on the ring, which the sextant reads after the law).
    [Fact]
    public void The_Colour_Law_Decides_Heisenberg_Rows_Both_Ways()
    {
        var chain = new[] { (0, 1), (1, 2), (2, 3) };
        var axes = new (long, long, long)[] { (2, 2, 1), (1, 2, -1), (1, 0, 2), (2, 2, 1) };
        var along = new TiltedAxes.Row(4, chain, TiltedAxes.Classes[0], axes, new[] { 1L, 2, 1, 3 }, new (long, long, long)[] { (4, -3, -2), (0, 0, 0), (-8, 6, 4), (0, 0, 0) });
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(along.Setting()).Kind);
        var off = along with { Fields = new (long, long, long)[] { (4, -3, -2), (1, 0, 0), (0, 0, 0), (0, 0, 0) } };
        var offDecision = Sextant.Decide(off.Setting());
        Assert.Equal(Sextant.Palindrome.Obstructed, offDecision.Kind);
        Assert.StartsWith("F169", offDecision.Detail);
        Assert.NotNull(Sextant.OddTraceObstruction(off.Setting(), 256));

        var ring5 = Enumerable.Range(0, 5).Select(i => (i, (i + 1) % 5)).ToArray();
        var hinge = new TiltedAxes.Row(5, ring5, TiltedAxes.Classes[0], new (long, long, long)[] { (0, 0, 1), (0, 1, -1), (2, -1, 1), (1, -2, -1), (1, 0, -1) }, new[] { 1L, 1, 2, 1, 1 }, new (long, long, long)[5]);
        var hingeDecision = Sextant.Decide(hinge.Setting());
        Assert.Equal(Sextant.Palindrome.Obstructed, hingeDecision.Kind);
        Assert.StartsWith("F169", hingeDecision.Detail);
        Assert.Equal(9, Sextant.OddTraceObstruction(hinge.Setting(), 9)!.Value.Power);

        var k4 = TiltedAxes.Graphs(4).Single(g => g.Name == "K4").Edges;
        var outside = new TiltedAxes.Row(4, k4, TiltedAxes.Classes[0], new (long, long, long)[] { (1, 2, 0), (0, 1, 2), (2, 0, 1), (1, -1, 2) }, new[] { 1L, 1, 1, 1 }, new (long, long, long)[4]);
        var k4Decision = Sextant.Decide(outside.Setting());
        Assert.Equal(Sextant.Palindrome.Obstructed, k4Decision.Kind);
        Assert.StartsWith("F169", k4Decision.Detail);
        Assert.Contains("span space", k4Decision.Detail);
        Assert.NotNull(Sextant.OddTraceObstruction(outside.Setting(), 256));

        // the law's own yes, asked apart (inside Decide the circle colour finds it first): the normal on every site
        var yes = Sextant.ColourLaw(along.Setting());
        Assert.Equal(Sextant.Palindrome.Witnessed, yes!.Kind);
        Assert.Contains("(4X - 3Y - 2Z)^⊗4", yes.Detail);
        // its causes named: a field along its own axis, axes spanning space, two colours where one is needed
        Assert.Contains("along its own site's axis", Sextant.ColourLaw(off.Setting())!.Detail);
        Assert.Contains("span space", hingeDecision.Detail);
        var line = new TiltedAxes.Row(3, chain.Take(2).ToArray(), TiltedAxes.Classes[0], Enumerable.Repeat((1L, 1L, 0L), 3).ToArray(), new[] { 1L, 1, 1 },
            new (long, long, long)[] { (1, -1, 0), (0, 0, 1), (0, 0, 0) });
        Assert.Contains("no single colour", Sextant.ColourLaw(line.Setting())!.Detail);

        // silent outside the hypotheses, every site watched: XXZ and XX + YY bonds, a second jump on a site, a site
        // watched at rate 0, a disconnected graph
        Assert.Null(Sextant.ColourLaw((along with { Class = TiltedAxes.Classes[1] }).Setting()));
        Assert.Null(Sextant.ColourLaw((along with { Class = TiltedAxes.Classes[2] }).Setting()));
        var s = along.Setting();
        var twice = new Sextant.Setting(4, s.H, s.Jumps.Append((0, s.Jumps[1].Jump, 1L)));
        Assert.Null(Sextant.ColourLaw(twice));
        var resting = new Sextant.Setting(4, s.H, s.Jumps.Select(j => j.Site == 2 ? (j.Site, j.Jump, 0L) : j));
        Assert.Null(Sextant.ColourLaw(resting));
        Assert.Null(Sextant.ColourLaw((along with { Edges = new[] { (0, 1), (2, 3) } }).Setting()));
    }

    // The handshake behind the law's no: since the sextant asks F169 before the traces, a no from the law is not
    // checked by them inside Decide. Here the two routes run apart on Heisenberg draws (the three-site chain and
    // ring, the four-site chain and star, small enough for the traces), the law read off the row (an admitted colour or none)
    // and the odd centred traces read up to the dimension: where the law finds no colour a trace obstructs, and where it
    // finds one every odd trace vanishes modulo both primes. Both answers occur.
    [Fact]
    public void The_Colour_Law_And_The_Odd_Traces_Meet_On_Every_Draw()
    {
        var rnd = new Random(20261027);
        var graphs = TiltedAxes.Graphs(3).Select(g => (3, g.Edges))
            .Concat(TiltedAxes.Graphs(4).Where(g => g.Name is "chain" or "star").Select(g => (4, g.Edges))).ToArray();
        int yes = 0, no = 0, fours = 0;
        for (int trial = 0; trial < 400 && (yes < 12 || no < 12); trial++)
        {
            var (n, edges) = graphs[trial % graphs.Length];
            var row = TiltedAxes.Draw(rnd, n, edges) with { Class = TiltedAxes.Classes[0] };
            Assert.True(TiltedAxes.ColourLawProven(n, edges, row.Axes));
            bool law = TiltedAxes.AdmittedColour(row.Axes, row.Fields) is not null;
            if (n == 4 && (law || fours >= 4)) continue;                       // a yes at N = 4 reads 128 powers of 256 x 256
            if (n == 4) fours++;
            var trace = Sextant.OddTraceObstruction(row.Setting(), 1 << (2 * n));
            Assert.True(law == (trace is null), $"law {(law ? "colour" : "none")}, traces {(trace is { } t ? $"Tr(M^{t.Power}) != 0 mod {t.Prime}" : "all vanish")}: {row}");
            if (law) yes++; else no++;
        }
        Assert.True(yes >= 12 && no >= 12, $"yes {yes}, no {no}");
        Assert.True(fours > 0);
    }

    static bool Same(Complex[,] a, Complex[,] b)
    {
        for (int i = 0; i < a.GetLength(0); i++) for (int k = 0; k < a.GetLength(1); k++) if (a[i, k] != b[i, k]) return false;
        return true;
    }

    static Complex[,] Neg(Complex[,] a) { var r = (Complex[,])a.Clone(); for (int i = 0; i < r.GetLength(0); i++) for (int k = 0; k < r.GetLength(1); k++) r[i, k] = -r[i, k]; return r; }

    static Complex[,] Conj(Complex[,] a) { var r = (Complex[,])a.Clone(); for (int i = 0; i < r.GetLength(0); i++) for (int k = 0; k < r.GetLength(1); k++) r[i, k] = Complex.Conjugate(r[i, k]); return r; }

    static Complex[,] Transpose(Complex[,] a) { int d = a.GetLength(0); var r = new Complex[d, d]; for (int i = 0; i < d; i++) for (int k = 0; k < d; k++) r[i, k] = a[k, i]; return r; }

    static void Acc(Complex[,] m, Complex[,] add, Complex k)
    {
        for (int i = 0; i < m.GetLength(0); i++) for (int j = 0; j < m.GetLength(1); j++) m[i, j] += k * add[i, j];
    }

    static Complex Trace(Complex[,] m) { Complex t = 0; for (int i = 0; i < m.GetLength(0); i++) t += m[i, i]; return t; }

    static Complex[,] Dag4(Complex[,] a)
    {
        int d = a.GetLength(0); var r = new Complex[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) r[i, j] = Complex.Conjugate(a[j, i]);
        return r;
    }

    static Complex[,] Site(int n, int l, Complex[,] one)
    {
        Complex[,] m = l == 0 ? one : Letter('I');
        for (int k = 1; k < n; k++) m = Kron(m, k == l ? one : Letter('I'));
        return m;
    }

    // ---- the no (the odd centred traces) and the decision ----

    // The sextant's three exact answers on settings §9 and F137 already hold: the thermal Heisenberg chain is WITNESSED
    // (S_XY's class); the warm DNA model (transverse X fields, ZZ, loss, gain and Z) is OBSTRUCTED at the third power,
    // so no element of any kind reflects it; DM bonds under loss, which F137 pairs by another route, are WITNESSED by the
    // theodolite, a site-local sandwich outside the closure. The cooled chain XX + 2XY + ZZ at rates (1, 2, 1) is
    // WITNESSED by the theodolite after the chain's reversal (its carrier, the reversal times a turn about Z); at
    // (1, 2, 3) the seventh trace obstructs, as experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md has it. YZ with Z fields
    // under X dephasing on one site and gain on the other, at (1, 3), stays SYMMETRIC-MOD-P (no instrument reads an
    // element there), and read only to the third power, OPEN. With no jumps the identity reflects (WITNESSED).
    [Fact]
    public void The_Sextant_Answers_Yes_No_And_Symmetric_Unseen()
    {
        const int n = 3;
        var thermal = Heisenberg(n, Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)));
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(thermal).Kind);
        var warm = Sextant.Setting.Chain(n, new[] { ("X", -1L), ("ZZ", 2L) },
            Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)).Concat(Every(n, LetterCube.LetterMatrix('Z'), 1)));
        var dWarm = Sextant.Decide(warm);
        Assert.Equal(Sextant.Palindrome.Obstructed, dWarm.Kind);
        Assert.Equal(3, Sextant.OddTraceObstruction(warm, 9)!.Value.Power);
        var dm = Sextant.Setting.Chain(n, new[] { ("XY", 1L), ("YX", -1L) }, Every(n, LetterCube.Lowering, 1));
        var dDm = Sextant.Decide(dm);
        Assert.Equal(Sextant.Palindrome.Witnessed, dDm.Kind);
        Assert.StartsWith("the theodolite", dDm.Detail);
        Assert.DoesNotContain(Sextant.Search(dm), f => f.Reading.Verdict is Sextant.Verdict.Reflection or Sextant.Verdict.PiReflection);
        Assert.Null(Sextant.OddTraceObstruction(dm, 64));                // the theodolite's yes meets no exact no
        // -3YY - YZ - 2XX under loss at (1, 0) is outside F158 (loss is no letter): the theodolite reads it in the frame
        // carrying X onto Z on the unwatched site
        var offAxis = Sextant.Setting.Chain(2, new[] { ("YY", -3L), ("YZ", -1L), ("XX", -2L) },
            new[] { (0, LetterCube.Lowering, 1L), (1, LetterCube.Lowering, 0L) });
        var dOff = Sextant.Decide(offAxis);
        Assert.Equal(Sextant.Palindrome.Witnessed, dOff.Kind);
        Assert.Contains("in the frame turning the axes ZX", dOff.Detail);
        // an unwatched site drops its jump and the end count decides (F158 section (a)): -3XY with fields -2X under Z
        // dephasing at (0, 3), X conserved on site 0 and no element of the closure reflecting, is witnessed there; so
        // is the same setting with a loss jump at rate zero on site 0, the same generator
        var unwatched = Sextant.Setting.Chain(2, new[] { ("XY", -3L), ("X", -2L) },
            new[] { (0, LetterCube.LetterMatrix('Z'), 0L), (1, LetterCube.LetterMatrix('Z'), 3L) });
        var dUnwatched = Sextant.Decide(unwatched);
        Assert.Equal(Sextant.Palindrome.Witnessed, dUnwatched.Kind);
        Assert.StartsWith("F158", dUnwatched.Detail);
        Assert.DoesNotContain(Sextant.Search(unwatched), f => f.Reading.Verdict is Sextant.Verdict.Reflection or Sextant.Verdict.PiReflection);
        var idleLoss = Sextant.Setting.Chain(2, new[] { ("XY", -3L), ("X", -2L) },
            new[] { (0, LetterCube.Lowering, 0L), (1, LetterCube.LetterMatrix('Z'), 3L) });
        Assert.StartsWith("F158", Sextant.Decide(idleLoss).Detail);
        // dephasing along X + Z, an axis between the letters: no element of the closure; F158 holds on any axis and a
        // colour on the circle witnesses it (A_Colour_On_The_Circle_Witnesses_A_Tilted_Axis)
        var tilt = new[,] { { LetterCube.Gauss.One, LetterCube.Gauss.One }, { LetterCube.Gauss.One, -LetterCube.Gauss.One } };
        var tilted = Sextant.Setting.Chain(2, new[] { ("XX", -3L), ("YX", 3L) }, new[] { (0, tilt, 2L), (1, tilt, 1L) });
        Assert.StartsWith("F158, a colour on the circle", Sextant.Decide(tilted).Detail);
        Assert.DoesNotContain(Sextant.Search(tilted), f => f.Reading.Verdict is Sextant.Verdict.Reflection or Sextant.Verdict.PiReflection);
        var unseen = Sextant.Setting.Chain(2, new[] { ("YZ", 1L), ("Z", -3L) },
            new[] { (0, LetterCube.LetterMatrix('X'), 1L), (1, LetterCube.Raising, 3L) });
        Assert.Equal(Sextant.Palindrome.SymmetricModP, Sextant.Decide(unseen).Kind);
        Assert.Equal(Sextant.Palindrome.Open, Sextant.Decide(unseen, maxPower: 3).Kind);
        Sextant.Setting Cooled(params long[] rates) => Sextant.Setting.Chain(n, new[] { ("XX", 1L), ("XY", 2L), ("ZZ", 1L) },
            Enumerable.Range(0, n).Select(l => (l, LetterCube.Lowering, rates[l])));
        var mirrored = Sextant.Decide(Cooled(1, 2, 1));
        Assert.Equal(Sextant.Palindrome.Witnessed, mirrored.Kind);
        Assert.Contains("relabelled l -> [2, 1, 0]", mirrored.Detail);
        Assert.Equal(7, Sextant.OddTraceObstruction(Cooled(1, 2, 3), 9)!.Value.Power);
        var bare = Sextant.Setting.Chain(n, new[] { ("XY", 1L), ("X", 1L), ("ZX", 1L) }, Array.Empty<(int, LetterCube.Gauss[,], long)>());
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(bare).Kind);
    }

    // The DM reading by an exact second route: on two sites the generator is built densely from H and the jumps, scaled
    // to 4 dim M with Gaussian-integer entries, and its odd powers up to the dimension are traced in BigInteger
    // arithmetic: every one is exactly zero for DM bonds under loss (a second route beside the theodolite's element,
    // which the decision reports),
    // and the warm DNA model's third trace is the integer whose residue the obstruction reads.
    [Fact]
    public void The_DM_Symmetry_Is_Exact_On_Two_Sites()
    {
        const int n = 2;
        (System.Numerics.BigInteger Re, System.Numerics.BigInteger Im)[,] Scaled(Sextant.Setting s)
        {
            int d = 1 << n, dim = d * d;
            var H = new Complex[d, d];
            foreach (var (term, c) in s.H) Acc(H, DenseString(term.ToString(n)), c);
            var L = new Complex[dim, dim];
            for (int a = 0; a < dim; a++)
            {
                var e = new Complex[d, d]; e[a / d, a % d] = 1;
                var hr = Mul(H, e); var rh = Mul(e, H);
                var o = new Complex[d, d];
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) o[i, j] = -Complex.ImaginaryOne * (hr[i, j] - rh[i, j]);
                foreach (var (site, jump, rate) in s.Jumps)
                {
                    var J = Site(n, site, ToComplex(jump)); var Jd = Dag4(J); var JdJ = Mul(Jd, J);
                    var sand = Mul(J, Mul(e, Jd)); var l = Mul(JdJ, e); var r = Mul(e, JdJ);
                    for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) o[i, j] += rate * (sand[i, j] - 0.5 * (l[i, j] + r[i, j]));
                }
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) L[i * d + j, a] = o[i, j];
            }
            Complex tr = 0; for (int i = 0; i < dim; i++) tr += L[i, i];
            var M = new (System.Numerics.BigInteger, System.Numerics.BigInteger)[dim, dim];
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++)
                {
                    var v = 4 * dim * L[i, j] - (i == j ? 4 * tr : Complex.Zero);   // 4 dim (L + c/2), integral
                    Assert.True(v.Real == Math.Round(v.Real) && v.Imaginary == Math.Round(v.Imaginary));
                    M[i, j] = (new System.Numerics.BigInteger(v.Real), new System.Numerics.BigInteger(v.Imaginary));
                }
            return M;
        }
        (System.Numerics.BigInteger, System.Numerics.BigInteger)[,] MulG((System.Numerics.BigInteger Re, System.Numerics.BigInteger Im)[,] a, (System.Numerics.BigInteger Re, System.Numerics.BigInteger Im)[,] b)
        {
            int d = a.GetLength(0);
            var c = new (System.Numerics.BigInteger, System.Numerics.BigInteger)[d, d];
            for (int i = 0; i < d; i++)
                for (int j = 0; j < d; j++)
                {
                    System.Numerics.BigInteger re = 0, im = 0;
                    for (int k = 0; k < d; k++)
                    {
                        re += a[i, k].Re * b[k, j].Re - a[i, k].Im * b[k, j].Im;
                        im += a[i, k].Re * b[k, j].Im + a[i, k].Im * b[k, j].Re;
                    }
                    c[i, j] = (re, im);
                }
            return c;
        }
        (System.Numerics.BigInteger Re, System.Numerics.BigInteger Im) Trace((System.Numerics.BigInteger Re, System.Numerics.BigInteger Im)[,] m)
        {
            System.Numerics.BigInteger re = 0, im = 0;
            for (int i = 0; i < m.GetLength(0); i++) { re += m[i, i].Re; im += m[i, i].Im; }
            return (re, im);
        }
        var dm = Sextant.Setting.Chain(n, new[] { ("XY", 1L), ("YX", -1L) }, Every(n, LetterCube.Lowering, 1));
        var M = Scaled(dm);
        var P = M;
        for (int m = 1; m <= 16; m++)
        {
            if (m > 1) P = MulG(P, M);
            if (m % 2 == 1) Assert.Equal((System.Numerics.BigInteger.Zero, System.Numerics.BigInteger.Zero), Trace(P));
        }
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(dm).Kind);
        var warm = Sextant.Setting.Chain(n, new[] { ("X", -1L), ("ZZ", 2L) },
            Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)).Concat(Every(n, LetterCube.LetterMatrix('Z'), 1)));
        var W = Scaled(warm);
        var t3 = Trace(MulG(MulG(W, W), W));
        Assert.NotEqual(System.Numerics.BigInteger.Zero, t3.Re);
        var (power, prime) = Sextant.OddTraceObstruction(warm, 15)!.Value;
        Assert.Equal(3, power);
        Assert.NotEqual(System.Numerics.BigInteger.Zero, System.Numerics.BigInteger.Remainder(t3.Re, prime));
    }

    // The traces by a second route: Tr(M^m), M = L + c/2, built densely in complex numbers on two sites from H and the
    // jumps, is not zero at m = 3 for the warm DNA model and zero at m = 1, 3, 5 for the thermal Heisenberg chain, as
    // the modular reading says (all entries small dyadics, compared exactly).
    [Fact]
    public void The_Odd_Traces_Agree_With_The_Dense_Generator()
    {
        const int n = 2;
        Complex OddTrace(Sextant.Setting s, int m)
        {
            int d = 1 << n, dim = d * d;
            var H = new Complex[d, d];
            foreach (var (term, c) in s.H) Acc(H, DenseString(term.ToString(n)), c);
            var L = new Complex[dim, dim];
            for (int a = 0; a < dim; a++)
            {
                var e = new Complex[d, d]; e[a / d, a % d] = 1;
                var hr = Mul(H, e); var rh = Mul(e, H);
                var out1 = new Complex[d, d];
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) out1[i, j] = -Complex.ImaginaryOne * (hr[i, j] - rh[i, j]);
                foreach (var (site, jump, rate) in s.Jumps)
                {
                    var J = Site(n, site, ToComplex(jump)); var Jd = Dag4(J); var JdJ = Mul(Jd, J);
                    var sand = Mul(J, Mul(e, Jd)); var l = Mul(JdJ, e); var r = Mul(e, JdJ);
                    for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) out1[i, j] += rate * (sand[i, j] - 0.5 * (l[i, j] + r[i, j]));
                }
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) L[i * d + j, a] = out1[i, j];
            }
            Complex tr = 0; for (int i = 0; i < dim; i++) tr += L[i, i];
            for (int i = 0; i < dim; i++) L[i, i] -= tr / dim;          // M = L + c/2, c = -2 Tr L / dim
            var P = L;
            for (int k = 1; k < m; k++) P = Mul(P, L);
            Complex t = 0; for (int i = 0; i < dim; i++) t += P[i, i];
            return t;
        }
        var warm = Sextant.Setting.Chain(n, new[] { ("X", -1L), ("ZZ", 2L) },
            Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)).Concat(Every(n, LetterCube.LetterMatrix('Z'), 1)));
        Assert.True(OddTrace(warm, 1) == Complex.Zero);
        Assert.True(OddTrace(warm, 3) != Complex.Zero);
        Assert.Equal(3, Sextant.OddTraceObstruction(warm, 9)!.Value.Power);
        var thermal = Heisenberg(n, Every(n, LetterCube.Lowering, 3).Concat(Every(n, LetterCube.Raising, 1)));
        foreach (int m in new[] { 1, 3, 5 }) Assert.True(OddTrace(thermal, m) == Complex.Zero);
        Assert.Null(Sextant.OddTraceObstruction(thermal, 5));
    }

    // Five palindromes at N = 3 from a random sweep that no element of the one-site closure reflects: Pauli-letter jumps,
    // so F158 decides them, and EndCount's verdict is exact for each (by an element or by the two lifted counts); the
    // sextant reports them WITNESSED through it. Where EndCount names no element, a product with a turned letter is one:
    // X⊗Z⊗(Y − 2X) in the first setting and Z⊗(2X − Y)⊗Z in the third, every factor anticommuting with its site's jumps,
    // the product commuting with H, its square a nonzero scalar, so it is invertible and lies in F158's far kernel.
    [Fact]
    public void Five_Palindromes_Outside_The_Closure_Are_Witnessed_Through_The_End_Count()
    {
        var cases = new (string[] Terms, long[] Coeffs, string[] Jumps, long[] Rates)[]
        {
            (new[] { "IXZ", "IZX", "IZY", "XZI", "ZXI", "ZYI" }, new[] { 1L, 2, -1, 1, 2, -1 }, new[] { "IYI" }, new[] { 1L }),
            (new[] { "IYX", "IZY", "IZZ", "YXI", "ZYI", "ZZI" }, new[] { 2L, 2, -2, 2, 2, -2 }, new[] { "XII" }, new[] { 1L }),
            (new[] { "IXZ", "IYZ", "XZI", "YZI" }, new[] { 2L, -1, 2, -1 }, new[] { "YII", "IIX" }, new[] { 3L, 1 }),
            (new[] { "IXY", "IXZ", "XYI", "XZI" }, new[] { 2L, 1, 2, 1 }, new[] { "ZII", "YII", "IXI", "IIX" }, new[] { 2L, 3, 2, 1 }),
            (new[] { "IXY", "IXZ", "IYX", "XYI", "XZI", "YXI" }, new[] { 1L, -1, -2, 1, -1, -2 }, new[] { "XII", "IYI", "IIX" }, new[] { 3L, 3, 1 }),
        };
        var counts = new List<EndCount>();
        foreach (var (t, c, j, r) in cases)
        {
            var h = t.Zip(c, (a, b) => (a, b)).ToList();
            var jumps = j.Zip(r, (s, rate) => { int l = s.IndexOfAny(new[] { 'X', 'Y', 'Z' }); return (l, LetterCube.LetterMatrix(s[l]), rate); });
            var setting = new Sextant.Setting(3, h.Select(x => (PauliString.Parse(x.a), x.b)), jumps);
            Assert.DoesNotContain(Sextant.Search(setting), f => f.Reading.Verdict is Sextant.Verdict.Reflection or Sextant.Verdict.PiReflection);
            var d = Sextant.Decide(setting);
            Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
            Assert.StartsWith("F158", d.Detail);
            var count = new EndCount(new World(), 3, h, j);
            Assert.True(EndCount.IsExact(count.Verdict()) && EndCount.IsPalindrome(count.Verdict()));
            counts.Add(count);
        }
        foreach (var (index, element) in new[] { (0, new[] { ("XZY", 1L), ("XZX", -2L) }), (2, new[] { ("ZXZ", 2L), ("ZYZ", -1L) }) })
        {
            var check = counts[index].CheckElement(element);
            Assert.True(check.AllLit && check.CommutesWithH);
            Assert.Equal(new System.Numerics.BigInteger(5), check.SquareScalar);
        }
        // the control: a turned letter at the wrong angle is not in the far kernel
        Assert.False(counts[0].CheckElement(new[] { ("XZY", 1L), ("XZX", 2L) }).CommutesWithH);
    }

    // The end count's no, and the sites: H = ZZ + XI with X watched on site 0 and Z on site 1 has the ends 2 and 0, so
    // F158's necessity rules every element out; the same H with the two watchings swapped pairs (the string XY is a
    // colouring). A dock that read the sites reversed would answer each with the other's verdict.
    [Fact]
    public void The_End_Count_Says_No_And_Reads_The_Sites_In_Order()
    {
        var h = new[] { (PauliString.Parse("ZZ"), 1L), (PauliString.Parse("XI"), 1L) };
        var X = LetterCube.LetterMatrix('X'); var Z = LetterCube.LetterMatrix('Z');
        var broken = Sextant.Decide(new Sextant.Setting(2, h, new[] { (0, X, 1L), (1, Z, 1L) }));
        Assert.Equal(Sextant.Palindrome.Obstructed, broken.Kind);
        Assert.StartsWith("F158", broken.Detail);
        var swapped = Sextant.Decide(new Sextant.Setting(2, h, new[] { (1, X, 1L), (0, Z, 1L) }));
        Assert.Equal(Sextant.Palindrome.Witnessed, swapped.Kind);
        var e = new EndCount(new World(), 2, new[] { ("ZZ", 1L), ("XI", 1L) }, new[] { "XI", "IZ" });
        Assert.Equal((2, 0), e.UpperCounts());
        Assert.Throws<ArgumentException>(() => new Sextant.Setting(2, new[] { (PauliString.Parse("XXX"), 1L) }, new[] { (0, X, 1L) }));
    }

    // The end count's line speaks in words and names its reading after them, for each of the six exact readings the
    // sextant prints (the element in its form for a far end of one dimension; its other form, for a far end the bounds
    // leave larger, none of these settings reaches), compared as whole strings: the X + Y + Z pair of instruments/SEXTANT.md (fewer eigenvectors at
    // -c than at 0), ZZ + IX with Z watched on site 0 and X on site 1, the X listed first and an idle X on site 0 before
    // both (the odd word H·IX, whose trace 4 EndCount gives; names read off the jumps in reverse would print ZI, names
    // that counted the idle jump while EndCount is handed the list without it would print XI, and a site printed as
    // the jump's place in that list would read 0), ZZ + XI with the watchings the other way round (the colouring XY),
    // the second and the fourth of the five palindromes outside the closure (one eigenvector at -c, an element, the
    // second printed with signs and magnitudes) and -3XY - 2X with site 0 unwatched (the far end counted exactly at the
    // near end's upper bound;
    // with Z on site 0 counted as well, as a list that kept the idle jump would hand it to EndCount, the same H reads
    // BrokenByCount instead), and the ZZ chain of six with fields Y, X, Z on sites 0 to 2 and X light on site 0, whose spans
    // the lift does not reach and whose element the grammar builds (EndCountTests holds it on dense matrices), and a row
    // on six sites whose grammar element squares to no multiple of the identity and is certified by its rank: in the
    // sectors of site 2 it is −3·XY + 4·YY and −XY + 2·YY, squaring to 25 and 5.
    [Fact]
    public void The_End_Count_Speaks_In_Words_And_Names_Its_Reading()
    {
        var X = LetterCube.LetterMatrix('X'); var Y = LetterCube.LetterMatrix('Y'); var Z = LetterCube.LetterMatrix('Z');
        var zzix = new[] { (PauliString.Parse("ZZ"), 1L), (PauliString.Parse("IX"), 1L) };
        var zzxi = new[] { (PauliString.Parse("ZZ"), 1L), (PauliString.Parse("XI"), 1L) };
        var h3 = new[] { ("IYX", 2L), ("IZY", 2L), ("IZZ", -2L), ("YXI", 2L), ("ZYI", 2L), ("ZZI", -2L) };
        var h3b = new[] { ("IXY", 2L), ("IXZ", 1L), ("XYI", 2L), ("XZI", 1L) };
        const string Outside = "; no element of the closure reflects, the element sits outside it)";
        var cases = new (Sextant.Setting Setting, Sextant.Palindrome Kind, string Detail)[]
        {
            (Sextant.Setting.Chain(2, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) },
                 new[] { (0, X, 1L), (0, Y, 1L), (0, Z, 1L), (1, X, 1L), (1, Y, 1L), (1, Z, 1L) }),
             Sextant.Palindrome.Obstructed,
             "F158, the end count: an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair (BrokenByCount; c = 12)"),
            (new Sextant.Setting(2, zzix, new[] { (0, X, 0L), (1, X, 1L), (0, Z, 1L) }),
             Sextant.Palindrome.Obstructed,
             "F158, the end count: Tr(H·IX) is not zero, IX a jump on site 1; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 4)"),
            (new Sextant.Setting(2, zzxi, new[] { (1, X, 1L), (0, Z, 1L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: the Pauli string XY commutes with every Pauli string of H and anticommutes with every jump at a nonzero rate, so rho -> XY·rho carries L to -L^dagger - c (PalindromeByColour; c = 4" + Outside),
            (new Sextant.Setting(3, h3.Select(t => (PauliString.Parse(t.Item1), t.Item2)), new[] { (0, X, 1L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: the eigenvectors of L at -c are the multiples of one operator W = YXY + YXZ, found and checked exactly, which commutes with H, anticommutes with every jump at a nonzero rate and squares to a nonzero multiple of the identity, so rho -> W·rho carries L to -L^dagger - c (PalindromeByElement; c = 2" + Outside),
            (new Sextant.Setting(3, h3b.Select(t => (PauliString.Parse(t.Item1), t.Item2)),
                 new[] { (0, Z, 2L), (0, Y, 3L), (1, X, 2L), (2, X, 1L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: the eigenvectors of L at -c are the multiples of one operator W = -2XZZ - 4XYZ + 2XYY + XZY, found and checked exactly, which commutes with H, anticommutes with every jump at a nonzero rate and squares to a nonzero multiple of the identity, so rho -> W·rho carries L to -L^dagger - c (PalindromeByElement; c = 16" + Outside),
            (Sextant.Setting.Chain(2, new[] { ("XY", -3L), ("X", -2L) }, new[] { (0, Z, 0L), (1, Z, 3L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: L has at least as many independent eigenvectors at -c, found and checked exactly, as an upper bound on their number at 0, and never more at -c than at 0 (F158's Lemma 3), so the two numbers are equal and by F158 the eigenspace at -c contains an invertible operator W, which commutes with H and anticommutes with every jump at a nonzero rate, and rho -> W·rho carries L to -L^dagger - c (PalindromeByCount; c = 6" + Outside),
            (Sextant.Setting.Chain(6, new[] { ("ZZ", 10L), ("YIIIII", 3L), ("IXIIII", 3L), ("IIZIII", 3L) },
                 new[] { (0, X, 1L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: the operator W = 100ZIIIII + 9YXZIII + 30YZIIII, built by the anticommuting-sum grammar (a conditioned element) and checked exactly, commutes with H, anticommutes with every jump at a nonzero rate and is invertible (W·W = 10981·I), so rho -> W·rho carries L to -L^dagger - c (PalindromeByGrammar; c = 2" + Outside),
            (Sextant.Setting.Chain(6, new[] { ("XXIIII", 3L), ("XXZIII", 1L), ("YXIIII", 2L), ("YXZIII", 1L), ("ZXIIII", 2L), ("ZZIIII", -1L) },
                 new[] { (0, Z, 1L) }),
             Sextant.Palindrome.Witnessed,
             "F158, the end count: the operator W = -2XYIIII - XYZIII + 3YYIIII + YYZIII, built by the anticommuting-sum grammar (a product element) and checked exactly, commutes with H, anticommutes with every jump at a nonzero rate and is invertible (its matrix of full rank modulo a prime), so rho -> W·rho carries L to -L^dagger - c (PalindromeByGrammar; c = 2" + Outside),
        };
        foreach (var (setting, kind, detail) in cases)
        {
            var d = Sextant.Decide(setting);
            Assert.Equal(kind, d.Kind);
            Assert.Equal(detail, d.Detail);
        }
        // every exact reading EndCount has is among them, so a reading added there without words fails here
        foreach (var r in Enum.GetValues<EndCount.Reading>().Where(EndCount.IsExact))
            Assert.Contains(cases, x => x.Detail.Contains($"({r}; c = "));
        // the comment's counterfactual: with Z on site 0 counted as well, the same H reads BrokenByCount
        Assert.Equal(EndCount.Reading.BrokenByCount,
            new EndCount(new World(), 2, new[] { ("XY", -3L), ("XI", -2L), ("IX", -2L) }, new[] { "ZI", "IZ" }).Verdict());
        // the odd word's trace, read off EndCount with the two watched letters in the order the sextant hands them
        var word = new EndCount(new World(), 2, new[] { ("ZZ", 1L), ("IX", 1L) }, new[] { "IX", "ZI" }).Word();
        Assert.Equal("H^1·A0", word!.Word);
        Assert.Equal(new BigInteger(4), word.TraceRe);
        Assert.True(word.TraceIm.IsZero);
    }

    // ---- the input side: integers, a ceiling, and what a rate's size can move ----

    // A setting is held in long, so its integers are bounded before anything is built. Without the ceiling, the hopping
    // pair with a Z field and Z light on both sites, H at 2^61, reads Witnessed by the reflection rho -> X⊗X·rho, since -8·2^61
    // wraps to 0 in long and the Hamiltonian part is gone, where at coefficient 1 it reads Obstructed by F158's odd word
    // Tr(H·ZI), and a word's trace only scales with H.
    [Fact]
    public void A_Setting_Past_The_Ceiling_Is_Refused()
    {
        var Z = LetterCube.LetterMatrix('Z');
        const long big = 1L << 61;
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            Sextant.Setting.Chain(2, new[] { ("XX", big), ("YY", big), ("Z", big) }, Every(2, Z, 1)));
        var unit = Sextant.Decide(Sextant.Setting.Chain(2, new[] { ("XX", 1L), ("YY", 1L), ("Z", 1L) }, Every(2, Z, 1)));
        Assert.Equal(Sextant.Palindrome.Obstructed, unit.Kind);
        Assert.StartsWith("F158, the end count: Tr(H·ZI) is not zero", unit.Detail);
        // the wrapped generator is the one without H, which reads Witnessed by rho -> X⊗X·rho
        var bare = Sextant.Decide(Sextant.Setting.Chain(2, Array.Empty<(string, long)>(), Every(2, Z, 1)));
        Assert.Equal("Reflection: I -> X, X -> I, Y -> iZ, Z -> -iY (c = 4)", bare.Detail);
    }

    // At the ceiling the integers are still exact, judged in BigInteger: N = 6, the largest 4^N, a Heisenberg chain
    // with the ZZ of bond 0 listed twice and Z light at unequal rates, with input sum 32, scaled by MaxInputSum/32 so
    // that its input sum is MaxInputSum exactly. Every entry of four times its Hamiltonian part and of four times its
    // dissipator is that factor times the entry at 32, and so is minus twice the trace of four times the dissipator,
    // which one Ask reports, 2^59; R still reflects. Raising the ceiling to 2^50 wraps that trace and fails here. The
    // sums inside Ask are not reported, and that they stay below 2^63 for every setting under the ceiling is the
    // derivation in Setting, not this test.
    [Fact]
    public void At_The_Ceiling_The_Generator_Is_Still_Exact()
    {
        const int n = 6;
        var Z = LetterCube.LetterMatrix('Z');
        var bonds = new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L), ("ZZIIII", 1L) };
        var rates = new long[] { 1, 1, 1, 1, 2, 2 };
        Sextant.Setting Scaled(long k, long extra) => Sextant.Setting.Chain(n, bonds.Select(b => (b.Item1, k * b.Item2)),
            rates.Select((r, l) => (l, Z, k * r + (l == 0 ? extra : 0))));
        long factor = Sextant.Setting.MaxInputSum / 32;
        var unit = Scaled(1, 0);
        var top = Scaled(factor, 0);
        foreach (var (a, b) in new[] { (unit.HamiltonianTimesFour, top.HamiltonianTimesFour), (unit.DissipatorTimesFour, top.DissipatorTimesFour) })
        {
            Assert.Equal(a.Keys.OrderBy(k => (k.Row.X, k.Row.Z, k.Col.X, k.Col.Z)), b.Keys.OrderBy(k => (k.Row.X, k.Row.Z, k.Col.X, k.Col.Z)));
            foreach (var (key, v) in a)
                Assert.True(new BigInteger(b[key].Re) == factor * new BigInteger(v.Re) && new BigInteger(b[key].Im) == factor * new BigInteger(v.Im), $"{key}");
        }
        var r = LetterCube.TableMoves(n).Single(m => m.Name.StartsWith("R,"));
        var (low, high) = (Sextant.Ask(unit, r), Sextant.Ask(top, r));
        Assert.Equal((Sextant.Verdict.Reflection, Sextant.Verdict.Reflection), (low.Verdict, high.Verdict));
        Assert.Equal(new BigInteger(1L << 18), new BigInteger(low.MinusTwoTraceTimesFour));
        Assert.Equal(factor * new BigInteger(low.MinusTwoTraceTimesFour), new BigInteger(high.MinusTwoTraceTimesFour));
        Assert.Throws<ArgumentOutOfRangeException>(() => Scaled(factor, 1));
    }

    // With every jump a Pauli letter at a positive rate, whether the spectrum pairs does not move with the sizes of the
    // rates, nor does the end count's verdict: F158's two ends do not see the rates inside the open orthant (section (f3)
    // of docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md), and the end count is handed the letters alone. In the four
    // settings here neither the answer nor the reader that gives it moves. The search reads the rates, and so do the
    // theodolite and the traces. With one letter on each lit site, what a uniform map of the closure must do to the
    // dephasing there involves no rate, so the search finds the same maps at every positive profile, asserted here for
    // the first case; with several letters on one site the heights of the letters coincide or not by equalities among
    // the rates, and the maps it finds move while the answer does not. Each
    // setting is read at two profiles, the second with unequal rates where it has several sites lit, and the two lines
    // agree up to c, which is 2σ at both. For the three cases the end count reads, a pin rather than evidence, since no
    // rate reaches the count; the first case, read by the search, is evidence that its maps do not move. The control
    // that can fail is the zero rate below. A rate dependence that leaves every reading as it was goes unseen here: an
    // end count that dropped the jumps above rate 6 would keep all four lines, the third case's site 0 holding all
    // three letters either way and the second case's word standing; one that dropped the jumps at rate 2 fails here.
    [Fact]
    public void The_Answer_Does_Not_Move_With_The_Sizes_Of_Positive_Rates()
    {
        var X = LetterCube.LetterMatrix('X'); var Y = LetterCube.LetterMatrix('Y'); var Z = LetterCube.LetterMatrix('Z');
        var zzxi = new[] { (PauliString.Parse("ZZ"), 1L), (PauliString.Parse("XI"), 1L) };
        var cases = new (Func<long[], Sextant.Setting> Make, long[] One, long[] Other)[]
        {
            (r => Heisenberg(3, r.Select((x, l) => (l, Z, x))), new long[] { 1, 1, 1 }, new long[] { 2, 7, 3 }),
            (r => Sextant.Setting.Chain(2, new[] { ("XX", 1L), ("YY", 1L), ("Z", 1L) }, r.Select((x, l) => (l, Z, x))),
                new long[] { 1, 1 }, new long[] { 2, 9 }),
            (r => Sextant.Setting.Chain(2, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) },
                    new[] { (0, X, r[0]), (0, Y, r[1]), (0, Z, r[2]), (1, X, r[3]), (1, Y, r[4]), (1, Z, r[5]) }),
                new long[] { 1, 1, 1, 1, 1, 1 }, new long[] { 2, 3, 5, 7, 1, 4 }),
            (r => new Sextant.Setting(2, zzxi, new[] { (1, X, r[0]) }), new long[] { 5 }, new long[] { 2 }),
        };
        var readers = new List<string>();
        foreach (var (make, one, other) in cases)
        {
            var (a, b) = (Sextant.Decide(make(one)), Sextant.Decide(make(other)));
            Assert.Equal(a.Kind, b.Kind);
            Assert.Contains($"c = {2 * one.Sum()}", a.Detail);
            Assert.Equal(a.Detail.Replace($"c = {2 * one.Sum()}", $"c = {2 * other.Sum()}"), b.Detail);
            readers.Add(a.Detail[..a.Detail.IndexOf(' ')]);
        }
        // the cases are read by the search, through an element of the closure, and by three of the end count's readings,
        // the odd word, the two counts and a colouring
        Assert.Equal(new[] { "Reflection:", "F158,", "F158,", "F158," }, readers);
        Assert.Contains("(BrokenByWord;", Sextant.Decide(cases[1].Make(cases[1].One)).Detail);
        Assert.Contains("(BrokenByCount;", Sextant.Decide(cases[2].Make(cases[2].One)).Detail);
        Assert.Contains("(PalindromeByColour;", Sextant.Decide(cases[3].Make(cases[3].One)).Detail);
        // the search's maps: the same at both profiles with one letter on each lit site (the first case); with X, Y and
        // Z on each site (the third), every map found is a copy, and at rate 1 everywhere it finds copies that the
        // unequal rates take away
        List<(string, Sextant.Verdict)> Maps(Sextant.Setting s) => Sextant.Search(s).Select(f => (f.Map.Describe(), f.Reading.Verdict)).ToList();
        Assert.Equal(Maps(cases[0].Make(cases[0].One)), Maps(cases[0].Make(cases[0].Other)));
        var (even, uneven) = (Maps(cases[2].Make(cases[2].One)), Maps(cases[2].Make(cases[2].Other)));
        Assert.All(even, m => Assert.Equal(Sextant.Verdict.Copy, m.Item2));
        Assert.Subset(even.ToHashSet(), uneven.ToHashSet());
        Assert.NotEmpty(even.Except(uneven));
    }

    // A zero rate is another setting: the jump leaves the end count, a site with no other jump is no longer watched, and
    // the answer can turn. F158's gate 10b, the fence on γ_l > 0 in docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md: a ZZ
    // bond with an X field on site 0 and X light on both sites is broken while both rates are on, by the odd word
    // Tr(H·XI), and pairs the moment site 0 is no longer watched, the string IZ a colouring; site 1 unwatched instead
    // keeps the word, and the answer stays.
    [Fact]
    public void A_Zero_Rate_Is_Another_Setting()
    {
        var X = LetterCube.LetterMatrix('X');
        var zzxi = new[] { (PauliString.Parse("ZZ"), 1L), (PauliString.Parse("XI"), 1L) };
        Sextant.Decision At(long r0, long r1) => Sextant.Decide(new Sextant.Setting(2, zzxi, new[] { (0, X, r0), (1, X, r1) }));
        foreach (var (r0, r1) in new[] { (3L, 5L), (1L, 5L), (3L, 0L) })
        {
            var d = At(r0, r1);
            Assert.Equal(Sextant.Palindrome.Obstructed, d.Kind);
            Assert.StartsWith("F158, the end count: Tr(H·XI) is not zero, XI a jump on site 0;", d.Detail);
        }
        var dark = At(0, 5);
        Assert.Equal(Sextant.Palindrome.Witnessed, dark.Kind);
        Assert.StartsWith("F158, the end count: the Pauli string IZ commutes with every Pauli string of H", dark.Detail);
    }

    // A qubit under loss and Z light at once, on its own: for loss at a and Z light at b its eigenvalues are 0, -a/2 - 2b
    // twice and -a, so at a > 0 it pairs only where b = 0 (at a = 0 it is Z light alone, which pairs), and the third
    // trace of M is (3/2)·a²·b; the sextant reads it as
    // Tr((16M)^3) = 6144·a²·b modulo each prime, here at four rate pairs, the last the rates of T₁ = 87.3 µs and T₂ = 61.0 µs
    // in inverse seconds. Loss leaves F158 out, so this trace is what makes a Z rate whose error bar holds zero two
    // settings for this qubit.
    [Fact]
    public void A_Lone_Qubit_Under_Loss_And_Z_Light_Pairs_Only_Without_The_Z_Light()
    {
        var Z = LetterCube.LetterMatrix('Z');
        Sextant.Setting Qubit(long a, long b) => new Sextant.Setting(1, Array.Empty<(PauliString, long)>(),
            new[] { (0, LetterCube.Lowering, a), (0, Z, b) });
        foreach (var (a, b) in new[] { (1L, 1L), (3L, 7L), (2L, 5L), (11455L, 5333L) })
        {
            foreach (long p in ModP.Primes)
            {
                var third = Sextant.CentredTracesModP(Qubit(a, b), 3, p).Single(x => x.Power == 3).Trace;
                Assert.Equal((long)(new BigInteger(6144) * a * a * b % p), third);
            }
            Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(Qubit(a, b)).Kind);
        }
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Qubit(1, 0)).Kind);
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Qubit(11455, 0)).Kind);
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Qubit(0, 3)).Kind);
    }

    // At the polarization z∞ = 0, cooling and heating at one rate r are X and Y light at r/2 each, exactly: σ⁻ρσ⁺ +
    // σ⁺ρσ⁻ is (XρX + YρY)/2 and σ⁺σ⁻ + σ⁻σ⁺ is the identity, so the two dissipators are one matrix, compared here entry
    // by entry. Beside Z light the site then carries all three letters, no string anticommutes with them all, the far
    // end is empty while the near end holds the identity, and with every jump a Pauli letter the spectrum does not pair
    // at any H (F158); typed as letters, the end count reads it, here at one H.
    [Fact]
    public void At_Zero_Polarization_Cooling_And_Heating_Are_X_And_Y_Light()
    {
        var X = LetterCube.LetterMatrix('X'); var Y = LetterCube.LetterMatrix('Y'); var Z = LetterCube.LetterMatrix('Z');
        var bonds = new[] { ("XX", 3L), ("YY", 3L), ("ZZ", 1L) };
        var bath = Sextant.Setting.Chain(2, bonds, new[] { (0, LetterCube.Lowering, 4L), (0, LetterCube.Raising, 4L), (1, LetterCube.Lowering, 6L), (1, LetterCube.Raising, 6L) });
        var light = Sextant.Setting.Chain(2, bonds, new[] { (0, X, 2L), (0, Y, 2L), (1, X, 3L), (1, Y, 3L) });
        static bool Same(Sextant.Setting a, Sextant.Setting b) => a.DissipatorTimesFour.Count == b.DissipatorTimesFour.Count
            && a.DissipatorTimesFour.All(kv => b.DissipatorTimesFour.TryGetValue(kv.Key, out var v) && v == kv.Value);
        Assert.True(Same(bath, light));
        // the control: cooling and heating at unequal rates on site 0 are no such pair of letters
        var unequal = Sextant.Setting.Chain(2, bonds, new[] { (0, LetterCube.Lowering, 4L), (0, LetterCube.Raising, 2L), (1, LetterCube.Lowering, 6L), (1, LetterCube.Raising, 6L) });
        Assert.False(Same(unequal, light));
        var withZ = Sextant.Decide(Sextant.Setting.Chain(2, bonds, new[] { (0, X, 2L), (0, Y, 2L), (0, Z, 1L), (1, X, 3L), (1, Y, 3L), (1, Z, 5L) }));
        Assert.Equal(Sextant.Palindrome.Obstructed, withZ.Kind);
        Assert.StartsWith("F158, the end count:", withZ.Detail);
        Assert.Contains("(BrokenByCount;", withZ.Detail);
    }

    // Under cooling and heating the sizes count. On the triangle with XX + YY on two bonds and XY - YX on the third,
    // whose three hops have one modulus and a flux of a quarter turn, F137's law is exact: the spectrum pairs exactly at
    // one ratio of cooling to heating on every site with a jump or where two sites share one rate point (cooling,
    // heating). Rate points (2, 1), (3, 1), (5, 1) do not pair, the seventh trace ruling it out where the fifth is silent
    // on their line, and with the second rounded onto the first they pair; so do (2, 1), (5, 4), (2, 1), where sites 0
    // and 2 share a point. The theodolite reads each pairing as the swap of the two sites that share it. The law's
    // other case, one ratio on every site, is SextantFluxAreaTests' decision test.
    [Fact]
    public void On_The_Equal_Triangle_Two_Rate_Points_Rounded_Together_Pair()
    {
        var triangle = new[] { ("XXI", 1L), ("YYI", 1L), ("IXX", 1L), ("IYY", 1L), ("YIX", 1L), ("XIY", -1L) }
            .Select(x => (PauliString.Parse(x.Item1), x.Item2)).ToList();
        Sextant.Decision At(long[] cool, long[] heat) => Sextant.Decide(new Sextant.Setting(3, triangle,
            Enumerable.Range(0, 3).SelectMany(l => new[] { (l, LetterCube.Lowering, cool[l]), (l, LetterCube.Raising, heat[l]) })));
        var apart = At(new long[] { 2, 3, 5 }, new long[] { 1, 1, 1 });
        Assert.Equal(Sextant.Palindrome.Obstructed, apart.Kind);
        Assert.StartsWith("Tr(M^7) is not zero", apart.Detail);
        var met01 = At(new long[] { 2, 2, 5 }, new long[] { 1, 1, 1 });
        Assert.Equal(Sextant.Palindrome.Witnessed, met01.Kind);
        Assert.Contains("relabelled l -> [1, 0, 2]", met01.Detail);
        var met02 = At(new long[] { 2, 5, 2 }, new long[] { 1, 4, 1 });
        Assert.Equal(Sextant.Palindrome.Witnessed, met02.Kind);
        Assert.Contains("relabelled l -> [2, 1, 0]", met02.Detail);
    }

    // A locus of H: the Heisenberg chain of three sites with two nonzero bonds J₁ and J₂, Z light on the middle site, an
    // X field on site 0 and a Y field on site 2, pairs exactly where one of the two fields is zero, or where the two have
    // one magnitude and J₁ = J₂, by the proposition on the triangle's palindromic locus at N = 3 in
    // docs/proofs/PROOF_ONE_DEPHASED_SEAT.md (the path is its triangle with J_uv = 0, the one zero coupling the
    // proposition allows, so e₂ = J₁·J₂ is not zero and class C is out): class B at one magnitude and equal bonds, its element the swap of the two end sites times
    // (n·σ)^⊗3 with n on a bisector of x and y, which the end count finds; class A, a colouring, with one field zero,
    // which the search finds first, at any two nonzero bonds by the proposition (here at J₂ = 1 and 2). At two unequal
    // nonzero magnitudes, or at one magnitude on unequal bonds, the two counts differ. Each class at more than one rate
    // on the middle site. A rounding that makes two magnitudes or two bonds equal or unequal, or a small field zero,
    // moves the answer; a bond rounded to zero leaves the proposition, and with J₁ = 0 the fields 1 and 2 pair through
    // the colouring XYY.
    [Fact]
    public void On_The_Path_Two_Fields_Pair_At_One_Magnitude_On_Equal_Bonds_Or_With_One_Of_Them_Zero()
    {
        var Z = LetterCube.LetterMatrix('Z');
        Sextant.Decision At(long x, long y, long rate, long j2 = 1, long j1 = 1) => Sextant.Decide(new Sextant.Setting(3,
            new[] { ("XXI", j1), ("YYI", j1), ("ZZI", j1), ("IXX", j2), ("IYY", j2), ("IZZ", j2), ("XII", x), ("IIY", y) }
                .Select(t => (PauliString.Parse(t.Item1), t.Item2)), new[] { (1, Z, rate) }));
        foreach (var (x, y, rate) in new[] { (1L, 1L, 1L), (5L, 5L, 3L), (-2L, 2L, 1L) })
        {
            var d = At(x, y, rate);
            Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
            Assert.Contains("(PalindromeByElement;", d.Detail);
        }
        // the element printed at (1, 1) is the swap of sites 0 and 2 times (X + Y) on every site: the product, half the
        // sum of III, XIX, YIY and ZIZ times the eight strings of X and Y, computed string by string, times two
        var twice = new Dictionary<string, (long, long)>();
        foreach (var p in new[] { "III", "XIX", "YIY", "ZIZ" })
            foreach (var q in from a in "XY" from b in "XY" from c in "XY" select $"{a}{b}{c}")
            {
                var (s, k) = PauliString.Multiply(PauliString.Parse(p), PauliString.Parse(q));
                var unit = (((k % 4) + 4) % 4) switch { 0 => (1L, 0L), 1 => (0L, 1L), 2 => (-1L, 0L), _ => (0L, -1L) };
                var old = twice.TryGetValue(s.ToString(3), out var o) ? o : (0L, 0L);
                twice[s.ToString(3)] = (old.Item1 + unit.Item1, old.Item2 + unit.Item2);
            }
        var printed = new Dictionary<string, (long, long)>
        {
            ["IXI"] = (2, 0), ["YXX"] = (2, 0), ["YYX"] = (2, 0), ["IYI"] = (2, 0),
            ["XYY"] = (2, 0), ["ZYZ"] = (-2, 0), ["ZXZ"] = (-2, 0), ["XXY"] = (2, 0),
        };
        Assert.Equal(printed.OrderBy(kv => kv.Key), twice.Where(kv => kv.Value != (0, 0)).OrderBy(kv => kv.Key));
        Assert.Contains("W = IXI + YXX + YYX + IYI + XYY - ZYZ - ZXZ + XXY,", At(1, 1, 1).Detail);
        foreach (var (x, y, rate, j2) in new[] { (1L, 0L, 1L, 1L), (0L, 3L, 2L, 1L), (1L, 0L, 1L, 2L), (0L, 3L, 1L, 2L) })
        {
            var d = At(x, y, rate, j2);
            Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
            Assert.StartsWith("Reflection:", d.Detail);
        }
        foreach (var (x, y, rate, j2) in new[] { (1L, 2L, 1L, 1L), (5L, 4L, 3L, 1L), (1L, 1L, 1L, 2L), (3L, -3L, 2L, 2L) })
        {
            var d = At(x, y, rate, j2);
            Assert.Equal(Sextant.Palindrome.Obstructed, d.Kind);
            Assert.Contains("(BrokenByCount;", d.Detail);
        }
        var apart = At(1, 2, 1, j2: 1, j1: 0);
        Assert.Equal(Sextant.Palindrome.Witnessed, apart.Kind);
        Assert.StartsWith("F158, the end count: the Pauli string XYY commutes with every Pauli string of H", apart.Detail);
    }

    // ---- jump strings: jumps on several sites at once ----

    // The sodium nucleus as two bits, as TheodoliteTests reads it (experiments/nmr/ONE_NUCLEUS_TWO_BASES.md): the jumps ZZ,
    // ZX, ZY, XI and YI written as strings, XI and YI landing among the one-site jumps, at the unequal rates 2, 3, 5, 7
    // and 11, so that no tie between two of them hides anything, and four Hamiltonians: none, the splitting ZZ, the
    // offset ZI + IZ/2 (times two) and both.
    static readonly string[] SodiumJumps = { "ZZ", "ZX", "ZY", "XI", "YI" };
    static readonly Dictionary<string, long> SodiumRates = new() { ["ZZ"] = 2, ["ZX"] = 3, ["ZY"] = 5, ["XI"] = 7, ["YI"] = 11 };
    static readonly Dictionary<string, (string, long)[]> SodiumH = new()
    {
        ["none"] = Array.Empty<(string, long)>(),
        ["splitting"] = new[] { ("ZZ", 1L) },
        ["offset"] = new[] { ("ZI", 2L), ("IZ", 1L) },
        ["both"] = new[] { ("ZZ", 2L), ("ZI", 6L), ("IZ", 3L) },
    };

    static readonly (int, LetterCube.Gauss[,], long)[] NoOneSiteJumps = Array.Empty<(int, LetterCube.Gauss[,], long)>();

    static Sextant.Setting Sodium(string h, IEnumerable<string> jumps) => new(2,
        SodiumH[h].Select(t => (PauliString.Parse(t.Item1), t.Item2)), NoOneSiteJumps,
        jumps.Select(j => (PauliString.Parse(j), SodiumRates[j])));

    static IEnumerable<(PauliString, long)> Terms(params (string Letters, long Coefficient)[] h)
        => h.Select(t => (PauliString.Parse(t.Letters), t.Coefficient));

    // c = -2·Tr(L)/4^N read off the generator held in the setting, not off its rates; an integer for Pauli jumps
    static long TraceC(Sextant.Setting s)
    {
        long dim = 1L << (2 * s.N);
        long trace4 = s.DissipatorTimesFour.Where(kv => kv.Key.Row == kv.Key.Col).Sum(kv => kv.Value.Re);
        Assert.Equal(0, (-2 * trace4) % (4 * dim));
        return -2 * trace4 / (4 * dim);
    }

    static bool SameJump(LetterCube.Gauss[,] a, LetterCube.Gauss[,] b)
        => Enumerable.Range(0, 4).All(k => a[k / 2, k % 2] == b[k / 2, k % 2]);

    // A jump string with one letter is a one-site jump, that letter's matrix on its site, so every reader sees XI as the
    // X on site 0 it is, and IZ as the Z on site 1; a rate of zero drops the jump, a negative rate stays (formal), and the
    // identity and a string past the last site are refused.
    [Fact]
    public void A_Jump_String_With_One_Letter_Is_A_One_Site_Jump()
    {
        var s = Sodium("none", SodiumJumps);
        Assert.Equal(new[] { "ZZ", "ZX", "ZY" }, s.StringJumps.Select(j => j.Jump.ToString(2)).ToArray());
        Assert.Equal(new[] { (0, 7L), (0, 11L) }, s.Jumps.Select(j => (j.Site, j.Rate)).ToArray());
        Assert.True(SameJump(LetterCube.LetterMatrix('X'), s.Jumps[0].Jump) && SameJump(LetterCube.LetterMatrix('Y'), s.Jumps[1].Jump));
        var z = new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("IZ", 4)));
        Assert.Empty(z.StringJumps);
        Assert.Equal((1, 4L), (z.Jumps.Single().Site, z.Jumps.Single().Rate));
        Assert.True(SameJump(LetterCube.LetterMatrix('Z'), z.Jumps.Single().Jump));
        var dropped = new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("ZX", 0), ("XI", 0), ("ZZ", 3), ("YX", -2)));
        Assert.Equal(new[] { ("ZZ", 3L), ("YX", -2L) }, dropped.StringJumps.Select(j => (j.Jump.ToString(2), j.Rate)).ToArray());
        Assert.Empty(dropped.Jumps);
        Assert.Throws<ArgumentException>(() => new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("II", 1))));
        Assert.Throws<ArgumentException>(() => new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("ZZZ", 1))));
    }

    // The generator with jump strings by a second route: L built densely from H, the one-site jumps,
    // r·(KρK† − ½{K†K, ρ}), and the jump strings, r·(JρJ − ρ), applied to every Pauli string as a matrix and read back
    // in the string basis, entry (t, s) four times Tr(t·L(s))/2^N, against the Hamiltonian part and the dissipator the
    // setting holds, every entry compared exactly (small dyadic numbers): the sodium nucleus with its five jumps under both
    // terms of H, and three sites with loss on two of them, X light on the third, and the jump strings ZZI and XIY.
    [Fact]
    public void A_Jump_String_Enters_The_Generator_As_The_Dense_Route_Builds_It()
    {
        var three = new Sextant.Setting(3, Terms(("XXI", 1), ("YYI", 2), ("IZZ", 1), ("IXI", -1)),
            new[] { (0, LetterCube.Lowering, 2L), (1, LetterCube.Lowering, 1L), (2, LetterCube.LetterMatrix('X'), 3L) },
            Terms(("ZZI", 5), ("XIY", 2)));
        foreach (var s in new[] { Sodium("both", SodiumJumps), three })
        {
            int n = s.N, d = 1 << n;
            var H = new Complex[d, d];
            foreach (var (term, c) in s.H) Acc(H, DenseString(term.ToString(n)), c);
            var ones = s.Jumps.Select(j => (Site(n, j.Site, ToComplex(j.Jump)), (double)j.Rate)).ToList();
            var strings = s.StringJumps.Select(j => (DenseString(j.Jump.ToString(n)), (double)j.Rate)).ToList();
            Assert.NotEmpty(strings);
            var held = new Dictionary<(PauliString, PauliString), Complex>();
            foreach (var part in new[] { s.HamiltonianTimesFour, s.DissipatorTimesFour })
                foreach (var (key, v) in part)
                    held[key] = (held.TryGetValue(key, out var old) ? old : Complex.Zero) + new Complex(v.Re, v.Im);
            int seen = 0;
            foreach (var source in LetterCube.Strings(n))
            {
                var S = DenseString(source.ToString(n));
                var l = new Complex[d, d];
                var hs = Mul(H, S); var sh = Mul(S, H);
                for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) l[i, j] = -Complex.ImaginaryOne * (hs[i, j] - sh[i, j]);
                foreach (var (K, r) in ones)
                {
                    var Kd = Dag4(K); var KdK = Mul(Kd, K);
                    var sand = Mul(K, Mul(S, Kd)); var a = Mul(KdK, S); var b = Mul(S, KdK);
                    for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) l[i, j] += r * (sand[i, j] - 0.5 * (a[i, j] + b[i, j]));
                }
                foreach (var (J, r) in strings)
                {
                    var jsj = Mul(J, Mul(S, J));
                    for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) l[i, j] += r * (jsj[i, j] - S[i, j]);
                }
                foreach (var t in LetterCube.Strings(n))
                {
                    var entry = 4 * Trace(Mul(DenseString(t.ToString(n)), l)) / d;
                    var kept = held.TryGetValue((t, source), out var v) ? v : Complex.Zero;
                    Assert.True(entry == kept, $"{t.ToString(n)} from {source.ToString(n)}: dense {entry}, held {kept}");
                    if (entry != Complex.Zero) seen++;
                }
            }
            Assert.Equal(held.Count(kv => kv.Value != Complex.Zero), seen);
        }
    }

    // The sodium nucleus through the sextant's door: every set of its five jumps under each of the four Hamiltonians, 124
    // settings. The decision is exact on every one: Witnessed exactly where F158's end count, asked here of the jump
    // strings directly, says the spectrum pairs, 75 of them, and Obstructed on the other 49. The odd traces, a route that
    // does not pass through the end count, vanish modulo both primes up to the dimension on exactly those 75 and obstruct
    // on each of the 49. Where the end count's line decides, its c is the one the trace of the generator gives, and among
    // those lines are settings with jump strings, so the strings' rates are in it. A decision that handed the end count
    // the one-site jumps alone would read a colouring with the offset where the ZZ jump rules the pairing out, and
    // fail here.
    [Fact]
    public void The_Sodium_Nucleus_Is_Decided_On_Every_Set_Of_Its_Jumps()
    {
        int pairs = 0, byCount = 0;
        var failures = new List<string>();
        for (int mask = 1; mask < 32; mask++)
        {
            var js = SodiumJumps.Where((_, i) => ((mask >> i) & 1) == 1).ToList();
            foreach (var h in SodiumH.Keys)
            {
                var s = Sodium(h, js);
                string name = $"{h} {string.Join(",", js)}";
                var verdict = new EndCount(new World(), 2, SodiumH[h], js).Verdict();
                Assert.True(EndCount.IsExact(verdict), $"{name}: {verdict}");
                bool pal = EndCount.IsPalindrome(verdict);
                if (pal) pairs++;
                var d = Sextant.Decide(s);
                if (d.Kind != (pal ? Sextant.Palindrome.Witnessed : Sextant.Palindrome.Obstructed))
                    failures.Add($"{name}: {d.Kind} where the end count reads {verdict}");
                bool vanish = Sextant.OddTraceObstruction(s, 16) is null;
                if (vanish != pal) failures.Add($"{name}: the odd traces {(vanish ? "vanish" : "obstruct")} where the end count reads {verdict}");
                if (d.Detail.StartsWith("F158, the end count"))
                {
                    if (s.StringJumps.Count > 0) byCount++;
                    if (!d.Detail.Contains($"; c = {TraceC(s)}")) failures.Add($"{name}: c in {d.Detail}, the trace gives {TraceC(s)}");
                }
            }
        }
        Assert.True(failures.Count == 0, string.Join("\n", failures));
        Assert.Equal(75, pairs);
        Assert.True(byCount > 0);
    }

    // The colour readers are asked of one-site jumps only and step aside for a jump string. The Heisenberg pair under
    // Z light on both sites pairs, and both readers find a colour; with the jump string XX at rate 1 beside the Z light
    // the colour the circle names, Y⊗Y, commutes with the new jump, so rho -> G·rho reflects nothing there, and the setting
    // does not pair: the far end holds XY + YX alone against II and ZZ at the near end, and F158's odd word
    // Tr(H·XX) = 4 rules it out, the line naming the jump's two sites and c = 6, the trace's. Through the decision the
    // end count answers first, so the two readers are asked here on their own; without their silence each would
    // name a colour.
    [Fact]
    public void The_Colour_Readers_Step_Aside_For_A_Jump_String()
    {
        var Z = LetterCube.LetterMatrix('Z');
        var heisenberg = Terms(("XX", 1), ("YY", 1), ("ZZ", 1)).ToList();
        var plain = new Sextant.Setting(2, heisenberg, Every(2, Z, 1));
        var withXX = new Sextant.Setting(2, heisenberg, Every(2, Z, 1), Terms(("XX", 1)));
        var colour = Sextant.CircleColour(plain);
        Assert.NotNull(colour);
        var g = PauliString.Parse(string.Concat(colour!.Select(m => m switch { (1, 0, 0) => 'X', (0, 1, 0) => 'Y', _ => '?' })));
        Assert.Equal("YY", g.ToString(2));                                    // the one Sextant.CircleColour's comment names
        Assert.All(new[] { "ZI", "IZ" }, j => Assert.False(PauliString.Commute(g, PauliString.Parse(j))));
        Assert.True(PauliString.Commute(g, PauliString.Parse("XX")));
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.ColourLaw(plain)!.Kind);
        Assert.Null(Sextant.CircleColour(withXX));
        Assert.Null(Sextant.ColourLaw(withXX));
        var d = Sextant.Decide(withXX);
        Assert.Equal(Sextant.Palindrome.Obstructed, d.Kind);
        Assert.Equal("F158, the end count: Tr(H·XX) is not zero, XX a jump on sites 0 and 1; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair (BrokenByWord; c = 6)", d.Detail);
        Assert.Equal(6, TraceC(withXX));
        Assert.Equal((2, 1), new EndCount(new World(), 2, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) }, new[] { "ZI", "IZ", "XX" }).UpperCounts());
    }

    // F137's fifth trace is read off the triangles for one-site jumps alone. On the triangle of the sextant's page under
    // cooling and heating at three rate points that span a triangle, it is -245760, and the traces modulo each prime
    // give 32·64^5 times it; with the jump string ZZI at rate 1 beside them the fifth trace is another number, and the
    // decision prints no line of F137's for it (an unguarded one would print -245760, the setting's without the string).
    [Fact]
    public void The_Fifth_Trace_Off_The_Triangles_Waits_For_A_Setting_Without_Jump_Strings()
    {
        var triangle = Terms(("XXI", 1), ("YYI", 1), ("IXX", 1), ("IYY", 1), ("YIX", 1), ("XIY", -1)).ToList();
        long[] cool = { 2, 1, 3 }, heat = { 1, 3, 1 };
        var jumps = Enumerable.Range(0, 3).SelectMany(l => new[] { (l, LetterCube.Lowering, cool[l]), (l, LetterCube.Raising, heat[l]) }).ToList();
        var bare = new Sextant.Setting(3, triangle, jumps);
        var strung = new Sextant.Setting(3, triangle, jumps, Terms(("ZZI", 1)));
        var fifth = Sextant.FluxAreaFifth(3, triangle, jumps)!.Value;
        Assert.Equal(new BigInteger(-245760), fifth);
        Assert.Equal("Tr((2L + c)^5) = -245760, flux times the area of the rate triangle (F137), exact", Sextant.Decide(bare).Detail);
        foreach (long p in ModP.Primes)
        {
            long predicted = (long)(((32 * BigInteger.Pow(64, 5) * fifth) % p + p) % p);
            Assert.Equal(predicted, Sextant.CentredTracesModP(bare, 5, p).Single(t => t.Power == 5).Trace);
            Assert.NotEqual(predicted, Sextant.CentredTracesModP(strung, 5, p).Single(t => t.Power == 5).Trace);
        }
        Assert.DoesNotContain("F137", Sextant.Decide(strung).Detail);
    }

    // The theodolite is asked with the jump strings. On two sites XX + 2XY + ZZ under loss at (1, 2) pairs through a
    // site-local sandwich, anti-diagonal on both sides of both sites, that only the theodolite reads; with the jump
    // string XZ beside the loss the theodolite still reads such a sandwich, and the odd traces vanish; with ZX, the same
    // letters on the other sites, the fifth trace obstructs, and a theodolite handed the one-site jumps alone would read
    // the sandwich of the setting without the string, so this line and the chain below are where the test sees the
    // strings reach the theodolite. The cooled chain
    // XX + 2XY + ZZ at rates (1, 2, 1), read by the theodolite after its reversal, loses its pairing with the jump
    // string ZZ on both bonds, a support the reversal keeps: the third trace obstructs.
    [Fact]
    public void The_Theodolite_Reads_With_The_Jump_Strings()
    {
        var bond = Terms(("XX", 1), ("XY", 2), ("ZZ", 1)).ToList();
        var loss = new[] { (0, LetterCube.Lowering, 1L), (1, LetterCube.Lowering, 2L) };
        Sextant.Setting Pair(params (string, long)[] strings) => new(2, bond, loss, Terms(strings));
        foreach (var s in new[] { Pair(), Pair(("XZ", 1)) })
        {
            var d = Sextant.Decide(s);
            Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
            Assert.StartsWith("the theodolite: a site-local A·rho·B carries L to -L^dagger - c, kinds [aa aa]", d.Detail);
            Assert.Null(Sextant.OddTraceObstruction(s, 16));
        }
        var other = Sextant.Decide(Pair(("ZX", 1)));
        Assert.Equal(Sextant.Palindrome.Obstructed, other.Kind);
        Assert.StartsWith("Tr(M^5) is not zero", other.Detail);
        var chain = Sextant.Setting.Chain(3, new[] { ("XX", 1L), ("XY", 2L), ("ZZ", 1L) }, new[] { (0, LetterCube.Lowering, 1L), (1, LetterCube.Lowering, 2L), (2, LetterCube.Lowering, 1L) });
        Assert.Contains("the theodolite: after the sites are relabelled l -> [2, 1, 0]", Sextant.Decide(chain).Detail);
        var strung = Sextant.Decide(new Sextant.Setting(3, chain.H, chain.Jumps, Terms(("ZZI", 1), ("IZZ", 1))));
        Assert.Equal(Sextant.Palindrome.Obstructed, strung.Kind);
        Assert.StartsWith("Tr(M^3) is not zero", strung.Detail);
    }

    // Every yes with jump strings beside loss, alone or with gain, checked by the odd traces, a route apart from the
    // search and the theodolite that say the yes:
    // on two sites, four Hamiltonians under loss at (1, 2), or under loss and gain at (2, 1) and (1, 2), each with one of
    // the nine strings with a letter on both sites at rate 1, and the DM bond under loss alone with every pair of the
    // nine at rates 1 and 2. Every decision is exact, every
    // Witnessed one has every odd trace up to the dimension vanishing modulo both primes, and among them the theodolite
    // reads with a string; the strings are seen, settings where the theodolite reads the one-site jumps alone in some
    // way ending Obstructed.
    [Fact]
    public void Every_Yes_With_Jump_Strings_Beside_Loss_Has_Vanishing_Odd_Traces()
    {
        var hs = new[] { "XX:1,XY:2,ZZ:1", "XX:1,YY:1,XY:1,YX:-1", "XY:1", "XX:1,YY:1,Z:1" };
        var nine = new[] { "ZZ", "XX", "YY", "XY", "YX", "ZX", "XZ", "ZY", "YZ" };
        var settings = new List<Sextant.Setting>();
        foreach (var h in hs)
        {
            var terms = h.Split(',').Select(t => t.Split(':')).SelectMany(t => LetterCube.ChainTerms(new[] { t[0] }, 2).Select(p => (p, long.Parse(t[1])))).ToList();
            foreach (var bath in new[] { new[] { (0, LetterCube.Lowering, 1L), (1, LetterCube.Lowering, 2L) },
                                         new[] { (0, LetterCube.Lowering, 2L), (0, LetterCube.Raising, 1L), (1, LetterCube.Lowering, 1L), (1, LetterCube.Raising, 2L) } })
            {
                foreach (var j in nine) settings.Add(new Sextant.Setting(2, terms, bath, Terms((j, 1))));
                if (h == hs[1] && bath.Length == 2)                          // the DM bond under loss alone
                    for (int a = 0; a < 9; a++) for (int b = a + 1; b < 9; b++) settings.Add(new Sextant.Setting(2, terms, bath, Terms((nine[a], 1), (nine[b], 2))));
            }
        }
        int theodolite = 0, seen = 0;
        foreach (var s in settings)
        {
            var d = Sextant.Decide(s);
            Assert.True(d.Kind is Sextant.Palindrome.Witnessed or Sextant.Palindrome.Obstructed, d.Detail);
            if (d.Kind == Sextant.Palindrome.Witnessed)
            {
                Assert.Null(Sextant.OddTraceObstruction(s, 16));
                if (d.Detail.StartsWith("the theodolite")) theodolite++;
            }
            else
            {
                var alone = new Theodolite.Setting(2, s.H, s.Jumps);
                bool reads = new[] { Theodolite.Relation.Reflection, Theodolite.Relation.Pi }.Any(rel =>
                    Theodolite.Read(alone, rel) is not null || Theodolite.ReadRelabelled(alone, rel) is not null
                    || Theodolite.ReadRotated(alone, rel) is not null || Theodolite.ReadSectors(alone, rel) is not null);
                if (reads) seen++;
            }
        }
        Assert.True(theodolite > 0);
        Assert.True(seen > 0);
    }

    // A jump string counts toward the ceiling with |rate|·2^k, the squared moduli of the entries of its matrix on its k
    // sites: on two sites ZZ at MaxInputSum/4 is a setting at the ceiling, its dissipator -8 times the rate on a string
    // it anticommutes with, and one more is refused, as is the negative rate of that size; on three sites XZY at
    // MaxInputSum/8, and one more is refused, while ZZI, on two of the three sites, passes at MaxInputSum/4 and is
    // refused one above. Counted like a letter, 2 per unit of rate, or not at all, each setting one past the ceiling
    // would pass; counted as 2^N for the system's N sites, ZZI at MaxInputSum/4 would be refused.
    [Fact]
    public void A_Jump_String_Counts_Toward_The_Ceiling()
    {
        long top = Sextant.Setting.MaxInputSum;
        var at = new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("ZZ", top / 4)));
        Assert.Equal(new LetterCube.Gauss(-8 * (top / 4), 0), at.DissipatorTimesFour[(PauliString.Parse("XI"), PauliString.Parse("XI"))]);
        Assert.False(at.DissipatorTimesFour.ContainsKey((PauliString.Parse("XX"), PauliString.Parse("XX"))));
        Assert.Throws<ArgumentOutOfRangeException>(() => new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("ZZ", top / 4 + 1))));
        Assert.Throws<ArgumentOutOfRangeException>(() => new Sextant.Setting(2, Terms(), NoOneSiteJumps, Terms(("ZZ", -(top / 4) - 1))));
        Assert.Single(new Sextant.Setting(3, Terms(), NoOneSiteJumps, Terms(("XZY", top / 8))).StringJumps);
        Assert.Throws<ArgumentOutOfRangeException>(() => new Sextant.Setting(3, Terms(), NoOneSiteJumps, Terms(("XZY", top / 8 + 1))));
        Assert.Single(new Sextant.Setting(3, Terms(), NoOneSiteJumps, Terms(("ZZI", top / 4))).StringJumps);
        Assert.Throws<ArgumentOutOfRangeException>(() => new Sextant.Setting(3, Terms(), NoOneSiteJumps, Terms(("ZZI", top / 4 + 1))));
    }

    // ---- the sectors: a shift that is one number on each sector ----

    static List<PauliString> CommutingWith(string q, bool commuting)
        => LetterCube.Strings(2).Where(s => PauliString.Commute(PauliString.Parse(q), s) == commuting).ToList();

    // The route that passes through no element: the odd traces of L on one sector, centred at the sector's own mean,
    // modulo both primes up to the sector's dimension.
    static bool OddTracesVanishOn(Sextant.Setting s, IReadOnlyCollection<PauliString> sector)
        => ModP.Primes.All(p => Sextant.CentredTracesModP(s, sector.Count, p, sector).All(t => t.Power % 2 == 0 || t.Trace == 0));

    // The mean of L's eigenvalues on a block, Tr L_V / dim V, as a fraction in the centres' form.
    static string MeanOf(Sextant.Setting s, IReadOnlyCollection<PauliString> block)
    {
        var on = block.ToHashSet();
        long trace4 = s.HamiltonianTimesFour.Concat(s.DissipatorTimesFour).Where(kv => kv.Key.Row == kv.Key.Col && on.Contains(kv.Key.Row)).Sum(kv => kv.Value.Re);
        long den = 4L * block.Count, g = (long)BigInteger.GreatestCommonDivisor(Math.Abs(trace4), den);
        if (trace4 == 0) return "0";
        return den / g == 1 ? $"{trace4 / g}" : $"{trace4 / g}/{den / g}";
    }

    static LetterCube.Move Left(string g) => new($"rho -> {g}·rho",
        g.Select(c => LetterCube.FromSandwich($"{c}.rho", LetterCube.LetterMatrix(c), LetterCube.LetterMatrix('I'))).ToArray());

    // The reading's conditions computed from scratch, a route of its own beside SectorShift's, for the form -L^dagger - C
    // (the one each case below is asked in): S L S^-1 + L^dagger formed entry by entry and whether it is diagonal,
    // whether C is one number, whether L and S keep its levels, and each level in the order of C with its size and
    // whether it lies off its centre line (L + L^dagger + C not zero on it).
    static (bool Diagonal, bool OneNumber, bool LKeeps, bool SKeeps, (int Size, bool Off)[] Levels) Conditions(
        Sextant.Setting s, LetterCube.Move m)
    {
        var zero = LetterCube.Gauss.Zero;
        var l = new Dictionary<(PauliString, PauliString), LetterCube.Gauss>();
        foreach (var part in new[] { s.HamiltonianTimesFour, s.DissipatorTimesFour })
            foreach (var (k, v) in part) l[k] = (l.TryGetValue(k, out var o) ? o : zero) + v;
        LetterCube.Gauss At((PauliString, PauliString) k) => l.TryGetValue(k, out var v) ? v : zero;
        var y = new Dictionary<(PauliString, PauliString), LetterCube.Gauss>();
        void Put((PauliString, PauliString) k, LetterCube.Gauss v) => y[k] = (y.TryGetValue(k, out var o) ? o : zero) + v;
        foreach (var ((r, c), v) in l)
        {
            var (ri, rp) = m.Apply(r);
            var (ci, cp) = m.Apply(c);
            Put((ri, ci), rp * v * cp.Conj);
            Put((c, r), v.Conj);
        }
        var strings = LetterCube.Strings(s.N).ToList();
        var c4 = strings.ToDictionary(x => x, x => y.TryGetValue((x, x), out var v) ? -v.Re : 0L);
        bool diagonal = y.All(kv => kv.Key.Item1 == kv.Key.Item2 || kv.Value.IsZero);
        bool lKeeps = l.All(kv => kv.Value.IsZero || c4[kv.Key.Item1] == c4[kv.Key.Item2]);
        bool sKeeps = strings.All(x => c4[m.Apply(x).Image] == c4[x]);
        var levels = c4.GroupBy(kv => kv.Value).OrderBy(g => g.Key).Select(g => (g.Count(), g.Select(kv => kv.Key).Any(a => strings.Any(b =>
            !(At((a, b)) + At((b, a)).Conj + (a == b ? new LetterCube.Gauss(c4[a], 0) : zero)).IsZero)))).ToArray();
        return (diagonal, c4.Values.Distinct().Count() == 1, lKeeps, sKeeps, levels);
    }

    static readonly (int, LetterCube.Gauss[,], long)[] PageXY = { (0, LetterCube.LetterMatrix('X'), 1L), (0, LetterCube.LetterMatrix('Y'), 1L) };

    // The sodium nucleus of the sextant's page: the rates 9, 3, 3, 1 and 1 (J0 = 6, J1 = 2, J2 = 2/3) and the splitting
    // q = 2. Its whole spectrum does not pair, and left multiplication by ZZ carries L to -L^dagger - C with C one number
    // on the strings commuting with ZZ and another on those anticommuting with it: F167's two centres, -c1 = -3(J1 + J2)
    // and -c2 = -c1 - 3J0 (docs/ANALYTICAL_FORMULAS.md), in the rates -2(r_ZX + r_XI) = -8 and -8 - 2 r_ZZ = -26; the
    // odd traces of each sector vanish, those of the whole spectrum do not. F167's own map, S(X) = Gamma0·X^T, the
    // transpose followed by Z on both sites, reads the same two sectors about the same centres as -L - C. With the
    // term XY added, which commutes with ZZ and is not real, the left multiplication still reads them and S reads
    // nothing: the transpose no longer reverses -i[H, ·].
    [Fact]
    public void The_Sodium_Nucleus_Pairs_Within_Its_Two_Sectors_About_The_Centres_Of_F167()
    {
        var page = new Sextant.Setting(2, Terms(("ZZ", 2)), PageXY, Terms(("ZZ", 9), ("ZX", 3), ("ZY", 3)));
        Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(page).Kind);
        var r = Sextant.Sectors(page);
        Assert.NotNull(r);
        Assert.Equal("rho -> ZZ·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings "
            + "commuting with ZZ pairs about -8, on the 8 anticommuting with ZZ about -26", r!.Detail);
        Assert.Equal(new[] { "ZZ" }, r.Parities.Select(q => q.ToString(2)).ToArray());
        Assert.Equal(CommutingWith("ZZ", true), r.Sectors[0].Strings);
        Assert.Equal(CommutingWith("ZZ", false), r.Sectors[1].Strings);
        long c1 = 2 * (3 + 1), c2 = c1 + 2 * 9;
        Assert.Equal(new[] { $"{-c1}", $"{-c2}" }, r.Sectors.Select(x => x.Centre).ToArray());
        Assert.All(r.Sectors, x => Assert.True(OddTracesVanishOn(page, x.Strings)));
        Assert.NotNull(Sextant.OddTraceObstruction(page, 16));
        var s = LetterCube.Move.Uniform(LetterCube.FromSandwich("Z.rho^T", LetterCube.LetterMatrix('Z'), LetterCube.LetterMatrix('I'), transpose: true), 2);
        var viaS = Sextant.AskBySectors(page, s);
        Assert.Equal(Sextant.Verdict.PiReflection, viaS!.Verdict);
        Assert.Equal(r.Sectors.Select(x => (x.Centre, string.Join(",", x.Strings))), viaS.Sectors.Select(x => (x.Centre, string.Join(",", x.Strings))));
        var turned = new Sextant.Setting(2, Terms(("ZZ", 2), ("XY", 1)), PageXY, Terms(("ZZ", 9), ("ZX", 3), ("ZY", 3)));
        Assert.Equal(r.Detail, Sextant.Sectors(turned)!.Detail);
        Assert.Null(Sextant.AskBySectors(turned, s));
        // a zero term asks nothing of the element: written as X:0 on both sites, no Hamiltonian leaves rho -> ZZ·rho
        var zero = new Sextant.Setting(2, Terms(("XI", 0), ("IX", 0)), PageXY, Terms(("ZZ", 9), ("ZX", 3), ("ZY", 3)));
        Assert.Equal("rho -> ZZ·rho", Sextant.Sectors(zero)!.Element);
    }

    // Every set of the nucleus's five jumps, at the unequal rates 2, 3, 5, 7 and 11, under the four Hamiltonians of the
    // census above and two more that commute with ZZ, the central transition's lock XX + YY and a splitting with the
    // term XY, which is not real. Wherever the jump ZZ acts beside another jump, the reading is ZZ's two sectors about
    // -sigma' and -sigma' - 2 r_ZZ, sigma' the summed rates of the other jumps present: F167's two centres, at rates
    // that need not be the model's (ZX and ZY at one rate, XI and YI at another), 90 settings. Why ZZ's: left
    // multiplication by ZZ commutes with every such H, keeps the jump ZZ and reflects the four others, so it reads two
    // sectors, the fewest a reading has. Before it the strings are asked in the order II, ZI, IZ: II keeps every jump,
    // which puts every sector on its centre line; ZI keeps ZZ and whichever of ZX and ZY act, IZ keeps ZZ and whichever
    // of XI and YI act, and ZZ, ZX, ZY are independent strings over GF(2), as are ZZ, XI, YI, so beside ZZ any further
    // kept jump, at a nonzero rate, gives C a third value; their one reading of two sectors is ZZ's, with ZI or IZ as
    // its element where it acts on the jumps as ZZ does. (Beside a jump outside the five this fails: with X light on
    // site 0, Y light on site 1 and the strings ZZ and ZX, ZI keeps ZZ, ZX and IY, which are dependent, and where those
    // three share one rate it reads 4 and 12 strings.) With ZZ alone every sector lies on
    // its centre line under the splitting, the offset or both, and nothing is read there. The 31 other readings, 16
    // without a Hamiltonian and 15 under the offset, name other sectors; under the offset without ZZ, with XI and YI, the element is the quarter-turn about Z on both sites, which
    // keeps the offset and carries XI's jump onto YI's, at another rate. On every sector of every reading the odd
    // traces vanish, the route through no element.
    [Fact]
    public void Every_Sector_Reading_Of_The_Nucleus_Pairs_By_Its_Odd_Traces()
    {
        var hamiltonians = SodiumH.Select(kv => (kv.Key, kv.Value))
            .Append(("lock", new[] { ("XX", 1L), ("YY", 1L) }))
            .Append(("imaginary", new[] { ("ZZ", 1L), ("XY", 1L) })).ToList();
        var read = new Dictionary<string, int>();
        var failures = new List<string>();
        for (int mask = 1; mask < 32; mask++)
        {
            var js = SodiumJumps.Where((_, i) => ((mask >> i) & 1) == 1).ToList();
            foreach (var (h, terms) in hamiltonians)
            {
                var s = new Sextant.Setting(2, terms.Select(x => (PauliString.Parse(x.Item1), x.Item2)), NoOneSiteJumps,
                    js.Select(j => (PauliString.Parse(j), SodiumRates[j])));
                string name = $"{h} {string.Join(",", js)}";
                bool kept = js.Contains("ZZ") && js.Count > 1;
                var r = Sextant.Sectors(s);
                if (r is null)
                {
                    if (kept) failures.Add($"{name}: no reading");
                    continue;
                }
                string kind = kept ? "ZZ beside another jump" : h;
                read[kind] = read.GetValueOrDefault(kind) + 1;
                foreach (var x in r.Sectors)
                {
                    if (!OddTracesVanishOn(s, x.Strings)) failures.Add($"{name}: an odd trace on the sector about {x.Centre}");
                    if (x.Centre != MeanOf(s, x.Strings)) failures.Add($"{name}: the sector about {x.Centre} has its mean at {MeanOf(s, x.Strings)}");
                }
                if (!kept) continue;
                long sigma = js.Where(j => j != "ZZ").Sum(j => SodiumRates[j]);
                var want = new[] { ($"{-sigma}", CommutingWith("ZZ", true)), ($"{-sigma - 2 * SodiumRates["ZZ"]}", CommutingWith("ZZ", false)) };
                if (r.Sectors.Count != 2 || Enumerable.Range(0, 2).Any(k => r.Sectors[k].Centre != want[k].Item1 || !r.Sectors[k].Strings.SequenceEqual(want[k].Item2)))
                    failures.Add($"{name}: {r.Detail}");
            }
        }
        Assert.True(failures.Count == 0, string.Join("\n", failures));
        Assert.Equal("ZZ beside another jump: 90; none: 16; offset: 15", string.Join("; ", read.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => $"{kv.Key}: {kv.Value}")));
        foreach (var h in new[] { "splitting", "offset", "both" }) Assert.Null(Sextant.Sectors(Sodium(h, new[] { "ZZ" })));
        Assert.Equal("the map I -> I, X -> Y, Y -> -X, Z -> Z on every site", Sextant.Sectors(Sodium("offset", new[] { "XI", "YI" }))!.Element);
    }

    // The strings commuting with ZZ and those anticommuting with it are kept apart by L wherever H commutes with ZZ and
    // every jump is a Pauli string; that alone does not make them pair. Under the offset 2ZI + IZ with the jumps ZZ, XI,
    // IX and XX at the rates 2, 3, 5 and 7, the trace of M^3 on each, M centred at its own mean, is not zero modulo a
    // prime, so neither pairs about any centre, and the sextant reads no sectors there. The traces are asked only of a
    // block L keeps, each string once and on the setting's sites: XI alone L does not keep (the offset's ZI carries it
    // to YI), II given twice would count its block twice, and XIZ reaches past the second site; asking any of them
    // throws. A jump with a trace hides part of a Hamiltonian (1 + iZ at the rate 1 is Z light and a field -Z): beside
    // the field Z the two cancel, L is Z light alone and keeps {I, X}, and the traces there are read; beside the field
    // -Z they add, and L carries X to Y.
    [Fact]
    public void Two_Blocks_That_L_Keeps_Apart_Need_Not_Pair()
    {
        var s = new Sextant.Setting(2, Terms(("ZI", 2), ("IZ", 1)), NoOneSiteJumps, Terms(("ZZ", 2), ("XI", 3), ("IX", 5), ("XX", 7)));
        Assert.Null(Sextant.Sectors(s));
        foreach (var commuting in new[] { true, false })
            Assert.Contains(Sextant.CentredTracesModP(s, 3, ModP.Primes[0], CommutingWith("ZZ", commuting)), t => t.Power == 3 && t.Trace != 0);
        Assert.Throws<ArgumentException>(() => Sextant.CentredTracesModP(s, 3, ModP.Primes[0], new[] { PauliString.Parse("XI") }).ToList());
        Assert.Throws<ArgumentException>(() => Sextant.CentredTracesModP(s, 3, ModP.Primes[0], new[] { PauliString.Parse("II"), PauliString.Parse("II") }).ToList());
        Assert.Throws<ArgumentException>(() => Sextant.CentredTracesModP(s, 3, ModP.Primes[0], new[] { PauliString.Parse("XIZ") }).ToList());
        var one = LetterCube.Gauss.One;
        var traced = new[,] { { one + LetterCube.Gauss.I, LetterCube.Gauss.Zero }, { LetterCube.Gauss.Zero, one - LetterCube.Gauss.I } };
        var iAndX = new[] { PauliString.Parse("I"), PauliString.Parse("X") };
        var cancelled = new Sextant.Setting(1, Terms(("Z", 1)), new[] { (0, traced, 1L) });
        Assert.Equal(new[] { 0L, 128L }, Sextant.CentredTracesModP(cancelled, 2, ModP.Primes[0], iAndX).Select(x => x.Trace).ToArray());
        var added = new Sextant.Setting(1, Terms(("Z", -1)), new[] { (0, traced, 1L) });
        Assert.Throws<ArgumentException>(() => Sextant.CentredTracesModP(added, 2, ModP.Primes[0], iAndX).ToList());
    }

    // Jumps that are not Pauli letters. Loss and gain at one rate on site 0 are X and Y light at half the rate there, and
    // beside Z light at 2 on site 1, without a Hamiltonian, left multiplication by ZI reflects them and keeps the Z light:
    // two sectors, the strings commuting with IZ about -1 and the others about -5. Left multiplications are grouped by
    // what they do to each jump, and a letter on the site of a jump that is not a Pauli letter is part of that. A tilted
    // jump X + Z on site 0 of two, again without a Hamiltonian: the map that turns Y and Z by a half-turn about X on every
    // site reads three sectors about 0, -2 and -4, the middle one off its centre line through the entries of
    // L + L^dagger off the diagonal, which the tilted jump has. A move that sends two letters of a site to one is refused.
    [Fact]
    public void Jumps_That_Are_Not_Pauli_Letters_Are_Read_Through_What_The_Element_Does_To_Them()
    {
        var lossGain = new Sextant.Setting(2, Terms(("XX", 0)),
            new[] { (0, LetterCube.Lowering, 1L), (0, LetterCube.Raising, 1L), (1, LetterCube.LetterMatrix('Z'), 2L) });
        Assert.Equal("rho -> ZI·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings "
            + "commuting with IZ pairs about -1, on the 8 anticommuting with IZ about -5", Sextant.Sectors(lossGain)!.Detail);
        var one = LetterCube.Gauss.One;
        var tilted = new Sextant.Setting(2, Terms(), new[] { (0, new[,] { { one, one }, { one, -one } }, 1L) });
        Assert.Equal("the map I -> I, X -> X, Y -> -Y, Z -> -Z on every site carries L to -L^dagger - C, C one number on each sector: "
            + "the spectrum of L on the 4 strings commuting with ZI and XI pairs about 0, on the 8 commuting with XI and anticommuting "
            + "with ZI or commuting with ZI and anticommuting with XI about -2, on the 4 anticommuting with ZI and XI about -4",
            Sextant.Sectors(tilted)!.Detail);
        var squash = new LetterCube.SiteMove("X -> I", new[] { 0, 0, 2, 3 }, Enumerable.Repeat(one, 4).ToArray());
        Assert.Throws<ArgumentException>(() => Sextant.AskBySectors(tilted, LetterCube.Move.Uniform(squash, 2)));
        var scaled = new LetterCube.SiteMove("2 on I", new[] { 0, 1, 2, 3 }, new[] { new LetterCube.Gauss(2, 0), one, one, one });
        Assert.Throws<ArgumentException>(() => Sextant.AskBySectors(tilted, LetterCube.Move.Uniform(scaled, 2)));
    }

    // The sodium chain's ladder (experiments/nmr/THE_SODIUM_CHAIN.md, the ladder, typed in Core as
    // SodiumChainMirrorLadderClaim): two nuclei on four sites, each with its five jumps written at full length, and the
    // Ising coupling 4·I_z⊗I_z = 4ZIZI + 2ZIIZ + 2IZZI + IZIZ between them, which commutes with ZZII and IIZZ. Left
    // multiplication by ZZZZ keeps the two jumps ZZ and reflects the eight others, and the part with bright set B pairs
    // about -s_B, s_B the summed rate of the reflected jumps plus twice the ZZ rates of the nuclei in B: at rates of
    // their own on the two nuclei four rungs, and at one set of rates for both three, the middle rung holding the
    // strings bright on either nucleus alone. Each rung is its sector's mean, and the odd traces up to the seventh power
    // vanish there.
    [Fact]
    public void Two_Sodium_Nuclei_Read_The_Ladder_Of_The_Sodium_Chain()
    {
        var ising = Terms(("ZIZI", 4), ("ZIIZ", 2), ("IZZI", 2), ("IZIZ", 1)).ToList();
        string[] jumps = { "ZZ", "ZX", "ZY", "XI", "YI" };
        foreach (var (first, second) in new[]
        {
            (new long[] { 2, 3, 5, 7, 11 }, new long[] { 13, 17, 19, 23, 29 }),
            (new long[] { 6, 3, 3, 1, 1 }, new long[] { 6, 3, 3, 1, 1 }),
        })
        {
            var strings = jumps.Select((j, k) => (PauliString.Parse(j + "II"), first[k]))
                .Concat(jumps.Select((j, k) => (PauliString.Parse("II" + j), second[k])));
            var s = new Sextant.Setting(4, ising, NoOneSiteJumps, strings);
            var r = Sextant.Sectors(s);
            long reflected = first.Skip(1).Sum() + second.Skip(1).Sum();
            var rungs = new[] { 0, 2 * first[0], 2 * second[0], 2 * first[0] + 2 * second[0] }
                .Select(x => reflected + x).Distinct().OrderBy(x => x).Select(x => $"{-x}").ToArray();
            Assert.Equal("rho -> ZZZZ·rho", r!.Element);
            Assert.Equal(rungs, r.Sectors.Select(x => x.Centre).ToArray());
            Assert.All(r.Sectors, x => Assert.Equal(MeanOf(s, x.Strings), x.Centre));
            Assert.All(r.Sectors, x => Assert.True(ModP.Primes.All(p => Sextant.CentredTracesModP(s, 7, p, x.Strings).All(tr => tr.Power % 2 == 0 || tr.Trace == 0))));
        }
    }

    // The sectors are named by a basis of the strings whose parities C reads, shortest first. Without a Hamiltonian,
    // with X light on site 0 at the rate 7, Y light on site 1 at 5 and the jump strings ZZ and ZX at 2 and 3, left
    // multiplication by ZI copies ZZ, ZX and the Y light and reflects the X light: C reads the parities of IY and ZZ
    // (ZX's being the product of the two), four sectors of four strings, each written as its pattern. With three
    // basis strings the words still stand: under Z light at the rates 1 to 4 on four sites, XIII copies the light on
    // sites 1 to 3, eight sectors of 32 strings. With four, only the sizes: on five sites at the rates 1 to 5, XIIII
    // reads levels of 64 and 128 strings, rates that sum alike falling into one level.
    [Fact]
    public void The_Sectors_Are_Named_By_A_Basis_Of_The_Parities_C_Reads()
    {
        var mixed = new Sextant.Setting(2, Terms(), new[] { (0, LetterCube.LetterMatrix('X'), 7L), (1, LetterCube.LetterMatrix('Y'), 5L) },
            Terms(("ZZ", 2), ("ZX", 3)));
        var a = Sextant.AskBySectors(mixed, Left("ZI"));
        Assert.Equal("rho -> ZI·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 4 strings commuting "
            + "with IY and ZZ pairs about -7, on the 4 commuting with IY and anticommuting with ZZ about -17, on the 4 anticommuting "
            + "with IY and ZZ about -21, on the 4 commuting with ZZ and anticommuting with IY about -23", a!.Detail);
        Assert.Equal(new[] { "IY", "ZZ" }, a.Parities.Select(q => q.ToString(2)).ToArray());
        var z4 = new Sextant.Setting(4, Terms(), Enumerable.Range(0, 4).Select(l => (l, LetterCube.LetterMatrix('Z'), (long)(l + 1))));
        var b = Sextant.AskBySectors(z4, Left("XIII"));
        Assert.Equal((3, 8), (b!.Parities.Count, b.Sectors.Count));
        Assert.StartsWith("rho -> XIII·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 32 strings "
            + "commuting with IZII, IIZI and IIIZ pairs about -1, on the 32 commuting with IIZI and IIIZ and anticommuting with IZII about -5,", b.Detail);
        var z5 = new Sextant.Setting(5, Terms(), Enumerable.Range(0, 5).Select(l => (l, LetterCube.LetterMatrix('Z'), (long)(l + 1))));
        var c = Sextant.AskBySectors(z5, Left("XIIII"));
        Assert.Equal(4, c!.Parities.Count);
        Assert.StartsWith("rho -> XIIII·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 64 strings "
            + "of one sector pairs about -1, on the 64 of another about -5,", c.Detail);
        Assert.Contains("on the 128 of another about -11", c.Detail);
    }

    // An element that differs from site to site: under the offset 2ZI + IZ with the jump strings ZZ, ZX and XX at the
    // rates 2, 3 and 5, left multiplication by IZ commutes with H, copies ZZ and reflects ZX and XX, and reads ZZ's two
    // sectors about -8 and -12; no uniform map of the closure reads a sector there.
    [Fact]
    public void A_Sector_Element_Can_Differ_From_Site_To_Site()
    {
        var s = new Sextant.Setting(2, Terms(("ZI", 2), ("IZ", 1)), NoOneSiteJumps, Terms(("ZZ", 2), ("ZX", 3), ("XX", 5)));
        var r = Sextant.Sectors(s);
        Assert.Equal("rho -> IZ·rho carries L to -L^dagger - C, C one number on each sector: the spectrum of L on the 8 strings "
            + "commuting with ZZ pairs about -8, on the 8 anticommuting with ZZ about -12", r!.Detail);
        Assert.All(r.Sectors, x => Assert.True(OddTracesVanishOn(s, x.Strings)));
        Assert.All(LetterCube.Closure(), m => Assert.Null(Sextant.AskBySectors(s, LetterCube.Move.Uniform(m, 2))));
    }

    // What is not a sector reading. A shift that is one number is the decision's verdict: on the Heisenberg chain of
    // three sites under Z light, R reflects with c = 6, and asked by sectors it reads nothing, nor does the whole search.
    // A copy of the dissipator puts every sector on its centre line: on the Ising pair under Z light at the rate 1 on
    // both sites, the identity and left multiplication by ZI, IZ and ZZ carry L to -L^dagger - C with C = -(L +
    // L^dagger), one number on each level of the dissipator (4, 8 and 4 strings), each eigenvalue there its own partner
    // on the line Re = -c/2; none is read, and the pair is Witnessed as a whole. And a block of one or two strings pairs
    // about its mean whatever the element: one qubit under X light at the rate 1 and Z light at 3, where rho -> X·rho
    // carries L to -L^dagger - C with C one number on {I, X} and another on {Y, Z}, off the centre line on both, and
    // nothing is read. At the rates 1 and 2 the decay rates of Z, X and Y, 2, 4 and 6, are evenly spaced, and the
    // quarter-turn about X, exchanging Y and Z, reads the three strings about -4: a pairing that equal steps between
    // inputs make.
    [Fact]
    public void A_Shift_That_Is_One_Number_And_The_Centre_Line_Are_No_Sector_Readings()
    {
        var qubit = new Sextant.Setting(1, Terms(), new[] { (0, LetterCube.LetterMatrix('X'), 1L), (0, LetterCube.LetterMatrix('Z'), 3L) });
        var q = Conditions(qubit, Left("X"));
        Assert.Equal((true, false, true, true), (q.Diagonal, q.OneNumber, q.LKeeps, q.SKeeps));
        Assert.Equal(new[] { (2, true), (2, true) }, q.Levels);
        Assert.Null(Sextant.AskBySectors(qubit, Left("X")));
        Assert.Null(Sextant.Sectors(qubit));
        var even = new Sextant.Setting(1, Terms(), new[] { (0, LetterCube.LetterMatrix('X'), 1L), (0, LetterCube.LetterMatrix('Z'), 2L) });
        Assert.Equal("the map I -> I, X -> X, Y -> Z, Z -> -Y on every site carries L to -L^dagger - C, C one number on each sector: "
            + "the spectrum of L on the 1 string commuting with Z and X pairs about 0, on the 3 commuting with X and anticommuting with Z "
            + "or commuting with Z and anticommuting with X or anticommuting with Z and X about -4", Sextant.Sectors(even)!.Detail);
        var chain = Heisenberg(3, Every(3, LetterCube.LetterMatrix('Z'), 1));
        var r = LetterCube.TableMoves(3).Single(m => m.Name.StartsWith("R,"));
        Assert.Equal((Sextant.Verdict.Reflection, "6"), (Sextant.Ask(chain, r).Verdict, Sextant.Ask(chain, r).C));
        Assert.Null(Sextant.AskBySectors(chain, r));
        Assert.Null(Sextant.Sectors(chain));
        var ising = Sextant.Setting.Chain(2, new[] { ("ZZ", 1L) }, Every(2, LetterCube.LetterMatrix('Z'), 1));
        foreach (var g in new[] { "II", "ZI", "IZ", "ZZ" })
        {
            var i = Conditions(ising, Left(g));
            Assert.Equal((true, false, true, true), (i.Diagonal, i.OneNumber, i.LKeeps, i.SKeeps));
            Assert.Equal(new[] { (4, false), (8, false), (4, false) }, i.Levels);
            Assert.Null(Sextant.AskBySectors(ising, Left(g)));
        }
        Assert.Null(Sextant.Sectors(ising));
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(ising).Kind);
    }

    // The whole spectrum can pair while the two sector centres stay apart (docs/CAUGHT_ERRORS.md, the stale maps of
    // 2026-11-01: the two centres once written as coinciding where only the whole spectrum has one). With H = IZ and the
    // jump strings ZZ, ZX and ZY at the rates 2, 3 and 5 (no XI or YI; the sodium page's section on the dynamic
    // frequency shift has such points), XI commutes with H and anticommutes with every jump, so the whole spectrum pairs
    // about -10, while ZZ's sectors pair about -8 and -12, 2 r_ZZ apart, with -10 their midpoint.
    [Fact]
    public void The_Whole_Spectrum_Can_Pair_While_The_Sector_Centres_Stay_Apart()
    {
        var s = new Sextant.Setting(2, Terms(("IZ", 1)), NoOneSiteJumps, Terms(("ZZ", 2), ("ZX", 3), ("ZY", 5)));
        var d = Sextant.Decide(s);
        Assert.Equal(Sextant.Palindrome.Witnessed, d.Kind);
        Assert.EndsWith("c = 20)", d.Detail.Replace("; no element of the closure reflects, the element sits outside it", ""));
        var r = Sextant.Sectors(s);
        Assert.Equal(new[] { "-8", "-12" }, r!.Sectors.Select(x => x.Centre).ToArray());
        Assert.Equal(new[] { "ZZ" }, r.Parities.Select(q => q.ToString(2)).ToArray());
    }

    // Each condition on the levels can fail alone. Under the offset at the census rates, left multiplication by ZI copies
    // ZZ, ZX and ZY and reflects XI and YI: S L S^-1 + L^dagger is diagonal and ZI keeps every level, but L does not, its
    // term IZ joining strings at which C differs (it trades ZX's parity for ZY's, at the rates 3 and 5), so nothing is
    // read, though one level holds four strings. Without a Hamiltonian, under X, Y and Z light at the rates 1, 2 and 3 on
    // both sites, the letters turned X to Y to Z to X on both sites give a diagonal S L S^-1 + L^dagger whose levels L,
    // being diagonal, keeps, but the turn carries strings to other levels (one level holds three strings), so nothing is
    // read. Of several readings the one with the fewest sectors is printed: under the offset at the page's rates, where XI
    // and YI share one rate and ZX and ZY another, left multiplication by ZI and by IZ reads six sectors each, and the
    // sextant reads ZZ's two.
    [Fact]
    public void A_Level_That_L_Or_The_Element_Does_Not_Keep_Reads_Nothing_And_The_Fewest_Sectors_Are_Read()
    {
        var zi = Conditions(Sodium("offset", SodiumJumps), Left("ZI"));
        Assert.Equal((true, false, false, true), (zi.Diagonal, zi.OneNumber, zi.LKeeps, zi.SKeeps));
        Assert.Contains(zi.Levels, x => x.Size == 4 && x.Off);
        Assert.Null(Sextant.AskBySectors(Sodium("offset", SodiumJumps), Left("ZI")));
        var light = new Sextant.Setting(2, Terms(),
            new[] { 0, 1 }.SelectMany(l => new[] { (l, LetterCube.LetterMatrix('X'), 1L), (l, LetterCube.LetterMatrix('Y'), 2L), (l, LetterCube.LetterMatrix('Z'), 3L) }));
        var cycle = new LetterCube.SiteMove("X -> Y -> Z -> X", new[] { 0, 2, 3, 1 }, Enumerable.Repeat(LetterCube.Gauss.One, 4).ToArray());
        var turned = Conditions(light, LetterCube.Move.Uniform(cycle, 2));
        Assert.Equal((true, false, true, false), (turned.Diagonal, turned.OneNumber, turned.LKeeps, turned.SKeeps));
        Assert.Contains(turned.Levels, x => x.Size == 3 && x.Off);
        Assert.Null(Sextant.AskBySectors(light, LetterCube.Move.Uniform(cycle, 2)));
        var offset = new Sextant.Setting(2, Terms(("ZI", 2), ("IZ", 1)), PageXY, Terms(("ZZ", 9), ("ZX", 3), ("ZY", 3)));
        Assert.Equal(6, Sextant.AskBySectors(offset, Left("ZI"))!.Sectors.Count);
        Assert.Equal(6, Sextant.AskBySectors(offset, Left("IZ"))!.Sectors.Count);
        var r = Sextant.Sectors(offset);
        Assert.Equal((2, "ZZ"), (r!.Sectors.Count, string.Join(",", r.Parities.Select(q => q.ToString(2)))));
    }

    // ---- at every value: the inputs whose parts one element carries alone ----
    //
    // L is linear in the inputs of a setting line, one per placed term of H and one per rate, so an element that carries
    // the setting and the part of every input of a set alone, in one form, carries L at every value of those inputs with
    // the others as typed. Each case below has its answer by hand or from a proof.

    static Sextant.Input Term(int n, string letters, long value)
        => new(letters, value, new Sextant.Setting(n, new[] { (PauliString.Parse(letters), 1L) }, Array.Empty<(int, LetterCube.Gauss[,], long)>()));

    static Sextant.Input RateOf(int n, int site, string kind, long value)
        => new(kind is "loss" or "gain" ? $"{kind} on site {site}" : $"{kind} light on site {site}", value, new Sextant.Setting(n, Array.Empty<(PauliString, long)>(),
            new[] { (site, kind switch { "loss" => LetterCube.Lowering, "gain" => LetterCube.Raising, _ => LetterCube.LetterMatrix(kind[0]) }, 1L) }));

    // the setting the inputs make, every input at its value
    static Sextant.Setting Made(int n, IReadOnlyList<Sextant.Input> inputs)
    {
        var h = new List<(PauliString, long)>();
        var jumps = new List<(int, LetterCube.Gauss[,], long)>();
        foreach (var x in inputs.Where(x => x.Value != 0))
        {
            foreach (var (t, _) in x.Part.H) h.Add((t, x.Value));
            foreach (var (site, j, _) in x.Part.Jumps) jumps.Add((site, j, x.Value));
        }
        return new Sextant.Setting(n, h, jumps);
    }

    static Sextant.Input[] With(Sextant.Input[] inputs, params long[] values)
        => inputs.Select((x, i) => x with { Value = values[i] }).ToArray();

    // F1's case, every term reflected on its own: the Heisenberg pair under Z light, each bond letter its own input
    [Fact]
    public void The_Heisenberg_Pair_Under_Z_Light_Pairs_At_Every_Value_Of_Every_Input()
    {
        var inputs = new[] { Term(2, "XX", 1), Term(2, "YY", 1), Term(2, "ZZ", 1), RateOf(2, 0, "Z", 1), RateOf(2, 1, "Z", 1) };
        var r = Sextant.EveryValue(Made(2, inputs), inputs);
        Assert.Empty(r.Held);
        Assert.Equal(inputs.Select(x => x.Name), r.Free);
        Assert.StartsWith("at every value: ", r.Line);
    }

    // Gate 10b of F158's proof: ZZ with a field X on site 0, X light on site 1 alone. The colourings carry the bond, the
    // field and the light on site 1, and no element read here carries L and X light on site 0 alone, which, switched on, breaks the
    // pairing.
    [Fact]
    public void A_Typed_Zero_The_Element_Does_Not_Carry_Is_Held_At_Zero()
    {
        var inputs = new[] { Term(2, "ZZ", 1), Term(2, "XI", 1), RateOf(2, 0, "X", 0), RateOf(2, 1, "X", 5) };
        var r = Sextant.EveryValue(Made(2, inputs), inputs);
        Assert.Equal(new[] { "ZZ", "XI", "X light on site 1" }, r.Free);
        Assert.Equal(new[] { "X light on site 0" }, r.Held);
        Assert.StartsWith("at every value of every input but X light on site 0: ", r.Line);
        Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(Made(2, With(inputs, 1, 1, 3, 5))).Kind);
    }

    // With no jumps Ask reads a map that keeps L_H as a copy, though it reflects with c = 0: two maps of the closure on
    // both sites carry the bond and loss on either site, rho -> X·rho·XZ among them, so the reading asks every map in
    // both forms by its own check.
    [Fact]
    public void A_Map_Ask_Reads_As_A_Copy_Carries_Loss_At_Every_Value()
    {
        var inputs = new[] { Term(2, "XX", 1), RateOf(2, 0, "loss", 0), RateOf(2, 1, "loss", 0) };
        var r = Sextant.EveryValue(Made(2, inputs), inputs);
        Assert.Empty(r.Held);
        Assert.NotEqual(Sextant.Palindrome.Obstructed, Sextant.Decide(Made(2, With(inputs, 1, 2, 3))).Kind);
    }

    // Class B of the triangle's palindromic locus (PROOF_ONE_DEPHASED_SEAT): the chain of three with Z light in the
    // middle and the fields X on site 0 and Y on site 2. Its element is the swap of the end sites times (X + Y) on
    // every site, which carries the bonds and the fields only in the pairs it exchanges, XXI with IYY, YYI with IXX,
    // ZZI with IZZ and XII with IIY, so of the placed terms none alone; it carries the light in the middle alone.
    [Fact]
    public void The_Swap_Class_Element_Carries_The_Light_In_The_Middle_Alone_And_No_Placed_Term()
    {
        string[] terms = { "XXI", "IXX", "YYI", "IYY", "ZZI", "IZZ", "XII", "IIY" };
        var inputs = terms.Select(t => Term(3, t, 1)).Concat(new[] { RateOf(3, 0, "Z", 0), RateOf(3, 1, "Z", 1), RateOf(3, 2, "Z", 0) }).ToArray();
        var r = Sextant.EveryValue(Made(3, inputs), inputs);
        Assert.Equal(new[] { "Z light on site 1" }, r.Free);
        Assert.Equal(10, r.Held.Count);
        Assert.StartsWith("at every value of Z light on site 1: ", r.Line);
        foreach (long rate in new[] { 2L, 5L })
            Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Made(3, With(inputs, 1, 1, 1, 1, 1, 1, 1, 1, 0, rate, 0))).Kind);
    }

    // Two elements, two sets: with no jumps the identity carries the field ZI alone and the map X on both sites from the
    // left carries the light on both sites alone, and ZI with that light breaks the pairing (F158's odd word). The line
    // names the element with the larger set and says nothing of the others.
    [Fact]
    public void The_Line_Speaks_Only_For_The_Element_It_Names()
    {
        var inputs = new[] { Term(2, "XX", 1), Term(2, "YY", 1), Term(2, "ZZ", 1), Term(2, "ZI", 0), RateOf(2, 0, "Z", 0), RateOf(2, 1, "Z", 0) };
        var r = Sextant.EveryValue(Made(2, inputs), inputs);
        Assert.Equal(new[] { "XX", "YY", "ZZ", "Z light on site 0", "Z light on site 1" }, r.Free);
        Assert.Equal(new[] { "ZI" }, r.Held);
        Assert.Equal("at every value of every input but ZI: the map I -> X, X -> I, Y -> iZ, Z -> -iY on every site carries L to "
            + "-L^dagger - c and the part of each other input alone, so the spectrum pairs at every value of those, ZI as typed", r.Line);
        Assert.True(Sextant.Carries(inputs[3].Part, Sextant.Element.Identity(), Sextant.Verdict.Reflection));
        Assert.Equal(Sextant.Palindrome.Obstructed, Sextant.Decide(Made(2, With(inputs, 1, 1, 1, 2, 1, 1))).Kind);
    }

    // The theodolite's chain under loss, its element after a relabelling of the sites and outside every element this
    // reading applies: nothing is decided at other values.
    [Fact]
    public void Where_No_Element_Read_Here_Carries_The_Setting_Other_Values_Are_Not_Decided()
    {
        string[] terms = { "XXI", "IXX", "XYI", "IXY", "ZZI", "IZZ" };
        long[] coefficients = { 1, 1, 2, 2, 1, 1 };
        var inputs = terms.Select((t, i) => Term(3, t, coefficients[i]))
            .Concat(new[] { RateOf(3, 0, "loss", 1), RateOf(3, 1, "loss", 2), RateOf(3, 2, "loss", 1) }).ToArray();
        var s = Made(3, inputs);
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(s).Kind);
        var r = Sextant.EveryValue(s, inputs);
        Assert.Empty(r.Free);
        Assert.Equal("at other values: not decided here", r.Line);
    }

    // The free inputs the reading names moved to other values, zero and negative among them, the held ones as typed: the
    // decision never obstructs, a second route to the reading (an exact no would falsify it).
    [Fact]
    public void At_Other_Values_Of_The_Free_Inputs_The_Decision_Never_Obstructs()
    {
        var pair = new[] { Term(2, "XX", 1), Term(2, "YY", 1), Term(2, "ZZ", 1), RateOf(2, 0, "Z", 1), RateOf(2, 1, "Z", 1) };
        var gate = new[] { Term(2, "ZZ", 1), Term(2, "XI", 1), RateOf(2, 0, "X", 0), RateOf(2, 1, "X", 5) };
        long[] values = { 2, -3, 0, 4, -1, 5 };
        foreach (var inputs in new[] { pair, gate })
        {
            var free = Sextant.EveryValue(Made(2, inputs), inputs).Free.ToHashSet();
            for (int trial = 0; trial < 3; trial++)
            {
                var moved = inputs.Select((x, i) => free.Contains(x.Name) ? x with { Value = values[(i + 2 * trial) % values.Length] } : x).ToArray();
                Assert.NotEqual(Sextant.Palindrome.Obstructed, Sextant.Decide(Made(2, moved)).Kind);
            }
        }
    }

    // The reading's check against two routes it does not share: Ask on a setting where L is neither Hermitian nor
    // anti-Hermitian, so that its labels name one form each, every map of the closure; and the end count's CheckElement
    // on the swap class's element, in its setting and in the setting with the field on site 2 doubled.
    [Fact]
    public void The_Check_Agrees_With_Ask_And_With_The_End_Counts_Element_Check()
    {
        var s = Heisenberg(2, Every(2, LetterCube.LetterMatrix('Z'), 1));
        int reflections = 0, pis = 0;
        foreach (var m in LetterCube.Closure())
        {
            var move = LetterCube.Move.Uniform(m, 2);
            var ask = Sextant.Ask(s, move).Verdict;
            bool r = Sextant.Carries(s, Sextant.Element.Of(move), Sextant.Verdict.Reflection);
            bool p = Sextant.Carries(s, Sextant.Element.Of(move), Sextant.Verdict.PiReflection);
            Assert.Equal(ask == Sextant.Verdict.Reflection, r);
            Assert.Equal(ask == Sextant.Verdict.PiReflection, p);
            if (r) reflections++;
            if (p) pis++;
        }
        Assert.True(reflections > 0 && pis > 0);
        string[] terms = { "XXI", "IXX", "YYI", "IYY", "ZZI", "IZZ", "XII", "IIY" };
        var chain = new Sextant.Setting(3, terms.Select(t => (PauliString.Parse(t), 1L)), new[] { (1, LetterCube.LetterMatrix('Z'), 1L) });
        var w = new List<(string, long)> { ("IXI", 1), ("YXX", 1), ("YYX", 1), ("IYI", 1), ("XYY", 1), ("ZYZ", -1), ("ZXZ", -1), ("XXY", 1) };
        var count = new EndCount(W, 3, terms.Select(t => (t, 1L)).ToList(), new[] { "IZI" });
        Assert.True(count.CheckElement(w).Certifies);
        Assert.True(Sextant.Carries(chain, Sextant.Element.LeftBy(3, w), Sextant.Verdict.Reflection));
        // the field on site 2 doubled: W still squares to 8, and the relation fails
        var bentTerms = terms.Select(t => (t, t == "IIY" ? 2L : 1L)).ToList();
        var bent = new Sextant.Setting(3, bentTerms.Select(t => (PauliString.Parse(t.Item1), t.Item2)), new[] { (1, LetterCube.LetterMatrix('Z'), 1L) });
        Assert.True(Sextant.Element.LeftBy(3, w).Invertible);
        Assert.False(new EndCount(W, 3, bentTerms, new[] { "IZI" }).CheckElement(w).Certifies);
        Assert.False(Sextant.Carries(bent, Sextant.Element.LeftBy(3, w), Sextant.Verdict.Reflection));
    }

    // The circle colour of the tilted axis, -3XX + 3YX under dephasing along X + Z: G = (X + Y - Z)⊗Y anticommutes with
    // both jumps, so it frees both rates, and commutes with -3XX + 3YX but with neither term alone ({X + Y - Z, X} and
    // {X + Y - Z, Y} are both twice the identity, so the two commutators cancel only in that sum): the line holds both
    // terms though the element carries them moving together.
    [Fact]
    public void The_Circle_Colour_Frees_The_Tilted_Rates_And_Carries_Its_Terms_Only_Together()
    {
        var tilt = new[,] { { LetterCube.Gauss.One, LetterCube.Gauss.One }, { LetterCube.Gauss.One, -LetterCube.Gauss.One } };
        var none = Array.Empty<(int, LetterCube.Gauss[,], long)>();
        var inputs = new[]
        {
            Term(2, "XX", -3), Term(2, "YX", 3),
            new Sextant.Input("X+Z light on site 0", 2, new Sextant.Setting(2, Array.Empty<(PauliString, long)>(), new[] { (0, tilt, 1L) })),
            new Sextant.Input("X+Z light on site 1", 1, new Sextant.Setting(2, Array.Empty<(PauliString, long)>(), new[] { (1, tilt, 1L) })),
        };
        var r = Sextant.EveryValue(Made(2, inputs), inputs);
        Assert.StartsWith("rho -> G·rho, G = (X + Y - Z)⊗Y", r.Element);
        Assert.Equal(new[] { "X+Z light on site 0", "X+Z light on site 1" }, r.Free);
        Assert.Equal(new[] { "XX", "YX" }, r.Held);
        // as many free as held: the free list is printed
        Assert.Equal("at every value of X+Z light on site 0 and X+Z light on site 1: rho -> G·rho, G = (X + Y - Z)⊗Y carries L to "
            + "-L^dagger - c and the part of each of these alone, so the spectrum pairs at every value of these, every other input "
            + "as typed", r.Line);
        Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Made(2, With(inputs, -3, 3, 5, 7))).Kind);
    }

    // The converse fails: H = aX + bY on one site under Z light pairs at every a and b not both zero, through
    // W = aX + bY, an element that moves with them, and no element read here carries L and X or Y alone, so the line
    // frees the light only.
    [Fact]
    public void An_Element_That_Moves_With_The_Inputs_Leaves_Them_Held()
    {
        var inputs = new[] { Term(1, "X", 2), Term(1, "Y", 3), RateOf(1, 0, "Z", 1) };
        var r = Sextant.EveryValue(Made(1, inputs), inputs);
        Assert.Equal(new[] { "Z light on site 0" }, r.Free);
        Assert.Equal(new[] { "X", "Y" }, r.Held);
        Assert.Equal("rho -> W·rho, W = 2X + 3Y", r.Element);
        foreach (var v in new[] { new long[] { 5, -1, 2 }, new long[] { 0, 4, 1 }, new long[] { 7, 7, 3 } })
            Assert.Equal(Sextant.Palindrome.Witnessed, Sextant.Decide(Made(1, With(inputs, v))).Kind);
    }

    // A map with a kernel carries nothing: with H = ZZ and no jumps, left multiplication by II + ZZ commutes with H, so the
    // relation holds, but II + ZZ is twice a projector; ZZ alone, its square the identity, carries.
    [Fact]
    public void An_Element_Not_Known_To_Be_Invertible_Carries_Nothing()
    {
        var s = new Sextant.Setting(2, new[] { (PauliString.Parse("ZZ"), 1L) }, Array.Empty<(int, LetterCube.Gauss[,], long)>());
        Assert.True(Sextant.Carries(s, Sextant.Element.LeftBy(2, new[] { ("ZZ", 1L) }), Sextant.Verdict.Reflection));
        Assert.False(Sextant.Carries(s, Sextant.Element.LeftBy(2, new[] { ("II", 1L), ("ZZ", 1L) }), Sextant.Verdict.Reflection));
        Assert.False(Sextant.Carries(s, Sextant.Element.LeftBy(2, new[] { ("XX", 0L) }), Sextant.Verdict.Reflection));
    }

    // The inputs must make the setting: a part left out is a bug of the caller, refused as one.
    [Fact]
    public void Inputs_That_Do_Not_Make_The_Setting_Are_Refused_As_A_Bug()
    {
        var all = new[] { Term(2, "XX", 1), Term(2, "YY", 1), RateOf(2, 0, "Z", 1) };
        Assert.Throws<InvalidOperationException>(() => Sextant.EveryValue(Made(2, all), all.Take(2).ToArray()));
    }
}
