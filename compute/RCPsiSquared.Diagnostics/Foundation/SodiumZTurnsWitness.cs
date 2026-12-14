using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;
using Mat = RCPsiSquared.Core.Numerics.GaussianRational[,];

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Turns about Z on single bits widen the sodium chain's two classes at unequal rates, live
/// (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, the paragraph on turns in the section on unequal rates), a child of
/// <see cref="SodiumUnequalRatesWitness"/>. Two spin-3/2 nuclei as four bits (|3/2⟩, |1/2⟩, |−1/2⟩, |−3/2⟩ = |00⟩, |01⟩,
/// |10⟩, |11⟩), every jump T₂ₘ at a rate of its own per nucleus and direction, H a real sum of Pauli strings on the four bits.
///
/// <para>What is read, exactly over ℚ(i): on every string P of four letters F·P·F = (−1)^(n_Y + n_Z)·P and
/// F·Pᵀ·F = (−1)^(n_Z)·P (F = X on every bit); a turn diag(1, z) about Z on either bit of a nucleus multiplies each of its
/// five jumps by a phase of modulus 1 (at z = i and z = (3 + 4i)/5); and for each H the elements Ad_Θ∘S_XY, their
/// transposes or both, as each member names them, Θ a turn by π (Z) on no bit, on bit 0, on bit 1 or on both bits of the first nucleus, or quarter turns of
/// opposite sense on bits 0 and 1, against −L(−J₀; H)† − c, entry by entry, beside the count of bright-set parts whose
/// characteristic polynomial misses the reflection about −s_B. The members: 13 ZZII + 9 XXZI + 6 ZIZI (a turn by π on bit 0
/// or on bit 1, after S_XY), 5 ZIII + 9 XXZZ + 3 ZIZZ (the same, transposed), 3 (XXZI − YYZI) + 5 (XXII + YYII) + 2 ZIII
/// (the quarter turns, transposed, which no turn by π serves); the controls 5 ZIII added to the first and 2 ZZII to the
/// second, where no turn by π serves and parts miss; and 3 ZZII + 5 (2 IIZI + IIIZ), the nuclei uncoupled, which pairs part by
/// part though no turn by π serves either element, and misses on every part with the Ising coupling 2·(2I_z)⊗(2I_z) added.
/// The same readings as the page's verifier (<c>simulations/sodium_chain_unequal_rates.py</c>, Part 5d), the dissipator
/// through Core's <see cref="CoupledSpinCells"/> (gauged, which at spin 3/2 is the physical one) and the elements as cell
/// maps, rather than from superoperator matrices; beyond the script it also reads the four elements without the transpose
/// on the Ising control, where none serves.</para>
///
/// <para>Typed home <see cref="RCPsiSquared.Core.Symmetry.SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumZTurnsWitness : IInspectable
{
    private const int Bits = 4;
    private const int HDim = 16;
    private const int Dim = HDim * HDim;
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);
    private static readonly int[] ZZ = { 1, -1, -1, 1 };

    /// <summary>One member or control: for each element named, whether it carries L onto −L(−J₀; H)† − c on every entry,
    /// and how many of the four bright-set parts miss the reflection about −s_B.</summary>
    public sealed record MemberReading(string Name, IReadOnlyDictionary<string, bool> Elements, int PartsMissing, int Parts, bool PartsClosed)
    {
        public IEnumerable<string> Serving => Elements.Where(e => e.Value).Select(e => e.Key);
    }

    public SodiumZTurnsWitness()
    {
        // the letters
        var f = Str("XXXX");
        bool lettersF = true, lettersT = true;
        foreach (var w in Words(Bits))
        {
            var p = Str(w);
            int nY = w.Count(c => c == 'Y'), nZ = w.Count(c => c == 'Z');
            lettersF &= GM.AreEqual(Mul(Mul(f, p), f), Scale(p, (nY + nZ) % 2 == 0 ? 1 : -1));
            lettersT &= GM.AreEqual(Mul(Mul(f, GM.Transpose(p)), f), Scale(p, nZ % 2 == 0 ? 1 : -1));
        }
        LetterSigns = lettersF && lettersT;

        // a turn about Z on a bit multiplies every jump by a phase of modulus 1
        var jumps = Jumps();
        bool phases = true;
        foreach (var z in new[] { GaussianRational.I, new GaussianRational(new BigRational(3, 5), new BigRational(4, 5)) })
            for (int bit = 0; bit < 2; bit++)
            {
                var g = Diag(GaussianRational.One, z);
                var turn = bit == 0 ? Kron(g, GM.Identity(2)) : Kron(GM.Identity(2), g);
                foreach (var a in jumps)
                {
                    var b = Mul(Mul(turn, a), GM.Adjoint(turn));
                    int i0 = Enumerable.Range(0, 16).First(k => !a[k / 4, k % 4].IsZero);
                    var ph = b[i0 / 4, i0 % 4] / a[i0 / 4, i0 % 4];
                    phases &= GM.AreEqual(b, Scale(a, ph)) && ph * ph.Conjugate == GaussianRational.One;
                }
            }
        TurnPhases = phases;

        // the members and controls
        var rates = new[] { Directed(4, 6, 2, 10, 4), Directed(2, 2, 8, 6, 12) };
        var he = Sum((13, "ZZII"), (9, "XXZI"), (6, "ZIZI"));
        var ho = Sum((5, "ZIII"), (9, "XXZZ"), (3, "ZIZZ"));
        var hq = Sum((3, "XXZI"), (-3, "YYZI"), (5, "XXII"), (5, "YYII"), (2, "ZIII"));
        var hu = Sum((3, "ZZII"), (10, "IIZI"), (5, "IIIZ"));
        var iz1 = Sum((2, "ZIII"), (1, "IZII"));
        var iz2 = Sum((2, "IIZI"), (1, "IIIZ"));
        var ising = Scale(Mul(iz1, iz2), 2);

        Members = new[]
        {
            Read("13 ZZII + 9 XXZI + 6 ZIZI", he, rates, transposed: false),
            Read("control: 5 ZIII added to the first", GM.Add(he, Sum((5, "ZIII"))), rates, transposed: false),
            Read("5 ZIII + 9 XXZZ + 3 ZIZZ", ho, rates, transposed: true),
            Read("control: 2 ZZII added to the second", GM.Add(ho, Sum((2, "ZZII"))), rates, transposed: true),
            Read("3 (XXZI − YYZI) + 5 (XXII + YYII) + 2 ZIII", hq, rates, transposed: true, quarter: true, alsoPlain: true),
            Read("3 ZZII + 5 (2 IIZI + IIIZ), the nuclei uncoupled", hu, rates, transposed: true, alsoPlain: true),
            Read("control: the Ising coupling 2·(2I_z)⊗(2I_z) added", GM.Add(hu, ising), rates, transposed: false, alsoPlain: false),
        };
    }

    // ===== readings =====

    /// <summary>F·P·F = (−1)^(n_Y + n_Z)·P and F·Pᵀ·F = (−1)^(n_Z)·P on all 256 strings of four letters.</summary>
    public bool LetterSigns { get; }
    /// <summary>A turn about Z on either bit of a nucleus multiplies each of its five jumps by a phase of modulus 1.</summary>
    public bool TurnPhases { get; }
    public IReadOnlyList<MemberReading> Members { get; }

    private const string PiOn0 = "Θ = Z on bit 0";
    private const string PiOn1 = "Θ = Z on bit 1";

    private static bool Serves(MemberReading m, params string[] names) => m.Serving.OrderBy(x => x).SequenceEqual(names.OrderBy(x => x));

    public bool MembersHold => Members.Count == 7 && Members.All(m => m.PartsClosed && m.Parts == 4)
        && Serves(Members[0], PiOn0, PiOn1) && Members[0].PartsMissing == 0
        && Serves(Members[1]) && Members[1].PartsMissing > 0
        && Serves(Members[2], "transposed, " + PiOn0, "transposed, " + PiOn1) && Members[2].PartsMissing == 0
        && Serves(Members[3]) && Members[3].PartsMissing > 0
        && Serves(Members[4], "transposed, quarter turns of opposite sense on bits 0 and 1") && Members[4].PartsMissing == 0
        && Serves(Members[5]) && Members[5].PartsMissing == 0
        && Serves(Members[6]) && Members[6].PartsMissing == 4;

    public bool Holds => LetterSigns && TurnPhases && MembersHold;

    // ===== the generator =====

    private static QuadrupolarRates Directed(BigRational j0, BigRational up1, BigRational down1, BigRational up2, BigRational down2) =>
        new(j0, up1, up2) { J1Lowering = down1, J2Lowering = down2 };

    /// <summary>The dissipator on the cells, both nuclei at their own rates (with J₀ reversed where asked).</summary>
    private static Mat Dissipator(QuadrupolarRates[] rates, bool minusJ0)
    {
        var gens = rates.Select(r => new QuadrupolarGenerator(Spin32,
            minusJ0 ? Directed(-r.J0, r.ByOrder(1), r.ByOrder(-1), r.ByOrder(2), r.ByOrder(-2)) : r, SecularHamiltonian.None).Gauged()).ToArray();
        var cs = new CoupledSpinCells(Spin32, gens);
        var l = GM.Zero(Dim);
        for (int u = 0; u < HDim; u++)
            for (int v = 0; v < HDim; v++)
                foreach (var (img, val) in cs.Apply(new Cell(u, v))) l[HDim * img.Ket + img.Bra, HDim * u + v] = val;
        return l;
    }

    /// <summary>−i[H, ·] on the row-major vec.</summary>
    private static Mat Commutator(Mat h)
    {
        var l = GM.Zero(Dim);
        for (int a = 0; a < HDim; a++)
            for (int b = 0; b < HDim; b++)
            {
                if (h[a, b].IsZero) continue;
                for (int j = 0; j < HDim; j++)
                {
                    l[HDim * a + j, HDim * b + j] += -GaussianRational.I * h[a, b];
                    l[HDim * j + b, HDim * j + a] += GaussianRational.I * h[a, b];
                }
            }
        return l;
    }

    private sealed record Element(string Name, Mat A, Mat B, bool Transposed);

    /// <summary>ρ ↦ A·ρ·B (then transposed): Ad_Θ∘S_XY has A = Θ·X^⊗4, B = Y^⊗4·Θ†.</summary>
    private static Element Turned(string name, Mat theta, bool transposed) =>
        new(name, Mul(theta, Str("XXXX")), Mul(Str("YYYY"), GM.Adjoint(theta)), transposed);

    private MemberReading Read(string name, Mat h, QuadrupolarRates[] rates, bool transposed, bool quarter = false, bool alsoPlain = false)
    {
        var l = GM.Add(Commutator(h), Dissipator(rates, false));
        var target = GM.Add(Commutator(h), Dissipator(rates, true));
        var c = rates.Aggregate(BigRational.Zero, (s, r) => s + 3 * (r.ByOrder(1) + r.ByOrder(-1) + r.ByOrder(2) + r.ByOrder(-2)));
        var turns = new (string Name, Mat Theta)[]
        {
            ("no turn", Str("IIII")), (PiOn0, Str("ZIII")), (PiOn1, Str("IZII")), ("Θ = Z on bits 0 and 1", Str("ZZII")),
        };
        var elements = new List<Element>();
        foreach (var t in new[] { transposed }.Concat(alsoPlain ? new[] { !transposed } : Array.Empty<bool>()))
            foreach (var (tn, theta) in turns) elements.Add(Turned(t ? "transposed, " + tn : tn, theta, t));
        if (quarter)
        {
            var theta = Kron(Kron(Diag(GaussianRational.One, GaussianRational.I), Diag(GaussianRational.One, -GaussianRational.I)), GM.Identity(4));
            elements.Add(Turned("transposed, quarter turns of opposite sense on bits 0 and 1", theta, true));
        }
        var verdicts = elements.ToDictionary(e => e.Name, e => EntriesOff(e, l, target, c) == 0);

        // the bright-set parts: closed, and their characteristic polynomials against the reflection about −s_B
        int missing = 0, parts = 0;
        bool closed = true;
        for (int mask = 0; mask < 4; mask++)
        {
            var idx = Enumerable.Range(0, Dim).Where(cell => BrightMask(cell) == mask).ToArray();
            var inPart = new HashSet<int>(idx);
            closed &= idx.All(col => Enumerable.Range(0, Dim).All(row => inPart.Contains(row) || l[row, col].IsZero));
            var twoS = c + 6 * Enumerable.Range(0, 2).Where(k => (mask >> k & 1) == 1).Aggregate(BigRational.Zero, (s, k) => s + rates[k].J0);
            var chi = ExactBlocks.BlockCharpoly(l, idx, out var scale);
            var shift = twoS * scale;
            if (!shift.IsInteger || !ExactBlocks.IsPalindromic(chi, shift.Numerator)) missing++;
            parts++;
        }
        return new MemberReading(name, verdicts, missing, parts, closed);
    }

    /// <summary>E·L·E⁻¹ + target† + c against zero, entry by entry; E is monomial on the cells: E(|u⟩⟨v|) = ph·|u′⟩⟨v′|.</summary>
    private static int EntriesOff(Element e, Mat l, Mat target, BigRational c)
    {
        var (to, ph) = CellMap(e);
        var from = new int[Dim];
        for (int x = 0; x < Dim; x++) from[to[x]] = x;
        int off = 0;
        for (int a = 0; a < Dim; a++)
            for (int b = 0; b < Dim; b++)
            {
                // (E L E⁻¹)[to(r), b] = ph(r)·L[r, from(b)]/ph(from(b))
                int r = from[a], col = from[b];
                var v = l[r, col].IsZero ? GaussianRational.Zero : ph[r] * l[r, col] / ph[col];
                v += target[b, a].Conjugate;
                if (a == b) v += c;
                if (!v.IsZero) off++;
            }
        return off;
    }

    private static (int[] To, GaussianRational[] Phase) CellMap(Element e)
    {
        var to = new int[Dim];
        var ph = new GaussianRational[Dim];
        for (int u = 0; u < HDim; u++)
            for (int v = 0; v < HDim; v++)
            {
                int pu = Enumerable.Range(0, HDim).Single(r => !e.A[r, u].IsZero);
                int qv = Enumerable.Range(0, HDim).Single(s => !e.B[v, s].IsZero);
                var p = e.A[pu, u] * e.B[v, qv];
                (int ket, int bra) = e.Transposed ? (qv, pu) : (pu, qv);
                to[HDim * u + v] = HDim * ket + bra;
                ph[HDim * u + v] = p;
            }
        return (to, ph);
    }

    private static int LevelOf(int state, int k) => k == 0 ? state / 4 : state % 4;

    private static int BrightMask(int cell)
    {
        int ket = cell / HDim, bra = cell % HDim, mask = 0;
        for (int k = 0; k < 2; k++)
            if (ZZ[LevelOf(ket, k)] != ZZ[LevelOf(bra, k)]) mask |= 1 << k;
        return mask;
    }

    // ===== strings =====

    private static Mat Letter(char c)
    {
        var m = GM.Zero(2);
        switch (c)
        {
            case 'I': m[0, 0] = 1; m[1, 1] = 1; break;
            case 'X': m[0, 1] = 1; m[1, 0] = 1; break;
            case 'Y': m[0, 1] = -GaussianRational.I; m[1, 0] = GaussianRational.I; break;
            case 'Z': m[0, 0] = 1; m[1, 1] = -1; break;
            default: throw new ArgumentException($"no letter {c}");
        }
        return m;
    }

    private static Mat Str(string word) => word.Select(Letter).Aggregate((a, b) => Kron(a, b));

    private static Mat Sum(params (int C, string Word)[] terms) =>
        terms.Select(t => Scale(Str(t.Word), t.C)).Aggregate(GM.Add);

    private static IEnumerable<string> Words(int n) =>
        n == 0 ? new[] { "" } : Words(n - 1).SelectMany(w => "IXYZ".Select(c => w + c));

    /// <summary>The five jumps of one nucleus in letters: the four ladders T₂,±₁ = ∓√3·Z⊗s±, T₂,±₂ = √3·s±⊗1, here without the √3,
    /// and Z⊗Z for T₂₀.</summary>
    private static Mat[] Jumps()
    {
        var sp = GM.Zero(2); sp[0, 1] = 1;
        var sm = GM.Zero(2); sm[1, 0] = 1;
        var z = Letter('Z');
        return new[] { Scale(Kron(z, sp), -1), Kron(z, sm), Kron(sp, GM.Identity(2)), Kron(sm, GM.Identity(2)), Kron(z, z) };
    }

    private static Mat Diag(GaussianRational a, GaussianRational b)
    {
        var m = GM.Zero(2);
        m[0, 0] = a; m[1, 1] = b;
        return m;
    }

    private static Mat Kron(Mat a, Mat b)
    {
        int ra = a.GetLength(0), ca = a.GetLength(1), rb = b.GetLength(0), cb = b.GetLength(1);
        var r = GM.Zero(ra * rb, ca * cb);
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ca; j++)
            {
                if (a[i, j].IsZero) continue;
                for (int k = 0; k < rb; k++)
                    for (int m = 0; m < cb; m++) r[i * rb + k, j * cb + m] = a[i, j] * b[k, m];
            }
        return r;
    }

    private static Mat Mul(Mat a, Mat b) => GM.Multiply(a, b);
    private static Mat Scale(Mat a, GaussianRational s) => GM.Scale(a, s);

    // ===== IInspectable =====

    public string DisplayName => "SodiumZTurnsWitness (turns about Z widen the classes at unequal rates)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"two spin-3/2 nuclei as four bits, every jump at a rate of its own, exact over ℚ(i): the letter signs F·P·F = (−1)^(n_Y + n_Z)·P and F·Pᵀ·F = (−1)^(n_Z)·P " +
        $"{Verdict(LetterSigns, "on all 256 strings", "do NOT hold")}; a turn about Z on a bit {Verdict(TurnPhases, "multiplies each jump by a phase of modulus 1", "does NOT act by phases")}; " +
        $"the members {Verdict(MembersHold, "pair through the turns named and no other element read, the controls miss, the uncoupled nuclei pair with no turn by π and miss with the Ising coupling", "NOT as on the page")}.";

    public IEnumerable<IInspectable> Children =>
        Members.Select(m => (IInspectable)new InspectableNode(
            displayName: m.Name,
            summary: $"the elements carrying L onto −L(−J₀; H)† − c on every entry: {(m.Serving.Any() ? string.Join("; ", m.Serving) : "none")} (of {m.Elements.Count} read); " +
                     $"{m.PartsMissing} of {m.Parts} bright-set parts miss the reflection about −s_B (the parts closed: {m.PartsClosed}).",
            provenance: NodeProvenance.Live));

    public InspectablePayload Payload => InspectablePayload.Empty;
}
