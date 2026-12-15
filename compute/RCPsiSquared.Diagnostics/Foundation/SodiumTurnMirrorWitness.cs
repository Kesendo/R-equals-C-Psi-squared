using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;
using Model = RCPsiSquared.Diagnostics.Foundation.SodiumTopOrdersWitness.Model;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The sodium chain's whole spectrum at J₀ = 0, live (<c>experiments/nmr/THE_SODIUM_CHAIN_SHARP_SUBSPACES.md</c>,
/// the section on the full secular dipolar coupling): the lemma's S with a turn about the total I_z in the place of Q,
/// S(ρ) = U·ρᵀ, U = e^{iθ·I_z,tot} up to a phase, carries L onto −L − 2s, s = 3Σ_k(J₁,k + J₂,k), for any real H that keeps the
/// total magnetic number (the full coupling, √3 included, splittings and offsets per nucleus, couplings per bond). θ = π
/// (U = ⊗IZ, diag(1, −1, 1, −1) on each nucleus) reverses the J₁ jumps ZX, ZY, which change m by ±1, and keeps XI, YI and
/// ZZ: so at J₀ = J₂ = 0. θ = π/2 (U = ⊗diag(1, −i, −1, i)) reverses XI, YI, which change m by ±2, and carries ZX and ZY into each other (T₂,±₁ times ±i):
/// so at J₀ = J₁ = 0. No θ reverses both, and ZZ commutes with every U: no turn reaches J₀ > 0 or a nucleus with J₁ and
/// J₂ both on, and one angle on every nucleus reaches no chain with J₁ on somewhere and J₂ on somewhere.
///
/// <para>The turn may differ from nucleus to nucleus, U = ∏_k e^{iθ_k·I_z,k}, under a·I_zI_z + b·(I₊I₋ + I₋I₊) per bond: the diagonal part
/// of H commutes with it, the jumps of nucleus k see θ_k alone, and a flip-flop on the bond jk picks up e^{i(θ_j − θ_k)}, so the
/// angles agree on each component of the flip-flop graph (bonds with b ≠ 0): π where J₁ is on, ±π/2 where J₂ is, one sign on a
/// component, any angle on a component with no rate on; a nucleus no flip-flop touches may take ZZ_k, which reverses its four J₁ and J₂ jumps.
/// So at J₀ = 0 the whole spectrum pairs about −s wherever every component of two or more nuclei has J₁ off throughout or J₂ off
/// throughout. A double flip I₊²⊗I₋² picks up e^{2i(θ_j − θ_k)}, another condition, so the statement is for this form. Where a
/// component of two or more nuclei holds a nucleus with J₁ on and one with J₂ on, the same nucleus included, no element of this
/// product form exists (ZZ_k on a touched nucleus reverses the satellite parts of I₊ and not the central one); on two pairs, at
/// drawn points, the odd centred moments of the whole generator exclude every element: p₃ = p₅ = 0 and p₇ ≠ 0.</para>
///
/// <para>Read exactly over ℚ(i), cell by cell on the whole generator, through <see cref="SodiumTopOrdersWitness.Build"/> and
/// Core's <see cref="CoupledSpinCells"/>: in the gauge S carries the cell |b⟩⟨a| to U_a·g²(a)/g²(b)·|a⟩⟨b|, and the identity
/// L(S x) = −S(L x) − 2s·S x is checked on every cell. On the pair and the ring of three at drawn points with every value per
/// nucleus or per bond under a·I_zI_z + b·(I₊I₋ + I₋I₊), each pair of jumps at one rate; controls: the other turn, both rates on, the
/// two rates off on different nuclei under one angle, J₀ on, and Q = ⊗ZZ under the full coupling; with one factor per nucleus,
/// a component holding both kinds directly or through a nucleus with no rate on, a flip-flop touching a nucleus with both rates
/// on, and two J₂ nuclei joined by a flip-flop turning in opposite senses.</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumTurnMirrorWitness : IInspectable
{
    /// <summary>One identity check: a setting, a turn, whether L·S = −S·L − 2s·S holds on every cell.</summary>
    public sealed record Reading(string Label, string Turn, bool Expected, bool Holds, int Cells)
    {
        public bool AsStated => Holds == Expected;
    }

    /// <summary>The whole generator's odd centred moments p₃, p₅, p₇ about its mean at one setting.</summary>
    public sealed record Moments(string Label, GaussianRational P3, GaussianRational P5, GaussianRational P7);

    private enum Turn { Half, Quarter, QuarterBack, ZZ }

    public SodiumTurnMirrorWitness()
    {
        var d = new DeterministicRationals(20261215);
        var list = new List<Reading>();
        foreach (var (name, n, bonds) in new[] { ("pair", 2, new[] { (0, 1) }), ("ring of three", 3, new[] { (0, 1), (1, 2), (2, 0) }) })
        {
            var m = Drawn(n, bonds, d);
            var noJ2 = m with { Rates = m.Rates.Select(r => (0L, r.J1, 0L)).ToArray() };
            var noJ1 = m with { Rates = m.Rates.Select(r => (0L, 0L, r.J2)).ToArray() };
            var both = m with { Rates = m.Rates.Select(r => (0L, r.J1, r.J2)).ToArray() };
            list.Add(Read($"{name}, J₀ = J₂ = 0", noJ2, Turn.Half, true));
            list.Add(Read($"{name}, J₀ = J₁ = 0", noJ1, Turn.Quarter, true));
            list.Add(Read($"{name}, J₀ = J₂ = 0 (control)", noJ2, Turn.Quarter, false));
            list.Add(Read($"{name}, J₀ = J₁ = 0 (control)", noJ1, Turn.Half, false));
            list.Add(Read($"{name}, J₀ = 0, J₁, J₂ on (control)", both, Turn.Half, false));
            list.Add(Read($"{name}, J₀ = 0, J₁, J₂ on (control)", both, Turn.Quarter, false));
            list.Add(Read($"{name}, J₀ = 0, J₁, J₂ on (control)", both, Turn.ZZ, false));
            var mixed = m with { Rates = m.Rates.Select((r, k) => k == 0 ? (0L, 0L, r.J2) : (0L, r.J1, 0L)).ToArray() };
            var perNucleus = Enumerable.Range(0, n).Select(k => k == 0 ? Turn.Quarter : Turn.Half).ToArray();
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others (control)", mixed, Turn.Half, false));
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others (control)", mixed, Turn.Quarter, false));
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others, b ≠ 0 joining them (control)", mixed, perNucleus, false));
            var apart = mixed with { B = bonds.Select((e, i) => e.Item1 == 0 || e.Item2 == 0 ? BigRational.Zero : m.B[i]).ToArray() };
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others, b = 0 on nucleus 0's bonds", apart, perNucleus, true));
            if (n == 2)
            {
                var twoJ2 = m with { Rates = m.Rates.Select(r => (0L, 0L, r.J2)).ToArray() };
                list.Add(Read($"{name}, J₀ = J₁ = 0, b ≠ 0, the two J₂ nuclei in opposite senses (control)", twoJ2, new[] { Turn.Quarter, Turn.QuarterBack }, false));
                // a nucleus with both rates on takes ZZ where no flip-flop touches it
                var bothOn = m with { Rates = new[] { (0L, m.Rates[0].J1, m.Rates[0].J2), (0L, m.Rates[1].J1, 0L) } };
                list.Add(Read($"{name}, J₀ = 0, J₁ and J₂ on 0, J₁ only on 1, b = 0", bothOn with { B = new[] { BigRational.Zero } }, new[] { Turn.ZZ, Turn.Half }, true));
                list.Add(Read($"{name}, J₀ = 0, J₁ and J₂ on 0, J₁ only on 1, b ≠ 0 (control)", bothOn, new[] { Turn.ZZ, Turn.Half }, false));
            }
            if (n == 3)
            {
                // nucleus 1 with neither rate on, between a J₂ nucleus (0) and a J₁ nucleus (2)
                var free = m with { Rates = new[] { (0L, 0L, m.Rates[0].J2), (0L, 0L, 0L), (0L, m.Rates[2].J1, 0L) } };
                var only01 = free with { B = new[] { m.B[0], BigRational.Zero, BigRational.Zero } };
                var bridged = free with { B = new[] { m.B[0], m.B[1], BigRational.Zero } };
                list.Add(Read($"{name}, J₀ = 0, J₂ only on 0, no jumps on 1, J₁ only on 2, b on (0, 1) alone", only01, new[] { Turn.Quarter, Turn.Quarter, Turn.Half }, true));
                list.Add(Read($"{name}, J₀ = 0, J₂ only on 0, no jumps on 1, J₁ only on 2, b on (0, 1) and (1, 2) (control)", bridged, new[] { Turn.Quarter, Turn.Quarter, Turn.Half }, false));
                list.Add(Read($"{name}, J₀ = 0, J₂ only on 0, no jumps on 1, J₁ only on 2, b on (0, 1) and (1, 2) (control)", bridged, new[] { Turn.Quarter, Turn.Half, Turn.Half }, false));
                // nucleus 0 with both rates on and no flip-flop, nuclei 1 and 2 with J₁ only, joined by one
                var zzApart = m with { Rates = new[] { (0L, m.Rates[0].J1, m.Rates[0].J2), (0L, m.Rates[1].J1, 0L), (0L, m.Rates[2].J1, 0L) }, B = new[] { BigRational.Zero, m.B[1], BigRational.Zero } };
                list.Add(Read($"{name}, J₀ = 0, J₁ and J₂ on 0, J₁ only on 1 and 2, b on (1, 2) alone", zzApart, new[] { Turn.ZZ, Turn.Half, Turn.Half }, true));
                // two J₂ nuclei that no flip-flop joins may turn in opposite senses
                var ising = m with { Rates = new[] { (0L, 0L, m.Rates[0].J2), (0L, m.Rates[1].J1, 0L), (0L, 0L, m.Rates[2].J2) }, B = new BigRational[3] { 0, 0, 0 } };
                list.Add(Read($"{name}, J₀ = 0, J₂ only on 0 and 2, J₁ only on 1, b = 0", ising, new[] { Turn.Quarter, Turn.Half, Turn.QuarterBack }, true));
            }
            list.Add(Read($"{name}, J₀ on, J₂ = 0 (control)", m with { Rates = m.Rates.Select(r => (r.J0, r.J1, 0L)).ToArray() }, Turn.Half, false));
        }
        Readings = list;

        var pair = Drawn(2, new[] { (0, 1) }, new DeterministicRationals(20261216));
        var pairMixed = pair with { Rates = new[] { (0L, 0L, pair.Rates[0].J2), (0L, pair.Rates[1].J1, 0L) } };
        Joined = ReadMoments("pair, J₀ = 0, J₁ off on nucleus 0, J₂ off on nucleus 1, b ≠ 0", pairMixed);
        Apart = ReadMoments("pair, J₀ = 0, J₁ off on nucleus 0, J₂ off on nucleus 1, b = 0", pairMixed with { B = new[] { BigRational.Zero } });
        BothOnJoined = ReadMoments("pair, J₀ = 0, J₁ and J₂ on nucleus 0, J₂ off on nucleus 1, b ≠ 0", pair with { Rates = new[] { (0L, pair.Rates[0].J1, pair.Rates[0].J2), (0L, pair.Rates[1].J1, 0L) } });
    }

    public IReadOnlyList<Reading> Readings { get; }

    /// <summary>The pair with J₁ on one nucleus, J₂ on the other and b ≠ 0: p₃ = p₅ = 0 and p₇ ≠ 0, no element pairs this spectrum.</summary>
    public Moments Joined { get; }

    /// <summary>The same point with b = 0: every odd moment vanishes, as the turn per nucleus says.</summary>
    public Moments Apart { get; }

    /// <summary>The pair with both rates on nucleus 0, J₁ alone on nucleus 1 and b ≠ 0: p₃ = p₅ = 0 and p₇ ≠ 0.</summary>
    public Moments BothOnJoined { get; }

    public bool Holds => Readings.All(r => r.AsStated) && Readings.Any(r => r.Holds) && Readings.Any(r => !r.Holds)
        && Joined.P3.IsZero && Joined.P5.IsZero && !Joined.P7.IsZero && BothOnJoined.P3.IsZero && BothOnJoined.P5.IsZero && !BothOnJoined.P7.IsZero && Apart.P3.IsZero && Apart.P5.IsZero && Apart.P7.IsZero;

    /// <summary>q and the offset per nucleus, a and b per bond, J₀, J₁, J₂ per nucleus.</summary>
    private static Model Drawn(int n, (int A, int B)[] bonds, DeterministicRationals d) =>
        new(n, bonds, Enumerable.Range(0, n).Select(_ => d.NonZero(29, 7)).ToArray(),
            Enumerable.Range(0, n).Select(_ => d.NonZero(20, 7)).ToArray(),
            Enumerable.Range(0, n).Select(_ => (d.Next(2, 20), d.Next(2, 20), d.Next(2, 20))).ToArray(),
            bonds.Select(_ => d.NonZero(20, 7)).ToArray(), bonds.Select(_ => d.NonZero(20, 5)).ToArray());

    /// <summary>The phase of U on one level l (m = 3/2 − l).</summary>
    private static GaussianRational Phase(Turn t, int l) => t switch
    {
        Turn.Half => l % 2 == 0 ? GaussianRational.One : -GaussianRational.One,
        Turn.Quarter => new[] { GaussianRational.One, -GaussianRational.I, -GaussianRational.One, GaussianRational.I }[l],
        Turn.QuarterBack => new[] { GaussianRational.One, GaussianRational.I, -GaussianRational.One, -GaussianRational.I }[l],
        _ => l == 0 || l == 3 ? GaussianRational.One : -GaussianRational.One,
    };

    private static string Name(Turn t) => t switch
    {
        Turn.Half => "⊗IZ (θ = π)",
        Turn.Quarter => "⊗diag(1, −i, −1, i) (θ = π/2)",
        Turn.QuarterBack => "⊗diag(1, i, −1, −i) (θ = −π/2)",
        _ => "Q = ⊗ZZ",
    };

    private static Reading Read(string label, Model m, Turn t, bool expected) =>
        Read(label, m, Enumerable.Repeat(t, m.N).ToArray(), expected);

    private static Reading Read(string label, Model m, Turn[] turns, bool expected)
    {
        var c = SodiumTopOrdersWitness.Build(m);
        var twoS = (GaussianRational)(BigRational)SodiumChainMirrorLadderClaim.TwiceCentre(m.Rates, 0);
        GaussianRational U(int state)
        {
            var p = GaussianRational.One;
            for (int k = 0; k < c.Sites; k++) p *= Phase(turns[k], c.LevelOf(state, k));
            return p;
        }
        // S(|b⟩⟨a|) = U_a·g²(a)/g²(b)·|a⟩⟨b| in the gauge
        (Cell Cell, GaussianRational W) S(Cell x)
        {
            var image = new Cell(x.Bra, x.Ket);
            return (image, U(image.Ket) * c.GaugeFactorSquared(image));
        }
        Dictionary<Cell, GaussianRational> SOf(IReadOnlyDictionary<Cell, GaussianRational> v)
        {
            var r = new Dictionary<Cell, GaussianRational>();
            foreach (var (x, w) in v)
            {
                var (y, f) = S(x);
                r[y] = r.TryGetValue(y, out var o) ? o + f * w : f * w;
            }
            return r;
        }
        bool ok = true;
        int cells = 0;
        for (int ket = 0; ket < c.StateCount && ok; ket++)
            for (int bra = 0; bra < c.StateCount && ok; bra++)
            {
                var x = new Cell(ket, bra);
                cells++;
                var (sx, f) = S(x);
                var left = c.Apply(sx).ToDictionary(kv => kv.Key, kv => kv.Value * f);   // L(S x)
                var right = SOf(c.Apply(x));                                            // S(L x)
                var keys = new HashSet<Cell>(left.Keys);
                keys.UnionWith(right.Keys);
                keys.Add(sx);
                foreach (var k in keys)
                {
                    var l = left.TryGetValue(k, out var a) ? a : GaussianRational.Zero;
                    var r = right.TryGetValue(k, out var b) ? b : GaussianRational.Zero;
                    var want = -r - (k == sx ? twoS * f : GaussianRational.Zero);
                    if (l != want) { ok = false; break; }
                }
            }
        string turn = turns.Distinct().Count() == 1 ? Name(turns[0])
            : "per nucleus " + string.Join(", ", turns.Select(t => t switch { Turn.Half => "π", Turn.Quarter => "π/2", Turn.QuarterBack => "−π/2", _ => "ZZ" }));
        return new Reading(label, turn, expected, ok, cells);
    }

    /// <summary>p₃, p₅, p₇ of the whole generator about its mean, exactly; A = L − μ is applied sparsely.</summary>
    internal static Moments ReadMoments(string label, Model m)
    {
        var c = SodiumTopOrdersWitness.Build(m);
        var cells = new List<Cell>();
        for (int ket = 0; ket < c.StateCount; ket++)
            for (int bra = 0; bra < c.StateCount; bra++) cells.Add(new Cell(ket, bra));
        var l = c.Restrict(cells, out _);
        int n = cells.Count;
        var tr = GaussianRational.Zero;
        for (int i = 0; i < n; i++) tr += l[i, i];
        var mu = tr / n;
        var rows = new List<(int Col, GaussianRational V)>[n];
        for (int i = 0; i < n; i++)
        {
            rows[i] = new List<(int, GaussianRational)>();
            for (int j = 0; j < n; j++)
            {
                var v = i == j ? l[i, j] - mu : l[i, j];
                if (!v.IsZero) rows[i].Add((j, v));
            }
        }
        // p = A^k, dense; p·A row by row through A's nonzero rows
        var p = new GaussianRational[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) p[i, j] = GaussianRational.Zero;
        for (int i = 0; i < n; i++) foreach (var (j, v) in rows[i]) p[i, j] = v;
        var moments = new Dictionary<int, GaussianRational>();
        for (int k = 2; k <= 7; k++)
        {
            var q = new GaussianRational[n, n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) q[i, j] = GaussianRational.Zero;
            for (int i = 0; i < n; i++)
                for (int mid = 0; mid < n; mid++)
                {
                    var x = p[i, mid];
                    if (x.IsZero) continue;
                    foreach (var (j, v) in rows[mid]) q[i, j] += x * v;
                }
            p = q;
            if (k % 2 == 1)
            {
                var s = GaussianRational.Zero;
                for (int i = 0; i < n; i++) s += p[i, i];
                moments[k] = s;
            }
        }
        return new Moments(label, moments[3], moments[5], moments[7]);
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumTurnMirrorWitness (the sodium chain's whole generator at J₀ = 0: one factor per nucleus, a turn about I_z or ZZ)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"at J₀ = 0 the lemma's S with U = e^{{iθ·I_z,tot}} in the place of Q {Verdict(Holds, "and, one factor per nucleus, the turns and ZZ carry L onto −L − 2s on every cell where each reading expects it and fail at every control, and the moments are as stated", "is NOT as stated")}: " +
        string.Join("; ", Readings.Select(r => $"{r.Label}, {r.Turn}: {Verdict(r.Holds, "holds", "fails")}{Verdict(r.AsStated, "", " (NOT AS STATED)")}")) +
        $"; {Joined.Label}: p₃ = {Joined.P3}, p₅ = {Joined.P5}, p₇ = {Joined.P7}; {BothOnJoined.Label}: p₃ = {BothOnJoined.P3}, p₅ = {BothOnJoined.P5}, p₇ = {BothOnJoined.P7}; {Apart.Label}: p₃ = {Apart.P3}, p₅ = {Apart.P5}, p₇ = {Apart.P7}.";

    public IEnumerable<IInspectable> Children => Array.Empty<IInspectable>();

    public InspectablePayload Payload => InspectablePayload.Empty;
}
