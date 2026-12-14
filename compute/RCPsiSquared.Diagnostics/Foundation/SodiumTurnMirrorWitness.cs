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

/// <summary>The sodium chain's whole spectrum at J₀ = 0 with J₁ = 0 on every nucleus or J₂ = 0 on every nucleus, live (<c>experiments/nmr/THE_SODIUM_CHAIN.md</c>,
/// the section on the full secular dipolar coupling): the lemma's S with a turn about the total I_z in the place of Q,
/// S(ρ) = U·ρᵀ, U = e^{iθ·I_z,tot} up to a phase, carries L onto −L − 2s, s = 3Σ_k(J₁,k + J₂,k), for any real H that keeps the
/// total magnetic number (the full coupling, √3 included, splittings and offsets per nucleus, couplings per bond). θ = π
/// (U = ⊗IZ, diag(1, −1, 1, −1) on each nucleus) reverses the J₁ jumps ZX, ZY, which change m by ±1, and keeps XI, YI and
/// ZZ: so at J₀ = J₂ = 0. θ = π/2 (U = ⊗diag(1, −i, −1, i)) reverses XI, YI, which change m by ±2, and carries ZX and ZY into each other (T₂,±₁ times ±i):
/// so at J₀ = J₁ = 0. No θ reverses both, and ZZ commutes with every U: the turn reaches neither J₀ > 0 nor a chain with J₁ and
/// J₂ both on somewhere.
///
/// <para>Read exactly over ℚ(i), cell by cell on the whole generator, through <see cref="SodiumTopOrdersWitness.Build"/> and
/// Core's <see cref="CoupledSpinCells"/>: in the gauge S carries the cell |b⟩⟨a| to U_a·g²(a)/g²(b)·|a⟩⟨b|, and the identity
/// L(S x) = −S(L x) − 2s·S x is checked on every cell. On the pair and the ring of three at drawn points with every value per
/// nucleus or per bond under a·I_zI_z + b·(I₊I₋ + I₋I₊), each pair of jumps at one rate; controls: the other turn, both rates on, the
/// two rates off on different nuclei, J₀ on, and Q = ⊗ZZ under the full coupling.</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumTurnMirrorWitness : IInspectable
{
    /// <summary>One identity check: a setting, a turn, whether L·S = −S·L − 2s·S holds on every cell.</summary>
    public sealed record Reading(string Label, string Turn, bool Expected, bool Holds, int Cells)
    {
        public bool AsStated => Holds == Expected;
    }

    private enum Turn { Half, Quarter, ZZ }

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
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others (control)", mixed, Turn.Half, false));
            list.Add(Read($"{name}, J₀ = 0, J₁ off on nucleus 0, J₂ off on the others (control)", mixed, Turn.Quarter, false));
            list.Add(Read($"{name}, J₀ on, J₂ = 0 (control)", m with { Rates = m.Rates.Select(r => (r.J0, r.J1, 0L)).ToArray() }, Turn.Half, false));
        }
        Readings = list;
    }

    public IReadOnlyList<Reading> Readings { get; }

    public bool Holds => Readings.All(r => r.AsStated) && Readings.Any(r => r.Holds) && Readings.Any(r => !r.Holds);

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
        _ => l == 0 || l == 3 ? GaussianRational.One : -GaussianRational.One,
    };

    private static Reading Read(string label, Model m, Turn t, bool expected)
    {
        var c = SodiumTopOrdersWitness.Build(m);
        var twoS = (GaussianRational)(BigRational)SodiumChainMirrorLadderClaim.TwiceCentre(m.Rates, 0);
        GaussianRational U(int state)
        {
            var p = GaussianRational.One;
            for (int k = 0; k < c.Sites; k++) p *= Phase(t, c.LevelOf(state, k));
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
        return new Reading(label, t switch { Turn.Half => "⊗IZ (θ = π)", Turn.Quarter => "⊗diag(1, −i, −1, i) (θ = π/2)", _ => "Q = ⊗ZZ" },
            expected, ok, cells);
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumTurnMirrorWitness (J₀ = 0 with J₁ or J₂ zero on every nucleus: the turn about the total I_z)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"at J₀ = 0 the lemma's S with U = e^{{iθ·I_z,tot}} in the place of Q {Verdict(Holds, "carries L onto −L − 2s on every cell, θ = π at J₂ = 0 and θ = π/2 at J₁ = 0 on every nucleus, under the full coupling with every value per nucleus or bond; the other turn, both rates on, the two rates off on different nuclei, J₀ on and Q under the full coupling fail", "is NOT as stated")}: " +
        string.Join("; ", Readings.Select(r => $"{r.Label}, {r.Turn}: {Verdict(r.Holds, "holds", "fails")}{Verdict(r.AsStated, "", " (NOT AS STATED)")}")) + ".";

    public IEnumerable<IInspectable> Children => Array.Empty<IInspectable>();

    public InspectablePayload Payload => InspectablePayload.Empty;
}
